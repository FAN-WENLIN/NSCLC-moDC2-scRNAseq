# Single-cell analysis of dendritic cells in lung squamous cell carcinoma
# E-MTAB-13526 | P11 and P19 | paired tumor and adjacent tissue
#
# Source this file to load the functions. See README.md for the input
# layout and run order. No packages or data are installed on sourcing.
# Run each stage from the project directory. Each writes a session record.

global_types <- c(
  "Monocytes", "DCs", "Macrophages", "Neutrophils", "Mast cells",
  "NK cells", "T cells", "B cells", "Epithelial cells"
)
dc_types <- c("cDC2", "mo-DC2", "cDC1", "pDC", "matDC", "Cycling cDC2")

# Labels are specific to the original clustering. Check markers if cluster
# numbers change following a rerun or a change of analysis environment.

cluster2celltype <- c(
  "0"  = "Monocytes",
  "1"  = "T cells",
  "2"  = "Macrophages",
  "3"  = "DCs",
  "4"  = "T cells",
  "5"  = "B cells",
  "6"  = "NK cells",
  "7"  = "Epithelial cells",
  "8"  = "Monocytes",
  "9"  = "Macrophages",
  "10" = "Neutrophils",
  "11" = "DCs",
  "12" = "T cells",
  "13" = "B cells",
  "14" = "Mast cells",
  "15" = "Epithelial cells",
  "16" = "Monocytes",
  "17" = "DCs",
  "18" = "Macrophages",
  "19" = "NK cells",
  "20" = "Mast cells",
  "21" = "Epithelial cells",
  "22" = "T cells"
)

dc_cluster2subtype <- c(
  "0" = "cDC2",
  "1" = "mo-DC2",
  "2" = "cDC2",
  "3" = "cDC1",
  "4" = "pDC",
  "5" = "matDC",
  "6" = "Cycling cDC2",
  "7" = "Unassigned"
)

validate_labels <- function(ids, mapping, allowed) {
  ids <- as.character(ids)
  if (anyNA(ids) || anyDuplicated(names(mapping)) ||
      !setequal(unique(ids), names(mapping)) || !all(mapping %in% allowed)) {
    stop("Cluster IDs or labels differ from the mapping. Check marker tables before annotating.")
  }
  unname(mapping[ids])
}

sample_metadata <- function(cell_names) {
  if (anyDuplicated(cell_names) || !all(grepl("^P(11|19)_[TB][12]_.+$", cell_names))) {
    stop("Expected unique prefixed barcodes, e.g. P11_T1_AAAC-1.")
  }
  sample_id <- sub("^([^_]+_[^_]+)_.*$", "\\1", cell_names)
  data.frame(
    Sample = sample_id,
    Patient = sub("_.*$", "", sample_id),
    Sample_Origin = ifelse(grepl("_T[12]$", sample_id), "Tumor", "Normal"),
    FACS = ifelse(grepl("1$", sample_id), "CD45+", "CD235a-"),
    row.names = cell_names, stringsAsFactors = FALSE, check.names = FALSE
  )
}

# Run this in the original R environment to check installed package versions.
# A new environment describes only that installation.
package_versions <- function() {
  pkgs <- c("Seurat", "SeuratObject", "Matrix", "dplyr", "tidyr", "ggplot2",
            "patchwork", "scales", "irGSEA", "AUCell", "UCell", "singscore",
            "GSVA", "ComplexHeatmap", "CellChat", "future", "monocle",
            "Biobase", "VGAM", "DDRTree", "igraph")
  versions <- vapply(pkgs, function(pkg) {
    tryCatch(as.character(utils::packageVersion(pkg)), error = function(e) NA_character_)
  }, character(1))
  data.frame(package = c("R", pkgs), version = c(as.character(getRversion()), unname(versions)))
}

# Record the environment of this run, including the packages loaded here.
record_session <- function(stage) {
  capture.output(sessionInfo(), file = paste0("sessionInfo_", stage, ".txt"))
  write.table(package_versions(), paste0("versions_", stage, ".tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
}

enter_results <- function(out_dir) {
  if (!dir.exists(out_dir) && !dir.create(out_dir, recursive = TRUE)) {
    stop("Cannot create output directory: ", out_dir)
  }
  setwd(out_dir)
}

read_stage <- function(path) {
  if (!file.exists(path)) stop("Missing input from an earlier stage: ", path)
  readRDS(path)
}

# Print explicitly so that plots are also saved in non-interactive sessions.
draw_pdf <- function(file, width, height, plot) {
  grDevices::pdf(file, width = width, height = height)
  on.exit(grDevices::dev.off(), add = TRUE)
  obj <- force(plot)
  if (inherits(obj, c("Heatmap", "HeatmapList"))) {
    ComplexHeatmap::draw(obj)
  } else if (inherits(obj, c("ggplot", "patchwork", "gg", "trellis"))) {
    print(obj)
  } else if (inherits(obj, c("grob", "gTree", "gtable"))) {
    grid::grid.draw(obj)
  }
  invisible(NULL)
}

# 1. Global clustering and cell-type annotation (Figure 1) -----------------
read_sample <- function(dir, prefix) {
  mat <- Seurat::Read10X(data.dir = dir)
  if (is.list(mat)) {
    if (!"Gene Expression" %in% names(mat)) stop("Missing Gene Expression matrix: ", dir)
    mat <- mat[["Gene Expression"]]
  }
  colnames(mat) <- paste0(prefix, "_", colnames(mat))
  mat
}

run_global <- function(data_dir = "data", out_dir = "results") {
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)

  data_dir <- normalizePath(data_dir, mustWork = TRUE)
  old <- enter_results(out_dir)
  on.exit(setwd(old), add = TRUE)

  # Two patients, two tissue sources and two sorting fractions.
  T11 <- read_sample(file.path(data_dir, "T", "P11-T1"), "P11_T1")
  T19 <- read_sample(file.path(data_dir, "T", "P19-T1"), "P19_T1")
  B11 <- read_sample(file.path(data_dir, "B", "P11-B1"), "P11_B1")
  B19 <- read_sample(file.path(data_dir, "B", "P19-B1"), "P19_B1")

  T12 <- read_sample(file.path(data_dir, "T", "P11-T2"), "P11_T2")
  T22 <- read_sample(file.path(data_dir, "T", "P19-T2"), "P19_T2")
  B12 <- read_sample(file.path(data_dir, "B", "P11-B2"), "P11_B2")
  B22 <- read_sample(file.path(data_dir, "B", "P19-B2"), "P19_B2")

  matrices <- list(T11, T19, T12, T22, B11, B19, B12, B22)
  if (!all(vapply(matrices, function(x) identical(rownames(x), rownames(T11)), logical(1)))) {
    stop("Input gene names and row order must match across all eight matrices.")
  }

  TOTAL <- cbind(T11, T19, T12, T22, B11, B19, B12, B22)
  if (anyDuplicated(colnames(TOTAL))) stop("Duplicate cell barcode within a sample.")

  TOTAL <- TOTAL[, Matrix::colSums(TOTAL) != 0, drop = FALSE]

  rm(matrices, T11, T19, T12, T22, B11, B19, B12, B22)

  # Retain both original filters. The creation threshold of 200 features
  # is stricter than the subsequent >180 feature filter. No doublet removal.
  pbmc <- CreateSeuratObject(
    counts = TOTAL,
    min.cells = 3,
    min.features = 200
  )

  pbmc <- AddMetaData(pbmc, metadata = sample_metadata(colnames(pbmc)))
  print(table(pbmc$Sample_Origin, pbmc$Sample))
  rm(TOTAL)

  pbmc[["percent.mt"]] <- PercentageFeatureSet(pbmc, pattern = "^MT-")

  p_qc <- VlnPlot(
    pbmc,
    features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
    ncol = 3, pt.size = 0, group.by = "Sample"
  )

  ggsave("QC_by_sample.pdf", p_qc, width = 12, height = 5)

  pbmc <- subset(
    pbmc,
    subset = nFeature_RNA > 180 &
             nFeature_RNA < 6000 &
             nCount_RNA < 100000 &
             percent.mt < 20
  )

  if (length(unique(pbmc$Sample)) != 8L) stop("At least one sample has no cells after QC.")
  print(table(pbmc$Sample_Origin, pbmc$Sample))
  message("Retained ", ncol(pbmc), " cells and ", nrow(pbmc), " RNA features.")

  # RNA normalization, variable features and graph-based clustering.
  pbmc <- NormalizeData(
    pbmc,
    normalization.method = "LogNormalize",
    scale.factor = 10000
  )

  pbmc <- FindVariableFeatures(
    pbmc,
    selection.method = "vst",
    nfeatures = 2000
  )

  pbmc <- ScaleData(pbmc)
  pbmc <- RunPCA(pbmc, npcs = 50, verbose = FALSE)

  pcs <- 1:40

  pbmc <- FindNeighbors(pbmc, reduction = "pca", dims = pcs)
  pbmc <- FindClusters(pbmc, resolution = 0.5)
  pbmc <- RunUMAP(pbmc, reduction = "pca", dims = pcs)

  # Cluster UMAP and marker heatmap.
  p_umap_cluster <- UMAPPlot(
    pbmc,
    group.by = "seurat_clusters",
    label = TRUE,
    repel = TRUE,
    pt.size = 1
  ) +
    scale_y_reverse() +
    labs(title = "")

  ggsave("Fig1A_UMAP_23clusters.pdf", p_umap_cluster, width = 6, height = 5)

  Idents(pbmc) <- "seurat_clusters"

  pbmc.markers <- FindAllMarkers(
    pbmc,
    only.pos = TRUE,
    min.pct = 0.25,
    logfc.threshold = 0.25
  )

  sig.markers <- pbmc.markers %>%
    dplyr::filter(p_val_adj < 0.05, avg_log2FC > 0.25)

  write.table(
    sig.markers,
    file = "global_cluster_markers.tsv",
    sep = "\t", row.names = FALSE, quote = FALSE
  )

  top5 <- sig.markers %>%
    group_by(cluster) %>%
    slice_max(order_by = avg_log2FC, n = 5) %>%
    ungroup()

  heat_genes <- unique(c(top5$gene, "FCN1", "CLEC10A", "MARCO", "MRC1",
                         "FCGR3B", "CPA3", "NKG7", "CD3D", "CD79A", "EPCAM", "KRT18"))
  heat_genes <- union(VariableFeatures(pbmc), intersect(heat_genes, rownames(pbmc)))
  pbmc <- ScaleData(pbmc, features = heat_genes, verbose = FALSE)
  p_heatmap_cluster <- DoHeatmap(
    pbmc,
    features = unique(top5$gene),
    group.by = "seurat_clusters",
    label = FALSE
  )

  ggsave("Fig1B_marker_heatmap.pdf", p_heatmap_cluster, width = 10, height = 6)

  pbmc$celltype <- factor(
    validate_labels(pbmc$seurat_clusters, cluster2celltype, global_types),
    levels = global_types
  )
  print(table(pbmc$celltype))
  write.table(data.frame(cluster = names(cluster2celltype), celltype = unname(cluster2celltype)),
              "global_cluster_to_type.tsv", sep = "\t", row.names = FALSE, quote = FALSE)

  markers_global <- c(
    "FCN1",
    "CLEC10A",
    "MARCO", "MRC1",
    "FCGR3B",
    "CPA3",
    "NKG7",
    "CD3D",
    "CD79A",
    "EPCAM", "KRT18"
  )

  p_marker_heat <- DoHeatmap(
    pbmc,
    features = intersect(markers_global, rownames(pbmc)),
    group.by = "celltype",
    label = FALSE
  )

  ggsave("Fig1C_celltype_marker_heatmap.pdf", p_marker_heat, width = 8, height = 5)

  p_dot <- DotPlot(
    pbmc,
    features = intersect(markers_global, rownames(pbmc)),
    group.by = "celltype"
  ) + RotatedAxis() + coord_flip()
  ggsave("global_marker_dotplot.pdf", p_dot, width = 8, height = 5)

  # Cell-type maps, split and pooled.
  p_umap_celltype <- DimPlot(
    pbmc,
    reduction = "umap",
    group.by = "celltype",
    split.by = "Sample_Origin",
    ncol = 2,
    label = TRUE,
    repel = TRUE,
    pt.size = 0.5
  ) +
    labs(title = "")

  ggsave("Fig1D_UMAP_celltype_Normal_Tumor.pdf", p_umap_celltype, width = 10, height = 5)

  p_combined <- DimPlot(
    pbmc,
    reduction = "umap",
    group.by = "celltype",
    label = TRUE,
    repel = TRUE,
    pt.size = 1
  ) + scale_y_reverse() + labs(title = "")

  ggsave("Fig1D_UMAP_celltype_combined.pdf", p_combined, width = 6, height = 5)

  saveRDS(pbmc, "NSCLC_global_annotated.rds")

  record_session("global")
  invisible(NULL)
}

# 2. DC subclustering, markers and tissue composition (Figure 3) ----------

run_dc <- function(out_dir = "results") {
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(patchwork)

  old <- enter_results(out_dir)
  on.exit(setwd(old), add = TRUE)
  pbmc <- read_stage("NSCLC_global_annotated.rds")

  DC <- subset(pbmc, subset = celltype == "DCs")
  DC <- JoinLayers(DC, assay = "RNA")

  message("DCs before subtype filtering: ", ncol(DC))

  DC <- NormalizeData(
    DC,
    normalization.method = "LogNormalize",
    scale.factor = 10000
  )
  DC <- FindVariableFeatures(DC, selection.method = "vst", nfeatures = 2000)
  DC <- ScaleData(DC)
  DC <- RunPCA(DC, npcs = 50, verbose = FALSE)

  dc_dims <- 1:30
  dc_res  <- 0.5

  DC <- FindNeighbors(DC, reduction = "pca", dims = dc_dims)
  DC <- FindClusters(DC, resolution = dc_res)
  DC <- RunUMAP(DC, reduction = "pca", dims = dc_dims)

  # Display the DC clusters and calculate markers before applying labels.
  p_DC_cluster <- DimPlot(
    DC,
    reduction = "umap",
    group.by = "seurat_clusters",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.8
  ) + labs(title = "")

  ggsave("Fig3A_DC_8clusters_UMAP.pdf", p_DC_cluster, width = 5.5, height = 4.5)

  Idents(DC) <- "seurat_clusters"

  DC.markers <- FindAllMarkers(
    DC,
    only.pos = TRUE,
    min.pct = 0.25,
    logfc.threshold = 0.25
  )

  write.table(
    DC.markers,
    "DC_cluster_markers.tsv",
    sep = "\t", row.names = FALSE, quote = FALSE
  )

  top5_DC <- DC.markers %>%
    group_by(cluster) %>%
    slice_max(order_by = avg_log2FC, n = 5) %>%
    ungroup()

  DC <- ScaleData(DC, features = union(VariableFeatures(DC), top5_DC$gene), verbose = FALSE)
  p_DC_heat <- DoHeatmap(
    DC,
    features = unique(top5_DC$gene),
    group.by = "seurat_clusters",
    label = FALSE
  )

  ggsave("Fig3B_DC_marker_heatmap.pdf", p_DC_heat, width = 8, height = 5)

  DC$dc_subtype_raw <- validate_labels(
    DC$seurat_clusters, dc_cluster2subtype, c(dc_types, "Unassigned")
  )
  write.table(data.frame(cluster = names(dc_cluster2subtype), subtype = unname(dc_cluster2subtype)),
              "DC_all_cluster_labels.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
  DC <- subset(DC, subset = dc_subtype_raw != "Unassigned")
  DC$dc_subtype <- factor(DC$dc_subtype_raw, levels = dc_types)
  print(table(DC$seurat_clusters, DC$dc_subtype))
  saveRDS(DC, "DCs_annotated.rds")

  # UMAP and canonical markers for the six DC subtypes.
  p_DC_subtype <- DimPlot(
    DC,
    reduction = "umap",
    group.by = "dc_subtype",
    label = TRUE,
    repel = TRUE,
    pt.size = 0.8
  ) + labs(title = "")

  ggsave("Fig3C_DC_subtype_UMAP.pdf", p_DC_subtype, width = 5.5, height = 4.5)

  dc_markers <- c(
    "CD1C", "CD1E", "CLEC10A", "FCER1A",
    "CD14", "FCGR3A", "CD163", "MRC1",
    "XCR1", "CLEC9A", "BATF3", "IRF8",
    "LILRA4", "IL3RA", "GZMB", "TCF4",
    "CCR7", "LAMP3", "CD83",
    "MKI67", "TOP2A", "CENPF"
  )
  dc_markers <- intersect(dc_markers, rownames(DC))

  p_DC_dot <- DotPlot(
    DC,
    features = dc_markers,
    group.by = "dc_subtype"
  ) + RotatedAxis() + coord_flip()

  ggsave("Fig3D_DC_subtype_dotplot.pdf", p_DC_dot, width = 6, height = 5)

  # Pooled cell proportions are descriptive. The biological sample size is two.
  meta_dc <- DC@meta.data
  prop_tab <- prop.table(
    table(meta_dc$Sample_Origin, meta_dc$dc_subtype),
    margin = 1
  )

  prop_df <- as.data.frame(prop_tab)
  colnames(prop_df) <- c("Group", "dc_subtype", "Freq")

  write.csv(prop_df, "DC_subtype_proportions.csv", row.names = FALSE)

  p_DC_prop <- ggplot(prop_df, aes(x = Group, y = Freq, fill = dc_subtype)) +
    geom_col(width = 0.7) +
    scale_y_continuous(labels = scales::percent_format()) +
    labs(
      x = NULL, y = "Ratio",
      fill = "celltype",
      title = "DC subtype composition (descriptive)"
    ) +
    theme_bw(base_size = 12) +
    theme(
      axis.text = element_text(size = 11),
      axis.title = element_text(size = 12),
      legend.position = "right"
    )

  ggsave("Fig3E_DC_subtype_proportion.pdf", p_DC_prop, width = 4.5, height = 4.5)

  # Marker expression by subtype and tissue.
  features_3F <- c("AQP9", "SPP1", "IL10RA", "TGFBI")
  features_3F <- intersect(features_3F, rownames(DC))

  df_vln <- FetchData(
    DC,
    vars = c(features_3F, "dc_subtype", "Sample_Origin")
  )

  df_vln_long <- df_vln %>%
    tidyr::pivot_longer(
      cols = all_of(features_3F),
      names_to = "gene",
      values_to = "expression"
    )

  p_DC_vln <- ggplot(
    df_vln_long,
    aes(x = dc_subtype, y = expression, fill = dc_subtype)
  ) +
    geom_violin(scale = "width", trim = TRUE, linewidth = 0.2) +
    facet_grid(gene ~ Sample_Origin, scales = "free_y") +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
      axis.text.y = element_text(size = 10),
      axis.title = element_text(size = 12),
      strip.text = element_text(face = "bold", size = 11),
      legend.position = "none"
    ) +
    labs(x = "DC subtype", y = "Expression")

  ggsave("Fig3F_DC_violin.pdf", p_DC_vln, width = 7.5, height = 6)

  p_DC_feature <- FeaturePlot(
    DC,
    features = features_3F,
    reduction = "umap",
    ncol = 2,
    pt.size = 0.4,
    order = TRUE
  ) &
    scale_color_gradient(low = "grey90", high = "#5B2C83")

  ggsave("Fig3G_DC_featureplot.pdf", p_DC_feature, width = 7, height = 6)

  write.table(
    as.data.frame(table(DC$seurat_clusters, DC$dc_subtype)),
    "DC_cluster_to_subtype_mapping.tsv",
    sep = "\t", row.names = FALSE, quote = FALSE
  )

  record_session("dc")
  invisible(NULL)
}

# 3. Hallmark enrichment across cell types or DC subtypes -----------------

read_gmt <- function(file) {
  rows <- readLines(file, warn = FALSE)
  parts <- strsplit(rows[nzchar(trimws(rows))], "\t", fixed = TRUE)
  if (!length(parts) || any(lengths(parts) < 3L)) stop("Invalid GMT file.")
  genesets <- lapply(parts, function(row) {
    genes <- row[-(1:2)]
    genes[nzchar(genes)]
  })
  names(genesets) <- vapply(parts, function(row) row[1], character(1))
  genesets
}

run_enrichment <- function(scope = c("global", "dc"),
                           gmt = "data/h.all.v2025.1.Hs.symbols.gmt",
                           out_dir = "results", multi_method_barplot = TRUE) {
  library(Seurat)
  library(ggplot2)
  library(irGSEA)
  scope <- match.arg(scope)
  gmt <- normalizePath(gmt, mustWork = TRUE)
  old <- enter_results(out_dir)
  on.exit(setwd(old), add = TRUE)
  input <- if (scope == "dc") "DCs_annotated.rds" else "NSCLC_global_annotated.rds"
  group_field <- if (scope == "dc") "dc_subtype" else "celltype"
  obj <- read_stage(input)
  prefix <- paste0("irGSEA_", scope, "_")
  methods_used <- c("AUCell", "UCell", "singscore", "ssgsea", "JASMINE")

  all_genesets <- read_gmt(gmt)
  hallmark_list <- all_genesets[grep("^HALLMARK_", names(all_genesets))]
  if (!length(hallmark_list)) stop("No HALLMARK_ gene sets in the GMT file.")
  rm(all_genesets)

  scored <- irGSEA.score(
    object = obj,
    assay = "RNA",
    slot = "counts",
    seeds = 123,
    ncores = 1,
    min.cells = 3,
    min.feature = 0,
    custom = TRUE,
    geneset = hallmark_list,
    msigdb = FALSE,
    species = "Homo sapiens",
    category = "H",
    subcategory = NULL,
    geneid = "symbol",
    method = methods_used,
    aucell.MaxRank = NULL,
    ucell.MaxRank = NULL,
    kcdf = "Gaussian"
  )

  # The heatmap and individual pathway plots use AUCell.
  result.dge <- irGSEA.integrate(object = scored, group.by = group_field,
                                 metadata = NULL, col.name = NULL, method = "AUCell")
  saveRDS(result.dge, paste0(prefix, "AUCell.rds"))
  draw_pdf(paste0(prefix, "heatmap.pdf"), 11, 9, irGSEA.heatmap(
    object = result.dge, method = "AUCell", top = 50, show.geneset = NULL
  ))

  # Use the spelling of each feature stored by the installed Seurat version.
  sets <- rownames(scored[["AUCell"]])
  find_set <- function(gs) sets[gsub("_", "-", sets, fixed = TRUE) == gs]
  coagulation <- find_set("HALLMARK-COAGULATION")
  if (length(coagulation)) {
    draw_pdf(paste0(prefix, "coagulation_ridge.pdf"), 8, 6, irGSEA.ridgeplot(
      object = scored, method = "AUCell", group.by = group_field, show.geneset = coagulation[1]
    ))
  }
  oxphos <- find_set("HALLMARK-OXIDATIVE-PHOSPHORYLATION")
  if (length(oxphos)) {
    draw_pdf(paste0(prefix, "oxidative_phosphorylation_density.pdf"), 8, 7,
             irGSEA.densityheatmap(
               object = scored, method = "AUCell", group.by = group_field,
               show.geneset = oxphos[1], cluster.levels = NULL
             ))
  }

  # The five-method bar plot needs a separate result containing all five scores.
  if (multi_method_barplot) {
    result.all <- irGSEA.integrate(object = scored, group.by = group_field, method = methods_used)
    saveRDS(result.all, paste0(prefix, "integrated.rds"))
    draw_pdf(paste0(prefix, "barplot.pdf"), 11, 7, irGSEA.barplot(
      object = result.all, method = methods_used
    ))
  }

  # Optional grouping for an input object that already contains smoking status.
  if ("Smoking_group" %in% colnames(scored[[]]) &&
      length(unique(na.omit(scored$Smoking_group))) > 1L) {
    result.dge2 <- irGSEA.integrate(object = scored, group.by = "Smoking_group", method = "AUCell")
    draw_pdf(paste0(prefix, "smoking.pdf"), 11, 9, irGSEA.heatmap(
      object = result.dge2, method = "AUCell", top = 50, show.geneset = NULL
    ))
  }
  record_session(paste0("irGSEA_", scope))
  invisible(NULL)
}

# 4. CellChat analysis of DC subsets and T cells --------------------------

match_dc_labels <- function(all_ids, major_types, dc_ids, subtypes) {
  labels <- as.character(major_types)
  ix <- match(dc_ids, all_ids)
  if (length(labels) != length(all_ids) || anyDuplicated(all_ids) ||
      length(subtypes) != length(dc_ids) || anyNA(ix) || anyDuplicated(ix) ||
      !all(labels[ix] %in% "DCs") || !all(as.character(subtypes) %in% dc_types)) {
    stop("DC barcodes or labels do not match the global Seurat object.")
  }
  labels[ix] <- as.character(subtypes)
  labels
}

run_cellchat <- function(out_dir = "results", workers = 8L, bubble_threshold = NULL) {
  library(Seurat)
  library(CellChat)
  library(patchwork)
  library(dplyr)
  library(future)
  library(ggplot2)

  old <- enter_results(out_dir)
  on.exit(setwd(old), add = TRUE)
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan("multisession", workers = workers)
  if (!is.null(bubble_threshold)) {
    stopifnot(is.numeric(bubble_threshold), length(bubble_threshold) == 1L,
              is.finite(bubble_threshold), bubble_threshold > 0, bubble_threshold <= 1)
  }

  # Map the retained DCs back to their barcodes in the full object.
  seu <- read_stage("NSCLC_global_annotated.rds")
  dc <- read_stage("DCs_annotated.rds")
  seu <- JoinLayers(seu, assay = "RNA")
  seu$group <- as.character(seu$Sample_Origin)
  seu$cell_for_cc <- match_dc_labels(colnames(seu), seu$celltype, colnames(dc), dc$dc_subtype)
  dc_subtypes <- dc_types
  rm(dc)

  keep_types <- c(dc_subtypes, "T cells")
  seu_cc <- subset(seu, cells = colnames(seu)[seu$cell_for_cc %in% keep_types])
  seu_cc$cell_for_cc <- factor(seu_cc$cell_for_cc, levels = keep_types)

  print(table(seu_cc$cell_for_cc, seu_cc$group))

  seu_cc$cell_for_cc <- droplevels(seu_cc$cell_for_cc)
  rm(seu)

  # Infer secreted signaling separately in the two tissues.
  make_cellchat <- function(obj, group_label) {
    cells <- colnames(obj)[obj$group == group_label]
    if (!length(cells)) stop("No cells in group ", group_label)
    sub_obj <- subset(obj, cells = cells)
    sub_obj <- JoinLayers(sub_obj, assay = "RNA")

    meta <- sub_obj@meta.data
    meta$labels <- droplevels(factor(sub_obj$cell_for_cc))

    data.input <- GetAssayData(sub_obj, assay = "RNA", layer = "data")

    cellchat <- createCellChat(
      object = data.input,
      meta = meta,
      group.by = "labels"
    )

    CellChatDB.use <- subsetDB(CellChatDB.human, search = "Secreted Signaling")
    cellchat@DB <- CellChatDB.use

    cellchat <- subsetData(cellchat)
    cellchat <- identifyOverExpressedGenes(cellchat)
    cellchat <- identifyOverExpressedInteractions(cellchat)

    cellchat <- computeCommunProb(cellchat, raw.use = TRUE, population.size = TRUE)
    cellchat <- filterCommunication(cellchat, min.cells = 10)
    cellchat <- computeCommunProbPathway(cellchat)
    cellchat <- aggregateNet(cellchat)
    cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

    cellchat
  }

  cellchat.Normal <- make_cellchat(seu_cc, "Normal")
  cellchat.Tumor  <- make_cellchat(seu_cc, "Tumor")

  saveRDS(cellchat.Normal, "cellchat.Normal.rds")
  saveRDS(cellchat.Tumor,  "cellchat.Tumor.rds")

  object.list <- list(Normal = cellchat.Normal, Tumor = cellchat.Tumor)
  cellchat_merged <- mergeCellChat(object.list, add.names = names(object.list))
  saveRDS(cellchat_merged, "cellchat_merged_DC_T.rds")

  # Save the TGFb ligand-receptor pairs and pathway probabilities by tissue.
  tgfb_pairs <- function(object, tissue) {
    if (length(dim(object@netP$prob)) != 3L || !"TGFb" %in% dimnames(object@netP$prob)[[3]]) {
      message("TGFb signaling not detected in ", tissue)
      return(data.frame(source = character(), target = character(),
                        ligand = character(), receptor = character(),
                        prob = numeric(), pval = numeric()))
    }
    probabilities <- object@netP$prob[, , "TGFb"]
    write.csv(as.data.frame.table(probabilities), paste0("TGFb_prob_", tissue, ".csv"),
              row.names = FALSE)
    subsetCommunication(object, slot.name = "net", signaling = "TGFb")
  }
  df_tgfb_tumor <- tgfb_pairs(cellchat.Tumor, "Tumor")
  df_tgfb_normal <- tgfb_pairs(cellchat.Normal, "Normal")

  write.csv(df_tgfb_tumor,  "TGFb_communication_Tumor.csv",  row.names = FALSE)
  write.csv(df_tgfb_normal, "TGFb_communication_Normal.csv", row.names = FALSE)

  # Keep the two predicted directions separate.
  lr_dc_to_t <- df_tgfb_tumor %>%
    dplyr::filter(source == "mo-DC2", target == "T cells") %>%
    dplyr::select(source, target, ligand, receptor, prob, pval)

  lr_t_to_dc <- df_tgfb_tumor %>%
    dplyr::filter(source == "T cells", target == "mo-DC2") %>%
    dplyr::select(source, target, ligand, receptor, prob, pval)

  write.csv(lr_dc_to_t, "LR_moDC2_to_Tcells_TGFb.csv", row.names = FALSE)
  write.csv(lr_t_to_dc, "LR_Tcells_to_moDC2_TGFb.csv", row.names = FALSE)

  # NULL preserves the installed CellChat bubble-plot threshold.
  tumor_bubble <- function(from, to, title, filename) {
    pairs <- df_tgfb_tumor
    ok <- pairs$source %in% from & pairs$target %in% to
    if (!is.null(bubble_threshold)) ok <- ok & pairs$pval < bubble_threshold
    if (!any(ok, na.rm = TRUE)) {
      message("No qualifying interactions for ", title)
      return(invisible(NULL))
    }
    args <- list(object = cellchat.Tumor, sources.use = from, targets.use = to,
                 signaling = "TGFb", remove.isolate = TRUE, angle.x = 45,
                 font.size = 10)
    if (!is.null(bubble_threshold)) args$thresh <- bubble_threshold
    plot <- do.call(netVisual_bubble, args) + ggtitle(title)
    ggsave(filename, plot, width = 5, height = 5)
  }
  present <- intersect(dc_subtypes, levels(cellchat.Tumor@idents))
  tumor_bubble(present, "T cells", "Tumor: DC subsets -> T cells (TGFb)",
               "TGFb_DC_to_T_Tumor.pdf")
  tumor_bubble("T cells", present, "Tumor: T cells -> DC subsets (TGFb)",
               "TGFb_T_to_DC_Tumor.pdf")

  if (nrow(df_tgfb_tumor)) {
    draw_pdf("TGFb_heatmap_Tumor.pdf", 6, 5, netVisual_heatmap(
      cellchat.Tumor, signaling = "TGFb", measure = "weight", color.heatmap = "Reds"
    ))
  }
  if (any(df_tgfb_tumor$source %in% present & df_tgfb_tumor$target == "T cells")) {
    draw_pdf("TGFb_chord_Tumor.pdf", 7, 6, netVisual_chord_gene(
      cellchat.Tumor, sources.use = present, targets.use = "T cells",
      signaling = "TGFb", lab.cex = 0.7, legend.pos.x = 10
    ))
  }

  # The merged weight comparison covers all secreted signaling pathways.
  # Use the tissue-specific probability tables for the TGFb comparison.
  if (identical(dimnames(cellchat.Normal@net$weight), dimnames(cellchat.Tumor@net$weight))) {
    draw_pdf("communication_strength_Normal_vs_Tumor.pdf", 8, 5, netVisual_heatmap(
      cellchat_merged, measure = "weight", comparison = c(1, 2)
    ))
  } else {
    message("Cell groups differ by tissue. Skipping the merged weight heatmap.")
  }
  record_session("cellchat")
  invisible(NULL)
}

# 5. DC pseudotime analysis with Monocle 2 (Figure 6) ---------------------

run_pseudotime <- function(out_dir = "results", cores = 4L, root_state = NULL,
                           expression_layer = "data") {
  library(Seurat)
  library(monocle)
  library(dplyr)
  library(ggplot2)

  old <- enter_results(out_dir)
  on.exit(setwd(old), add = TRUE)
  dc <- read_stage("DCs_annotated.rds")
  dc <- JoinLayers(dc, assay = "RNA")
  dc$celltype <- factor(as.character(dc$dc_subtype), levels = dc_types)
  if (anyNA(dc$celltype)) stop("Missing or unrecognized DC subtype.")
  print(table(dc$celltype))

  # The original analysis script selected the normalized RNA data layer.
  # Changing expression_layer to "counts" changes the model input.
  expr_mat <- GetAssayData(dc, assay = "RNA", layer = expression_layer)
  expr_mat <- as(expr_mat, "sparseMatrix")

  feature_ann <- data.frame(
    gene_id = rownames(expr_mat),
    gene_short_name = rownames(expr_mat),
    row.names = rownames(expr_mat)
  )
  exp_fd <- new("AnnotatedDataFrame", data = feature_ann)

  sample_ann <- dc@meta.data
  sample_ann$celltype <- factor(sample_ann$celltype, levels = dc_types)
  exp_pd <- new("AnnotatedDataFrame", data = sample_ann)

  dds <- newCellDataSet(
    expr_mat,
    phenoData = exp_pd,
    featureData = exp_fd,
    lowerDetectionLimit = 0.5,
    expressionFamily = VGAM::negbinomial.size()
  )

  rm(expr_mat, feature_ann, exp_fd, exp_pd)
  gc()

  dds <- estimateSizeFactors(dds)
  dds <- estimateDispersions(dds, cores = cores)
  dds <- detectGenes(dds, min_expr = 0.1)

  # DC subtype markers define the ordering genes.
  Idents(dc) <- "celltype"
  dc_markers <- FindAllMarkers(
    dc,
    only.pos = TRUE,
    min.pct = 0.1,
    logfc.threshold = 0.25
  )

  ordering_genes <- dc_markers %>%
    dplyr::filter(p_val_adj < 0.05, avg_log2FC > 0.25) %>%
    dplyr::pull(gene) %>%
    unique()

  ordering_genes <- intersect(ordering_genes, rownames(dds))

  if (!length(ordering_genes)) stop("No ordering genes pass the marker filters.")
  dds <- setOrderingFilter(dds, ordering_genes)

  draw_pdf("Fig6_ordering_genes.pdf", 6, 4, plot_ordering_genes(dds))

  rm(dc_markers)
  gc()

  dds <- reduceDimension(
    dds,
    reduction_method = "DDRTree",
    max_components = 2,
    norm_method = "log"
  )

  dds <- orderCells(dds)

  draw_pdf("Fig6_check_State.pdf", 6, 5,
           plot_cell_trajectory(dds, color_by = "State") +
             scale_x_reverse() +
             labs(title = "Inferred DC differentiation trajectory") +
             theme_bw(base_size = 12) +
             theme(axis.text = element_text(size = 11), axis.title = element_text(size = 12)))
  # Keep the initial ordering unless a root state is provided.
  if (!is.null(root_state)) dds <- orderCells(dds, root_state = root_state)

  saveRDS(dds, "DCs_monocle2.rds")

  pdata <- Biobase::pData(dds)
  pdata <- pdata[colnames(dc), , drop = FALSE]
  dc$Pseudotime <- pdata$Pseudotime
  dc$State <- pdata$State
  saveRDS(dc, "DCs_with_pseudotime.rds")

  # Trajectory views by pseudotime and DC subtype.
  p_pseudotime <- plot_cell_trajectory(
    dds,
    show_branch_points = FALSE,
    color_by = "Pseudotime"
  ) +
    scale_x_reverse() +
    scale_y_reverse() +
    labs(
      title = "Inferred DC differentiation trajectory",
      x = "Component 1",
      y = "Component 2"
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 13),
      axis.text = element_text(size = 11),
      axis.title = element_text(size = 12),
      legend.position = "right"
    )

  ggsave("Fig6_Pseudotime.pdf", p_pseudotime, width = 6, height = 4.5)

  p_celltype <- plot_cell_trajectory(
    dds,
    color_by = "celltype",
    show_branch_points = FALSE
  ) +
    scale_x_reverse() +
    scale_y_reverse() +
    labs(
      title = "Inferred DC differentiation trajectory",
      x = "Component 1",
      y = "Component 2"
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 13),
      axis.text = element_text(size = 11),
      axis.title = element_text(size = 12),
      legend.position = "right"
    )

  ggsave("Fig6_celltype.pdf", p_celltype, width = 6.5, height = 4.5)

  p_celltype_facet <- plot_cell_trajectory(
    dds,
    color_by = "celltype",
    cell_size = 2,
    show_tree = TRUE,
    show_branch_points = FALSE,
    show_backbone = TRUE
  ) +
    scale_x_reverse() +
    scale_y_reverse() +
    facet_wrap(~ celltype, ncol = 3) +
    labs(title = "Inferred DC differentiation trajectory") +
    theme_bw(base_size = 12) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = 11),
      axis.text = element_text(size = 10.5),
      axis.title = element_text(size = 12),
      legend.position = "none"
    )

  ggsave("Fig6_celltype_facet.pdf", p_celltype_facet, width = 8, height = 6)

  key_genes <- c("TGFB1", "TGFBI")
  key_genes <- intersect(key_genes, rownames(dds))
  if (!length(key_genes)) stop("Neither TGFB1 nor TGFBI is present in the RNA assay.")

  p_tgfb_traj <- plot_cell_trajectory(
    dds,
    use_color_gradient = TRUE,
    markers = key_genes,
    show_branch_points = FALSE
  ) +
    scale_x_reverse() +
    scale_y_reverse() +
    labs(title = "TGFB1 and TGFBI along the inferred DC differentiation trajectory") +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5, size = 12),
      axis.text = element_text(size = 11),
      axis.title = element_text(size = 12),
      strip.text = element_text(face = "bold", size = 11)
    )

  ggsave("Fig6_TGFB1_TGFBI_trajectory.pdf", p_tgfb_traj, width = 7, height = 4.5)

  p_tgfb_pseudotime <- plot_genes_in_pseudotime(
    dds[key_genes, ],
    color_by = "celltype",
    ncol = 2
  ) +
    labs(x = "Pseudotime", y = "Expression") +
    theme_bw(base_size = 12) +
    theme(
      axis.text = element_text(size = 11),
      axis.title = element_text(size = 12),
      strip.text = element_text(face = "bold", size = 11),
      legend.position = "right"
    )

  ggsave("Fig6_TGFB1_TGFBI_pseudotime.pdf", p_tgfb_pseudotime, width = 7, height = 4.8)

  tgfb_genes <- c("TGFB1", "TGFBI", "TGFBR1", "TGFBR2", "IL10RA", "AQP9", "SPP1")
  tgfb_genes <- intersect(tgfb_genes, rownames(dds))

  if (length(tgfb_genes) >= 2L) {
    draw_pdf("Fig6_TGFb_related_pseudotime_heatmap.pdf", 5.5, 4.5,
             plot_pseudotime_heatmap(
               dds[tgfb_genes, ], num_clusters = 2, show_rownames = TRUE,
               cores = cores, return_heatmap = FALSE,
               hmcols = colorRampPalette(c("navy", "white", "firebrick3"))(100)
             ))
  }

  # Descriptive cell-level correlations with normalized RNA expression.
  expr_key <- t(as.matrix(GetAssayData(dc, assay = "RNA", layer = "data")[key_genes, , drop = FALSE]))
  cor_df <- data.frame(
    Pseudotime = dc$Pseudotime,
    expr_key,
    check.names = FALSE
  )

  cor_res <- lapply(key_genes, function(g) {
    cor.test(cor_df$Pseudotime, cor_df[[g]], method = "spearman", exact = FALSE)
  })

  cor_summary <- data.frame(
    gene = key_genes,
    rho = sapply(cor_res, function(x) unname(x$estimate)),
    p_value = sapply(cor_res, function(x) x$p.value)
  )

  write.csv(cor_summary, "TGFB1_TGFBI_pseudotime_Spearman.csv", row.names = FALSE)

  record_session("pseudotime")
  invisible(NULL)
}
