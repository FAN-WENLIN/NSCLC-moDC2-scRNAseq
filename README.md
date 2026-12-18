# Single-cell analysis of mo-DC2 in lung squamous cell carcinoma

[NSCLC_moDC2.R](NSCLC_moDC2.R) covers whole-dataset clustering, dendritic cell (DC) subclustering, Hallmark enrichment with irGSEA, DC–T cell communication with CellChat, and pseudotime analysis with Monocle 2.

## Data

The analysis uses paired tumor and adjacent lung tissue from two patients, P11 and P19, in [E-MTAB-13526](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13526). Each tissue has two sorting fractions. Place the 10x gene expression matrices in the following directories, one matrix per folder.

| Tissue | Parent directory | Subdirectories |
| --- | --- | --- |
| Tumor | `data/T/` | `P11-T1`, `P11-T2`, `P19-T1`, `P19-T2` |
| Adjacent | `data/B/` | `P11-B1`, `P11-B2`, `P19-B1`, `P19-B2` |

For enrichment, place the human MSigDB Hallmark gene sets in `data/h.all.v2025.1.Hs.symbols.gmt`. This repository contains code only. The matrices, gene sets and processed Seurat objects are excluded.

## Run in R

The manuscript reports R 4.3.2 and Seurat 5.0.3. Install Seurat, Matrix, dplyr, tidyr, ggplot2, patchwork, scales, irGSEA, AUCell, UCell, singscore, GSVA, ComplexHeatmap, CellChat, future, monocle (version 2), Biobase and VGAM with their dependencies.

From the repository directory, run the following commands in order.

```r
source("NSCLC_moDC2.R")
run_global()
run_dc()
run_enrichment("global")
run_enrichment("dc")
run_cellchat(bubble_threshold = 0.01)
run_pseudotime()
```

Plots, tables, intermediate objects and per-stage software versions are written to `results/`. Run `package_versions()` to inspect the current R environment.

## Analysis notes

- Seurat applies `min.features = 200` before the subsequent `nFeature_RNA > 180` filter.
- Cluster labels refer to the original analysis. Check marker tables if cluster numbers change. DC cluster 7 is excluded from subtype analyses.
- The example sets the CellChat bubble plot threshold to 0.01. Omitting the argument uses the package default.
- Monocle 2 uses the RNA `data` layer and the initial cell ordering unless a root state is supplied.
