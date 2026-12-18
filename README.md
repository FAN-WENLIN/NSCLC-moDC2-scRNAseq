# Single-cell analysis of mo-DC2 in lung squamous cell carcinoma

[NSCLC_moDC2.R](NSCLC_moDC2.R) covers whole-dataset clustering, dendritic cell (DC) subclustering, Hallmark enrichment with irGSEA, DC–T cell communication with CellChat, and pseudotime analysis with Monocle 2.

## Data

The analysis uses paired tumor and adjacent lung tissue from two patients, P11 and P19, in [E-MTAB-13526](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-13526). Each tissue has two sorting fractions. Place the 10x gene expression matrices in the following directories, one matrix per folder.

| Tissue | Parent directory | Subdirectories |
| --- | --- | --- |
| Tumor | `data/T/` | `P11-T1`, `P11-T2`, `P19-T1`, `P19-T2` |
| Adjacent | `data/B/` | `P11-B1`, `P11-B2`, `P19-B1`, `P19-B2` |

For enrichment, place the human MSigDB Hallmark gene sets in `data/h.all.v2025.1.Hs.symbols.gmt`. The matrices, gene sets and processed Seurat objects are not included.

## Reference environment

The original analysis documented R 4.3.2 and Seurat 5.0.3. We tested the core functions on simulated counts with the versions below. This check covered Seurat clustering, five irGSEA scoring methods, CellChat inference and Monocle 2 cell ordering. It did not repeat the patient analysis.

| Component | Versions in the compatibility check |
| --- | --- |
| R and Bioconductor | R 4.3.2, Bioconductor 3.18 |
| Clustering | Seurat 5.0.3, SeuratObject 5.0.1, Matrix 1.6-5, irlba 2.3.5.1 |
| Enrichment | [irGSEA 3.3.3](https://github.com/chuiqin/irGSEA/tree/67d791cde14cc408a4df9c9ea8055cc5f57a519a), AUCell 1.24.0, UCell 2.6.2, singscore 1.22.0, GSVA 1.50.5, RobustRankAggreg 1.2.1 |
| Communication | [CellChat 2.1.2](https://github.com/jinworks/CellChat/tree/v2.1.2), [presto 1.0.0](https://github.com/immunogenomics/presto/tree/1.0.0), future 1.33.2 |
| Pseudotime | monocle 2.30.1, Biobase 2.62.0, VGAM 1.1-10, DDRTree 0.1.5, igraph 2.0.3 |
| Data and plots | dplyr 1.1.4, tidyr 1.3.1, ggplot2 3.5.0, patchwork 1.2.0, scales 1.3.0, ComplexHeatmap 2.18.0 |

[renv.lock](renv.lock) records the complete R package list for the reference environment, including the GitHub revisions. JASMINE is implemented within irGSEA. CellChat uses presto for the default fast Wilcoxon test.

## Run in R

Open a fresh copy of this repository in R 4.3.2. To create a project library, run the following commands from the repository directory.

```r
if (!requireNamespace("renv", quietly = TRUE)) {
  install.packages("renv", repos = "https://packagemanager.posit.co/cran/2024-04-23")
}
renv::activate()
```

After R restarts in the project, run `renv::restore()`. The lockfile covers R packages. System libraries and compilers may also be needed when building from source.

Run the analysis in this order.

```r
source("NSCLC_moDC2.R")
run_global()
run_dc()
run_enrichment("global")
run_enrichment("dc")
run_cellchat(bubble_threshold = 0.01)
run_pseudotime()
```

Plots, tables, intermediate objects and per-stage software versions are written to `results/`. Run `package_versions()` to inspect the main packages in the current R environment.

## Analysis notes

- Seurat applies `min.features = 200` before the subsequent `nFeature_RNA > 180` filter.
- Cluster labels refer to the original analysis. Check marker tables if cluster numbers change. DC cluster 7 is excluded from subtype analyses.
- The example sets the CellChat bubble plot threshold to 0.01. Omitting the argument uses the package default.
- Monocle 2 uses the RNA `data` layer and the initial cell ordering unless a root state is supplied.
