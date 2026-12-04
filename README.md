# ModuleViz: an R package for temporal module discovery and visualization in longitudinal omics data

#### Hua Huang

#### 2026-05-01

Source: `vignettes/ModuleViz.Rmd`

Documentation and tutorial: <https://helenhuangmath.github.io/ModuleViz/>

## Introduction

`ModuleViz` is an R package for clustering and visualizing longitudinal
high-throughput omics data. It is designed for feature-by-sample matrices from
RNA-seq, ATAC-seq, CUT&RUN, pseudobulk single-cell summaries, and related
time-course or ordered-state experiments.

The central question addressed by `ModuleViz` is: which genes, peaks, or other
features follow similar temporal patterns across an ordered biological axis?
The axis can be clock time, treatment dose, differentiation state, disease
stage, exhaustion state, or another numeric ordering supplied by the user.

`ModuleViz` takes a numeric matrix and sample metadata table, z-scores features
by row, clusters features into temporal modules, orders modules from
early-peaking to late-peaking patterns, and renders the result as heatmaps,
module trajectory plots, multi-omics heatmaps, and module coherence
diagnostics. Heatmaps are drawn with
`ComplexHeatmap`, so the
package fits naturally into Bioconductor workflows.

The main functions are:

- `longitudinal_cluster()`: cluster features into ordered temporal modules.
- `longitudinal_heatmap()`: draw annotated module heatmaps.
- `pattern_lineplot()`: plot mean module trajectories.
- `multi_cluster()` / `multi_heatmap()`: align any number of omics
  layers by gene, such as RNA + ATAC + H3K27ac + H3K27me3, and cluster them
  from one reference layer or jointly across all layers.
- `multi_lineplot()`: plot each module's trajectory in every layer.
- `dual_heatmap()`: the two-layer shortcut that aligns ATAC or CUT&RUN
  to RNA-defined modules.
- `module_enrichment()` / `enrichment_dotplot()`: test modules for gene-set
  enrichment and print the top terms beside each module of a heatmap.
- `pseudobulk_cells()`: summarise single-cell data (`SingleCellExperiment`,
  `Seurat`, or a count matrix) into pseudobulk profiles for the same workflow.
- `module_correlation_heatmap()`: inspect gene-gene correlation within modules.
- `module_correlation_summary()`: summarize within-module coherence.
- `choose_k()`: calculate module-number diagnostics.
- `cluster_stability()`: estimate module reproducibility by resampling.
- `write_memberships()`: export feature-to-module tables and module summaries.
- `run_longitudinal()`: run clustering, plotting, and export in one call.

## Installation

`ModuleViz` 1.0.0 is available from GitHub. `BiocManager` installs it together
with its CRAN and Bioconductor dependencies:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("helenhuangmath/ModuleViz")
```

Optional packages are used for single-cell input, vignettes, examples, and
package checks:

```r
BiocManager::install(c("SingleCellExperiment", "BiocStyle", "timecoursedata"))
install.packages(c("SeuratObject", "knitr", "rmarkdown", "testthat"))
```

For local development from a checked-out repository:

```r
devtools::load_all(".")
```

## Quick Example: Cluster Temporal Modules

The quick example below uses the bundled `heatmap_example` dataset. The matrix
contains features in rows and samples in columns. The metadata table contains
one row per sample and identifies sample ID, time, condition, and replicate.

```r
library(ModuleViz)

data("heatmap_example")
mat <- heatmap_example$mat
meta <- heatmap_example$meta

obj <- longitudinal_cluster(
    mat,
    meta,
    sample_col = "SampleID",
    time_col = "TimeHr",
    group_col = "Condition",
    k = 4,
    method = "kmeans",
    aggregate_replicates = TRUE,
    stability = TRUE
)

longitudinal_heatmap(
    obj,
    annotation_cols = c("Condition", "TimeHr"),
    top_n_label = 3,
    cluster_palette = "paired",
    file = "moduleviz_heatmap.pdf"
)
```

The resulting object is a `longi` list containing the z-scored matrix, ordered
module assignments, module centroids, stability estimates, reordered metadata,
and the parameters used to create the result.

## Longitudinal Module Analysis

This section follows the same workflow used in the package vignettes.

### Load Packages

```r
library(ModuleViz)
library(data.table)
```

### Input Data

`ModuleViz` requires two plain R objects:

- a numeric matrix, with features in rows and samples in columns;
- a metadata table, with one row per sample.

The metadata must contain a sample ID column matching the matrix column names
and an ordering column (numeric time, a factor in level order, or character in order of first appearance). A grouping column is optional and can represent
condition, genotype, treatment, cell type, or another factor.

```r
dim(mat)
head(meta)
```

Values are z-scored by row inside `longitudinal_cluster()` unless
`is_zscore = TRUE` is supplied. Feature selection should be done upstream,
using differential analysis, a variance filter, or another criterion suitable
for the experiment.

### Choose The Number Of Modules

`choose_k()` calculates an elbow diagnostic and mean silhouette width across a
range of candidate module numbers.

```r
diag <- choose_k(
    zscore_rows(mat),
    k_range = 2:10,
    method = "kmeans",
    chosen_k = 4,
    file = "choose_k_elbow.pdf"
)

diag
attr(diag, "suggested_k")
```

The elbow estimate is a diagnostic. The final module number should also reflect
biological interpretability and module stability.

### Cluster Features

```r
obj <- longitudinal_cluster(
    mat,
    meta,
    sample_col = "SampleID",
    time_col = "TimeHr",
    group_col = "Condition",
    k = 4,
    method = "kmeans",
    stability = TRUE,
    n_resample = 20,
    seed = 1
)

obj
obj$stability
```

Modules are automatically ordered by the time point where each module centroid
peaks. `Cluster1` is therefore the earliest-peaking module and the last cluster
is the latest-peaking module. Modules that peak at the same time point are ordered rising before falling. With `group_col`, the peak is read from time-point means pooled over the groups (and over layers for joint multi-layer clustering).

### Draw The Module Heatmap

```r
longitudinal_heatmap(
    obj,
    annotation_cols = c("Condition", "TimeHr"),
    top_n_label = 3,
    zscore_palette = "rdbu",
    cluster_palette = "paired",
    annotation_palette = "set2",
    file = "moduleviz_heatmap.pdf",
    width = 5,
    height = 6.5
)
```

<img src="inst/extdata/results/01_longitudinal_clustered_heatmap.png" alt="Longitudinal clustered heatmap" width="360">

Rows are split by module and ordered from early-peaking to late-peaking
patterns. Columns are ordered by the time variable and can be split by
the optional grouping variable. Metadata columns are shown as annotation bars.

### Plot Module Trajectories

```r
pattern_lineplot(
    obj,
    palette = "set2",
    file = "moduleviz_patterns.pdf"
)
```

<img src="inst/extdata/results/02_module_line_patterns.png" alt="Module line patterns" width="375">

The line plot shows the mean z-score trajectory for each module and is useful
for describing module behavior in text.

### Export Module Tables

```r
write_memberships(obj, prefix = "moduleviz")
```

This writes:

- `moduleviz_memberships.txt`
- `moduleviz_centroids.txt`
- `moduleviz_stability.txt`

The membership table can be used for downstream enrichment analysis one module
at a time.

## Function Tutorials

The examples below describe each exported function and the object it expects.
They use the same `heatmap_example` data introduced above unless noted
otherwise.

### `zscore_rows()`

`zscore_rows()` centers and scales each feature across samples. It is called
inside `longitudinal_cluster()`, but it is useful when checking diagnostics or
preparing input for `choose_k()`.

```r
z <- zscore_rows(mat)
round(rowMeans(z)[1:5], 6)
round(apply(z, 1, sd)[1:5], 6)
```

Rows with zero variance are returned as zero rather than `NaN`, so they do not
break clustering.

### `choose_k()`

`choose_k()` evaluates candidate module numbers. The returned table contains
the total within-cluster sum of squares and mean silhouette width for each `k`.
The attribute `suggested_k` stores the elbow estimate.

```r
diag <- choose_k(
    z,
    k_range = 2:8,
    method = "kmeans",
    chosen_k = 4,
    file = "choose_k_elbow.pdf"
)

attr(diag, "suggested_k")
```

Use this as a diagnostic, then choose a value that gives stable and
interpretable modules.

### `longitudinal_cluster()`

`longitudinal_cluster()` is the core analysis function. It checks the matrix and
metadata, z-scores rows, optionally aggregates replicates, clusters features,
orders modules, orders rows within modules, and stores metadata needed by the
plotting functions.

```r
obj <- longitudinal_cluster(
    mat,
    meta,
    sample_col = "SampleID",
    time_col = "TimeHr",
    group_col = "Condition",
    k = 4,
    method = "kmeans",
    aggregate_replicates = TRUE,
    stability = TRUE,
    n_resample = 20,
    seed = 1
)

names(obj)
head(obj$membership)
```

Five clustering methods are available through `method`:

| `method` | Notes |
|---|---|
| `"kmeans"` | Default. Fast; `nstart` random starts. |
| `"hierarchical"` | Deterministic; `hclust_method` linkage, `dist_method` distance. |
| `"pam"` | Partitioning around medoids; more robust to outliers. |
| `"clara"` | PAM on sub-samples; scales to tens of thousands of features. |
| `"fuzzy"` | Fuzzy clustering (FANNY, `cluster::fanny`); adds a `Membership` score (0-1) per feature. |

Set `dist_method = "correlation"` (honoured by `"hierarchical"`, `"pam"` and `"fuzzy"`; k-means is always Euclidean and CLARA takes `"euclidean"` or `"manhattan"`, with a warning otherwise) when trajectory shape is more important than
amplitude. `time_col` may be numeric, a factor (level order), or character
(order of first appearance). A `SummarizedExperiment` can be passed instead of
`mat` and `meta`; its `colData` is used as the sample metadata.

### `cluster_stability()`

`cluster_stability()` estimates how reproducible each module is by subsampling
features, reclustering, and calculating the best Jaccard overlap with the
original module.

```r
stab <- cluster_stability(
    obj$z,
    obj$cluster,
    k = 4,
    method = "kmeans",
    n_resample = 20,
    seed = 1
)

stab
```

High values indicate modules that are robust to feature subsampling. Values
below roughly 0.6 should be interpreted cautiously.

### `resolve_labels()`

`resolve_labels()` determines which rows will be labeled on a heatmap. Labels
can come from an explicit feature list, from the top features per module by
signal strength, or from a user-supplied ranking table.

```r
rank_table <- data.frame(
    ID = rownames(obj$z),
    value = runif(nrow(obj$z))
)

labels <- resolve_labels(
    obj,
    features = c("Gene001", "Gene016"),
    top_n = 2,
    rank_table = rank_table,
    id_field = "ID",
    value_field = "value"
)

head(labels)
```

The returned table is used internally by `longitudinal_heatmap()`.

### `longitudinal_heatmap()`

`longitudinal_heatmap()` draws the main module heatmap. Rows are split by
ordered module, columns are ordered by `time_col`, and selected metadata
columns become top annotation bars.

```r
longitudinal_heatmap(
    obj,
    annotation_cols = c("Condition", "TimeHr"),
    top_n_label = 3,
    zscore_palette = "rdbu",
    cluster_palette = "paired",
    annotation_palette = "set2",
    show_column_names = TRUE,
    file = "moduleviz_heatmap.pdf"
)
```

Use `zscore_palette = "viridis"` for a perceptually uniform heatmap body, and
use `annotation_colors` when exact metadata colors are needed.

### `pattern_lineplot()`

`pattern_lineplot()` returns a `ggplot` object showing the mean trajectory of
each module.

```r
p <- pattern_lineplot(
    obj,
    palette = "set2"
)

p
```

When `group_col` was supplied to `longitudinal_cluster()`, each group is drawn
as a separate colored line. Modules are stacked in one column by default, in
the same order as the heatmap; `ncol` wraps them into a grid:

```r
pattern_lineplot(obj, ncol = 2)
```

### `module_correlation_summary()`

`module_correlation_summary()` returns a compact table of within-module
correlation statistics.

```r
module_correlation_summary(obj)
```

This is useful for identifying modules that may contain multiple subprograms.

### `module_correlation_heatmap()`

`module_correlation_heatmap()` draws feature-feature correlation heatmaps within
one or more modules.

```r
module_correlation_heatmap(
    obj,
    clusters = "Cluster1",
    max_genes = 60,
    label_top_n = 20,
    file = "module_correlation.pdf"
)
```

A `.pdf` file collects multiple modules as pages. Other extensions write one
file per module.

### `dual_heatmap()`

`dual_heatmap()` is the two-layer case of `multi_heatmap()`. It aligns a
secondary assay to the primary module order by gene: the primary layer defines
the modules, and the secondary layer is displayed in the same gene order.

```r
genes <- rownames(mat)
atac <- mat[rep(seq_along(genes), each = 2), , drop = FALSE]
rownames(atac) <- paste0(
    "Peak",
    sprintf("%03d", seq_len(nrow(atac))),
    "_",
    rep(genes, each = 2)
)

dual_heatmap(
    primary = obj,
    secondary = atac,
    primary_name = "RNA",
    secondary_name = "ATAC",
    gene_of_primary = function(id) id,
    gene_of_secondary = function(id) sub("^.*_", "", id),
    aggregate = "mean",
    file = "rna_atac_heatmap.pdf"
)
```

Use `aggregate = "top"` when the strongest secondary feature per gene is more
appropriate than the mean.

### `multi_cluster()`, `multi_heatmap()`, `multi_lineplot()`

These functions extend the paired view to any number of layers, such as
RNA + ATAC + H3K27ac + H3K27me3. Each layer is z-scored within itself and
collapsed to one row per gene, then shown as its own panel. All panels share
the module split, the row order, and one z-score legend. `multi_cluster()`
builds the aligned object, `multi_heatmap()` draws it (and accepts the list of
layers directly), and `multi_lineplot()` plots each module's trajectory in every
layer.

```r
layers <- list(RNA = obj, ATAC = atac, H3K27ac = h3k27ac, H3K27me3 = h3k27me3)

res <- multi_heatmap(
    layers,
    meta = meta, sample_col = "SampleID", time_col = "TimeHr",
    group_col = "Condition",
    cluster_by = "RNA",          # or "joint" to cluster all layers together
    label_features = c("Gene001", "Gene031"),
    file = "multi_heatmap.pdf"
)
multi_lineplot(res, file = "multi_lineplot.pdf")
```

Each layer can be a `longi` object or a raw matrix. Raw matrices take their
sample metadata from `meta`, either one shared table or a named list with one
table per layer. See [Multi-Omics Analysis](#multi-omics-analysis) for the
resulting figures. `multi_lineplot()` stacks the modules in one column and
separates groups by line type; use `ncol` for a grid of modules or
`split_groups = TRUE` for one column of panels per group.

`cluster_by` names the layer that defines the modules. With
`cluster_by = "joint"`, the per-gene profiles of every layer are concatenated
and clustered together, so a module groups genes whose expression and chromatin
trajectories agree. By default the first layer's row IDs are used as gene
symbols and the other layers take the text after the last underscore
(`peak12_Pdcd1` maps to `Pdcd1`). Use `gene_of` to override this.
`gene_set = "intersect"` keeps genes present in every layer, and
`gene_set = "reference"` keeps all genes of the reference layer, drawing
missing layers in grey.

### `multi_overview()`

`multi_overview()` puts the layer heatmaps and the module trajectories on one
page: one heatmap panel per layer with the columns split by time point or
condition, one line panel per module with the mean z-score of every layer, and
a single legend row. It takes the same input as `multi_heatmap()`.

```r
multi_overview(
    res,
    label_features = c("Gene001", "Gene031"),
    time_title = "Hour",
    file = "multi_overview.png", width = 9.6, height = 6.9
)
```

The defaults (16 pt text on a 9.6 x 6.9 inch page) suit a slide or a
full-width figure; lower `fontsize` together with `width` and `height` for a
smaller one. `lighten` mixes the palettes with white (0 keeps them unchanged),
`layer_colors` sets the line colours, and the plotted module means are returned
in `$trend`. See [Published Data Example](#published-data-example) for the
result on real data.

### `write_memberships()`

`write_memberships()` exports module assignments and, by default, module
centroids and stability estimates.

```r
write_memberships(obj, prefix = "moduleviz")
```

The exported membership table can be used with any downstream gene set,
pathway, or motif enrichment tool; `module_enrichment()` covers the common
over-representation case directly.

### `module_enrichment()` and `enrichment_dotplot()`

`module_enrichment()` tests every module for over-representation of gene sets
with a hypergeometric test. Gene sets are supplied as a named list, a
two-column data frame (term, gene), or a GMT file, so any collection works for
any organism.

```r
gene_sets <- list(
    Early_response = rownames(mat)[1:15],
    Mid_response   = rownames(mat)[16:30],
    Late_response  = rownames(mat)[31:45]
)
enr <- module_enrichment(obj, gene_sets, min_size = 3)

# top terms printed beside each module
longitudinal_heatmap(obj, enrichment = enr, enrichment_top_n = 3)

# or as a dot plot
enrichment_dotplot(enr)
```

`multi_heatmap()` and `dual_heatmap()` take the same `enrichment` argument.
Supply `universe` (all measured genes) when the object holds only pre-selected
genes, and `gene_of` when its rows are peaks rather than genes. Any data frame
with `Cluster`, `Term`, and `Padj` columns, such as converted results from
another enrichment tool, can also be shown beside the heatmap.

### `pseudobulk_cells()`

`pseudobulk_cells()` summarises single cells into pseudobulk profiles and
returns a `SummarizedExperiment` that `longitudinal_cluster()` accepts
directly. See [Single-Cell Data](#single-cell-data).

### `run_longitudinal()`

`run_longitudinal()` is a convenience wrapper for a finalized workflow. It
runs clustering, writes the heatmap, writes the trajectory plot, and exports
membership tables.

```r
run_longitudinal(
    mat,
    meta,
    out_prefix = "moduleviz",
    sample_col = "SampleID",
    time_col = "TimeHr",
    group_col = "Condition",
    k = 4,
    top_n_label = 3
)
```

Use the lower-level functions during exploration, then switch to
`run_longitudinal()` when parameters are settled.

### `available_real_timecourse_datasets()` and `load_real_timecourse_example()`

These helpers expose optional public datasets from the Bioconductor
`timecoursedata` package.

```r
available_real_timecourse_datasets()

example <- load_real_timecourse_example(
    dataset = "sorghum_leaf",
    genotype = "BT642",
    min_week = 3,
    top_n_features = 1000
)
```

The returned object contains `mat`, `meta`, and the column names to pass to
`longitudinal_cluster()`.

## Multi-Omics Analysis

### Two layers: `dual_heatmap()`

`dual_heatmap()` compares two assays in a shared row order. The primary
layer, often RNA, defines the module structure. The secondary layer, such as
ATAC or CUT&RUN, is aligned by gene and shown beside the primary layer.

```r
rna_obj <- longitudinal_cluster(
    rna,
    meta,
    sample_col = "SampleID",
    time_col = "TimeHr",
    group_col = "Genotype",
    k = 10
)

dual_heatmap(
    primary = rna_obj,
    secondary = atac,
    primary_name = "RNA",
    secondary_name = "ATAC",
    gene_of_secondary = function(id) sub("^.*_", "", id),
    aggregate = "mean",
    label_features = c("Sox2", "Pax6"),
    file = "rna_atac_heatmap.pdf"
)
```

<img src="inst/extdata/results/03_rna_atac_side_by_side_heatmap.png" alt="RNA ATAC side-by-side heatmap" width="510">

When multiple secondary features map to one gene, `aggregate = "mean"` averages
them and `aggregate = "top"` keeps the strongest feature.

### Any number of layers: `multi_heatmap()` and `multi_lineplot()`

For more than two assays, pass a named list of layers to `multi_heatmap()`.
The example below adds two simulated histone layers to the RNA and ATAC data
above: an activating mark (H3K27ac) that follows expression and a repressive
mark (H3K27me3) that mirrors it. The figures are produced by
`examples/example_moduleviz_gallery.R`.

```r
as_regions <- function(m, sign = 1, sd = 0.5) {
    out <- sign * m + matrix(rnorm(length(m), sd = sd), nrow = nrow(m))
    rownames(out) <- paste0("region", seq_len(nrow(m)), "_", rownames(m))
    out
}
layers <- list(
    RNA      = obj,
    ATAC     = atac,
    H3K27ac  = as_regions(mat),
    H3K27me3 = as_regions(mat, sign = -1)
)

multi <- multi_cluster(
    layers,
    meta = meta, sample_col = "SampleID", time_col = "TimeHr",
    group_col = "Condition"
)
multi_heatmap(
    multi,
    label_features = c("Gene001", "Gene016", "Gene031", "Gene046"),
    show_column_names = FALSE,
    file = "multi_heatmap.pdf"
)
multi_lineplot(multi, file = "multi_lineplot.pdf")
```

<img src="inst/extdata/results/06_multi_heatmap.png" alt="RNA, ATAC, H3K27ac, and H3K27me3 heatmap" width="720">

Each panel is one data type; every row is one gene across all four layers, in
the RNA module order. One z-score legend covers every panel, and each panel
keeps its own sample annotation bars.

<img src="inst/extdata/results/07_multi_lineplot.png" alt="Module trajectories in every layer" width="460">

`multi_lineplot()` draws one line per layer in each module. Here ATAC and
H3K27ac follow expression and H3K27me3 runs opposite to it, as simulated.

Useful options:

- `cluster_by = "joint"` clusters the concatenated profiles of all layers, so a
  module groups genes whose expression and chromatin trajectories agree.
- `gene_set = "reference"` keeps every gene of the reference layer and draws
  layers without that gene in grey.
- `layer_gap` sets the space between panels (5 mm by default).

## Module Coherence

Temporal clustering can group features with similar average profiles, but a
module should still be checked for internal coherence. The correlation helpers
summarize and visualize feature-feature agreement within each module.

```r
module_correlation_summary(obj)

module_correlation_heatmap(
    obj,
    clusters = "Cluster1",
    max_genes = 60,
    file = "module_correlation.pdf"
)
```

<img src="docs/assets/figures/cd8_05_module_correlation.png" alt="CD8 module correlation heatmap" width="380">

A coherent module appears as a high-correlation block. Visible sub-blocks can
indicate that the module should be split by increasing `k`.

## Published Data Example

The vignette `vignette("cd8-exhaustion-published-data")` demonstrates a
published-data workflow using RNA-seq and CUT&RUN data from memory and
exhausted CD8 T cells. RNA-seq defines the modules, and H3K27ac and H3K27me3
signal is aligned to those modules by gene.

<img src="docs/assets/figures/cd8_01_module_heatmap.png" alt="CD8 module heatmap" width="360">

<img src="docs/assets/figures/cd8_03_module_patterns.png" alt="CD8 module patterns" width="290">

<img src="docs/assets/figures/cd8_04_rna_vs_h3k27ac.png" alt="CD8 RNA versus H3K27ac heatmap" width="470">

All three layers in one figure with `multi_heatmap()`:

```r
mh <- multi_heatmap(
    list(RNA = obj, H3K27ac = ac$mat, H3K27me3 = me3$mat),
    meta = list(H3K27ac = ac$meta, H3K27me3 = me3$meta),
    sample_col = "SampleID", time_col = "StateOrder",
    annotation_cols = "State",
    zscore_palette = "viridis",
    show_column_names = FALSE
)
multi_lineplot(mh, time_labels = c("1" = "TN", "2" = "TMEM", "3" = "TEX"))
```

<img src="docs/assets/figures/cd8_06_multi_heatmap.png" alt="CD8 RNA, H3K27ac, and H3K27me3 heatmap" width="595">

<img src="docs/assets/figures/cd8_07_multi_patterns.png" alt="CD8 module trajectories across RNA and chromatin" width="510">

H3K27ac rises and falls with expression in every module. H3K27me3 is gained as
expression falls in the naive-high modules and stays close to zero in the
memory- and exhaustion-induced modules.

`multi_overview()` combines both views in one figure: the three heatmaps with
their columns grouped by condition, and beside them the mean z-score of each
layer in every module.

```r
multi <- multi_cluster(
    list(RNA = obj, H3K27ac = ac$mat, H3K27me3 = me3$mat),
    meta = list(H3K27ac = ac$meta, H3K27me3 = me3$meta),
    sample_col = "SampleID", time_col = "StateOrder"
)
multi_overview(
    multi,
    label_features = c("Tcf7", "Sell", "Ccr7", "Il7r", "Klrg1", "Cx3cr1",
                       "Pdcd1", "Tox", "Lag3", "Havcr2", "Entpd1", "Cd101"),
    time_labels = c("1" = "TN", "2" = "TMEM", "3" = "TEX"),
    time_title = "Condition",
    file = "RNA_H3K27ac_H3K27me3_modules.png", width = 9.6, height = 6.9
)
```

<img src="docs/assets/figures/cd8_08_multi_overview.png" alt="CD8 RNA, H3K27ac, and H3K27me3 modules with module trajectories" width="720">

Rows are the 1,414 differentially expressed genes that carry a peak of both
marks, in six RNA modules (C1 to C6, gene counts in brackets). Labelled genes
are shown where they fall in the row order. The script
`examples/example_cd8_multi_overview.R` produces this figure from the GEO
downloads in one run.

## Single-Cell Data

`ModuleViz` clusters features across an ordered set of samples, so single cells
are first summarised into pseudobulk profiles. `pseudobulk_cells()` accepts a
`SingleCellExperiment`, a `Seurat` object, or a (sparse) count matrix with
per-cell metadata, groups the cells by the columns you name, and returns a
`SummarizedExperiment` with summed counts and log2 CPM.

```r
# sce: a SingleCellExperiment (or Seurat object) with raw counts
sce <- simulate_single_cell_example(cells_per_sample = 20)

pb <- pseudobulk_cells(
    sce,
    time_col     = "TimeHr",
    sample_col   = "SampleID",     # keeps biological replicates separate
    group_col    = "Condition",
    celltype_col = "CellType",     # one set of profiles per cell type
    min_cells    = 10
)

pb <- select_variable_features(pb, n = 2000)
pb$Group <- paste(pb$CellType, pb$Condition, sep = "_")

obj_sc <- longitudinal_cluster(
    pb,
    time_col = "TimeHr",
    group_col = "Group",
    k = 5,
    aggregate_replicates = TRUE
)

longitudinal_heatmap(obj_sc,
                     annotation_cols = c("CellType", "Condition", "TimeHr"))
pattern_lineplot(obj_sc)
```

- For log-normalised data, use `fun = "mean"` to average values instead of
  summing counts.
- For data without discrete time points, pass a continuous ordering such as
  pseudotime as `time_col` and set `n_bins`; cells are split into equal-sized
  bins along it and the bin index becomes the time axis.
- Reading a `Seurat` object needs the `SeuratObject` package.

A complete script is in `examples/example_single_cell_pseudobulk.R`.

<img src="inst/extdata/results/04_single_cell_pseudobulk_heatmap.png" alt="Single-cell pseudobulk heatmap" width="595">

<img src="inst/extdata/results/05_single_cell_pseudobulk_patterns.png" alt="Single-cell pseudobulk line patterns" width="425">

## Public Time-Course Data

The optional helper `load_real_timecourse_example()` loads supported public
datasets from the Bioconductor `timecoursedata` package and returns a matrix and
metadata table ready for `ModuleViz`.

```r
available_real_timecourse_datasets()

example <- load_real_timecourse_example(
    dataset = "sorghum_leaf",
    genotype = "BT642",
    min_week = 3,
    top_n_features = 1000
)

obj <- longitudinal_cluster(
    example$mat,
    example$meta,
    sample_col = example$sample_col,
    time_col = example$time_col,
    group_col = example$group_col,
    k = 5,
    aggregate_replicates = TRUE,
    stability = TRUE
)
```

See `examples/example_real_timecoursedata.R` and
`vignettes/longitudinal-heatmap-tutorial.Rmd` for a complete workflow.

## Vignettes

The package includes three Bioconductor-style vignettes:

- `vignette("ModuleViz")`: complete user guide.
- `vignette("cd8-exhaustion-published-data")`: published RNA-seq and CUT&RUN
  workflow.
- `vignette("longitudinal-heatmap-tutorial")`: tutorial using bundled and
  optional public time-course data.

Rendered HTML versions are available through GitHub Pages after the `docs/`
folder is merged into `main`:

- [Package overview](https://helenhuangmath.github.io/ModuleViz/):
  `docs/index.html`
- [Complete user guide](https://helenhuangmath.github.io/ModuleViz/articles/ModuleViz.html):
  `docs/articles/ModuleViz.html`
- [Published CD8 T cell exhaustion workflow](https://helenhuangmath.github.io/ModuleViz/articles/cd8-exhaustion-published-data.html):
  `docs/articles/cd8-exhaustion-published-data.html`
- [Longitudinal heatmap tutorial](https://helenhuangmath.github.io/ModuleViz/articles/longitudinal-heatmap-tutorial.html):
  `docs/articles/longitudinal-heatmap-tutorial.html`

## Package Checks

Version 1.0.0 passes `R CMD check` with no errors, warnings, or notes, and
`BiocCheck` reports only the version number (Bioconductor requires `0.99.z` for
a new submission; see `BIOCONDUCTOR_SUBMISSION.md`). To repeat the checks, use
a current R/Bioconductor environment with all required and suggested
dependencies installed:

```bash
R CMD build .
R CMD check --no-manual ModuleViz_*.tar.gz
```

Run Bioconductor-specific checks:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("BiocCheck")
BiocCheck::BiocCheck(".")
```

## Citation

After installation, cite `ModuleViz` from R with:

```r
citation("ModuleViz")
```

## License

`ModuleViz` is distributed under the MIT license.
