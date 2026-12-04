# @SITE_TITLE@

## Introduction

**ModuleViz** is an R package designed to identify, characterize, and visualize dynamic gene regulatory programs from longitudinal and multi-condition omics data, including RNA-seq, ATAC-seq, CUT&RUN, and pseudobulk single-cell data.

ModuleViz identifies coordinated molecular modules based on shared activity patterns across time points, differentiation stages, disease progression, or other user-defined biological axes. It integrates module discovery, temporal ordering, trajectory visualization, multi-omics characterization, and module coherence assessment within a unified analytical framework. By connecting dynamic molecular patterns with functional annotations and complementary epigenomic information, ModuleViz facilitates the identification of biological pathways and candidate transcriptional regulators underlying cellular dynamics and disease progression.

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

![CD8 T cell RNA, H3K27ac, and H3K27me3 module heatmaps and their mean trajectories](assets/figures/cd8_08_multi_overview.png)

[See the published CD8 T cell example](cd8.html).

![Longitudinal module heatmap with features grouped into temporal modules and samples ordered by time](assets/results/01_longitudinal_clustered_heatmap.png)

## Features

- **Single-cell input.** `pseudobulk_cells()` summarises a
  `SingleCellExperiment`, a `Seurat` object, or a count matrix into pseudobulk
  profiles.
- **Bioconductor containers.** A `SummarizedExperiment` can be passed wherever
  a matrix and metadata table are expected.
- **Any number of omics layers.** `multi_cluster()`, `multi_heatmap()`, and
  `multi_lineplot()` align RNA, ATAC, histone marks, and other layers by gene.
- **Module enrichment.** `module_enrichment()` tests modules against gene sets
  and prints the top terms beside the heatmap.
- **More clustering algorithms.** `"clara"` and `"fuzzy"` join `"kmeans"`,
  `"hierarchical"`, and `"pam"`.

The full list is in the [release notes](changelog.html).

## Install

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
if (!requireNamespace("remotes", quietly = TRUE))
    install.packages("remotes")

BiocManager::install("helenhuangmath/ModuleViz")
```

`ModuleViz` needs R 4.3 or later. See [Install ModuleViz](install.html) for
optional packages and a development setup.

## Usage

Cluster features into temporal modules and draw the heatmap:

```r
library(ModuleViz)
data("heatmap_example")

obj <- longitudinal_cluster(
    heatmap_example$mat, heatmap_example$meta,
    sample_col = "SampleID", time_col = "TimeHr", group_col = "Condition",
    k = 4
)
longitudinal_heatmap(obj, file = "moduleviz_heatmap.pdf")
```

Plot the mean trajectory of each module:

```r
pattern_lineplot(obj, file = "moduleviz_patterns.pdf")
```

Align several omics layers to the same modules:

```r
multi_heatmap(
    list(RNA = obj, ATAC = atac, H3K27ac = h3k27ac),
    meta = meta, sample_col = "SampleID", time_col = "TimeHr",
    file = "multi_heatmap.pdf"
)
```

Run clustering, both plots, and the table export in one call:

```r
run_longitudinal(mat, meta, out_prefix = "moduleviz",
                 sample_col = "SampleID", time_col = "TimeHr", k = 4)
```

The [Tutorial](tutorial.html) walks through the workflow step by step. The
exported functions are:

| Function | Description |
|---|---|
| [`longitudinal_cluster()`](functions.html#longitudinal_cluster) | Cluster features into ordered temporal modules. |
| [`longitudinal_heatmap()`](functions.html#longitudinal_heatmap) | Draw the annotated module heatmap. |
| [`pattern_lineplot()`](functions.html#pattern_lineplot) | Plot the mean trajectory of each module. |
| [`choose_k()`](functions.html#choose_k) | Elbow and silhouette diagnostics for the number of modules. |
| [`cluster_stability()`](functions.html#cluster_stability) | Estimate module reproducibility by resampling. |
| [`multi_cluster()`](reference/multi_cluster.html) | Align any number of omics layers by gene and cluster them. |
| [`multi_heatmap()`](reference/multi_heatmap.html) | Draw one heatmap panel per layer in a shared row order. |
| [`multi_lineplot()`](reference/multi_lineplot.html) | Plot each module's trajectory in every layer. |
| [`multi_overview()`](reference/multi_overview.html) | Layer heatmaps and module trajectories in one figure. |
| [`dual_heatmap()`](functions.html#dual_heatmap) | Two-layer shortcut, for example RNA beside ATAC. |
| [`module_enrichment()`](reference/module_enrichment.html) | Test modules for gene-set over-representation. |
| [`enrichment_dotplot()`](reference/module_enrichment.html) | Show enrichment results as a dot plot. |
| [`module_correlation_summary()`](functions.html#module_correlation_summary) | Summarise within-module correlation. |
| [`module_correlation_heatmap()`](functions.html#module_correlation_heatmap) | Draw feature-feature correlation within modules. |
| [`pseudobulk_cells()`](reference/pseudobulk_cells.html) | Summarise single cells into pseudobulk profiles. |
| [`select_variable_features()`](reference/select_variable_features.html) | Keep the most variable features before clustering. |
| [`write_memberships()`](functions.html#write_memberships) | Export module membership, centroid, and stability tables. |
| [`run_longitudinal()`](functions.html#run_longitudinal) | Run clustering, plotting, and export in one call. |
| [`zscore_rows()`](functions.html#zscore_rows) | Centre and scale each feature across samples. |
| [`resolve_labels()`](functions.html#resolve_labels) | Choose which rows are labelled on a heatmap. |
| [`collapse_columns()`](reference/longitudinal_cluster.html) | Average replicate samples within a group and time point. |
| [`load_real_timecourse_example()`](reference/load_real_timecourse_example.html) | Load a public time-course dataset ready for clustering. |
| [`available_real_timecourse_datasets()`](reference/load_real_timecourse_example.html) | List the supported public datasets. |
| [`simulate_single_cell_example()`](reference/simulate_single_cell_example.html) | Simulate a small single-cell time course for examples. |

## Documentation

- [Install ModuleViz](install.html)
- [Tutorial](tutorial.html): the core workflow from matrix to module tables
- [Function guide](functions.html): a worked example for each function
- [Multi-omics analysis](multiomics.html), [Module coherence](coherence.html),
  and [Single-cell data](singlecell.html)
- [Published data example](cd8.html): CD8 T cell exhaustion, RNA-seq with
  CUT&RUN
- [Input and output formats](formats.html)
- [Common Q & A](qa.html)
- [Vignettes](vignettes.html): the three rendered package vignettes
- [Function reference](reference/index.html): arguments and return values

## Contribute

Bug reports and feature requests are welcome on the
[issue tracker](https://github.com/helenhuangmath/ModuleViz/issues). A report
is easiest to act on when it includes a small reproducible example and the
output of `sessionInfo()`.

## Citation

After installation, get the citation from R:

```r
citation("ModuleViz")
```

> Huang H (2026). *@SITE_TITLE@*,
> <https://github.com/helenhuangmath/ModuleViz>.

## Other useful links

- [ComplexHeatmap](https://bioconductor.org/packages/ComplexHeatmap/): the
  heatmap engine behind every ModuleViz heatmap
- [SummarizedExperiment](https://bioconductor.org/packages/SummarizedExperiment/)
  and [SingleCellExperiment](https://bioconductor.org/packages/SingleCellExperiment/):
  accepted input containers
- [timecoursedata](https://bioconductor.org/packages/timecoursedata/): public
  time-course datasets used in the examples
- [Bioconductor](https://bioconductor.org/)
