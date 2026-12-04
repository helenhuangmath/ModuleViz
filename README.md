# ModuleViz: Identification and Characterization of Dynamic Gene Regulatory Programs

[![Version](https://img.shields.io/badge/version-1.0.0-blue)](NEWS.md)
[![R](https://img.shields.io/badge/R-%E2%89%A5%204.3-276DC3)](DESCRIPTION)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

**Documentation and tutorials: <https://helenhuangmath.github.io/ModuleViz/>**

[Installation](https://helenhuangmath.github.io/ModuleViz/install.html) ·
[Tutorial](https://helenhuangmath.github.io/ModuleViz/tutorial.html) ·
[Function guide](https://helenhuangmath.github.io/ModuleViz/functions.html) ·
[Multi-omics](https://helenhuangmath.github.io/ModuleViz/multiomics.html) ·
[Function reference](https://helenhuangmath.github.io/ModuleViz/reference/index.html) ·
[Vignettes](https://helenhuangmath.github.io/ModuleViz/vignettes.html) ·
[Changelog](NEWS.md)

## Introduction

**ModuleViz** is an R package designed to identify, characterize, and visualize
dynamic gene regulatory programs from longitudinal and multi-condition omics
data, including RNA-seq, ATAC-seq, CUT&RUN, and pseudobulk single-cell data.

ModuleViz identifies coordinated molecular modules based on shared activity
patterns across time points, differentiation stages, disease progression, or
other user-defined biological axes. It integrates module discovery, temporal
ordering, trajectory visualization, multi-omics characterization, and module
coherence assessment within a unified analytical framework. By connecting
dynamic molecular patterns with functional annotations and complementary
epigenomic information, ModuleViz facilitates the identification of biological
pathways and candidate transcriptional regulators underlying cellular dynamics
and disease progression.

Starting from a feature-by-sample matrix and a sample table, ModuleViz:

- clusters features into modules and orders them from early-peaking to
  late-peaking, with a resampling estimate of how stable each module is;
- draws the modules as annotated heatmaps and mean-trajectory line plots;
- aligns any number of omics layers by gene, such as RNA + ATAC + H3K27ac +
  H3K27me3, and shows them in one shared row order;
- tests modules for gene-set enrichment and checks their internal coherence;
- summarises single cells (`SingleCellExperiment`, `Seurat`, or a count matrix)
  into pseudobulk profiles for the same workflow.

Heatmaps are drawn with
[ComplexHeatmap](https://bioconductor.org/packages/ComplexHeatmap/), and a
`SummarizedExperiment` can be passed wherever a matrix and sample table are
expected.

## Example results

RNA-seq and CUT&RUN from naive (TN), memory (TMEM) and exhausted (TEX) CD8 T
cells (GEO GSE285248 and GSE285245). Rows are 1,414 differentially expressed
genes in six RNA modules; H3K27ac and H3K27me3 signal at the same genes is shown
in the same row order. The line panels give the mean z-score of each layer in
every module: H3K27ac follows expression, and H3K27me3 is gained where
expression falls. The figure is one call to `multi_overview()`; see the
[published data example](https://helenhuangmath.github.io/ModuleViz/cd8.html)
and `examples/example_cd8_multi_overview.R`.

<img src="docs/assets/figures/cd8_08_multi_overview.png" alt="RNA, H3K27ac and H3K27me3 modules in naive, memory and exhausted CD8 T cells, with the mean trajectory of each layer" width="720">

The core workflow on the bundled example data. Left: `longitudinal_heatmap()`,
with rows split into modules ordered by the time of their peak and columns
ordered by time within each condition. Right: `pattern_lineplot()`, the mean
z-score trajectory of each module. See the
[tutorial](https://helenhuangmath.github.io/ModuleViz/tutorial.html).

<p>
<img src="inst/extdata/results/01_longitudinal_clustered_heatmap.png" alt="Module heatmap of the bundled example data" width="44%">
<img src="inst/extdata/results/02_module_line_patterns.png" alt="Mean trajectory of each module in the bundled example data" width="46%">
</p>

Four layers aligned by gene with `multi_heatmap()`: every row is one gene across
RNA, ATAC, H3K27ac and H3K27me3 (simulated), in the RNA module order. See
[multi-omics analysis](https://helenhuangmath.github.io/ModuleViz/multiomics.html).

<img src="inst/extdata/results/06_multi_heatmap.png" alt="RNA, ATAC, H3K27ac and H3K27me3 heatmaps in one shared row order" width="640">

Single cells summarised into pseudobulk profiles per cell type, condition and
time point with `pseudobulk_cells()`, then clustered and drawn like bulk data.
See [single-cell data](https://helenhuangmath.github.io/ModuleViz/singlecell.html).

<img src="inst/extdata/results/04_single_cell_pseudobulk_heatmap.png" alt="Module heatmap of single-cell pseudobulk profiles" width="520">

## Installation

ModuleViz needs R 4.3 or later. `BiocManager` installs it from GitHub together
with its CRAN and Bioconductor dependencies:

```r
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
if (!requireNamespace("remotes", quietly = TRUE))
    install.packages("remotes")

BiocManager::install("helenhuangmath/ModuleViz")
```

Optional packages add single-cell input and the public example data:

```r
BiocManager::install(c("SingleCellExperiment", "timecoursedata"))
install.packages("SeuratObject")
```

Details are in the
[installation guide](https://helenhuangmath.github.io/ModuleViz/install.html).

## Quick start

The bundled `heatmap_example` data has features in rows and samples in columns,
with a sample table giving the sample ID, time, condition and replicate.

```r
library(ModuleViz)

data("heatmap_example")
mat  <- heatmap_example$mat
meta <- heatmap_example$meta

# 1. choose the number of modules
choose_k(zscore_rows(mat), k_range = 2:10, file = "choose_k.pdf")

# 2. cluster features into ordered modules
obj <- longitudinal_cluster(
    mat, meta,
    sample_col = "SampleID", time_col = "TimeHr", group_col = "Condition",
    k = 4
)

# 3. heatmap, module trajectories and tables
longitudinal_heatmap(obj, top_n_label = 3, file = "moduleviz_heatmap.pdf")
pattern_lineplot(obj, file = "moduleviz_patterns.pdf")
write_memberships(obj, prefix = "moduleviz")
```

On your own data, `mat` is any numeric feature-by-sample matrix and `meta` has
one row per sample, with a sample ID column matching the matrix column names
and an ordering column: numeric time, a factor, or character in order of
appearance. The ordering can be clock time, dose, differentiation state or
disease stage.

To add further layers, give their rows names that end in the gene symbol
(`peak12_Pdcd1`) and pass them with the clustered RNA object:

```r
multi <- multi_cluster(
    list(RNA = obj, ATAC = atac, H3K27ac = h3k27ac),
    meta = meta, sample_col = "SampleID", time_col = "TimeHr",
    group_col = "Condition"
)
multi_heatmap(multi, file = "multi_heatmap.pdf")     # one panel per layer
multi_lineplot(multi, file = "multi_lineplot.pdf")   # one line per layer
multi_overview(multi, file = "multi_overview.pdf")   # both on one page
```

The [tutorial](https://helenhuangmath.github.io/ModuleViz/tutorial.html)
explains each step, and the
[function guide](https://helenhuangmath.github.io/ModuleViz/functions.html) has
a worked example for every exported function.

## Documentation

| | |
|---|---|
| [Tutorial](https://helenhuangmath.github.io/ModuleViz/tutorial.html) | The core workflow on the bundled data: input, number of modules, clustering, heatmap, trajectories, tables |
| [Function guide](https://helenhuangmath.github.io/ModuleViz/functions.html) | A worked example for every exported function |
| [Multi-omics analysis](https://helenhuangmath.github.io/ModuleViz/multiomics.html) | `dual_heatmap()`, `multi_cluster()`, `multi_heatmap()`, `multi_lineplot()`, `multi_overview()` |
| [Published data example](https://helenhuangmath.github.io/ModuleViz/cd8.html) | RNA-seq, H3K27ac and H3K27me3 in naive, memory and exhausted CD8 T cells |
| [Single-cell data](https://helenhuangmath.github.io/ModuleViz/singlecell.html) | Pseudobulk profiles from `SingleCellExperiment`, `Seurat` or a count matrix |
| [Module coherence](https://helenhuangmath.github.io/ModuleViz/coherence.html) | Gene-gene correlation within modules |
| [Public time-course data](https://helenhuangmath.github.io/ModuleViz/public-data.html) | Ready-to-use datasets from the Bioconductor `timecoursedata` package |
| [Vignettes](https://helenhuangmath.github.io/ModuleViz/vignettes.html) | [Complete user guide](https://helenhuangmath.github.io/ModuleViz/articles/ModuleViz.html) · [CD8 T cell exhaustion workflow](https://helenhuangmath.github.io/ModuleViz/articles/cd8-exhaustion-published-data.html) · [Longitudinal heatmap tutorial](https://helenhuangmath.github.io/ModuleViz/articles/longitudinal-heatmap-tutorial.html) |
| [Function reference](https://helenhuangmath.github.io/ModuleViz/reference/index.html) · [Input and output formats](https://helenhuangmath.github.io/ModuleViz/formats.html) | Reference |
| [Q&A](https://helenhuangmath.github.io/ModuleViz/qa.html) | Common questions |
| [`examples/`](examples) | Runnable scripts for each workflow |

After installation the vignettes also open from R, for example
`vignette("ModuleViz")`.

## Citation

If you use ModuleViz in your work, please cite the software:

> Huang H. ModuleViz: an R package for temporal module discovery and
> visualization in longitudinal omics data. R package version 1.0.0 (2026).
> <https://github.com/helenhuangmath/ModuleViz>

```bibtex
@Manual{huang_moduleviz_2026,
  title  = {ModuleViz: an R package for temporal module discovery and visualization in longitudinal omics data},
  author = {Hua Huang},
  year   = {2026},
  note   = {R package version 1.0.0},
  url    = {https://github.com/helenhuangmath/ModuleViz}
}
```

`citation("ModuleViz")` gives the same reference from R.

## Contributing

Bug reports, feature requests and pull requests are welcome. Please use the
[issue tracker](https://github.com/helenhuangmath/ModuleViz/issues) for problems
and questions.

## Author

ModuleViz is developed and maintained by **Hua Huang**
([@helenhuangmath](https://github.com/helenhuangmath)).

## Licence

ModuleViz is released under the [MIT licence](LICENSE).
