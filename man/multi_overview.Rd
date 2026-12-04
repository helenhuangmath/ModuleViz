\name{multi_overview}
\alias{multi_overview}
\title{Layer heatmaps and module trajectories in one figure}
\description{
A one-page summary of a multi-omics module analysis. On the left, one heatmap
panel per layer (for example RNA | H3K27ac | H3K27me3), all sharing the module
split and row order from \code{multi_cluster()}, with the columns of every
panel split by time point or ordered condition. On the right, one small panel
per module showing the mean z-score of every layer at each time point. A single
legend row under the figure covers the time points, the z-score scale, and the
layer lines.
}
\usage{
multi_overview(x, label_features = NULL, time_labels = NULL,
  time_title = NULL, layer_colors = NULL, col_fun = NULL,
  zscore_palette = c("viridis", "rdbu"), zscore_limits = c(-2, 2),
  cluster_palette = "paired", annotation_palette = "set2",
  lighten = 0.3, module_prefix = "C", fontsize = 16,
  line_panel_width = 2.45, na_col = "grey85",
  file = NULL, width = 9.6, height = 6.9, ...)
}
\arguments{
\item{x}{A \code{multi_longi} object, or a named list of layers; a list is
passed to \code{multi_cluster()} together with \code{...}.}
\item{label_features}{Genes or IDs to label on the right of the last heatmap.
Features absent from the aligned gene set are skipped.}
\item{time_labels}{Optional named vector mapping time values to display labels,
for example \code{c("1" = "TN", "2" = "TMEM", "3" = "TEX")}.}
\item{time_title}{Legend title for the time-point colour bar. Defaults to the
time column of the first layer.}
\item{layer_colors}{Line colours, one per layer, named by layer or given in
layer order. Defaults to dark grey, red, and blue, followed by the
\code{"okabe_ito"} palette.}
\item{col_fun}{Optional z-score colour function. Overrides
\code{zscore_palette} and \code{lighten} for the heatmaps.}
\item{zscore_palette}{\code{"viridis"} (default) or \code{"rdbu"}, shared by
every layer.}
\item{zscore_limits}{Numeric length-2 z-score saturation range.}
\item{cluster_palette}{Discrete palette for the module bar.}
\item{annotation_palette}{Discrete palette for the time-point bar.}
\item{lighten}{Fraction between 0 and 1 by which the heatmap, module, and
time-point colours are mixed with white, so that large labels stay readable
beside a dense heatmap. \code{0} keeps the palettes unchanged.}
\item{module_prefix}{Replaces a leading \code{"Cluster"} in the module names
(\code{"Cluster3"} becomes \code{"C3"}). \code{NULL} keeps the full names.}
\item{fontsize}{Base text size in points. Panel titles, gene labels, axis
text, legends, and the fixed margins are scaled from it.}
\item{line_panel_width}{Width of the column of line panels, in inches.}
\item{na_col}{Colour for genes missing from a layer.}
\item{file}{Optional output path (pdf, png, jpg, tiff, or svg).}
\item{width, height}{Figure dimensions in inches.}
\item{...}{Passed to \code{multi_cluster()} when \code{x} is a list.}
}
\details{
Every layer needs sample metadata with a time column. Columns are grouped by
time point only; when the layers also have a group column, the line panels
average over the groups, and \code{\link{multi_lineplot}} is the better choice
for comparing groups.

Each point in a line panel is the mean z-score over the module's genes and the
samples of that time point. All line panels share one y axis.

The defaults (16 pt text on a 9.6 x 6.9 inch page) suit a slide or a full-width
figure. For a smaller figure, lower \code{fontsize} together with \code{width}
and \code{height}.
}
\value{Invisibly, the \code{multi_longi} object with the \code{HeatmapList} in
\code{heatmap} and the plotted module means in \code{trend}, a
\code{data.table} with columns \code{Layer}, \code{Cluster}, \code{Time}, and
\code{z}.}
\seealso{\code{\link{multi_cluster}}, \code{\link{multi_heatmap}},
\code{\link{multi_lineplot}}}
\examples{
data("heatmap_example", package = "ModuleViz")
mat <- heatmap_example$mat
atac <- mat[rep(rownames(mat), each = 2), ]
rownames(atac) <- paste0("peak", seq_len(nrow(atac)), "_", rownames(atac))
x <- multi_cluster(list(RNA = mat, ATAC = atac),
                   meta = heatmap_example$meta, sample_col = "SampleID",
                   time_col = "TimeHr", k = 4, stability = FALSE)
res <- multi_overview(x, label_features = c("Gene001", "Gene031"),
                      time_title = "Hour", fontsize = 11)
head(res$trend)
}
