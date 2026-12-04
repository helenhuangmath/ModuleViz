## =============================================================================
## One-page multi-omics overview: layer heatmaps + per-module line panels
## =============================================================================

## Mix colours with white: f = 0 leaves them unchanged, f = 1 gives white.
.moduleviz_lighten <- function(cols, f = 0.3) {
  if (!length(cols) || f <= 0) return(cols)
  m <- grDevices::col2rgb(cols) / 255
  setNames(grDevices::rgb(t(m + (1 - m) * min(f, 1))), names(cols))
}

#' Layer heatmaps and module trajectories in one figure.
#'
#' Left: one heatmap panel per layer, all sharing the module split and row
#' order from multi_cluster(), with the columns of every panel split by time
#' point (or ordered condition).  Right: one small panel per module with the
#' mean z-score of every layer at each time point.  One legend row under the
#' figure covers the time points, the z-score scale and the layer lines.
#'
#' @param x a "multi_longi" object, or a named list of layers; a list is passed
#'   to multi_cluster() together with `...`.
#' @param label_features genes / IDs to label on the right of the last heatmap.
#' @param time_labels optional named vector mapping time values to display
#'   labels, e.g. c("1" = "TN", "2" = "TMEM", "3" = "TEX").
#' @param time_title legend title for the time-point colour bar; defaults to
#'   the first layer's time_col.
#' @param layer_colors line colours, one per layer (named or in layer order).
#'   Defaults to dark grey, red, blue, then the "okabe_ito" palette.
#' @param col_fun z-score colour map.  Overrides `zscore_palette`, `lighten`.
#' @param zscore_palette "viridis" (default) or "rdbu", shared by every layer.
#' @param zscore_limits numeric length-2 z-score saturation range.
#' @param cluster_palette discrete palette for the module bar.
#' @param annotation_palette discrete palette for the time-point bar.
#' @param lighten fraction (0-1) by which the heatmap, module and time-point
#'   colours are mixed with white, so that large labels stay readable on top
#'   of a dense heatmap.  0 keeps the palettes as they are.
#' @param module_prefix replaces a leading "Cluster" in the module names
#'   ("Cluster3" -> "C3"); NULL keeps the full names.
#' @param fontsize base text size in points.  The panel titles, gene labels,
#'   axis text and legends are scaled from it.
#' @param line_panel_width width of the column of line panels, in inches.
#' @param na_col colour for genes missing from a layer.
#' @param file optional output path (pdf, png, jpg, tiff or svg).
#' @param width,height size in inches.
#' @param ... passed to multi_cluster() when `x` is a list of layers.
#' @return invisibly, the "multi_longi" object with the HeatmapList in
#'   `$heatmap` and the plotted module means in `$trend`.
multi_overview <- function(x,
                           label_features = NULL,
                           time_labels = NULL,
                           time_title = NULL,
                           layer_colors = NULL,
                           col_fun = NULL,
                           zscore_palette = c("viridis", "rdbu"),
                           zscore_limits = c(-2, 2),
                           cluster_palette = "paired",
                           annotation_palette = "set2",
                           lighten = 0.3,
                           module_prefix = "C",
                           fontsize = 16,
                           line_panel_width = 2.45,
                           na_col = "grey85",
                           file = NULL, width = 9.6, height = 6.9, ...) {
  zscore_palette <- match.arg(zscore_palette)
  if (!inherits(x, "multi_longi")) x <- multi_cluster(x, ...)
  layers  <- x$layers
  nms     <- names(layers)
  n_layer <- length(layers)
  cluster <- x$cluster
  n_mod   <- nlevels(cluster)

  ## ---- time point of every column, on one shared set of levels -------------
  has_time <- vapply(layers, function(L)
    !is.null(L$meta) && L$time_col %in% names(L$meta), logical(1))
  if (any(!has_time))
    stop("multi_overview() needs sample metadata with a time column for every ",
         "layer; missing for: ", paste(nms[!has_time], collapse = ", "),
         call. = FALSE)
  time_of <- lapply(layers, function(L)
    L$meta[[L$time_col]][match(colnames(L$z),
                               as.character(L$meta[[L$sample_col]]))])
  time_levels <- if (all(vapply(time_of, is.numeric, logical(1)))) {
    as.character(sort(unique(unlist(time_of))))
  } else {
    unique(unlist(lapply(seq_len(n_layer), function(i)
      if (!is.null(layers[[i]]$time_levels)) layers[[i]]$time_levels
      else .moduleviz_time_levels(time_of[[i]]))))
  }
  time_show <- time_levels
  if (!is.null(time_labels)) {
    hit <- time_levels %in% names(time_labels)
    time_show[hit] <- as.character(time_labels[time_levels[hit]])
  }
  time_of <- lapply(time_of, function(v)
    factor(time_show[match(as.character(v), time_levels)], levels = time_show))
  n_time <- length(time_show)
  if (is.null(time_title)) time_title <- layers[[1]]$time_col

  ## ---- colours ---------------------------------------------------------------
  if (is.null(col_fun)) {
    zc <- if (zscore_palette == "viridis") grDevices::hcl.colors(7, "viridis")
          else rev(RColorBrewer::brewer.pal(7, "RdBu"))
    col_fun <- circlize::colorRamp2(
      seq(zscore_limits[1], zscore_limits[2], length.out = 7),
      .moduleviz_lighten(zc, lighten))
  }
  time_cols <- .moduleviz_lighten(
    setNames(.moduleviz_discrete_palette(n_time, annotation_palette), time_show),
    lighten)
  clus_cols <- .moduleviz_lighten(
    .moduleviz_cluster_cols(levels(cluster), cluster_palette), lighten)
  line_cols <- c("#333333", "#D6453D", "#3B7DC4")
  if (n_layer > 3)
    line_cols <- c(line_cols, .moduleviz_discrete_palette(8, "okabe_ito")[-8])
  line_cols <- setNames(rep_len(line_cols, n_layer), nms)
  if (!is.null(layer_colors)) {
    if (is.null(names(layer_colors)))
      names(layer_colors) <- nms[seq_along(layer_colors)]
    named <- intersect(names(layer_colors), nms)
    line_cols[named] <- layer_colors[named]
  }

  ## ---- text sizes, all derived from one base size ---------------------------
  s     <- fontsize / 16                 # scales the fixed margins below
  fs    <- list(title = fontsize * 1.25, row = fontsize, gene = fontsize * 1.06,
                sub = fontsize * 0.97, legend = fontsize * 0.94)
  mm    <- function(v) unit(v * s, "mm")
  leg   <- .moduleviz_legend_gp(fs$legend)
  mod_names <- levels(cluster)
  if (!is.null(module_prefix))
    mod_names <- sub("^Cluster", module_prefix, mod_names)

  ## ---- module mean of every layer at every time point -----------------------
  trend <- lapply(seq_len(n_layer), function(i) {
    z <- layers[[i]]$z
    m <- vapply(time_show, function(tp) {
      v <- rowMeans(z[, time_of[[i]] == tp, drop = FALSE], na.rm = TRUE)
      tapply(v, cluster, mean, na.rm = TRUE)[levels(cluster)]
    }, numeric(n_mod))
    matrix(m, nrow = n_mod, dimnames = list(levels(cluster), time_show))
  })
  names(trend) <- nms
  top  <- max(abs(unlist(trend)), na.rm = TRUE)
  if (!is.finite(top) || top == 0) top <- 1
  ylim <- c(-1, 1) * top * 1.15
  steps  <- c(0.1, 0.25, 0.5, 1, 2, 5)
  ytick  <- max(steps[steps * 1.1 < ylim[2]], steps[1])
  yticks <- c(-ytick, 0, ytick)          # the same y axis in every line panel

  ## ---- heatmap panels ---------------------------------------------------------
  marks <- integer(0)
  if (length(label_features))
    marks <- which(x$genes %in% label_features |
                     x$membership$ID %in% label_features)
  panel <- function(i) {
    L <- layers[[i]]
    first <- i == 1; last <- i == n_layer
    Heatmap(
      L$z, name = nms[i], col = col_fun, na_col = na_col,
      row_split = cluster, cluster_rows = FALSE, cluster_row_slices = FALSE,
      row_title = sprintf("%s (%d)", mod_names, as.integer(table(cluster))),
      row_title_rot = 0, row_title_gp = gpar(fontsize = fs$row),
      row_gap = mm(1.2), show_row_names = FALSE,
      column_split = time_of[[i]], column_gap = mm(0.6),
      cluster_columns = FALSE, cluster_column_slices = FALSE,
      show_column_names = FALSE,
      column_title = nms[i], column_title_gp = gpar(fontsize = fs$title),
      top_annotation = HeatmapAnnotation(
        Time = time_of[[i]], col = list(Time = time_cols),
        show_annotation_name = FALSE, show_legend = FALSE,
        simple_anno_size = mm(3.5)),
      left_annotation = if (first) rowAnnotation(
        Cluster = cluster, col = list(Cluster = clus_cols),
        show_annotation_name = FALSE, show_legend = FALSE,
        simple_anno_size = mm(2.5)),
      right_annotation = if (last && length(marks)) rowAnnotation(
        mark = anno_mark(at = marks, labels = x$genes[marks],
                         labels_gp = gpar(fontsize = fs$gene,
                                          fontface = "italic"),
                         link_gp = gpar(lwd = 0.6), link_width = mm(5),
                         padding = mm(1.5)),
        show_annotation_name = FALSE),
      show_heatmap_legend = FALSE, use_raster = TRUE, raster_quality = 3)
  }
  ht <- Reduce(`+`, lapply(seq_len(n_layer), panel))

  ## ---- one legend row: time points, z-score, layer lines --------------------
  legends <- packLegend(
    Legend(title = time_title, labels = time_show,
           legend_gp = gpar(fill = unname(time_cols)), nrow = 1,
           title_position = "lefttop", grid_height = mm(4.5),
           grid_width = mm(4.5), gap = mm(2),
           title_gp = leg$title_gp, labels_gp = leg$labels_gp),
    Legend(col_fun = col_fun, title = "z-score", direction = "horizontal",
           title_position = "lefttop",
           at = c(zscore_limits[1], mean(zscore_limits), zscore_limits[2]),
           legend_width = unit(3 * s, "cm"), grid_height = mm(3.5),
           title_gp = leg$title_gp, labels_gp = leg$labels_gp),
    Legend(labels = nms, type = "lines",
           legend_gp = gpar(col = unname(line_cols), lwd = 2.5), nrow = 1,
           labels_gp = leg$labels_gp, grid_width = mm(5.5), gap = mm(2)),
    direction = "horizontal", gap = mm(4))

  draw_it <- function() {
    xr <- c(0.55, n_time + 0.45)
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(
      1, 2, widths = grid::unit.c(unit(1, "npc") - unit(line_panel_width, "in"),
                                  unit(line_panel_width, "in")))))
    ## heatmaps; the bottom padding leaves room for the legend row
    grid::pushViewport(grid::viewport(layout.pos.col = 1))
    draw(ht, newpage = FALSE, show_heatmap_legend = FALSE,
         show_annotation_legend = FALSE, ht_gap = mm(3),
         padding = grid::unit.c(mm(15), mm(2), mm(2), mm(2)))
    grid::popViewport()
    ## line panels: one per module, all the same height and y axis
    grid::pushViewport(grid::viewport(layout.pos.col = 2))
    grid::pushViewport(grid::viewport(
      x = mm(11), y = mm(24), just = c("left", "bottom"),
      width = unit(1, "npc") - mm(22), height = unit(1, "npc") - mm(36),
      layout = grid::grid.layout(n_mod, 1)))
    grid::grid.text("Mean z-score", y = unit(1, "npc") + mm(6),
                    gp = gpar(fontsize = fs$sub))
    for (i in seq_len(n_mod)) {
      grid::pushViewport(grid::viewport(layout.pos.row = i))
      grid::pushViewport(grid::viewport(
        y = 0.5, height = unit(1, "npc") - mm(2.2), xscale = xr, yscale = ylim))
      grid::grid.rect(gp = gpar(fill = NA, col = "black", lwd = 0.8))
      grid::grid.lines(unit(xr, "native"), unit(c(0, 0), "native"),
                       gp = gpar(col = "grey75", lwd = 0.7))
      for (nm in rev(nms)) {             # first layer drawn last, on top
        y  <- trend[[nm]][i, ]
        ok <- which(is.finite(y))
        if (length(ok) > 1)
          grid::grid.lines(unit(ok, "native"), unit(y[ok], "native"),
                           gp = gpar(col = line_cols[[nm]], lwd = 2.2))
        if (length(ok))
          grid::grid.points(unit(ok, "native"), unit(y[ok], "native"),
                            pch = 16, size = mm(1.8),
                            gp = gpar(col = line_cols[[nm]]))
      }
      grid::grid.segments(mm(-1.2), unit(yticks, "native"), unit(0, "npc"),
                          unit(yticks, "native"), gp = gpar(lwd = 0.8))
      grid::grid.text(yticks, x = mm(-2), y = unit(yticks, "native"),
                      just = "right", gp = gpar(fontsize = fs$sub - 2.5 * s))
      grid::grid.text(mod_names[i], x = unit(1, "npc") + mm(1.5), just = "left",
                      gp = gpar(fontsize = fs$row))
      if (i == n_mod)
        grid::grid.text(time_show, x = unit(seq_len(n_time), "native"),
                        y = mm(-4.5), gp = gpar(fontsize = fs$sub - 1.5 * s))
      grid::popViewport(2)
    }
    grid::popViewport(3)
    draw(legends, x = unit(0.5, "npc"), y = mm(1.5), just = "bottom")
  }
  if (!is.null(file)) {
    .moduleviz_write_plot(file, width, height, draw_it)
  } else {
    draw_it()
  }

  x$heatmap <- ht
  x$trend <- rbindlist(lapply(nms, function(nm)
    data.table(Layer = nm, Cluster = rep(levels(cluster), n_time),
               Time = rep(time_show, each = n_mod),
               z = as.vector(trend[[nm]]))))
  invisible(x)
}
