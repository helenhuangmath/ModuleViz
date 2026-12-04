## Regression tests for the issues found in the 2026-12-01 review.

test_that("modules peaking together are ordered rising before falling", {
  ## A = (0, 2, 1) rises overall, B = (1, 2, 0) falls; both peak in the middle
  z <- rbind(a1 = c(0, 2, 1), a2 = c(0, 2, 1), b1 = c(1, 2, 0), b2 = c(1, 2, 0))
  rk <- ModuleViz:::.order_clusters_temporal(z, c(1L, 1L, 2L, 2L),
                                             c("t1", "t2", "t3"),
                                             c("t1", "t2", "t3"))
  expect_equal(unname(rk), c(1L, 1L, 2L, 2L))
  rk2 <- ModuleViz:::.order_clusters_temporal(z[c(3, 4, 1, 2), ],
                                              c(1L, 1L, 2L, 2L),
                                              c("t1", "t2", "t3"),
                                              c("t1", "t2", "t3"))
  expect_equal(unname(rk2), c(2L, 2L, 1L, 1L))
})

test_that("a dist_method the algorithm cannot use is reported, not ignored", {
  ex <- example_data()
  cl <- function(method, dist_method)
    longitudinal_cluster(ex$mat, ex$meta, time_col = "TimeHr", k = 4,
                         method = method, dist_method = dist_method,
                         stability = FALSE)
  expect_warning(km <- cl("kmeans", "correlation"), "Euclidean distance was used")
  expect_equal(km$params$dist_method, "euclidean")
  expect_warning(ca <- cl("clara", "correlation"), "Euclidean distance was used")
  expect_equal(ca$params$dist_method, "euclidean")
  expect_no_warning(cl("clara", "manhattan"))
  for (m in c("hierarchical", "pam", "fuzzy")) {
    expect_no_warning(obj <- cl(m, "correlation"))
    expect_equal(obj$params$dist_method, "correlation")
  }
  ## one warning for the whole call, including the stability resampling
  w <- 0L
  withCallingHandlers(
    longitudinal_cluster(ex$mat, ex$meta, time_col = "TimeHr", k = 4,
                         dist_method = "correlation", n_resample = 3),
    warning = function(cond) { w <<- w + 1L; invokeRestart("muffleWarning") })
  expect_equal(w, 1L)
})

test_that("choose_k scores the silhouette on the distance k-means used", {
  z <- zscore_rows(example_data()$mat)
  eu <- choose_k(z, k_range = 2:5, method = "kmeans")
  expect_warning(co <- choose_k(z, k_range = 2:5, method = "kmeans",
                                dist_method = "correlation"),
                 "Euclidean distance was used")
  expect_equal(co$mean_silhouette, eu$mean_silhouette)
  expect_equal(co$tot_withinss, eu$tot_withinss)
})

test_that("fuzzy clustering is seed-independent and reports non-convergence", {
  ex <- example_data()
  fz <- function(seed)
    longitudinal_cluster(ex$mat, ex$meta, time_col = "TimeHr", k = 4,
                         method = "fuzzy", seed = seed, stability = FALSE)
  expect_identical(fz(1)$membership, fz(2)$membership)
  ## non-convergence cannot be reached through the public interface (maxit is
  ## fixed at 2000 there), so the internal clustering step is tested directly
  z <- zscore_rows(ex$mat)
  expect_warning(
    ModuleViz:::.cluster_once(z, k = 4, method = "fuzzy", fuzzy_maxit = 5),
    "did not converge")
})

test_that("cluster_stability counts failed resamples instead of hiding them", {
  z <- zscore_rows(example_data()$mat)
  ## fuzzy needs k <= n/2 - 1: k = 25 fits 60 features but no 48-row subsample
  ref <- ModuleViz:::.cluster_once(z, k = 25, method = "fuzzy")
  expect_warning(
    st <- cluster_stability(z, as.integer(ref), k = 25, method = "fuzzy",
                            n_resample = 5),
    "failed in 5 of 5 resamples")
  expect_true(all(is.na(st$MeanJaccard)))
  expect_equal(unique(st$NFailed), 5L)
  expect_equal(attr(st, "n_failed"), 5L)
  expect_match(attr(st, "first_error"), "needs k <=")

  km <- stats::kmeans(z, centers = 4, nstart = 10)$cluster
  expect_no_warning(ok <- cluster_stability(z, km, k = 4, n_resample = 5))
  expect_equal(unique(ok$NFailed), 0L)
  expect_false(anyNA(ok$MeanJaccard))
})

## Regression tests for the issues found in the 2026-12-03 review.

test_that("raw multi-omics layers keep character time in its own order", {
  set.seed(1)
  meta <- data.frame(SampleID = paste0("s", 1:9),
                     State = rep(c("naive", "memory", "exhausted"), each = 3),
                     stringsAsFactors = FALSE)
  genes <- paste0("g", 1:40)
  base <- matrix(rep(c(2, 0, -2), each = 3), 40, 9, byrow = TRUE)
  base[21:40, ] <- -base[21:40, ]
  rna <- base + matrix(rnorm(360, sd = 0.2), 40)
  dimnames(rna) <- list(genes, meta$SampleID)
  atac <- base + matrix(rnorm(360, sd = 0.2), 40)
  dimnames(atac) <- list(paste0("pk", 1:40, "_", genes), meta$SampleID)
  states <- c("naive", "memory", "exhausted")

  ## the following layer is drawn in the same column order as the reference
  x <- multi_cluster(list(RNA = rna, ATAC = atac), meta = meta,
                     time_col = "State", k = 2, stability = FALSE)
  expect_equal(unique(as.character(x$layers$RNA$meta$State)), states)
  expect_equal(unique(as.character(x$layers$ATAC$meta$State)), states)
  expect_equal(colnames(x$layers$ATAC$z), colnames(x$layers$RNA$z))

  ## joint clustering orders the modules on that time order, not alphabetically
  j <- multi_cluster(list(RNA = rna, ATAC = atac), meta = meta,
                     time_col = "State", cluster_by = "joint", k = 2,
                     stability = FALSE)
  expect_equal(j$reference$params$time_levels, states)
  first <- j$layers$RNA$z[j$cluster == "Cluster1", , drop = FALSE]
  by_state <- tapply(colMeans(first), j$layers$RNA$meta$State, mean)
  expect_gt(by_state[["naive"]], by_state[["exhausted"]])
  expect_equal(levels(multi_lineplot(j)$data$Time), states)

  ## a group that lacks an early time point does not reorder the time axis
  meta2 <- rbind(
    data.frame(SampleID = paste0("b", 1:6), G = "B",
               State = rep(states, each = 2), stringsAsFactors = FALSE),
    data.frame(SampleID = paste0("a", 1:4), G = "A",
               State = rep(states[c(1, 3)], each = 2), stringsAsFactors = FALSE))
  m1 <- matrix(rnorm(200), 20, 10, dimnames = list(genes[1:20], meta2$SampleID))
  m2 <- m1 + rnorm(200, sd = 0.1)
  j2 <- multi_cluster(list(L1 = m1, L2 = m2), meta = meta2, time_col = "State",
                      group_col = "G", cluster_by = "joint", k = 2,
                      gene_of = function(id) id, stability = FALSE)
  expect_equal(j2$reference$params$time_levels, states)
  expect_equal(levels(multi_lineplot(j2)$data$Time), states)
})

test_that("the first column of every group keeps its time label", {
  meta <- data.frame(SampleID = paste0("x", 1:5), G = c("A", "A", "A", "B", "B"),
                     T = c(0, 24, 24, 24, 24))
  set.seed(1)
  m <- matrix(rnorm(100), 20, 5,
              dimnames = list(paste0("f", 1:20), meta$SampleID))
  obj <- longitudinal_cluster(m, meta, time_col = "T", group_col = "G", k = 2,
                              stability = FALSE)
  labs <- ModuleViz:::.moduleviz_column_labels(obj$z, obj$meta, "T", "time",
                                               "G")$labels
  expect_equal(labs, c("0", "24", "", "24", ""))
  ## without a group, repeated time points are still printed once
  expect_equal(ModuleViz:::.moduleviz_column_labels(obj$z, obj$meta, "T",
                                                    "time")$labels,
               c("0", "24", "", "", ""))
})

test_that("the influenza microarray example is not log-transformed twice", {
  skip_if_not_installed("timecoursedata")
  expect_no_warning(
    ex <- load_real_timecourse_example("influenza_mouse", top_n_features = Inf))
  expect_false(anyNA(ex$mat))
  ## log2 intensities reach ~19; a second log2 would cap them near 4.3
  expect_gt(max(ex$mat), 10)
})
