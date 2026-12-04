## =============================================================================
## RNA + H3K27ac + H3K27me3 modules in one figure: multi_overview()
##
## Public data, memory vs exhausted CD8 T cells (PubMed 40389726):
##   GSE285248 - RNA-seq   (16 samples: naive TN, memory TMEM, exhausted TEX)
##   GSE285245 - CUT&RUN   (H3K27ac activating, H3K27me3 repressive)
##
## Steps: download the processed matrices (~4.7 MB, cached), pick the genes
## that change between states, cluster them into six RNA modules, map CUT&RUN
## peaks to genes, and draw all three layers with the module trajectories.
##
## Run from the package root:
##   Rscript examples/example_cd8_multi_overview.R
## =============================================================================

## draw nothing to the default device (no stray Rplots.pdf in the package root)
if (!interactive()) grDevices::pdf(NULL)
library(ModuleViz)
library(data.table)

out_dir   <- file.path("examples", "outputs", "cd8_multi_overview")
cache_dir <- file.path("examples", "outputs", "geo_cache")
dir.create(out_dir,   recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

## ---- 1. download the processed GEO matrices --------------------------------
geo_path <- function(gse, file) {
  dest <- file.path(cache_dir, file)
  if (!file.exists(dest))
    utils::download.file(
      sprintf("https://ftp.ncbi.nlm.nih.gov/geo/series/%snnn/%s/suppl/%s",
              substr(gse, 1, 6), gse, file), dest, mode = "wb", quiet = TRUE)
  dest
}
paths <- list(
  rna      = geo_path("GSE285248", "GSE285248_NormRC_filter_wanno.txt.gz"),
  h3k27ac  = geo_path("GSE285245", "GSE285245_NormRC_H3K27ac_wID.txt.gz"),
  h3k27me3 = geo_path("GSE285245", "GSE285245_NormRC_H3K27me3_wID.txt.gz"))

## ---- 2. RNA matrix (one row per gene symbol) and sample metadata -----------
rna_raw  <- fread(paths$rna)
rna_cols <- grep("_RNA_", names(rna_raw), value = TRUE)
rna_raw[, .mean_expr := rowMeans(as.matrix(.SD)), .SDcols = rna_cols]
setorder(rna_raw, Gene.Name, -.mean_expr)          # duplicated symbols: keep the
rna_uniq <- rna_raw[!duplicated(Gene.Name)]        # most highly expressed copy
rna_mat  <- as.matrix(rna_uniq[, ..rna_cols])
rownames(rna_mat) <- rna_uniq$Gene.Name

## sample columns look like  <Infection>_P14_Day<d>_<assay>_Rep<n>_S<n>
make_meta <- function(cols) {
  state <- c(Naive = "TN", Arm = "TMEM", Cl13 = "TEX")[sub("_P14_.*", "", cols)]
  data.table(SampleID   = cols,
             State      = factor(state, levels = c("TN", "TMEM", "TEX")),
             StateOrder = unname(c(TN = 1, TMEM = 2, TEX = 3)[state]))
}
rna_meta <- make_meta(rna_cols)

## ---- 3. genes that change between states (one-way ANOVA, BH) ---------------
log_rna <- log2(rna_mat + 1)
grp     <- rna_meta$State
grand   <- rowMeans(log_rna)
ssb <- 0; ssw <- 0
for (g in levels(grp)) {
  x   <- log_rna[, grp == g, drop = FALSE]
  mg  <- rowMeans(x)
  ssb <- ssb + ncol(x) * (mg - grand)^2
  ssw <- ssw + rowSums((x - mg)^2)
}
df1 <- nlevels(grp) - 1; df2 <- ncol(log_rna) - nlevels(grp)
Fstat <- (ssb / df1) / (ssw / df2)
Fstat[!is.finite(Fstat)] <- 0
padj  <- p.adjust(pf(Fstat, df1, df2, lower.tail = FALSE), method = "BH")
state_mean <- sapply(levels(grp), function(g) rowMeans(log_rna[, grp == g]))
max_lfc    <- apply(state_mean, 1, function(v) diff(range(v)))

keep <- which(padj < 0.01 & max_lfc >= 1 & rowMeans(rna_mat) >= 10)
keep <- head(keep[order(-Fstat[keep])], 3000)      # at most 3000, strongest first
deg_mat <- log_rna[keep, ]
cat(sprintf("%d differentially expressed genes\n", nrow(deg_mat)))

## ---- 4. six RNA modules along TN -> TMEM -> TEX ----------------------------
obj <- longitudinal_cluster(deg_mat, rna_meta, sample_col = "SampleID",
                            time_col = "StateOrder", k = 6, seed = 1,
                            stability = FALSE)

## ---- 5. CUT&RUN: assign each peak to the nearest TSS within 25 kb ----------
gene_tss <- unique(rna_uniq[, .(Chr, TSS = ifelse(Strand == "+", Start, End),
                                Gene = Gene.Name)])
map_peaks_to_nearest_gene <- function(peaks, genes, max_dist = 25000) {
  out <- list()
  for (ch in intersect(unique(peaks$Chr), unique(genes$Chr))) {
    gg <- genes[Chr == ch][order(TSS)]
    pp <- peaks[Chr == ch]
    if (!nrow(gg) || !nrow(pp)) next
    i  <- findInterval(pp$Mid, gg$TSS)
    lo <- pmax(i, 1L); hi <- pmin(i + 1L, nrow(gg))
    dlo <- abs(pp$Mid - gg$TSS[lo]); dhi <- abs(pp$Mid - gg$TSS[hi])
    out[[length(out) + 1L]] <- data.table(
      peakN = pp$peakN, Gene = gg$Gene[ifelse(dlo <= dhi, lo, hi)],
      dist = pmin(dlo, dhi))
  }
  rbindlist(out)[dist <= max_dist]
}
load_cutrun <- function(path, mark) {
  tab   <- fread(path)
  scols <- grep(paste0("_", mark, "_Rep"), names(tab), value = TRUE)
  ann   <- map_peaks_to_nearest_gene(
    tab[, .(peakN, Chr, Mid = as.integer((Start + End) / 2))], gene_tss)
  tab   <- tab[peakN %in% ann$peakN]
  ann   <- ann[match(tab$peakN, peakN)]
  m     <- as.matrix(tab[, ..scols])
  ## "<peak>_<Symbol>": the row-name convention multi_cluster() reads genes from
  rownames(m) <- paste0(ann$peakN, "_", ann$Gene)
  list(mat = log2(m + 1), meta = make_meta(scols))
}
ac  <- load_cutrun(paths$h3k27ac,  "H3K27ac")
me3 <- load_cutrun(paths$h3k27me3, "H3K27me3")

## ---- 6. align the three layers by gene -------------------------------------
## RNA defines the modules and the row order; a gene's peaks are averaged; only
## genes with a peak of both marks are kept.
multi <- multi_cluster(
  list(RNA = obj, H3K27ac = ac$mat, H3K27me3 = me3$mat),
  meta       = list(H3K27ac = ac$meta, H3K27me3 = me3$meta),
  sample_col = "SampleID", time_col = "StateOrder")
print(multi)

## ---- 7. the figure ---------------------------------------------------------
for (ext in c("png", "pdf"))
  res <- multi_overview(
    multi,
    label_features = c("Tcf7", "Sell", "Ccr7", "Il7r", "Klrg1", "Cx3cr1",
                       "Pdcd1", "Tox", "Lag3", "Havcr2", "Entpd1", "Cd101"),
    time_labels    = c("1" = "TN", "2" = "TMEM", "3" = "TEX"),
    time_title     = "Condition",
    file = file.path(out_dir, paste0("RNA_H3K27ac_H3K27me3_modules.", ext)),
    width = 9.6, height = 6.9)

fwrite(res$membership, file.path(out_dir, "module_memberships.txt"), sep = "\t")
## the numbers behind the line panels: module x layer x condition mean z-score
fwrite(res$trend, file.path(out_dir, "module_layer_condition_means.txt"),
       sep = "\t")
print(dcast(res$trend, Cluster + Layer ~ Time, value.var = "z")[
  , lapply(.SD, function(v) if (is.numeric(v)) round(v, 2) else v)])
