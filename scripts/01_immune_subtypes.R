# Figure 1A-C, 1E and 3G. Run at the repository root.
# The archived H matrix defines the reported subtypes. The tree only orders profiles.
options(stringsAsFactors = FALSE)
out = file.path(Sys.getenv("OUTPUT_DIR", "results"), "01_subtypes")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save_tab = function(x, name) {
  write.table(x, file.path(out, name), sep = "\t", row.names = FALSE, quote = FALSE)
}
x = read.delim("data/profiles.tsv", check.names = FALSE)
fit = readRDS("data/rank3.rds")
H = fit$H
W = fit$W
n = nrow(x)
stopifnot(n == 4929, !anyDuplicated(x$profile), identical(x$profile, colnames(H)),
          nrow(H) == 3, ncol(W) == 3, nrow(W) == 18, fit$nrun == 20,
          all(rownames(W) %in% names(x)), length(fit$consensus_counts) == n^2)
group = max.col(t(H), ties.method = "first")
stopifnot(all(paste0("S", group) == x$subtype), all(table(group) == c(1368, 1727, 1834)))

# Optional, time-consuming independent fit on the same 18 fractions. Component labels
# can permute. Keep this fit separate from the published labels and all downstream files.
if ("--refit" %in% commandArgs(trailingOnly = TRUE)) {
  if (!requireNamespace("NMF", quietly = TRUE)) stop("Install NMF to run --refit")
  TME = t(as.matrix(x[, rownames(W)]))
  colnames(TME) = x$profile
  result = NMF::nmf(TME, 3, method = "brunet", seed = 123, nrun = 20)
  saveRDS(result, file.path(out, "independent_rank3.rds"))
}

cc = matrix(as.integer(fit$consensus_counts), n, n) / fit$nrun
stopifnot(all(diag(cc) == 1), min(cc) >= 0, max(cc) <= 1)
hc = hclust(as.dist(1 - cc), method = "average")
ix = order(group, match(seq_len(n), hc$order))
save_tab(data.frame(profile = x$profile[ix], subtype = x$subtype[ix], plot_order = seq_len(n)),
         "profile_order.tsv")
wt = W / rowSums(W)
colnames(wt) = paste0("S", 1:3)
save_tab(data.frame(cell_type = rownames(W), wt), "relative_weights.tsv")

# Display the consensus matrix at plotting resolution, preserving both axes.
pal = colorRampPalette(c("#313695", "#74add1", "#ffffbf", "#f46d43", "#a50026"))(21)
sel = unique(round(seq(1, n, length.out = 1800)))
pos = ix[sel]
pdf(file.path(out, "Figure_1A.pdf"), width = 6, height = 6)
par(mar = c(1, 3, 3, 1))
z = cc[pos, rev(pos)]
image(z, col = pal, zlim = c(0, 1), axes = FALSE, useRaster = TRUE, asp = 1,
      xlab = "", ylab = "", main = "NMF consensus across 20 runs")
at = (cumsum(table(group)) - table(group) / 2) / n
axis(3, at, labels = names(table(x$subtype)), tick = FALSE, line = -0.8)
axis(2, 1 - at, labels = names(table(x$subtype)), tick = FALSE, las = 1)
invisible(dev.off())

pdf(file.path(out, "Figure_1B.pdf"), width = 5.3, height = 6.8)
par(mar = c(2, 15, 3, 1))
image(t(wt[nrow(wt):1, ]), zlim = c(0, 1), col = pal, axes = FALSE,
      xlab = "", ylab = "", main = "Relative NMF weights")
axis(3, seq(0, 1, length.out = 3), colnames(wt), tick = FALSE, line = -0.8)
labels = gsub("_", " ", sub("_CIBERSORT$", "", rownames(wt)))
labels = sub("T cells regulatory .Tregs.", "Regulatory T cells", labels, fixed = TRUE)
axis(2, seq(0, 1, length.out = nrow(wt)), rev(labels), las = 1, tick = FALSE, cex.axis = 0.82)
invisible(dev.off())

features = c("1C" = "Monocytes_CIBERSORT", "1E" = "ssGSEA_monocyte", "3G" = "ssGSEA_intermediate")
titles = c("Monocyte fraction", "Monocyte ssGSEA", "Intermediate ssGSEA")
pdf(file.path(out, "Figures_1C_1E_3G.pdf"), width = 10, height = 4)
par(mfrow = c(1, 3), mar = c(3, 4, 3, 1))
set.seed(123)
tests = list()
for (i in seq_along(features)) {
  y = x[[features[i]]]
  valid = is.finite(y)
  stopifnot(sum(valid) == c(4929, 4833, 4833)[i])
  boxplot(y ~ x$subtype, outline = FALSE, border = NA, main = titles[i],
          ylim = range(y[valid]), xlab = "", ylab = "")
  points(jitter(group[valid], amount = 0.17), y[valid], col = "#5F636821", pch = 16, cex = 0.4)
  boxplot(y ~ x$subtype, add = TRUE, axes = FALSE, outline = FALSE,
          col = c("#43A58E", "#709AD0", "#DF896A"), boxwex = 0.5)
  for (k in 2:3) {
    p = wilcox.test(y[group == 1], y[group == k], exact = FALSE)$p.value
    tests[[length(tests) + 1]] = data.frame(panel = names(features)[i], n = sum(valid),
                                            reference = "S1", comparison = paste0("S", k), p = p)
  }
}
invisible(dev.off())
save_tab(do.call(rbind, tests), "wilcoxon.tsv")
capture.output(sessionInfo(), file = file.path(out, "session.txt"))
