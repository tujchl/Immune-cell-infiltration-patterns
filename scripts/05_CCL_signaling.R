# Figures 4C-D, 4F and S9. Start with CellChat interaction probabilities
# and RNA summaries, analyzed separately in each cancer.
out = file.path(Sys.getenv("OUTPUT_DIR", "results"), "05_CCL")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save_tab = function(x, name) {
  write.table(x, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE)
}
pairs = read.delim("data/cellchat_pairs.tsv")
cells = read.delim("data/celltype_CCL.tsv")
blood = read.delim("data/blood_CCL.tsv")
cancers = c(GSE207493 = "KIRC", GSE131907 = "LUAD")
pairs$cancer = unname(cancers[pairs$dataset])
stopifnot(!anyNA(pairs$cancer), all(pairs$prob > 0), all(pairs$pval <= 0.05),
          setequal(pairs$source, c("Monocyte-S1", "Monocyte-Neg")))

# The input contains nonzero interactions passing the CellChat permutation threshold.
# Sums are descriptive. Interaction P values do not test the contrast between groups.
strength = aggregate(prob ~ cancer + pathway + source + target, pairs, sum)
totals = as.data.frame(xtabs(prob ~ cancer + pathway + source, strength),
                       responseName = "prob", stringsAsFactors = FALSE)
save_tab(strength, "targets.tsv")
save_tab(totals, "outgoing.tsv")
pdf(file.path(out, "Figure_4_CCL.pdf"), width = 9, height = 5)
par(mar = c(9,4,3,1))
for (ca in cancers) {
  z = subset(strength, cancer == ca & pathway == "CCL")
  z$source = factor(z$source, levels = c("Monocyte-S1","Monocyte-Neg"))
  mat = xtabs(prob ~ source + target, z)
  barplot(mat, beside = TRUE, col = c("#138775","#B5BFCD"), border = NA,
          las = 2, cex.names = 0.76, ylab = "Summed communication probability",
          main = paste(ca, " |  Predicted outgoing CCL signaling"),
          ylim = c(0, max(mat)*1.28), space = c(0,0.8))
  legend("topright", rownames(mat), fill = c("#138775","#B5BFCD"), bty = "n", horiz = TRUE)
}
invisible(dev.off())

# Compare sorted blood monocytes from the same four donors in GSE107011.
stopifnot(all(table(blood$donor, blood$subset) == 1), nrow(blood) == 12)
genes = c("CCL3","CCL4","CCL5")
pdf(file.path(out, "Figure_4F.pdf"), width = 9, height = 4)
par(mfrow = c(1,3), mar = c(3,4,2,1))
results = list()
for (g in genes) {
  u = xtabs(blood[[g]] ~ donor + subset, blood)
  im = u[, "IM"]
  cm = u[, "CM"]
  ncm = u[, "NCM"]
  results[[g]] = data.frame(gene = g, donors = nrow(u), IM_median = median(im),
    pooled_others_median = median(c(cm,ncm)),
    rank_sum_P = wilcox.test(im, c(cm,ncm), exact = TRUE)$p.value,
    paired_P = wilcox.test(im, (cm+ncm)/2, paired = TRUE, exact = TRUE)$p.value)
  v = u[, c("CM","IM","NCM")]
  matplot(1:3, t(v), type = "b", lty = 1, pch = 16, col = "#53708E99", xaxt = "n",
          xlab = "", ylab = "TPM", main = g, ylim = c(0, max(v)*1.08))
  axis(1, 1:3, colnames(v))
}
invisible(dev.off())
save_tab(do.call(rbind, results), "blood_tests.tsv")

# All annotated cell populations. Area encodes detection and color encodes log(1 + mean).
cells$log_mean = log1p(cells$mean_10k)
save_tab(cells, "celltype_expression.tsv")
pdf(file.path(out, "Figure_S9.pdf"), width = 9, height = 6)
par(mfrow = c(1,2), mar = c(5,9,3,1))
for (ca in cancers) {
  d = cells[cells$cancer == ca, ]
  names_y = rev(sort(unique(d$cell)))
  pal = colorRampPalette(c("#DDEAF3","#146292","#103663"))(101)
  point_colors = pal[1 + round(100*d$log_mean/max(d$log_mean))]
  plot(match(d$gene, genes), match(d$cell, names_y), pch = 21, bg = point_colors,
       col = NA, cex = 4 * sqrt(d$pct/100), axes = FALSE, xlim = c(0.5,3.5),
       ylim = c(0.5, length(names_y)+0.5), xlab = "", ylab = "", main = ca)
  axis(1, 1:3, genes, tick = FALSE)
  axis(2, seq_along(names_y), names_y, las = 1, tick = FALSE, cex.axis = 0.8)
  mtext("Area shows detection frequency", 1, line = 2, cex = 0.8)
  mtext("Darker blue indicates higher mean expression", 1, line = 3, cex = 0.75)
}
invisible(dev.off())
capture.output(sessionInfo(), file = file.path(out, "session.txt"))
