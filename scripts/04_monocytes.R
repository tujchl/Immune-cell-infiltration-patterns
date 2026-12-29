# Figures 3F, S5C and S6. Begin with annotated tumor monocytes from KIRC and LUAD.
options(Seurat.object.assay.version = "v3")
suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})
out = file.path(Sys.getenv("OUTPUT_DIR", "results"), "04_monocytes")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save_tab = function(x, name) {
  write.table(x, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE)
}
sig = read.delim("data/signatures.tsv")
sig = sig[startsWith(sig$signature, "sc_"), ]
genes = split(sig$gene, sub("^sc_", "", sig$signature))
de = read.delim("data/cell_markers.tsv")
de = de[de$p_val_adj < 0.05, ]
both = merge(de[de$cancer == "KIRC", ], de[de$cancer == "LUAD", ],
             by = "SYMBOL", suffixes = c("_KIRC","_LUAD"))
same = both[both$avg_log2FC_KIRC * both$avg_log2FC_LUAD > 0, ]
same = same[order(-sign(same$avg_log2FC_KIRC), same$SYMBOL), ]
stopifnot(nrow(both) == 39, nrow(same) == 32)
save_tab(same, "concordant_markers.tsv")

# Use the v4 mean-expression definition when rechecking FindMarkers under Seurat 5.
# Preserve the archived adjusted P values for selection and for the paired summaries.
avg_v4 = function(x) log2(Matrix::rowMeans(expm1(x)) + 1)
summary_scores = concordance = list()
pdf(file.path(out, "Figure_S6C_tumors.pdf"), width = 9, height = 7)
for (ca in c("KIRC", "LUAD")) {
  input = readRDS(file.path("data", paste0(ca, "_monocytes.rds")))
  m = input$meta
  stopifnot(identical(colnames(input$counts), m$cell), !anyDuplicated(m$cell),
            setequal(m$group, c("S1", "Neg")))
  mono = CreateSeuratObject(counts = input$counts, min.cells = 0, min.features = 0)
  mono = NormalizeData(mono, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  stopifnot(identical(colnames(mono), m$cell), identical(rownames(mono), rownames(input$counts)))
  mono$group = m$group
  for (s in names(genes)) {
    stopifnot(all(genes[[s]] %in% rownames(mono)))
    mono = AddModuleScore(mono, features = list(genes[[s]]), name = "Module",
                          seed = 1, nbin = 24, ctrl = 100, assay = "RNA")
    for (g in c("S1","Neg")) {
      v = mono$Module1[m$group == g]
      summary_scores[[paste(ca,s,g)]] = data.frame(cancer = ca, signature = s, group = g,
        cells = length(v), mean_score = mean(v), positive_pct = 100 * mean(v > 0),
        dotplot_before_z = log(mean(exp(v))))
    }
  }

  # Cell-level analysis is exploratory. Recompute it separately from the archived calls.
  check = FindMarkers(mono, ident.1 = "S1", ident.2 = "Neg", group.by = "group",
                      test.use = "wilcox_limma", mean.fxn = avg_v4, min.pct = 0.10,
                      logfc.threshold = 0.25, base = 2, verbose = FALSE)
  save_tab(data.frame(SYMBOL = rownames(check), check), paste0(ca, "_FindMarkers.tsv"))

  # Average counts per 10,000 within each donor and group before the log transformation.
  a = input$counts
  vals = sweep(as.matrix(a[same$SYMBOL, , drop = FALSE]), 2, Matrix::colSums(a), "/") * 10000
  patients = sort(unique(m$donor))
  counts = table(factor(m$donor, levels = patients), m$group)
  save_tab(data.frame(donor = patients, as.matrix(unclass(counts))), paste0(ca, "_contributions.tsv"))
  means = function(g) {
    z = vapply(patients, function(donor) {
      j = m$donor == donor & m$group == g
      if (!any(j)) return(rep(NA_real_, nrow(vals)))
      log2(1 + rowMeans(vals[, j, drop = FALSE]))
    }, numeric(nrow(vals)))
    rownames(z) = same$SYMBOL
    z
  }
  a1 = means("S1")
  a0 = means("Neg")
  paired = counts[, "S1"] > 0 & counts[, "Neg"] > 0
  delta = (a1 - a0)[, paired, drop = FALSE]
  save_tab(data.frame(SYMBOL = same$SYMBOL, delta), paste0(ca, "_paired_differences.tsv"))
  concordance[[ca]] = data.frame(cancer = ca, SYMBOL = same$SYMBOL, pairs = sum(paired),
    concordant = rowSums(sign(delta) == sign(same$avg_log2FC_KIRC)), tied = rowSums(delta == 0))

  z = t(scale(t(cbind(a0, a1))))
  z[z < -2] = -2
  z[z > 2] = 2
  par(mar = c(6,8,4,1), bg = "white")
  plot.new()
  plot.window(xlim = c(0.5, ncol(z)+0.5), ylim = c(0.5, nrow(z)+0.5), xaxs = "i", yaxs = "i")
  rect(0.5, 0.5, ncol(z)+0.5, nrow(z)+0.5, col = "#D6D9DD", border = NA)
  image(seq_len(ncol(z)), seq_len(nrow(z)), t(z[nrow(z):1, ]), add = TRUE,
        col = colorRampPalette(c("#235589","#FFFFFF","#AC332C"))(101), zlim = c(-2,2))
  abline(v = ncol(a0)+0.5, lwd = 2, col = "white")
  axis(1, seq_len(ncol(z)), colnames(z), las = 2, cex.axis = 0.66, tick = FALSE)
  axis(2, seq_len(nrow(z)), rev(rownames(z)), las = 1, tick = FALSE, cex.axis = 0.72)
  title(main = paste(ca, " |  Neg and S1 monocytes by donor"), line = 2)
  mtext("Neg", 3, at = (ncol(a0)+1)/2)
  mtext("S1", 3, at = (3*ncol(a0)+1)/2)
}
invisible(dev.off())
stats = do.call(rbind, summary_scores)
stats$dotplot_z = ave(stats$dotplot_before_z, stats$cancer, stats$signature,
                      FUN = function(z) as.numeric(scale(z)))
save_tab(stats, "module_scores.tsv")
save_tab(do.call(rbind, concordance), "patient_concordance.tsv")
pdf(file.path(out, "Figures_3F_S5C.pdf"), width = 7, height = 4.8)
par(mar = c(3,10,3,1))
labels = paste(stats$cancer, stats$signature)
y = rev(unique(labels))
plot(match(stats$group, c("S1","Neg")), match(labels,y), axes = FALSE, xlim = c(0.4,2.6),
     ylim = c(0.4,6.6), xlab = "", ylab = "", pch = 21, col = "white",
     bg = ifelse(stats$dotplot_z > 0,"#325FA9","#CDD4DC"), cex = 4*stats$positive_pct/100,
     main = "Monocyte signatures")
axis(1, 1:2, c("S1","Neg"), tick = FALSE)
axis(2, seq_along(y), y, tick = FALSE, las = 1, cex.axis = 0.78)
mtext("Blue marks the higher value. Diameter shows the percentage above zero.", 1,
      line = 1.6, cex = 0.75)
invisible(dev.off())
capture.output(sessionInfo(), file = file.path(out, "session.txt"))
