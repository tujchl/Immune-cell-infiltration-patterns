# Figure 2B, Figure S2E and Table S5
out = file.path(Sys.getenv("OUTPUT_DIR", "results"), "03_purity")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
d = read.delim("data/tumor_features.tsv")
key = read.delim("data/profiles.tsv")
d$subtype = factor(key$subtype[match(d$profile, key$profile)], levels = c("S1","S2","S3"))
stopifnot(nrow(d) == 4824, !anyDuplicated(substr(d$profile, 1, 12)), !anyNA(d$subtype),
          all(d$purity >= 0 & d$purity <= 1))
tumor = c("Aneuploidy.Score","Proliferation","CTA.Score","SNV.Neoantigens","Indel.Neoantigens",
          "Silent.Mutation.Rate","Nonsilent.Mutation.Rate","Number.of.Segments",
          "Fraction.Altered","Intratumor.Heterogeneity")
immune = c("TIL.Regional.Fraction","TCR.Richness","BCR.Richness")

# Differences on the original scale, using HC3 heteroskedasticity-consistent covariance.
fit = function(x) {
  m = lm(y ~ subtype + cancer + purity, data = x)
  X = model.matrix(m)
  b = coef(m)
  stopifnot(!anyNA(b), max(hatvalues(m)) < 1 - 1e-8)
  A = solve(crossprod(X))
  V = A %*% crossprod(X * (resid(m) / (1 - hatvalues(m)))) %*% A
  j = match(c("subtypeS2","subtypeS3"), names(b))
  L = rbind(c(-1,0), c(0,-1), c(1,-1))
  eff = drop(L %*% b[j])
  se = sqrt(diag(L %*% V[j, j] %*% t(L)))
  data.frame(contrast = c("S1 - S2","S1 - S3","S2 - S3"), N = nrow(x),
             cancers = length(unique(x$cancer)), S1 = sum(x$subtype == "S1"),
             S2 = sum(x$subtype == "S2"), S3 = sum(x$subtype == "S3"),
             diff = eff, lo = eff - 1.96*se, hi = eff + 1.96*se, p = 2*pnorm(-abs(eff/se)))
}
ans = list()
for (panel in c("2B", "S2E")) {
  vars = if (panel == "2B") tumor else immune
  pdf(file.path(out, paste0("Figure_",panel,".pdf")), width = 11, height = if (panel == "2B") 6 else 4)
  par(mfrow = if (panel == "2B") c(2,5) else c(1,3), mar = c(2.5,3.5,3,0.8))
  for (v in vars) {
    x = d[, c("cancer","subtype","purity")]
    x$y = d[[v]]
    x = x[complete.cases(x), ]
    # The plotted distributions include all evaluable values. Only the models apply the criteria below.
    label = gsub(".", " ", v, fixed = TRUE)
    boxplot(y ~ subtype, data = x, col = c("#70BCA7","#99BAE2","#ECAC8F"), cex = 0.5,
            main = paste(strwrap(label, 20), collapse = "\n"), xlab = "", ylab = "", cex.main = 0.87)
    groups = split(x, x$cancer)
    ok = vapply(groups, function(z) {
      nrow(z) >= 3 && length(unique(z$subtype)) >= 2 && sd(z$y) > 0
    }, logical(1))
    ans[[v]] = cbind(panel = panel, outcome = v, fit(x[x$cancer %in% names(groups)[ok], ]))
  }
  invisible(dev.off())
}
res = do.call(rbind, ans)
res$Holm = ave(res$p, res$panel, FUN = function(p) p.adjust(p, "holm"))
stopifnot(nrow(res) == 39, all(res$N == res$S1 + res$S2 + res$S3))
write.table(res, file.path(out,"Table_S5.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
capture.output(sessionInfo(), file = file.path(out, "session.txt"))
