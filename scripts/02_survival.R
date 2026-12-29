# Figures 2C-D, S2G-H, S3 and S4A-B
library(survival)
out = file.path(Sys.getenv("OUTPUT_DIR", "results"), "02_survival")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
save_tab = function(x, name) {
  write.table(x, file.path(out, name), sep = "\t", quote = FALSE, row.names = FALSE)
}
x = read.delim("data/survival.tsv")
key = read.delim("data/profiles.tsv")
x$subtype = factor(key$subtype[match(x$profile, key$profile)], levels = c("S1","S2","S3"))
x$sex = factor(x$sex, levels = c("female","male"))
x$score10Z = ave(x$score, x$cancer, FUN = function(a) as.numeric(scale(a)))
x$logTMB = log2(1 + x$TMB)
x$msi10 = 10 * x$MANTIS
stopifnot(nrow(x) == 4879, !anyDuplicated(substr(x$profile, 1, 12)),
          !anyNA(x$subtype), sum(!is.na(x$stage)) == 4199)

# Stage-stratified, complete-case models. Use the same rows for the nested likelihood ratio test.
fit_model = function(d, terms, endpoint, model) {
  fit_cox = function(v) {
    fm = reformulate(c(v, "strata(block)"), response = "Surv(time, status)")
    coxph(fm, data = d, ties = "efron", na.action = na.fail, x = TRUE, model = TRUE)
  }
  fit = fit_cox(terms)
  s = summary(fit)
  overall = NA_real_
  if ("subtype" %in% terms) {
    fit0 = fit_cox(setdiff(terms, "subtype"))
    overall = pchisq(2 * (fit$loglik[2] - fit0$loglik[2]), 2, lower.tail = FALSE)
  }
  ph = cox.zph(fit)$table
  data.frame(endpoint = endpoint, model = model, n = fit$n, events = fit$nevent,
             term = rownames(s$conf.int), HR = s$conf.int[, 1], low = s$conf.int[, 3],
             high = s$conf.int[, 4], p = s$coefficients[, 5],
             overall_subtype_p = overall, PH_global = ph["GLOBAL", "p"], row.names = NULL)
}
models = list()
for (ep in c("OS", "PFI")) {
  x$time = x[[paste0(ep, ".time")]]
  x$status = x[[ep]]
  for (kind in c("subtype", "score10Z")) {
    terms = if (kind == "subtype") c("subtype", "age10", "sex") else
      c("score10Z", "age10", "sex", "logTMB", "msi10")
    ok = complete.cases(x[, c("time", "status", "stage", terms)])
    if (kind == "score10Z") ok = ok & x$time > 0
    d = x[ok, ]
    d$block = interaction(d$cancer, d$stage, drop = TRUE)
    models[[paste(ep, kind)]] = fit_model(d, terms, ep, kind)
  }
  for (ca in c("KIRC","LUAD")) {
    keep = x$cancer == ca & complete.cases(x[, c("time","status","stage","sex","age10")])
    d = x[keep, ]
    d$block = interaction(d$sex, d$stage, drop = TRUE)
    models[[paste(ep, ca)]] = fit_model(d, c("subtype","age10"), ep, ca)
  }
}
save_tab(do.call(rbind, models), "adjusted_models.tsv")

# Binary contrast for cancer-specific overall survival. An HR above 1 favors S1.
os = subset(x, !is.na(OS) & is.finite(OS.time) & OS.time >= 0)
os$other = as.integer(os$subtype != "S1")
stats = lapply(split(os, os$cancer), function(d) {
  n = table(factor(d$other, levels = 0:1))
  events = tapply(d$OS, factor(d$other, levels = 0:1), sum)
  main = min(n) >= 50
  extended = min(n) >= 10 && min(events) >= 5
  if (!main && !extended) return(NULL)
  m = coxph(Surv(OS.time, OS) ~ other, data = d, ties = "efron")
  lr = survdiff(Surv(OS.time, OS) ~ other, data = d)
  ci = summary(m)$conf.int
  data.frame(cancer = d$cancer[1], n = nrow(d), S1 = n[1], others = n[2],
             deaths = sum(d$OS), main, extended, HR = ci[1,1], low = ci[1,3],
             high = ci[1,4], SE = sqrt(vcov(m)[1,1]), logrank_p = pchisq(lr$chisq, 1, lower.tail = FALSE),
             row.names = NULL)
})
res = do.call(rbind, stats)
stopifnot(sum(res$main) == 6, sum(res$extended) == 16)
res$BH_6 = res$BH_16 = NA_real_
res$BH_6[res$main] = p.adjust(res$logrank_p[res$main], "BH")
res$BH_16[res$extended] = p.adjust(res$logrank_p[res$extended], "BH")
save_tab(res, "cancer_specific_OS.tsv")
# Fixed-effect heterogeneity and a cancer-by-subtype interaction test.
heterogeneity = function(selection) {
  z = res[res[[selection]], ]
  b = log(z$HR)
  w = 1/z$SE^2
  Q = sum(w*(b - weighted.mean(b,w))^2)
  df = nrow(z) - 1
  d = os[os$cancer %in% z$cancer, ]
  fit0 = coxph(Surv(OS.time, OS) ~ other + strata(cancer), data = d)
  fit1 = coxph(Surv(OS.time, OS) ~ other:cancer + strata(cancer), data = d)
  lr = 2*(fit1$loglik[2] - fit0$loglik[2])
  data.frame(set = selection, cancers = nrow(z), patients = nrow(d), deaths = sum(d$OS),
             Q = Q, df = df, P_Q = pchisq(Q, df, lower.tail = FALSE),
             I2_pct = max(0, (Q - df)/Q) * 100, P_interaction = pchisq(lr, df, lower.tail = FALSE))
}
save_tab(rbind(heterogeneity("main"), heterogeneity("extended")), "heterogeneity.tsv")
pdf(file.path(out, "Survival.pdf"), width = 7.4, height = 5.4)
plot(survfit(Surv(OS.time, OS) ~ subtype, data = os), col = c("#16836F","#346DB1","#CC6441"),
     lwd = 2, xlab = "Days", ylab = "Overall survival probability", mark.time = FALSE)
legend("topright", c("S1","S2","S3"), col = c("#16836F","#346DB1","#CC6441"), lwd = 2, bty = "n")
for (flag in c("main","extended")) {
  z = res[res[[flag]], ]
  y = rev(seq_len(nrow(z)))
  plot(z$HR, y, xlim = range(z$low, z$high, 1), ylim = c(0, nrow(z)+1), log = "x",
       yaxt = "n", ylab = "", xlab = "Hazard ratio for S2 and S3 combined versus S1",
       pch = 15, col = "#164E71", main = paste("Overall survival across", nrow(z), "cancers"))
  abline(v = 1, col = "grey65", lty = 2)
  segments(z$low, y, z$high, y, col = "#164E71", lwd = 1.4)
  axis(2, at = y, labels = z$cancer, las = 1, tick = FALSE)
}
invisible(dev.off())
capture.output(sessionInfo(), file = file.path(out, "session.txt"))
