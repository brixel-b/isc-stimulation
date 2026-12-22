# CS statistics (cs_prereg.md; same procedures as xhole_stats/xst.R). usage: Rscript xr_stats.R <repo root>
suppressMessages({library(lme4); library(lmerTest); library(jsonlite)})
R <- commandArgs(TRUE)[1]; O <- if (length(commandArgs(TRUE)) > 1) commandArgs(TRUE)[2] else file.path(R, "out/cs");  # audit fix 22 Dec: optional output folder
 stopifnot(!file.exists(file.path(O, "result.json")))
one <- function(X) {
  res <- list()
  for (p in c("T", "S", "D")) {
    X$d <- X[[paste0("dlog", p)]]; k <- length(unique(X$source)); r <- list(n = nrow(X), k_sources = k, mean = mean(X$d), median = median(X$d), fold = 10^mean(X$d), n_up = sum(X$d > 0))
    if (k >= 2) {
      m <- lmer(d ~ 1 + (1 | source), data = X, REML = TRUE); s <- summary(m, ddf = "Kenward-Roger")$coefficients
      vc <- as.data.frame(VarCorr(m)); est <- s[1, "Estimate"]; se <- s[1, "Std. Error"]; df <- s[1, "df"]
      r$lmm <- list(est = est, se = se, df_KR = df, ci = est + c(-1, 1) * qt(0.975, df) * se, p = s[1, "Pr(>|t|)"], source_var_share = vc$vcov[1] / sum(vc$vcov), singular = isSingular(m))
    }
    w <- wilcox.test(X$d, exact = TRUE, conf.int = TRUE); r$wilcoxon <- list(p = w$p.value, HL = unname(w$estimate), HL_ci = as.numeric(w$conf.int))
    sm <- tapply(X$d, X$source, mean); fl <- as.matrix(expand.grid(rep(list(c(-1, 1)), length(sm))))
    r$signflip_source <- list(p = mean(abs(fl %*% sm / length(sm)) >= abs(mean(sm)) - 1e-12), k = length(sm))
    res[[p]] <- r
  }
  if (!is.null(res$T$lmm) && !is.null(res$S$lmm)) {
    h <- p.adjust(c(res$T$lmm$p, res$S$lmm$p), "holm"); res$T$lmm$p_holm <- h[1]; res$S$lmm$p_holm <- h[2]
    res$T$reading <- ifelse(h[1] < 0.05, "CHANGE SUPPORTED", "NOT ESTABLISHED"); res$S$reading <- ifelse(h[2] < 0.05, "CHANGE SUPPORTED", "NOT ESTABLISHED")
  }
  res
}
out <- list(); tab <- NULL
for (v in c("main", "S1", "S2", "S3")) {
  X <- read.csv(file.path(O, paste0("pairs_", ifelse(v == "S2", "S2", "main"), ".csv")))
  X <- X[X$usable %in% c(TRUE, "True"), ]
  if (v == "S1") X <- X[X$source != "inj1p1", ]
  if (v == "S3") X <- X[X$shape == "SAME", ]
  r <- one(X); out[[v]] <- r
  for (p in names(r)) tab <- rbind(tab, data.frame(variant = v, param = p, n = r[[p]]$n, k = r[[p]]$k_sources, mean = r[[p]]$mean, median = r[[p]]$median,
    n_up = r[[p]]$n_up, lmm_est = ifelse(is.null(r[[p]]$lmm), NA, r[[p]]$lmm$est), lmm_lo = ifelse(is.null(r[[p]]$lmm), NA, r[[p]]$lmm$ci[1]),
    lmm_hi = ifelse(is.null(r[[p]]$lmm), NA, r[[p]]$lmm$ci[2]), lmm_df = ifelse(is.null(r[[p]]$lmm), NA, r[[p]]$lmm$df_KR),
    lmm_p = ifelse(is.null(r[[p]]$lmm), NA, r[[p]]$lmm$p), p_holm = ifelse(is.null(r[[p]]$lmm$p_holm), NA, r[[p]]$lmm$p_holm),
    reading = ifelse(is.null(r[[p]]$reading), "", r[[p]]$reading), wil_p = r[[p]]$wilcoxon$p, signflip_p = r[[p]]$signflip_source$p))
}
write(toJSON(out, auto_unbox = TRUE, digits = 8, pretty = TRUE), file.path(O, "result.json")); write.csv(tab, file.path(O, "table.csv"), row.names = FALSE)
print(format(tab, digits = 2), row.names = FALSE)
