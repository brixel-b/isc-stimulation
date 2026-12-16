# XST steps 1-5 (see xst_prereg.md). usage: Rscript xst.R <repo root>
suppressMessages({library(lme4); library(lmerTest); library(jsonlite)})
R <- commandArgs(TRUE)[1]; O <- file.path(R, "out/xst"); stopifnot(!file.exists(file.path(O, "result.json")))
X <- read.csv(file.path(O, "pairs.csv")); res <- list(); tab <- NULL
for (p in c("T", "S", "D", "tc")) {
  X$d <- X[[paste0("d_", p)]]
  m <- lmer(d ~ 1 + (1 | source), data = X, REML = TRUE)
  s <- summary(m, ddf = "Kenward-Roger")$coefficients
  est <- s[1, "Estimate"]; se <- s[1, "Std. Error"]; df <- s[1, "df"]; pv <- s[1, "Pr(>|t|)"]
  vc <- as.data.frame(VarCorr(m)); share <- vc$vcov[1] / sum(vc$vcov)
  m2 <- lmer(d ~ 1 + (1 | source) + (1 | obs), data = X, REML = TRUE); s2 <- summary(m2, ddf = "Kenward-Roger")$coefficients
  w <- wilcox.test(X$d, exact = TRUE, conf.int = TRUE)
  sm <- tapply(X$d, X$source, mean); fl <- as.matrix(expand.grid(rep(list(c(-1, 1)), length(sm))))
  sf <- mean(abs(fl %*% sm / length(sm)) >= abs(mean(sm)) - 1e-12)
  r <- list(n = nrow(X), mean = mean(X$d), median = median(X$d), fold = 10^mean(X$d), n_up = sum(X$d > 0),
            lmm = list(est = est, se = se, df_KR = df, ci = est + c(-1, 1) * qt(0.975, df) * se, p = pv, source_var_share = share, singular = isSingular(m)),
            lmm_src_obs = list(est = s2[1, "Estimate"], se = s2[1, "Std. Error"], df_KR = s2[1, "df"], p = s2[1, "Pr(>|t|)"], singular = isSingular(m2)),
            wilcoxon = list(V = unname(w$statistic), p = w$p.value, HL = unname(w$estimate), HL_ci = as.numeric(w$conf.int)),
            signflip_source = list(p = sf, k = length(sm)))
  res[[p]] <- r
  tab <- rbind(tab, data.frame(param = p, mean = r$mean, median = r$median, fold = r$fold, n_up = r$n_up, lmm_est = est, lmm_se = se, lmm_df = df,
                               lmm_lo = r$lmm$ci[1], lmm_hi = r$lmm$ci[2], lmm_p = pv, src_share = share, lmm2_p = r$lmm_src_obs$p, lmm2_singular = r$lmm_src_obs$singular,
                               wil_p = w$p.value, HL = r$wilcoxon$HL, HL_lo = r$wilcoxon$HL_ci[1], HL_hi = r$wilcoxon$HL_ci[2], signflip_p = sf))
}
h <- p.adjust(c(res$T$lmm$p, res$S$lmm$p), "holm"); res$T$lmm$p_holm <- h[1]; res$S$lmm$p_holm <- h[2]
tab$lmm_p_holm <- c(h, NA, NA)
write(toJSON(res, auto_unbox = TRUE, digits = 8, pretty = TRUE), file.path(O, "result.json")); write.csv(tab, file.path(O, "table.csv"), row.names = FALSE)
print(format(tab, digits = 3), row.names = FALSE)
