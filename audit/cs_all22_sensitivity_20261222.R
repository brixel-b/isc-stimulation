# DESCRIPTIVE, post hoc (22 Dec 2026, Bernard: the 3 shape-changed pairs are valid tests). CS stats with the 19 usable vs all 22 determinable pairs.
# usage: write the determinable rows of out/cs/pairs_main.csv to p22.csv, then Rscript this file
suppressMessages({library(lme4); library(lmerTest)})
P <- read.csv("p22.csv")
for (sub in c("usable19", "all22")) { D <- if (sub == "all22") P else P[P$shape %in% c("SAME","SIMILAR"),]
  for (v in c("dlogT","dlogS","dlogD")) { m <- lmer(as.formula(paste(v, "~ 1 + (1|source)")), data = D, REML = TRUE)
    s <- summary(m, ddf = "Kenward-Roger")$coefficients
    cat(sprintf("%-8s %-6s n %2d est %+.3f KR p %.4f up %d/%d\n", sub, v, nrow(D), s[1,1], s[1,5], sum(D[[v]] > 0), nrow(D))) } }
