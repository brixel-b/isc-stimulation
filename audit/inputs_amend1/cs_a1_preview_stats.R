suppressMessages({library(lme4); library(lmerTest)})
P <- read.csv("cs_a1_quick.csv"); P <- P[!is.na(P$determinable) & P$determinable == "True" | P$determinable == TRUE, ]
for (sub in c("usable19", "all22")) { D <- if (sub == "all22") P else P[P$shape %in% c("SAME","SIMILAR"),]
  for (v in c("dlogT","dlogS","dlogD")) { m <- suppressMessages(lmer(as.formula(paste(v, "~ 1 + (1|source)")), data = D, REML = TRUE)); s <- summary(m, ddf = "Kenward-Roger")$coefficients
    cat(sprintf("%-8s %-6s n %2d est %+.3f KR p %.4f up %d/%d\n", sub, v, nrow(D), s[1,1], s[1,5], sum(D[[v]] > 0), nrow(D))) } }
