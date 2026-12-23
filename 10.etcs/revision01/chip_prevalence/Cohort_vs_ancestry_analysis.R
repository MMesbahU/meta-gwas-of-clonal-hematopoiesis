##### Reviewer response: cohort/technical (WGS vs WES) vs ancestry effects on CHIP prevalence and clone size (VAF)
# Run from this folder: Rscript Cohort_vs_ancestry_analysis.R
suppressMessages({library(data.table); library(dplyr); library(ggplot2); library(cowplot); library(splines); library(sandwich); library(lmtest); library(ggpubr)})
theme_set(theme_cowplot())
load("../Fig1.data_TOPMed74622_UKB454327_MGBB52984.26March2025.rda")
anc_lv <- c("EUR","AFR","AMR","EAS","SAS"); coh_lv <- c("UKB","MGBB","TOPMed")
VT <- 0.0517   # lowest VAF observed in the TOPMed call set (WGS); used to harmonise detection threshold

## ---- data ----
t <- as.data.frame(mmu_topmed_gwas2024[, c("NWD_ID","Genetic_Sex","AgeAtBloodDraw","knn","hasCHvaf02")])
u <- as.data.frame(ukb450k_chip[, c("FID","Genetic_Sex","Age_at_recruitment","knn","hasCH")])
m <- as.data.frame(mgbb53k.chip[, c("SampleID","Gender","Age","Ancestry","CHIP_status")])
nm <- c("SampleID","Sex","Age","Ancestry","CHIP"); names(t) <- names(u) <- names(m) <- nm
t$Cohort <- "TOPMed"; u$Cohort <- "UKB"; m$Cohort <- "MGBB"
ind <- rbind(t, u, m); ind$key <- paste(ind$Cohort, ind$SampleID)
ind <- ind[ind$Ancestry %in% anc_lv & !is.na(ind$Sex) & !is.na(ind$Age), ]
ind$Ancestry <- factor(ind$Ancestry, levels = anc_lv); ind$Cohort <- factor(ind$Cohort, levels = coh_lv)
ind$Sex <- factor(ind$Sex)
var <- rbind(topmed2020.var, ukb450k.var, mgbb53k.var); var$key <- paste(var$Cohort, var$SampleID)
var <- merge(var, ind[, c("key","Ancestry","Age","Sex")], by = "key")
var$Cohort <- factor(var$Cohort, levels = coh_lv); var$Ancestry <- factor(var$Ancestry, levels = anc_lv)
var$logVAF <- log10(var$VAF)
top5 <- c("DNMT3A","TET2","ASXL1","PPM1D","TP53"); var$GeneG <- factor(ifelse(var$Gene %in% top5, var$Gene, "Other"))
# harmonised CHIP: >=1 mutation with VAF >= VT
carrH <- unique(var$key[var$VAF >= VT]); ind$CHIP_h <- as.integer(ind$key %in% carrH)

## ---- 0. Detection-threshold summary ----
thr <- var %>% group_by(Cohort) %>% summarise(n_mut = n(), min_VAF = min(VAF), p1 = quantile(VAF, .01), p5 = quantile(VAF, .05),
        median_VAF = median(VAF), pct_below_5 = 100 * mean(VAF < 0.05), pct_below_10 = 100 * mean(VAF < 0.10))
cat("\n== VAF distribution by cohort (all mutations) ==\n"); print(as.data.frame(thr))
write.csv(thr, "T1_VAF_distribution_by_cohort.csv", row.names = FALSE)

## ---- 1. Prevalence: age/sex-adjusted ORs ----
ORs <- function(d, y, term_prefix, ref_note) {
  f <- as.formula(paste(y, "~ ns(Age,3) + Sex +", term_prefix)); fit <- glm(f, data = d, family = binomial)
  co <- summary(fit)$coefficients; r <- grep(term_prefix, rownames(co)); r <- r[!grepl("ns\\(|Sex", rownames(co)[r])]
  data.frame(term = sub(term_prefix, "", rownames(co)[r]), est = exp(co[r,1]), lo = exp(co[r,1] - 1.96*co[r,2]), hi = exp(co[r,1] + 1.96*co[r,2]), p = co[r,4], row.names = NULL)
}
prev_rows <- list()
for (y in c("CHIP","CHIP_h")) {
  a <- ORs(ind[ind$Ancestry == "EUR", ], y, "Cohort", "")     ; a$contrast <- "Cohort (EUR only; ref UKB)"; a$def <- y
  prev_rows[[paste(y,"coh")]] <- a
  for (cc in coh_lv) { b <- ORs(ind[ind$Cohort == cc, ], y, "Ancestry", ""); b$contrast <- paste0("Ancestry within ", cc, " (ref EUR)"); b$def <- y; prev_rows[[paste(y,cc)]] <- b }
}
prev <- do.call(rbind, prev_rows); prev$def <- ifelse(prev$def == "CHIP", "Original calls", paste0("Harmonised (VAF>=", round(VT*100,1), "%)"))
write.csv(prev, "T2_prevalence_OR_cohort_vs_ancestry.csv", row.names = FALSE)
cat("\n== Prevalence ORs ==\n"); print(prev %>% mutate(across(c(est,lo,hi), ~round(.x,2)), p = signif(p,2)))

# variance explained (LR chi2 for dropping each factor from joint model)
lr <- function(y) { full <- glm(as.formula(paste(y, "~ ns(Age,3)+Sex+Cohort+Ancestry")), data = ind, family = binomial)
  nc <- update(full, . ~ . - Cohort); na <- update(full, . ~ . - Ancestry); n0 <- update(full, . ~ . - Cohort - Ancestry)
  data.frame(outcome = y, LRchi2_cohort = deviance(nc) - deviance(full), LRchi2_ancestry = deviance(na) - deviance(full),
             pseudoR2_base = 1 - deviance(n0)/deviance(glm(as.formula(paste(y,"~1")), data = ind, family = binomial)),
             pseudoR2_full = 1 - deviance(full)/deviance(glm(as.formula(paste(y,"~1")), data = ind, family = binomial))) }
lrt <- rbind(lr("CHIP"), lr("CHIP_h")); write.csv(lrt, "T3_prevalence_joint_model_LR.csv", row.names = FALSE); print(lrt)

## ---- 2. Clone size (VAF): mutation-level, cluster-robust by individual ----
vaf_fit <- function(d, rhs) { gt <- if (nlevels(droplevels(d$GeneG)) > 1) "GeneG + " else ""; fit <- lm(as.formula(paste("logVAF ~", gt, "Age + Sex +", rhs)), data = d)
  ct <- coeftest(fit, vcov = vcovCL(fit, cluster = d$key)); r <- grep(rhs, rownames(ct))
  data.frame(term = sub(rhs, "", rownames(ct)[r]), fold = 10^ct[r,1], lo = 10^(ct[r,1] - 1.96*ct[r,2]), hi = 10^(ct[r,1] + 1.96*ct[r,2]), p = ct[r,4], n = nrow(d), row.names = NULL) }
vrows <- list()
for (dn in c("all","harm")) { d <- if (dn == "all") var else var[var$VAF >= VT, ]
  a <- vaf_fit(d[d$Ancestry == "EUR", ], "Cohort"); a$contrast <- "Cohort (EUR only; ref UKB)"; a$def <- dn; vrows[[paste(dn,"coh")]] <- a
  for (cc in coh_lv) { b <- vaf_fit(d[d$Cohort == cc, ], "Ancestry"); b$contrast <- paste0("Ancestry within ", cc, " (ref EUR)"); b$def <- dn; vrows[[paste(dn,cc)]] <- b } }
vf <- do.call(rbind, vrows); vf$def <- ifelse(vf$def == "all", "All mutations", paste0("Harmonised (VAF>=", round(VT*100,1), "%)"))
write.csv(vf, "T4_VAF_fold_change_cohort_vs_ancestry.csv", row.names = FALSE)
cat("\n== VAF fold-change ==\n"); print(vf %>% mutate(across(c(fold,lo,hi), ~round(.x,2)), p = signif(p,2)))

# partial R2 (joint model) for logVAF
pr2 <- function(d) { full <- lm(logVAF ~ GeneG + Age + Sex + Cohort + Ancestry, data = d); a <- anova(full)
  tot <- sum(a[["Sum Sq"]]); data.frame(Gene = a["GeneG","Sum Sq"]/tot, Age = a["Age","Sum Sq"]/tot, Sex = a["Sex","Sum Sq"]/tot, Cohort = a["Cohort","Sum Sq"]/tot, Ancestry = a["Ancestry","Sum Sq"]/tot) }
# order-independent: drop-one marginal R2
mr2 <- function(d) { full <- lm(logVAF ~ GeneG + Age + Sex + Cohort + Ancestry, data = d); r2 <- summary(full)$r.squared
  sapply(c("Cohort","Ancestry","GeneG"), function(v) r2 - summary(update(full, as.formula(paste(". ~ . -", v))))$r.squared) }
r2tab <- rbind(data.frame(set = "All mutations", t(mr2(var))), data.frame(set = "Harmonised", t(mr2(var[var$VAF >= VT, ]))))
names(r2tab)[2:4] <- c("unique_R2_Cohort","unique_R2_Ancestry","unique_R2_Gene"); write.csv(r2tab, "T5_VAF_unique_R2.csv", row.names = FALSE); print(r2tab)

# individual-level largest clone, EUR only, DNMT3A-only as extra robustness
dn <- var[var$Gene == "DNMT3A" & var$Ancestry == "EUR", ]
rob <- rbind(data.frame(set = "DNMT3A, EUR, all", vaf_fit(dn, "Cohort")), data.frame(set = "DNMT3A, EUR, VAF>=5.2%", vaf_fit(dn[dn$VAF >= VT, ], "Cohort")))
write.csv(rob, "T6_VAF_DNMT3A_EUR_cohort.csv", row.names = FALSE); print(rob)

## ---- 3. Figures ----
cohcol <- c(UKB = "#1f78b4", MGBB = "#33a02c", TOPMed = "#e31a1c"); anccol <- c(EUR="#1b9e77", AFR="#d95f02", AMR="#7570b3", EAS="#e7298a", SAS="#66a61e")
pa <- ggplot(var[var$Ancestry == "EUR", ], aes(VAF, colour = Cohort)) + stat_ecdf(linewidth = 1) + scale_x_log10(breaks = c(.02,.05,.1,.2,.5,1)) +
  geom_vline(xintercept = VT, linetype = 2, colour = "grey40") + scale_colour_manual(values = cohcol) +
  ylab("Cumulative fraction of mutations") + xlab("VAF (log scale)") + ggtitle("a  EUR only, by cohort") + theme(plot.title = element_text(face = "bold", size = 14), legend.position = c(.65,.25))
pb <- ggplot(var[var$Cohort == "UKB", ], aes(VAF, colour = Ancestry)) + stat_ecdf(linewidth = 1) + scale_x_log10(breaks = c(.02,.05,.1,.2,.5,1)) +
  geom_vline(xintercept = VT, linetype = 2, colour = "grey40") + scale_colour_manual(values = anccol) +
  ylab("Cumulative fraction of mutations") + xlab("VAF (log scale)") + ggtitle("b  UKB only, by ancestry") + theme(plot.title = element_text(face = "bold", size = 14), legend.position = c(.65,.25))
pc <- ggplot(var[var$Ancestry == "EUR" & var$VAF >= VT, ], aes(Cohort, VAF, fill = Cohort)) + geom_boxplot(outlier.size = .5) + scale_y_log10(breaks = c(.05,.1,.2,.5,1)) +
  scale_fill_manual(values = cohcol) + ggtitle("c  EUR, VAF>=5.2%") + xlab("") + theme(legend.position = "", plot.title = element_text(face = "bold", size = 14))
fv <- vf[vf$def != "All mutations", ]; fv$contrast <- factor(fv$contrast, levels = unique(fv$contrast))
pd <- ggplot(fv, aes(fold, term, colour = contrast)) + geom_vline(xintercept = 1, linetype = 2) + geom_pointrange(aes(xmin = lo, xmax = hi)) +
  facet_grid(contrast ~ ., scales = "free_y", space = "free_y") + scale_x_log10() + xlab("Fold-change in VAF (95% CI), adjusted for gene, age, sex") + ylab("") +
  ggtitle("d  Harmonised detection threshold") + theme(legend.position = "", strip.text.y = element_text(size = 7, angle = 0), plot.title = element_text(face = "bold", size = 14))
ggsave("FigR1_clone_size_cohort_vs_ancestry.pdf", ggarrange(pa, pb, pc, pd, ncol = 2, nrow = 2), width = 13, height = 10, bg = "white")

fp <- prev; fp$contrast <- factor(fp$contrast, levels = unique(fp$contrast))
pe <- ggplot(fp, aes(est, term, colour = contrast)) + geom_vline(xintercept = 1, linetype = 2) + geom_pointrange(aes(xmin = lo, xmax = hi)) +
  facet_grid(contrast ~ def, scales = "free_y", space = "free_y") + scale_x_log10() + xlab("Odds ratio for CHIP (95% CI), adjusted for age and sex") + ylab("") +
  theme(legend.position = "", strip.text.y = element_text(size = 7, angle = 0))
ggsave("FigR2_prevalence_cohort_vs_ancestry.pdf", pe, width = 11, height = 8, bg = "white")

## ---- 4. Stricter threshold sensitivity (VAF>=10%, EUR only, cohort effect) ----
sens <- do.call(rbind, lapply(c(0.0517, 0.075, 0.10), function(th) { d <- var[var$Ancestry == "EUR" & var$VAF >= th, ]
  data.frame(threshold = th, vaf_fit(d, "Cohort")) }))
write.csv(sens, "T7_VAF_cohort_effect_threshold_sensitivity.csv", row.names = FALSE); print(sens)

## ---- 5. ECDF of VAF by ancestry, one plot per cohort ----
nA <- table(var$Cohort, var$Ancestry)
ecdf_plots <- lapply(coh_lv, function(cc) {
  d <- var[var$Cohort == cc, ]; lab <- setNames(sprintf("%s (n=%s)", anc_lv, format(nA[cc, anc_lv], big.mark = ",", trim = TRUE)), anc_lv)
  ggplot(d, aes(VAF, colour = Ancestry)) + stat_ecdf(linewidth = 1) + scale_x_log10(breaks = c(.02,.05,.1,.2,.5,1)) +
    geom_vline(xintercept = VT, linetype = 2, colour = "grey40") + scale_colour_manual(values = anccol, labels = lab) +
    coord_cartesian(xlim = c(0.02, 1)) + ylab("Cumulative fraction of mutations") + xlab("VAF (log scale)") + ggtitle(cc) +
    theme(legend.title = element_blank(), legend.position = c(.62, .3), plot.title = element_text(face = "bold", size = 14))
})
names(ecdf_plots) <- coh_lv
for (cc in coh_lv) ggsave(sprintf("FigR3_VAF_ecdf_by_ancestry_%s.pdf", cc), ecdf_plots[[cc]], width = 6, height = 5, bg = "white")
ggsave("FigR3_VAF_ecdf_by_ancestry_all_cohorts.pdf", ggarrange(plotlist = ecdf_plots, nrow = 1), width = 17, height = 5, bg = "white")
ks <- do.call(rbind, lapply(coh_lv, function(cc) { d <- var[var$Cohort == cc, ]; do.call(rbind, lapply(setdiff(anc_lv, "EUR"), function(a)
  data.frame(cohort = cc, ancestry = a, n = sum(d$Ancestry == a), KS_p_vs_EUR = ks.test(d$VAF[d$Ancestry == a], d$VAF[d$Ancestry == "EUR"])$p.value))) }))
write.csv(ks, "T8_VAF_KS_by_ancestry_within_cohort.csv", row.names = FALSE); print(ks)

## ---- 6. ECDF of VAF by cohort, one plot per ancestry ----
ecdf_anc <- lapply(anc_lv, function(a) {
  d <- var[var$Ancestry == a, ]; lab <- setNames(sprintf("%s (n=%s)", coh_lv, format(nA[coh_lv, a], big.mark = ",", trim = TRUE)), coh_lv)
  ggplot(d, aes(VAF, colour = Cohort)) + stat_ecdf(linewidth = 1) + scale_x_log10(breaks = c(.02,.05,.1,.2,.5,1)) +
    geom_vline(xintercept = VT, linetype = 2, colour = "grey40") + scale_colour_manual(values = cohcol, labels = lab) +
    coord_cartesian(xlim = c(0.02, 1)) + ylab("Cumulative fraction of mutations") + xlab("VAF (log scale)") + ggtitle(a) +
    theme(legend.title = element_blank(), legend.position = c(.62, .3), plot.title = element_text(face = "bold", size = 14))
})
names(ecdf_anc) <- anc_lv
for (a in anc_lv) ggsave(sprintf("FigR4_VAF_ecdf_by_cohort_%s.pdf", a), ecdf_anc[[a]], width = 6, height = 5, bg = "white")
ggsave("FigR4_VAF_ecdf_by_cohort_all_ancestries.pdf", ggarrange(plotlist = ecdf_anc, ncol = 3, nrow = 2), width = 17, height = 10, bg = "white")
ks2 <- do.call(rbind, lapply(anc_lv, function(a) { d <- var[var$Ancestry == a, ]; do.call(rbind, lapply(c("MGBB","TOPMed"), function(cc)
  data.frame(ancestry = a, cohort = cc, n = sum(d$Cohort == cc), KS_p_vs_UKB = ks.test(d$VAF[d$Cohort == cc], d$VAF[d$Cohort == "UKB"])$p.value))) }))
write.csv(ks2, "T9_VAF_KS_by_cohort_within_ancestry.csv", row.names = FALSE); print(ks2)
