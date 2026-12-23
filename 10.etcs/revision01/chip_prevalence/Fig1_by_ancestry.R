##### Revision 2026: Figure 1a-d grouped by genetic ancestry (instead of cohort)
# Input : Fig1.data_TOPMed74622_UKB454327_MGBB52984.26March2025.rda (parent folder)
# Output: Fig1a-d PNG/PDF + combined Fig1_by_ancestry.(pdf|png) in this folder
# Run from this folder:  Rscript Fig1_by_ancestry.R
suppressMessages({library(data.table); library(ggplot2); library(ggpubr); library(dplyr); library(cowplot)})
theme_set(theme_cowplot())
load("../Fig1.data_TOPMed74622_UKB454327_MGBB52984.26March2025.rda")

anc_lv  <- c("EUR","AFR","AMR","EAS","SAS")
anc_col <- c(EUR="#1b9e77", AFR="#d95f02", AMR="#7570b3", EAS="#e7298a", SAS="#66a61e")

## ---- 1. Individual-level table (knn ancestry; 3 cohorts pooled) ----
# column order: SampleID, Gender, Age, Ancestry(knn), CHIP_status, Cohort
topmed.anc <- as.data.frame(mmu_topmed_gwas2024[, c("NWD_ID","Genetic_Sex","AgeAtBloodDraw","knn","hasCHvaf02")])
ukb.anc    <- as.data.frame(ukb450k_chip[,   c("FID","Genetic_Sex","Age_at_recruitment","knn","hasCH")])
mgbb.anc   <- as.data.frame(mgbb53k.chip[,   c("SampleID","Gender","Age","Ancestry","CHIP_status")])
nm <- c("SampleID","Gender","Age","Ancestry","CHIP_status")
names(topmed.anc) <- names(ukb.anc) <- names(mgbb.anc) <- nm
topmed.anc$Cohort <- "TOPMed"; ukb.anc$Cohort <- "UKB"; mgbb.anc$Cohort <- "MGBB"
ind <- rbind(topmed.anc, ukb.anc, mgbb.anc)
ind <- ind[!is.na(ind$Ancestry) & ind$Ancestry %in% anc_lv, ]
ind$Ancestry <- factor(ind$Ancestry, levels = anc_lv)
ind$key <- paste(ind$Cohort, ind$SampleID)

## ---- 2. Variant-level table, ancestry attached by sample ID ----
var <- rbind(topmed2020.var, ukb450k.var, mgbb53k.var)
var$key <- paste(var$Cohort, var$SampleID)
var$Ancestry <- ind$Ancestry[match(var$key, ind$key)]
var <- var[!is.na(var$Ancestry), ]           # drops variants of samples lacking knn ancestry/QC
var$Ancestry <- factor(var$Ancestry, levels = anc_lv)

## ---- Fig 1a: CHIP prevalence by age ----
p1 <- ind %>% filter(Age >= 20 & Age < 90) %>%
  ggplot(aes(x = Age, y = CHIP_status, group = Ancestry)) +
  geom_smooth(aes(colour = Ancestry, fill = Ancestry), method = "glm",
              method.args = list(family = "binomial"), alpha = 0.15) +
  scale_colour_manual(values = anc_col) + scale_fill_manual(values = anc_col) +
  xlab("Age") + ylab("Prevalence") + ggtitle("a") +
  scale_y_continuous(breaks = seq(0, 0.6, 0.1)) + scale_x_continuous(breaks = seq(0, 100, 10)) +
  theme(legend.position = "", plot.title = element_text(size = 20, face = "bold"))

## ---- Fig 1b: number of CHIP mutations per carrier ----
n_per <- var %>% count(Ancestry, SampleID, Cohort, name = "n") %>%
  mutate(n = ifelse(n >= 5, "5+", as.character(n)))
b_dat <- n_per %>% count(Ancestry, n, name = "k") %>% group_by(Ancestry) %>%
  mutate(Freq = round(100 * k / sum(k), 2)) %>% ungroup()
p2 <- ggplot(b_dat, aes(x = n, y = Freq, fill = Ancestry)) +
  geom_bar(stat = "identity", width = 0.8, position = position_dodge()) +
  geom_text(aes(label = Freq), vjust = -0.5, size = 3, position = position_dodge(0.9)) +
  scale_fill_manual(values = anc_col) +
  xlab("Number of CHIP mutations") + ylab("Proportion of Individuals (%)") + ggtitle("b") +
  theme(legend.title = element_blank(), legend.position = "right",
        plot.title = element_text(size = 20, face = "bold"))

## ---- Fig 1c: gene distribution (% of all CHIP mutations within ancestry) ----
genes2keep <- c("ASXL1","CBL","DNMT3A","GNB1","JAK2","PHIP","PPM1D","SF3B1",
                "SRCAP","SRSF2","TET2","TP53","YLPM1","ZBTB33","ZNF318")
gene_ord <- c("DNMT3A","TET2","ASXL1","PPM1D","TP53","SF3B1","JAK2","SRSF2",
              "ZNF318","ZBTB33","YLPM1","GNB1","SRCAP","CBL","PHIP")
c_dat <- var %>% count(Ancestry, Gene, name = "k") %>% group_by(Ancestry) %>%
  mutate(Freq = 100 * k / sum(k)) %>% ungroup() %>% filter(Gene %in% genes2keep)
p3 <- ggplot(c_dat, aes(x = reorder(Gene, -Freq), y = Freq, fill = Ancestry)) +
  geom_bar(stat = "identity", width = 0.8, position = position_dodge()) +
  geom_text(aes(label = sprintf("%.1f", Freq)), vjust = -1, size = 2.8, position = position_dodge(0.9)) +
  scale_fill_manual(values = anc_col) + xlab("") + ylab("Proportion of Individuals (%)") + ggtitle("c") +
  theme(axis.text.x = element_text(angle = 90, vjust = 1, hjust = 1),
        legend.position = "", plot.title = element_text(size = 20, face = "bold"))

## ---- Fig 1d: VAF by gene ----
d_dat <- var %>% filter(Gene %in% genes2keep) %>% mutate(Gene = factor(Gene, levels = gene_ord))
p4 <- ggplot(d_dat, aes(x = Gene, y = VAF, fill = Ancestry)) +
  geom_boxplot(outlier.size = 0.6) +
  scale_fill_manual(values = anc_col) +
  scale_y_log10(breaks = c(0.02, 0.1, .2, .3, 0.5, 1)) +
  stat_summary(fun = "median", geom = "point", colour = "white", position = position_dodge(0.75)) +
  xlab("") + ylab("Variant Allele Fraction") + ggtitle("d") +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1), legend.title = element_blank(),
        plot.title = element_text(size = 20, face = "bold"))

## ---- Save ----
ps <- list(p1, p2, p3, p4); L <- c("a","b","c","d")
for (i in 1:4) ggsave(sprintf("Fig1%s_by_ancestry.png", L[i]), ps[[i]], width = 12, height = 8, dpi = 300, bg = "white")
ps <- lapply(ps, function(p) p + theme(plot.margin = margin(20, 20, 20, 20)))
comb <- ggarrange(plotlist = ps, ncol = 2, nrow = 2)
ggsave("Fig1_by_ancestry.pdf", comb, width = 20, height = 14, bg = "white")
ggsave("Fig1_by_ancestry.png", comb, width = 20, height = 14, dpi = 300, bg = "white")

## ---- Summary tables ----
sumtab <- ind %>% group_by(Ancestry) %>% summarise(N = n(), CHIP_carriers = sum(CHIP_status),
          Prevalence_pct = round(100 * mean(CHIP_status), 2), Median_age = median(Age, na.rm = TRUE))
sumtab <- left_join(sumtab, var %>% group_by(Ancestry) %>% summarise(CHIP_mutations = n()), by = "Ancestry")
print(as.data.frame(sumtab)); write.csv(sumtab, "Fig1_by_ancestry.summary.csv", row.names = FALSE)
write.csv(b_dat, "Fig1b_data.csv", row.names = FALSE); write.csv(c_dat, "Fig1c_data.csv", row.names = FALSE)
