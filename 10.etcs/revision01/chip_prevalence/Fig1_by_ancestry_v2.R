##### Revision 2026: Figure 1a-d (v2: top-5 genes, 1b = 1/2/3+) + gene-specific prevalence (instead of cohort)
# Input : Fig1.data_TOPMed74622_UKB454327_MGBB52984.26March2025.rda (parent folder)
# Output: individual PDFs + combined PDF in this folder
# Run from this folder:  Rscript Fig1_by_ancestry_v2.R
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
nN <- table(ind$Ancestry)
anc_lab <- setNames(sprintf("%s (N=%s)", names(nN), trimws(format(as.integer(nN), big.mark = ","))), names(nN))

## ---- 2. Variant-level table, ancestry attached by sample ID ----
var <- rbind(topmed2020.var, ukb450k.var, mgbb53k.var)
var$key <- paste(var$Cohort, var$SampleID)
var$Ancestry <- ind$Ancestry[match(var$key, ind$key)]
var <- var[!is.na(var$Ancestry), ]           # drops variants of samples lacking knn ancestry/QC
var$Ancestry <- factor(var$Ancestry, levels = anc_lv)

## ---- Fig 1a: CHIP prevalence by age ----
thm <- theme(plot.title = element_text(size = 20, face = "bold"))
p1 <- ind %>% filter(Age >= 20 & Age < 90) %>%
  ggplot(aes(x = Age, y = CHIP_status, group = Ancestry)) +
  geom_smooth(aes(colour = Ancestry, fill = Ancestry), method = "glm",
              method.args = list(family = "binomial"), alpha = 0.15) +
  scale_colour_manual(values = anc_col, labels = anc_lab) + scale_fill_manual(values = anc_col, labels = anc_lab) +
  xlab("Age") + ylab("Prevalence") + ggtitle("a") +
  scale_y_continuous(breaks = seq(0, 0.6, 0.1)) + scale_x_continuous(breaks = seq(0, 100, 10)) +
  theme(legend.title = element_blank(), plot.title = element_text(size = 20, face = "bold"))

## ---- Fig 1b: number of CHIP mutations per carrier (1, 2, 3+) ----
n_per <- var %>% count(Ancestry, SampleID, Cohort, name = "n") %>%
  mutate(n = ifelse(n >= 3, "3+", as.character(n)))
b_dat <- n_per %>% count(Ancestry, n, name = "k") %>% group_by(Ancestry) %>%
  mutate(Freq = round(100 * k / sum(k), 2)) %>% ungroup()
p2 <- ggplot(b_dat, aes(x = n, y = Freq, fill = Ancestry)) +
  geom_bar(stat = "identity", width = 0.8, position = position_dodge()) +
  geom_text(aes(label = Freq), vjust = -0.5, size = 3, position = position_dodge(0.9)) +
  scale_fill_manual(values = anc_col, labels = anc_lab) +
  xlab("Number of CHIP mutations") + ylab("Proportion of Individuals (%)") + ggtitle("b") +
  theme(legend.title = element_blank(), legend.position = "right",
        plot.title = element_text(size = 20, face = "bold"))

## ---- Fig 1c: top-5 genes (% of all CHIP mutations within ancestry) ----
top5 <- c("DNMT3A","TET2","ASXL1","PPM1D","TP53")
c_dat <- var %>% count(Ancestry, Gene, name = "k") %>% group_by(Ancestry) %>%
  mutate(Freq = 100 * k / sum(k)) %>% ungroup() %>% filter(Gene %in% top5) %>%
  mutate(Gene = factor(Gene, levels = top5))
p3 <- ggplot(c_dat, aes(x = Gene, y = Freq, fill = Ancestry)) +
  geom_bar(stat = "identity", width = 0.8, position = position_dodge()) +
  geom_text(aes(label = sprintf("%.1f", Freq)), vjust = -0.6, size = 3, position = position_dodge(0.9)) +
  scale_fill_manual(values = anc_col, labels = anc_lab) + xlab("") + ylab("Proportion of Individuals (%)") + ggtitle("c") +
  theme(legend.position = "", plot.title = element_text(size = 20, face = "bold"))

## ---- Fig 1d: VAF, top-5 genes ----
d_dat <- var %>% filter(Gene %in% top5) %>% mutate(Gene = factor(Gene, levels = top5))
p4 <- ggplot(d_dat, aes(x = Gene, y = VAF, fill = Ancestry)) +
  geom_boxplot(outlier.size = 0.6) +
  scale_fill_manual(values = anc_col, labels = anc_lab) +
  scale_y_log10(breaks = c(0.02, 0.1, .2, .3, 0.5, 1)) +
  stat_summary(fun = "median", geom = "point", colour = "white", position = position_dodge(0.75)) +
  xlab("") + ylab("Variant Allele Fraction") + ggtitle("d") +
  theme(legend.title = element_blank(), plot.title = element_text(size = 20, face = "bold"))

## ---- Fig 1e: gene-specific prevalence by age (DNMT3A, TET2, ASXL1) ----
genes3 <- c("DNMT3A","TET2","ASXL1")
carrier <- unique(var[, c("key","Gene")])
e_dat <- do.call(rbind, lapply(genes3, function(g) {
  d <- ind[ind$Age >= 20 & ind$Age < 90, ]
  d$Gene <- g; d$carrier <- as.integer(d$key %in% carrier$key[carrier$Gene == g]); d }))
e_dat$Gene <- factor(e_dat$Gene, levels = genes3)
p5 <- ggplot(e_dat, aes(x = Age, y = carrier, colour = Ancestry, fill = Ancestry)) +
  geom_smooth(method = "glm", method.args = list(family = "binomial"), alpha = 0.15) +
  facet_wrap(~Gene, nrow = 1, scales = "free_y") +
  scale_colour_manual(values = anc_col, labels = anc_lab) + scale_fill_manual(values = anc_col, labels = anc_lab) +
  scale_x_continuous(breaks = seq(20, 90, 10)) +
  xlab("Age") + ylab("Prevalence") + ggtitle("e") +
  theme(legend.title = element_blank(), plot.title = element_text(size = 20, face = "bold"),
        strip.background = element_blank(), strip.text = element_text(face = "bold"))

## ---- Save: individual PDFs + combined ----
ps <- list(a = p1, b = p2, c = p3, d = p4, e = p5)
for (n in names(ps)) ggsave(sprintf("Fig1%s_by_ancestry_v2.pdf", n), ps[[n]],
                            width = ifelse(n == "e", 14, 9), height = ifelse(n == "e", 5, 6.5), bg = "white")
pm <- lapply(ps[1:4], function(p) p + theme(plot.margin = margin(15, 15, 15, 15)))
ggsave("Fig1abcd_by_ancestry_v2.pdf", ggarrange(plotlist = pm, ncol = 2, nrow = 2), width = 16, height = 11, bg = "white")

## ---- Tables ----
sumtab <- ind %>% group_by(Ancestry) %>% summarise(N = n(), CHIP_carriers = sum(CHIP_status),
          Prevalence_pct = round(100 * mean(CHIP_status), 2))
write.csv(sumtab, "Fig1_by_ancestry_v2.summary.csv", row.names = FALSE)
write.csv(b_dat, "Fig1b_data_v2.csv", row.names = FALSE); write.csv(c_dat, "Fig1c_data_v2.csv", row.names = FALSE)
g_sum <- e_dat %>% group_by(Gene, Ancestry) %>% summarise(N = n(), carriers = sum(carrier), prev_pct = round(100 * mean(carrier), 2), .groups = "drop")
write.csv(g_sum, "Fig1e_gene_prevalence_v2.csv", row.names = FALSE); print(as.data.frame(g_sum))
