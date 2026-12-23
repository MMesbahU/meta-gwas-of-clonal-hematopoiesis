##############################################################################
# Fig 2A / 2B: combined forest plots across ALL CHIP categories (v4: FigS layout)
#   Layout as FigS_combined_forest_all_CHIP_categories: columns = CHIP categories, rows = risk factors
#   Fig 2A : Age, Sex, Smoking     Fig 2B : Genetic ancestry (AFR/AMR/EAS/SAS vs EUR)
#   Markers and whiskers share explicit y positions (no dodge), so they always align
#   Colour = cohort (legend shows each cohort's total N); diamonds = meta-analysis
#            black = fixed effect, red = random effects (REML)
# Input  : Risk_factors_for_CHIP.csv
# Output : figures/v4_figS_format/Fig2A_*, Fig2B_* (pdf/png)
# Usage  : Rscript scripts/Fig2AB.figS_format_forest.R  (from risk_factors/)
##############################################################################
suppressPackageStartupMessages({library(data.table); library(dplyr); library(ggplot2); library(meta)})

in_file <- "Risk_factors_for_CHIP.csv"
out_dir <- "figures/v4_figS_format"; dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

d <- fread(in_file) %>%
  filter(abs(SE) <= 10, Exposure != "Other") %>%
  mutate(Exposure = ifelse(Exposure == "Smoked >=100 cigarettes", "Ever Smoker", Exposure))

rf_levels <- c("Age", "Male Sex", "Ever Smoker", "AFR", "AMR", "EAS", "SAS")
rf_labels <- c("Age", "Sex (male)", "Smoking (ever)", "African (AFR)",
               "Admixed American (AMR)", "East Asian (EAS)", "South Asian (SAS)")
outcomes <- c("Overall CHIP", "Expanded CHIP", "DNMT3A", "TET2", "ASXL1", "Splicing Factors", "DNA damage")

# ---- meta-analysis (fixed + random) per outcome x exposure -------------------
meta_one <- function(g) {
  m <- metagen(TE = g$Beta, seTE = g$SE, sm = "OR")
  tibble(Cohort = c("Meta (fixed)", "Meta (random)"),
         Beta = c(m$TE.common, m$TE.random), SE = c(m$seTE.common, m$seTE.random),
         P = c(m$pval.common, m$pval.random),
         # heterogeneity (Q-based) belongs to the fixed-effect model; tau2 to the random-effects model
         I2 = c(100 * m$I2, NA), Phet = c(m$pval.Q, NA), tau2 = c(NA, m$tau2),
         # total sample across contributing cohorts
         N = sum(g$N), Cases = sum(g$Cases), Controls = sum(g$Controls))
}
meta_res <- d %>% group_by(Outcome, Exposure) %>% group_modify(~ meta_one(.x)) %>% ungroup()
all <- bind_rows(d, meta_res) %>%
  mutate(OR = exp(Beta), LCI = exp(Beta - 1.96 * SE), UCI = exp(Beta + 1.96 * SE),
         RiskFactor = factor(Exposure, levels = rev(rf_levels), labels = rev(rf_labels)))

# ---- cohort legend labels with sample size (per outcome) -----------------------
cohorts <- c("UKB", "AoU", "MGBB", "TOPMed")
cohort_cols <- c(`Meta (fixed)` = "black", `Meta (random)` = "#B22222",
                 UKB = "#0072B2", AoU = "#D55E00", MGBB = "#009E73", TOPMed = "#CC79A7")
leg_labels <- function(dat) {
  n <- dat %>% filter(Outcome == "Overall CHIP") %>% filter(Cohort %in% cohorts) %>% group_by(Cohort) %>%
    summarise(N = max(N, na.rm = TRUE), Cases = max(Cases, na.rm = TRUE), .groups = "drop")
  lab <- setNames(sprintf("%s (total N = %s)", n$Cohort, format(n$N, big.mark = ",")), n$Cohort)
  c(`Meta (fixed)` = "Meta-analysis, fixed", `Meta (random)` = "Meta-analysis, random",
    lab[cohorts])
}

# strip labels (plotmath): gene names in italics
outcome_lab <- c("bold(Overall~CHIP)", "bold(Expanded~CHIP)", "bolditalic('DNMT3A')", "bolditalic('TET2')",
                 "bolditalic('ASXL1')", "bold(Splicing~Factors)", "bold(DNA~damage)")

p_star <- 0.0045   # significance threshold for the asterisk

# explicit y position: risk-factor row + fixed per-cohort offset (identical for marker and whiskers)
slot_order <- c("TOPMed", "MGBB", "AoU", "UKB", "Meta (random)", "Meta (fixed)")   # top -> bottom
offs <- setNames(seq(0.36, -0.36, length.out = 6), slot_order)
grp_of <- c(Age = "Age", `Male Sex` = "Sex", `Ever Smoker` = "Smoking",
            AFR = "Genetic ancestry\n(ref: EUR)", AMR = "Genetic ancestry\n(ref: EUR)",
            EAS = "Genetic ancestry\n(ref: EUR)", SAS = "Genetic ancestry\n(ref: EUR)")
row_of <- c(Age = 1, `Male Sex` = 1, `Ever Smoker` = 1, AFR = 4, AMR = 3, EAS = 2, SAS = 1)  # ancestry: AFR top
forest_plot <- function(exposures, xlim, breaks, ylab_breaks, zoom = FALSE) {
  # zoom = TRUE: each CHIP-category column gets its own (free) x-range fitted to its data
  xlim0 <- xlim
  if (zoom) xlim <- c(-Inf, Inf)
  dat <- all %>% filter(Exposure %in% exposures) %>%
    mutate(Cohort = factor(Cohort, levels = names(cohort_cols)),
           Outcome = factor(Outcome, levels = outcomes, labels = outcome_lab),
           Group = factor(grp_of[Exposure], levels = unique(grp_of[exposures])),
           ypos = (length(exposures) + 1 - match(Exposure, exposures)) + offs[as.character(Cohort)],
           LCIc = pmax(LCI, xlim[1]), UCIc = pmin(UCI, xlim[2]),
           inwin = OR >= xlim[1] & OR <= xlim[2])
  ll <- leg_labels(all)
  span <- dat %>% group_by(Outcome) %>%
    summarise(lo = log2(min(LCIc)), hi = log2(max(UCIc)), .groups = "drop") %>%
    mutate(span = if (zoom) hi - lo else log2(xlim0[2]) - log2(xlim0[1]))
  star_dat <- dat %>% filter(Cohort %in% c("Meta (fixed)", "Meta (random)")) %>%
    left_join(span, by = "Outcome") %>% mutate(xstar = 2^(log2(UCIc) + 0.035 * span))
  ggplot(dat, aes(y = ypos, colour = Cohort)) +
    geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_linerange(aes(xmin = LCIc, xmax = UCIc), orientation = "y", linewidth = 0.7) +
    geom_point(data = filter(dat, inwin), aes(x = OR, shape = Cohort, size = Cohort)) +
    geom_point(data = filter(dat, UCI > xlim[2]), aes(x = xlim[2]), shape = ">", size = 3, show.legend = FALSE) +
    geom_point(data = filter(dat, LCI < xlim[1]), aes(x = xlim[1]), shape = "<", size = 3, show.legend = FALSE) +
    # * beside meta-analysis estimates with P < p_star (each model by its own P):
    # drawn as a point (shape 8) centred on the row's y position, a fixed fraction of the
    # panel's x-span to the right of the upper CI limit
    geom_point(data = filter(star_dat, P < p_star), aes(x = xstar), shape = 8, size = 2.2,
               stroke = 0.7, show.legend = FALSE) +
    facet_grid(Group ~ Outcome, labeller = labeller(Outcome = label_parsed), scales = if (zoom) "free" else "free_y", space = "free_y", switch = "y") +
    scale_y_continuous(breaks = rev(seq_along(exposures)), labels = ylab_breaks, expand = expansion(add = 0.5)) +
    scale_x_continuous(trans = "log2", breaks = if (zoom) function(lim) { b <- pretty(lim, n = 4); b[b > 0] } else breaks,
                       labels = if (zoom) function(x) format(x, trim = TRUE, drop0trailing = TRUE) else breaks,
                       expand = expansion(mult = 0.06)) +
    { if (!zoom) coord_cartesian(xlim = xlim) } +
    scale_colour_manual(values = cohort_cols, labels = ll, name = NULL) +
    scale_shape_manual(values = c(18, 18, 15, 15, 15, 15), labels = ll, name = NULL) +
    scale_size_manual(values = c(3.8, 3.8, 2.4, 2.4, 2.4, 2.4), guide = "none") +
    guides(colour = guide_legend(nrow = 1), shape = guide_legend(nrow = 1)) +
    labs(x = "Odds ratio (95% CI)", y = NULL,
         caption = "* Meta-analysis P < 0.0045 (fixed- and random-effects tested separately)") +
    theme_classic(base_size = 12) +
    theme(panel.grid.major.x = element_line(colour = "grey92"),
          strip.background = element_blank(),
          strip.text.y.left = element_text(angle = 90, face = "bold"),
          strip.text.x = element_text(face = "bold"), strip.placement = "outside",
          panel.spacing.y = unit(0.4, "lines"),
          axis.text.y = element_text(colour = "black"), legend.position = "top", plot.caption = element_text(hjust = 0, size = 11))
}
pa <- forest_plot(c("Age", "Male Sex", "Ever Smoker"), c(0.5, 4), c(0.5, 1, 2, 4),
                  c("Age", "Sex (male)", "Smoking (ever)"), zoom = TRUE)
pb <- forest_plot(c("AFR", "AMR", "EAS", "SAS"), c(0.125, 8), c(0.125, 0.5, 1, 2, 8),
                  c("African (AFR)", "Admixed American (AMR)", "East Asian (EAS)", "South Asian (SAS)"))
for (ext in c("pdf", "png")) {
  ggsave(file.path(out_dir, paste0("Fig2A_forest_age_sex_smoking_all_CHIP_categories.", ext)), pa, width = 20, height = 6.5, dpi = 200)
  ggsave(file.path(out_dir, paste0("Fig2B_forest_genetic_ancestry_all_CHIP_categories.", ext)), pb, width = 20, height = 6.5, dpi = 200)
}

src <- all %>% arrange(factor(Outcome, outcomes), desc(RiskFactor), factor(Cohort, names(cohort_cols))) %>%
  transmute(Outcome, RiskFactor = as.character(RiskFactor), Cohort, N, Cases, Controls,
            Beta, SE, OR = round(OR, 3), LCI95 = round(LCI, 3), UCI95 = round(UCI, 3), P,
            I2_pct = round(I2, 1), P_heterogeneity = Phet, tau2)
fwrite(src, file.path(out_dir, "Fig2AB_figS_format_source_data.csv"))
message("Done: ", out_dir)
