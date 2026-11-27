# ==============================================================================
# Script: r2_supp_figs_1to4.R
# Purpose: Round 2 revision - Update Supplemental Figures 1 to 4 to match the
#          reconstructed strict-staging cohort and primary baseline-only IPTW.
#   - Supplemental Fig. 1: Propensity score overlap before & after baseline IPTW
#   - Supplemental Fig. 2: Schoenfeld residual diagnostics (baseline IPTW OS/CSS)
#   - Supplemental Fig. 3: Dynamic 5-year conditional OS/CSS & stage heatmap
#   - Supplemental Fig. 4: Subgroup CSS HRs with BH-FDR interaction P values
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(ggplot2)
  library(patchwork)
})

source("scripts/plot_theme.R")

df <- readRDS("data/r2_cohort_iii_weighted.rds")
dir.create("figures/submission", showWarnings = FALSE, recursive = TRUE)

# ------------------------------------------------------------------------------
# Supplemental Fig. 1: Propensity score overlap (before & after baseline IPTW)
# ------------------------------------------------------------------------------
df_ps <- df[, .(Age_Group, ps_base, iptw_base)]
df_ps[, Age_Group := factor(Age_Group, levels = c("Early-Onset (<50)", "Late-Onset (>=50)"))]

ps1a <- ggplot(df_ps, aes(x = ps_base, fill = Age_Group, color = Age_Group)) +
  geom_density(alpha = 0.25, linewidth = 0.65) +
  scale_fill_manual(values = c("Early-Onset (<50)" = "#C4615A", "Late-Onset (>=50)" = "#384D7A"), name = NULL) +
  scale_color_manual(values = c("Early-Onset (<50)" = "#C4615A", "Late-Onset (>=50)" = "#384D7A"), name = NULL) +
  scale_x_continuous(breaks = seq(0, 0.4, by = 0.1)) +
  coord_cartesian(xlim = c(0, 0.45)) +
  labs(x = "Propensity score (baseline 7 covariates)", y = "Density",
       title = "Before IPTW") +
  pub_theme(width_mm = 180) +
  theme(legend.position = "bottom")

ps1b <- ggplot(df_ps, aes(x = ps_base, weight = iptw_base, fill = Age_Group, color = Age_Group)) +
  geom_density(alpha = 0.25, linewidth = 0.65) +
  scale_fill_manual(values = c("Early-Onset (<50)" = "#C4615A", "Late-Onset (>=50)" = "#384D7A"), name = NULL) +
  scale_color_manual(values = c("Early-Onset (<50)" = "#C4615A", "Late-Onset (>=50)" = "#384D7A"), name = NULL) +
  scale_x_continuous(breaks = seq(0, 0.4, by = 0.1)) +
  coord_cartesian(xlim = c(0, 0.45)) +
  labs(x = "Propensity score (baseline 7 covariates)", y = "Weighted density",
       title = "After baseline ATE IPTW") +
  pub_theme(width_mm = 180) +
  theme(legend.position = "bottom")

figS1 <- (ps1a | ps1b) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a") &
  theme(legend.position = "bottom",
        plot.tag = element_text(size = 10, face = "bold", family = "sans"))
save_figure(figS1, "figures/figS1_r2_ps_overlap.png", width_mm = 180, height_mm = 94)
ggsave("figures/submission/figS1_r2_ps_overlap.pdf", figS1, width = 180, height = 94, units = "mm", device = grDevices::cairo_pdf)

# ------------------------------------------------------------------------------
# Supplemental Fig. 2: Schoenfeld residual diagnostics (baseline IPTW OS & CSS)
# ------------------------------------------------------------------------------
fit_os  <- coxph(Surv(Survival_Months, OS_Status) ~ EOCRC,  data = df, weights = iptw_base, robust = TRUE)
fit_css <- coxph(Surv(Survival_Months, CSS_Status) ~ EOCRC, data = df, weights = iptw_base, robust = TRUE)
z_os  <- cox.zph(fit_os)
z_css <- cox.zph(fit_css)

make_zph_panel <- function(zph_obj, overall_beta, title_txt, col_hex) {
  d <- data.table(time = as.numeric(zph_obj$time), y = as.numeric(zph_obj$y[, 1]))
  d <- d[is.finite(time) & is.finite(y) & time > 0 & time <= 180]
  p_val <- zph_obj$table["EOCRC", "p"]
  p_lbl <- ifelse(p_val < 0.001, "P < 0.001", sprintf("P = %.3f", p_val))
  ggplot(d, aes(x = time, y = y)) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.42) +
    geom_hline(yintercept = overall_beta, linetype = "dotted", color = "#94A3B8", linewidth = 0.45) +
    geom_smooth(method = "lm", formula = y ~ splines::ns(x, df = 5), se = TRUE,
                color = col_hex, fill = col_hex, alpha = 0.22, linewidth = 0.85) +
    annotate("text", x = 8, y = 0.35, label = paste0("Schoenfeld test ", p_lbl),
             hjust = 0, size = 2.55, color = "#1E293B", fontface = "bold") +
    scale_x_continuous(breaks = seq(0, 180, by = 36)) +
    coord_cartesian(xlim = c(0, 180), ylim = c(-2.2, 0.5)) +
    labs(x = "Months since diagnosis", y = "Time-varying log-HR (scaled Schoenfeld)",
         title = title_txt, subtitle = "Baseline IPTW Cox; spline smooth (95% CI)") +
    pub_theme(width_mm = 180)
}

ps2a <- make_zph_panel(z_os,  as.numeric(coef(fit_os)[1]),  "Overall survival (OS)", "#384D7A")
ps2b <- make_zph_panel(z_css, as.numeric(coef(fit_css)[1]), "Cancer-specific survival (CSS)", "#C4615A")

figS2 <- compose_panels(ps2a, ps2b, design = "AB", widths = c(1, 1), width_mm = 180, height_mm = 94)
save_figure(figS2, "figures/figS2_r2_schoenfeld.png", width_mm = 180, height_mm = 94)
ggsave("figures/submission/figS2_r2_schoenfeld.pdf", figS2, width = 180, height = 94, units = "mm", device = grDevices::cairo_pdf)

# ------------------------------------------------------------------------------
# Supplemental Fig. 3: Dynamic 5-year conditional OS/CSS & AJCC stage heatmap
# ------------------------------------------------------------------------------
cm <- fread("results/r2_conditional_survival.csv")
cs <- fread("results/r2_conditional_survival_stage.csv")
cm[, Age_Group := factor(Age_Group, levels = c("Early-Onset (<50)", "Late-Onset (>=50)"))]

make_cond_line <- function(ep, title_txt) {
  d <- cm[Endpoint == ep]
  ggplot(d, aes(x = Landmark_Year, y = Cond_5y_Surv, color = Age_Group, shape = Age_Group, linetype = Age_Group)) +
    geom_line(linewidth = 0.72) +
    geom_point(size = 2.3) +
    scale_color_manual(values = c("Early-Onset (<50)" = "#C4615A", "Late-Onset (>=50)" = "#384D7A"), name = NULL) +
    scale_shape_manual(values = c("Early-Onset (<50)" = 16, "Late-Onset (>=50)" = 17), name = NULL) +
    scale_linetype_manual(values = c("Early-Onset (<50)" = "solid", "Late-Onset (>=50)" = "longdash"), name = NULL) +
    scale_x_continuous(breaks = 0:5) +
    scale_y_continuous(limits = c(60, 100), breaks = seq(60, 100, by = 10)) +
    labs(x = "Years already survived", y = "Conditional 5-year survival (%)",
         title = title_txt, subtitle = "Primary baseline IPTW") +
    pub_theme(width_mm = 180) +
    theme(legend.position = "bottom")
}

ps3a <- make_cond_line("OS",  "5-year conditional overall survival")
ps3b <- make_cond_line("CSS", "5-year conditional cancer-specific survival")

cs_os <- cs[Endpoint == "OS"]
cs_os[, Stage_Short := sub(" \\(2004-2022 AJCC\\)", "", Stratum)]
cs_os[, Row_Label := paste0(Stage_Short, " (", ifelse(grepl("Early", Age_Group), "<50 y", ">=50 y"), ")")]
cs_os[, Row_Label := factor(Row_Label, levels = rev(c(
  "Stage I (<50 y)", "Stage I (>=50 y)",
  "Stage II (<50 y)", "Stage II (>=50 y)",
  "Stage III (<50 y)", "Stage III (>=50 y)"
)))]

ps3c <- ggplot(cs_os, aes(x = factor(Landmark_Year), y = Row_Label, fill = Cond_5y_Surv)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.1f%%", Cond_5y_Surv)),
            color = ifelse(cs_os$Cond_5y_Surv >= 80, "white", "#1E293B"),
            size = 2.45, fontface = "bold") +
  scale_fill_gradient(low = "#E2E8F0", high = "#384D7A", limits = c(60, 96),
                      name = "5-year conditional OS (%)") +
  labs(x = "Years already survived (landmark)", y = NULL,
       title = "Stage-stratified 5-year conditional overall survival (2004-2022 AJCC stages)") +
  pub_theme(width_mm = 180) +
  theme(legend.position = "bottom", axis.text.y = element_text(size = 7.0))

figS3 <- compose_panels(ps3a, ps3b, ps3c, design = "AB\nCC",
                    widths = c(1, 1), heights = c(1.0, 0.95),
                    width_mm = 180, height_mm = 165)
save_figure(figS3, "figures/figS3_r2_conditional.png", width_mm = 180, height_mm = 165)
ggsave("figures/submission/figS3_r2_conditional.pdf", figS3, width = 180, height = 165, units = "mm", device = grDevices::cairo_pdf)

# ------------------------------------------------------------------------------
# Supplemental Fig. 4: Subgroup CSS HRs with BH-FDR interaction P values
# ------------------------------------------------------------------------------
sg <- fread("results/r2_tableS6_subgroups.csv")
sg_css <- sg[Outcome == "CSS"]
sg_css[, Subgroup_F := paste0(Subgroup, " (FDR ",
                              ifelse(P_Interaction_FDR < 0.001, "< 0.001", sprintf("= %.3f", P_Interaction_FDR)), ")")]
sg_css[, Subgroup_F := factor(Subgroup_F, levels = unique(Subgroup_F))]
sg_css[, Level := factor(Level, levels = rev(unique(Level)))]

figS4 <- ggplot(sg_css, aes(x = HR, y = Level)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#64748B", linewidth = 0.42) +
  geom_errorbar(aes(xmin = Lower, xmax = Upper), width = 0.22, linewidth = 0.55, color = "#384D7A") +
  geom_point(size = 2.3, color = "#C4615A", shape = 16) +
  geom_text(aes(x = 1.05, label = sprintf("%s  (n=%s)", HR_Str, format(N, big.mark = ","))),
            hjust = 0, size = 2.40, color = "#1E293B") +
  facet_grid(Subgroup_F ~ ., scales = "free_y", space = "free_y") +
  scale_x_log10(breaks = c(0.4, 0.5, 0.6, 0.8, 1.0)) +
  coord_cartesian(xlim = c(0.35, 2.35)) +
  labs(x = "Cancer-specific mortality HR, early- vs late-onset (log scale)", y = NULL,
       title = "Subgroup analyses for cancer-specific survival (primary baseline IPTW)",
       subtitle = "Strip labels report Benjamini-Hochberg FDR-adjusted interaction P values") +
  pub_theme(width_mm = 180) +
  theme(
    strip.text.y = element_text(angle = 0, hjust = 0, size = 6.6, face = "bold", color = "#1E293B"),
    strip.background = element_rect(fill = "#F1F5F9", color = NA),
    axis.text.y = element_text(size = 6.8)
  )

save_figure(figS4, "figures/figS4_r2_subgroups.png", width_mm = 180, height_mm = 172)
ggsave("figures/submission/figS4_r2_subgroups.pdf", figS4, width = 180, height = 172, units = "mm", device = grDevices::cairo_pdf)

cat("Supplemental Figs. 1-4 saved successfully.\n")
