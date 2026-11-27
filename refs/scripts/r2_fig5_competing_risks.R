# ==============================================================================
# Script: r2_fig5_competing_risks.R
# Submission Figure 5 (formerly Figure 4; Round 2 revision)
# Design spec:
#   - Scientific message: Three-state competing-risk decomposition under primary
#     baseline IPTW shows that other-cause mortality (OCM) explains 65% of the
#     5-year and 78% of the 10-year absolute all-cause mortality gap, while a
#     modest colorectal cancer-specific mortality (CCSM) advantage persists.
#   - Panels:
#       a: Weighted cumulative incidence of CCSM (0-120 mo) with 95% CI ribbons
#          and numbers-at-risk table below (addressing R1.3a, R1.7).
#       b: Weighted cumulative incidence of Other-cause mortality (OCM; renamed
#          from non-cancer per R1.3a) with 95% CI ribbons & numbers at risk.
#       c: Weighted cause-of-death composition across 5 follow-up intervals
#          (3 states: CCSM, OCM, Unknown COD).
#       d: Forest plot of cause-specific HRs and Fine-Gray subdistribution HRs
#          for CCSM and OCM (primary baseline IPTW vs secondary treatment IPTW).
#   - Canvas: 180 x 178 mm; design "AB\nCD", heights c(1.18, 0.92).
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

source("scripts/plot_theme.R")

cif   <- fread("results/r2_fig5_cif_curves.csv")
absd  <- fread("results/r2_table2_cif_absdiff.csv")
comp  <- fread("results/r2_cause_composition.csv")
fg_dt <- fread("results/r2_fig5_finegray_forest.csv")
fu    <- fread("results/r2_followup_support.csv")

cif_120 <- cif[Time <= 120]
cif_120[, Cohort := factor(Cohort, levels = c("Early-Onset (<50)", "Late-Onset (>=50)"))]

risk_times <- c(0, 24, 48, 72, 96, 120)
risk_dt <- rbindlist(lapply(c("Early-Onset (<50)", "Late-Onset (>=50)"), function(g) {
  r <- fu[Group == g]
  data.table(
    Group = ifelse(grepl("Early", g), "<50 y", ">=50 y"),
    Time = risk_times,
    N_Risk = c(r$AtRisk_0m, r$AtRisk_24m, r$AtRisk_48m, r$AtRisk_72m, r$AtRisk_96m, r$AtRisk_120m)
  )
}))
risk_dt[, Label := format(as.integer(N_Risk), big.mark = ",", trim = TRUE)]
risk_dt[, Group := factor(Group, levels = c(">=50 y", "<50 y"))]

d5_ccsm  <- absd[Spec == "Primary (baseline IPTW)" & Time_Months == 60  & Endpoint == "CCSM", Diff_pp]
d10_ccsm <- absd[Spec == "Primary (baseline IPTW)" & Time_Months == 120 & Endpoint == "CCSM", Diff_pp]
d5_ocm   <- absd[Spec == "Primary (baseline IPTW)" & Time_Months == 60  & Endpoint == "OCM",  Diff_pp]
d10_ocm  <- absd[Spec == "Primary (baseline IPTW)" & Time_Months == 120 & Endpoint == "OCM",  Diff_pp]

make_cif_panel <- function(val_col, se_col, title_txt, ann_txt) {
  d <- copy(cif_120)
  d[, `:=`(est = get(val_col), lo = pmax(0, get(val_col) - 1.96 * get(se_col)),
           hi = pmin(1, get(val_col) + 1.96 * get(se_col)))]
  p_top <- ggplot(d, aes(x = Time, y = est, color = Cohort, fill = Cohort, linetype = Cohort)) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.18, color = NA) +
    geom_line(linewidth = 0.72) +
    annotate("text", x = 4, y = 0.285, label = ann_txt, hjust = 0, vjust = 1,
             size = 2.45, color = "#1E293B", lineheight = 1.08) +
    scale_color_manual(values = c("Early-Onset (<50)" = "#C4615A", "Late-Onset (>=50)" = "#384D7A"), name = NULL) +
    scale_fill_manual(values = c("Early-Onset (<50)" = "#C4615A", "Late-Onset (>=50)" = "#384D7A"), name = NULL) +
    scale_linetype_manual(values = c("Early-Onset (<50)" = "solid", "Late-Onset (>=50)" = "longdash"), name = NULL) +
    scale_x_continuous(breaks = risk_times, limits = c(0, 120)) +
    scale_y_continuous(limits = c(0, 0.31), breaks = seq(0, 0.30, by = 0.05),
                       labels = scales::percent_format(accuracy = 1)) +
    labs(x = NULL, y = "Cumulative incidence",
         title = title_txt, subtitle = "Baseline IPTW 3-state Aalen-Johansen; 95% CI") +
    pub_theme(width_mm = 180) +
    theme(
      legend.position = "top",
      legend.margin = margin(b = 1, unit = "mm"),
      legend.key.size = unit(3.5, "mm"),
      plot.margin = margin(t = 2, r = 3, b = 0, l = 2, "mm")
    )

  p_risk <- ggplot(risk_dt, aes(x = Time, y = Group, label = Label, color = Group)) +
    geom_text(size = 2.15, show.legend = FALSE) +
    scale_color_manual(values = c("<50 y" = "#C4615A", ">=50 y" = "#384D7A")) +
    scale_x_continuous(breaks = risk_times, limits = c(-6, 126)) +
    labs(x = "Months since diagnosis (No. at risk)", y = NULL) +
    theme_void(base_family = "sans") +
    theme(
      axis.text.y = element_text(size = 6.3, color = "#334155", hjust = 1, margin = margin(r = 2)),
      axis.title.x = element_text(size = 7.2, color = "#1E293B", margin = margin(t = 2)),
      plot.margin = margin(t = 1, r = 3, b = 2, l = 2, "mm")
    )

  p_top / p_risk + plot_layout(heights = c(4.3, 1.15))
}

p5a <- make_cif_panel("CCSM", "CCSM_SE", "Colorectal cancer-specific mortality",
                      sprintf("5-year diff: %.2f pp\n10-year diff: %.2f pp", d5_ccsm, d10_ccsm))
p5b <- make_cif_panel("OCM",  "OCM_SE",  "Other-cause mortality",
                      sprintf("5-year diff: %.2f pp\n10-year diff: %.2f pp", d5_ocm, d10_ocm))

# Panel C: Cause-of-death composition across intervals (3 states)
comp_long <- melt(comp, id.vars = c("Age_Group", "Time_Bin"),
                  measure.vars = c("CCSM_Prop", "OCM_Prop", "UnkCOD_Prop"),
                  variable.name = "Cause", value.name = "Prop")
comp_long[, Cause := factor(Cause,
                            levels = c("UnkCOD_Prop", "OCM_Prop", "CCSM_Prop"),
                            labels = c("Unknown COD", "Other-cause", "Cancer-specific"))]
comp_long[, Age_Group := factor(Age_Group, levels = c("Early-Onset (<50)", "Late-Onset (>=50)"))]
comp_long[, Time_Bin := factor(Time_Bin, levels = c("<=1y", "1-3y", "3-5y", "5-10y", ">10y"))]

p5c <- ggplot(comp_long, aes(x = Time_Bin, y = Prop, fill = Cause)) +
  geom_col(width = 0.72) +
  facet_wrap(~Age_Group) +
  scale_fill_manual(values = c("Cancer-specific" = "#C4615A",
                               "Other-cause" = "#2E7D6F",
                               "Unknown COD" = "#94A3B8"), name = NULL) +
  scale_y_continuous(limits = c(0, 1.02), breaks = seq(0, 1, by = 0.25),
                     labels = scales::percent_format(accuracy = 1)) +
  labs(x = "Years since diagnosis", y = "Proportion of deaths",
       title = "Cause-of-death composition over time",
       subtitle = "Baseline IPTW-weighted shares across 3 states") +
  pub_theme(width_mm = 180) +
  theme(
    legend.position = "bottom",
    legend.margin = margin(t = 1, unit = "mm"),
    legend.key.size = unit(3.0, "mm"),
    strip.text = element_text(size = 7.2, face = "bold", color = "#1E293B"),
    axis.text.x = element_text(size = 6.5)
  )

# Panel D: Cause-specific HR & Fine-Gray subdistribution HR (Primary vs Secondary)
fg <- copy(fg_dt)
fg[, Row_Label := paste0(Endpoint, " ", ifelse(grepl("Fine", Model), "sdHR", "csHR"))]
fg[, Row_Label := factor(Row_Label, levels = c("OCM sdHR", "OCM csHR", "CCSM sdHR", "CCSM csHR"))]
fg[, Spec_Short := ifelse(grepl("Primary", Spec), "Baseline IPTW", "Treatment-adjusted")]
fg[, Spec_Short := factor(Spec_Short, levels = c("Baseline IPTW", "Treatment-adjusted"))]
fg_prim <- fg[grepl("Primary", Spec)]

p5d <- ggplot(fg, aes(x = HR, y = Row_Label, color = Spec_Short, shape = Spec_Short)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#64748B", linewidth = 0.42) +
  geom_errorbar(aes(xmin = Lower, xmax = Upper),
                position = position_dodge(width = 0.42), width = 0.18, linewidth = 0.52) +
  geom_point(position = position_dodge(width = 0.42), size = 2.2) +
  geom_text(data = fg_prim, aes(x = 1.12, y = Row_Label, label = HR_Str),
            inherit.aes = FALSE, hjust = 0, size = 2.45, color = "#1E293B") +
  scale_color_manual(values = c("Baseline IPTW" = "#C4615A",
                                "Treatment-adjusted" = "#384D7A"), name = NULL) +
  scale_shape_manual(values = c("Baseline IPTW" = 16,
                                "Treatment-adjusted" = 1), name = NULL) +
  scale_x_log10(breaks = c(0.15, 0.30, 0.60, 1.00)) +
  coord_cartesian(xlim = c(0.11, 4.4)) +
  labs(x = "Hazard ratio (log scale)", y = NULL,
       title = "Cause-specific vs subdistribution HRs",
       subtitle = "Text shows primary baseline IPTW estimates") +
  pub_theme(width_mm = 180) +
  theme(
    legend.position = "bottom",
    legend.margin = margin(t = 1, unit = "mm")
  )

fig5 <- compose_panels(p5a, p5b, p5c, p5d,
                   design = "AB\nCD",
                   widths = c(1, 1), heights = c(1.22, 0.92),
                   width_mm = 180, height_mm = 184)
dir.create("figures/submission", showWarnings = FALSE, recursive = TRUE)
save_figure(fig5, "figures/fig5_r2_competing_risks.png", width_mm = 180, height_mm = 184)
ggsave("figures/submission/fig5_r2_competing_risks.pdf", fig5, width = 180, height = 184, units = "mm", device = grDevices::cairo_pdf)
cat("Fig. 5 saved successfully.\n")
