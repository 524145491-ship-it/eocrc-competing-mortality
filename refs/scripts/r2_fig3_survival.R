# ==============================================================================
# Script: r2_fig3_survival.R
# Submission Figure 3 (Round 2 revision)
# Design spec:
#   - Scientific message: In Stage I-III disease (N=347,453), baseline-IPTW
#     weighted OS shows a large gap while CSS shows a modest advantage that
#     attenuates to HR 0.77 at 36-60 months; 5y/10y RMST differences are far
#     larger for OS than cause-specific CSS.
#   - Panels:
#       a: Baseline-IPTW OS Kaplan-Meier (0-120 mo) with 95% CI ribbons &
#          numbers-at-risk table below (addressing R1.5a, R1.7).
#       b: Baseline-IPTW CSS Kaplan-Meier (0-120 mo) with 95% CI ribbons &
#          numbers-at-risk table below (addressing R1.5a, R1.7).
#       c: Time-varying CSS HR across 5 intervals (primary baseline IPTW vs
#          secondary treatment-adjusted IPTW).
#       d: 5-year and 10-year RMST differences (months) for OS and cause-specific
#          CSS (primary baseline IPTW vs secondary treatment-adjusted IPTW).
#   - Canvas: 180 x 175 mm; design "AB\nCD", heights c(1.18, 0.92).
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(ggplot2)
  library(patchwork)
})

source("scripts/plot_theme.R")

df <- readRDS("data/r2_cohort_iii_weighted.rds")
surv_tab <- fread("results/r2_table1_survival_models.csv")
tv_all   <- fread("results/r2_fig3c_timevarying.csv")
rmst_all <- fread("results/r2_table_rmst.csv")
fu_tab   <- fread("results/r2_followup_support.csv")

os_row  <- surv_tab[Model == "OS: Baseline IPTW-weighted Cox (Primary)"]
css_row <- surv_tab[Model == "CSS: Baseline IPTW-weighted Cox (Primary)"]

km_ci_df <- function(event_var) {
  fit <- survfit(as.formula(paste0("Surv(Survival_Months, ", event_var, ") ~ Age_Group")),
                 data = df, weights = iptw_base)
  sm <- summary(fit, times = seq(0, 120, by = 1))
  d <- data.table(
    time = sm$time,
    surv = sm$surv,
    lower = sm$lower,
    upper = sm$upper,
    strata = gsub("Age_Group=", "", as.character(sm$strata))
  )
  d[, strata := factor(strata, levels = c("Early-Onset (<50)", "Late-Onset (>=50)"))]
  d
}

os_df  <- km_ci_df("OS_Status")
css_df <- km_ci_df("CSS_Status")

# Numbers at risk table data (unweighted counts at 0, 24, 48, 72, 96, 120 mo)
risk_times <- c(0, 24, 48, 72, 96, 120)
risk_dt <- rbindlist(lapply(c("Early-Onset (<50)", "Late-Onset (>=50)"), function(g) {
  r <- fu_tab[Group == g]
  data.table(
    Group = ifelse(grepl("Early", g), "<50 y", ">=50 y"),
    Time = risk_times,
    N_Risk = c(r$AtRisk_0m, r$AtRisk_24m, r$AtRisk_48m, r$AtRisk_72m, r$AtRisk_96m, r$AtRisk_120m)
  )
}))
risk_dt[, Label := format(as.integer(N_Risk), big.mark = ",", trim = TRUE)]
risk_dt[, Group := factor(Group, levels = c(">=50 y", "<50 y"))]

make_km_with_risk <- function(d, title_txt, hr_row, show_legend = FALSE) {
  hr_lbl <- sprintf("Baseline IPTW HR %.2f\n(95%% CI %.2f-%.2f)", hr_row$HR, hr_row$Lower, hr_row$Upper)
  p_km <- ggplot(d, aes(x = time, y = surv, color = strata, fill = strata, linetype = strata)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.18, color = NA) +
    geom_step(linewidth = 0.68) +
    annotate("text", x = 5, y = 0.14, label = hr_lbl, hjust = 0, vjust = 0,
             size = 2.45, color = "#1E293B", lineheight = 1.08) +
    scale_color_manual(values = c("Early-Onset (<50)" = "#C4615A", "Late-Onset (>=50)" = "#384D7A"), name = NULL) +
    scale_fill_manual(values = c("Early-Onset (<50)" = "#C4615A", "Late-Onset (>=50)" = "#384D7A"), name = NULL) +
    scale_linetype_manual(values = c("Early-Onset (<50)" = "solid", "Late-Onset (>=50)" = "longdash"), name = NULL) +
    scale_x_continuous(breaks = risk_times, limits = c(0, 120)) +
    scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, by = 0.2),
                       labels = scales::percent_format(accuracy = 1)) +
    labs(x = NULL, y = "Survival probability",
         title = title_txt, subtitle = "Baseline IPTW-weighted; 95% CI bands") +
    pub_theme(width_mm = 180) +
    theme(
      legend.position = if (show_legend) "top" else "none",
      legend.margin = margin(b = 1, unit = "mm"),
      legend.key.size = unit(3.5, "mm"),
      plot.margin = margin(t = 2, r = 3, b = 0, l = 2, "mm")
    )

  p_risk <- ggplot(risk_dt, aes(x = Time, y = Group, label = Label, color = Group)) +
    geom_text(size = 2.15, fontface = "plain", show.legend = FALSE) +
    scale_color_manual(values = c("<50 y" = "#C4615A", ">=50 y" = "#384D7A")) +
    scale_x_continuous(breaks = risk_times, limits = c(-6, 126)) +
    labs(x = "Months since diagnosis (No. at risk)", y = NULL) +
    theme_void(base_family = "sans") +
    theme(
      axis.text.y = element_text(size = 6.3, color = "#334155", hjust = 1, margin = margin(r = 2)),
      axis.title.x = element_text(size = 7.2, color = "#1E293B", margin = margin(t = 2)),
      plot.margin = margin(t = 1, r = 3, b = 2, l = 2, "mm")
    )

  p_km / p_risk + plot_layout(heights = c(4.3, 1.15))
}

p3a <- make_km_with_risk(os_df,  "Overall survival (Stage I-III)", os_row, TRUE)
p3b <- make_km_with_risk(css_df, "Cancer-specific survival (Stage I-III)", css_row, TRUE)

# Panel C: Interval-specific CSS HR (Primary baseline vs Secondary treatment-adjusted)
tv <- tv_all[Endpoint == "CSS"]
tv[, Interval := factor(Interval, levels = c("0-12 months", "12-36 months", "36-60 months",
                                             "60-120 months", ">120 months"),
                        labels = c("0-1 y", "1-3 y", "3-5 y", "5-10 y", ">10 y"))]
tv[, Spec_Short := ifelse(grepl("Primary", Spec), "Baseline IPTW", "Treatment-adjusted")]
tv[, Spec_Short := factor(Spec_Short, levels = c("Baseline IPTW", "Treatment-adjusted"))]
tv[, X := as.integer(Interval) + ifelse(grepl("Primary", Spec), -0.08, 0.08)]

tv_prim <- tv[grepl("Primary", Spec)]

p3c <- ggplot(tv, aes(x = X, y = HR, color = Spec_Short, shape = Spec_Short, linetype = Spec_Short)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "#64748B", linewidth = 0.42) +
  geom_errorbar(aes(ymin = Lower, ymax = Upper), width = 0.14, linewidth = 0.50) +
  geom_line(linewidth = 0.60) +
  geom_point(size = 2.1) +
  geom_text(data = tv_prim, aes(x = as.integer(Interval), y = 1.14, label = sprintf("%.2f", HR)),
            inherit.aes = FALSE, size = 2.55, color = "#C4615A", fontface = "bold") +
  scale_color_manual(values = c("Baseline IPTW" = "#C4615A",
                                "Treatment-adjusted" = "#384D7A"), name = NULL) +
  scale_shape_manual(values = c("Baseline IPTW" = 16,
                                "Treatment-adjusted" = 1), name = NULL) +
  scale_linetype_manual(values = c("Baseline IPTW" = "solid",
                                   "Treatment-adjusted" = "dashed"), name = NULL) +
  scale_x_continuous(breaks = 1:5, labels = levels(tv$Interval)) +
  scale_y_log10(breaks = c(0.3, 0.4, 0.6, 0.8, 1.0)) +
  coord_cartesian(xlim = c(0.6, 5.4), ylim = c(0.28, 1.25)) +
  labs(x = "Follow-up interval", y = "Cancer-specific HR (log scale)",
       title = "Interval-specific cancer-specific HRs",
       subtitle = "Numbers above line show primary baseline IPTW HRs") +
  pub_theme(width_mm = 180) +
  theme(
    legend.position = "bottom",
    legend.margin = margin(t = 1, unit = "mm")
  )

# Panel D: 5-year and 10-year RMST differences (Primary baseline vs Secondary treatment-adjusted)
rmst_dt <- copy(rmst_all)
rmst_dt[, Label := paste0(Endpoint, ", ", Horizon)]
rmst_dt[, Label := factor(Label, levels = c("OS, 5-year", "CSS, 5-year", "OS, 10-year", "CSS, 10-year"))]
rmst_dt[, Spec_Short := ifelse(grepl("Primary", Spec), "Baseline IPTW", "Treatment-adjusted")]
rmst_dt[, Spec_Short := factor(Spec_Short, levels = c("Baseline IPTW", "Treatment-adjusted"))]
rmst_prim <- rmst_dt[grepl("Primary", Spec)]

p3d <- ggplot(rmst_dt, aes(x = Difference, y = Label, color = Spec_Short, shape = Spec_Short)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.42) +
  geom_errorbar(aes(xmin = Diff_Lower, xmax = Diff_Upper),
                position = position_dodge(width = 0.42), width = 0.18, linewidth = 0.52) +
  geom_point(position = position_dodge(width = 0.42), size = 2.2) +
  geom_text(data = rmst_prim, aes(x = 20.6, y = Label,
                                  label = sprintf("%.2f (%.2f-%.2f)", Difference, Diff_Lower, Diff_Upper)),
            inherit.aes = FALSE, hjust = 0, size = 2.40, color = "#1E293B") +
  scale_color_manual(values = c("Baseline IPTW" = "#C4615A",
                                "Treatment-adjusted" = "#384D7A"), name = NULL) +
  scale_shape_manual(values = c("Baseline IPTW" = 16,
                                "Treatment-adjusted" = 1), name = NULL) +
  scale_x_continuous(breaks = seq(0, 20, by = 5)) +
  coord_cartesian(xlim = c(0, 33.5)) +
  labs(x = "RMST difference, early minus late (months)", y = NULL,
       title = "5- and 10-year RMST differences",
       subtitle = "CSS RMST derived from cause-specific survival curve") +
  pub_theme(width_mm = 180) +
  theme(
    legend.position = "bottom",
    legend.margin = margin(t = 1, unit = "mm")
  )

fig3 <- compose_panels(p3a, p3b, p3c, p3d,
                   design = "AB\nCD",
                   widths = c(1, 1), heights = c(1.22, 0.92),
                   width_mm = 180, height_mm = 184)
dir.create("figures/submission", showWarnings = FALSE, recursive = TRUE)
save_figure(fig3, "figures/fig3_r2_survival.png", width_mm = 180, height_mm = 184)
ggsave("figures/submission/fig3_r2_survival.pdf", fig3, width = 180, height = 184, units = "mm", device = grDevices::cairo_pdf)
cat("Fig. 3 saved successfully.\n")
