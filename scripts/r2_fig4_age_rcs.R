# ==============================================================================
# Script: r2_fig4_age_rcs.R
# Submission Figure 4 (NEW in Round 2 revision, directly addressing R1.5a & R1.5b)
# Design spec:
#   - Scientific message: Across continuous age (18-90 y) in Stage I-III CRC
#     (N=347,453), cancer-specific mortality hazard is essentially flat below
#     age 50 (with wider 95% CIs at the youngest, sparsely populated ages) and
#     rises steeply after age 50, whereas all-cause mortality rises monotonically
#     from young adulthood onward.
#   - Panels:
#       a: Continuous-age CSS HR curve (5-knot RCS, ref = 50 y, baseline-adjusted,
#          95% CI ribbon, explicit LRT P for nonlinearity) stacked above the
#          age-specific distribution of patients and CSS death events.
#       b: Continuous-age OS HR curve (5-knot RCS, ref = 50 y, baseline-adjusted,
#          95% CI ribbon, explicit LRT P for nonlinearity) stacked above the
#          age-specific distribution of patients and OS death events.
#   - Canvas: 180 x 130 mm (full-width); design "AB", widths c(1, 1).
#   - Palette: CSS curve #C4615A, OS curve #384D7A; patient bar #CBD5E1, event
#     overlay #C4615A (CSS) / #384D7A (OS).
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

source("scripts/plot_theme.R")

curves <- fread("results/r2_fig4_age_rcs_survival.csv")
tests  <- fread("results/r2_table_age_rcs_survival.csv")
adist  <- fread("results/r2_age_distribution_single.csv")
aband  <- fread("results/r2_age_distribution_events.csv")

# Primary baseline-adjusted curves
c_css <- curves[Spec == "Primary (baseline-adjusted)" & Endpoint == "CSS"]
c_os  <- curves[Spec == "Primary (baseline-adjusted)" & Endpoint == "OS"]
t_css <- tests[Spec == "Primary (baseline-adjusted)" & Endpoint == "CSS"]
t_os  <- tests[Spec == "Primary (baseline-adjusted)" & Endpoint == "OS"]

# Youngest-age support counts (<35 y)
n_18_24 <- aband[Age_Band == "18-24", N]; e_css_18_24 <- aband[Age_Band == "18-24", CSS_Events]
n_25_29 <- aband[Age_Band == "25-29", N]; e_css_25_29 <- aband[Age_Band == "25-29", CSS_Events]
n_30_34 <- aband[Age_Band == "30-34", N]; e_css_30_34 <- aband[Age_Band == "30-34", CSS_Events]

young_lbl <- sprintf("Youngest ages (n / CSS deaths):\n18-24 y: %s / %s\n25-29 y: %s / %s\n30-34 y: %s / %s",
                     format(n_18_24, big.mark=","), format(e_css_18_24, big.mark=","),
                     format(n_25_29, big.mark=","), format(e_css_25_29, big.mark=","),
                     format(n_30_34, big.mark=","), format(e_css_30_34, big.mark=","))

# Panel A top: CSS spline curve
p4a_top <- ggplot(c_css, aes(x = Age, y = HR)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "#64748B", linewidth = 0.42) +
  geom_vline(xintercept = 50, linetype = "dotted", color = "#94A3B8", linewidth = 0.42) +
  geom_ribbon(aes(ymin = Lower, ymax = Upper), fill = "#C4615A", alpha = 0.22) +
  geom_line(color = "#C4615A", linewidth = 0.78) +
  annotate("text", x = 18.5, y = 5.4,
           label = sprintf("LRT nonlinearity:\nP < 0.001 (chi-sq = %.1f)", t_css$LRT_Chisq_Nonlinear),
           hjust = 0, vjust = 1, size = 2.30, color = "#1E293B", lineheight = 1.08) +
  annotate("text", x = 18.5, y = 3.15, label = young_lbl,
           hjust = 0, vjust = 1, size = 2.15, color = "#475569", lineheight = 1.08) +
  scale_x_continuous(breaks = seq(20, 90, by = 10)) +
  scale_y_log10(breaks = c(0.6, 0.8, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0)) +
  coord_cartesian(xlim = c(18, 90), ylim = c(0.55, 11.5)) +
  labs(x = NULL, y = "Adjusted HR vs age 50 (log scale)",
       title = "Cancer-specific mortality across age",
       subtitle = "5-knot RCS, baseline-adjusted; 95% CI band") +
  pub_theme(width_mm = 180) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.margin = margin(t = 2, r = 3, b = 1, l = 2, "mm")
  )

# Panel A bottom: Age distribution of patients & CSS events (cap display at 90 for 90+ bar clarity)
ad_plot <- adist[Age <= 89]
p4a_bot <- ggplot(ad_plot, aes(x = Age)) +
  geom_col(aes(y = N / 1000, fill = "Patients"), width = 0.82) +
  geom_col(aes(y = CSS_Events / 1000, fill = "CSS deaths"), width = 0.82) +
  geom_vline(xintercept = 50, linetype = "dotted", color = "#94A3B8", linewidth = 0.40) +
  scale_fill_manual(values = c("Patients" = "#CBD5E1", "CSS deaths" = "#C4615A"), name = NULL) +
  scale_x_continuous(breaks = seq(20, 90, by = 10), limits = c(18, 90)) +
  scale_y_continuous(breaks = c(0, 5, 10), limits = c(0, 11.2)) +
  labs(x = "Age at diagnosis (years)", y = "Count (x1,000)") +
  pub_theme(width_mm = 180) +
  theme(
    legend.position = "bottom",
    legend.margin = margin(t = 1, unit = "mm"),
    legend.key.size = unit(3.0, "mm"),
    plot.margin = margin(t = 0, r = 3, b = 2, l = 2, "mm")
  )

p4a <- p4a_top / p4a_bot + plot_layout(heights = c(2.6, 1.1))

# Panel B top: OS spline curve
e_os_18_24 <- aband[Age_Band == "18-24", OS_Events]
e_os_25_29 <- aband[Age_Band == "25-29", OS_Events]
e_os_30_34 <- aband[Age_Band == "30-34", OS_Events]
young_os_lbl <- sprintf("Youngest ages (n / OS deaths):\n18-24 y: %s / %s\n25-29 y: %s / %s\n30-34 y: %s / %s",
                        format(n_18_24, big.mark=","), format(e_os_18_24, big.mark=","),
                        format(n_25_29, big.mark=","), format(e_os_25_29, big.mark=","),
                        format(n_30_34, big.mark=","), format(e_os_30_34, big.mark=","))

p4b_top <- ggplot(c_os, aes(x = Age, y = HR)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "#64748B", linewidth = 0.42) +
  geom_vline(xintercept = 50, linetype = "dotted", color = "#94A3B8", linewidth = 0.42) +
  geom_ribbon(aes(ymin = Lower, ymax = Upper), fill = "#384D7A", alpha = 0.22) +
  geom_line(color = "#384D7A", linewidth = 0.78) +
  annotate("text", x = 18.5, y = 5.4,
           label = sprintf("LRT nonlinearity:\nP < 0.001 (chi-sq = %.1f)", t_os$LRT_Chisq_Nonlinear),
           hjust = 0, vjust = 1, size = 2.30, color = "#1E293B", lineheight = 1.08) +
  annotate("text", x = 18.5, y = 3.15, label = young_os_lbl,
           hjust = 0, vjust = 1, size = 2.15, color = "#475569", lineheight = 1.08) +
  scale_x_continuous(breaks = seq(20, 90, by = 10)) +
  scale_y_log10(breaks = c(0.6, 0.8, 1.0, 1.5, 2.0, 3.0, 5.0, 10.0)) +
  coord_cartesian(xlim = c(18, 90), ylim = c(0.55, 11.5)) +
  labs(x = NULL, y = "Adjusted HR vs age 50 (log scale)",
       title = "All-cause mortality across age",
       subtitle = "5-knot RCS, baseline-adjusted; 95% CI band") +
  pub_theme(width_mm = 180) +
  theme(
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    plot.margin = margin(t = 2, r = 3, b = 1, l = 2, "mm")
  )

p4b_bot <- ggplot(ad_plot, aes(x = Age)) +
  geom_col(aes(y = N / 1000, fill = "Patients"), width = 0.82) +
  geom_col(aes(y = OS_Events / 1000, fill = "All-cause deaths"), width = 0.82) +
  geom_vline(xintercept = 50, linetype = "dotted", color = "#94A3B8", linewidth = 0.40) +
  scale_fill_manual(values = c("Patients" = "#CBD5E1", "All-cause deaths" = "#384D7A"), name = NULL) +
  scale_x_continuous(breaks = seq(20, 90, by = 10), limits = c(18, 90)) +
  scale_y_continuous(breaks = c(0, 5, 10), limits = c(0, 11.2)) +
  labs(x = "Age at diagnosis (years)", y = "Count (x1,000)") +
  pub_theme(width_mm = 180) +
  theme(
    legend.position = "bottom",
    legend.margin = margin(t = 1, unit = "mm"),
    legend.key.size = unit(3.0, "mm"),
    plot.margin = margin(t = 0, r = 3, b = 2, l = 2, "mm")
  )

p4b <- p4b_top / p4b_bot + plot_layout(heights = c(2.6, 1.1))

fig4 <- compose_panels(p4a, p4b, design = "AB", widths = c(1, 1),
                   width_mm = 180, height_mm = 132)
dir.create("figures/submission", showWarnings = FALSE, recursive = TRUE)
save_figure(fig4, "figures/fig4_r2_age_rcs.png", width_mm = 180, height_mm = 132)
ggsave("figures/submission/fig4_r2_age_rcs.pdf", fig4, width = 180, height = 132, units = "mm", device = grDevices::cairo_pdf)
cat("Fig. 4 saved successfully.\n")
