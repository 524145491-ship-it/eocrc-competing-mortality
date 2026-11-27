# ==============================================================================
# Script: r2_fig2_metastasis.R
# Submission Figure 2 (Round 2 revision)
# Design spec:
#   - Scientific message: Early-onset patients have higher overall synchronous
#     metastatic burden across all diagnosed CRC (N=259,516, diagnosis-eligible),
#     but within patients presenting with M1 disease (N=53,350), liver and bone
#     shares are similar while lung and multi-organ proportions are lower.
#   - Panels:
#       a: Forest plot of adjusted ORs (with BH-FDR) across all diagnosed CRC
#          (2010-2022, N=259,516, retaining valid 0-mo follow-up).
#       b: Forest plot of adjusted ORs (with BH-FDR) among patients presenting
#          with synchronous M1 disease (N=53,350; addressing R1.4a).
#       c: Continuous-age 5-knot spline OR curves (ref = age 50 y) with 95% CI
#          ribbons for any metastasis (all diagnosed), liver metastasis (all),
#          and lung metastasis (within M1).
#   - Canvas: 180 x 162 mm (full-width); design "AB\nCC", heights c(1.08, 0.92).
#   - Palette: #C4615A (FDR<0.05 / Any mets), #384D7A (FDR>=0.05 / Liver),
#     #2E7D6F (Lung within M1).
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

source("scripts/plot_theme.R")

m_all <- fread("results/r2_metastasis_all.csv")
m_m1  <- fread("results/r2_metastasis_within_m1.csv")
rcs   <- fread("results/r2_fig2c_rcs_curves.csv")

# Clean labels
clean_all <- c(
  "Any Distant Metastasis" = "Any distant metastasis",
  "Liver Metastasis (Overall)" = "Liver (overall)",
  "Isolated Liver Metastasis (strict)" = "Isolated liver (strict)",
  "Lung Metastasis (Overall)" = "Lung (overall)",
  "Isolated Lung Metastasis (strict)" = "Isolated lung (strict)",
  "Bone Metastasis" = "Bone",
  "Brain Metastasis" = "Brain",
  "Multiple Organ Metastases (>=2)" = "Multi-organ (>=2 sites)"
)
m_all[, Label := clean_all[Endpoint]]
m_all[, Sig := ifelse(P_FDR < 0.05, "FDR < 0.05", "FDR >= 0.05")]
m_all[, Label := factor(Label, levels = rev(unname(clean_all)))]
m_all[, Ann := sprintf("%.2f (%.2f-%.2f)", Adjusted_OR, Adjusted_OR_Lower, Adjusted_OR_Upper)]

p2a <- ggplot(m_all, aes(x = Adjusted_OR, y = Label, color = Sig, shape = Sig)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#64748B", linewidth = 0.42) +
  geom_errorbar(aes(xmin = Adjusted_OR_Lower, xmax = Adjusted_OR_Upper), width = 0.22, linewidth = 0.55) +
  geom_point(size = 2.2) +
  geom_text(aes(x = 1.72, label = Ann), hjust = 0, size = 2.45, color = "#1E293B", show.legend = FALSE) +
  scale_color_manual(values = c("FDR < 0.05" = "#C4615A", "FDR >= 0.05" = "#384D7A"), name = NULL) +
  scale_shape_manual(values = c("FDR < 0.05" = 16, "FDR >= 0.05" = 15), name = NULL) +
  scale_x_log10(breaks = c(0.6, 0.8, 1.0, 1.2, 1.6)) +
  coord_cartesian(xlim = c(0.55, 2.95)) +
  labs(x = "Adjusted OR (log scale)", y = NULL,
       title = "All diagnosed CRC (N = 259,516)",
       subtitle = "Diagnosis-eligible (2010-2022, incl. 0-mo)") +
  pub_theme(width_mm = 180) +
  theme(
    legend.position = "bottom",
    legend.margin = margin(t = 1, unit = "mm"),
    axis.text.y = element_text(size = 6.9)
  )

clean_m1 <- c(
  "Liver Metastasis (among M1)" = "Liver (overall)",
  "Isolated Liver Metastasis (strict, among M1)" = "Isolated liver (strict)",
  "Lung Metastasis (among M1)" = "Lung (overall)",
  "Isolated Lung Metastasis (strict, among M1)" = "Isolated lung (strict)",
  "Bone Metastasis (among M1)" = "Bone",
  "Brain Metastasis (among M1)" = "Brain",
  "Multiple Organ Metastases >=2 (among M1)" = "Multi-organ (>=2 sites)",
  "Other/Unknown Distant Site Only (0 of 4 recorded)" = "Other/unknown site only"
)
m_m1[, Label := clean_m1[Endpoint]]
m_m1[, Sig := ifelse(P_FDR < 0.05, "FDR < 0.05", "FDR >= 0.05")]
m_m1[, Label := factor(Label, levels = rev(unname(clean_m1)))]
m_m1[, Ann := sprintf("%.2f (%.2f-%.2f)", Adjusted_OR, Adjusted_OR_Lower, Adjusted_OR_Upper)]

p2b <- ggplot(m_m1, aes(x = Adjusted_OR, y = Label, color = Sig, shape = Sig)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#64748B", linewidth = 0.42) +
  geom_errorbar(aes(xmin = Adjusted_OR_Lower, xmax = Adjusted_OR_Upper), width = 0.22, linewidth = 0.55) +
  geom_point(size = 2.2) +
  geom_text(aes(x = 1.72, label = Ann), hjust = 0, size = 2.45, color = "#1E293B", show.legend = FALSE) +
  scale_color_manual(values = c("FDR < 0.05" = "#C4615A", "FDR >= 0.05" = "#384D7A"), name = NULL) +
  scale_shape_manual(values = c("FDR < 0.05" = 16, "FDR >= 0.05" = 15), name = NULL) +
  scale_x_log10(breaks = c(0.6, 0.8, 1.0, 1.2, 1.6)) +
  coord_cartesian(xlim = c(0.55, 2.95)) +
  labs(x = "Adjusted OR (log scale)", y = NULL,
       title = "Among M1 patients (N = 53,350)",
       subtitle = "Organ distribution conditional on M1") +
  pub_theme(width_mm = 180) +
  theme(
    legend.position = "none",
    axis.text.y = element_text(size = 6.9)
  )

# Panel C: Continuous age RCS curves
rcs_sub <- rcs[
  (Denominator == "All diagnosed" & Endpoint %in% c("Any Distant Metastasis", "Liver Metastasis (Overall)")) |
  (Denominator == "Within M1" & Endpoint == "Lung Metastasis (among M1)")
]
rcs_sub[, Curve := fcase(
  Endpoint == "Any Distant Metastasis", "Any distant metastasis (all diagnosed)",
  Endpoint == "Liver Metastasis (Overall)", "Liver metastasis (all diagnosed)",
  Endpoint == "Lung Metastasis (among M1)", "Lung metastasis (among M1 patients)"
)]
rcs_sub[, Curve := factor(Curve, levels = c(
  "Any distant metastasis (all diagnosed)",
  "Liver metastasis (all diagnosed)",
  "Lung metastasis (among M1 patients)"
))]

p2c <- ggplot(rcs_sub, aes(x = Age, y = OR, color = Curve, fill = Curve, linetype = Curve)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "#64748B", linewidth = 0.42) +
  geom_vline(xintercept = 50, linetype = "dotted", color = "#94A3B8", linewidth = 0.42) +
  geom_ribbon(aes(ymin = Lower, ymax = Upper), alpha = 0.14, color = NA) +
  geom_line(linewidth = 0.72) +
  annotate("text", x = 51.2, y = 1.62, label = "Reference age 50 y (OR = 1.0)",
           hjust = 0, size = 2.45, color = "#475569") +
  scale_color_manual(values = c(
    "Any distant metastasis (all diagnosed)" = "#C4615A",
    "Liver metastasis (all diagnosed)" = "#384D7A",
    "Lung metastasis (among M1 patients)" = "#2E7D6F"
  ), name = NULL) +
  scale_fill_manual(values = c(
    "Any distant metastasis (all diagnosed)" = "#C4615A",
    "Liver metastasis (all diagnosed)" = "#384D7A",
    "Lung metastasis (among M1 patients)" = "#2E7D6F"
  ), name = NULL) +
  scale_linetype_manual(values = c(
    "Any distant metastasis (all diagnosed)" = "solid",
    "Liver metastasis (all diagnosed)" = "longdash",
    "Lung metastasis (among M1 patients)" = "dotdash"
  ), name = NULL) +
  scale_x_continuous(breaks = seq(20, 90, by = 10)) +
  scale_y_log10(breaks = c(0.5, 0.7, 1.0, 1.5, 2.0, 2.5)) +
  coord_cartesian(xlim = c(18, 90), ylim = c(0.42, 2.65)) +
  labs(x = "Age at diagnosis (years)", y = "Adjusted OR vs age 50 (log scale)",
       title = "Continuous age response for synchronous metastasis",
       subtitle = "5-knot natural cubic spline (all LRT P for nonlinearity < 0.001); ribbons show 95% CIs") +
  pub_theme(width_mm = 180) +
  theme(
    legend.position = "bottom",
    legend.margin = margin(t = 1, unit = "mm")
  )

fig2 <- compose_panels(p2a, p2b, p2c, design = "AB\nCC",
                   widths = c(1, 1), heights = c(1.0, 1.0),
                   width_mm = 180, height_mm = 178)
dir.create("figures/submission", showWarnings = FALSE, recursive = TRUE)
save_figure(fig2, "figures/fig2_r2_metastasis.png", width_mm = 180, height_mm = 178)
ggsave("figures/submission/fig2_r2_metastasis.pdf", fig2, width = 180, height = 178, units = "mm", device = grDevices::cairo_pdf)
cat("Fig. 2 saved successfully.\n")
