# ==============================================================================
# Script: r2_figS5_molecular.R
# Submission Supplemental Figure 5 (Round 2 revision)
# Addresses: E3, R1.6a, R1.6b, R1.6c, R2.6
# Key fixes:
#   - Panel a: Explicitly labels TCGA as "aOR 1.17" and ICGC as "Unadj OR 0.74"
#     (excluding 1 ICGC donor with unknown M status, per R1.6b).
#   - Panel b: Updated TCGA 5 transcriptional program standardized differences
#     after fixing the ^Stage I regex bug (true 4-level AJCC stage adjustment).
#   - Panel c: ICGC 7 driver-gene unadjusted Fisher ORs with BH-FDR across 7 genes.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

source("scripts/plot_theme.R")

tcga_m1 <- fread("results/r2_tcga_m1.csv")
tcga_sc <- fread("results/r2_tcga_scores.csv")
icgc    <- fread("results/r2_icgc_genomic.csv")
icgc_m1 <- icgc[Analysis == "M1 at diagnosis (explicit M1 vs M0), n (%)"]

# Panel A: M1 prevalence with explicit adjusted vs unadjusted labels
m1 <- data.table(
  Cohort = factor(c("TCGA\n(N=556)", "TCGA\n(N=556)", "ICGC-COCA-CN\n(N=410; 1 unk)", "ICGC-COCA-CN\n(N=410; 1 unk)"),
                  levels = c("TCGA\n(N=556)", "ICGC-COCA-CN\n(N=410; 1 unk)")),
  Group  = factor(c("Early-onset (<50)", "Late-onset (>=50)", "Early-onset (<50)", "Late-onset (>=50)"),
                  levels = c("Early-onset (<50)", "Late-onset (>=50)")),
  X = c(tcga_m1$Early_M1, tcga_m1$Late_M1, icgc_m1$Early_Value, icgc_m1$Late_Value),
  N = c(tcga_m1$Early_Total, tcga_m1$Late_Total, icgc_m1$N_Early, icgc_m1$N_Late)
)
m1[, Prop := X / N]
p <- m1$Prop; n <- m1$N; z <- 1.96; den <- 1 + z^2 / n
m1[, Lower := (p + z^2/(2*n) - z * sqrt(p*(1-p)/n + z^2/(4*n^2))) / den]
m1[, Upper := (p + z^2/(2*n) + z * sqrt(p*(1-p)/n + z^2/(4*n^2))) / den]

ann <- data.table(
  Cohort = factor(c("TCGA\n(N=556)", "ICGC-COCA-CN\n(N=410; 1 unk)"),
                  levels = c("TCGA\n(N=556)", "ICGC-COCA-CN\n(N=410; 1 unk)")),
  Label = c(sprintf("Adjusted OR %.2f\n(P = %s)", tcga_m1$Adj_OR, tcga_m1$P_Str),
            sprintf("Unadjusted OR %.2f\n(P = %s)", icgc_m1$Effect, icgc_m1$P_Str))
)

psa <- ggplot(m1, aes(x = Cohort, y = Prop, fill = Group)) +
  geom_col(position = position_dodge(width = 0.68), width = 0.58) +
  geom_errorbar(aes(ymin = Lower, ymax = Upper), position = position_dodge(width = 0.68),
                width = 0.16, linewidth = 0.45) +
  geom_text(data = ann, aes(x = Cohort, y = 0.36, label = Label), inherit.aes = FALSE,
            size = 2.45, color = "#1E293B", fontface = "bold", lineheight = 1.05) +
  scale_fill_manual(values = c("Early-onset (<50)" = "#C4615A", "Late-onset (>=50)" = "#384D7A"), name = NULL) +
  scale_y_continuous(breaks = seq(0, 0.35, by = 0.10),
                     labels = scales::percent_format(accuracy = 1)) +
  coord_cartesian(ylim = c(0, 0.42)) +
  labs(x = NULL, y = "M1 at diagnosis",
       title = "M1 prevalence by age group",
       subtitle = "TCGA adjusted vs ICGC unadjusted (no organ-site labels)") +
  pub_theme(width_mm = 180) +
  theme(legend.position = "bottom", legend.margin = margin(t = 1, unit = "mm"))

# Panel B: Corrected TCGA transcriptional program scores (4-level Stage adjusted)
score_order <- c("Mesenchymal", "Proliferation", "Epithelial", "Wnt", "Immune")
tcga_sc[, Score := factor(Score, levels = rev(score_order))]

psb <- ggplot(tcga_sc, aes(y = Score, x = Std_Difference)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "#64748B", linewidth = 0.42) +
  geom_errorbar(aes(xmin = Std_Lower, xmax = Std_Upper), width = 0.22, linewidth = 0.55, color = "#384D7A") +
  geom_point(size = 2.4, shape = 16, color = "#384D7A") +
  geom_text(aes(x = 0.44, label = sprintf("%.2f (FDR %.2f)", Std_Difference, P_FDR)),
            hjust = 0, size = 2.45, color = "#1E293B") +
  scale_x_continuous(breaks = c(-0.4, -0.2, 0, 0.2, 0.4)) +
  coord_cartesian(xlim = c(-0.45, 1.15)) +
  labs(x = "Standardized difference (early vs late)", y = NULL,
       title = "TCGA transcriptional programs (N = 593)",
       subtitle = "Adjusted for AJCC stage I-IV, site, sex; all FDR >= 0.868") +
  pub_theme(width_mm = 180)

# Panel C: ICGC 7 driver mutations (unadjusted Fisher OR + BH-FDR across 7 genes)
drv <- icgc[grepl(" mutation, n", Analysis)]
drv[, Gene := sub(" mutation, n.*", "", Analysis)]
drv[, Sig := ifelse(P_FDR_7genes < 0.05, "FDR < 0.05", "FDR >= 0.05")]
drv[, Gene := factor(Gene, levels = drv[order(Effect), Gene])]
drv[, Ann := sprintf("%.2f (%.2f-%.2f), FDR=%.3f", Effect, Lower, Upper, P_FDR_7genes)]

psc <- ggplot(drv, aes(y = Gene, x = Effect, color = Sig, shape = Sig)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "#64748B", linewidth = 0.42) +
  geom_errorbar(aes(xmin = Lower, xmax = Upper), width = 0.22, linewidth = 0.55) +
  geom_point(size = 2.5) +
  geom_text(aes(x = 14.5, label = Ann), hjust = 0, size = 2.45, color = "#1E293B", show.legend = FALSE) +
  scale_color_manual(values = c("FDR < 0.05" = "#C4615A", "FDR >= 0.05" = "#384D7A"), name = NULL) +
  scale_shape_manual(values = c("FDR < 0.05" = 18, "FDR >= 0.05" = 16), name = NULL) +
  scale_x_log10(breaks = c(0.3, 0.5, 1, 2, 4, 8)) +
  coord_cartesian(xlim = c(0.25, 130)) +
  labs(x = "Unadjusted Fisher odds ratio (log scale)", y = NULL,
       title = "ICGC-COCA-CN somatic driver mutations (N = 321)",
       subtitle = "Exploratory age-stratified comparisons (83 early-onset vs 238 late-onset)") +
  pub_theme(width_mm = 180) +
  theme(legend.position = "bottom", legend.margin = margin(t = 1, unit = "mm"))

figS5 <- compose_panels(psa, psb, psc, design = "AB\nCC",
                    widths = c(1, 1), heights = c(1.0, 1.05),
                    width_mm = 180, height_mm = 175)
dir.create("figures/submission", showWarnings = FALSE, recursive = TRUE)
save_figure(figS5, "figures/figS5_r2_molecular.png", width_mm = 180, height_mm = 175)
ggsave("figures/submission/figS5_r2_molecular.pdf", figS5, width = 180, height = 175, units = "mm", device = grDevices::cairo_pdf)
cat("Supplemental Fig. 5 saved successfully.\n")
