# ==============================================================================
# Script: r2_fig1_cohort_balance.R
# Submission Figure 1 (Round 2 revision - polished layout)
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
})

source("scripts/plot_theme.R")

att <- fread("results/r2_tableS1_attrition.csv")
cnt <- fread("results/r2_cohort_counts.csv")
bal <- fread("results/r2_tableS4_iptw_balance_base.csv")

n_raw_rec  <- att$Records[1]; n_raw_pat  <- att$Patients[1]
n_fp       <- att$Records[2]; ex_fp  <- att$Excluded_Records[2]
n_adeno    <- att$Records[3]; ex_ad  <- att$Excluded_Records[3]
n_adult    <- att$Records[4]; ex_age <- att$Excluded_Records[4]
n_nodco    <- att$Records[5]; ex_dco <- att$Excluded_Records[5]
n_inv      <- att$Records[6]; ex_s0  <- att$Excluded_Records[6]
n_surv     <- att$Records[7]; ex_z0  <- att$Excluded_Records[7]
n_iii      <- att$Records[8]
n_iv       <- att$Records[9]
n_unk      <- att$Records[10]
n_mod      <- att$Records[11]
n_iii_eo   <- cnt[Set == "Primary non-metastatic survival cohort (>0 mo)" & Group == "EOCRC", N]
n_iii_lo   <- cnt[Set == "Primary non-metastatic survival cohort (>0 mo)" & Group == "LOCRC", N]
n_mod_eo   <- cnt[Set == "Modern metastasis cohort 2010-2022 (diagnosis-eligible)" & Group == "EOCRC", N]
n_mod_lo   <- cnt[Set == "Modern metastasis cohort 2010-2022 (diagnosis-eligible)" & Group == "LOCRC", N]

fmt <- function(x) format(as.integer(x), big.mark = ",", trim = TRUE)

# ------------------------------------------------------------------------------
# Panel A: Cohort flow diagram (clean non-overlapping boxes & arrows)
# ------------------------------------------------------------------------------
main_boxes <- data.frame(
  x = 0.27,
  y = c(9.35, 7.95, 6.55, 5.15, 3.70, 2.25, 0.72),
  w = 0.50,
  h = c(0.86, 0.72, 0.72, 0.72, 0.84, 0.72, 1.15),
  label = c(
    paste0("SEER 22 CRC (2000-2022, 8 sites)\n", fmt(n_raw_rec), " records (", fmt(n_raw_pat), " pts)"),
    paste0("First primary malignancy\nN = ", fmt(n_fp)),
    paste0("Adult adenocarcinoma (>=18 y)\nN = ", fmt(n_adult)),
    paste0("Exclude DCO/Autopsy\nN = ", fmt(n_nodco)),
    paste0("Diagnosis-eligible invasive\nN = ", fmt(n_inv)),
    paste0("Survival follow-up > 0 mo\nN = ", fmt(n_surv)),
    paste0("Primary non-metastatic*\nN = ", fmt(n_iii),
           "\n<50 y: ", fmt(n_iii_eo), "\n>=50 y: ", fmt(n_iii_lo))
  ),
  fill = c("#F7F9FC", "#FFFFFF", "#FFFFFF", "#FFFFFF", "#EDF4F7", "#FFFFFF", "#EBF0F7"),
  stringsAsFactors = FALSE
)

excl_boxes <- data.frame(
  x = 0.79,
  y = c(8.65, 7.25, 5.85, 4.42, 2.98),
  w = 0.39,
  h = c(0.68, 0.78, 0.64, 0.68, 0.78),
  label = c(
    paste0("Prior/non-first cancer\nn = ", fmt(ex_fp), " records"),
    paste0("Non-adeno (", fmt(ex_ad), ")\nor age < 18 y (", fmt(ex_age), ")"),
    paste0("DCO / Autopsy only\nn = ", fmt(ex_dco)),
    paste0("Stage 0 (Tis) lesions\nn = ", fmt(ex_s0)),
    paste0("Valid 0-mo follow-up\nn = ", fmt(ex_z0), " (sens.)")
  ),
  stringsAsFactors = FALSE
)

branch_box <- data.frame(
  x = 0.79, y = 0.92, w = 0.39, h = 1.50,
  label = paste0("2010-2022 Metastasis\n(diagnosis-eligible,\nincl. 0-mo FU)\nN = ",
                 fmt(n_mod), "\n<50 y: ", fmt(n_mod_eo), "\n>=50 y: ", fmt(n_mod_lo)),
  stringsAsFactors = FALSE
)

p1a <- ggplot() +
  geom_rect(data = main_boxes,
            aes(xmin = x - w/2, xmax = x + w/2, ymin = y - h/2, ymax = y + h/2),
            fill = main_boxes$fill, color = "#384D7A", linewidth = 0.48) +
  geom_text(data = main_boxes, aes(x = x, y = y, label = label),
            size = 2.18, lineheight = 1.05, color = "#1E293B") +
  geom_rect(data = excl_boxes,
            aes(xmin = x - w/2, xmax = x + w/2, ymin = y - h/2, ymax = y + h/2),
            fill = "#FDF5F4", color = "#C4615A", linewidth = 0.44) +
  geom_text(data = excl_boxes, aes(x = x, y = y, label = label),
            size = 2.10, lineheight = 1.04, color = "#7F1D1D") +
  geom_rect(data = branch_box,
            aes(xmin = x - w/2, xmax = x + w/2, ymin = y - h/2, ymax = y + h/2),
            fill = "#F0F9F7", color = "#2E7D6F", linewidth = 0.48) +
  geom_text(data = branch_box, aes(x = x, y = y, label = label),
            size = 2.10, lineheight = 1.05, color = "#134E4A") +
  annotate("segment",
           x = 0.27, xend = 0.27,
           y    = main_boxes$y[1:6] - main_boxes$h[1:6]/2,
           yend = main_boxes$y[2:7] + main_boxes$h[2:7]/2,
           color = "#384D7A", linewidth = 0.46,
           arrow = arrow(length = unit(1.4, "mm"), type = "closed")) +
  annotate("segment",
           x = 0.27, xend = excl_boxes$x - excl_boxes$w/2,
           y = excl_boxes$y, yend = excl_boxes$y,
           color = "#C4615A", linewidth = 0.44,
           arrow = arrow(length = unit(1.3, "mm"), type = "closed")) +
  # Clean branch channel at x = 0.555 from Diagnosis-eligible invasive (y=3.70) to Metastasis box (y=0.92)
  annotate("segment", x = 0.52, xend = 0.555, y = 3.70, yend = 3.70, color = "#2E7D6F", linewidth = 0.46) +
  annotate("segment", x = 0.555, xend = 0.555, y = 3.70, yend = 0.92, color = "#2E7D6F", linewidth = 0.46) +
  annotate("segment", x = 0.555, xend = branch_box$x - branch_box$w/2, y = 0.92, yend = 0.92,
           color = "#2E7D6F", linewidth = 0.46,
           arrow = arrow(length = unit(1.4, "mm"), type = "closed")) +
  annotate("text", x = 0.02, y = -0.35,
           label = paste0("*2004-2022 AJCC/EOD I-III & 2000-2003 Loc/Reg.\n",
                          "Secondary (>0 mo): Stage IV ", fmt(n_iv), "; unknown ", fmt(n_unk), "."),
           hjust = 0, vjust = 0.5, size = 2.05, color = "#475569", lineheight = 1.06) +
  coord_cartesian(xlim = c(0, 1.00), ylim = c(-0.72, 9.95), expand = FALSE, clip = "off") +
  labs(title = "Cohort selection flow diagram") +
  theme_void(base_family = "sans") +
  theme(
    plot.title = element_text(size = 8.5, face = "bold", color = "#1E293B", hjust = 0, margin = margin(b = 3)),
    plot.margin = margin(t = 2, r = 3, b = 2, l = 2, "mm")
  )

# ------------------------------------------------------------------------------
# Panel B: Love plot of TRUE standardized mean differences
# ------------------------------------------------------------------------------
nice_map <- c(
  "Sex_Male" = "Male sex",
  "Race_Non-Hispanic White" = "Non-Hispanic White",
  "Race_Non-Hispanic Black" = "Non-Hispanic Black",
  "Race_Hispanic" = "Hispanic",
  "Race_Asian/PI" = "Asian / Pacific Islander",
  "Race_Other/Unknown" = "Other / unknown race",
  "Year_Group_2000-2005" = "Diagnosed 2000-2005",
  "Year_Group_2006-2010" = "Diagnosed 2006-2010",
  "Year_Group_2011-2015" = "Diagnosed 2011-2015",
  "Year_Group_2016-2022" = "Diagnosed 2016-2022",
  "Subsite_Right colon" = "Right colon",
  "Subsite_Left colon" = "Left colon",
  "Subsite_Rectum" = "Rectum",
  "Histology_Mucinous/Signet ring" = "Mucinous / signet-ring",
  "Grade_Well/Moderate" = "Well / moderate grade",
  "Grade_Poor/Undifferentiated" = "Poor / undiff. grade",
  "Grade_Unknown" = "Unknown grade",
  "Stage_Stage I" = "AJCC Stage I (2004-2022)",
  "Stage_Stage II" = "AJCC Stage II (2004-2022)",
  "Stage_Stage III" = "AJCC Stage III (2004-2022)",
  "Stage_Localized (2000-2003)" = "Localized (2000-2003)",
  "Stage_Regional (2000-2003)" = "Regional (2000-2003)"
)

bal[, Label := ifelse(Variable %in% names(nice_map), nice_map[Variable], Variable)]
bal[, Abs_Un := abs(SMD.Un)]
bal[, Abs_Adj := abs(SMD.Adj)]
max_smd_adj <- max(bal$Abs_Adj, na.rm = TRUE)

ord_lvls <- bal[order(Abs_Un), Label]
bal_long <- rbind(
  bal[, .(Label, Abs_SMD = Abs_Un,  Status = "Unadjusted")],
  bal[, .(Label, Abs_SMD = Abs_Adj, Status = "Baseline IPTW")]
)
bal_long[, Label := factor(Label, levels = ord_lvls)]
bal_long[, Status := factor(Status, levels = c("Unadjusted", "Baseline IPTW"))]

p1b <- ggplot(bal_long, aes(x = Abs_SMD, y = Label, color = Status, shape = Status)) +
  geom_vline(xintercept = 0.05, linetype = "dashed", color = "#C4615A", linewidth = 0.45) +
  geom_vline(xintercept = 0.10, linetype = "dotted", color = "#94A3B8", linewidth = 0.40) +
  geom_point(size = 2.05, alpha = 0.92, position = position_dodge(width = 0.25)) +
  annotate("text", x = 0.06, y = 2.4,
           label = sprintf("Threshold 0.05\nMax post-IPTW\n|SMD| = %.4f", max_smd_adj),
           hjust = 0, vjust = 0.5, size = 2.45, color = "#475569", lineheight = 1.08) +
  scale_color_manual(values = c("Unadjusted" = "#C4615A", "Baseline IPTW" = "#384D7A"), name = NULL) +
  scale_shape_manual(values = c("Unadjusted" = 16, "Baseline IPTW" = 17), name = NULL) +
  scale_x_continuous(limits = c(0, 0.34), breaks = seq(0, 0.30, by = 0.05), expand = c(0.01, 0)) +
  labs(x = "Absolute standardized mean difference (true SMD)", y = NULL,
       title = "Baseline covariate balance",
       subtitle = "7 diagnostic covariates (22 levels)") +
  pub_theme(width_mm = 180) +
  theme(
    legend.position = "bottom",
    legend.margin = margin(t = 1, unit = "mm"),
    axis.text.y = element_text(size = 6.8),
    plot.margin = margin(t = 2, r = 5, b = 2, l = 2, "mm")
  )

fig1 <- compose_panels(p1a, p1b, design = "AB", widths = c(1.22, 1.0),
                   width_mm = 180, height_mm = 160)
dir.create("figures/submission", showWarnings = FALSE, recursive = TRUE)
save_figure(fig1, "figures/fig1_r2_cohort_balance.png", width_mm = 180, height_mm = 160)
ggsave("figures/submission/fig1_r2_cohort_balance.pdf", fig1, width = 180, height = 160, units = "mm", device = grDevices::cairo_pdf)
cat("Fig. 1 polished and saved successfully.\n")
