# ==============================================================================
# Script: r2_build_tables.R
# Purpose: Round 2 revision - Generate all publication-ready three-line Word
#          tables (.docx) for Main Tables 1-2 and Supplemental Tables 1-11.
# Rules enforced (matching ManuscriptWrite check_tables):
#   - Strictly three horizontal rules (top, header bottom, table bottom); zero
#     vertical borders; stub column header present; consistent decimals; clear
#     footnotes explaining definitions, curve basis, and target estimands.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(flextable)
  library(officer)
})

dir.create("manuscript/tables", showWarnings = FALSE, recursive = TRUE)
dir.create("manuscript/supplementary", showWarnings = FALSE, recursive = TRUE)

save_three_line <- function(df, title_txt, footnote_txt, out_path, font_size = 8.5, landscape = FALSE) {
  df <- as.data.frame(df, stringsAsFactors = FALSE, check.names = FALSE)
  ft <- flextable(df)
  ft <- font(ft, fontname = "Arial", part = "all")
  ft <- fontsize(ft, size = font_size, part = "all")
  ft <- bold(ft, part = "header")
  ft <- border_remove(ft)
  b_thick <- fp_border(color = "black", width = 1.25)
  b_thin  <- fp_border(color = "black", width = 0.75)
  ft <- hline_top(ft, border = b_thick, part = "header")
  ft <- hline_bottom(ft, border = b_thin, part = "header")
  ft <- hline_bottom(ft, border = b_thick, part = "body")
  ft <- align(ft, j = 1, align = "left", part = "all")
  if (ncol(df) > 1) ft <- align(ft, j = 2:ncol(df), align = "center", part = "all")
  ft <- padding(ft, padding.top = 2.5, padding.bottom = 2.5, padding.left = 4, padding.right = 4, part = "all")
  ft <- autofit(ft)
  max_w <- if (landscape) 9.5 else 6.5
  ft <- fit_to_width(ft, max_width = max_w)

  doc <- read_docx()
  if (landscape) {
    doc <- body_set_default_section(doc, prop_section(page_size = page_size(orient = "landscape")))
  }
  doc <- body_add_par(doc, title_txt, style = "Normal")
  doc <- body_add_flextable(doc, ft)
  if (!is.null(footnote_txt) && nzchar(footnote_txt)) {
    doc <- body_add_par(doc, footnote_txt, style = "Normal")
  }
  print(doc, target = out_path)
  cat("Saved three-line table:", out_path, "\n")
}

# ==============================================================================
# MAIN TABLE 1: Survival models, dynamic HRs, and 5y/10y RMST (Stage I-III)
# ==============================================================================
t1_surv <- fread("results/r2_table1_survival_models.csv")
t1_rmst <- fread("results/r2_table_rmst.csv")

t1_a <- t1_surv[Spec == "Primary (baseline)" & !grepl("dynamic HR", Model),
                .(Analysis = Model, Endpoint, Estimate = HR_Str, `P value` = P_Str)]
t1_b <- t1_surv[Spec == "Primary (baseline)" & grepl("CSS dynamic HR", Model),
                .(Analysis = sub("CSS dynamic HR \\(Primary \\(baseline\\)\\): ", "Time-varying CSS HR: ", Model),
                  Endpoint, Estimate = HR_Str, `P value` = P_Str)]
t1_c <- t1_surv[Spec == "Secondary (treatment-adjusted)" & grepl("IPTW-weighted Cox", Model),
                .(Analysis = Model, Endpoint, Estimate = HR_Str, `P value` = P_Str)]
t1_d <- t1_rmst[Spec == "Primary (baseline IPTW)",
                .(Analysis = paste0(Horizon, " RMST difference (months, early minus late)"),
                  Endpoint, Estimate = Diff_Str,
                  `P value` = ifelse(P < 0.001, "<0.001", sprintf("%.3f", P)))]
t1_e <- t1_rmst[Spec == "Secondary (treatment-adjusted IPTW)",
                .(Analysis = paste0(Horizon, " RMST difference, treatment-adjusted secondary (months)"),
                  Endpoint, Estimate = Diff_Str,
                  `P value` = ifelse(P < 0.001, "<0.001", sprintf("%.3f", P)))]

tab1_df <- rbind(t1_a, t1_b, t1_c, t1_d, t1_e)
save_three_line(
  tab1_df,
  "Table 1. Survival outcomes in the primary non-metastatic cohort (Stage I-III / 2000-2003 Localized-Regional; N = 347,453): primary baseline-standardized models, secondary treatment-adjusted comparisons, interval-specific HRs, and 5- and 10-year RMST differences",
  "Abbreviations: CSS, cancer-specific survival; HR, hazard ratio; IPTW, inverse probability of treatment weighting; OS, overall survival; RMST, restricted mean survival time. Primary stabilized ATE IPTW standardized on 7 baseline diagnostic covariates (sex, race/ethnicity, diagnosis period, primary site, histology, grade, and harmonized stage). Secondary treatment-adjusted IPTW additionally included surgery, chemotherapy, radiotherapy, and examined lymph nodes. Cancer-specific RMST was derived from the cause-specific survival curve treating other-cause and unknown-cause deaths as censored.",
  "manuscript/tables/Table1.docx",
  font_size = 8.0
)

# ==============================================================================
# MAIN TABLE 2: Three-state competing risks, absolute differences, csHR, sdHR, E-values
# ==============================================================================
absd <- fread("results/r2_table2_cif_absdiff.csv")
fg_m <- fread("results/r2_fig5_finegray_forest.csv")
ev   <- fread("results/r2_evalues.csv")
gr   <- fread("results/r2_gray_unweighted.csv")

t2_cif <- absd[Spec == "Primary (baseline IPTW)", .(
  Metric = paste0(Horizon, " cumulative incidence: ", Endpoint),
  `Early-onset (<50 y)` = sprintf("%.2f%%", EOCRC_Pct),
  `Late-onset (>=50 y)` = sprintf("%.2f%%", LOCRC_Pct),
  `Contrast (95% CI)` = paste0(Diff_Str, " pp"),
  `P value` = ifelse(P < 0.001, "<0.001", sprintf("%.3f", P)),
  `E-value (CI)` = "-"
)]
t2_cif_sec <- absd[Spec == "Secondary (treatment-adjusted IPTW)" & Endpoint %in% c("CCSM", "OCM", "AllCause") & Time_Months == 60, .(
  Metric = paste0("5-year CIF (treatment-adjusted secondary): ", Endpoint),
  `Early-onset (<50 y)` = sprintf("%.2f%%", EOCRC_Pct),
  `Late-onset (>=50 y)` = sprintf("%.2f%%", LOCRC_Pct),
  `Contrast (95% CI)` = paste0(Diff_Str, " pp"),
  `P value` = ifelse(P < 0.001, "<0.001", sprintf("%.3f", P)),
  `E-value (CI)` = "-"
)]
m_ev <- merge(fg_m, ev[, .(Spec, Endpoint, Model, Evalue_Point, Evalue_CI)],
              by = c("Spec", "Endpoint", "Model"), sort = FALSE)
t2_hr <- m_ev[, .(
  Metric = paste0(ifelse(grepl("Primary", Spec), "Primary ", "Secondary (trt-adj) "), Model, ": ", Endpoint),
  `Early-onset (<50 y)` = "-",
  `Late-onset (>=50 y)` = "Ref (1.00)",
  `Contrast (95% CI)` = HR_Str,
  `P value` = P_Str,
  `E-value (CI)` = sprintf("%.2f (%.2f)", Evalue_Point, Evalue_CI)
)]
t2_gray <- gr[, .(
  Metric = paste0("Unweighted Gray's test: ", Endpoint),
  `Early-onset (<50 y)` = "-",
  `Late-onset (>=50 y)` = "-",
  `Contrast (95% CI)` = sprintf("chi-sq = %.2f", Chisq),
  `P value` = ifelse(P < 0.001, "<0.001", sprintf("%.3f", P)),
  `E-value (CI)` = "-"
)]

tab2_df <- rbind(t2_cif, t2_cif_sec, t2_hr, t2_gray)
save_three_line(
  tab2_df,
  "Table 2. Three-state competing-risk mortality decomposition in the primary non-metastatic cohort (N = 347,453): weighted 5- and 10-year cumulative incidences, absolute differences, cause-specific and Fine-Gray subdistribution HRs, E-values, and Gray's tests",
  "Abbreviations: CCSM, colorectal cancer-specific mortality; CIF, cumulative incidence function; OCM, other-cause mortality (SEER deaths attributable to causes other than index colorectal cancer, including other malignancies); pp, percentage points; UnkCOD, missing or unknown cause of death. Three-state CIFs (CCSM + OCM + UnkCOD) sum exactly to all-cause mortality (1 - OS) at all time points (maximum numerical discrepancy <1e-13 pp). Fine-Gray models were fitted on a stratified random subsample of 50,000 patients.",
  "manuscript/tables/Table2.docx",
  font_size = 7.8, landscape = TRUE
)

# ==============================================================================
# SUPPLEMENTAL TABLES 1 to 11
# ==============================================================================
# S1: Attrition + Zero-month breakdown
s1 <- fread("results/r2_tableS1_attrition.csv")
save_three_line(s1, "Supplemental Table 1. Cohort selection and attrition cascade from raw SEER 22 Research Plus (2000-2022, 8 anatomical subsites)",
                "DCO/Autopsy-only records (n = 280) and non-invasive AJCC/EOD Stage 0 (Tis) lesions (n = 13,069) were excluded prior to forming the diagnosis-eligible invasive cohort (N = 472,587). Valid 0-month follow-up records (n = 19,000) were retained in the 2010-2022 synchronous metastasis cohort (N = 259,516) and in the 0-month survival sensitivity analysis.",
                "manuscript/supplementary/tableS1_attrition.docx", font_size = 8.0, landscape = TRUE)

# S2: Missingness & unknown categories + follow-up support
s2 <- fread("results/r2_missingness.csv")
save_three_line(s2, "Supplemental Table 2. Extent of unknown or merged covariate categories, documented treatment, and missing cause of death in the primary non-metastatic cohort (N = 347,453)",
                "SEER chemotherapy and radiotherapy variables record documented treatment ('Yes') versus 'No/Unknown' and do not confirm absence of therapy.",
                "manuscript/supplementary/tableS2_missingness.docx", font_size = 8.2)

# S3: Baseline characteristics (Unweighted, Baseline IPTW, Secondary Treatment IPTW)
s3 <- fread("results/r2_tableS3_baseline.csv")
save_three_line(s3, "Supplemental Table 3. Baseline diagnostic and post-diagnosis treatment characteristics of the primary non-metastatic cohort (N = 347,453) before weighting, after primary baseline IPTW, and after secondary treatment-adjusted IPTW",
                "Values are n (%) for unweighted columns and weighted percentages for IPTW columns, unless otherwise specified.",
                "manuscript/supplementary/tableS3_baseline.docx", font_size = 7.8, landscape = TRUE)

# S4: True SMD balance (Primary baseline & Secondary treatment) + Weight distribution & ESS
s4_b <- fread("results/r2_tableS4_iptw_balance_base.csv")
s4_b[, Model := "Primary baseline (7 covariates)"]
s4_t <- fread("results/r2_tableS4b_iptw_balance_trt.csv")
s4_t[, Model := "Secondary treatment-adjusted (11 covariates)"]
s4_df <- rbind(s4_b, s4_t)[, .(Model, Variable,
                               `Unweighted SMD` = sprintf("%.4f", SMD.Un),
                               `Weighted SMD` = sprintf("%.4f", SMD.Adj),
                               `Unweighted Prop. Diff` = sprintf("%.4f", RawDiff.Un),
                               `Weighted Prop. Diff` = sprintf("%.4f", RawDiff.Adj),
                               Status = M.Threshold)]
save_three_line(s4_df, "Supplemental Table 4. Covariate balance before and after stabilized ATE IPTW in the primary non-metastatic cohort (true standardized mean differences via cobalt binary = 'std' and raw proportion differences)",
                "True standardized mean differences (SMDs) for binary indicators were computed with pooled standard deviation denominators (cobalt::bal.tab binary = 'std', s.d.denom = 'pooled'). Raw differences in proportions are shown alongside for transparency.",
                "manuscript/supplementary/tableS4_iptw_balance.docx", font_size = 7.5, landscape = TRUE)

# S5: Synchronous metastases (All diagnosed + Within M1 + Continuous age RCS + Zero-mo sensitivity)
m_all <- fread("results/r2_metastasis_all.csv")
m_m1  <- fread("results/r2_metastasis_within_m1.csv")
s5_df <- rbind(m_all, m_m1)[, .(Denominator, Endpoint,
                                `Early-onset (<50 y)` = EOCRC_Events,
                                `Late-onset (>=50 y)` = LOCRC_Events,
                                `Crude OR (95% CI)` = Crude_OR_Str,
                                `Adjusted OR (95% CI)` = Adjusted_OR_Str,
                                `Nominal P` = P_Str,
                                `BH-FDR` = P_FDR_Str)]
save_three_line(s5_df, "Supplemental Table 5. Synchronous organ-specific metastasis in early-onset versus late-onset colorectal cancer (2010-2022 diagnosis-eligible cohort, N = 259,516; and conditional on synchronous M1 disease, N = 53,350)",
                "Strict isolated liver or lung metastasis required the index site to be coded 'Yes' and all other three SEER-recorded organs explicitly coded 'No'. Logistic models adjusted for sex, race/ethnicity, diagnosis period, primary site, histology, grade, and baseline CEA. BH-FDR was applied across the 8 endpoints within each denominator.",
                "manuscript/supplementary/tableS5_metastasis.docx", font_size = 7.5, landscape = TRUE)

# S6: Subgroups with BH-FDR
s6 <- fread("results/r2_tableS6_subgroups.csv")
s6_df <- s6[, .(Outcome, Subgroup, Level, N = format(N, big.mark = ","), Events = format(Events, big.mark = ","),
                `Baseline IPTW HR (95% CI)` = HR_Str,
                `Interaction P` = ifelse(P_Interaction < 0.001, "<0.001", sprintf("%.3f", P_Interaction)),
                `Interaction FDR` = ifelse(P_Interaction_FDR < 0.001, "<0.001", sprintf("%.3f", P_Interaction_FDR)))]
save_three_line(s6_df, "Supplemental Table 6. Subgroup analyses and Benjamini-Hochberg FDR-adjusted interaction tests for overall and cancer-specific survival (primary baseline IPTW)",
                "Stage subgroups separate 2004-2022 strict AJCC/EOD Stage I-II and Stage III from 2000-2003 Summary-stage Localized and Regional strata.",
                "manuscript/supplementary/tableS6_subgroups.docx", font_size = 7.8, landscape = TRUE)

# S7: Comprehensive sensitivity analyses + 0-month first-year survival impact
s7 <- fread("results/r2_tableS7_sensitivity.csv")
s7_df <- s7[, .(Sensitivity, Outcome, N = format(N, big.mark = ","),
                Events = format(Events, big.mark = ","), `HR (95% CI)` = HR_Str, `P value` = P_Str)]
save_three_line(s7_df, "Supplemental Table 7. Comprehensive sensitivity analyses for overall and cancer-specific survival, including weight trimming, secondary treatment-adjusted IPTW, strict 2004-2022 AJCC/EOD staging, retaining valid 0-month follow-up, excluding unknown COD, known Stage I-IV, and all adult patients",
                "All sensitivity cohorts were independently weighted using baseline diagnostic covariates (except the secondary 11-covariate treatment-adjusted model).",
                "manuscript/supplementary/tableS7_sensitivity.docx", font_size = 7.8, landscape = TRUE)

# S8: Corrected exploratory molecular & genomic comparison (TCGA + ICGC)
tcga_m1 <- fread("results/r2_tcga_m1.csv")
tcga_sc <- fread("results/r2_tcga_scores.csv")
icgc_g  <- fread("results/r2_icgc_genomic.csv")
s8_a <- tcga_m1[, .(Cohort = "TCGA-COAD/READ", Analysis = "M1 vs M0 at diagnosis (adjusted for sex, site, T, N)",
                    `Early-onset (<50 y)` = sprintf("%d/%d (%.2f%%)", Early_M1, Early_Total, Early_Pct),
                    `Late-onset (>=50 y)` = sprintf("%d/%d (%.2f%%)", Late_M1, Late_Total, Late_Pct),
                    `Effect (95% CI)` = paste0("aOR ", OR_Str), `P value` = P_Str, `BH-FDR` = "-")]
s8_b <- tcga_sc[, .(Cohort = "TCGA-COAD/READ", Analysis = paste0("Transcriptional score: ", Score, " (adj. AJCC stage I-IV, site, sex)"),
                    `Early-onset (<50 y)` = sprintf("mean %.2f (n=%d)", Early_Mean, Early_N),
                    `Late-onset (>=50 y)` = sprintf("mean %.2f (n=%d)", Late_Mean, Late_N),
                    `Effect (95% CI)` = paste0("Std diff ", Std_Str), `P value` = P_Str, `BH-FDR` = FDR_Str)]
s8_c <- icgc_g[, .(Cohort = "ICGC-COCA-CN", Analysis = paste0(Analysis, " [", Test_Type, "]"),
                   `Early-onset (<50 y)` = ifelse(is.na(Early_Pct), sprintf("median %.0f (n=%d)", Early_Value, N_Early),
                                                  sprintf("%d/%d (%.2f%%)", as.integer(Early_Value), N_Early, Early_Pct)),
                   `Late-onset (>=50 y)` = ifelse(is.na(Late_Pct), sprintf("median %.0f (n=%d)", Late_Value, N_Late),
                                                  sprintf("%d/%d (%.2f%%)", as.integer(Late_Value), N_Late, Late_Pct)),
                   `Effect (95% CI)` = Effect_Str, `P value` = P_Str,
                   `BH-FDR` = ifelse(is.na(P_FDR_7genes), "-", sprintf("%.3f", P_FDR_7genes)))]
s8_df <- rbind(s8_a, s8_b, s8_c)
save_three_line(s8_df, "Supplemental Table 8. Corrected exploratory age-stratified molecular and genomic comparisons in TCGA-COAD/READ (N = 593 with expression and verified AJCC stage I-IV) and ICGC-COCA-CN (N = 410 with explicit M0/M1 status, 1 unknown; N = 321 with somatic mutation data)",
                "TCGA stage recoding was corrected to retain all four AJCC stages (Stage I n=103, Stage II n=227, Stage III n=177, Stage IV n=86 in the expression cohort). ICGC M1 versus M0 used explicit M1 and M0 definitions (excluding 1 donor with missing stage) with unadjusted Fisher exact ORs (sex-adjusted logistic sensitivity also shown). BH-FDR in ICGC was applied across the 7 pre-specified driver genes.",
                "manuscript/supplementary/tableS8_molecular.docx", font_size = 7.5, landscape = TRUE)

# S9: Weight distributions, ESS, and full-cohort balance
s9_ess <- fread("results/r2_iptw_weights_ess.csv")
save_three_line(s9_ess, "Supplemental Table 9. Stabilized ATE IPTW weight distributions and effective sample sizes (ESS) by age group across primary and sensitivity cohorts",
                "Effective sample size was calculated within each age group as ESS = (sum(w))^2 / sum(w^2). Target estimand for all models is the average treatment/age contrast standardized to the combined analytic population (ATE).",
                "manuscript/supplementary/tableS9_weights_ess.docx", font_size = 7.5, landscape = TRUE)

# S10: RMST (primary baseline, secondary treatment-adjusted, and unweighted covariate-adjusted)
s10_a <- fread("results/r2_table_rmst.csv")[, .(Model = Spec, Endpoint, Horizon, `Curve basis` = Curve_Basis,
                                                `Early-onset (mo)` = sprintf("%.2f", EOCRC_RMST),
                                                `Late-onset (mo)` = sprintf("%.2f", LOCRC_RMST),
                                                `Difference (95% CI, mo)` = Diff_Str,
                                                `P value` = ifelse(P < 0.001, "<0.001", sprintf("%.3f", P)))]
s10_b <- fread("results/r2_table_rmst_adjusted.csv")[, .(Model = Spec, Endpoint, Horizon,
                                                         `Curve basis` = ifelse(Endpoint == "OS", "Overall survival curve", "Cause-specific survival curve"),
                                                         `Early-onset (mo)` = "-", `Late-onset (mo)` = "-",
                                                         `Difference (95% CI, mo)` = sprintf("%.2f (%.2f-%.2f)", Adjusted_Difference, Adjusted_Lower, Adjusted_Upper),
                                                         `P value` = ifelse(Adjusted_P < 0.001, "<0.001", sprintf("%.3f", Adjusted_P)))]
save_three_line(rbind(s10_a, s10_b), "Supplemental Table 10. Restricted mean survival time (RMST) differences at 5 and 10 years under primary baseline IPTW, secondary treatment-adjusted IPTW, and unweighted baseline-covariate adjustment",
                "Cancer-specific RMST was explicitly derived from the cause-specific survival curve (treating other-cause and unknown-cause deaths as right-censored) rather than competing-risk expected years lost.",
                "manuscript/supplementary/tableS10_rmst.docx", font_size = 7.5, landscape = TRUE)

# S11 (NEW): Reproducibility audit - Stage mapping, zero-month breakdown & 1-year survival impact, CIF reconciliation, follow-up >10y support
rec  <- fread("results/r2_cif_reconciliation.csv")
z1y  <- fread("results/r2_zero_month_sensitivity.csv")
fu   <- fread("results/r2_followup_support.csv")
stgm <- fread("results/r2_stage_mapping_summary.csv")
save_three_line(rec[, .(Analysis, Cohort, `Month` = Time_Months,
                        `All-cause 1-OS (%)` = sprintf("%.2f", AllCause_1_minus_OS_Pct),
                        `CCSM CIF (%)` = sprintf("%.2f", CCSM_CIF_Pct),
                        `OCM CIF (%)` = sprintf("%.2f", OCM_CIF_Pct),
                        `Unknown COD CIF (%)` = sprintf("%.2f", UnkCOD_CIF_Pct),
                        `Sum of CIFs (%)` = sprintf("%.2f", Sum_CIF_Pct),
                        `Discrepancy (pp)` = sprintf("%.2e", Max_Discrepancy_pp))],
                "Supplemental Table 11. Exact reconciliation of competing-risk cumulative incidences with all-cause mortality (1 - OS) at 12, 36, 60, and 120 months",
                "Demonstrates exact additivity (discrepancy < 1e-13 percentage points) under both the primary 3-state model (CCSM + OCM + Unknown COD = 1 - OS) and the 2-state complete-COD sensitivity excluding missing/unknown cause of death.",
                "manuscript/supplementary/tableS11_cif_reconciliation.docx", font_size = 7.8, landscape = TRUE)

save_three_line(z1y,
                "Supplemental Table 12. Impact of retaining eligible 0-month survival records (with 0.5-month continuity correction) on first-year survival estimates and overall HRs",
                "Valid 0-month survival records (n = 8,980 in Stage I-III; 471 early-onset and 8,509 late-onset) exclude DCO/Autopsy cases and primarily represent deaths within the diagnosis month or diagnoses at the study cutoff.",
                "manuscript/supplementary/tableS12_zero_month_sensitivity.docx", font_size = 7.8, landscape = TRUE)

save_three_line(stgm,
                "Supplemental Table 13. Harmonized SEER 22 staging source fields and stage counts across 2000-2022 prior to excluding non-invasive Stage 0 (Tis) lesions",
                "2004-2022 cases were staged strictly from period-appropriate AJCC 6th, AJCC 7th, 7th Edition Recode, and Derived EOD 2018 fields without overwriting AJCC II with Summary stage. 2000-2003 cases (lacking AJCC fields) were retained as explicit Summary-stage levels (Localized and Regional).",
                "manuscript/supplementary/tableS13_stage_mapping.docx", font_size = 8.0, landscape = TRUE)

cat("All 15 three-line Word tables built successfully.\n")
