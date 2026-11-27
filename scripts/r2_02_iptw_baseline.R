# ==============================================================================
# Script: r2_02_iptw_baseline.R
# Purpose: Round 2 revision - Baseline-only stabilized ATE IPTW (primary) vs
#          treatment-adjusted IPTW (secondary comparison), with true SMDs
#          (cobalt binary = "std"), weight distributions, and ESS by age group.
# Addresses: E2, R1.2a, R1.2b, R1.8, R2.3
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(cobalt)
})

set.seed(20261126)

base_covars <- c("Sex", "Race", "Year_Group", "Subsite", "Histology", "Grade", "Stage")
trt_covars  <- c(base_covars, "Surgery", "Chemo", "Radiation", "LN_Examined")

calc_weight_stats <- function(dt, w_col, cohort_lbl, model_lbl) {
  out <- list()
  for (grp in c("Early-Onset (<50)", "Late-Onset (>=50)")) {
    w <- dt[Age_Group == grp][[w_col]]
    ess <- (sum(w)^2) / sum(w^2)
    qs <- quantile(w, probs = c(0, 0.01, 0.05, 0.25, 0.50, 0.75, 0.95, 0.99, 1.0), na.rm = TRUE)
    out[[grp]] <- data.table(
      Cohort = cohort_lbl,
      Model = model_lbl,
      Age_Group = grp,
      N = length(w),
      ESS = round(ess, 1),
      ESS_Pct = round(ess / length(w) * 100, 2),
      Mean = round(mean(w), 4),
      SD = round(sd(w), 4),
      Min = round(qs[1], 4),
      P01 = round(qs[2], 4),
      P05 = round(qs[3], 4),
      P25 = round(qs[4], 4),
      Median = round(qs[5], 4),
      P75 = round(qs[6], 4),
      P95 = round(qs[7], 4),
      P99 = round(qs[8], 4),
      Max = round(qs[9], 4)
    )
  }
  rbindlist(out)
}

fit_ate_iptw <- function(dt, covars, w_name, ps_name, label, bal_file = NULL) {
  dt <- copy(dt)
  for (v in covars) {
    if (is.factor(dt[[v]])) dt[, (v) := droplevels(get(v))]
  }
  fml <- as.formula(paste("EOCRC ~", paste(covars, collapse = " + ")))
  ps_fit <- glm(fml, data = dt, family = binomial(link = "logit"))
  if (any(is.na(coef(ps_fit)))) {
    warning("Collinear terms in PS model for ", label, ": ",
            paste(names(coef(ps_fit))[is.na(coef(ps_fit))], collapse = ", "))
  }
  ps <- predict(ps_fit, type = "response")
  p_eo <- mean(dt$EOCRC == 1)
  w <- ifelse(dt$EOCRC == 1, p_eo / ps, (1 - p_eo) / (1 - ps))
  wb <- quantile(w, probs = c(0.01, 0.99), na.rm = TRUE)
  w_trim <- pmin(pmax(w, wb[1]), wb[2])

  dt[, (ps_name) := ps]
  dt[, (w_name) := w]
  dt[, (paste0(w_name, "_trim")) := w_trim]

  # TRUE standardized mean differences (binary = "std", continuous = "std") per R1.8
  bal_std <- bal.tab(x = ps_fit, weights = w, un = TRUE, method = "weighting",
                     binary = "std", continuous = "std", s.d.denom = "pooled",
                     thresholds = c(m = 0.05))
  bal_raw <- bal.tab(x = ps_fit, weights = w, un = TRUE, method = "weighting",
                     binary = "raw", continuous = "std")

  bal_df <- as.data.table(bal_std$Balance, keep.rownames = "Variable")
  raw_df <- as.data.table(bal_raw$Balance, keep.rownames = "Variable")
  bal_df[, `:=`(
    RawDiff.Un  = raw_df$Diff.Un,
    RawDiff.Adj = raw_df$Diff.Adj
  )]
  setnames(bal_df, c("Diff.Un", "Diff.Adj"), c("SMD.Un", "SMD.Adj"))

  if (!is.null(bal_file)) fwrite(bal_df, bal_file)

  cat(sprintf("[%s] N=%d | Max |SMD| unadj=%.4f -> adj=%.4f | Max |RawDiff| adj=%.4f\n",
              label, nrow(dt),
              max(abs(bal_df$SMD.Un), na.rm = TRUE),
              max(abs(bal_df$SMD.Adj), na.rm = TRUE),
              max(abs(bal_df$RawDiff.Adj), na.rm = TRUE)))

  list(dt = dt, bal = bal_df, ps_fit = ps_fit)
}

make_baseline_table <- function(dt, covars, w_base_col, w_trt_col, file) {
  rows <- list()
  # Continuous Age row
  rows[[1]] <- data.table(
    Variable = "Age at diagnosis (years), mean (SD)",
    Category = "Continuous",
    Unweighted_EOCRC = sprintf("%.1f (%.1f)", mean(dt$Age_Num[dt$EOCRC == 1]), sd(dt$Age_Num[dt$EOCRC == 1])),
    Unweighted_LOCRC = sprintf("%.1f (%.1f)", mean(dt$Age_Num[dt$EOCRC == 0]), sd(dt$Age_Num[dt$EOCRC == 0])),
    BaseIPTW_EOCRC = "-", BaseIPTW_LOCRC = "-",
    TrtIPTW_EOCRC = "-", TrtIPTW_LOCRC = "-"
  )
  for (v in covars) {
    lvls <- if (is.factor(dt[[v]])) levels(dt[[v]]) else sort(unique(dt[[v]]))
    for (lv in lvls) {
      n_eo <- sum(dt$EOCRC == 1 & dt[[v]] == lv)
      p_eo <- n_eo / sum(dt$EOCRC == 1) * 100
      n_lo <- sum(dt$EOCRC == 0 & dt[[v]] == lv)
      p_lo <- n_lo / sum(dt$EOCRC == 0) * 100
      wb_eo <- sum(dt[[w_base_col]][dt$EOCRC == 1 & dt[[v]] == lv]) / sum(dt[[w_base_col]][dt$EOCRC == 1]) * 100
      wb_lo <- sum(dt[[w_base_col]][dt$EOCRC == 0 & dt[[v]] == lv]) / sum(dt[[w_base_col]][dt$EOCRC == 0]) * 100
      wt_eo <- sum(dt[[w_trt_col]][dt$EOCRC == 1 & dt[[v]] == lv]) / sum(dt[[w_trt_col]][dt$EOCRC == 1]) * 100
      wt_lo <- sum(dt[[w_trt_col]][dt$EOCRC == 0 & dt[[v]] == lv]) / sum(dt[[w_trt_col]][dt$EOCRC == 0]) * 100
      rows[[length(rows) + 1]] <- data.table(
        Variable = v, Category = as.character(lv),
        Unweighted_EOCRC = sprintf("%d (%.1f%%)", n_eo, p_eo),
        Unweighted_LOCRC = sprintf("%d (%.1f%%)", n_lo, p_lo),
        BaseIPTW_EOCRC = sprintf("%.1f%%", wb_eo),
        BaseIPTW_LOCRC = sprintf("%.1f%%", wb_lo),
        TrtIPTW_EOCRC  = sprintf("%.1f%%", wt_eo),
        TrtIPTW_LOCRC  = sprintf("%.1f%%", wt_lo)
      )
    }
  }
  tab <- rbindlist(rows)
  fwrite(tab, file)
  tab
}

# ------------------------------------------------------------------------------
# 1. Primary Non-Metastatic Cohort (Stage I-III / 2000-2003 Loc-Reg)
# ------------------------------------------------------------------------------
dt_iii <- readRDS("data/r2_cohort_iii.rds")

res_iii_base <- fit_ate_iptw(dt_iii, base_covars, "iptw_base", "ps_base",
                             "Primary Stage I-III (Baseline 7-covar ATE IPTW)",
                             "results/r2_tableS4_iptw_balance_base.csv")
dt_iii_w <- res_iii_base$dt

res_iii_trt <- fit_ate_iptw(dt_iii_w, trt_covars, "iptw_trt", "ps_trt",
                            "Secondary Stage I-III (Treatment-adjusted 11-covar ATE IPTW)",
                            "results/r2_tableS4b_iptw_balance_trt.csv")
dt_iii_w <- res_iii_trt$dt
saveRDS(dt_iii_w, "data/r2_cohort_iii_weighted.rds")

make_baseline_table(dt_iii_w, trt_covars, "iptw_base", "iptw_trt", "results/r2_tableS3_baseline.csv")

# ------------------------------------------------------------------------------
# 2. Sensitivity Cohorts (each independently re-weighted with baseline covariates)
# ------------------------------------------------------------------------------
# 2a. Strict 2004-2022 AJCC/EOD Stage I-III only
dt_2004 <- dt_iii[Year_DX >= 2004]
res_2004 <- fit_ate_iptw(dt_2004, base_covars, "iptw_base", "ps_base",
                         "Strict AJCC/EOD Stage I-III (2004-2022)",
                         "results/r2_tableS4c_iptw_balance_2004.csv")
saveRDS(res_2004$dt, "data/r2_cohort_iii_2004_weighted.rds")

# 2b. Including valid 0-month follow-up (0.5-month continuity correction)
dt_zero <- readRDS("data/r2_cohort_iii_with_zero.rds")
res_zero <- fit_ate_iptw(dt_zero, base_covars, "iptw_base", "ps_base",
                         "Stage I-III incl. valid 0-month follow-up")
saveRDS(res_zero$dt, "data/r2_cohort_iii_zero_weighted.rds")

# 2c. Known Stage I-IV only (excluding Unknown stage, reconciling R1.1b)
dt_known14 <- readRDS("data/r2_cohort_known14.rds")
res_known14 <- fit_ate_iptw(dt_known14, base_covars, "iptw_base", "ps_base",
                            "Known Stage I-IV (excl. unknown stage)",
                            "results/r2_tableS9_iptw_balance_known14.csv")
saveRDS(res_known14$dt, "data/r2_cohort_known14_weighted.rds")

# 2d. All adult survival cohort (including Unknown stage, reconciling R1.1b)
dt_all <- readRDS("data/r2_cohort_surv_all.rds")
res_all <- fit_ate_iptw(dt_all, base_covars, "iptw_base", "ps_base",
                        "All adult patients (incl. unknown stage)",
                        "results/r2_tableS9b_iptw_balance_all_adults.csv")
saveRDS(res_all$dt, "data/r2_cohort_all_weighted.rds")

# ------------------------------------------------------------------------------
# 3. Compile Weight Distribution & Effective Sample Size (ESS) Table (R1.2b)
# ------------------------------------------------------------------------------
ess_tab <- rbind(
  calc_weight_stats(dt_iii_w, "iptw_base", "Primary Stage I-III", "Baseline 7-covar ATE IPTW (Primary)"),
  calc_weight_stats(dt_iii_w, "iptw_base_trim", "Primary Stage I-III", "Baseline 7-covar ATE IPTW (1%-99% trimmed)"),
  calc_weight_stats(dt_iii_w, "iptw_trt", "Primary Stage I-III", "Treatment-adjusted 11-covar ATE IPTW (Secondary)"),
  calc_weight_stats(res_2004$dt, "iptw_base", "Strict AJCC/EOD I-III (2004-2022)", "Baseline 7-covar ATE IPTW"),
  calc_weight_stats(res_known14$dt, "iptw_base", "Known Stage I-IV (excl. unknown)", "Baseline 7-covar ATE IPTW"),
  calc_weight_stats(res_all$dt, "iptw_base", "All adult cohort (incl. unknown stage)", "Baseline 7-covar ATE IPTW")
)
fwrite(ess_tab, "results/r2_iptw_weights_ess.csv")
cat("\n=== Weight Distributions & ESS ===\n")
print(ess_tab[, .(Cohort, Model, Age_Group, N, ESS, ESS_Pct, Mean, Median, P95, P99, Max)])

cat("\nr2_02_iptw_baseline.R completed successfully.\n")
