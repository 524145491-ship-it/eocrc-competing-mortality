# ==============================================================================
# Script: r2_05_competing_subgroups_sens.R
# Purpose: Round 2 revision - Three-state competing-risk analysis (CCSM, OCM,
#          Unknown-COD) with exact all-cause mortality reconciliation,
#          cause-specific Cox, Fine-Gray subdistribution HRs, E-values,
#          subgroups with BH-FDR, and comprehensive sensitivity analyses.
# Addresses: E1, E2, R1.1b, R1.2a, R1.3a, R1.7, R2.2, R2.3
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(cmprsk)
  library(EValue)
})

set.seed(20261126)

df <- readRDS("data/r2_cohort_iii_weighted.rds")

base_covars <- c("Sex", "Race", "Year_Group", "Subsite", "Histology", "Grade", "Stage")
trt_covars  <- c(base_covars, "Surgery", "Chemo", "Radiation", "LN_Examined")
base_fml_str <- paste(base_covars, collapse = " + ")
trt_fml_str  <- paste(trt_covars,  collapse = " + ")

df[, cr3_f := factor(Comp_Risk_Status3, levels = c(0, 1, 2, 3),
                     labels = c("censor", "ccsm", "ocm", "unk"))]

extract_cox <- function(fit, term = "EOCRC") {
  s <- summary(fit)$coefficients
  est <- s[term, "coef"]
  se <- if ("robust se" %in% colnames(s)) s[term, "robust se"] else s[term, "se(coef)"]
  data.table(HR = exp(est), Lower = exp(est - 1.96 * se), Upper = exp(est + 1.96 * se),
             P = s[term, "Pr(>|z|)"])
}

# ------------------------------------------------------------------------------
# 1. Three-State Weighted CIFs & Exact All-Cause Reconciliation (R1.3a)
# ------------------------------------------------------------------------------
cat("=== 1. Three-State Weighted CIF & Reconciliation ===\n")
km_ms_base <- survfit(Surv(Survival_Months, cr3_f) ~ Age_Group, data = df, weights = iptw_base)
km_os_base <- survfit(Surv(Survival_Months, OS_Status) ~ Age_Group, data = df, weights = iptw_base)

times_grid <- seq(0, 180, by = 6)
sm_ms <- summary(km_ms_base, times = times_grid)

se_mat <- as.matrix(sm_ms$std.err)
col_ccsm <- which(colnames(sm_ms$pstate) == "ccsm")
col_ocm  <- which(colnames(sm_ms$pstate) == "ocm")
col_unk  <- which(colnames(sm_ms$pstate) == "unk")

cif_dt <- data.table(
  Cohort   = gsub("Age_Group=", "", as.character(sm_ms$strata)),
  Time     = sm_ms$time,
  CCSM     = sm_ms$pstate[, col_ccsm],
  CCSM_SE  = se_mat[, col_ccsm],
  OCM      = sm_ms$pstate[, col_ocm],
  OCM_SE   = se_mat[, col_ocm],
  UnkCOD   = sm_ms$pstate[, col_unk],
  UnkCOD_SE = se_mat[, col_unk]
)
cif_dt[, Sum_3State := CCSM + OCM + UnkCOD]
fwrite(cif_dt, "results/r2_fig5_cif_curves.csv")

# Exact reconciliation at 12, 36, 60, 120 months (Primary 3-state & Excluding Unknown-COD sensitivity)
reconcile_times <- c(12, 36, 60, 120)
sm_os_rec <- summary(km_os_base, times = reconcile_times)
sm_ms_rec <- summary(km_ms_base, times = reconcile_times)

rec_3state <- data.table(
  Analysis = "Primary 3-state competing risks (Baseline IPTW)",
  Cohort = gsub("Age_Group=", "", as.character(sm_os_rec$strata)),
  Time_Months = sm_os_rec$time,
  AllCause_1_minus_OS_Pct = (1 - sm_os_rec$surv) * 100,
  CCSM_CIF_Pct   = sm_ms_rec$pstate[, col_ccsm] * 100,
  OCM_CIF_Pct    = sm_ms_rec$pstate[, col_ocm]  * 100,
  UnkCOD_CIF_Pct = sm_ms_rec$pstate[, col_unk]  * 100,
  Sum_CIF_Pct    = (sm_ms_rec$pstate[, col_ccsm] + sm_ms_rec$pstate[, col_ocm] + sm_ms_rec$pstate[, col_unk]) * 100
)
rec_3state[, Max_Discrepancy_pp := AllCause_1_minus_OS_Pct - Sum_CIF_Pct]
stopifnot(max(abs(rec_3state$Max_Discrepancy_pp)) < 1e-10)

# Complete-COD sensitivity (excluding 2,643 unknown COD records)
df_known_cod <- df[Comp_Risk_Status3 != 3]
df_known_cod[, cr2_f := factor(Comp_Risk_Status3, levels = c(0, 1, 2), labels = c("censor", "ccsm", "ocm"))]
km_os_kc <- survfit(Surv(Survival_Months, OS_Status) ~ Age_Group, data = df_known_cod, weights = iptw_base)
km_ms_kc <- survfit(Surv(Survival_Months, cr2_f) ~ Age_Group, data = df_known_cod, weights = iptw_base)
sm_os_kc <- summary(km_os_kc, times = reconcile_times)
sm_ms_kc <- summary(km_ms_kc, times = reconcile_times)
c_cc <- which(colnames(sm_ms_kc$pstate) == "ccsm")
c_oc <- which(colnames(sm_ms_kc$pstate) == "ocm")

rec_kc <- data.table(
  Analysis = "Sensitivity: Excluding missing/unknown COD (2-state)",
  Cohort = gsub("Age_Group=", "", as.character(sm_os_kc$strata)),
  Time_Months = sm_os_kc$time,
  AllCause_1_minus_OS_Pct = (1 - sm_os_kc$surv) * 100,
  CCSM_CIF_Pct   = sm_ms_kc$pstate[, c_cc] * 100,
  OCM_CIF_Pct    = sm_ms_kc$pstate[, c_oc] * 100,
  UnkCOD_CIF_Pct = 0,
  Sum_CIF_Pct    = (sm_ms_kc$pstate[, c_cc] + sm_ms_kc$pstate[, c_oc]) * 100
)
rec_kc[, Max_Discrepancy_pp := AllCause_1_minus_OS_Pct - Sum_CIF_Pct]
stopifnot(max(abs(rec_kc$Max_Discrepancy_pp)) < 1e-10)

rec_all <- rbind(rec_3state, rec_kc)
fwrite(rec_all, "results/r2_cif_reconciliation.csv")
print(rec_all, digits = 4)

# Absolute differences at 5 and 10 years (Primary Baseline IPTW & Secondary Treatment IPTW)
calc_abs_diff <- function(sf_ms, sf_os, spec_lbl) {
  sm_m <- summary(sf_ms, times = c(60, 120))
  sm_o <- summary(sf_os, times = c(60, 120))
  se_m <- as.matrix(sm_m$std.err)
  c1 <- which(colnames(sm_m$pstate) == "ccsm")
  c2 <- which(colnames(sm_m$pstate) == "ocm")
  c3 <- which(colnames(sm_m$pstate) == "unk")
  dt_m <- data.table(
    Cohort = gsub("Age_Group=", "", as.character(sm_m$strata)),
    Time = sm_m$time,
    CCSM = sm_m$pstate[, c1], CCSM_SE = se_m[, c1],
    OCM = sm_m$pstate[, c2], OCM_SE = se_m[, c2],
    UnkCOD = sm_m$pstate[, c3], UnkCOD_SE = se_m[, c3],
    AllCause = 1 - sm_o$surv, AllCause_SE = sm_o$std.err
  )
  rows <- list()
  for (tt in c(60, 120)) {
    eo <- dt_m[Time == tt & Cohort == "Early-Onset (<50)"]
    lo <- dt_m[Time == tt & Cohort == "Late-Onset (>=50)"]
    for (ep in c("CCSM", "OCM", "UnkCOD", "AllCause")) {
      sec <- paste0(ep, "_SE")
      d <- eo[[ep]] - lo[[ep]]
      sd_d <- sqrt(eo[[sec]]^2 + lo[[sec]]^2)
      rows[[paste(tt, ep)]] <- data.table(
        Spec = spec_lbl, Time_Months = tt, Horizon = ifelse(tt == 60, "5-year", "10-year"),
        Endpoint = ep,
        EOCRC_Pct = eo[[ep]] * 100, EOCRC_SE_Pct = eo[[sec]] * 100,
        LOCRC_Pct = lo[[ep]] * 100, LOCRC_SE_Pct = lo[[sec]] * 100,
        Diff_pp = d * 100, Diff_Lower_pp = (d - 1.96 * sd_d) * 100, Diff_Upper_pp = (d + 1.96 * sd_d) * 100,
        P = 2 * pnorm(-abs(d / sd_d))
      )
    }
  }
  rbindlist(rows)
}

km_ms_trt <- survfit(Surv(Survival_Months, cr3_f) ~ Age_Group, data = df, weights = iptw_trt)
km_os_trt <- survfit(Surv(Survival_Months, OS_Status) ~ Age_Group, data = df, weights = iptw_trt)

abs_dt <- rbind(
  calc_abs_diff(km_ms_base, km_os_base, "Primary (baseline IPTW)"),
  calc_abs_diff(km_ms_trt,  km_os_trt,  "Secondary (treatment-adjusted IPTW)")
)
abs_dt[, Diff_Str := sprintf("%.2f (%.2f to %.2f)", Diff_pp, Diff_Lower_pp, Diff_Upper_pp)]
fwrite(abs_dt, "results/r2_table2_cif_absdiff.csv")
cat("\n=== 5-year and 10-year Absolute Risk Differences (pp) ===\n")
print(abs_dt[, .(Spec, Horizon, Endpoint, EOCRC_Pct, LOCRC_Pct, Diff_Str)], digits = 4)

# Unweighted Gray's test (3-state)
gray_fit <- cmprsk::cuminc(ftime = df$Survival_Months, fstatus = df$Comp_Risk_Status3, group = df$Age_Group)
gray_dt <- data.table(
  Endpoint = c("CCSM", "OCM", "UnkCOD"),
  Chisq = gray_fit$Tests[, "stat"],
  P = gray_fit$Tests[, "pv"]
)
fwrite(gray_dt, "results/r2_gray_unweighted.csv")

# ------------------------------------------------------------------------------
# 2. Cause-Specific Cox & Adjusted Fine-Gray Subdistribution Models
# ------------------------------------------------------------------------------
cat("\n=== 2. Cause-Specific Cox & Fine-Gray Subdistribution Models ===\n")
fit_cs_ccsm_b <- coxph(as.formula(paste("Surv(Survival_Months, Comp_Risk_Status3 == 1) ~ EOCRC +", base_fml_str)),
                       data = df, weights = iptw_base, robust = TRUE)
fit_cs_ocm_b  <- coxph(as.formula(paste("Surv(Survival_Months, Comp_Risk_Status3 == 2) ~ EOCRC +", base_fml_str)),
                       data = df, weights = iptw_base, robust = TRUE)
fit_cs_ccsm_t <- coxph(as.formula(paste("Surv(Survival_Months, Comp_Risk_Status3 == 1) ~ EOCRC +", trt_fml_str)),
                       data = df, weights = iptw_trt, robust = TRUE)
fit_cs_ocm_t  <- coxph(as.formula(paste("Surv(Survival_Months, Comp_Risk_Status3 == 2) ~ EOCRC +", trt_fml_str)),
                       data = df, weights = iptw_trt, robust = TRUE)

# Stratified 50,000 random subsample for adjusted Fine-Gray (preserving 3-state competing risks)
n_fg <- min(50000, as.numeric(nrow(df)))
df_fg <- df[, .SD[sample(.N, round(n_fg * as.numeric(.N) / as.numeric(nrow(df))))], by = Age_Group]
df_fg[, `:=`(w_b_copy = iptw_base, w_t_copy = iptw_trt)]

fit_fg <- function(dat, etype, cov_str, w_col, ep_lbl, spec_lbl) {
  fg <- finegray(Surv(Survival_Months, cr3_f) ~ ., data = dat, etype = etype)
  fit <- coxph(as.formula(paste("Surv(fgstart, fgstop, fgstatus) ~ EOCRC +", cov_str)),
               data = fg, weights = fg$fgwt * fg[[w_col]], cluster = Patient_ID, robust = TRUE)
  res <- extract_cox(fit)
  res[, `:=`(Spec = spec_lbl, Endpoint = ep_lbl, Model = "Fine-Gray subdistribution")]
  res
}

fg_ccsm_b <- fit_fg(df_fg, "ccsm", base_fml_str, "w_b_copy", "CCSM", "Primary (baseline IPTW)")
fg_ocm_b  <- fit_fg(df_fg, "ocm",  base_fml_str, "w_b_copy", "OCM",  "Primary (baseline IPTW)")
fg_ccsm_t <- fit_fg(df_fg, "ccsm", trt_fml_str,  "w_t_copy", "CCSM", "Secondary (treatment-adjusted IPTW)")
fg_ocm_t  <- fit_fg(df_fg, "ocm",  trt_fml_str,  "w_t_copy", "OCM",  "Secondary (treatment-adjusted IPTW)")

model_dt <- rbind(
  cbind(Spec = "Primary (baseline IPTW)", Endpoint = "CCSM", Model = "Cause-specific Cox", extract_cox(fit_cs_ccsm_b)),
  cbind(Spec = "Primary (baseline IPTW)", Endpoint = "OCM",  Model = "Cause-specific Cox", extract_cox(fit_cs_ocm_b)),
  fg_ccsm_b, fg_ocm_b,
  cbind(Spec = "Secondary (treatment-adjusted IPTW)", Endpoint = "CCSM", Model = "Cause-specific Cox", extract_cox(fit_cs_ccsm_t)),
  cbind(Spec = "Secondary (treatment-adjusted IPTW)", Endpoint = "OCM",  Model = "Cause-specific Cox", extract_cox(fit_cs_ocm_t)),
  fg_ccsm_t, fg_ocm_t
)
model_dt[, HR_Str := sprintf("%.2f (%.2f-%.2f)", HR, Lower, Upper)]
model_dt[, P_Str := ifelse(P < 0.001, "<0.001", sprintf("%.3f", P))]
fwrite(model_dt, "results/r2_fig5_finegray_forest.csv")
print(model_dt[, .(Spec, Endpoint, Model, HR_Str, P_Str)])

# E-values
ev_rows <- list()
for (i in seq_len(nrow(model_dt))) {
  r <- model_dt[i]
  ev <- evalues.HR(est = r$HR, lo = r$Lower, hi = r$Upper, rare = FALSE)
  ev_ci <- if (!is.na(ev["E-values", "lower"])) ev["E-values", "lower"] else ev["E-values", "upper"]
  ev_rows[[i]] <- data.table(
    Spec = r$Spec, Endpoint = r$Endpoint, Model = r$Model,
    HR = r$HR, Lower = r$Lower, Upper = r$Upper,
    Evalue_Point = round(ev["E-values", "point"], 2),
    Evalue_CI = round(ev_ci, 2)
  )
}
ev_dt <- rbindlist(ev_rows)
fwrite(ev_dt, "results/r2_evalues.csv")

# Cause-of-death composition across follow-up intervals (Primary baseline-weighted)
dec <- df[Comp_Risk_Status3 %in% c(1, 2, 3)]
dec[, Time_Bin := factor(fcase(
  Survival_Months <= 12,  "<=1y",
  Survival_Months <= 36,  "1-3y",
  Survival_Months <= 60,  "3-5y",
  Survival_Months <= 120, "5-10y",
  default = ">10y"
), levels = c("<=1y", "1-3y", "3-5y", "5-10y", ">10y"))]

comp_dt <- dec[, .(
  Total_Deaths = .N,
  CCSM_N = sum(Comp_Risk_Status3 == 1),
  OCM_N  = sum(Comp_Risk_Status3 == 2),
  UnkCOD_N = sum(Comp_Risk_Status3 == 3),
  CCSM_Prop   = sum(iptw_base * (Comp_Risk_Status3 == 1)) / sum(iptw_base),
  OCM_Prop    = sum(iptw_base * (Comp_Risk_Status3 == 2)) / sum(iptw_base),
  UnkCOD_Prop = sum(iptw_base * (Comp_Risk_Status3 == 3)) / sum(iptw_base)
), by = .(Age_Group, Time_Bin)][order(Age_Group, Time_Bin)]
fwrite(comp_dt, "results/r2_cause_composition.csv")
print(comp_dt)

# Combined Table 2 summary
table2_cr <- rbind(
  model_dt[, .(Spec, Endpoint, Metric = Model, Est = HR, Lower, Upper, Est_Str = HR_Str, P_Str)],
  abs_dt[, .(Spec, Endpoint = paste0(Endpoint, " (", Horizon, " CIF diff, pp)"),
             Metric = "Absolute CIF difference (pp)",
             Est = Diff_pp, Lower = Diff_Lower_pp, Upper = Diff_Upper_pp,
             Est_Str = Diff_Str, P_Str = ifelse(P < 0.001, "<0.001", sprintf("%.3f", P)))]
)
fwrite(table2_cr, "results/r2_table2_competing_risks.csv")

# ------------------------------------------------------------------------------
# 3. Subgroup Analyses & Interaction Tests with BH-FDR (Baseline IPTW)
# ------------------------------------------------------------------------------
cat("\n=== 3. Subgroup Analyses (Baseline IPTW) ===\n")
df[, Era := factor(ifelse(Year_DX <= 2009, "2000-2009", "2010-2022"), levels = c("2000-2009", "2010-2022"))]
df[, Stage_Sub := factor(fcase(
  Stage %in% c("Stage I", "Stage II"), "AJCC Stage I-II (2004-2022)",
  Stage == "Stage III",                "AJCC Stage III (2004-2022)",
  Stage == "Localized (2000-2003)",    "Localized (2000-2003)",
  Stage == "Regional (2000-2003)",     "Regional (2000-2003)"
), levels = c("AJCC Stage I-II (2004-2022)", "AJCC Stage III (2004-2022)",
              "Localized (2000-2003)", "Regional (2000-2003)"))]

sub_vars <- list(
  list(var = "Stage_Sub", label = "Stage"),
  list(var = "Sex",       label = "Sex"),
  list(var = "Histology", label = "Histology"),
  list(var = "Subsite",   label = "Primary site"),
  list(var = "Era",       label = "Diagnosis era")
)

sg_rows <- list()
for (ep in c("OS", "CSS")) {
  ev <- if (ep == "OS") "OS_Status" else "CSS_Status"
  for (sv in sub_vars) {
    v <- sv$var; lbl <- sv$label
    # Interaction test on weighted Cox with interaction term (Wald test on interaction coefs)
    f_int <- as.formula(paste0("Surv(Survival_Months, ", ev, ") ~ EOCRC * ", v))
    fit_int <- coxph(f_int, data = df, weights = iptw_base, robust = TRUE)
    b <- coef(fit_int); V <- vcov(fit_int)
    ix <- grep("^EOCRC:", names(b))
    W <- as.numeric(t(b[ix]) %*% solve(V[ix, ix, drop = FALSE]) %*% b[ix])
    p_int <- pchisq(W, df = length(ix), lower.tail = FALSE)

    for (lv in levels(df[[v]])) {
      sub_d <- df[get(v) == lv]
      fit_s <- coxph(as.formula(paste0("Surv(Survival_Months, ", ev, ") ~ EOCRC")),
                     data = sub_d, weights = sub_d$iptw_base, robust = TRUE)
      hr_s <- extract_cox(fit_s)
      sg_rows[[paste(ep, v, lv)]] <- data.table(
        Outcome = ep, Subgroup = lbl, Level = lv,
        N = nrow(sub_d), Events = sum(sub_d[[ev]] == 1),
        HR = hr_s$HR, Lower = hr_s$Lower, Upper = hr_s$Upper,
        HR_Str = sprintf("%.2f (%.2f-%.2f)", hr_s$HR, hr_s$Lower, hr_s$Upper),
        P_Subgroup = hr_s$P, P_Interaction = p_int
      )
    }
  }
}
sg_dt <- rbindlist(sg_rows)
# BH-FDR across the 5 subgroup interaction tests per outcome
int_p_tab <- unique(sg_dt[, .(Outcome, Subgroup, P_Interaction)])
int_p_tab[, P_Interaction_FDR := p.adjust(P_Interaction, method = "BH"), by = Outcome]
sg_dt <- merge(sg_dt, int_p_tab[, .(Outcome, Subgroup, P_Interaction_FDR)], by = c("Outcome", "Subgroup"), sort = FALSE)
fwrite(sg_dt, "results/r2_tableS6_subgroups.csv")
print(sg_dt[Outcome == "CSS", .(Subgroup, Level, N, HR_Str, P_Interaction, P_Interaction_FDR)], digits = 3)

# ------------------------------------------------------------------------------
# 4. Comprehensive Sensitivity Analyses Table (R1.1b, R1.1c, R1.2a, R1.3a, R2.2)
# ------------------------------------------------------------------------------
cat("\n=== 4. Comprehensive Sensitivity Analyses ===\n")
df_2004    <- readRDS("data/r2_cohort_iii_2004_weighted.rds")
df_zero    <- readRDS("data/r2_cohort_iii_zero_weighted.rds")
df_known14 <- readRDS("data/r2_cohort_known14_weighted.rds")
df_all_ad  <- readRDS("data/r2_cohort_all_weighted.rds")

fit_sens_pair <- function(dat, w_col, label, cohort_lbl) {
  out <- list()
  for (ep in c("OS", "CSS")) {
    ev <- if (ep == "OS") "OS_Status" else "CSS_Status"
    fit <- coxph(as.formula(paste0("Surv(Survival_Months, ", ev, ") ~ EOCRC")),
                 data = dat, weights = dat[[w_col]], robust = TRUE)
    hr <- extract_cox(fit)
    out[[ep]] <- data.table(
      Sensitivity = label, Cohort = cohort_lbl, Outcome = ep,
      N = nrow(dat), EOCRC_N = sum(dat$EOCRC == 1), LOCRC_N = sum(dat$EOCRC == 0),
      Events = sum(dat[[ev]] == 1),
      HR = hr$HR, Lower = hr$Lower, Upper = hr$Upper, P = hr$P,
      HR_Str = sprintf("%.2f (%.2f-%.2f)", hr$HR, hr$Lower, hr$Upper),
      P_Str = ifelse(hr$P < 0.001, "<0.001", sprintf("%.3f", hr$P))
    )
  }
  rbindlist(out)
}

sens_dt <- rbind(
  fit_sens_pair(df, "iptw_base", "Primary: Non-metastatic Stage I-III (baseline 7-covar IPTW)", "Stage I-III (2000-2022)"),
  fit_sens_pair(df, "iptw_base_trim", "Trimmed baseline weights (1st-99th percentile)", "Stage I-III (2000-2022)"),
  fit_sens_pair(df, "iptw_trt", "Secondary comparison: Treatment-adjusted IPTW (11 covariates)", "Stage I-III (2000-2022)"),
  fit_sens_pair(df_2004, "iptw_base", "Strict AJCC/EOD Stage I-III only (2004-2022, excl. 2000-2003)", "Stage I-III (2004-2022)"),
  fit_sens_pair(df_zero, "iptw_base", "Retaining valid 0-month follow-up (0.5-mo continuity correction)", "Stage I-III incl. 0-mo"),
  fit_sens_pair(df_known_cod, "iptw_base", "Excluding missing/unknown cause of death", "Stage I-III known COD"),
  fit_sens_pair(df[Histology == "Classic adenocarcinoma"], "iptw_base", "Classic adenocarcinoma only (excl. mucinous/signet-ring)", "Stage I-III classic adeno"),
  fit_sens_pair(df[Year_DX <= 2019], "iptw_base", "Pre-COVID era (2000-2019, excl. 2020-2022)", "Stage I-III (2000-2019)"),
  fit_sens_pair(df_known14, "iptw_base", "Known Stage I-IV cohort (excl. unknown stage)", "Known Stage I-IV"),
  fit_sens_pair(df_all_ad, "iptw_base", "All adult patients (incl. unknown stage)", "All adults (incl. unknown)")
)
fwrite(sens_dt, "results/r2_tableS7_sensitivity.csv")
print(sens_dt[, .(Sensitivity, Outcome, N, Events, HR_Str, P_Str)])

cat("\nr2_05_competing_subgroups_sens.R completed successfully.\n")
