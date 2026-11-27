# ==============================================================================
# Script: r2_04_survival_rmst_cond.R
# Purpose: Round 2 revision - Primary baseline-IPTW survival models (with
#          treatment-adjusted secondary comparison), follow-up & >10y support,
#          corrected continuous-age nonlinearity test (rms::rcs + explicit LRT),
#          cause-specific RMST, dynamic conditional survival, and 0-month
#          first-year survival sensitivity.
# Addresses: E2, R1.1c, R1.2a, R1.5a, R1.5b, R1.7, R1.9, R2.2
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(survival)
  library(rms)
  library(survRM2)
})

set.seed(20261126)

df <- readRDS("data/r2_cohort_iii_weighted.rds")

base_covars <- c("Sex", "Race", "Year_Group", "Subsite", "Histology", "Grade", "Stage")
trt_covars  <- c(base_covars, "Surgery", "Chemo", "Radiation", "LN_Examined")
base_fml_str <- paste(base_covars, collapse = " + ")
trt_fml_str  <- paste(trt_covars,  collapse = " + ")

extract_hr <- function(fit, term = "EOCRC") {
  s <- summary(fit)$coefficients
  est <- s[term, "coef"]
  se <- if ("robust se" %in% colnames(s)) s[term, "robust se"] else s[term, "se(coef)"]
  data.table(HR = exp(est), Lower = exp(est - 1.96 * se), Upper = exp(est + 1.96 * se),
             P = s[term, "Pr(>|z|)"])
}

# ------------------------------------------------------------------------------
# 1. Follow-up summary, cutoff, numbers at risk, and >10-year support (R1.7)
# ------------------------------------------------------------------------------
cat("=== 1. Follow-up & >10-Year Support ===\n")
# Reverse KM for median follow-up (as well as observed follow-up median/IQR)
rkm_eo <- survfit(Surv(Survival_Months, OS_Status == 0) ~ 1, data = df[EOCRC == 1])
rkm_lo <- survfit(Surv(Survival_Months, OS_Status == 0) ~ 1, data = df[EOCRC == 0])
rkm_all <- survfit(Surv(Survival_Months, OS_Status == 0) ~ 1, data = df)

get_med <- function(sf) {
  q <- quantile(sf, probs = c(0.25, 0.5, 0.75))$quantile
  list(med = unname(q[2]), q25 = unname(q[1]), q75 = unname(q[3]))
}
m_eo <- get_med(rkm_eo); m_lo <- get_med(rkm_lo); m_all <- get_med(rkm_all)

fu_tab <- rbind(
  df[, .(
    Group = as.character(Age_Group),
    Followup_Cutoff = "2022-12-31 (SEER Nov 2024 submission)",
    N = .N,
    Obs_Median_Months = median(Survival_Months),
    Obs_IQR_Lower = as.numeric(quantile(Survival_Months, 0.25)),
    Obs_IQR_Upper = as.numeric(quantile(Survival_Months, 0.75)),
    Max_Months = max(Survival_Months),
    AtRisk_0m = .N,
    AtRisk_24m = sum(Survival_Months >= 24),
    AtRisk_48m = sum(Survival_Months >= 48),
    AtRisk_60m = sum(Survival_Months >= 60),
    AtRisk_72m = sum(Survival_Months >= 72),
    AtRisk_96m = sum(Survival_Months >= 96),
    AtRisk_120m = sum(Survival_Months >= 120),
    AtRisk_gt120m = sum(Survival_Months > 120),
    OS_Deaths_Total = sum(OS_Status == 1),
    CSS_Deaths_Total = sum(CSS_Status == 1),
    OCM_Deaths_Total = sum(OCM_Status == 1),
    UnkCOD_Deaths_Total = sum(UnkCOD_Status == 1),
    OS_Deaths_gt120m = sum(Survival_Months > 120 & OS_Status == 1),
    CSS_Deaths_gt120m = sum(Survival_Months > 120 & CSS_Status == 1),
    OCM_Deaths_gt120m = sum(Survival_Months > 120 & OCM_Status == 1),
    UnkCOD_Deaths_gt120m = sum(Survival_Months > 120 & UnkCOD_Status == 1)
  ), by = Age_Group][, Age_Group := NULL],
  df[, .(
    Group = "Overall",
    Followup_Cutoff = "2022-12-31 (SEER Nov 2024 submission)",
    N = .N,
    Obs_Median_Months = median(Survival_Months),
    Obs_IQR_Lower = as.numeric(quantile(Survival_Months, 0.25)),
    Obs_IQR_Upper = as.numeric(quantile(Survival_Months, 0.75)),
    Max_Months = max(Survival_Months),
    AtRisk_0m = .N,
    AtRisk_24m = sum(Survival_Months >= 24),
    AtRisk_48m = sum(Survival_Months >= 48),
    AtRisk_60m = sum(Survival_Months >= 60),
    AtRisk_72m = sum(Survival_Months >= 72),
    AtRisk_96m = sum(Survival_Months >= 96),
    AtRisk_120m = sum(Survival_Months >= 120),
    AtRisk_gt120m = sum(Survival_Months > 120),
    OS_Deaths_Total = sum(OS_Status == 1),
    CSS_Deaths_Total = sum(CSS_Status == 1),
    OCM_Deaths_Total = sum(OCM_Status == 1),
    UnkCOD_Deaths_Total = sum(UnkCOD_Status == 1),
    OS_Deaths_gt120m = sum(Survival_Months > 120 & OS_Status == 1),
    CSS_Deaths_gt120m = sum(Survival_Months > 120 & CSS_Status == 1),
    OCM_Deaths_gt120m = sum(Survival_Months > 120 & OCM_Status == 1),
    UnkCOD_Deaths_gt120m = sum(Survival_Months > 120 & UnkCOD_Status == 1)
  )]
)
fu_tab[, `:=`(
  RevKM_Median_Months = fcase(Group == "Early-Onset (<50)", m_eo$med,
                              Group == "Late-Onset (>=50)", m_lo$med,
                              default = m_all$med),
  RevKM_IQR_Lower = fcase(Group == "Early-Onset (<50)", m_eo$q25,
                          Group == "Late-Onset (>=50)", m_lo$q25,
                          default = m_all$q25),
  RevKM_IQR_Upper = fcase(Group == "Early-Onset (<50)", m_eo$q75,
                          Group == "Late-Onset (>=50)", m_lo$q75,
                          default = m_all$q75)
)]
fwrite(fu_tab, "results/r2_followup_support.csv")
print(fu_tab[, .(Group, N, Obs_Median_Months, RevKM_Median_Months, AtRisk_120m, AtRisk_gt120m, OS_Deaths_gt120m, CSS_Deaths_gt120m, OCM_Deaths_gt120m)])

# ------------------------------------------------------------------------------
# 2. Primary (Baseline-standardized) & Secondary (Treatment-adjusted) Cox Models
# ------------------------------------------------------------------------------
cat("\n=== 2. Main Cox Models (Primary Baseline vs Secondary Treatment-Adjusted) ===\n")
fit_os_base_unw <- coxph(as.formula(paste("Surv(Survival_Months, OS_Status) ~ EOCRC +", base_fml_str)), data = df)
fit_os_base_w   <- coxph(Surv(Survival_Months, OS_Status) ~ EOCRC, data = df, weights = iptw_base, robust = TRUE)
fit_os_base_dr  <- coxph(as.formula(paste("Surv(Survival_Months, OS_Status) ~ EOCRC +", base_fml_str)),
                         data = df, weights = iptw_base, robust = TRUE)

fit_css_base_unw <- coxph(as.formula(paste("Surv(Survival_Months, CSS_Status) ~ EOCRC +", base_fml_str)), data = df)
fit_css_base_w   <- coxph(Surv(Survival_Months, CSS_Status) ~ EOCRC, data = df, weights = iptw_base, robust = TRUE)
fit_css_base_dr  <- coxph(as.formula(paste("Surv(Survival_Months, CSS_Status) ~ EOCRC +", base_fml_str)),
                          data = df, weights = iptw_base, robust = TRUE)

# Secondary treatment-adjusted comparison (R1.2a, R2.3)
fit_os_trt_unw  <- coxph(as.formula(paste("Surv(Survival_Months, OS_Status) ~ EOCRC +", trt_fml_str)), data = df)
fit_os_trt_w    <- coxph(Surv(Survival_Months, OS_Status) ~ EOCRC, data = df, weights = iptw_trt, robust = TRUE)
fit_os_trt_dr   <- coxph(as.formula(paste("Surv(Survival_Months, OS_Status) ~ EOCRC +", trt_fml_str)),
                         data = df, weights = iptw_trt, robust = TRUE)

fit_css_trt_unw <- coxph(as.formula(paste("Surv(Survival_Months, CSS_Status) ~ EOCRC +", trt_fml_str)), data = df)
fit_css_trt_w   <- coxph(Surv(Survival_Months, CSS_Status) ~ EOCRC, data = df, weights = iptw_trt, robust = TRUE)
fit_css_trt_dr  <- coxph(as.formula(paste("Surv(Survival_Months, CSS_Status) ~ EOCRC +", trt_fml_str)),
                         data = df, weights = iptw_trt, robust = TRUE)

main_res <- rbind(
  data.table(Model = "OS: Baseline multivariable Cox (unweighted)", Spec = "Primary (baseline)", Endpoint = "OS", extract_hr(fit_os_base_unw)),
  data.table(Model = "OS: Baseline IPTW-weighted Cox (Primary)", Spec = "Primary (baseline)", Endpoint = "OS", extract_hr(fit_os_base_w)),
  data.table(Model = "OS: Baseline IPTW + covariate double-adjusted", Spec = "Primary (baseline)", Endpoint = "OS", extract_hr(fit_os_base_dr)),
  data.table(Model = "CSS: Baseline multivariable Cox (unweighted)", Spec = "Primary (baseline)", Endpoint = "CSS", extract_hr(fit_css_base_unw)),
  data.table(Model = "CSS: Baseline IPTW-weighted Cox (Primary)", Spec = "Primary (baseline)", Endpoint = "CSS", extract_hr(fit_css_base_w)),
  data.table(Model = "CSS: Baseline IPTW + covariate double-adjusted", Spec = "Primary (baseline)", Endpoint = "CSS", extract_hr(fit_css_base_dr)),
  data.table(Model = "OS: Treatment-adjusted multivariable Cox (unweighted)", Spec = "Secondary (treatment-adjusted)", Endpoint = "OS", extract_hr(fit_os_trt_unw)),
  data.table(Model = "OS: Treatment-adjusted IPTW-weighted Cox (Secondary)", Spec = "Secondary (treatment-adjusted)", Endpoint = "OS", extract_hr(fit_os_trt_w)),
  data.table(Model = "OS: Treatment-adjusted IPTW + covariate double-adjusted", Spec = "Secondary (treatment-adjusted)", Endpoint = "OS", extract_hr(fit_os_trt_dr)),
  data.table(Model = "CSS: Treatment-adjusted multivariable Cox (unweighted)", Spec = "Secondary (treatment-adjusted)", Endpoint = "CSS", extract_hr(fit_css_trt_unw)),
  data.table(Model = "CSS: Treatment-adjusted IPTW-weighted Cox (Secondary)", Spec = "Secondary (treatment-adjusted)", Endpoint = "CSS", extract_hr(fit_css_trt_w)),
  data.table(Model = "CSS: Treatment-adjusted IPTW + covariate double-adjusted", Spec = "Secondary (treatment-adjusted)", Endpoint = "CSS", extract_hr(fit_css_trt_dr))
)
main_res[, HR_Str := sprintf("%.2f (%.2f-%.2f)", HR, Lower, Upper)]
main_res[, P_Str := ifelse(P < 0.001, "<0.001", sprintf("%.3f", P))]
print(main_res[, .(Model, HR_Str, P_Str)])

# Schoenfeld residuals on primary baseline IPTW models
zph_os  <- cox.zph(fit_os_base_w)
zph_css <- cox.zph(fit_css_base_w)
schoenfeld <- rbind(
  data.table(Endpoint = "OS",  Term = rownames(zph_os$table),  Chisq = zph_os$table[, "chisq"],  df = zph_os$table[, "df"],  P = zph_os$table[, "p"]),
  data.table(Endpoint = "CSS", Term = rownames(zph_css$table), Chisq = zph_css$table[, "chisq"], df = zph_css$table[, "df"], P = zph_css$table[, "p"])
)
fwrite(schoenfeld, "results/r2_schoenfeld.csv")

# ------------------------------------------------------------------------------
# 3. Time-Segmented Dynamic HRs (Primary Baseline IPTW + Secondary Treatment IPTW)
# ------------------------------------------------------------------------------
cat("\n=== 3. Time-Segmented Dynamic HRs ===\n")
fit_split_one <- function(event_var, label, w_col, spec_lbl) {
  dsplit <- survSplit(as.formula(paste0("Surv(Survival_Months, ", event_var, ") ~ .")),
                      data = df[, .(Patient_ID, Survival_Months, OS_Status, CSS_Status, EOCRC, iptw_base, iptw_trt)],
                      cut = c(12, 36, 60, 120), episode = "tgroup")
  fit <- coxph(as.formula(paste0("Surv(tstart, Survival_Months, ", event_var,
                                 ") ~ EOCRC:strata(tgroup) + cluster(Patient_ID)")),
               data = dsplit, weights = dsplit[[w_col]])
  s <- summary(fit)$coefficients
  intervals <- c("0-12 months", "12-36 months", "36-60 months", "60-120 months", ">120 months")
  data.table(
    Spec = spec_lbl, Endpoint = label, Interval = intervals,
    Mid_Time = c(6, 24, 48, 90, 150),
    HR = exp(s[, "coef"]),
    Lower = exp(s[, "coef"] - 1.96 * s[, "robust se"]),
    Upper = exp(s[, "coef"] + 1.96 * s[, "robust se"]),
    P = s[, "Pr(>|z|)"]
  )
}

time_dt <- rbind(
  fit_split_one("OS_Status",  "OS",  "iptw_base", "Primary (baseline)"),
  fit_split_one("CSS_Status", "CSS", "iptw_base", "Primary (baseline)"),
  fit_split_one("OS_Status",  "OS",  "iptw_trt",  "Secondary (treatment-adjusted)"),
  fit_split_one("CSS_Status", "CSS", "iptw_trt",  "Secondary (treatment-adjusted)")
)
time_dt[, HR_Str := sprintf("%.2f (%.2f-%.2f)", HR, Lower, Upper)]
time_dt[, P_Str := ifelse(P < 0.001, "<0.001", sprintf("%.3f", P))]
fwrite(time_dt, "results/r2_fig3c_timevarying.csv")
print(time_dt[, .(Spec, Endpoint, Interval, HR_Str, P_Str)])

table1_surv <- rbind(
  main_res[, .(Model, Spec, Endpoint, HR, Lower, Upper, HR_Str, P_Str)],
  time_dt[, .(Model = paste0(Endpoint, " dynamic HR (", Spec, "): ", Interval),
              Spec, Endpoint, HR, Lower, Upper, HR_Str, P_Str)]
)
fwrite(table1_surv, "results/r2_table1_survival_models.csv")

# ------------------------------------------------------------------------------
# 4. CORRECTED Continuous-Age RCS Cox Models & Nonlinearity Test (R1.5a, R1.5b)
#    Explicitly uses rms::rcs(Age_Num, 5) where basis col 1 == linear Age_Num
#    and basis cols 2..4 == strictly nonlinear truncated power components!
#    Verifies departure from linearity by BOTH:
#      (a) Robust Wald test of cols 2..4 == 0 (testing spline vs linear term)
#      (b) Exact likelihood ratio test anova(fit_lin, fit_rcs) on unweighted Cox
#    Also exports patient & event counts across age for Fig. 4 distribution panel.
# ------------------------------------------------------------------------------
cat("\n=== 4. Corrected Continuous-Age Spline Models (R1.5a/b) ===\n")
ages <- seq(18, 90, by = 1)
ref_age <- 50
sel_ages <- c(18, 25, 30, 35, 40, 45, 50, 60, 70, 80)

# Pre-compute fixed 5-knot locations (Harrell quantiles: 5, 27.5, 50, 72.5, 95%)
age_knots <- quantile(df$Age_Num, probs = c(0.05, 0.275, 0.50, 0.725, 0.95), names = FALSE)
cat("5-knot age quantiles:", round(age_knots, 2), "\n")

# Exact Harrell restricted cubic spline basis (col 1 = linear x; cols 2..(K-1) = strictly nonlinear terms)
make_rcs_basis <- function(x, knots) {
  K <- length(knots)
  kd <- (knots[K] - knots[1])^2
  pos3 <- function(v) pmax(v, 0)^3
  out <- matrix(0, nrow = length(x), ncol = K - 1)
  out[, 1] <- x
  for (j in seq_len(K - 2)) {
    out[, j + 1] <- (pos3(x - knots[j]) -
                     pos3(x - knots[K - 1]) * (knots[K] - knots[j]) / (knots[K] - knots[K - 1]) +
                     pos3(x - knots[K]) * (knots[K - 1] - knots[j]) / (knots[K] - knots[K - 1])) / kd
  }
  out
}

# Construct explicit linear + nonlinear RCS basis columns on df
rcs_mat <- make_rcs_basis(df$Age_Num, age_knots)
# Verify column 1 is EXACTLY linear Age_Num
stopifnot(max(abs(rcs_mat[, 1] - df$Age_Num)) < 1e-12)
df[, `:=`(age_lin = rcs_mat[, 1], age_nl1 = rcs_mat[, 2], age_nl2 = rcs_mat[, 3], age_nl3 = rcs_mat[, 4])]

# Basis at grid ages & reference age 50
grid_mat <- make_rcs_basis(ages, age_knots)
ref_mat  <- make_rcs_basis(ref_age, age_knots)
L_age    <- sweep(grid_mat, 2, ref_mat[1, ], FUN = "-")
age_terms <- c("age_lin", "age_nl1", "age_nl2", "age_nl3")
nl_terms  <- c("age_nl1", "age_nl2", "age_nl3")

fit_age_rcs <- function(event_var, label, cov_str, spec_lbl) {
  # Unweighted multivariable Cox (for exact nested LRT comparing spline vs linear)
  f_rcs <- as.formula(paste0("Surv(Survival_Months, ", event_var, ") ~ age_lin + age_nl1 + age_nl2 + age_nl3 + ", cov_str))
  f_lin <- as.formula(paste0("Surv(Survival_Months, ", event_var, ") ~ age_lin + ", cov_str))
  f_no  <- as.formula(paste0("Surv(Survival_Months, ", event_var, ") ~ ", cov_str))

  fit_rcs <- coxph(f_rcs, data = df)
  fit_lin <- coxph(f_lin, data = df)
  fit_no  <- coxph(f_no,  data = df)

  # Exact nested LRT (spline vs linear; spline vs no age)
  lrt_overall <- as.data.frame(anova(fit_no,  fit_rcs, test = "Chisq"))
  lrt_nonlin  <- as.data.frame(anova(fit_lin, fit_rcs, test = "Chisq"))
  p_ovr_lrt <- lrt_overall[2, grep("Pr\\(", names(lrt_overall))[1]]
  p_nl_lrt  <- lrt_nonlin[2, grep("Pr\\(", names(lrt_nonlin))[1]]
  chi_nl_lrt <- lrt_nonlin[2, grep("Chisq", names(lrt_nonlin))[1]]

  # Also verify Wald test on strictly nonlinear components (age_nl1..age_nl3 == 0)
  beta <- coef(fit_rcs)[age_terms]
  V    <- vcov(fit_rcs)[age_terms, age_terms]
  W_ovr <- as.numeric(t(beta) %*% solve(V) %*% beta)
  p_ovr_wald <- pchisq(W_ovr, df = 4, lower.tail = FALSE)
  beta_nl <- beta[nl_terms]
  V_nl    <- V[nl_terms, nl_terms]
  W_nl <- as.numeric(t(beta_nl) %*% solve(V_nl) %*% beta_nl)
  p_nl_wald <- pchisq(W_nl, df = 3, lower.tail = FALSE)

  loghr <- as.vector(L_age %*% beta)
  se    <- sqrt(rowSums((L_age %*% V) * L_age))

  list(
    curve = data.table(Spec = spec_lbl, Endpoint = label, Age = ages,
                       HR = exp(loghr), Lower = exp(loghr - 1.96 * se), Upper = exp(loghr + 1.96 * se)),
    test = data.table(Spec = spec_lbl, Endpoint = label,
                      Knots = paste(round(age_knots, 1), collapse = ","),
                      LRT_Chisq_Nonlinear = chi_nl_lrt, P_nonlinear_LRT = p_nl_lrt,
                      Wald_Chisq_Nonlinear = W_nl, P_nonlinear_Wald = p_nl_wald,
                      P_overall_LRT = p_ovr_lrt, P_overall_Wald = p_ovr_wald)
  )
}

# Primary continuous-age Cox adjusted for baseline diagnostic covariates (no post-dx treatment!)
# Secondary comparison adjusted for treatment covariates too
age_os_base  <- fit_age_rcs("OS_Status",  "OS",  base_fml_str, "Primary (baseline-adjusted)")
age_css_base <- fit_age_rcs("CSS_Status", "CSS", base_fml_str, "Primary (baseline-adjusted)")
age_os_trt   <- fit_age_rcs("OS_Status",  "OS",  trt_fml_str,  "Secondary (treatment-adjusted)")
age_css_trt  <- fit_age_rcs("CSS_Status", "CSS", trt_fml_str,  "Secondary (treatment-adjusted)")

age_curves <- rbind(age_os_base$curve, age_css_base$curve, age_os_trt$curve, age_css_trt$curve)
fwrite(age_curves, "results/r2_fig4_age_rcs_survival.csv")

age_tests <- rbind(age_os_base$test, age_css_base$test, age_os_trt$test, age_css_trt$test)
for (i in seq_len(nrow(age_tests))) {
  od <- age_curves[Spec == age_tests$Spec[i] & Endpoint == age_tests$Endpoint[i]]
  for (ag in sel_ages) {
    r <- od[Age == ag]
    age_tests[i, paste0("HR_", ag) := sprintf("%.2f (%.2f-%.2f)", r$HR, r$Lower, r$Upper)]
  }
}
fwrite(age_tests, "results/r2_table_age_rcs_survival.csv")
print(age_tests[, .(Spec, Endpoint, LRT_Chisq_Nonlinear, P_nonlinear_LRT, P_nonlinear_Wald, HR_18, HR_30, HR_40, HR_50, HR_70, HR_80)])

# Single-year age and age-band patient & event distribution (for Fig. 4 bottom panel & text)
age_dist_single <- df[, .(
  N = .N,
  OS_Events = sum(OS_Status == 1),
  CSS_Events = sum(CSS_Status == 1),
  OCM_Events = sum(OCM_Status == 1)
), by = .(Age = Age_Num)][order(Age)]
fwrite(age_dist_single, "results/r2_age_distribution_single.csv")

df[, Age_Band := cut(Age_Num, breaks = c(17, 24, 29, 34, 39, 44, 49, 59, 69, 79, 120),
                     labels = c("18-24", "25-29", "30-34", "35-39", "40-44", "45-49",
                                "50-59", "60-69", "70-79", "80+"))]
age_dist_band <- df[, .(
  N = .N, Pct_Cohort = round(.N / nrow(df) * 100, 2),
  OS_Events = sum(OS_Status == 1),
  CSS_Events = sum(CSS_Status == 1),
  OCM_Events = sum(OCM_Status == 1),
  UnkCOD_Events = sum(UnkCOD_Status == 1)
), by = Age_Band][order(Age_Band)]
fwrite(age_dist_band, "results/r2_age_distribution_events.csv")
print(age_dist_band)

# ------------------------------------------------------------------------------
# 5. Restricted Mean Survival Time (RMST) at 5 & 10 years (R1.9)
#    Explicitly derived from cause-specific survival curve for CSS
# ------------------------------------------------------------------------------
cat("\n=== 5. RMST at 5 and 10 Years ===\n")
extract_rmst <- function(event_var, endpoint, tau, w_col, spec_lbl) {
  fit <- survfit(as.formula(paste0("Surv(Survival_Months, ", event_var, ") ~ Age_Group")),
                 data = df, weights = df[[w_col]])
  tb <- summary(fit, rmean = tau)$table
  eo <- tb[grep("Early-Onset", rownames(tb)), ]
  lo <- tb[grep("Late-Onset", rownames(tb)), ]
  diff <- eo["rmean"] - lo["rmean"]
  se_diff <- sqrt(eo["se(rmean)"]^2 + lo["se(rmean)"]^2)
  data.table(
    Spec = spec_lbl, Endpoint = endpoint,
    Curve_Basis = ifelse(endpoint == "OS", "Overall survival curve", "Cause-specific survival curve (other/unknown deaths censored)"),
    Tau_Months = tau, Horizon = ifelse(tau == 60, "5-year", "10-year"),
    EOCRC_RMST = eo["rmean"], EOCRC_SE = eo["se(rmean)"],
    LOCRC_RMST = lo["rmean"], LOCRC_SE = lo["se(rmean)"],
    Difference = diff, Diff_Lower = diff - 1.96 * se_diff, Diff_Upper = diff + 1.96 * se_diff,
    P = 2 * pnorm(-abs(diff / se_diff))
  )
}

rmst_rows <- list()
for (tau in c(60, 120)) {
  rmst_rows[[paste("b_OS", tau)]]  <- extract_rmst("OS_Status",  "OS",  tau, "iptw_base", "Primary (baseline IPTW)")
  rmst_rows[[paste("b_CSS", tau)]] <- extract_rmst("CSS_Status", "CSS", tau, "iptw_base", "Primary (baseline IPTW)")
  rmst_rows[[paste("t_OS", tau)]]  <- extract_rmst("OS_Status",  "OS",  tau, "iptw_trt",  "Secondary (treatment-adjusted IPTW)")
  rmst_rows[[paste("t_CSS", tau)]] <- extract_rmst("CSS_Status", "CSS", tau, "iptw_trt",  "Secondary (treatment-adjusted IPTW)")
}
rmst_dt <- rbindlist(rmst_rows)
rmst_dt[, Diff_Str := sprintf("%.2f (%.2f-%.2f)", Difference, Diff_Lower, Diff_Upper)]
fwrite(rmst_dt, "results/r2_table_rmst.csv")
print(rmst_dt[, .(Spec, Endpoint, Horizon, EOCRC_RMST, LOCRC_RMST, Diff_Str)], digits = 3)

# Covariate-adjusted RMST (unweighted baseline covariates sensitivity via survRM2)
cov_mat <- model.matrix(as.formula(paste("~", base_fml_str)), data = df)[, -1, drop = FALSE]
adj_rmst_rows <- list()
for (tau in c(60, 120)) {
  for (ep in c("OS", "CSS")) {
    st <- if (ep == "OS") df$OS_Status else df$CSS_Status
    fit_r <- rmst2(time = df$Survival_Months, status = st, arm = df$EOCRC, tau = tau, covariates = cov_mat)
    ar <- fit_r$adjusted.result
    rn <- grep("RMST", rownames(ar), value = TRUE)[1]
    adj_rmst_rows[[paste(ep, tau)]] <- data.table(
      Spec = "Unweighted baseline-covariate adjusted (survRM2)", Endpoint = ep,
      Tau_Months = tau, Horizon = ifelse(tau == 60, "5-year", "10-year"),
      Adjusted_Difference = ar[rn, "Est."],
      Adjusted_Lower = ar[rn, "lower .95"],
      Adjusted_Upper = ar[rn, "upper .95"],
      Adjusted_P = ar[rn, "p"]
    )
  }
}
adj_rmst <- rbindlist(adj_rmst_rows)
fwrite(adj_rmst, "results/r2_table_rmst_adjusted.csv")

# ------------------------------------------------------------------------------
# 6. Dynamic 5-Year Conditional Survival (Baseline IPTW)
# ------------------------------------------------------------------------------
cat("\n=== 6. Conditional Survival (Baseline IPTW) ===\n")
calc_cond <- function(dat, event_var, ep_label, grp_label) {
  sf <- survfit(as.formula(paste0("Surv(Survival_Months, ", event_var, ") ~ Age_Group")),
                data = dat, weights = dat$iptw_base)
  out <- list()
  for (lm_yr in 0:5) {
    t0 <- lm_yr * 12; t1 <- (lm_yr + 5) * 12
    s0 <- summary(sf, times = t0, extend = TRUE)
    s1 <- summary(sf, times = t1, extend = TRUE)
    for (k in seq_along(s0$strata)) {
      g <- gsub("Age_Group=", "", as.character(s0$strata[k]))
      p0 <- if (t0 == 0) 1 else s0$surv[k]
      p1 <- s1$surv[k]
      cs <- p1 / p0
      out[[paste(lm_yr, g)]] <- data.table(
        Stratum = grp_label, Endpoint = ep_label, Landmark_Year = lm_yr,
        Age_Group = g, Cond_5y_Surv = cs * 100, At_Risk_N = s0$n.risk[k]
      )
    }
  }
  rbindlist(out)
}

cond_main <- rbind(
  calc_cond(df, "OS_Status",  "OS",  "Primary Stage I-III"),
  calc_cond(df, "CSS_Status", "CSS", "Primary Stage I-III")
)
fwrite(cond_main, "results/r2_conditional_survival.csv")

# Stage-stratified conditional survival (strict 2004-2022 AJCC Stages I, II, III)
cond_stage <- rbind(
  calc_cond(df[Stage == "Stage I"],   "OS_Status", "OS", "Stage I (2004-2022 AJCC)"),
  calc_cond(df[Stage == "Stage II"],  "OS_Status", "OS", "Stage II (2004-2022 AJCC)"),
  calc_cond(df[Stage == "Stage III"], "OS_Status", "OS", "Stage III (2004-2022 AJCC)"),
  calc_cond(df[Stage == "Stage I"],   "CSS_Status", "CSS", "Stage I (2004-2022 AJCC)"),
  calc_cond(df[Stage == "Stage II"],  "CSS_Status", "CSS", "Stage II (2004-2022 AJCC)"),
  calc_cond(df[Stage == "Stage III"], "CSS_Status", "CSS", "Stage III (2004-2022 AJCC)")
)
fwrite(cond_stage, "results/r2_conditional_survival_stage.csv")
print(dcast(cond_main, Endpoint + Landmark_Year ~ Age_Group, value.var = "Cond_5y_Surv"), digits = 3)

# ------------------------------------------------------------------------------
# 7. Zero-Month Valid Follow-Up First-Year Survival Sensitivity (R1.1c)
# ------------------------------------------------------------------------------
cat("\n=== 7. Zero-Month Follow-Up Sensitivity on 1-Year Survival (R1.1c) ===\n")
df_z <- readRDS("data/r2_cohort_iii_zero_weighted.rds")

calc_1y_comp <- function(dat, label) {
  out <- list()
  for (ep in c("OS", "CSS")) {
    ev <- if (ep == "OS") "OS_Status" else "CSS_Status"
    sf <- survfit(as.formula(paste0("Surv(Survival_Months, ", ev, ") ~ Age_Group")),
                  data = dat, weights = dat$iptw_base)
    sm <- summary(sf, times = 12)
    idx_eo <- grep("Early-Onset", sm$strata)
    idx_lo <- grep("Late-Onset",  sm$strata)
    s_eo <- sm$surv[idx_eo] * 100; se_eo <- sm$std.err[idx_eo] * 100
    s_lo <- sm$surv[idx_lo] * 100; se_lo <- sm$std.err[idx_lo] * 100
    diff <- s_eo - s_lo
    se_d <- sqrt(se_eo^2 + se_lo^2)

    # 0-12 month HR and overall HR
    dat_12 <- copy(dat)
    dat_12[, `:=`(t12 = pmin(Survival_Months, 12), e12 = as.integer(get(ev) == 1 & Survival_Months <= 12))]
    fit_12  <- coxph(Surv(t12, e12) ~ EOCRC, data = dat_12, weights = iptw_base, robust = TRUE)
    fit_all <- coxph(as.formula(paste0("Surv(Survival_Months, ", ev, ") ~ EOCRC")), data = dat, weights = iptw_base, robust = TRUE)
    h12  <- extract_hr(fit_12)
    hall <- extract_hr(fit_all)

    out[[ep]] <- data.table(
      Cohort_Spec = label, Endpoint = ep,
      N_Total = nrow(dat), N_EOCRC = sum(dat$EOCRC == 1), N_LOCRC = sum(dat$EOCRC == 0),
      Surv_1y_EOCRC_Pct = round(s_eo, 2), Surv_1y_LOCRC_Pct = round(s_lo, 2),
      Diff_1y_pp = round(diff, 2),
      Diff_1y_Lower = round(diff - 1.96 * se_d, 2),
      Diff_1y_Upper = round(diff + 1.96 * se_d, 2),
      HR_0_12m = sprintf("%.2f (%.2f-%.2f)", h12$HR, h12$Lower, h12$Upper),
      HR_Overall = sprintf("%.2f (%.2f-%.2f)", hall$HR, hall$Lower, hall$Upper)
    )
  }
  rbindlist(out)
}

zero_sens <- rbind(
  calc_1y_comp(df,   "Primary (>0 months survival)"),
  calc_1y_comp(df_z, "Sensitivity (retaining valid 0-month cases with 0.5-mo correction)")
)
fwrite(zero_sens, "results/r2_zero_month_sensitivity.csv")
print(zero_sens)

cat("\nr2_04_survival_rmst_cond.R completed successfully.\n")
