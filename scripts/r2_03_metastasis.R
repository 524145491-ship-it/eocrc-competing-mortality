# ==============================================================================
# Script: r2_03_metastasis.R
# Purpose: Round 2 revision - Diagnosis-eligibility synchronous metastasis
#          analyses (2010-2022, retaining valid 0-month follow-up), within-M1
#          organ distributions, explicit site-coding audit, BH-FDR correction,
#          and continuous-age restricted cubic splines.
# Addresses: E4, R1.1d, R1.4a, R1.4b, R2.2
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(splines)
})

set.seed(20261126)

df <- readRDS("data/r2_cohort_modern_diag.rds")

df[, Year_Group := droplevels(Year_Group)]
covars <- c("Sex", "Race", "Year_Group", "Subsite", "Histology", "Grade", "CEA")

# ------------------------------------------------------------------------------
# 1. Explicit site-coding audit (Yes / No / Unknown and non-4-organ distant mets)
# ------------------------------------------------------------------------------
site_cols <- c(
  Liver = "SEER Combined Mets at DX-liver (2010+)",
  Lung  = "SEER Combined Mets at DX-lung (2010+)",
  Bone  = "SEER Combined Mets at DX-bone (2010+)",
  Brain = "SEER Combined Mets at DX-brain (2010+)"
)
coding_rows <- list()
for (nm in names(site_cols)) {
  v <- df[[site_cols[[nm]]]]
  coding_rows[[nm]] <- data.table(
    Site = nm,
    Total_N = nrow(df),
    Yes_N = sum(v == "Yes", na.rm = TRUE),
    Yes_Pct = round(mean(v == "Yes", na.rm = TRUE) * 100, 2),
    No_N = sum(v == "No", na.rm = TRUE),
    No_Pct = round(mean(v == "No", na.rm = TRUE) * 100, 2),
    Unknown_or_Blank_N = sum(!(v %in% c("Yes", "No")) | is.na(v)),
    Unknown_or_Blank_Pct = round(mean(!(v %in% c("Yes", "No")) | is.na(v)) * 100, 2)
  )
}
# Additional summary of M1 patients with 0 of the 4 recorded sites (e.g., peritoneum/distant LN/unknown)
m1_df <- df[Any_Mets == 1]
m1_2016 <- m1_df[Year_DX >= 2016]
m1_other_audit <- data.table(
  Site = c("M1 patients (Any_Mets==1): 0 of 4 sites positive (other/unknown site)",
           "M1 patients (2016+): Mets at DX-Distant LN == Yes",
           "M1 patients (2016+): Mets at DX-Other == Yes",
           "M1 patients: Any of 4 sites Unknown/Blank"),
  Total_N = c(nrow(m1_df), nrow(m1_2016), nrow(m1_2016), nrow(m1_df)),
  Yes_N = c(sum(m1_df$Met_Organs_Count == 0),
            sum(m1_2016[["Mets at DX-Distant LN (2016+)"]] == "Yes", na.rm = TRUE),
            sum(m1_2016[["Mets at DX-Other (2016+)"]] == "Yes", na.rm = TRUE),
            sum(m1_df$Any_Site_Unknown == 1)),
  Yes_Pct = round(c(mean(m1_df$Met_Organs_Count == 0),
                    mean(m1_2016[["Mets at DX-Distant LN (2016+)"]] == "Yes", na.rm = TRUE),
                    mean(m1_2016[["Mets at DX-Other (2016+)"]] == "Yes", na.rm = TRUE),
                    mean(m1_df$Any_Site_Unknown == 1)) * 100, 2),
  No_N = NA_integer_, No_Pct = NA_real_, Unknown_or_Blank_N = NA_integer_, Unknown_or_Blank_Pct = NA_real_
)
site_audit <- rbind(rbindlist(coding_rows), m1_other_audit)
fwrite(site_audit, "results/r2_metastasis_site_coding.csv")
cat("=== Site Coding Audit ===\n"); print(site_audit)

# ------------------------------------------------------------------------------
# 2. Logistic models helper
# ------------------------------------------------------------------------------
run_met_models <- function(dat, endpoints, denom_label) {
  res_list <- list()
  n_eo_tot <- sum(dat$EOCRC == 1)
  n_lo_tot <- sum(dat$EOCRC == 0)
  for (ep in endpoints) {
    v <- ep$var; lbl <- ep$label
    n_eo <- sum(dat$EOCRC == 1 & dat[[v]] == 1, na.rm = TRUE)
    pct_eo <- n_eo / n_eo_tot * 100
    n_lo <- sum(dat$EOCRC == 0 & dat[[v]] == 1, na.rm = TRUE)
    pct_lo <- n_lo / n_lo_tot * 100

    fml <- as.formula(paste0(v, " ~ EOCRC + ", paste(covars, collapse = " + ")))
    fit <- glm(fml, data = dat, family = binomial(link = "logit"))
    co <- summary(fit)$coefficients
    est <- co["EOCRC", "Estimate"]; se <- co["EOCRC", "Std. Error"]; p <- co["EOCRC", "Pr(>|z|)"]

    crude_or <- (n_eo / (n_eo_tot - n_eo)) / (n_lo / (n_lo_tot - n_lo))
    crude_se <- sqrt(1/n_eo + 1/(n_eo_tot - n_eo) + 1/n_lo + 1/(n_lo_tot - n_lo))

    res_list[[v]] <- data.table(
      Denominator = denom_label,
      Endpoint = lbl,
      N_Total = nrow(dat),
      EOCRC_N = n_eo_tot, LOCRC_N = n_lo_tot,
      EOCRC_Events = sprintf("%d (%.2f%%)", n_eo, pct_eo),
      LOCRC_Events = sprintf("%d (%.2f%%)", n_lo, pct_lo),
      EOCRC_Rate = round(pct_eo, 2),
      LOCRC_Rate = round(pct_lo, 2),
      Crude_OR = crude_or,
      Crude_OR_Lower = exp(log(crude_or) - 1.96 * crude_se),
      Crude_OR_Upper = exp(log(crude_or) + 1.96 * crude_se),
      Adjusted_OR = exp(est),
      Adjusted_OR_Lower = exp(est - 1.96 * se),
      Adjusted_OR_Upper = exp(est + 1.96 * se),
      P_Value = p
    )
  }
  tab <- rbindlist(res_list)
  tab[, P_FDR := p.adjust(P_Value, method = "BH")]
  tab[, Crude_OR_Str := sprintf("%.2f (%.2f-%.2f)", Crude_OR, Crude_OR_Lower, Crude_OR_Upper)]
  tab[, Adjusted_OR_Str := sprintf("%.2f (%.2f-%.2f)", Adjusted_OR, Adjusted_OR_Lower, Adjusted_OR_Upper)]
  tab[, P_Str := ifelse(P_Value < 0.001, "<0.001", sprintf("%.3f", P_Value))]
  tab[, P_FDR_Str := ifelse(P_FDR < 0.001, "<0.001", sprintf("%.3f", P_FDR))]
  tab
}

ep_all <- list(
  list(var = "Any_Mets",              label = "Any Distant Metastasis"),
  list(var = "Met_Liver",             label = "Liver Metastasis (Overall)"),
  list(var = "Isolated_Liver_Strict", label = "Isolated Liver Metastasis (strict)"),
  list(var = "Met_Lung",              label = "Lung Metastasis (Overall)"),
  list(var = "Isolated_Lung_Strict",  label = "Isolated Lung Metastasis (strict)"),
  list(var = "Met_Bone",              label = "Bone Metastasis"),
  list(var = "Met_Brain",             label = "Brain Metastasis"),
  list(var = "Multiple_Mets",         label = "Multiple Organ Metastases (>=2)")
)

# 2A. All diagnosed invasive patients (2010-2022, diagnosis-eligible incl. valid 0-mo)
tab_all <- run_met_models(df, ep_all, "All diagnosed invasive CRC (2010-2022)")
fwrite(tab_all, "results/r2_metastasis_all.csv")
cat("\n=== All-Diagnosed Denominator (N =", nrow(df), ") ===\n")
print(tab_all[, .(Endpoint, EOCRC_Events, LOCRC_Events, Crude_OR_Str, Adjusted_OR_Str, P_Str, P_FDR_Str)])

# 2B. Within-M1 denominator (patients presenting with distant metastasis, per R1.4a!)
m1_df[, Other_or_Unk_Site := as.integer(Met_Organs_Count == 0)]
ep_m1 <- list(
  list(var = "Met_Liver",             label = "Liver Metastasis (among M1)"),
  list(var = "Isolated_Liver_Strict", label = "Isolated Liver Metastasis (strict, among M1)"),
  list(var = "Met_Lung",              label = "Lung Metastasis (among M1)"),
  list(var = "Isolated_Lung_Strict",  label = "Isolated Lung Metastasis (strict, among M1)"),
  list(var = "Met_Bone",              label = "Bone Metastasis (among M1)"),
  list(var = "Met_Brain",             label = "Brain Metastasis (among M1)"),
  list(var = "Multiple_Mets",         label = "Multiple Organ Metastases >=2 (among M1)"),
  list(var = "Other_or_Unk_Site",     label = "Other/Unknown Distant Site Only (0 of 4 recorded)")
)
tab_m1 <- run_met_models(m1_df, ep_m1, "Patients with synchronous M1 (2010-2022)")
fwrite(tab_m1, "results/r2_metastasis_within_m1.csv")
cat("\n=== Within-M1 Denominator (N =", nrow(m1_df), ") ===\n")
print(tab_m1[, .(Endpoint, EOCRC_Events, LOCRC_Events, Crude_OR_Str, Adjusted_OR_Str, P_Str, P_FDR_Str)])

# 2C. Sensitivity comparison: excluding valid 0-mo follow-up AND lenient isolated definition
df_gt0 <- df[Survival_Months_Raw > 0]
tab_gt0 <- run_met_models(df_gt0, ep_all, "Sensitivity: Survival >0 mo (2010-2022)")
tab_lenient <- run_met_models(df, list(
  list(var = "Isolated_Liver_Lenient", label = "Isolated Liver (lenient: other 3 not Yes)"),
  list(var = "Isolated_Lung_Lenient",  label = "Isolated Lung (lenient: other 3 not Yes)")
), "Sensitivity: Lenient isolated definition")
tab_sens <- rbind(tab_all[, .(Denominator, Endpoint, N_Total, EOCRC_Rate, LOCRC_Rate, Adjusted_OR_Str, P_Str, P_FDR_Str)],
                  tab_gt0[, .(Denominator, Endpoint, N_Total, EOCRC_Rate, LOCRC_Rate, Adjusted_OR_Str, P_Str, P_FDR_Str)],
                  tab_lenient[, .(Denominator, Endpoint, N_Total, EOCRC_Rate, LOCRC_Rate, Adjusted_OR_Str, P_Str, P_FDR_Str)])
fwrite(tab_sens, "results/r2_metastasis_zero_sensitivity.csv")

# ------------------------------------------------------------------------------
# 3. Continuous-age RCS (5-knot natural spline, LRT nonlinearity test)
# ------------------------------------------------------------------------------
ref_cov <- data.frame(lapply(df[, ..covars], function(x) {
  if (is.factor(x)) factor(levels(x)[1], levels = levels(x)) else median(x, na.rm = TRUE)
}))
names(ref_cov) <- covars
ages <- seq(18, 90, by = 1)
ref_age <- 50
sel_ages <- c(30, 40, 50, 60, 70, 80)

fit_met_spline <- function(dat, v) {
  fml_rcs <- as.formula(paste0(v, " ~ ns(Age_Num, df = 4) + ", paste(covars, collapse = " + ")))
  fml_lin <- as.formula(paste0(v, " ~ Age_Num + ", paste(covars, collapse = " + ")))
  fml_no  <- as.formula(paste0(v, " ~ ", paste(covars, collapse = " + ")))

  fit_rcs <- glm(fml_rcs, data = dat, family = binomial(link = "logit"), maxit = 50)
  fit_lin <- glm(fml_lin, data = dat, family = binomial(link = "logit"), maxit = 50)
  fit_no  <- glm(fml_no,  data = dat, family = binomial(link = "logit"), maxit = 50)

  p_overall <- as.data.frame(anova(fit_no,  fit_rcs, test = "Chisq"))[2, "Pr(>Chi)"]
  p_nonlin  <- as.data.frame(anova(fit_lin, fit_rcs, test = "Chisq"))[2, "Pr(>Chi)"]

  newd <- cbind(data.frame(Age_Num = ages), ref_cov[rep(1, length(ages)), , drop = FALSE])
  refd <- cbind(data.frame(Age_Num = ref_age), ref_cov)
  tt <- delete.response(terms(fit_rcs))
  X <- model.matrix(tt, data = newd)
  Xref <- model.matrix(tt, data = refd)
  beta <- coef(fit_rcs)
  common <- intersect(colnames(X), names(beta))
  common <- common[!is.na(beta[common])]
  L <- X[, common, drop = FALSE] - matrix(rep(Xref[, common, drop = FALSE], each = nrow(X)), nrow = nrow(X))
  V <- vcov(fit_rcs)[common, common, drop = FALSE]
  logor <- as.vector(L %*% beta[common])
  se <- sqrt(rowSums((L %*% V) * L))

  list(
    p_overall = p_overall, p_nonlin = p_nonlin,
    or = data.table(Age = ages, OR = exp(logor), Lower = exp(logor - 1.96 * se), Upper = exp(logor + 1.96 * se))
  )
}

rcs_curves_list <- list()
rcs_tests_list <- list()
for (ep in ep_all) {
  v <- ep$var; lbl <- ep$label
  fo <- fit_met_spline(df, v)
  od <- copy(fo$or); od[, `:=`(Denominator = "All diagnosed", Endpoint = lbl)]
  rcs_curves_list[[paste0("all_", v)]] <- od
  idx <- match(sel_ages, od$Age)
  rcs_tests_list[[paste0("all_", v)]] <- data.table(
    Denominator = "All diagnosed", Endpoint = lbl,
    P_overall = fo$p_overall, P_nonlinear = fo$p_nonlin,
    OR_30 = od$OR[idx[1]], OR_30_L = od$Lower[idx[1]], OR_30_U = od$Upper[idx[1]],
    OR_40 = od$OR[idx[2]], OR_40_L = od$Lower[idx[2]], OR_40_U = od$Upper[idx[2]],
    OR_50_ref = 1,
    OR_60 = od$OR[idx[4]], OR_60_L = od$Lower[idx[4]], OR_60_U = od$Upper[idx[4]],
    OR_70 = od$OR[idx[5]], OR_70_L = od$Lower[idx[5]], OR_70_U = od$Upper[idx[5]],
    OR_80 = od$OR[idx[6]], OR_80_L = od$Lower[idx[6]], OR_80_U = od$Upper[idx[6]]
  )
}
# Also fit continuous-age spline for Liver & Lung within M1 patients
for (ep in list(list(var = "Met_Liver", label = "Liver Metastasis (among M1)"),
                list(var = "Met_Lung",  label = "Lung Metastasis (among M1)"))) {
  v <- ep$var; lbl <- ep$label
  fo <- fit_met_spline(m1_df, v)
  od <- copy(fo$or); od[, `:=`(Denominator = "Within M1", Endpoint = lbl)]
  rcs_curves_list[[paste0("m1_", v)]] <- od
  idx <- match(sel_ages, od$Age)
  rcs_tests_list[[paste0("m1_", v)]] <- data.table(
    Denominator = "Within M1", Endpoint = lbl,
    P_overall = fo$p_overall, P_nonlinear = fo$p_nonlin,
    OR_30 = od$OR[idx[1]], OR_30_L = od$Lower[idx[1]], OR_30_U = od$Upper[idx[1]],
    OR_40 = od$OR[idx[2]], OR_40_L = od$Lower[idx[2]], OR_40_U = od$Upper[idx[2]],
    OR_50_ref = 1,
    OR_60 = od$OR[idx[4]], OR_60_L = od$Lower[idx[4]], OR_60_U = od$Upper[idx[4]],
    OR_70 = od$OR[idx[5]], OR_70_L = od$Lower[idx[5]], OR_70_U = od$Upper[idx[5]],
    OR_80 = od$OR[idx[6]], OR_80_L = od$Lower[idx[6]], OR_80_U = od$Upper[idx[6]]
  )
}

rcs_curves <- rbindlist(rcs_curves_list)
fwrite(rcs_curves, "results/r2_fig2c_rcs_curves.csv")
rcs_tests <- rbindlist(rcs_tests_list)
rcs_tests[, P_overall_FDR := p.adjust(P_overall, method = "BH"), by = Denominator]
rcs_tests[, P_nonlinear_FDR := p.adjust(P_nonlinear, method = "BH"), by = Denominator]
fwrite(rcs_tests, "results/r2_table2b_age_rcs_metastasis.csv")
cat("\n=== RCS Nonlinearity Tests ===\n")
print(rcs_tests[, .(Denominator, Endpoint, P_overall, P_nonlinear, P_nonlinear_FDR, OR_30, OR_80)], digits = 3)

cat("\nr2_03_metastasis.R completed successfully.\n")
