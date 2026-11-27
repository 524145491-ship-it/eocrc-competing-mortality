# ==============================================================================
# Script: r2_01_cohort_from_raw.R
# Purpose: Round 2 revision - Transparent end-to-end SEER cohort reconstruction
#          from the 8 raw SEER*Stat site CSVs (SEER 22 Research Plus, 2000-2022,
#          Nov 2024 submission; follow-up cutoff Dec 31, 2022).
# Addresses: E1, R1.1a, R1.1b, R1.1c, R1.1d, R1.3a, R1.7
# Key rules:
#   1. Exact 8 anatomical subsites (ICD-O-3 C18.2-C18.7, C19.9, C20.9;
#      excluding cecum C18.0, appendix C18.1, overlapping/NOS colon C18.8-C18.9).
#   2. First primary malignancy only (Sequence number: One primary only / 1st of 2+).
#   3. Confirmed colorectal adenocarcinoma (18 ICD-O-3 codes: 8140-8145, 8147,
#      8210, 8211, 8220, 8221, 8260-8263, 8480, 8481, 8490).
#   4. Adults aged >= 18 years with non-missing age.
#   5. Exclude invalid follow-up / DCO or Autopsy-only cases (separated cleanly
#      from valid 0-month survival records).
#   6. Strict harmonized staging:
#      - 2004-2009: Derived AJCC Stage Group, 6th ed (2004-2015)
#      - 2010-2015: Derived AJCC Stage Group, 7th ed (2010-2015)
#      - 2016-2017: 7th Edition Stage Group Recode (2016-2017)
#      - 2018-2022: Derived EOD 2018 Stage Group Recode (2018+)
#      - 2000-2003: Summary stage 2000 (1998-2017) kept as explicit Summary-era
#        levels ("Localized (2000-2003)", "Regional (2000-2003)", "Stage IV", "Unknown")
#      - AJCC/EOD Stage 0 (Tis / intramucosal non-invasive) explicitly identified
#        and excluded from invasive cancer cohorts.
#   7. Diagnosis-eligibility synchronous metastasis cohort (2010-2022): retains
#      valid 0-month follow-up cases (since synchronous metastasis is baseline).
#   8. Three-state competing-risk cause-of-death coding:
#      0 = Alive/censored, 1 = Colorectal cancer-specific death (CCSM),
#      2 = Other-cause mortality (OCM, incl. other malignancies per SEER coding),
#      3 = Missing/unknown cause of death (reconciles exactly with all-cause death).
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

set.seed(20261126)
dir.create("results", showWarnings = FALSE, recursive = TRUE)

seer_files <- sort(list.files(Sys.getenv("SEER_DATA_DIR", "data/seer"), pattern = "\\.csv$", full.names = TRUE))
stopifnot(length(seer_files) == 8)

req_cols <- c(
  "Patient ID",
  "Age recode with single ages and 90+",
  "Year of diagnosis",
  "Sequence number",
  "Sex",
  "Race and origin recode (NHW, NHB, NHAIAN, NHAPI, Hispanic)",
  "Primary Site - labeled",
  "Histologic Type ICD-O-3",
  "Grade Recode (thru 2017)",
  "Derived Summary Grade 2018 (2018+)",
  "Reason no cancer-directed surgery",
  "RX Summ--Surg Prim Site (1998+)",
  "Derived AJCC Stage Group, 6th ed (2004-2015)",
  "Derived AJCC Stage Group, 7th ed (2010-2015)",
  "7th Edition Stage Group Recode (2016-2017)",
  "Derived EOD 2018 Stage Group Recode (2018+)",
  "Combined Summary Stage with Expanded Regional Codes (2004+)",
  "Summary stage 2000 (1998-2017)",
  "Regional nodes examined (1988+)",
  "Chemotherapy recode (yes, no/unk)",
  "Radiation recode",
  "SEER Combined Mets at DX-liver (2010+)",
  "SEER Combined Mets at DX-lung (2010+)",
  "SEER Combined Mets at DX-bone (2010+)",
  "SEER Combined Mets at DX-brain (2010+)",
  "Mets at DX-Distant LN (2016+)",
  "Mets at DX-Other (2016+)",
  "CEA Pretreatment Interpretation Recode (2010+)",
  "Type of Reporting Source",
  "Survival months",
  "Survival months flag",
  "Vital status recode (study cutoff used)",
  "SEER cause-specific death classification",
  "SEER other cause of death classification"
)

cat("Reading 8 raw SEER CSV files...\n")
dt <- rbindlist(lapply(seer_files, function(f) {
  fread(f, select = req_cols, showProgress = FALSE, colClasses = "character")
}))
setnames(dt, "Patient ID", "Patient_ID")

n0_rec <- nrow(dt); n0_pat <- uniqueN(dt$Patient_ID)

att_rows <- list(
  data.table(Step = "Initial raw SEER 22 records (2000-2022, 8 anatomical subsites)",
             Records = n0_rec, Patients = n0_pat,
             Excluded_Records = 0L, Excluded_Patients = 0L)
)

# ------------------------------------------------------------------------------
# Step 1: First primary malignancy only
# ------------------------------------------------------------------------------
prev_rec <- nrow(dt); prev_pat <- uniqueN(dt$Patient_ID)
dt <- dt[`Sequence number` %in% c("One primary only", "1st of 2 or more primaries")]
att_rows[[length(att_rows) + 1]] <- data.table(
  Step = "First primary malignancy only",
  Records = nrow(dt), Patients = uniqueN(dt$Patient_ID),
  Excluded_Records = prev_rec - nrow(dt), Excluded_Patients = prev_pat - uniqueN(dt$Patient_ID)
)

# ------------------------------------------------------------------------------
# Step 2: Confirmed colorectal adenocarcinoma histology (18 ICD-O-3 codes)
# ------------------------------------------------------------------------------
adeno_codes <- c("8140", "8141", "8142", "8143", "8144", "8145", "8147",
                 "8210", "8211", "8220", "8221", "8260", "8261", "8262", "8263",
                 "8480", "8481", "8490")
prev_rec <- nrow(dt); prev_pat <- uniqueN(dt$Patient_ID)
dt <- dt[`Histologic Type ICD-O-3` %in% adeno_codes]
att_rows[[length(att_rows) + 1]] <- data.table(
  Step = "Colorectal adenocarcinoma histology confirmed (18 ICD-O-3 codes)",
  Records = nrow(dt), Patients = uniqueN(dt$Patient_ID),
  Excluded_Records = prev_rec - nrow(dt), Excluded_Patients = prev_pat - uniqueN(dt$Patient_ID)
)

# ------------------------------------------------------------------------------
# Step 3: Adults aged >= 18 years with non-missing age
# ------------------------------------------------------------------------------
dt[, Age_Num := suppressWarnings(as.numeric(sub(" years|\\+ years", "", `Age recode with single ages and 90+`)))]
dt[, Year_DX := as.integer(`Year of diagnosis`)]
prev_rec <- nrow(dt); prev_pat <- uniqueN(dt$Patient_ID)
dt <- dt[!is.na(Age_Num) & Age_Num >= 18]
att_rows[[length(att_rows) + 1]] <- data.table(
  Step = "Adult patients aged >= 18 years",
  Records = nrow(dt), Patients = uniqueN(dt$Patient_ID),
  Excluded_Records = prev_rec - nrow(dt), Excluded_Patients = prev_pat - uniqueN(dt$Patient_ID)
)

# ------------------------------------------------------------------------------
# Step 4: Exclude DCO / Autopsy-only and invalid/unknown survival time
#         (explicitly separated from valid 0-month survival records!)
# ------------------------------------------------------------------------------
dt[, Survival_Months_Raw := suppressWarnings(as.numeric(`Survival months`))]
dt[, Is_DCO_Autopsy := `Type of Reporting Source` %in% c("Autopsy only", "Death certificate only") |
                       is.na(Survival_Months_Raw)]
prev_rec <- nrow(dt); prev_pat <- uniqueN(dt$Patient_ID)
dt <- dt[Is_DCO_Autopsy == FALSE]
att_rows[[length(att_rows) + 1]] <- data.table(
  Step = "Exclude DCO/Autopsy-only and invalid/unknown follow-up",
  Records = nrow(dt), Patients = uniqueN(dt$Patient_ID),
  Excluded_Records = prev_rec - nrow(dt), Excluded_Patients = prev_pat - uniqueN(dt$Patient_ID)
)

# ------------------------------------------------------------------------------
# Step 5: Strict harmonized staging across 2000-2022 & exclude AJCC Stage 0 (Tis)
# ------------------------------------------------------------------------------
dt[, Stage_Source := fcase(
  Year_DX %in% 2000:2003, "Summary stage 2000 (1998-2017)",
  Year_DX %in% 2004:2009, "Derived AJCC Stage Group, 6th ed (2004-2015)",
  Year_DX %in% 2010:2015, "Derived AJCC Stage Group, 7th ed (2010-2015)",
  Year_DX %in% 2016:2017, "7th Edition Stage Group Recode (2016-2017)",
  Year_DX >= 2018,        "Derived EOD 2018 Stage Group Recode (2018+)"
)]

dt[, Stage_Raw_Code := fcase(
  Year_DX %in% 2000:2003, `Summary stage 2000 (1998-2017)`,
  Year_DX %in% 2004:2009, `Derived AJCC Stage Group, 6th ed (2004-2015)`,
  Year_DX %in% 2010:2015, `Derived AJCC Stage Group, 7th ed (2010-2015)`,
  Year_DX %in% 2016:2017, `7th Edition Stage Group Recode (2016-2017)`,
  Year_DX >= 2018,        `Derived EOD 2018 Stage Group Recode (2018+)`
)]

dt[, Stage_Detail := fcase(
  # 2000-2003 Summary stage (no AJCC field available in SEER)
  Year_DX <= 2003 & Stage_Raw_Code == "Localized", "Localized (2000-2003)",
  Year_DX <= 2003 & Stage_Raw_Code == "Regional",  "Regional (2000-2003)",
  Year_DX <= 2003 & Stage_Raw_Code == "Distant",   "Stage IV",
  Year_DX <= 2003,                                 "Unknown",
  # 2004-2009 AJCC 6th
  Year_DX %in% 2004:2009 & Stage_Raw_Code == "0",  "Stage 0",
  Year_DX %in% 2004:2009 & Stage_Raw_Code == "I",  "Stage I",
  Year_DX %in% 2004:2009 & Stage_Raw_Code %in% c("IIA", "IIB"), "Stage II",
  Year_DX %in% 2004:2009 & Stage_Raw_Code %in% c("IIIA", "IIIB", "IIIC", "IIINOS"), "Stage III",
  Year_DX %in% 2004:2009 & Stage_Raw_Code == "IV", "Stage IV",
  Year_DX %in% 2004:2009,                          "Unknown",
  # 2010-2015 AJCC 7th
  Year_DX %in% 2010:2015 & Stage_Raw_Code == "0",  "Stage 0",
  Year_DX %in% 2010:2015 & Stage_Raw_Code == "I",  "Stage I",
  Year_DX %in% 2010:2015 & Stage_Raw_Code %in% c("IIA", "IIB", "IIC", "IINOS"), "Stage II",
  Year_DX %in% 2010:2015 & Stage_Raw_Code %in% c("IIIA", "IIIB", "IIIC", "IIINOS"), "Stage III",
  Year_DX %in% 2010:2015 & Stage_Raw_Code %in% c("IVA", "IVB", "IVNOS"), "Stage IV",
  Year_DX %in% 2010:2015,                          "Unknown",
  # 2016-2017 7th Edition Recode
  Year_DX %in% 2016:2017 & Stage_Raw_Code == "0",  "Stage 0",
  Year_DX %in% 2016:2017 & Stage_Raw_Code == "I",  "Stage I",
  Year_DX %in% 2016:2017 & Stage_Raw_Code %in% c("II", "IIA", "IIB", "IIC"), "Stage II",
  Year_DX %in% 2016:2017 & Stage_Raw_Code %in% c("III", "IIIA", "IIIB", "IIIC"), "Stage III",
  Year_DX %in% 2016:2017 & Stage_Raw_Code %in% c("IV", "IVA", "IVB"), "Stage IV",
  Year_DX %in% 2016:2017,                          "Unknown",
  # 2018-2022 EOD 2018
  Year_DX >= 2018 & Stage_Raw_Code == "0",         "Stage 0",
  Year_DX >= 2018 & Stage_Raw_Code == "1",         "Stage I",
  Year_DX >= 2018 & Stage_Raw_Code %in% c("2A", "2B", "2C"), "Stage II",
  Year_DX >= 2018 & Stage_Raw_Code %in% c("3", "3A", "3B", "3C"), "Stage III",
  Year_DX >= 2018 & Stage_Raw_Code %in% c("4", "4A", "4B", "4C"), "Stage IV",
  default = "Unknown"
)]

# Save stage mapping audit table before Stage 0 exclusion
stage_map_sum <- dt[, .(N = .N), by = .(Stage_Source, Stage_Detail)][order(Stage_Source, Stage_Detail)]
fwrite(stage_map_sum, "results/r2_stage_mapping_summary.csv")

prev_rec <- nrow(dt); prev_pat <- uniqueN(dt$Patient_ID)
dt <- dt[Stage_Detail != "Stage 0"]
att_rows[[length(att_rows) + 1]] <- data.table(
  Step = "Exclude non-invasive AJCC/EOD Stage 0 (Tis) lesions (diagnosis-eligible invasive cohort)",
  Records = nrow(dt), Patients = uniqueN(dt$Patient_ID),
  Excluded_Records = prev_rec - nrow(dt), Excluded_Patients = prev_pat - uniqueN(dt$Patient_ID)
)

# ------------------------------------------------------------------------------
# Code covariates, outcomes, and metastasis indicators on full diagnosis-eligible cohort
# ------------------------------------------------------------------------------
dt[, EOCRC := as.integer(Age_Num < 50)]
dt[, Age_Group := factor(ifelse(EOCRC == 1, "Early-Onset (<50)", "Late-Onset (>=50)"),
                         levels = c("Late-Onset (>=50)", "Early-Onset (<50)"))]
dt[, Year_Group := factor(fcase(
  Year_DX <= 2005, "2000-2005",
  Year_DX <= 2010, "2006-2010",
  Year_DX <= 2015, "2011-2015",
  default = "2016-2022"
), levels = c("2000-2005", "2006-2010", "2011-2015", "2016-2022"))]

dt[, Sex := factor(Sex, levels = c("Female", "Male"))]

dt[, Race := factor(fcase(
  `Race and origin recode (NHW, NHB, NHAIAN, NHAPI, Hispanic)` == "Non-Hispanic White", "Non-Hispanic White",
  `Race and origin recode (NHW, NHB, NHAIAN, NHAPI, Hispanic)` == "Non-Hispanic Black", "Non-Hispanic Black",
  `Race and origin recode (NHW, NHB, NHAIAN, NHAPI, Hispanic)` == "Hispanic (All Races)", "Hispanic",
  `Race and origin recode (NHW, NHB, NHAIAN, NHAPI, Hispanic)` == "Non-Hispanic Asian or Pacific Islander", "Asian/PI",
  default = "Other/Unknown"
), levels = c("Non-Hispanic White", "Non-Hispanic Black", "Hispanic", "Asian/PI", "Other/Unknown"))]

dt[, Subsite := factor(fcase(
  grepl("^C18\\.[234]", `Primary Site - labeled`), "Right colon",
  grepl("^C18\\.[567]", `Primary Site - labeled`), "Left colon",
  grepl("^C19\\.9|^C20\\.9", `Primary Site - labeled`), "Rectum",
  default = NA_character_
), levels = c("Right colon", "Left colon", "Rectum"))]
stopifnot(all(!is.na(dt$Subsite)))

dt[, Histology := factor(ifelse(`Histologic Type ICD-O-3` %in% c("8480", "8481", "8490"),
                                "Mucinous/Signet ring", "Classic adenocarcinoma"),
                         levels = c("Classic adenocarcinoma", "Mucinous/Signet ring"))]

dt[, Grade := factor(fcase(
  Year_DX <= 2017 & grepl("Grade I|Grade II", `Grade Recode (thru 2017)`), "Well/Moderate",
  Year_DX <= 2017 & grepl("Grade III|Grade IV", `Grade Recode (thru 2017)`), "Poor/Undifferentiated",
  Year_DX >= 2018 & `Derived Summary Grade 2018 (2018+)` %in% c("1", "2"), "Well/Moderate",
  Year_DX >= 2018 & `Derived Summary Grade 2018 (2018+)` %in% c("3", "4"), "Poor/Undifferentiated",
  default = "Unknown"
), levels = c("Well/Moderate", "Poor/Undifferentiated", "Unknown"))]

dt[, Stage_Group := factor(fcase(
  Stage_Detail %in% c("Stage I", "Stage II", "Stage III", "Localized (2000-2003)", "Regional (2000-2003)"), "Non-metastatic (Stage I-III / Loc-Reg)",
  Stage_Detail == "Stage IV", "Stage IV",
  default = "Unknown"
), levels = c("Non-metastatic (Stage I-III / Loc-Reg)", "Stage IV", "Unknown"))]

dt[, Stage := factor(Stage_Detail,
                     levels = c("Stage I", "Stage II", "Stage III",
                                "Localized (2000-2003)", "Regional (2000-2003)",
                                "Stage IV", "Unknown"))]

# Post-diagnosis treatment variables (used ONLY in secondary sensitivity comparison)
dt[, Surgery := factor(ifelse(`Reason no cancer-directed surgery` == "Surgery performed",
                              "Yes", "No/Unknown"), levels = c("No/Unknown", "Yes"))]
dt[, Chemo := factor(ifelse(`Chemotherapy recode (yes, no/unk)` == "Yes",
                            "Yes", "No/Unknown"), levels = c("No/Unknown", "Yes"))]
dt[, Radiation := factor(ifelse(grepl("Beam radiation|Radioactive|Combination|Radioisotopes|Radiation, NOS", `Radiation recode`),
                                "Yes", "No/Unknown"), levels = c("No/Unknown", "Yes"))]

ln_num <- suppressWarnings(as.numeric(dt[["Regional nodes examined (1988+)"]]))
dt[, LN_Examined := factor(fcase(
  `Regional nodes examined (1988+)` == "00" | (!is.na(ln_num) & ln_num == 0), "0 nodes",
  !is.na(ln_num) & ln_num >= 1 & ln_num < 12, "<12 nodes",
  !is.na(ln_num) & ln_num >= 12 & ln_num <= 90, ">=12 nodes",
  default = "Unknown"
), levels = c(">=12 nodes", "<12 nodes", "0 nodes", "Unknown"))]

dt[, CEA := factor(fcase(
  grepl("Negative|normal", `CEA Pretreatment Interpretation Recode (2010+)`, ignore.case = TRUE), "Normal",
  grepl("Positive|elevated", `CEA Pretreatment Interpretation Recode (2010+)`, ignore.case = TRUE), "Elevated",
  default = "Unknown/Not documented"
), levels = c("Normal", "Elevated", "Unknown/Not documented"))]

# Three-state competing-risk death coding (reconciles exactly with all-cause mortality)
dt[, OS_Status := as.integer(`Vital status recode (study cutoff used)` == "Dead")]
dt[, CSS_Status := as.integer(`SEER cause-specific death classification` == "Dead (attributable to this cancer dx)")]
dt[, OCM_Status := as.integer(`SEER other cause of death classification` == "Dead (attributable to causes other than this cancer dx)")]
dt[, UnkCOD_Status := as.integer(`SEER cause-specific death classification` == "Dead (missing/unknown COD)")]
dt[, Comp_Risk_Status3 := fcase(
  OS_Status == 0L, 0L,
  CSS_Status == 1L, 1L,
  OCM_Status == 1L, 2L,
  UnkCOD_Status == 1L, 3L,
  default = 3L
)]
# Strict mathematical reconciliation check
stopifnot(all((dt$Comp_Risk_Status3 > 0L) == (dt$OS_Status == 1L)))
stopifnot(all(dt$CSS_Status + dt$OCM_Status + dt$UnkCOD_Status == dt$OS_Status))

# Metastasis coding (explicit handling of Yes / No / Unknown for 2010-2022)
code_met <- function(x) fcase(x == "Yes", 1L, x == "No", 0L, default = NA_integer_)
dt[, `:=`(
  Met_Liver_Raw = code_met(`SEER Combined Mets at DX-liver (2010+)`),
  Met_Lung_Raw  = code_met(`SEER Combined Mets at DX-lung (2010+)`),
  Met_Bone_Raw  = code_met(`SEER Combined Mets at DX-bone (2010+)`),
  Met_Brain_Raw = code_met(`SEER Combined Mets at DX-brain (2010+)`)
)]
dt[, `:=`(
  Met_Liver = as.integer(Met_Liver_Raw == 1L & !is.na(Met_Liver_Raw)),
  Met_Lung  = as.integer(Met_Lung_Raw == 1L & !is.na(Met_Lung_Raw)),
  Met_Bone  = as.integer(Met_Bone_Raw == 1L & !is.na(Met_Bone_Raw)),
  Met_Brain = as.integer(Met_Brain_Raw == 1L & !is.na(Met_Brain_Raw))
)]
dt[, Met_Organs_Count := Met_Liver + Met_Lung + Met_Bone + Met_Brain]
dt[, Any_Site_Unknown := as.integer(is.na(Met_Liver_Raw) | is.na(Met_Lung_Raw) | is.na(Met_Bone_Raw) | is.na(Met_Brain_Raw))]
dt[, Any_Mets := as.integer(Stage_Detail == "Stage IV" | Met_Organs_Count >= 1L)]
dt[, Multiple_Mets := as.integer(Met_Organs_Count >= 2L)]
# Strict isolated definitions: index site = Yes AND the other 3 recorded sites explicitly = No
dt[, Isolated_Liver_Strict := as.integer(Met_Liver_Raw == 1L & Met_Lung_Raw == 0L & Met_Bone_Raw == 0L & Met_Brain_Raw == 0L)]
dt[, Isolated_Lung_Strict  := as.integer(Met_Lung_Raw == 1L & Met_Liver_Raw == 0L & Met_Bone_Raw == 0L & Met_Brain_Raw == 0L)]
dt[is.na(Isolated_Liver_Strict), Isolated_Liver_Strict := 0L]
dt[is.na(Isolated_Lung_Strict),  Isolated_Lung_Strict  := 0L]
# Also keep lenient isolated (other 3 != Yes) for sensitivity transparency
dt[, Isolated_Liver_Lenient := as.integer(Met_Liver == 1L & Met_Organs_Count == 1L)]
dt[, Isolated_Lung_Lenient  := as.integer(Met_Lung == 1L & Met_Organs_Count == 1L)]

# ------------------------------------------------------------------------------
# Save Diagnosis-Eligible Invasive Cohort & 2010-2022 Synchronous Metastasis Cohort
# (Retains valid 0-month follow-up per R1.1d!)
# ------------------------------------------------------------------------------
saveRDS(dt, "data/r2_cohort_all_diag.rds")

dt_mod_diag <- dt[Year_DX >= 2010]
saveRDS(dt_mod_diag, "data/r2_cohort_modern_diag.rds")

# Breakdown of valid 0-month records in the diagnosis-eligible invasive cohort
zero_dt <- dt[Survival_Months_Raw == 0]
zero_break <- zero_dt[, .(
  N = .N,
  EOCRC_N = sum(EOCRC == 1),
  LOCRC_N = sum(EOCRC == 0),
  Deaths = sum(OS_Status == 1),
  Alive_Censored = sum(OS_Status == 0),
  Stage_NonMet = sum(Stage_Group == "Non-metastatic (Stage I-III / Loc-Reg)"),
  Stage_IV = sum(Stage_Group == "Stage IV"),
  Stage_Unk = sum(Stage_Group == "Unknown")
), by = .(`Survival months flag`)]
fwrite(zero_break, "results/r2_zero_month_breakdown.csv")

# Sensitivity survival cohort retaining valid 0-month cases (0.5-month continuity correction)
dt_iii_zero <- copy(dt[Stage_Group == "Non-metastatic (Stage I-III / Loc-Reg)"])
dt_iii_zero[, Survival_Months := ifelse(Survival_Months_Raw == 0, 0.5, Survival_Months_Raw)]
saveRDS(dt_iii_zero, "data/r2_cohort_iii_with_zero.rds")

# ------------------------------------------------------------------------------
# Step 6: Primary survival analytic cohorts (Survival_Months > 0)
# ------------------------------------------------------------------------------
prev_rec <- nrow(dt); prev_pat <- uniqueN(dt$Patient_ID)
dt_surv <- dt[Survival_Months_Raw > 0]
dt_surv[, Survival_Months := Survival_Months_Raw]
att_rows[[length(att_rows) + 1]] <- data.table(
  Step = "Valid survival follow-up > 0 months (all-stage survival cohort)",
  Records = nrow(dt_surv), Patients = uniqueN(dt_surv$Patient_ID),
  Excluded_Records = prev_rec - nrow(dt_surv), Excluded_Patients = prev_pat - uniqueN(dt_surv$Patient_ID)
)

dt_iii <- dt_surv[Stage_Group == "Non-metastatic (Stage I-III / Loc-Reg)"]
dt_iv  <- dt_surv[Stage_Group == "Stage IV"]
dt_unk <- dt_surv[Stage_Group == "Unknown"]
dt_known14 <- dt_surv[Stage_Group != "Unknown"]


saveRDS(dt_surv,    "data/r2_cohort_surv_all.rds")
saveRDS(dt_iii,     "data/r2_cohort_iii.rds")
saveRDS(dt_iv,      "data/r2_cohort_iv.rds")
saveRDS(dt_known14, "data/r2_cohort_known14.rds")

att_rows[[length(att_rows) + 1]] <- data.table(
  Step = "Primary survival cohort: Non-metastatic Stage I-III (2004-2022 AJCC/EOD I-III + 2000-2003 Localized/Regional)",
  Records = nrow(dt_iii), Patients = uniqueN(dt_iii$Patient_ID),
  Excluded_Records = nrow(dt_surv) - nrow(dt_iii), Excluded_Patients = uniqueN(dt_surv$Patient_ID) - uniqueN(dt_iii$Patient_ID)
)
att_rows[[length(att_rows) + 1]] <- data.table(
  Step = "Secondary set: Stage IV (survival > 0 months)",
  Records = nrow(dt_iv), Patients = uniqueN(dt_iv$Patient_ID),
  Excluded_Records = 0L, Excluded_Patients = 0L
)
att_rows[[length(att_rows) + 1]] <- data.table(
  Step = "Unknown stage (survival > 0 months; excluded from known-stage models)",
  Records = nrow(dt_unk), Patients = uniqueN(dt_unk$Patient_ID),
  Excluded_Records = 0L, Excluded_Patients = 0L
)
att_rows[[length(att_rows) + 1]] <- data.table(
  Step = "Diagnosis-eligible synchronous metastasis cohort: 2010-2022 (all invasive stages, incl. valid 0-month follow-up)",
  Records = nrow(dt_mod_diag), Patients = uniqueN(dt_mod_diag$Patient_ID),
  Excluded_Records = 0L, Excluded_Patients = 0L
)

att <- rbindlist(att_rows)
att[, Retention_Pct := round(Records / n0_rec * 100, 2)]
fwrite(att, "results/r2_tableS1_attrition.csv")

# Cohort counts summary
mk_cnt <- function(d, label) {
  data.table(Set = label, Group = c("EOCRC", "LOCRC", "Total"),
             N = c(sum(d$EOCRC == 1), sum(d$EOCRC == 0), nrow(d)))
}
counts <- rbind(
  mk_cnt(dt, "Diagnosis-eligible invasive adult cohort (incl. valid 0-mo)"),
  mk_cnt(dt_mod_diag, "Modern metastasis cohort 2010-2022 (diagnosis-eligible)"),
  mk_cnt(dt_surv, "All-stage survival cohort (>0 mo, incl. unknown stage)"),
  mk_cnt(dt_known14, "Known Stage I-IV survival cohort (>0 mo, excl. unknown stage)"),
  mk_cnt(dt_iii, "Primary non-metastatic survival cohort (>0 mo)"),
  mk_cnt(dt_iii[Year_DX >= 2004], "Strict AJCC/EOD Stage I-III (2004-2022, >0 mo)"),
  mk_cnt(dt_iii_zero, "Non-metastatic survival cohort incl. valid 0-mo (0.5-mo corr)"),
  mk_cnt(dt_iv, "Stage IV survival cohort (>0 mo)")
)
fwrite(counts, "results/r2_cohort_counts.csv")

# Missingness / unknown categories table for Stage I-III primary cohort
miss_tab <- rbind(
  data.table(Variable = "Race/ethnicity", Category = "Other/Unknown",
             N = sum(dt_iii$Race == "Other/Unknown"), Pct = mean(dt_iii$Race == "Other/Unknown") * 100),
  data.table(Variable = "Tumor grade", Category = "Unknown",
             N = sum(dt_iii$Grade == "Unknown"), Pct = mean(dt_iii$Grade == "Unknown") * 100),
  data.table(Variable = "Primary surgery", Category = "No or unknown",
             N = sum(dt_iii$Surgery == "No/Unknown"), Pct = mean(dt_iii$Surgery == "No/Unknown") * 100),
  data.table(Variable = "Chemotherapy (SEER documented)", Category = "Yes",
             N = sum(dt_iii$Chemo == "Yes"), Pct = mean(dt_iii$Chemo == "Yes") * 100),
  data.table(Variable = "Chemotherapy (SEER documented)", Category = "No or unknown",
             N = sum(dt_iii$Chemo == "No/Unknown"), Pct = mean(dt_iii$Chemo == "No/Unknown") * 100),
  data.table(Variable = "Radiotherapy (SEER documented)", Category = "Yes",
             N = sum(dt_iii$Radiation == "Yes"), Pct = mean(dt_iii$Radiation == "Yes") * 100),
  data.table(Variable = "Radiotherapy (SEER documented)", Category = "No or unknown",
             N = sum(dt_iii$Radiation == "No/Unknown"), Pct = mean(dt_iii$Radiation == "No/Unknown") * 100),
  data.table(Variable = "Examined lymph nodes", Category = "Unknown",
             N = sum(dt_iii$LN_Examined == "Unknown"), Pct = mean(dt_iii$LN_Examined == "Unknown") * 100),
  data.table(Variable = "Cause of death (among all patients)", Category = "Dead (missing/unknown COD)",
             N = sum(dt_iii$UnkCOD_Status == 1), Pct = mean(dt_iii$UnkCOD_Status == 1) * 100),
  data.table(Variable = "Cause of death (among all deaths)", Category = "Dead (missing/unknown COD)",
             N = sum(dt_iii$UnkCOD_Status == 1), Pct = sum(dt_iii$UnkCOD_Status == 1) / sum(dt_iii$OS_Status == 1) * 100)
)
miss_tab[, Pct := round(Pct, 2)]
fwrite(miss_tab, "results/r2_missingness.csv")

cat("\n=== Attrition Table ===\n"); print(att)
cat("\n=== Cohort Counts ===\n"); print(counts)
cat("\n=== Zero-month Breakdown ===\n"); print(zero_break)
cat("\n=== Stage Detail in Primary Non-metastatic Cohort ===\n")
print(table(dt_iii$Stage, dt_iii$Age_Group))
cat("\n=== Death Coding in Primary Non-metastatic Cohort ===\n")
print(table(Comp_Risk_Status3 = dt_iii$Comp_Risk_Status3, Age_Group = dt_iii$Age_Group))
cat("\nr2_01_cohort_from_raw.R completed successfully.\n")
