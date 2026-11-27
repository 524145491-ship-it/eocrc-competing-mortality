# Competing Mortality and the Early-Onset Colorectal Cancer Survival Paradox

Analysis, figure generation, and table construction scripts for:

> **Competing mortality and the early onset colorectal cancer survival paradox in a population based cohort with exploratory molecular triangulation**  
> Yaping Wang, Yuqi Zhou, Qin Tan, Tingting Han, Zhaochen Sun\*  
> Department of Hematology and Oncology, 904 Hospital of People's Liberation Army Joint Logistic Support Force, Wuxi, Jiangsu, China  
> \*Corresponding author: Zhaochen Sun, MD (A524145491@outlook.com)

---

## Overview

This repository provides the complete, self-contained R analysis pipeline supporting the revised manuscript:

1. **SEER 22 Research Plus (2000–2022, November 2024 submission; follow-up cutoff December 31, 2022)**:
   - Transparent end-to-end cohort reconstruction from the 8 anatomical subsite SEER\*Stat extracts (`C18.2`–`C18.7`, `C19.9`, `C20.9`).
   - Harmonized staging across AJCC 6th edition (2004–2009), AJCC 7th edition (2010–2015, 2016–2017), EOD 2018 (2018–2022), and explicit Summary-era staging (2000–2003), excluding non-invasive Stage 0 (Tis) lesions and DCO/autopsy-only records.
   - Baseline-standardized primary inverse probability of treatment weighting (IPTW) without conditioning on post-diagnosis treatment (plus treatment-adjusted secondary sensitivity weighting).
   - Synchronous organ-specific metastasis analysis (2010–2022 diagnosis-eligibility cohort retaining valid 0-month survival cases) across both all diagnosed patients and M1 patients, plus continuous-age restricted cubic splines (RCS).
   - Long-term overall survival (OS), colorectal cancer-specific survival (CSS), time-varying Cox hazards, continuous-age survival splines, restricted mean survival time (RMST), and dynamic conditional survival.
   - Three-state competing-risk decomposition (colorectal cancer-specific mortality [CCSM], other-cause mortality [OCM], and missing/unknown cause of death) with exact all-cause mortality reconciliation, cause-specific Cox models, Fine-Gray subdistribution hazard models, subgroup analyses, E-values, and sensitivity analyses.
2. **Exploratory Molecular Triangulation (TCGA-COAD/READ and ICGC-COCA-CN)**:
   - Stage-adjusted transcriptional program scores (explicit 4-level AJCC stage adjustment I–IV) and M1 odds in TCGA-COAD/READ.
   - Explicit M0 / M1 / Unknown coding and 7-gene somatic driver mutation comparisons (unadjusted Fisher exact OR with Benjamini-Hochberg FDR) in ICGC-COCA-CN.

---

## Data Availability & Directory Setup

**No individual-level patient data are distributed in this repository.**

- **SEER 22 Research Plus**: Qualified investigators can request access directly from the NCI Surveillance, Epidemiology, and End Results (SEER) Program (https://seer.cancer.gov/data/access.html) under the SEER Research Data Agreement.
- **TCGA-COAD / TCGA-READ**: Publicly available via the NCI Genomic Data Commons (GDC; https://portal.gdc.cancer.gov/).
- **ICGC-COCA-CN**: Publicly available via the ICGC Data Portal / ICGC-ARGO.

Before running the pipeline, place the locally downloaded raw data files under `data/` (or set the environment variables `SEER_DATA_DIR`, `TCGA_DATA_DIR`, and `ICGC_DATA_DIR`):

```text
data/
├── seer/                         # 8 raw SEER*Stat site CSV extracts (C18.2-C18.7, C19.9, C20.9)
├── tcga/
│   ├── coad_clinical.csv         # TCGA-COAD clinical metadata
│   ├── read_clinical.csv         # TCGA-READ clinical metadata
│   ├── coad_tpms01A_log2.txt     # TCGA-COAD log2(TPM+1) primary tumor expression matrix
│   └── read_tpms01A_log2.txt     # TCGA-READ log2(TPM+1) primary tumor expression matrix
└── icgc/
    ├── donor_COCA-CN.csv         # ICGC-COCA-CN donor clinical table
    └── ssm_open_COCA-CN.csv      # ICGC-COCA-CN open somatic mutation table
```

---

## Software Requirements

Tested on **R 4.6.1** with the following CRAN packages:

```r
install.packages(c(
  "data.table", "survival", "cmprsk", "cobalt", "rms", "splines",
  "survRM2", "EValue", "ggplot2", "patchwork", "flextable", "officer"
))
```

---

## Execution Order

Run all scripts from the repository root directory:

```bash
# 1. Core statistical analyses (SEER 22 + TCGA + ICGC)
Rscript scripts/r2_01_cohort_from_raw.R
Rscript scripts/r2_02_iptw_baseline.R
Rscript scripts/r2_03_metastasis.R
Rscript scripts/r2_04_survival_rmst_cond.R
Rscript scripts/r2_05_competing_subgroups_sens.R
Rscript scripts/r2_06_tcga_icgc.R

# 2. Publication figures (Figures 1-5 & Supplemental Figures 1-5; PNG + vector cairo_pdf)
Rscript scripts/r2_refresh_cairo_pdfs.R

# 3. Publication Word tables (Tables 1-2 & Supplemental Tables 1-13)
Rscript scripts/r2_build_tables.R
```

---

## Script Inventory

| Script | Description |
| --- | --- |
| `scripts/r2_01_cohort_from_raw.R` | Cohort reconstruction from 8 raw SEER 22 CSV files, harmonized staging, 3-state cause-of-death coding, and attrition table |
| `scripts/r2_02_iptw_baseline.R` | Primary baseline-only IPTW, secondary treatment-adjusted IPTW, covariate balance (SMDs), and propensity overlap |
| `scripts/r2_03_metastasis.R` | Synchronous metastasis across all diagnosed patients and within M1 disease (2010–2022), plus continuous-age RCS |
| `scripts/r2_04_survival_rmst_cond.R` | Weighted OS/CSS, time-varying Cox models, continuous-age survival splines, 5-/10-year RMST, conditional survival, and 0-month sensitivity |
| `scripts/r2_05_competing_subgroups_sens.R` | Three-state competing-risk CIF decomposition, cause-specific Cox, Fine-Gray models, subgroup analyses, E-values, and sensitivity checks |
| `scripts/r2_06_tcga_icgc.R` | Exploratory TCGA-COAD/READ (4-level stage-adjusted transcriptional programs & M1) and ICGC-COCA-CN (explicit M-status & 7 driver genes) |
| `scripts/plot_theme.R` | Standalone `ggplot2` publication theme, `patchwork` panel composition, and figure export helpers |
| `scripts/r2_fig1_cohort_balance.R` | Figure 1: Cohort attrition schematic and IPTW Love plot |
| `scripts/r2_fig2_metastasis.R` | Figure 2: Synchronous metastasis prevalence, M1 organ tropism, and continuous-age RCS |
| `scripts/r2_fig3_survival.R` | Figure 3: Weighted OS/CSS Kaplan-Meier curves, time-varying HRs, and RMST |
| `scripts/r2_fig4_age_rcs.R` | Figure 4: Continuous-age OS and CSS restricted cubic spline curves |
| `scripts/r2_fig5_competing_risks.R` | Figure 5: Weighted competing-risk CIF curves, absolute risk differences, and Fine-Gray sdHRs |
| `scripts/r2_supp_figs_1to4.R` | Supplemental Figures 1–4: Propensity score overlap, Schoenfeld residuals, conditional survival, and subgroup forest plot |
| `scripts/r2_figS5_molecular.R` | Supplemental Figure 5: Exploratory TCGA and ICGC molecular comparisons |
| `scripts/r2_refresh_cairo_pdfs.R` | Batch runner exporting all 10 figures as 300-DPI PNG and vector `cairo_pdf` |
| `scripts/r2_build_tables.R` | Automated generation of Tables 1–2 and Supplemental Tables 1–13 as formatted Word three-line tables |
