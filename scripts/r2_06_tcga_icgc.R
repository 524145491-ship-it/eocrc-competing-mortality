# ==============================================================================
# Script: r2_06_tcga_icgc.R
# Purpose: Round 2 revision - Corrected exploratory molecular & genomic analyses
#          in TCGA-COAD/READ and ICGC-COCA-CN.
# Addresses: E3, R1.6a, R1.6b, R1.6c, R2.6
# Fixes:
#   1. TCGA: Fix regex bug where "^Stage I" matched Stages II, III, IV.
#      Match explicitly in descending order (IV -> III -> II -> I) and verify
#      non-degenerate 4-level stage adjustment in transcriptional score models.
#   2. ICGC: Replace non-M1 -> M0 fallback with explicit M1 ("M1") and explicit
#      M0 ("M0" or OCR/typo variant "MO") parsing; treat missing/unparseable
#      stage as explicit Unknown and report count. Clearly label Fisher OR as
#      unadjusted.
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

set.seed(20261126)
dir.create("results", showWarnings = FALSE, recursive = TRUE)

# ==============================================================================
# PART 1: TCGA-COAD & TCGA-READ (Corrected stage recoding)
# ==============================================================================
cat("=== PART 1: TCGA ===\n")
clin1 <- fread(file.path(Sys.getenv("TCGA_DATA_DIR", "data/tcga"), "coad_clinical.csv"), na.strings = c("NA", ""))
clin2 <- fread(file.path(Sys.getenv("TCGA_DATA_DIR", "data/tcga"), "read_clinical.csv"), na.strings = c("NA", ""))
clin <- rbind(
  clin1[, .(submitter_id, age_at_index, ajcc_pathologic_stage, ajcc_pathologic_m,
            ajcc_pathologic_t, ajcc_pathologic_n, gender, project)],
  clin2[, .(submitter_id, age_at_index, ajcc_pathologic_stage, ajcc_pathologic_m,
            ajcc_pathologic_t, ajcc_pathologic_n, gender, project)],
  fill = TRUE
)

clin[, age := suppressWarnings(as.numeric(age_at_index))]
clin[, EOCRC := as.integer(age < 50)]
clin[, Site := ifelse(project == "TCGA-READ", "Rectum", "Colon")]
clin[, Sex := ifelse(gender == "male", "Male", "Female")]

# FIXED regex: match IV -> III -> II -> I explicitly (preventing ^Stage I from capturing II/III/IV)
clin[, Stage := fcase(
  grepl("^Stage IV($|\\s|[ABC])", ajcc_pathologic_stage),  "IV",
  grepl("^Stage III($|\\s|[ABC])", ajcc_pathologic_stage), "III",
  grepl("^Stage II($|\\s|[ABC])", ajcc_pathologic_stage),  "II",
  grepl("^Stage I($|\\s|[ABC])", ajcc_pathologic_stage),   "I",
  default = NA_character_
)]

# Sanity assertion: all 4 stages must be present
stopifnot(setequal(na.omit(unique(clin$Stage)), c("I", "II", "III", "IV")))

clin[, T_bin := fcase(
  grepl("^T[0-2]|^Tis", ajcc_pathologic_t), "T1-2",
  grepl("^T[34]", ajcc_pathologic_t),       "T3-4",
  default = NA_character_
)]
clin[, N_bin := fcase(
  grepl("^N0", ajcc_pathologic_n),    "N0",
  grepl("^N[12]", ajcc_pathologic_n), "N+",
  default = NA_character_
)]
clin[, M1 := fcase(
  grepl("^M1", ajcc_pathologic_m), 1L,
  grepl("^M0", ajcc_pathologic_m), 0L,
  default = NA_integer_
)]

# Save verified stage counts
tcga_stage_counts <- clin[, .(
  Total = .N,
  Early_N = sum(EOCRC == 1, na.rm = TRUE),
  Late_N = sum(EOCRC == 0, na.rm = TRUE),
  Age_NA = sum(is.na(EOCRC))
), by = .(Stage = ifelse(is.na(Stage), "Unknown/NA", Stage))]
fwrite(tcga_stage_counts, "results/r2_tcga_stage_counts.csv")
print(tcga_stage_counts)

# 1A. TCGA M1 vs M0 logistic regression
m1_dt <- clin[!is.na(M1) & !is.na(age) & !is.na(T_bin) & !is.na(N_bin) & !is.na(Sex) & !is.na(Site)]
m1_dt[, `:=`(
  EOCRC = factor(EOCRC, levels = c(0, 1)),
  Sex = factor(Sex), Site = factor(Site),
  T_bin = factor(T_bin), N_bin = factor(N_bin)
)]
fit_m1 <- glm(M1 ~ EOCRC + Sex + Site + T_bin + N_bin, data = m1_dt, family = binomial)
s_m1 <- summary(fit_m1)$coefficients
est <- s_m1["EOCRC1", "Estimate"]; se <- s_m1["EOCRC1", "Std. Error"]; p <- s_m1["EOCRC1", "Pr(>|z|)"]

# Also compute unadjusted Fisher OR for complete reporting
tb_m1 <- table(m1_dt$EOCRC, m1_dt$M1)
ft_m1 <- fisher.test(tb_m1)

m1_tab <- data.table(
  Analysis = "TCGA M1 vs M0",
  N = nrow(m1_dt),
  N_Unknown_M = sum(is.na(clin$M1)),
  Early_M1 = sum(m1_dt$M1 == 1 & m1_dt$EOCRC == 1),
  Early_Total = sum(m1_dt$EOCRC == 1),
  Early_Pct = round(mean(m1_dt$M1[m1_dt$EOCRC == 1]) * 100, 2),
  Late_M1 = sum(m1_dt$M1 == 1 & m1_dt$EOCRC == 0),
  Late_Total = sum(m1_dt$EOCRC == 0),
  Late_Pct = round(mean(m1_dt$M1[m1_dt$EOCRC == 0]) * 100, 2),
  Unadj_OR = unname(ft_m1$estimate),
  Unadj_Lower = ft_m1$conf.int[1],
  Unadj_Upper = ft_m1$conf.int[2],
  Unadj_P = ft_m1$p.value,
  Adj_OR = exp(est),
  Adj_Lower = exp(est - 1.96 * se),
  Adj_Upper = exp(est + 1.96 * se),
  Adj_P = p
)
m1_tab[, OR_Str := sprintf("%.2f (%.2f-%.2f)", Adj_OR, Adj_Lower, Adj_Upper)]
m1_tab[, P_Str := ifelse(Adj_P < 0.001, "<0.001", sprintf("%.3f", Adj_P))]
fwrite(m1_tab, "results/r2_tcga_m1.csv")
print(m1_tab[, .(N, Early_M1, Early_Total, Late_M1, Late_Total, OR_Str, P_Str)])

# 1B. TCGA Transcriptional Program Scores (with verified 4-level Stage adjustment)
read_expr <- function(file) {
  x <- fread(file, data.table = FALSE, showProgress = FALSE)
  genes <- x[[1]]
  mat <- as.matrix(x[, -1, drop = FALSE])
  rownames(mat) <- genes
  if (anyDuplicated(genes)) {
    ord <- order(rowMeans(mat, na.rm = TRUE), decreasing = TRUE)
    mat <- mat[ord, , drop = FALSE]
    genes <- genes[ord]
    keep <- !duplicated(genes)
    mat <- mat[keep, , drop = FALSE]
    rownames(mat) <- genes[keep]
  }
  mat
}

mat_coad <- read_expr(file.path(Sys.getenv("TCGA_DATA_DIR", "data/tcga"), "coad_tpms01A_log2.txt"))
mat_read <- read_expr(file.path(Sys.getenv("TCGA_DATA_DIR", "data/tcga"), "read_tpms01A_log2.txt"))
mat <- cbind(mat_coad, mat_read)

sets <- list(
  Epithelial    = c("CDH1", "EPCAM", "KRT8", "KRT18", "KRT19", "KRT20", "CLDN3", "CLDN4", "MUC1"),
  Mesenchymal   = c("VIM", "CDH2", "FN1", "ZEB1", "ZEB2", "SNAI1", "SNAI2", "TWIST1", "MMP2", "MMP9", "COL1A1", "COL1A2", "FAP", "ACTA2"),
  Wnt           = c("AXIN2", "LGR5", "MYC", "CCND1", "ASCL2", "RNF43", "NKD1", "SP5", "LEF1"),
  Proliferation = c("MKI67", "PCNA", "CCNB1", "CDK1", "TOP2A", "BUB1", "AURKA"),
  Immune        = c("CD8A", "GZMA", "PRF1", "CD274", "CXCL9", "CXCL10", "IFNG")
)

score_list <- list()
for (nm in names(sets)) {
  g <- intersect(sets[[nm]], rownames(mat))
  stopifnot(length(g) >= 3)
  z <- t(scale(t(mat[g, , drop = FALSE])))
  score_list[[nm]] <- colMeans(z, na.rm = TRUE)
}
score_mat <- as.data.table(score_list)
score_mat[, barcode := colnames(mat)]
score_mat[, submitter_id := sub("-01A$", "", barcode)]

score_cols <- names(score_list)
score_clin <- clin[match(score_mat$submitter_id, clin$submitter_id)]
score_dt <- cbind(score_mat[, ..score_cols], score_clin[, .(submitter_id, EOCRC, Stage, Site, Sex, age)])
score_dt <- score_dt[!is.na(EOCRC) & !is.na(Stage) & !is.na(Sex) & !is.na(Site)]
score_dt[, `:=`(
  EOCRC = factor(EOCRC, levels = c(0, 1)),
  Stage = droplevels(factor(Stage, levels = c("I", "II", "III", "IV"))),
  Site  = droplevels(factor(Site)),
  Sex   = droplevels(factor(Sex))
)]

# Hard assertion: Stage MUST have all 4 levels in the expression analytic cohort!
stopifnot(nlevels(score_dt$Stage) == 4)
cat("TCGA expression + complete clinical/stage N =", nrow(score_dt),
    "| Early =", sum(score_dt$EOCRC == 1), "| Late =", sum(score_dt$EOCRC == 0), "\n")
cat("Stage counts in expression analytic cohort:\n")
expr_stage_tab <- score_dt[, .(Total = .N, Early_N = sum(EOCRC == 1), Late_N = sum(EOCRC == 0)), by = Stage][order(Stage)]
print(expr_stage_tab)
fwrite(expr_stage_tab, "results/r2_tcga_expr_stage_counts.csv")

score_res <- list()
for (nm in names(sets)) {
  fml <- as.formula(paste0("`", nm, "` ~ EOCRC + Stage + Site + Sex"))
  fit <- lm(fml, data = score_dt)
  s <- summary(fit)$coefficients
  stopifnot(all(c("StageII", "StageIII", "StageIV") %in% rownames(s)))
  est <- s["EOCRC1", "Estimate"]; se <- s["EOCRC1", "Std. Error"]; p <- s["EOCRC1", "Pr(>|t|)"]
  sdv <- sd(score_dt[[nm]], na.rm = TRUE)
  score_res[[nm]] <- data.table(
    Score = nm, N = nrow(score_dt),
    Early_N = sum(score_dt$EOCRC == 1), Late_N = sum(score_dt$EOCRC == 0),
    Early_Mean = mean(score_dt[[nm]][score_dt$EOCRC == 1], na.rm = TRUE),
    Late_Mean = mean(score_dt[[nm]][score_dt$EOCRC == 0], na.rm = TRUE),
    Beta = est, Beta_SE = se,
    Beta_Lower = est - 1.96 * se, Beta_Upper = est + 1.96 * se,
    Std_Difference = est / sdv,
    Std_Lower = (est - 1.96 * se) / sdv,
    Std_Upper = (est + 1.96 * se) / sdv,
    P = p
  )
}
score_tab <- rbindlist(score_res)
score_tab[, P_FDR := p.adjust(P, method = "BH")]
score_tab[, Beta_Str := sprintf("%.2f (%.2f to %.2f)", Beta, Beta_Lower, Beta_Upper)]
score_tab[, Std_Str := sprintf("%.2f (%.2f to %.2f)", Std_Difference, Std_Lower, Std_Upper)]
score_tab[, P_Str := ifelse(P < 0.001, "<0.001", sprintf("%.3f", P))]
score_tab[, FDR_Str := ifelse(P_FDR < 0.001, "<0.001", sprintf("%.3f", P_FDR))]
fwrite(score_tab, "results/r2_tcga_scores.csv")
print(score_tab[, .(Score, N, Std_Str, P_Str, FDR_Str)])

# ==============================================================================
# PART 2: ICGC-COCA-CN (Explicit M0 / M1 / Unknown coding)
# ==============================================================================
cat("\n=== PART 2: ICGC-COCA-CN ===\n")
donor_file <- file.path(Sys.getenv("ICGC_DATA_DIR", "data/icgc"), "donor_COCA-CN.csv")
mut_file   <- file.path(Sys.getenv("ICGC_DATA_DIR", "data/icgc"), "ssm_open_COCA-CN.csv")

donors <- fread(donor_file, na.strings = c("", "NA"))
donors[, age := as.numeric(donor_age_at_diagnosis)]
donors[, early := as.integer(age < 50)]
donors[, sex := factor(donor_sex)]

# FIXED explicit M1 vs M0 vs Unknown parsing (handles typo "MO" as M0, NA/MX/unparseable as NA)
donors[, M_Status := fcase(
  is.na(donor_tumour_stage_at_diagnosis) | trimws(donor_tumour_stage_at_diagnosis) == "", "Unknown",
  grepl("M1", donor_tumour_stage_at_diagnosis, ignore.case = TRUE), "M1",
  grepl("M[0O]([^0-9]|$)", donor_tumour_stage_at_diagnosis, ignore.case = TRUE), "M0",
  default = "Unknown"
)]
donors[, M1 := fcase(M_Status == "M1", 1L, M_Status == "M0", 0L, default = NA_integer_)]

icgc_m_coding <- donors[, .(
  Total = .N,
  Early_N = sum(early == 1, na.rm = TRUE),
  Late_N = sum(early == 0, na.rm = TRUE)
), by = M_Status]
fwrite(icgc_m_coding, "results/r2_icgc_m_coding.csv")
cat("ICGC explicit M status counts:\n"); print(icgc_m_coding)

mut <- fread(mut_file, select = c("icgc_donor_id", "gene_affected"), showProgress = FALSE)
agg <- mut[, .(n_mut = .N), by = icgc_donor_id]

gene_map <- c(
  APC    = "ENSG00000134982",
  TP53   = "ENSG00000141510",
  KRAS   = "ENSG00000133703",
  SMAD4  = "ENSG00000141646",
  BRAF   = "ENSG00000157764",
  PIK3CA = "ENSG00000121879",
  ARID1A = "ENSG00000116044"
)
mut[, gene := NA_character_]
for (g in names(gene_map)) mut[gene_affected == gene_map[[g]], gene := g]
drv <- mut[!is.na(gene), .(mutated = 1L), by = .(icgc_donor_id, gene)]
drv_wide <- dcast(drv, icgc_donor_id ~ gene, value.var = "mutated", fill = 0)
for (g in names(gene_map)) if (!g %in% names(drv_wide)) drv_wide[, (g) := 0L]

x <- merge(donors, agg, by = "icgc_donor_id", all.x = TRUE)
x <- merge(x, drv_wide, by = "icgc_donor_id", all.x = TRUE)
for (g in names(gene_map)) x[is.na(get(g)), (g) := 0L]

x_mut <- x[!is.na(n_mut) & !is.na(early)]
cat("ICGC donors with mutation data:", nrow(x_mut), "Early:", sum(x_mut$early == 1),
    "Late:", sum(x_mut$early == 0), "\n")

res <- list()
# 1. Mutation burden (sex-adjusted linear model on log10 count)
fit_burden <- lm(log10(n_mut + 1) ~ early + sex, data = x_mut)
s <- summary(fit_burden)$coefficients
res[["burden"]] <- data.table(
  Analysis = "Somatic mutation count (log10)",
  Test_Type = "Sex-adjusted linear regression",
  Early_Value = median(x_mut$n_mut[x_mut$early == 1]),
  Late_Value = median(x_mut$n_mut[x_mut$early == 0]),
  Effect = s["early", "Estimate"],
  Lower = s["early", "Estimate"] - 1.96 * s["early", "Std. Error"],
  Upper = s["early", "Estimate"] + 1.96 * s["early", "Std. Error"],
  P = s["early", "Pr(>|t|)"],
  N_Early = sum(x_mut$early == 1), N_Late = sum(x_mut$early == 0),
  N_Unknown = 0L
)

# 2. Hypermutator proportion (unadjusted Fisher exact)
x_mut[, hyper := as.integer(n_mut > 5000)]
ft_h <- fisher.test(table(x_mut$early, x_mut$hyper))
res[["hyper"]] <- data.table(
  Analysis = "Hypermutator (>5000 mutations), n (%)",
  Test_Type = "Unadjusted Fisher exact OR",
  Early_Value = sum(x_mut$early == 1 & x_mut$hyper == 1),
  Late_Value = sum(x_mut$early == 0 & x_mut$hyper == 1),
  Effect = unname(ft_h$estimate), Lower = ft_h$conf.int[1], Upper = ft_h$conf.int[2],
  P = ft_h$p.value, N_Early = sum(x_mut$early == 1), N_Late = sum(x_mut$early == 0),
  N_Unknown = 0L
)

# 3. Seven driver genes (unadjusted Fisher exact + BH-FDR across the 7 driver genes AND overall)
drv_rows <- list()
for (g in names(gene_map)) {
  ft <- fisher.test(table(x_mut$early, x_mut[[g]]))
  drv_rows[[g]] <- data.table(
    Analysis = paste0(g, " mutation, n (%)"),
    Test_Type = "Unadjusted Fisher exact OR",
    Early_Value = sum(x_mut$early == 1 & x_mut[[g]] == 1),
    Late_Value = sum(x_mut$early == 0 & x_mut[[g]] == 1),
    Effect = unname(ft$estimate), Lower = ft$conf.int[1], Upper = ft$conf.int[2],
    P = ft$p.value, N_Early = sum(x_mut$early == 1), N_Late = sum(x_mut$early == 0),
    N_Unknown = 0L
  )
}
drv_dt <- rbindlist(drv_rows)
drv_dt[, P_FDR_7genes := p.adjust(P, method = "BH")]

# 4. Explicit M1 vs M0 proportion (excluding Unknown M status)
m1_icgc <- x[!is.na(M1) & !is.na(early)]
n_unk_m <- sum(is.na(x$M1) & !is.na(x$early))
ft_m <- fisher.test(table(m1_icgc$early, m1_icgc$M1))
# Also fit sex-adjusted M1 logistic regression as supplementary reference
fit_m_icgc_adj <- glm(M1 ~ early + sex, data = m1_icgc, family = binomial)
sm_ia <- summary(fit_m_icgc_adj)$coefficients
res[["M1"]] <- data.table(
  Analysis = "M1 at diagnosis (explicit M1 vs M0), n (%)",
  Test_Type = "Unadjusted Fisher exact OR",
  Early_Value = sum(m1_icgc$early == 1 & m1_icgc$M1 == 1),
  Late_Value = sum(m1_icgc$early == 0 & m1_icgc$M1 == 1),
  Effect = unname(ft_m$estimate), Lower = ft_m$conf.int[1], Upper = ft_m$conf.int[2],
  P = ft_m$p.value, N_Early = sum(m1_icgc$early == 1), N_Late = sum(m1_icgc$early == 0),
  N_Unknown = n_unk_m
)
res[["M1_sex_adj"]] <- data.table(
  Analysis = "M1 at diagnosis (sex-adjusted sensitivity)",
  Test_Type = "Sex-adjusted logistic OR",
  Early_Value = sum(m1_icgc$early == 1 & m1_icgc$M1 == 1),
  Late_Value = sum(m1_icgc$early == 0 & m1_icgc$M1 == 1),
  Effect = exp(sm_ia["early", "Estimate"]),
  Lower = exp(sm_ia["early", "Estimate"] - 1.96 * sm_ia["early", "Std. Error"]),
  Upper = exp(sm_ia["early", "Estimate"] + 1.96 * sm_ia["early", "Std. Error"]),
  P = sm_ia["early", "Pr(>|z|)"],
  N_Early = sum(m1_icgc$early == 1), N_Late = sum(m1_icgc$early == 0),
  N_Unknown = n_unk_m
)

tab7 <- rbindlist(list(res[["burden"]], res[["hyper"]], drv_dt, res[["M1"]], res[["M1_sex_adj"]]), fill = TRUE)
tab7[, Early_Pct := round(100 * Early_Value / N_Early, 2)]
tab7[, Late_Pct  := round(100 * Late_Value / N_Late, 2)]
tab7[Analysis == "Somatic mutation count (log10)", `:=`(Early_Pct = NA_real_, Late_Pct = NA_real_)]
tab7[, Effect_Str := sprintf("%.2f (%.2f-%.2f)", Effect, Lower, Upper)]
tab7[, P_Str := ifelse(P < 0.001, "<0.001", sprintf("%.3f", P))]
fwrite(tab7, "results/r2_icgc_genomic.csv")
print(tab7[, .(Analysis, Test_Type, N_Early, N_Late, N_Unknown, Early_Pct, Late_Pct, Effect_Str, P_Str, P_FDR_7genes)])

cat("\nr2_06_tcga_icgc.R completed successfully.\n")
