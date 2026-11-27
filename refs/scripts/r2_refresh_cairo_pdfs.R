# ==============================================================================
# Script: r2_refresh_cairo_pdfs.R
# Purpose: Re-render all 10 Round 2 submission figures (Figures 1-5 &
#          Supplemental Figures 1-5) with cairo_pdf vector font embedding and
#          updated Supplemental Figure 2 subtitle clearance.
# ==============================================================================
scripts <- c(
  "scripts/r2_fig1_cohort_balance.R",
  "scripts/r2_fig2_metastasis.R",
  "scripts/r2_fig3_survival.R",
  "scripts/r2_fig4_age_rcs.R",
  "scripts/r2_fig5_competing_risks.R",
  "scripts/r2_supp_figs_1to4.R",
  "scripts/r2_figS5_molecular.R"
)
for (s in scripts) {
  cat("\n--- Running:", s, "---\n")
  source(s, local = new.env(parent = globalenv()))
}
cat("\nAll 10 Round 2 figures (PNG + cairo_pdf) exported cleanly.\n")
