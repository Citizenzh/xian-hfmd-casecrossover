# =============================================================================
# run_all.R
#
# Runs the complete analysis pipeline in order.
# Usage: open this file in RStudio at the repository root and click Source,
#        or from a terminal:
#
#           Rscript code/run_all.R
#
# Total runtime ~20 minutes, dominated by step 03 (90 conditional logistic
# models over 632,511 rows). Steps 01 and 02 take a few seconds and about a
# minute respectively.
# =============================================================================

if (!dir.exists("data") || !dir.exists("code")) {
  stop("Run this script from the repository root (the folder containing ",
       "data/ and code/).", call. = FALSE)
}

scripts <- c(
  "code/R/00_setup.R",                        # environment check
  "code/R/01_check_daily_panel.R",            # Table 1, Table 2, Table S1
  "code/R/02_build_casecrossover_dataset.R",  # rebuilds the analysis dataset
  "code/R/03_main_models.R"                   # single-lag models, Fig. 2 and Fig. 3
)

for (s in scripts) {
  cat("\n", strrep("=", 75), "\n", "Running ", s, "\n", strrep("=", 75), "\n", sep = "")
  t0 <- Sys.time()
  source(s, echo = FALSE)
  cat(sprintf("[done] %s (%.1f min)\n", s,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}

cat("\nAll steps completed. Outputs are in results/\n")
