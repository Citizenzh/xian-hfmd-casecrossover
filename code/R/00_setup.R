# =============================================================================
# 00_setup.R
#
# Environment check.
# Run this first; the remaining scripts assume the working directory is the
# root of this repository (the folder that contains data/, code/ and results/).
#
# Tested with R 4.4.3 (2025-02-28) on Windows 11 x64.
# The manuscript reports analyses performed with R 4.3.1; the code is compatible
# with both versions.
# =============================================================================

required <- c("survival", "splines")   # shipped with R, no installation needed
optional <- c("ggplot2", "dplyr", "patchwork", "rms", "showtext")
                                       # only needed to re-run the archived
                                       # original scripts (figures, excess risk)

cat("R version:", R.version.string, "\n\n")

for (p in required) {
  ok <- requireNamespace(p, quietly = TRUE)
  cat(sprintf("%-10s %s\n", p, ifelse(ok, "OK", "MISSING")))
  if (!ok) stop(sprintf("Required package '%s' is not installed.", p), call. = FALSE)
}

cat("\nOptional packages (only needed for the archived original scripts):\n")
for (p in optional) {
  cat(sprintf("%-10s %s\n", p,
              ifelse(requireNamespace(p, quietly = TRUE), "installed", "not installed")))
}

cat("\nWorking directory:", getwd(), "\n")
cat("Expected layout:\n")
cat("  data/                          intermediate datasets\n")
cat("  code/R/                        reproducible analysis pipeline\n")
cat("  code/python/                   provenance script for data/\n")
cat("  code/original_scripts/         authors' original working scripts\n")
cat("  results/                       model estimates produced by 03_main_models.R\n")

if (!dir.exists("data")) {
  warning("data/ not found: set the working directory to the repository root.",
          call. = FALSE)
}
