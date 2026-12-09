# =============================================================================
# 01_check_daily_panel.R
#
# Descriptive verification of the daily panel and the case-crossover design.
# Reproduces, from the distributed intermediate data:
#   - Table 2  (daily meteorological summary, 2014-2020)
#   - Table S1 (Spearman correlations with daily HFMD incidence)
#   - Table 1  (number of case days and referent days implied by the design)
#
# Input
#   data/Xian_HFMD_daily_2014_2020.csv
# Output
#   results/Table2_meteorological_summary.csv
#   results/TableS1_spearman_correlations.csv
#
# Requires: R >= 4.3, base R only.
# =============================================================================

# --- portability note -------------------------------------------------------
# R launched from a terminal on Windows sometimes starts in the "C" locale, in
# which the non-ASCII characters of a folder name cannot be handled and every
# file connection fails ("cannot open file ... Invalid argument"). If the
# package sits in such a folder, switch to a Chinese code page so that the
# scripts run from a folder whose name contains Chinese characters. The block is
# skipped on other platforms and in RStudio, where the locale is already set.
if (.Platform$OS.type == "windows" && grepl("[^ -~]", getwd()) &&
    identical(Sys.getlocale("LC_CTYPE"), "C")) {
  invisible(try(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.936"),
                silent = TRUE))
}

root <- getwd()
daily <- read.csv(file.path(root, "data", "Xian_HFMD_daily_2014_2020.csv"),
                  stringsAsFactors = FALSE)
daily$date <- as.Date(daily$date)
daily <- daily[order(daily$date), ]

out_dir <- file.path(root, "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

met_vars <- c("mintmp", "rhu", "ssd", "prs", "pre", "win")

# -----------------------------------------------------------------------------
# 1. Design size (manuscript Table 1)
# -----------------------------------------------------------------------------
n_days_per_stratum <- ave(daily$cases, daily$stratum, FUN = length)
case_days <- sum(daily$cases)
referent_days <- sum(daily$cases * (n_days_per_stratum - 1))

cat(sprintf("study days                 : %d\n", nrow(daily)))
cat(sprintf("case days                  : %s (manuscript 143,212)\n", format(case_days, big.mark = ",")))
cat(sprintf("referent (control) days    : %s (manuscript 489,299)\n", format(referent_days, big.mark = ",")))
cat(sprintf("mean cases per day         : %.2f\n", mean(daily$cases)))
cat(sprintf("study period               : %s to %s\n", min(daily$date), max(daily$date)))

# -----------------------------------------------------------------------------
# 2. Table 2
# -----------------------------------------------------------------------------
tb2 <- data.frame(
  variable = met_vars,
  mean = sapply(daily[met_vars], mean),
  sd   = sapply(daily[met_vars], sd),
  min  = sapply(daily[met_vars], min),
  p25  = sapply(daily[met_vars], quantile, 0.25),
  median = sapply(daily[met_vars], median),
  p75  = sapply(daily[met_vars], quantile, 0.75),
  max  = sapply(daily[met_vars], max),
  row.names = NULL
)
tb2[, -1] <- lapply(tb2[, -1], round, 2)
# surface pressure is reported to one decimal place in Table 2
tb2[tb2$variable == "prs", -1] <- lapply(tb2[tb2$variable == "prs", -1], round, 1)
cat("\n--- Table 2: daily meteorological variables ---\n")
print(tb2, row.names = FALSE)
write.csv(tb2, file.path(out_dir, "Table2_meteorological_summary.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 3. Table S1 (Spearman)
# -----------------------------------------------------------------------------
sp <- cor(daily[, c("incidence", met_vars)], method = "spearman")
sp <- round(sp, 2)
cat("\n--- Table S1: Spearman correlations ---\n")
print(sp)
write.csv(data.frame(variable = rownames(sp), sp, row.names = NULL),
          file.path(out_dir, "TableS1_spearman_correlations.csv"), row.names = FALSE)

cat("\nDone. Outputs written to", out_dir, "\n")
