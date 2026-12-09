# =============================================================================
# 02_build_casecrossover_dataset.R
#
# Build the time-stratified case-crossover design used in
#   Zhou H, Bai Y, Zhu Y, et al. Nonlinear lag effects of short-term exposure to
#   meteorological factors on HFMD in Xi'an, Northwestern China: a time-stratified
#   case-crossover analysis (submitted to PeerJ).
#
# Design (manuscript, Statistical analysis):
#   Each case day is matched to all other days in the same stratum defined by
#   calendar year x calendar month x day of week. Every case serves as its own
#   control, and the outcome is a binary indicator (1 = case day, 0 = referent
#   day). Because exposure is assigned at the city level, cases occurring on the
#   same day share the same referent days; the design therefore expands the daily
#   panel by the number of cases observed on each day.
#
# Inputs
#   data/Xian_HFMD_daily_2014_2020.csv          daily panel (2,557 days)
#   data/Xian_public_holidays_2014_2020.csv     statutory holiday indicator
#
# Output
#   data/Xian_HFMD_casecrossover_design_2014_2020.rds
#       one row per case day / referent day, with lag 0-14 exposures
#       (6 meteorological variables x 15 lags = 90 exposure columns)
#       To inspect it as text:  d <- readRDS(...); write.csv(d, "design.csv", row.names = FALSE)
#
# Expected dimensions (manuscript Table 1): 143,212 case days + 489,299 referent
# days = 632,511 rows.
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
daily_path <- file.path(root, "data", "Xian_HFMD_daily_2014_2020.csv")
hol_path   <- file.path(root, "data", "Xian_public_holidays_2014_2020.csv")
out_file   <- file.path(root, "data", "Xian_HFMD_casecrossover_design_2014_2020.rds")

met_vars <- c("mintmp", "rhu", "pre", "prs", "win", "ssd")
max_lag  <- 14L

# -----------------------------------------------------------------------------
# 1. Daily panel, holiday indicator and lagged exposures
# -----------------------------------------------------------------------------
daily <- read.csv(daily_path, stringsAsFactors = FALSE)
daily$date <- as.Date(daily$date)
daily <- daily[order(daily$date), ]
stopifnot(nrow(daily) == 2557L, !anyDuplicated(daily$date))

holidays <- read.csv(hol_path, stringsAsFactors = FALSE)
daily$holiday <- as.integer(daily$date %in% as.Date(holidays$date))

n <- nrow(daily)
for (v in met_vars) {
  x <- daily[[v]]
  for (k in 0:max_lag) {
    # value observed k days before the index day
    daily[[paste0(v, "_lag", k)]] <- if (k == 0L) x else c(rep(NA_real_, k), x[seq_len(n - k)])
  }
}

# -----------------------------------------------------------------------------
# 2. Referent days within each year x month x day-of-week stratum
#    (results are identical for every case occurring on the same day)
# -----------------------------------------------------------------------------
days <- daily[, c("date", "stratum", "cases")]
stratum_days <- split(daily$date, daily$stratum)
m_i <- lengths(stratum_days[days$stratum])

block_list <- vector("list", nrow(days))
case_offset <- c(0L, cumsum(days$cases))[seq_len(nrow(days))]  # cases before day i
for (i in seq_len(nrow(days))) {
  refs <- stratum_days[[days$stratum[i]]]      # all days of the stratum
  n_i  <- days$cases[i]                        # cases observed on day i
  block_list[[i]] <- data.frame(
    date_case  = rep(days$date[i], length(refs) * n_i),
    date_ref   = rep(refs, times = n_i),       # case 1, case 2, ... blocks
    case_local = rep(seq_len(n_i), each = length(refs)),
    stringsAsFactors = FALSE
  )
}
design <- do.call(rbind, block_list)
rm(block_list)

# global, consecutive case identifier (one stratum per case)
design$case_id <- case_offset[match(design$date_case, days$date)] + design$case_local
design$case <- as.integer(design$date_ref == design$date_case)

# -----------------------------------------------------------------------------
# 3. Attach exposures (lag 0-14) observed on the index (case or referent) day
# -----------------------------------------------------------------------------
expo_cols <- c("holiday", paste0(rep(met_vars, each = max_lag + 1L), "_lag", 0:max_lag))
expo <- daily[, c("date", expo_cols)]
design <- merge(design, expo, by.x = "date_ref", by.y = "date", sort = FALSE)
design <- design[order(design$case_id, -design$case), ]

# -----------------------------------------------------------------------------
# 4. Checks
# -----------------------------------------------------------------------------
n_case_rows <- sum(design$case)
n_ctrl_rows <- sum(design$case == 0L)
report <- c(
  sprintf("rows             : %s", format(nrow(design), big.mark = ",")),
  sprintf("case days        : %s (expected 143,212)", format(n_case_rows, big.mark = ",")),
  sprintf("referent days    : %s (expected 489,299)", format(n_ctrl_rows, big.mark = ",")),
  sprintf("strata (case_id) : %s", format(length(unique(design$case_id)), big.mark = ",")),
  sprintf("stratum size     : min %d, max %d", min(table(design$case_id)),
          max(table(design$case_id))),
  sprintf("columns          : %d", ncol(design))
)
cat(paste0(report, collapse = "\n"), "\n")
writeLines(report, file.path(root, "results", "design_verification.txt"))

stopifnot(n_case_rows == 143212L, n_ctrl_rows == 489299L)

# -----------------------------------------------------------------------------
# 5. Save
# -----------------------------------------------------------------------------
saved <- tryCatch({
  saveRDS(design, out_file, compress = "xz")
  TRUE
}, error = function(e) {
  message("Could not write ", out_file, ": ", conditionMessage(e))
  message("On Windows, compressed R connections cannot handle a path that ",
          "contains non-ASCII characters. The design is still built correctly ",
          "and is returned to the calling session; move the package to a path ",
          "with ASCII characters only (for example D:/HFMD_code) if you need ",
          "the file on disk.")
  FALSE
})
if (saved) {
  cat("saved:", out_file, sprintf("(%.1f MB)\n", file.size(out_file) / 1024^2))
} else {
  cat("design object available in this R session as 'design' (not saved)\n")
}
