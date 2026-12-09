# =============================================================================
# 03_main_models.R
#
# Single-lag conditional logistic regression models for the association between
# short-term exposure to meteorological factors and HFMD onset (manuscript
# Fig. 2 and Fig. 3, Results, first two paragraphs).
#
# Model (manuscript, Statistical analysis):
#   logit P(case) = beta * (X_t-lag / unit) + f(holiday)
#                   + ns(minimum temperature at lag 0, df = 3)
#                   + ns(relative humidity at lag 0, df = 3)
#                   + ns(precipitation at lag 0, df = 3)
#                   + ns(surface pressure at lag 0, df = 3)
#                   + ns(sunshine duration at lag 0, df = 3)
#                   + ns(wind speed at lag 0, df = 3)
#                   + strata(case_id)
#
#   The focal variable is entered linearly per unit of exposure and the five
#   remaining meteorological variables are adjusted for non-linearly (natural
#   cubic splines, df = 3) at lag 0. The focal variable's own lag-0 spline is
#   omitted to avoid perfect collinearity when lag = 0.
#
# Exposure increments (manuscript): 10 hPa for surface pressure, 5 for minimum
# temperature, sunshine duration and relative humidity, 1 for precipitation and
# wind speed.
#
# Input
#   data/Xian_HFMD_casecrossover_design_2014_2020.rds  (from 02_...R)
# Output
#   results/OR_estimates_all_lags.csv       6 variables x 15 lags
#
# Requires: R >= 4.3, survival, splines.  Runtime: ~15-20 min on 632,511 rows.
# =============================================================================

suppressPackageStartupMessages({
  library(survival)
  library(splines)
})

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

root     <- getwd()
design_rds <- file.path(root, "data", "Xian_HFMD_casecrossover_design_2014_2020.rds")
out_dir  <- file.path(root, "results")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

design <- tryCatch(
  readRDS(design_rds),
  error = function(e) {
    message("Cannot read ", design_rds, " (", conditionMessage(e), ").")
    message("Rebuilding the design in memory from the daily panel ...")
    env <- new.env(parent = globalenv())
    sys.source(file.path(root, "code", "R", "02_build_casecrossover_dataset.R"),
               envir = env)
    get("design", envir = env)
  }
)
met_vars <- c("mintmp", "rhu", "pre", "prs", "win", "ssd")
unit <- c(prs = 10, mintmp = 5, ssd = 5, rhu = 5, pre = 1, win = 1)
max_lag <- 14L

fit_lag <- function(v, k) {
  others <- setdiff(met_vars, v)
  covs <- paste(sprintf("ns(%s_lag0, 3)", others), collapse = " + ")
  fml <- as.formula(sprintf(
    "case ~ I(%s_lag%d / %s) + factor(holiday) + %s + strata(case_id)",
    v, k, unname(unit[v]), covs
  ))
  fit <- suppressWarnings(clogit(fml, data = design))
  ci <- summary(fit)$conf.int[1, ]
  cf <- summary(fit)$coefficients[1, ]
  data.frame(
    variable   = v,
    lag_days   = k,
    increment  = unname(unit[v]),
    beta       = unname(cf["coef"]),
    se         = unname(cf["se(coef)"]),
    OR         = unname(ci[1]),
    LCL        = unname(ci[3]),
    UCL        = unname(ci[4]),
    p_value    = unname(cf["Pr(>|z|)"]),
    n_cases    = sum(design$case),
    n_controls = sum(design$case == 0L)
  )
}

res <- list()
for (v in met_vars) {
  for (k in 0:max_lag) {
    t0 <- Sys.time()
    res[[length(res) + 1L]] <- fit_lag(v, k)
    cat(sprintf("%-6s lag%-2d %5.1fs\n", v, k, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
}

out <- do.call(rbind, res)
out <- out[order(match(out$variable, met_vars), out$lag_days), ]
write.csv(out, file.path(out_dir, "OR_estimates_all_lags.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 4. Lag with the strongest association for each variable (for quick reference)
# -----------------------------------------------------------------------------
best_rows <- lapply(met_vars, function(v) {
  sub <- out[out$variable == v, ]
  sub[which.max(abs(log(sub$OR))), ]
})
best <- do.call(rbind, best_rows)
write.csv(best, file.path(out_dir, "OR_strongest_lag_summary.csv"), row.names = FALSE)

cat("\nEstimates at the lag with the strongest association (largest |log OR|):\n")
for (i in seq_len(nrow(best))) {
  line <- paste0(best$variable[i], "  lag ", best$lag_days[i], "  OR = ",
                 round(best$OR[i], 3), " (", round(best$LCL[i], 3), "-",
                 round(best$UCL[i], 3), ")  p = ", signif(best$p_value[i], 3))
  cat(line, "\n")
}
cat("\nsaved:", file.path(out_dir, "OR_estimates_all_lags.csv"), "\n")
