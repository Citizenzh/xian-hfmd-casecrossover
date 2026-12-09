# Code map

Two layers of code are distributed:

* **Layer 1 — `code/R/` and `code/python/`**: a documented, runnable pipeline written in English that rebuilds the analysis dataset from the files in `data/` and re-estimates the models. Start here.
* **Layer 2 — `code/original_scripts/`**: the authors' original working scripts for this paper, kept **byte-identical** (UTF-8 without BOM, Windows CRLF line endings, Chinese comments) for full transparency. They are preserved as archival records of how the reported results were produced; they depend on locally stored `.RData` objects and are not directly runnable from this repository.

---

## 1. Layer 1 — reproducible pipeline

| File | Purpose | Input | Output | Runtime |
|---|---|---|---|---|
| `code/R/00_setup.R` | Checks the R environment and required packages; prints the expected repository layout | — | console | < 1 s |
| `code/R/01_check_daily_panel.R` | Verifies the distributed daily panel; reproduces Table 1 (design size), Table 2 and Table S1 | `data/Xian_HFMD_daily_2014_2020.csv` | `results/Table2_meteorological_summary.csv`, `TableS1_spearman_correlations.csv` | < 1 s |
| `code/R/02_build_casecrossover_dataset.R` | Rebuilds the time-stratified case-crossover design (stratum = year × month × day of week), expands each case day into case + referent rows, attaches lag 0–14 exposures for the six meteorological variables | `data/Xian_HFMD_daily_2014_2020.csv`, `data/Xian_public_holidays_2014_2020.csv` | `data/Xian_HFMD_casecrossover_design_2014_2020.rds` (632,511 × 96, 1.8 MB), `results/design_verification.txt` | ~1–2 min |
| `code/R/03_main_models.R` | Fits 90 single-lag conditional logistic models (6 variables × lag 0–14) with non-linear adjustment for the other five variables; produces the estimates underlying Fig. 2 and the linear estimates of Fig. 3 | `data/Xian_HFMD_casecrossover_design_2014_2020.rds` | `results/OR_estimates_all_lags.csv`, `OR_strongest_lag_summary.csv` | ~18 min |
| `code/python/build_intermediate_data.py` | **Provenance only.** Documents and executes the derivation of every file in `data/` from the surveillance extracts; cannot run without the restricted source files | source extracts (not distributed) | `data/*.csv` | ~2 min |

Model specification used in step 03 (identical to the original scripts and to the Methods):

```
clogit(case ~ I(X_lagk / unit) + factor(holiday)
       + ns(other five meteorological variables at lag 0, df = 3)
       + strata(case_id))
```

with `unit` = 10 hPa for surface pressure, 5 for minimum temperature, relative humidity and sunshine duration, and 1 for precipitation and wind speed.

---

## 2. Layer 2 — original working scripts

Manifest with original filenames, byte sizes and SHA-256: [`manifest_original_scripts.csv`](code/original_scripts/manifest_original_scripts.csv). Files were copied without any modification; the Chinese file names were transliterated only to keep the repository portable. `.gitattributes` pins the line endings of these five files to CRLF so that a fresh clone reproduces the original bytes and the checksums verify.

### 2.1 The five scripts

| Package file | Original file | Lines | Content (English synopsis) |
|---|---|---|---|
| `orig_01_casecrossover_main_zh.R` | `HFMD 病例交叉-中文.R` | 2,574 | **Main case-crossover analysis.** Two blocks. Block 1 (lines 21–1400): for each of the six meteorological variables (surface pressure, precipitation, wind speed, minimum temperature, relative humidity, sunshine duration) the script reshapes the wide lag matrix to long format and fits 15 single-lag conditional logistic models (`clogit`, lag 0–14) with `as.factor(holiday)` and natural cubic splines (df = 3, lag 0) of the other five variables; it stores beta, SE, OR, 95% CI, excess risk (ER = OR − 1) and P, and draws the lag–response error-bar plots (Fig. 2). Block 2 (lines 1559–2570): refits each variable at its optimal lag with a spline for the exposure and plots the exposure–response curve with reference value, producing the panels of Fig. 3; line 1402+ assembles the multi-panel figures. Also contains the sensitivity analyses (inclusion of suspected cases, exclusion of deaths, exclusion of 2020) reported in Fig. S2–S4. |
| `orig_02_subgroup_sex_zh.R` | `分层-性别.R` | 1,114 | Sex-specific analyses: six variables × lags 0–14, fitted separately in males (`Sex == 1`) and females (`Sex == 2`), plus exposure–response curves at the optimal lag; assembles Fig. S5. |
| `orig_03_subgroup_age_zh.R` | `分层-年龄.R` | 708 | Age-specific analyses (0–1, 2–3, > 3 years); same six variables and lag structure; assembles Fig. S6. |
| `orig_04_subgroup_population_zh.R` | `分层-人群.R` | 812 | Analyses stratified by population classification (dispersed children, kindergarten children, others); assembles Fig. S7. |
| `orig_05_subgroup_case_class_zh.R` | `分层-病例.R` | 695 | Analyses stratified by case classification (clinically diagnosed, laboratory-confirmed); assembles Fig. S8. Note: the file begins with the same header comment as `分层-人群.R` (copy-paste artefact in the working file, not an error in the analysis). |

Common features of orig_01–orig_05: working directory `setwd("E:/R")`; the design object `data_02` is loaded from a local `.RData` file — orig_01 reads `HFMD_14-20年casecross（去除疑似）.rdata` (suspected cases excluded) while orig_02–orig_05 read `HFMD_14-20年casecross.rdata` (same structure, file name without the qualifier); mean-lag variables (`*_lag01`–`*_lag03`) are created but only lag 0–14 enter the reported models; plots are drawn with `ggplot2` and Chinese labels via `showtext`.

The sensitivity analyses reported in Fig. S2–S4 were produced from the same script by switching the input object (suspected cases included instead of excluded) and by subsetting the design (exclusion of deaths, exclusion of 2020); these switches appear as alternative `load()` and `subset()` statements near the top of orig_01, several of them commented out because only one variant was run at a time.

### 2.2 How the original scripts relate to the data in this repository

| Original script expects | Distributed equivalent |
|---|---|
| `HFMD_14-20年casecross.rdata` → `data_02` (one row per case day and referent day, 154 columns) | `data/Xian_HFMD_casecrossover_design_2014_2020.rds` (same design, rebuilt by `code/R/02_build_casecrossover_dataset.R`) |
| `HFMD_cases_new_data2014-2020.rdata` → `data_03` (case-level records, used for the descriptive fragments of orig_01) | `data/Xian_HFMD_daily_by_subgroup_2014_2020.csv` (aggregated, de-identified) |
| `2014-2023年西安市HFMD去除疑似(分类区县经纬度).xlsx` | `data/Xian_HFMD_daily_by_district_2014_2020.csv` (aggregated, de-identified) |
| `2014-2020年西安市气象数据总结（去除疑似）.xlsx` | `data/Xian_HFMD_daily_2014_2020.csv` |
| `2013-2024HFMD原始数据（经纬度）.xlsx` | not distributed or used — belongs to the wider project, not to this paper |

### 2.3 Rebuilding the subgroup and sensitivity designs

`code/R/02_build_casecrossover_dataset.R` expands whichever daily case column is supplied in the `cases` field of the input panel. To rebuild a subgroup-specific design, replace `cases` in `data/Xian_HFMD_daily_2014_2020.csv` with the corresponding column of `data/Xian_HFMD_daily_by_subgroup_2014_2020.csv` (e.g. `cases_male`) and re-run step 02 followed by step 03. The sensitivity analyses follow the same logic: the "including suspected cases" design adds the suspected-case counts to `cases`; "excluding deaths" removes them; "excluding 2020" truncates the panel at 2019-12-31.
