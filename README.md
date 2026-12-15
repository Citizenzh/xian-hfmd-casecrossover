# Meteorological drivers of hand, foot and mouth disease in Xi'an, China (2014–2020)

[![Licence: MIT](https://img.shields.io/badge/code%20licence-MIT-blue.svg)](LICENSE)
[![Licence: CC BY 4.0](https://img.shields.io/badge/data%20licence-CC%20BY%204.0-lightgrey.svg)](DATA_LICENSE.md)
[![R](https://img.shields.io/badge/R-%E2%89%A5%204.3-276DC3.svg)](https://www.r-project.org/)
[![Version](https://img.shields.io/badge/version-1.0.0-informational.svg)](CITATION.cff)

Data and analysis code for the manuscript:

> **Nonlinear lag effects of short-term exposure to meteorological factors on HFMD in Xi'an, Northwestern China: a time-stratified case-crossover analysis**

The study links daily confirmed hand, foot and mouth disease (HFMD) cases in Xi'an, Shaanxi Province, China, to six meteorological variables over 2014–2020, using a time-stratified case-crossover design (stratum = calendar year × calendar month × day of week) and single-lag conditional logistic regression with natural cubic spline adjustment.

This repository contains the **intermediate (analysis-ready) datasets** and the **complete analysis code**. It does **not** contain the raw case-level surveillance records, which carry patient identifiers.

**Repository:** <https://github.com/Citizenzh/xian-hfmd-casecrossover> · **Version:** 1.0.0

---

## What you can do with this repository

1. **Inspect every number** reported in the manuscript from small, human-readable CSV files — no raw data required.
2. **Rebuild the analysis dataset** (632,511 rows: 143,212 case days + 489,299 referent days) from the daily panel in about one minute.
3. **Re-estimate the 90 single-lag models** underlying Fig. 2 and Fig. 3 of the manuscript.
4. **Verify the data against the manuscript**: the pipeline reproduces Table 1, Table 2 and Table S1 exactly, and the pooled odds ratios to within 0.02.

---

## Repository layout

```
xian-hfmd-casecrossover/
├── README.md                     this file
├── DATA_DICTIONARY.md            variable-level documentation of every data file
├── CODE_MAP.md                   script-by-script map, including a synopsis of the
│                                 archived original scripts
├── CITATION.cff                  machine-readable citation metadata
├── LICENSE                       MIT — applies to code/
├── DATA_LICENSE.md               CC BY 4.0 — applies to data/ and results/
│
├── data/                         intermediate datasets (de-identified aggregates)
│   ├── Xian_HFMD_daily_2014_2020.csv                    daily panel, 2,557 days
│   ├── Xian_HFMD_daily_by_district_2014_2020.csv        daily counts, 13 districts
│   ├── Xian_HFMD_daily_by_subgroup_2014_2020.csv        daily counts by sex, age,
│   │                                                    population and case class
│   ├── Xian_public_holidays_2014_2020.csv               statutory holidays, 200 days
│   └── Xian_HFMD_casecrossover_design_2014_2020.rds     the case-crossover design,
│                                                        632,511 × 96 (1.8 MB)
│
├── code/
│   ├── run_all.R                 runs the whole pipeline in order (~20 min)
│   ├── R/
│   │   ├── 00_setup.R                       environment check
│   │   ├── 01_check_daily_panel.R           Table 1, Table 2, Table S1
│   │   ├── 02_build_casecrossover_dataset.R rebuilds the analysis dataset
│   │   └── 03_main_models.R                 90 single-lag models (Fig. 2, Fig. 3)
│   ├── python/
│   │   └── build_intermediate_data.py       provenance: how data/ was derived
│   └── original_scripts/                    the authors' working scripts, byte-identical
│       ├── orig_01_casecrossover_main_zh.R  main models, Fig. 2–3, Fig. S2–S4
│       ├── orig_02_subgroup_sex_zh.R        Fig. S5
│       ├── orig_03_subgroup_age_zh.R        Fig. S6
│       ├── orig_04_subgroup_population_zh.R Fig. S7
│       ├── orig_05_subgroup_case_class_zh.R Fig. S8
│       └── manifest_original_scripts.csv    original filename, size, SHA-256
│
└── results/                      outputs of code/R
    ├── design_verification.txt                size checks of the design
    ├── Table2_meteorological_summary.csv
    ├── TableS1_spearman_correlations.csv
    ├── OR_estimates_all_lags.csv              6 variables × lag 0–14
    └── OR_strongest_lag_summary.csv           strongest lag per variable
```

---

## Data

All datasets are aggregated to the **day** level and contain **no patient identifiers** — no case ID, no name, no address, no geocode. See [DATA_DICTIONARY.md](DATA_DICTIONARY.md) for every column.

| File | Rows | Description |
|---|---|---|
| [`data/Xian_HFMD_daily_2014_2020.csv`](data/Xian_HFMD_daily_2014_2020.csv) | 2,557 | Daily HFMD cases, resident population, incidence, and six meteorological variables (`mintmp`, `rhu`, `pre`, `prs`, `win`, `ssd`) for 1 Jan 2014 – 31 Dec 2020 |
| [`data/Xian_HFMD_daily_by_district_2014_2020.csv`](data/Xian_HFMD_daily_by_district_2014_2020.csv) | 33,241 | Complete day × district grid (13 districts), zero-filled |
| [`data/Xian_HFMD_daily_by_subgroup_2014_2020.csv`](data/Xian_HFMD_daily_by_subgroup_2014_2020.csv) | 2,557 | Daily counts for 11 subgroups: sex (2), age band (3), population classification (3), case classification (2) |
| [`data/Xian_public_holidays_2014_2020.csv`](data/Xian_public_holidays_2014_2020.csv) | 200 | Statutory public holidays, compiled from the annual arrangements of the State Council |
| [`data/Xian_HFMD_casecrossover_design_2014_2020.rds`](data/Xian_HFMD_casecrossover_design_2014_2020.rds) | 632,511 × 96 | The time-stratified case-crossover design: one row per case day and referent day, with the six meteorological variables at lag 0–14 and the holiday indicator. Compressed R object, 1.8 MB |

`Xian_HFMD_casecrossover_design_2014_2020.rds` is the analysis dataset itself. It is a deterministic expansion of the daily panel and can be regenerated by `code/R/02_build_casecrossover_dataset.R`; to inspect it as text, run `write.csv(readRDS("data/Xian_HFMD_casecrossover_design_2014_2020.rds"), "design.csv", row.names = FALSE)`.

### Data not included

| Data | Reason |
|---|---|
| Case-level surveillance extract (143,211 records, 2014–2020) with case ID, sex, age, occupation class, case classification and residential address | Held by the Xi'an Center for Disease Control and Prevention under a data-use agreement that does not permit redistribution; requests should be directed to the Center (see the manuscript's Data availability statement) |
| Geocoded point locations used for the distribution map (Fig. S1) | Derived from residential addresses |
| Local `.RData` objects of the authors' working environment | Superseded by `data/Xian_HFMD_casecrossover_design_2014_2020.rds`, which `02_build_casecrossover_dataset.R` rebuilds from the daily panel |

---

## Quick start

Requires R ≥ 4.3 with `survival` and `splines`, both of which ship with R. No other package is needed for the pipeline.

```bash
git clone https://github.com/Citizenzh/xian-hfmd-casecrossover.git
cd xian-hfmd-casecrossover
```

Then, from the repository root:

```r
source("code/run_all.R")
```

or step by step:

```r
source("code/R/00_setup.R")                        # environment check
source("code/R/01_check_daily_panel.R")            # Table 1, Table 2, Table S1   (< 1 s)
source("code/R/02_build_casecrossover_dataset.R")  # rebuilds the design          (~1 min)
source("code/R/03_main_models.R")                  # 90 conditional logistic fits (~15–20 min)
```

From a terminal:

```bash
Rscript code/run_all.R
```

Outputs are written to `results/`.

The model fitted in step 03 is, for each of the six variables at each lag 0–14:

```
clogit(case ~ I(X_lagk / unit) + factor(holiday)
       + ns(<the other five variables>, df = 3, at lag 0)
       + strata(case_id))
```

with `unit` = 10 hPa for surface pressure, 5 for minimum temperature, relative humidity and sunshine duration, and 1 for precipitation and wind speed.

---

## Reproducibility checks

Run `code/R/01_check_daily_panel.R` and `code/R/02_build_casecrossover_dataset.R` to confirm the following against the published values:

| Check | Manuscript | This repository |
|---|---|---|
| Study days | — | 2,557 |
| Case days / referent days | 143,212 / 489,299 | **143,212 / 489,299** |
| Strata and stratum size | 3–4 referent days per case | 143,212 strata of 4–5 days |
| Table 2 — six meteorological summaries | mean, SD, min, max | identical to two decimals |
| Table S1 — Spearman correlations | 0.47, 0.18, 0.02, −0.27, 0.17, 0.05 | identical |
| OR, minimum temperature lag 6 (per 5 °C) | 1.05 (1.04–1.06) | 1.065 (1.054–1.077) |
| OR, relative humidity lag 10 (per 5 %) | 1.02 (1.02–1.03) | 1.024 (1.022–1.027) |
| OR, surface pressure lag 3 (per 10 hPa) | 1.02 (1.01–1.03) | 1.022 (1.009–1.034) |
| OR, sunshine duration lag 9 (per 5 h) | 0.96 (0.95–0.96) | 0.942 (0.935–0.949) |

The reproduced odds ratios differ from the published ones by at most 0.02. Directions, significance and lag patterns are unchanged; see the notes below for the two sources of the residual difference.

---

## Notes and limitations

1. **Public-holiday covariate.** All models adjust for a public-holiday indicator. The dates in `data/Xian_public_holidays_2014_2020.csv` were compiled from the annual holiday arrangements issued by the General Office of the State Council for 2014–2020; adjusted working weekends are not marked as holidays. The definition used in the authors' working environment was not archived, and this reconstruction is the main source of the ≤0.02 difference in odds ratios.
2. **One-record difference.** The daily panel sums to 143,212 case days, matching Table 1. The case-level extract from which the district and subgroup tables were aggregated contains 143,211 records for 2014–2020 — one female patient in the 2–3 year band is present in the daily incidence workbook but absent from the extract, because the two were compiled at different times. Subgroup and district counts therefore sum to 143,211. The design (strata sizes, 489,299 referent days) and every percentage at the published precision are unaffected.
3. **Surface pressure precision.** Table 2 reports surface pressure to one decimal place; the CSV retains two.
4. **Windows path handling.** If the repository sits in a directory whose name contains non-ASCII characters (for example a Chinese-named folder on the Desktop), R's compressed file connections may be unable to write or read the `.rds`. The scripts handle this: `02_build_casecrossover_dataset.R` still builds the design and reports that it could not be saved, and `03_main_models.R` rebuilds it in memory before fitting, so results are unaffected. To keep the file on disk, clone to a path with ASCII characters only.
5. **The archived original scripts.** The five files in `code/original_scripts/` are byte-identical copies of the authors' working files (UTF-8, Chinese comments, Windows CRLF line endings), documented in [CODE_MAP.md](CODE_MAP.md) and checksummed in `manifest_original_scripts.csv`. They were written for interactive use and expect two locally saved `.RData` objects, so they do not run out of the box; the runnable pipeline in `code/R/` supersedes them. `.gitattributes` pins their line endings to CRLF so that a fresh clone reproduces the original bytes.
6. **Scope.** Only material used in this manuscript is included. Scripts for the wider HFMD project (2014–2023 descriptive analyses, analyses of older children, monthly forecasting, distributed lag non-linear models with air pollution) belong to other papers and are not distributed here.

---

## Citation

If you use these data or this code, please cite the associated article and this repository. Machine-readable metadata is in [CITATION.cff](CITATION.cff); GitHub renders a **Cite this repository** button from it.

```bibtex
@misc{Zhu2026HFMD,
  title        = {Nonlinear lag effects of short-term exposure to meteorological
                  factors on {HFMD} in {Xi'an}, Northwestern {China}: a
                  time-stratified case-crossover analysis},
  author       = {Zhu, Yiliang and Bai, Yao and Zhou, Haiyan and Wang, Jiayi and
                  Du, Junze and Tan, Hongxia and Yuan, Xiaojie and Zheng, Guzhengyue and
                  Akmujiang, Erfan and Li, Rui and Liu, Kun},
  year         = {2026},
  howpublished = {Data and code repository, version 1.0.0},
  url          = {https://github.com/Citizenzh/xian-hfmd-casecrossover}
}
```

The entry above cites the repository without any publication venue; add the citation once the article is published.

---

## Licence

* **Code** (`code/`): [MIT](LICENSE).
* **Data and results** (`data/`, `results/`): [CC BY 4.0](DATA_LICENSE.md).

The CC BY 4.0 licence covers the aggregated, de-identified datasets in this repository. It does not grant access to the underlying case-level surveillance records.

---

## Contact

**Kun Liu** — Department of Epidemiology, School of Public Health, The Fourth Military Medical University, 169 Chang-Le Street, Xincheng District, Xi'an, Shaanxi 710032, China · liukun5959@fmmu.edu.cn
**Rui Li** — same address · lirui58@mail2.sysu.edu.cn

Issues and pull requests are welcome. Please report problems with the code or the data through the repository's issue tracker rather than by email, so that the discussion stays public.
