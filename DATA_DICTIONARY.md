# Data dictionary

All files are comma-separated UTF-8 text with a single header row, ISO dates (`YYYY-MM-DD`), and `.` as the decimal separator. Missing values are empty fields. Section 4 documents the one file in R binary format.

---

## 1. `data/Xian_HFMD_daily_2014_2020.csv`

Daily city-level panel for Xi'an, 2014-01-01 to 2020-12-31. **2,557 rows × 14 columns.** This is the primary intermediate dataset: HFMD counts and meteorological exposures are aligned by calendar day and are the building blocks of the case-crossover design.

| Column | Type | Description |
|---|---|---|
| `date` | date | Calendar day |
| `year` | integer | Calendar year (2014–2020) |
| `month` | integer | Calendar month (1–12) |
| `day_of_week` | integer | Day of week, 1 = Monday … 7 = Sunday |
| `stratum` | text | Case-crossover stratum identifier, `year-month-dow` (e.g. `2014-01-dow3`); stratum = calendar year × calendar month × day of week |
| `cases` | integer | Daily number of confirmed HFMD cases (clinically diagnosed + laboratory-confirmed; suspected cases excluded) |
| `population` | integer | Annual resident population of Xi'an used as denominator |
| `incidence` | numeric | Daily incidence per 100,000 population (`cases` / `population` × 100,000) |
| `mintmp` | numeric | Daily minimum air temperature, °C |
| `rhu` | numeric | Daily relative humidity, % |
| `pre` | numeric | Daily total precipitation, mm |
| `prs` | numeric | Daily mean surface pressure, hPa |
| `win` | numeric | Daily mean wind speed at 10 m, m/s |
| `ssd` | numeric | Daily sunshine duration, h |

Notes
* Meteorological variables are the six factors analysed in the manuscript (`mintmp`, `rhu`, `pre`, `prs`, `win`, `ssd`), extracted from the China Daily Meteorological Dataset (CDMet; <https://zenodo.org/records/10963932>) at the Xi'an city grid and averaged over the city area.
* Sum of `cases` = 143,212 (manuscript Table 1).
* Variable abbreviations follow the manuscript throughout.

---

## 2. `data/Xian_HFMD_daily_by_district_2014_2020.csv`

Daily HFMD counts in the 13 districts/counties of Xi'an. **33,241 rows × 4 columns** (2,557 days × 13 districts, zero-filled on days with no case).

| Column | Type | Description |
|---|---|---|
| `date` | date | Calendar day |
| `district` | text | District name in Hanyu Pinyin (see mapping below) |
| `district_zh` | text | District name as recorded in the surveillance system (Chinese) |
| `cases` | integer | Daily number of confirmed HFMD cases notified with a residential address in that district |

District mapping: Xincheng 新城区 · Beilin 碑林区 · Lianhu 莲湖区 · Baqiao 灞桥区 · Weiyang 未央区 · Yanta 雁塔区 · Yanliang 阎良区 · Lintong 临潼区 · Chang'an 长安区 · Gaoling 高陵区 · Huyi 鄠邑区 · Lantian 蓝田县 · Zhouzhi 周至县.

Supports Fig. 1B and the spatial description in the Results. Contains no individual-level information.

---

## 3. `data/Xian_HFMD_daily_by_subgroup_2014_2020.csv`

Daily HFMD counts by the stratification variables used in the subgroup analyses (Fig. S5–S8). **2,557 rows × 12 columns.**

| Column | Type | Description |
|---|---|---|
| `date` | date | Calendar day |
| `cases_total` | integer | All confirmed cases that day (= `cases` in file 1, except for the one-record difference described in README §7) |
| `cases_male` | integer | Male cases |
| `cases_female` | integer | Female cases |
| `cases_age_0_1` | integer | Cases aged < 2 years (0–1 years) |
| `cases_age_2_3` | integer | Cases aged 2–3 years |
| `cases_age_gt3` | integer | Cases aged ≥ 4 years (> 3 years) |
| `cases_dispersed` | integer | Children in dispersed families (散居儿童) |
| `cases_kindergarten` | integer | Kindergarten children (幼托儿童) |
| `cases_pop_other` | integer | Other population categories (students, employed, unknown, …) |
| `cases_clinically_diagnosed` | integer | Clinically diagnosed cases |
| `cases_lab_confirmed` | integer | Laboratory-confirmed cases |

Age was recorded in the surveillance system as completed years (`N岁`) or months (`N月`); months were converted to years (N/12) before grouping.

---

## 4. `data/Xian_HFMD_casecrossover_design_2014_2020.rds`

The analysis dataset: the time-stratified case-crossover design described in the Methods, stored as a compressed R data frame (`readRDS()`). **632,511 rows × 96 columns** (143,212 case rows + 489,299 referent rows).

| Column | Type | Description |
|---|---|---|
| `date_ref` | Date | Date on which the exposure is measured (the case day for case rows, another day of the same stratum for referent rows) |
| `date_case` | Date | Onset date of the case to which the row belongs |
| `case_local` | integer | Case index within its onset day |
| `case_id` | integer | Stratum identifier, one per case (1 … 143,212). Pass to `strata()` in `clogit` |
| `case` | integer | Outcome: 1 = case day, 0 = referent day |
| `holiday` | integer | 1 = statutory public holiday (see file 5), 0 = otherwise |
| `<var>_lag<k>` | numeric | Value of `<var>` observed `k` days before `date_ref`; `<var>` ∈ {`mintmp`, `rhu`, `pre`, `prs`, `win`, `ssd`}, `k` = 0 … 14 (90 columns) |

Stratum definition: calendar year × calendar month × day of week, so each stratum contains 4–5 days (the case day plus 3–4 referent days). Because exposure is assigned at the city level, all cases with the same onset date share the same referent days; the design is therefore an exact expansion of the daily panel and contains no additional information beyond `Xian_HFMD_daily_2014_2020.csv`.

Regenerated by `code/R/02_build_casecrossover_dataset.R`. To inspect as text: `write.csv(readRDS("Xian_HFMD_casecrossover_design_2014_2020.rds"), "design.csv", row.names = FALSE)`.

---

## 5. `data/Xian_public_holidays_2014_2020.csv`

Statutory public holidays of mainland China, 2014–2020. **200 rows × 2 columns.** Used as the `holiday` covariate in all conditional logistic models.

| Column | Type | Description |
|---|---|---|
| `date` | date | Holiday day |
| `holiday_name` | text | Festival (New Year's Day, Spring Festival, Qingming, Labour Day, Dragon Boat, Mid-Autumn, National Day, 70th anniversary of victory day) |

Compiled from the annual holiday arrangements of the General Office of the State Council. Adjusted working weekends (调休) are **not** marked as holidays. See [README](README.md#notes-and-limitations), note 3.

---

## 6. Data not distributed

| Data | Why |
|---|---|
| Case-level surveillance extract (2014–2023) with case ID, sex, age, occupation class, case class, residential address and geocodes | Contains patient identifiers; see manuscript Data Availability statement |
| Geocoded point locations used for Fig. S1 | Derived from residential addresses |
| Local `.RData` objects of the original working environment (`HFMD_14-20年casecross.rdata`, `HFMD_cases_new_data2014-2020.rdata`) | Superseded by `Xian_HFMD_casecrossover_design_2014_2020.rds`, rebuilt by `code/R/02_build_casecrossover_dataset.R` |
