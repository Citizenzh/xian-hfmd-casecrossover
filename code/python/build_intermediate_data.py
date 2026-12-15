#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
build_intermediate_data.py
==========================
Derive the intermediate (analysis-ready) datasets used in:

    Zhu Y, Bai Y, Zhou H, et al. Nonlinear lag effects of short-term exposure to
    meteorological factors on HFMD in Xi'an, Northwestern China: a time-stratified
    case-crossover analysis.

This script is provided for provenance: it documents exactly how every file in
data/ was derived from the source surveillance extracts. The source extracts
contain record-level identifiers and are subject to a data-use agreement that
does not permit redistribution; they are therefore NOT distributed. Requests for
access should be directed to the Xi'an Center for Disease Control and Prevention
(Division II of Infectious Disease Prevention and Control, 599 Xiying Road, Yanta
District, Xi'an 710061, Shaanxi, China) under its data-sharing policy.
Consequently this script cannot be re-run without those files, but every
transformation is explicit and auditable.

Inputs (not distributed)
------------------------
IN_CASES_2014_2023 : case-level extract, 2014-2023, suspected cases removed
                     ("2014-2023年西安市HFMD去除疑似(分类区县经纬度).xlsx")
IN_DAILY_2014_2020 : daily city-level panel of cases and meteorology,
                     2014-2020 ("2014-2020年西安市气象数据总结（去除疑似）.xlsx")

Outputs (distributed in data/)
---------------------------------
data/Xian_HFMD_daily_2014_2020.csv
data/Xian_HFMD_daily_by_district_2014_2020.csv
data/Xian_HFMD_daily_by_subgroup_2014_2020.csv

Requires: pandas >= 2.0, openpyxl >= 3.1
Usage: python build_intermediate_data.py --cases <xlsx> --daily <xlsx> --out data
"""

from __future__ import annotations

import argparse
import os
import re
import sys

import numpy as np
import pandas as pd

# --------------------------------------------------------------------------
# Value labels (Chinese source codes -> English analysis labels)
# --------------------------------------------------------------------------
DISTRICT_EN = {
    "新城区": "Xincheng",
    "碑林区": "Beilin",
    "莲湖区": "Lianhu",
    "灞桥区": "Baqiao",
    "未央区": "Weiyang",
    "雁塔区": "Yanta",
    "阎良区": "Yanliang",
    "临潼区": "Lintong",
    "长安区": "Chang'an",
    "高陵区": "Gaoling",
    "鄠邑区": "Huyi",
    "蓝田县": "Lantian",
    "周至县": "Zhouzhi",
}

POP_CLASS_EN = {
    "散居儿童": "Dispersed children",
    "幼托儿童": "Kindergarten children",
}

CASE_CLASS_EN = {
    "临床诊断病例": "Clinically diagnosed",
    "确诊病例": "Laboratory-confirmed",
}

METEO_VARS = ["mintmp", "rhu", "pre", "prs", "win", "ssd"]


def age_to_years(value: object) -> float:
    """Convert '4岁' / '11月' (years / months) to years as a float."""
    s = str(value).strip()
    m = re.match(r"^(\d+(?:\.\d+)?)\s*(岁|月|天)?$", s)
    if not m:
        return np.nan
    num = float(m.group(1))
    unit = m.group(2)
    if unit == "月":
        return num / 12.0
    if unit == "天":
        return num / 365.25
    return num


def age_group(years: float) -> str:
    if pd.isna(years):
        return "Unknown"
    if years < 2:
        return "0-1 years"
    if years < 4:
        return "2-3 years"
    return ">3 years"


# --------------------------------------------------------------------------
# 1. Daily city-level panel (2014-2020)
# --------------------------------------------------------------------------
def build_daily_panel(path: str) -> pd.DataFrame:
    raw = pd.read_excel(path)
    raw.columns = [str(c).strip() for c in raw.columns]

    df = pd.DataFrame(
        {
            "date": pd.to_datetime(raw["Date"]),
            "cases": (raw["incidence"] * raw["常住人口数"] / 1e5).round().astype("int64"),
            "population": raw["常住人口数"].astype("int64"),
            "incidence": raw["incidence"].astype(float),
        }
    )
    for v in METEO_VARS:
        df[v] = raw[v].astype(float)

    df = df.sort_values("date").reset_index(drop=True)
    df["year"] = df["date"].dt.year
    df["month"] = df["date"].dt.month
    df["day_of_week"] = df["date"].dt.dayofweek + 1  # 1 = Monday ... 7 = Sunday
    df["stratum"] = (
        df["year"].astype(str)
        + "-"
        + df["month"].astype(str).str.zfill(2)
        + "-dow"
        + df["day_of_week"].astype(str)
    )
    cols = [
        "date",
        "year",
        "month",
        "day_of_week",
        "stratum",
        "cases",
        "population",
        "incidence",
    ] + METEO_VARS
    return df[cols]


# --------------------------------------------------------------------------
# 2. Daily counts by district (2014-2020)
# --------------------------------------------------------------------------
def build_district_daily(path: str) -> pd.DataFrame:
    usecols = ["发病日期", "区县", "病例分类", "ID"]
    raw = pd.read_excel(path, usecols=usecols)
    raw["date"] = pd.to_datetime(raw["发病日期"], errors="coerce")
    raw = raw[raw["date"].notna()]
    raw = raw[(raw["date"] >= "2014-01-01") & (raw["date"] <= "2020-12-31")]

    agg = (
        raw.groupby(["date", "区县"], as_index=False)
        .size()
        .rename(columns={"size": "cases", "区县": "district_zh"})
    )
    agg["district"] = agg["district_zh"].map(DISTRICT_EN)

    # complete grid: every calendar day x every district, zero-filled
    calendar = pd.DataFrame({"date": pd.date_range("2014-01-01", "2020-12-31", freq="D")})
    districts = pd.DataFrame(
        {"district": list(DISTRICT_EN.values()), "district_zh": list(DISTRICT_EN.keys())}
    )
    grid = calendar.merge(districts, how="cross")
    agg = grid.merge(agg, on=["date", "district", "district_zh"], how="left")
    agg["cases"] = agg["cases"].fillna(0).astype("int64")
    agg = agg.sort_values(["date", "district"]).reset_index(drop=True)
    return agg[["date", "district", "district_zh", "cases"]]


# --------------------------------------------------------------------------
# 3. Daily counts by subgroup (2014-2020): sex, age group, population
#    classification, case classification
# --------------------------------------------------------------------------
def build_subgroup_daily(path: str) -> pd.DataFrame:
    usecols = ["发病日期", "性别", "年龄", "人群分类", "病例分类"]
    raw = pd.read_excel(path, usecols=usecols)
    raw["date"] = pd.to_datetime(raw["发病日期"], errors="coerce")
    raw = raw[raw["date"].notna()].copy()
    raw = raw[(raw["date"] >= "2014-01-01") & (raw["date"] <= "2020-12-31")].copy()

    raw["age_years"] = raw["年龄"].map(age_to_years)
    raw["age_group"] = raw["age_years"].map(age_group)
    raw["sex"] = raw["性别"].map({"男": "Male", "女": "Female"})
    raw["pop_class"] = raw["人群分类"].map(POP_CLASS_EN).fillna("Other")
    raw["case_class"] = raw["病例分类"].map(CASE_CLASS_EN).fillna("Other")

    flags = {
        "cases_total": pd.Series(True, index=raw.index),
        "cases_male": raw["sex"].eq("Male"),
        "cases_female": raw["sex"].eq("Female"),
        "cases_age_0_1": raw["age_group"].eq("0-1 years"),
        "cases_age_2_3": raw["age_group"].eq("2-3 years"),
        "cases_age_gt3": raw["age_group"].eq(">3 years"),
        "cases_dispersed": raw["pop_class"].eq("Dispersed children"),
        "cases_kindergarten": raw["pop_class"].eq("Kindergarten children"),
        "cases_pop_other": raw["pop_class"].eq("Other"),
        "cases_clinically_diagnosed": raw["case_class"].eq("Clinically diagnosed"),
        "cases_lab_confirmed": raw["case_class"].eq("Laboratory-confirmed"),
    }
    out = pd.DataFrame({"date": raw["date"]})
    for name, flag in flags.items():
        out[name] = flag.astype(int)

    out = out.groupby("date", as_index=False).sum()
    # Re-index on the complete daily calendar so that zero-case days are present
    calendar = pd.DataFrame({"date": pd.date_range("2014-01-01", "2020-12-31", freq="D")})
    out = calendar.merge(out, on="date", how="left").fillna(0)
    for c in out.columns[1:]:
        out[c] = out[c].astype("int64")
    return out


# --------------------------------------------------------------------------
# 4. Design checks (printed to stdout, no files written)
# --------------------------------------------------------------------------
def design_checks(daily: pd.DataFrame) -> None:
    n_days = len(daily)
    n_cases = int(daily["cases"].sum())
    days_per_stratum = daily.groupby("stratum")["date"].transform("size")
    n_controls = int((daily["cases"] * (days_per_stratum - 1)).sum())
    print(f"[check] daily records          : {n_days} (expected 2557)")
    print(f"[check] case-days              : {n_cases:,} (manuscript Table 1: 143,212)")
    print(f"[check] referent (control) days: {n_controls:,} (manuscript Table 1: 489,299)")
    print("[check] Table 2 (mean / SD / min / max):")
    for v in METEO_VARS:
        s = daily[v]
        print(
            f"        {v:7s} {s.mean():8.2f} {s.std(ddof=1):6.2f} "
            f"{s.min():8.2f} {s.max():8.2f}"
        )
    corr = daily[["incidence"] + METEO_VARS].corr(method="spearman")
    print("[check] Spearman r with incidence:")
    print(corr["incidence"].drop("incidence").round(2).to_string())


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cases", required=True, help="case-level extract 2014-2023 (xlsx)")
    ap.add_argument("--daily", required=True, help="daily city panel 2014-2020 (xlsx)")
    ap.add_argument("--out", default="data", help="output directory")
    args = ap.parse_args()

    os.makedirs(args.out, exist_ok=True)

    daily = build_daily_panel(args.daily)
    daily.to_csv(
        os.path.join(args.out, "Xian_HFMD_daily_2014_2020.csv"), index=False, date_format="%Y-%m-%d"
    )

    district = build_district_daily(args.cases)
    district.to_csv(
        os.path.join(args.out, "Xian_HFMD_daily_by_district_2014_2020.csv"),
        index=False,
        date_format="%Y-%m-%d",
    )

    subgroup = build_subgroup_daily(args.cases)
    subgroup.to_csv(
        os.path.join(args.out, "Xian_HFMD_daily_by_subgroup_2014_2020.csv"),
        index=False,
        date_format="%Y-%m-%d",
    )

    print(f"[write] daily panel    : {len(daily):,} rows")
    print(f"[write] district-daily : {len(district):,} rows")
    print(f"[write] subgroup-daily : {len(subgroup):,} rows")
    design_checks(daily)
    return 0


if __name__ == "__main__":
    sys.exit(main())
