"""Offline statistics for wildfire smoke and SURFRAD solar irradiation.

Run from the repository root:
    python scripts/analyze_smoke_statistics.py

Input: data/processed/master_station_days.csv
Output: results/statistics/*.csv, *.md, *.png

Methods:
  - HMS annual smoke-day count trends, 2006-2025 (>=90% coverage)
  - Matched station-year-month smoke vs no-smoke mean comparisons
  - Bootstrap 95% CI for median percent differences, resampling YEARS
  - Station-year-month fixed-effect OLS, controlled for MODIS cloud fraction
    and extraterrestrial horizontal irradiation; SE clustered by calendar year.
  - Relative severity model (none/light/medium/heavy)
  - Cloud-cover sensitivity analysis.
  - All-sky annual GHI, DNI and DHI trends (no MODIS/HMS filter).

This is observational and descriptive; do not interpret coefficients as causal.
"""

from __future__ import annotations
import argparse
import calendar
import math
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
import statsmodels.api as sm

# ===================================================================
# USER SETTINGS (override cloud limit via --max-cloud, etc.)
# ===================================================================
START_YEAR = 2005
END_YEAR = 2025
MONTHS = [6, 7, 8, 9, 10]
MAX_CLOUD_FRACTION = 0.10
MIN_SURFRAD_COVERAGE = 0.98
MIN_ANNUAL_SOLAR_COVERAGE = 0.80
MIN_HMS_COVERAGE_MONTH = 0.90
MIN_HMS_COVERAGE_YEAR = 0.90
MIN_SMOKE_DAYS = 2
MIN_NO_SMOKE_DAYS = 2
BOOTSTRAP_ITERATIONS = 3000
RANDOM_SEED = 637
CLOUD_SENSITIVITIES = [0.01, 0.10, 0.25]
SEVERITIES = ["none", "light", "medium", "heavy"]
STATIONS = {"tbl": "Table Mountain", "fpk": "Fort Peck", "dra": "Desert Rock", "bon": "Bondville"}
VARIABLES = {
    "ghi_kwh_m2": "GHI",
    "dni_kwh_m2": "DNI",
    "dhi_kwh_m2": "DHI",
}
EXTRATERRESTRIAL = "solar_extraterrestrial_kwh_m2"


def load_csv(path: Path):
    df = pd.read_csv(path, parse_dates=["date"])
    required = ["date", "station", "hms_status", "smoke_present", "smoke_density",
                "surfrad_status", "modis_status", "cloud_fraction", "ghi_coverage",
                "dni_coverage", "dhi_coverage", *VARIABLES, EXTRATERRESTRIAL]
    missing = [name for name in required if name not in df.columns]
    if missing:
        raise ValueError(f"Input CSV missing required columns: {missing}")
    df["year"] = df.date.dt.year
    df["month"] = df.date.dt.month
    df["station"] = df.station.astype(str).str.lower().str.strip()
    df["smoke_density"] = df.smoke_density.fillna("unknown").astype(str).str.lower().str.strip()
    for c in ["smoke_present", "cloud_fraction", "ghi_coverage", "dni_coverage",
              "dhi_coverage", *VARIABLES, EXTRATERRESTRIAL]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df = df[df.year.between(START_YEAR, END_YEAR)
            & df.month.isin(MONTHS) & df.station.isin(STATIONS)].copy()
    if df.duplicated(["station", "date"]).any():
        raise ValueError("Duplicate station/date rows in master CSV")
    # Smoke detection can be valid when its severity is ungraded.
    df["hms_classified"] = df.hms_status.eq("ok") & df.smoke_present.isin([0, 1])
    # Matched severity data follow existing final-figures policy:
    # exclude smoke-positive days with an unknown density label.
    df["graded_smoke_classification"] = df.hms_classified & df.smoke_density.isin(SEVERITIES)
    df["radiation_ok"] = (df.surfrad_status.eq("ok")
                           & df[["ghi_coverage", "dni_coverage", "dhi_coverage"]].ge(MIN_SURFRAD_COVERAGE).all(axis=1)
                           & df[list(VARIABLES)[:3]].ge(0).all(axis=1)
                           & df[list(VARIABLES)[:3]].notna().all(axis=1)
                           & df[EXTRATERRESTRIAL].gt(0))
    df["block"] = df.station + "_" + df.year.astype(str) + "_" + df.month.astype(str)
    return df


def quality_audit(df):
    return pd.DataFrame([
        ("station_days_total", len(df)),
        ("hms_classified_days_including_ungraded", int(df.hms_classified.sum())),
        ("hms_smoke_days_all_grades", int((df.hms_classified & df.smoke_present.eq(1)).sum())),
        ("hms_no_smoke_days", int((df.hms_classified & df.smoke_present.eq(0)).sum())),
        ("hms_classification_missing", int((~df.hms_classified).sum())),
        ("smoke_light_days", int((df.smoke_density == "light").sum())),
        ("smoke_medium_days", int((df.smoke_density == "medium").sum())),
        ("smoke_heavy_days", int((df.smoke_density == "heavy").sum())),
        ("smoke_unknown_density_days", int((df.smoke_present.eq(1) & df.smoke_density.eq("unknown")).sum())),
    ], columns=["statistic", "count"])


def annual_smoke_trends(df):
    records = []
    trend = []
    for station in STATIONS:
        for year in range(START_YEAR, END_YEAR + 1):
            g = df[(df.station == station) & (df.year == year)]
            n_expected = sum(calendar.monthrange(year, m)[1] for m in MONTHS)
            n_hms = int(g.hms_classified.sum())
            n_smoke = int((g.hms_classified & g.smoke_present.eq(1)).sum())
            n_no_smoke = int((g.hms_classified & g.smoke_present.eq(0)).sum())
            pct = n_hms / n_expected
            records.append(dict(station=station, station_name=STATIONS[station],
                                year=year, expected_days=n_expected, hms_known_days=n_hms,
                                smoke_days=n_smoke, no_smoke_days=n_no_smoke,
                                hms_coverage=pct,
                                eligible_for_trend=year >= 2006 and pct >= MIN_HMS_COVERAGE_YEAR))
    annual = pd.DataFrame(records)
    for station in STATIONS:
        s = annual[(annual.station == station) & annual.eligible_for_trend]
        n = len(s)
        if n < 3:
            continue
        fit = stats.linregress(s.year, s.smoke_days)
        crit = stats.t.ppf(.975, n - 2)
        trend.append(dict(station=station, station_name=STATIONS[station],
                          n_years=n, first_year=int(s.year.min()), last_year=int(s.year.max()),
                          smoke_days_per_year_slope=fit.slope,
                          slope_ci_lower=fit.slope-crit*fit.stderr,
                          slope_ci_upper=fit.slope+crit*fit.stderr,
                          p_value=fit.pvalue, r_squared=fit.rvalue**2,
                          smoke_days_first_valid=int(s.iloc[0].smoke_days),
                          smoke_days_last_valid=int(s.iloc[-1].smoke_days)))
    return annual, pd.DataFrame(trend)



def annual_solar_resource_trends(df, min_annual_coverage=MIN_ANNUAL_SOLAR_COVERAGE):
    """Annual all-sky SURFRAD availability: independent of smoke/cloud filtering.

    An annual mean requires >=80% of June-October days with all three
    radiation variables measured to >=98% daytime coverage. Years with fewer
    observations are retained in the annual CSV but excluded from trend fits.
    """
    valid = (df.surfrad_status.eq("ok")
             & df[["ghi_coverage", "dni_coverage", "dhi_coverage"]]
               .ge(MIN_SURFRAD_COVERAGE).all(axis=1)
             & df[list(VARIABLES)].notna().all(axis=1)
             & df[list(VARIABLES)].ge(0).all(axis=1))
    annual_records = []
    for station, name in STATIONS.items():
        for year in range(START_YEAR, END_YEAR+1):
            season = df[(df.station==station) & (df.year==year)]
            valid_season = season.loc[valid.loc[season.index]]
            expected = sum(calendar.monthrange(year, m)[1] for m in MONTHS)
            n = len(valid_season)
            row = dict(station=station, station_name=name, year=year,
                       expected_days=expected, valid_days=n,
                       annual_coverage=n/expected,
                       eligible_for_trend=n/expected >= min_annual_coverage)
            for col, metric in VARIABLES.items():
                row[f"{metric.lower()}_mean"] = valid_season[col].mean() if n else np.nan
            annual_records.append(row)
    annual = pd.DataFrame(annual_records)
    rows = []
    for station, name in STATIONS.items():
        eligible = annual[(annual.station==station) & annual.eligible_for_trend]
        for col, metric in VARIABLES.items():
            subset = eligible[eligible[f"{metric.lower()}_mean"].notna()]
            if len(subset) < 3:
                continue
            fit = stats.linregress(subset.year.to_numpy(float),
                                   subset[f"{metric.lower()}_mean"].to_numpy(float))
            base = subset[f"{metric.lower()}_mean"].mean()
            crit = stats.t.ppf(.975, len(subset)-2)
            rows.append(dict(station=station, station_name=name, metric=metric,
                             n_years=len(subset),
                             first_eligible_year=int(subset.year.min()),
                             last_eligible_year=int(subset.year.max()),
                             mean_kwh_m2_per_day=base,
                             slope_kwh_m2_per_day_per_decade=fit.slope*10,
                             slope_ci_lower_per_decade=(fit.slope-crit*fit.stderr)*10,
                             slope_ci_upper_per_decade=(fit.slope+crit*fit.stderr)*10,
                             percent_change_per_decade=100*fit.slope*10/base if base else np.nan,
                             p_value_ols_annual=fit.pvalue, r_squared=fit.rvalue**2,
                             min_annual_coverage=min_annual_coverage))
    return annual, pd.DataFrame(rows)

def matched_data(df, cloud_fraction):
    valid = (df.graded_smoke_classification & df.radiation_ok
             & df.modis_status.eq("ok")
             & df.cloud_fraction.between(0, cloud_fraction))
    rows = []
    valid_blocks = []
    for (station, year, month), g in df.groupby(["station", "year", "month"], sort=True):
        hms_coverage = g.graded_smoke_classification.sum() / calendar.monthrange(year, month)[1]
        v = g[valid.loc[g.index]]
        smoky = v[v.smoke_present.eq(1)]
        clear = v[v.smoke_present.eq(0)]
        enough = (len(smoky) >= MIN_SMOKE_DAYS and len(clear) >= MIN_NO_SMOKE_DAYS
                  and hms_coverage >= MIN_HMS_COVERAGE_MONTH)
        if not enough:
            continue
        row = dict(station=station, station_name=STATIONS[station],year=year,month=month,
                   block=g.block.iloc[0],hms_coverage=hms_coverage,
                   n_smoke_days=len(smoky),n_no_smoke_days=len(clear))
        for col, name in VARIABLES.items():
            key = name.lower().replace(" ", "_")
            sm_mean = smoky[col].mean()
            cl_mean = clear[col].mean()
            row[f"{key}_smoke_mean"] = sm_mean
            row[f"{key}_no_smoke_mean"] = cl_mean
            row[f"{key}_absolute_difference"] = sm_mean - cl_mean
            row[f"{key}_percent_difference"] = (100*(sm_mean-cl_mean)/cl_mean
                                                 if cl_mean > 0 else np.nan)
        rows.append(row)
        valid_blocks.append(row["block"])
    matched_blocks = pd.DataFrame(rows)
    matched_days = df.loc[valid & df.block.isin(valid_blocks)].copy()
    return matched_blocks, matched_days


def bootstrap_median_ci(years, values, seed=RANDOM_SEED):
    """Cluster bootstrap resamples all station-month block observations together by year."""
    yrs = np.asarray(years)
    vals = np.asarray(values, float)
    good = np.isfinite(vals)
    yrs, vals = yrs[good], vals[good]
    unique_years = np.unique(yrs)
    if len(unique_years) < 4:
        return np.nan, np.nan
    year_arrays = [vals[yrs==y] for y in unique_years]
    rng = np.random.default_rng(seed)
    medians = np.empty(BOOTSTRAP_ITERATIONS)
    for i in range(BOOTSTRAP_ITERATIONS):
        selection = rng.integers(0, len(year_arrays), size=len(year_arrays))
        medians[i] = np.median(np.concatenate([year_arrays[j] for j in selection]))
    return tuple(np.percentile(medians, [2.5, 97.5]))


def paired_summary(blocks):
    rows = []
    if blocks.empty:
        return pd.DataFrame()
    scopes = [("all_stations",blocks)] + [(site, blocks[blocks.station==site]) for site in STATIONS]
    for scope,g in scopes:
        if len(g) < 1:
            continue
        for col,name in VARIABLES.items():
            key=name.lower().replace(" ","_")
            pct=g[f"{key}_percent_difference"].to_numpy(float)
            good=np.isfinite(pct)
            y=g.year.to_numpy()[good]
            vals=pct[good]
            ci=bootstrap_median_ci(y, vals)
            rows.append(dict(scope=scope, metric=name, n_matched_blocks=len(vals),
                             n_independent_years=len(np.unique(y)),
                             n_smoke_days=int(g.n_smoke_days.sum()),
                             n_no_smoke_days=int(g.n_no_smoke_days.sum()),
                             median_difference_percent=float(np.median(vals)),
                             mean_difference_percent=float(np.mean(vals)),
                             median_ci_low=ci[0], median_ci_high=ci[1],
                             n_negative=int((vals<0).sum()),
                             n_positive=int((vals>0).sum()),
                             wilcoxon_p_exploratory=(float(stats.wilcoxon(vals).pvalue)
                                                      if len(vals)>1 else np.nan)))
    return pd.DataFrame(rows)


def demean_within_block(data, columns):
    for col in columns:
        data[f"{col}_demeaned"] = data[col] - data.groupby("block")[col].transform("mean")
    return data


def year_clustered_regressions(matched_days, severity=False):
    """Within station-year-month fixed effects with controls; year-clustered errors."""
    if matched_days.empty:
        return pd.DataFrame()
    d=matched_days.copy()
    treatment = ["smoke_present"]
    if severity:
        treatment = []
        for c in ["light", "medium", "heavy"]:
            d[f"is_{c}"] = (d.smoke_density == c).astype(float)
            treatment.append(f"is_{c}")
    cols = treatment + ["cloud_fraction",EXTRATERRESTRIAL] + list(VARIABLES)
    d=d.dropna(subset=cols).copy()
    demean_within_block(d, cols)
    predictors=treatment+["cloud_fraction",EXTRATERRESTRIAL]
    X=d[[f"{col}_demeaned" for col in predictors]]
    if len(d.year.unique()) < 5:
        return pd.DataFrame()
    rows=[]
    n_years=d.year.nunique()
    df=n_years - 1
    tcrit=stats.t.ppf(.975,df)
    for outcome,name in VARIABLES.items():
        m=sm.OLS(d[f"{outcome}_demeaned"],X).fit(
            cov_type="cluster", cov_kwds={"groups":d.year},use_t=True)
        for variable in treatment:
            key=f"{variable}_demeaned"
            est=float(m.params[key]); se=float(m.bse[key]);
            tt=est/se if se>0 else np.nan
            p=2*stats.t.sf(abs(tt),df) if np.isfinite(tt) else np.nan
            baseline = d.loc[d.smoke_density.eq("none"),outcome].mean()
            rows.append(dict(outcome=name, treatment=(variable.replace("is_", "") if severity else "any smoke"),
                             coefficient=est, unit="kWh/m²/day",
                             ci_low=est-tcrit*se,ci_high=est+tcrit*se,
                             std_error_year_clustered=se,
                             p_value_approx=p,
                             no_smoke_mean=baseline,
                             relative_percent_vs_control_mean=100*est/baseline if baseline>0 else np.nan,
                             relative_ci_low=100*(est-tcrit*se)/baseline if baseline>0 else np.nan,
                             relative_ci_high=100*(est+tcrit*se)/baseline if baseline>0 else np.nan,
                             n_station_days=len(d),n_smoke_days=int(d.smoke_present.eq(1).sum()),
                             n_no_smoke_days=int(d.smoke_present.eq(0).sum()),
                             n_matched_blocks=d.block.nunique(),n_year_clusters=n_years,
                             controls="station×year×month FE, MODIS cloud fraction, extraterrestrial irradiation"))
    return pd.DataFrame(rows)




def station_specific_regressions(matched_days):
    """Re-fit the exact primary fixed-effects model separately at each station.

    Uses the same eligible station-month-year blocks as the pooled model;
    does NOT change the filtering, controls, or variance calculation.
    """
    frames = []
    for code, label in STATIONS.items():
        subset = matched_days[matched_days.station.eq(code)].copy()
        if subset.year.nunique() < 5:
            print(f"Skipping {label}: fewer than 5 distinct calendar years.")
            continue
        result = year_clustered_regressions(subset, severity=False)
        if result.empty:
            continue
        result.insert(0, "station_name", label)
        result.insert(0, "station", code)
        frames.append(result)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


def plot_station_specific_effects(results, target):
    """Three panels: adjusted smoke/non-smoke difference by station (95% CI)."""
    if results.empty:
        return
    fig, axes = plt.subplots(1, 3, figsize=(15, 5.5), sharex=True)
    colors = {"GHI":"#0072B2", "DNI":"#009E73", "DHI":"#CC79A7"}
    stations = list(STATIONS)
    for ax, metric in zip(axes, VARIABLES.values()):
        sub = results[results.outcome.eq(metric)].set_index("station").reindex(stations)
        y = sub.relative_percent_vs_control_mean.to_numpy(dtype=float)
        lo = sub.relative_ci_low.to_numpy(dtype=float)
        hi = sub.relative_ci_high.to_numpy(dtype=float)
        ax.errorbar(np.arange(len(stations)), y,
                    yerr=[np.maximum(0, y - lo), np.maximum(0, hi - y)],
                    marker="o", linestyle="none", markersize=7,
                    capsize=4, elinewidth=2, color=colors[metric])
        ax.axhline(0, color="#4a4a4a", linewidth=1)
        ax.set_title(metric, fontsize=14, fontweight="bold")
        ax.set_ylabel("Adjusted difference vs. no-smoke mean (%)")
        ax.set_xticks(np.arange(len(stations)), [STATIONS[s] for s in stations], rotation=35, ha="right")
        ax.grid(axis="y", alpha=0.23)
    fig.suptitle("Smoke versus no-smoke irradiation by location", fontsize=16)
    fig.text(0.5, 0.045, "Station-year-month comparisons; 95% CIs with year-clustered standard errors."
             " Associations, not causal effects.", ha="center", fontsize=10)
    fig.tight_layout(rect=[0, 0.12, 1, 0.92])
    fig.savefig(target, dpi=300, bbox_inches="tight")
    plt.close(fig)


def print_station_specific_table(results):
    if results.empty:
        print("No station-specific adjusted models could be estimated.")
        return
    summary = results[["station_name", "outcome", "coefficient", "ci_low",
                       "ci_high", "relative_percent_vs_control_mean",
                       "p_value_approx", "n_station_days", "n_matched_blocks",
                       "n_year_clusters"]].copy()
    summary.columns = ["Station", "Metric", "Diff (kWh/m²/day)", "CI lower", "CI upper",
                       "Relative diff (%)", "p-value", "Days", "Blocks", "Years"]
    for col in ["Diff (kWh/m²/day)", "CI lower", "CI upper", "Relative diff (%)"]:
        summary[col] = summary[col].map(lambda v: f"{v:+.3f}")
    summary["p-value"] = summary["p-value"].map(lambda v: f"{v:.3g}")
    print("\nADJUSTED SMOKE VS NON-SMOKE BY STATION")
    print(summary.to_string(index=False))

def sensitivity_table(df, default_cloud):
    rows=[]
    thresholds=sorted(set(CLOUD_SENSITIVITIES+[default_cloud]))
    for cloud in thresholds:
        blocks,days=matched_data(df,cloud)
        regression=year_clustered_regressions(days,severity=False)
        if regression.empty:
            for name in VARIABLES.values():
                rows.append(dict(cloud_fraction_limit=cloud,metric=name,
                                 n_matched_blocks=len(blocks),n_days=len(days),
                                 n_year_clusters=days.year.nunique() if len(days) else 0,
                                 adjusted_smoke_difference=np.nan,
                                 adjusted_ci_low=np.nan,adjusted_ci_high=np.nan,
                                 adjusted_relative_percent=np.nan))
            continue
        for _,r in regression.iterrows():
            rows.append(dict(cloud_fraction_limit=cloud,metric=r.outcome,
                             n_matched_blocks=r.n_matched_blocks,n_days=r.n_station_days,
                             n_year_clusters=r.n_year_clusters,
                             adjusted_smoke_difference=r.coefficient,
                             adjusted_ci_low=r.ci_low,adjusted_ci_high=r.ci_high,
                             adjusted_relative_percent=r.relative_percent_vs_control_mean))
    return pd.DataFrame(rows)


def plot_severity(reg, target: Path):
    fig,axes=plt.subplots(1,3,figsize=(15,4.8),sharex=True)
    palette={"GHI":"#1f77b4","DNI":"#2ca02c","DHI":"#9467bd"}
    for ax,metric in zip(np.ravel(axes),VARIABLES.values()):
        sub=reg[reg.outcome==metric].set_index("treatment").reindex(["light","medium","heavy"])
        y=sub.relative_percent_vs_control_mean.to_numpy(float)
        lo=sub.relative_ci_low.to_numpy(float)
        hi=sub.relative_ci_high.to_numpy(float)
        x=np.arange(3)
        ax.errorbar(x,y,yerr=[y-lo,hi-y],color=palette[metric],fmt="o",capsize=5,ms=8,linewidth=2)
        ax.axhline(0,color="black",lw=1)
        ax.set_xticks(x,["Light","Medium","Heavy"])
        ax.set_ylabel("Adjusted difference (% of no-smoke mean)")
        ax.set_title(metric)
        ax.grid(axis="y",alpha=.22)
    fig.suptitle("Smoke severity and solar resource response\nAdjusted associations, 95% CIs clustered by year",fontsize=16)
    fig.tight_layout(rect=[0,0,1,.92])
    fig.savefig(target,dpi=220,bbox_inches="tight")
    plt.close(fig)


def sfnum(value,digits=2):
    return "NA" if not np.isfinite(value) else f"{value:.{digits}f}"


def save_markdown(out, audit, trends, solar_trends, paired, adjusted, station_adjusted, severity, sensitivity, threshold):
    metrics = ["GHI","DNI","DHI"]
    dat = {r["statistic"]: int(r["count"]) for _,r in audit.iterrows()}
    matched_any = adjusted[adjusted.treatment.eq("any smoke")]
    n_matched=int(matched_any.iloc[0].n_matched_blocks)
    n_days=int(matched_any.iloc[0].n_station_days)
    years=int(matched_any.iloc[0].n_year_clusters)
    s=["# Statistical findings: wildfire smoke and solar irradiation", "",
       f"**Study:** June–October, {START_YEAR}–{END_YEAR}, four SURFRAD stations.",
       f"**Primary filters:** MODIS cloud fraction ≤ {threshold:.0%}; SURFRAD daylight coverage ≥ {MIN_SURFRAD_COVERAGE:.0%}; monthly HMS coverage ≥ {MIN_HMS_COVERAGE_MONTH:.0%}; minimum {MIN_SMOKE_DAYS} smoky and {MIN_NO_SMOKE_DAYS} nonsmoky days per station-year-month.",
       "", "## Data audit", "",
       f"- {dat['station_days_total']:,} station-days in the full study; {dat['hms_smoke_days_all_grades']:,} HMS smoke days, {dat['hms_no_smoke_days']:,} HMS non-smoke days, {dat['hms_classification_missing']:,} missing HMS station-days.",
       f"- {dat['smoke_light_days']:,} light, {dat['smoke_medium_days']:,} medium, {dat['smoke_heavy_days']:,} heavy smoke days; {dat['smoke_unknown_density_days']:,} smoke days with unknown density (excluded from primary matched analysis).",
       f"- **Primary inferential sample:** {n_matched} matched station-year-month blocks; {n_days:,} station-days; {years} unique calendar years.",
       "", "## Primary result: adjusted smoke versus non-smoke comparisons", "",
       "Within each station-year-month, the model subtracts the block mean (equivalent to station × year × month fixed effects), then adjusts for MODIS cloud fraction and extraterrestrial horizontal irradiation. Standard errors are clustered by calendar year; approximate two-sided t-based p-values use number of year clusters minus one degrees of freedom.",
       "", "| Metric | Adjusted smoke difference (95% CI) | Relative to no-smoke mean | Approx. p |", "|---|---:|---:|---:|"]
    for metric in metrics:
        r=matched_any[matched_any.outcome.eq(metric)].iloc[0]
        s.append(f"| {metric} | {sfnum(r.coefficient,3)} ({sfnum(r.ci_low,3)}, {sfnum(r.ci_high,3)}) {r.unit} | {sfnum(r.relative_percent_vs_control_mean,1)}% | {r.p_value_approx:.2g} |")
    s += ["", "## Location-specific adjusted associations", "",
          "The primary regression was re-estimated independently for each station, using exactly its matched observations. CIs/p-values use calendar-year clustering within that station; smaller samples imply greater uncertainty.", "",
          "| Station | Metric | Adjusted difference (kWh/m²/day) | 95% CI | Relative change | Approx. p | Days | Blocks |",
          "|---|---|---:|---:|---:|---:|---:|---:|"]
    for _,r in station_adjusted.iterrows():
        s.append(f"| {r.station_name} | {r.outcome} | {sfnum(r.coefficient,3)} | ({sfnum(r.ci_low,3)}, {sfnum(r.ci_high,3)}) | {sfnum(r.relative_percent_vs_control_mean,1)}% | {r.p_value_approx:.2g} | {int(r.n_station_days)} | {int(r.n_matched_blocks)} |")
    s += ["", "**Important:** These are conditional observational associations, not causal estimates of what the smoke alone did. The sample is limited to matched, low-cloud station-month-year blocks.",
          "", "## Unadjusted matched-block medians", "",
          "Median of each block's percentage change: `100 × (mean smoke-day irradiation − mean no-smoke-day irradiation) / mean no-smoke-day irradiation`. Bootstrap confidence intervals resample **calendar years** (not individual station-days), retaining all eligible stations and months for sampled years.",
          "", "| Metric | Median within-month percent difference (95% bootstrap CI) | Blocks with positive change |", "|---|---:|---:|"]
    for metric in metrics:
        r=paired[(paired.scope=="all_stations")&(paired.metric==metric)].iloc[0]
        s.append(f"| {metric} | {sfnum(r.median_difference_percent,1)}% ({sfnum(r.median_ci_low,1)}%, {sfnum(r.median_ci_high,1)}%) | {int(r.n_positive)}/{int(r.n_matched_blocks)} |")
    s += ["", "## Long-term solar resource availability (all-sky annual trends)", "",
          f"These descriptive trends use June–October annual mean daily GHI, DNI, and DHI with ≥{MIN_SURFRAD_COVERAGE:.0%} SURFRAD daytime measurement coverage. "
          "They intentionally include smoky AND non-smoky, cloudy AND clear days. "
          f"An annual mean is used for the trend only when ≥{float(solar_trends.min_annual_coverage.iloc[0]):.0%} of the season has qualifying measurements. "
          "They are not the same sample or model as the matched low-cloud smoke comparisons.", "",
          "| Station | Metric | Eligible years | Mean (kWh/m²/day) | Trend (%/decade) | 95% slope CI (kWh/m²/day/decade) | p-value |",
          "|---|---|---:|---:|---:|---:|---:|"]
    for _, r in solar_trends.iterrows():
        s.append(f"| {r.station_name} | {r.metric} | {int(r.n_years)} ({int(r.first_eligible_year)}–{int(r.last_eligible_year)}) | "
                 f"{r.mean_kwh_m2_per_day:.3f} | {r.percent_change_per_decade:+.2f}% | "
                 f"[{r.slope_ci_lower_per_decade:+.3f}, {r.slope_ci_upper_per_decade:+.3f}] | {r.p_value_ols_annual:.3f} |")
    s += ["", "Caution: These fits use annual averages and ordinary least squares; "
          "year-to-year weather variation, missing data, instrument changes and potential autocorrelation may affect interpretation. "
          "Absence of a statistically significant trend does not prove that smoke has no effect.", ""]
    s += ["", "## Changes in HMS-detected smoke-day counts", "",
          "Linear regression of **number of smoke days per June–October season** versus calendar year. The first partial HMS season (2005) is excluded; years with <90% valid HMS classifications are excluded. All detected smoky days are counted, including ones with unknown density.",
          "", "| Station | Years | Change in smoke days per year (95% CI) | Approx. p |", "|---|---:|---:|---:|"]
    for _,r in trends.iterrows():
        s.append(f"| {r.station_name} | {int(r.n_years)} | +{sfnum(r.smoke_days_per_year_slope)} ({sfnum(r.slope_ci_lower)}, {sfnum(r.slope_ci_upper)}) | {r.p_value:.2g} |")
    s += ["", "**Caution:** A trend in satellite-detected smoke-day classifications cannot, by itself, establish a climate-driven trend. HMS detection practices and the availability of imagery can change over time.",
          "", "## Smoke-density association: adjusted effect versus no smoke", "",
          "| Metric | Light | Medium | Heavy |", "|---|---:|---:|---:|"]
    for metric in metrics:
        sg=severity[severity.outcome==metric].set_index("treatment")
        s.append("| "+metric+" | "+" | ".join(f"{sg.loc[c,'relative_percent_vs_control_mean']:+.1f}%" for c in ["light","medium","heavy"])+" |")
    s += ["", "These are associations from the same matched blocks, not three randomized groups. HMS light/medium/heavy classifications are categorical plume labels, not calibrated aerosol optical depth or surface PM2.5.",
          "", "## Cloud threshold sensitivity", "",
          "| Max MODIS cloud fraction | Matched blocks | Station-days | GHI change (kWh/m²/day) | DNI change | DHI change |", "|---:|---:|---:|---:|---:|---:|"]
    for cl in sorted(sensitivity.cloud_fraction_limit.unique()):
        r=sensitivity[sensitivity.cloud_fraction_limit==cl].set_index("metric")
        s.append(f"| {cl:.0%} | {int(r.iloc[0].n_matched_blocks)} | {int(r.iloc[0].n_days)} | {sfnum(r.loc['GHI','adjusted_smoke_difference'],3)} | {sfnum(r.loc['DNI','adjusted_smoke_difference'],3)} | {sfnum(r.loc['DHI','adjusted_smoke_difference'],3)} |")
    s += ["", "## Statistical interpretation and limitations", "",
          "1. Positive DHI and decreasing DNI are consistent with aerosol scattering/attenuation, but station-level smoke classification cannot establish the actual optical depth of the plume at the measurement time.",
          "2. Restricting to low-cloud days reduces obvious cloud confounding, but MODIS cloud fractions refer to a 1° grid cell, not exact station-level cloud. Thick smoke may also be misclassified as cloud.",
          "3. Using station-year-month blocks minimizes seasonal and geographic mixing; adding day-specific extraterrestrial irradiation helps account for solar geometry. Unmeasured weather/aerosol conditions and within-month variability remain.",
          "4. P-values and confidence intervals are **exploratory** given only a modest number of calendar-year clusters, spatial/weather dependence, selective matching, multiple outcomes and possible HMS detection changes.",
          "5. The analysis uses irradiance **integrated over the day** (kWh/m²/day), so the reported effects should not be labeled hourly W/m² changes.",
          "6. The descriptive HMS smoke count includes smoke-positive days with unknown density, while the radiation comparisons exclude them to match the current graph-generation code. These rules should be made explicit in the methods.",
          "", "## Reproduce", "", "```powershell", "python scripts/analyze_smoke_statistics.py", "```", "",
          "This script reads only `data/processed/master_station_days.csv`; it does not download NOAA or NASA data.", "", "Install additional statistical dependencies if necessary: `python -m pip install scipy statsmodels`.", ""]
    (out/"STATISTICAL_FINDINGS.md").write_text("\n".join(s),encoding="utf-8")


def create_results_table(out, audit, trends, solar_trends, paired, adjusted, station_adjusted, severity, sensitivity, threshold):
    """Create ONE sortable table of every result, plus an easy-to-read Markdown table.

    The flat CSV contains both significant and nonsignificant findings; no
    selection is made based on direction, magnitude, or p-value.
    """
    rows = []

    def add(analysis, scope, metric, comparison, estimate, unit,
            ci_low=np.nan, ci_high=np.nan, p_value=np.nan,
            relative_change_percent=np.nan, n_days=np.nan,
            n_smoke=np.nan, n_no_smoke=np.nan,
            n_blocks=np.nan, n_years=np.nan,
            cloud_limit=np.nan, note=""):
        rows.append({
            "Analysis": analysis,
            "Station / scope": scope,
            "Measurement": metric,
            "Comparison": comparison,
            "Estimate": estimate,
            "Unit": unit,
            "95% CI lower": ci_low,
            "95% CI upper": ci_high,
            "p-value": p_value,
            "Relative change (%)": relative_change_percent,
            "Total qualifying days": n_days,
            "Smoke days": n_smoke,
            "No-smoke days": n_no_smoke,
            "Matched station-month-years": n_blocks,
            "Independent years": n_years,
            "Max cloud fraction": cloud_limit,
            "Method / notes": note,
        })

    for _, r in audit.iterrows():
        add("Data audit", "All stations", r.statistic, "Count", int(r["count"]),
            "station-days", note="Unfiltered HMS classification audit; not all observations pass radiation/cloud filters")

    for _, r in adjusted.iterrows():
        add("Adjusted: any smoke", "All stations", r.outcome,
            "Smoke versus no smoke", r.coefficient, r.unit,
            r.ci_low, r.ci_high, r.p_value_approx,
            r.relative_percent_vs_control_mean,
            r.n_station_days, r.n_smoke_days, r.n_no_smoke_days,
            r.n_matched_blocks, r.n_year_clusters, threshold,
            "Station-year-month fixed effects; MODIS cloud + solar geometry controls; SE clustered by year")

    for _, r in station_adjusted.iterrows():
        add("Adjusted: any smoke by station", r.station_name, r.outcome,
            "Smoke versus no smoke", r.coefficient, r.unit,
            r.ci_low, r.ci_high, r.p_value_approx,
            r.relative_percent_vs_control_mean,
            r.n_station_days, r.n_smoke_days, r.n_no_smoke_days,
            r.n_matched_blocks, r.n_year_clusters, threshold,
            "Separate station regression; station-year-month fixed effects; year-clustered SE")

    for _, r in severity.iterrows():
        add("Adjusted: smoke severity", "All stations", r.outcome,
            f"{r.treatment.title()} versus no smoke", r.coefficient, r.unit,
            r.ci_low, r.ci_high, r.p_value_approx,
            r.relative_percent_vs_control_mean,
            r.n_station_days, r.n_smoke_days, r.n_no_smoke_days,
            r.n_matched_blocks, r.n_year_clusters, threshold,
            "Category-specific adjusted association; SE clustered by year")

    for _, r in paired.iterrows():
        add("Within-month median", "All stations" if r.scope=="all_stations" else STATIONS.get(r.scope,r.scope),
            r.metric, "Median smoke versus no-smoke percent difference",
            r.median_difference_percent, "%", r.median_ci_low, r.median_ci_high,
            r.wilcoxon_p_exploratory, r.median_difference_percent,
            r.n_smoke_days + r.n_no_smoke_days, r.n_smoke_days, r.n_no_smoke_days,
            r.n_matched_blocks, r.n_independent_years, threshold,
            "Bootstrap 95% CI resamples calendar years; Wilcoxon p-value exploratory and not year-clustered")

    for _, r in trends.iterrows():
        add("Annual smoke-day trend", r.station_name, "HMS smoke days",
            f"Slope: {int(r.first_year)}–{int(r.last_year)}", r.smoke_days_per_year_slope,
            "days per year", r.slope_ci_lower, r.slope_ci_upper, r.p_value,
            n_years=r.n_years,
            note="Linear trend of detected June–October smoke-day counts; excludes incomplete HMS years")

    for _, r in solar_trends.iterrows():
        add("Annual all-sky solar resource trend", r.station_name, r.metric,
            f"Annual June–October mean, {int(r.first_eligible_year)}–{int(r.last_eligible_year)}",
            r.slope_kwh_m2_per_day_per_decade,
            "kWh/m²/day per decade",
            r.slope_ci_lower_per_decade, r.slope_ci_upper_per_decade,
            r.p_value_ols_annual,
            r.percent_change_per_decade,
            n_years=r.n_years,
            note="All sky, smoke & nonsmoke; annual mean requires 80% season coverage; OLS across annual means. Separate from low-cloud regressions")

    for _, r in sensitivity.iterrows():
        add("Cloud sensitivity", "All stations", r.metric,
            f"Smoke versus no smoke, cloud limit {r.cloud_fraction_limit:.0%}",
            r.adjusted_smoke_difference,
            "kWh/m²/day",
            r.adjusted_ci_low, r.adjusted_ci_high,
            relative_change_percent=r.adjusted_relative_percent,
            n_days=r.n_days, n_blocks=r.n_matched_blocks,
            n_years=r.n_year_clusters, cloud_limit=r.cloud_fraction_limit,
            note="Re-fits matched station-year-month model at the stated cloud threshold")

    result=pd.DataFrame(rows)
    result.to_csv(out/"ALL_STATISTICAL_RESULTS_TABLE.csv", index=False,
                  float_format="%.8g")

    # A compact, readable report with a dedicated table for each type of statistic.
    def fm(v, decimals=2):
        try:
            v=float(v)
            return f"{v:+.{decimals}f}" if np.isfinite(v) else "—"
        except (TypeError,ValueError):
            return "—"

    def p_str(v):
        try:
            x=float(v)
            return f"{x:.2g}" if np.isfinite(x) else "—"
        except (TypeError,ValueError):
            return "—"

    md=["# Statistical results — wildfire smoke and solar irradiation", "",
        f"Study period: June–October {START_YEAR}–{END_YEAR}, four SURFRAD stations. Primary maximum MODIS cloud fraction: {threshold:.0%}.",
        "", "Each table includes all results, regardless of significance or direction. Results are observational, not causal.",
        "", "## Adjusted smoke versus non-smoke (primary model)", "",
        "| Measurement | Difference (kWh/m²/day unless stated) | 95% CI | Relative change | p-value | Sample |",
        "|---|---:|---:|---:|---:|---:|"]
    for _, r in adjusted.iterrows():
        estimate=fm(r.coefficient,3)
        unit="kWh/m²/day"
        md.append(f"| {r.outcome} | {estimate} {unit} | [{fm(r.ci_low,3)}, {fm(r.ci_high,3)}] | {fm(r.relative_percent_vs_control_mean,1)}% | {p_str(r.p_value_approx)} | {int(r.n_station_days):,} days / {int(r.n_matched_blocks)} blocks |")
    md += ["", "## Adjusted smoke versus non-smoke by station", "",
           "Same qualifying observations and controls as the pooled model; model re-estimated separately for each station. All comparisons shown, including nonsignificant results.", "",
           "| Station | Measurement | Adjusted difference (kWh/m²/day) | 95% CI | Relative change | p-value | Days | Matched blocks | Years |",
           "|---|---|---:|---:|---:|---:|---:|---:|---:|"]
    for _,r in station_adjusted.iterrows():
        md.append(f"| {r.station_name} | {r.outcome} | {fm(r.coefficient,3)} | [{fm(r.ci_low,3)}, {fm(r.ci_high,3)}] | {fm(r.relative_percent_vs_control_mean,1)}% | {p_str(r.p_value_approx)} | {int(r.n_station_days)} | {int(r.n_matched_blocks)} | {int(r.n_year_clusters)} |")
    md += ["", "## Unadjusted within-month matched comparisons (all stations)", "",
           "| Measurement | Median difference | 95% year-bootstrap CI | Positive blocks | p-value (exploratory Wilcoxon) |",
           "|---|---:|---:|---:|---:|"]
    for _,r in paired[paired.scope.eq("all_stations")].iterrows():
        md.append(f"| {r.metric} | {fm(r.median_difference_percent,1)}% | [{fm(r.median_ci_low,1)}%, {fm(r.median_ci_high,1)}%] | {int(r.n_positive)}/{int(r.n_matched_blocks)} | {p_str(r.wilcoxon_p_exploratory)} |")
    md += ["", "## Adjusted smoke-severity comparison", "",
           "| Measurement | Severity | Difference | 95% CI | Relative change | p-value |",
           "|---|---|---:|---:|---:|---:|"]
    for _,r in severity.iterrows():
        md.append(f"| {r.outcome} | {r.treatment.title()} | {fm(r.coefficient,3)} | [{fm(r.ci_low,3)}, {fm(r.ci_high,3)}] | {fm(r.relative_percent_vs_control_mean,1)}% | {p_str(r.p_value_approx)} |")
    md += ["", "## Annual smoke-day trends", "",
           "| Station | Years included | Change in smoke days per year | 95% CI | p-value |",
           "|---|---:|---:|---:|---:|"]
    for _,r in trends.iterrows():
        md.append(f"| {r.station_name} | {int(r.n_years)} | {fm(r.smoke_days_per_year_slope,2)} | [{fm(r.slope_ci_lower,2)}, {fm(r.slope_ci_upper,2)}] | {p_str(r.p_value)} |")
    md += ["", "## Annual all-sky GHI, DNI and DHI trends", "",
           "These are whole-season observed solar resources including cloudy and smoky days; not the filtered matched sample.", "",
           "| Station | Metric | Years in fit | Mean (kWh/m²/day) | Slope (kWh/m²/day/decade) | Relative trend (%/decade) | p-value |",
           "|---|---|---:|---:|---:|---:|---:|"]
    for _,r in solar_trends.iterrows():
        md.append(f"| {r.station_name} | {r.metric} | {int(r.n_years)} | {r.mean_kwh_m2_per_day:.3f} | {r.slope_kwh_m2_per_day_per_decade:+.3f} | {r.percent_change_per_decade:+.2f}% | {r.p_value_ols_annual:.3f} |")
    md += ["", "## Sensitivity to cloud threshold", "",
           "| Max cloud fraction | Measurement | Difference | 95% CI | Relative change | Matched blocks | Days |",
           "|---:|---|---:|---:|---:|---:|---:|"]
    for _,r in sensitivity.iterrows():
        md.append(f"| {r.cloud_fraction_limit:.0%} | {r.metric} | {fm(r.adjusted_smoke_difference,3)} | [{fm(r.adjusted_ci_low,3)}, {fm(r.adjusted_ci_high,3)}] | {fm(r.adjusted_relative_percent,1)}% | {int(r.n_matched_blocks)} | {int(r.n_days)} |")
    md += ["", "## Interpretation", "",
           "- Report positive, negative, and inconclusive results; do not filter findings by p-value.",
           "- Adjusted estimates account for station-year-month fixed effects, MODIS cloud fraction, and extraterrestrial irradiation.",
           "- Confidence intervals and p-values are exploratory due to spatial and temporal dependence and data selection.",
           "- The full CSV contains sample counts, station-specific matched medians, and data-quality counts.", ""]
    (out/"STATISTICAL_RESULTS_TABLES.md").write_text("\n".join(md),encoding="utf-8")
    return result


def print_summary_results_table(table):
    """Show one concise table in the terminal; all analyses remain in the CSV."""
    primary=table[table["Analysis"].eq("Adjusted: any smoke")].copy()
    primary["95% CI"] = primary.apply(
        lambda r: f"[{r['95% CI lower']:+.3f}, {r['95% CI upper']:+.3f}]",axis=1)
    primary["Adjusted difference"] = primary["Estimate"].map(lambda v:f"{v:+.3f}")
    primary["Relative %"] = primary["Relative change (%)"].map(lambda v:f"{v:+.1f}%")
    primary["p-value"] = primary["p-value"].map(lambda v:f"{v:.2g}")
    print("\nSTATISTICAL RESULTS TABLE — ADJUSTED SMOKE VS NO-SMOKE")
    print(primary[["Measurement", "Adjusted difference", "95% CI", "Relative %", "p-value"]].to_string(index=False))
    print("\nFull table: ALL_STATISTICAL_RESULTS_TABLE.csv")
    print("Readable report: STATISTICAL_RESULTS_TABLES.md")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    root=Path(__file__).resolve().parent.parent
    parser.add_argument("--project-dir", type=Path,default=root)
    parser.add_argument("--input",type=Path)
    parser.add_argument("--output",type=Path)
    parser.add_argument("--max-cloud",type=float,default=MAX_CLOUD_FRACTION)
    parser.add_argument("--min-annual-solar-coverage",type=float,default=MIN_ANNUAL_SOLAR_COVERAGE)
    args=parser.parse_args()
    if not 0<args.min_annual_solar_coverage<=1:
        parser.error("--min-annual-solar-coverage must be in (0, 1]")
    if not 0<=args.max_cloud<=1:
        parser.error("--max-cloud must be between 0 and 1")
    data_path=args.input or args.project_dir/"data"/"processed"/"master_station_days.csv"
    if not data_path.exists():
        parser.error(f"No processed data at {data_path}")
    out=args.output or args.project_dir/"results"/"statistics"
    out.mkdir(parents=True,exist_ok=True)
    df=load_csv(data_path)
    audit=quality_audit(df)
    audit.to_csv(out/"data_quality_counts.csv",index=False)
    annual,trends=annual_smoke_trends(df)
    annual.to_csv(out/"annual_smoke_day_counts.csv",index=False)
    trends.to_csv(out/"annual_smoke_trend_statistics.csv",index=False)
    solar_annual, solar_trends = annual_solar_resource_trends(
        df, min_annual_coverage=args.min_annual_solar_coverage)
    solar_annual.to_csv(out/"annual_allsky_solar_resource_2005_2025.csv",index=False)
    solar_trends.to_csv(out/"annual_allsky_solar_resource_trend_statistics_2005_2025.csv",index=False)
    blocks, days=matched_data(df,args.max_cloud)
    if blocks.empty or days.year.nunique() < 5:
        raise RuntimeError("Too few matched blocks / years for inferential analysis. Try larger --max-cloud.")
    blocks.to_csv(out/"within_month_matched_blocks.csv",index=False)
    paired=paired_summary(blocks)
    paired.to_csv(out/"within_month_median_comparison_statistics.csv",index=False)
    adjusted=year_clustered_regressions(days,severity=False)
    adjusted.to_csv(out/"adjusted_smoke_vs_no_smoke_statistics.csv",index=False)
    station_adjusted = station_specific_regressions(days)
    station_adjusted.to_csv(out/"adjusted_smoke_vs_no_smoke_by_station.csv", index=False)
    plot_station_specific_effects(
        station_adjusted, out / f"{START_YEAR}-{END_YEAR}_smoke_vs_no_smoke_by_station.png")
    severity=year_clustered_regressions(days,severity=True)
    severity.to_csv(out/"adjusted_smoke_severity_statistics.csv",index=False)
    sensitivity=sensitivity_table(df,args.max_cloud)
    sensitivity.to_csv(out/"cloud_threshold_sensitivity.csv",index=False)
    plot_severity(severity,out/f"{START_YEAR}-{END_YEAR}_adjusted_smoke_severity_effects.png")
    save_markdown(out,audit,trends,solar_trends,paired,adjusted,station_adjusted,severity,sensitivity,args.max_cloud)
    results_table=create_results_table(out,audit,trends,solar_trends,paired,adjusted,station_adjusted,severity,sensitivity,args.max_cloud)
    print(f"Processed {len(df):,} station-days, {len(blocks)} matched blocks, {len(days)} matched days.")
    print_summary_results_table(results_table)
    print_station_specific_table(station_adjusted)
    print("\nALL-SKY ANNUAL SOLAR RESOURCE TRENDS — % PER DECADE")
    print(solar_trends[["station_name","metric","n_years",
                        "percent_change_per_decade","p_value_ols_annual"]]
          .to_string(index=False, formatters={
              "percent_change_per_decade": lambda x: f"{x:+.3f}%",
              "p_value_ols_annual": lambda x: f"{x:.3f}"}))
    print("\nFiles written to",out)
    print("No data downloaded.")

if __name__=="__main__":
    main()
