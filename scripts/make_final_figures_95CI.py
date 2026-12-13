"""Final wildfire smoke and solar irradiation plots WITH confidence intervals (offline-only).
This standalone script does not modify make_final_figures.py or its output folders.
Run: python scripts/make_final_figures_95CI.py
Optional: --only-annual-trends, --only-smoke-trends, --only-solar-trends, --only-figure2, --only-figure3, --only-figure5, --max-cloud 0.25
"""

from pathlib import Path
import argparse
import calendar
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy import stats

# =====================================================================
# SETTINGS: CHANGE THESE VALUES TO CUSTOMIZE YOUR ANALYSIS
# =====================================================================
START_YEAR, END_YEAR = 2005, 2025
MONTHS = [6, 7, 8, 9, 10]
APPLY_CLOUD_FILTER = True
MAX_CLOUD_FRACTION = 0.10
MIN_SURFRAD_COVERAGE = 0.98
MIN_HMS_COVERAGE_MONTHLY = 0.90
MIN_HMS_COVERAGE_ANNUAL = 0.90
MIN_SMOKE_DAYS_PER_GROUP = 2
MIN_NO_SMOKE_DAYS_PER_GROUP = 2
MIN_VALID_DAYS_FOR_MONTHLY_MEAN = 1

# Annual June–October all-sky resource availability (NOT low-cloud-filtered)
MIN_ANNUAL_SOLAR_COVERAGE = 0.80  # e.g. 0.80 means >= 123 of 153 days
MAKE_ANNUAL_SOLAR_RESOURCE_TRENDS = True
SHOW_95_PERCENT_TREND_BANDS = True  # Pointwise confidence intervals for the OLS mean trend
TREND_CONFIDENCE_LEVEL = 0.95
SAVE_ANNUAL_TRENDS_SVG = True  # Scalable vector versions for manuscript use

# Additional confidence intervals for monthly and selected-day figures
SHOW_MONTHLY_TREND_95CI = True  # OLS mean trend: one annual monthly mean per year
SHOW_MONTHLY_DIFFERENCE_95CI = True  # Bootstrap CI on smoke/no-smoke percentage difference
SHOW_REPRESENTATIVE_95CI = True  # Student-t CI of selected-day mean (when n >= 3)
MONTHLY_BOOTSTRAP_RESAMPLES = 3000
MONTHLY_BOOTSTRAP_SEED = 20261211
MIN_REPRESENTATIVE_CI_DAYS = 3  # n=1/2: unstable or undefined; omit CI
SAVE_ADDITIONAL_CI_SVG = True

# Daily irradiation and severity: July, August, September in both years
FIGURE2_YEARS = [2020, 2021]
FIGURE2_MONTHS = [7, 8, 9]

# Representative comparisons: September of both years, all stations
CASE_STUDY_MONTH = 9
FIGURE5_YEARS = [2020, 2021]
FIGURE5_STATIONS = ["tbl", "fpk", "dra", "bon"]
FIGURE5_DAYS_PER_CLASS = 3  # Up to 3 days for no/light/heavy smoke
FIGURE5_MAKE_YEAR_OVERVIEWS = True
FIGURE5_MAKE_STATION_FIGURES = True

MAKE_FIGURE_1 = True
MAKE_FIGURE_2 = True
MAKE_FIGURE_3 = True
MAKE_MONTHLY_TRENDS = True
MAKE_FIGURE_5 = True

STATIONS = {"tbl": "Table Mountain", "fpk": "Fort Peck",
            "dra": "Desert Rock", "bon": "Bondville"}
STATION_ORDER = ["tbl", "fpk", "dra", "bon"]
STATION_COLORS = {"tbl": "tab:blue", "fpk": "tab:orange",
                  "dra": "tab:green", "bon": "tab:red"}
IRR = {"ghi_kwh_m2": ("GHI", "tab:blue"),
       "dni_kwh_m2": ("DNI", "tab:green"),
       "dhi_kwh_m2": ("DHI", "purple")}
SMOKE_COLORS = {"none": "#B0BEC5", "light": "#FDD835",
                "medium": "#FB8C00", "heavy": "#C62828"}
SEVERITY = {"none": 0, "light": 1, "medium": 2, "heavy": 3}
FOLDERS = {
    "annual": "Annual Smoke Days",
    "solar": "Annual Solar Resource Trends",
    "daily": "Daily Irradiance and Smoke Severity",
    "compare": "Monthly Smoke vs No-Smoke Comparisons",
    "trends": "Monthly Irradiance and Smoke Trends",
    "cases": "Representative Smoke Day Comparisons",
}


def load_data(path, cloud_threshold, min_coverage):
    df = pd.read_csv(path, parse_dates=["date"])
    needed = ["date", "station", "smoke_present", "smoke_density",
              "hms_status", "surfrad_status", "modis_status", "cloud_fraction",
              "ghi_coverage", "dni_coverage", "dhi_coverage", *IRR]
    missing = [col for col in needed if col not in df]
    if missing:
        raise ValueError(f"Missing columns: {missing}")
    if df.duplicated(["station", "date"]).any():
        raise ValueError("Duplicate station/date records in CSV")
    df["station"] = df.station.astype(str).str.lower().str.strip()
    df["smoke_density"] = df.smoke_density.fillna("unknown").str.lower()
    for col in ["smoke_present", "cloud_fraction", "ghi_coverage",
                "dni_coverage", "dhi_coverage", *IRR]:
        df[col] = pd.to_numeric(df[col], errors="coerce")
    df["year"], df["month"], df["day"] = (
        df.date.dt.year, df.date.dt.month, df.date.dt.day)
    df = df[df.year.between(START_YEAR, END_YEAR)
            & df.month.isin(MONTHS)
            & df.station.isin(STATION_ORDER)].copy()
    df["hms_known"] = (df.hms_status.eq("ok")
                       & df.smoke_density.isin(SEVERITY)
                       & df.smoke_present.isin([0, 1]))
    df["rad_ok"] = (df.surfrad_status.eq("ok")
                    & df[["ghi_coverage", "dni_coverage", "dhi_coverage"]]
                      .ge(min_coverage).all(axis=1)
                    & df[list(IRR)].notna().all(axis=1)
                    & df[list(IRR)].ge(0).all(axis=1))
    df["cloud_ok"] = (df.modis_status.eq("ok")
                      & df.cloud_fraction.between(0, cloud_threshold)) \
                     if APPLY_CLOUD_FILTER else True
    df["analysis_ok"] = df.hms_known & df.rad_ok & df.cloud_ok
    return df


def setup_dirs(root):
    # Use separate outputs so original make_final_figures.py and its plots stay intact.
    figures = root / "figures" / "Final Figures 95CI"
    tables = root / "data" / "processed" / "final_figures_95CI"
    for name in FOLDERS.values():
        (figures / name).mkdir(parents=True, exist_ok=True)
    tables.mkdir(parents=True, exist_ok=True)
    return {key: figures / value for key, value in FOLDERS.items()}, tables


def line_fit(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    good = np.isfinite(x) & np.isfinite(y)
    return np.polyfit(x[good], y[good], 1) if good.sum() >= 2 else None


def ols_mean_confidence_band(x, y, x_grid, confidence=TREND_CONFIDENCE_LEVEL):
    """Ordinary least-squares mean trend with pointwise Student-t CIs.

    Uses annual observations (one observation per qualifying year). The band
    describes uncertainty in the fitted conditional mean, NOT the variability
    of a future individual year and NOT uncertainty due to instrument/systematic
    measurement errors, serial correlation or observation selection.
    """
    x, y, x_grid = (np.asarray(a, dtype=float) for a in (x, y, x_grid))
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if x.size < 3 or np.unique(x).size < 2:
        return None
    model = stats.linregress(x, y)
    predicted = model.intercept + model.slope*x_grid
    mean_x = x.mean()
    ssx = np.sum((x - mean_x)**2)
    fitted = model.intercept + model.slope*x
    residual_variance = np.sum((y - fitted)**2) / (len(x) - 2)
    standard_error_mean = np.sqrt(residual_variance *
        (1/len(x) + (x_grid - mean_x)**2 / ssx))
    tcrit = stats.t.ppf((1 + confidence)/2, df=len(x)-2)
    return model, predicted, predicted - tcrit*standard_error_mean, predicted + tcrit*standard_error_mean


def bootstrap_percent_difference_ci(smoke_values, clear_values, rng,
                                    confidence=TREND_CONFIDENCE_LEVEL,
                                    n_resamples=MONTHLY_BOOTSTRAP_RESAMPLES):
    """Descriptive percentile-bootstrap CI for 100*(mean_smoke/mean_clear - 1).

    Resamples station-year-month smoke and clear days separately. These are
    exploratory with small n and do not represent HMS/MODIS or sensor errors.
    """
    smoke = np.asarray(smoke_values, dtype=float)
    clear = np.asarray(clear_values, dtype=float)
    smoke = smoke[np.isfinite(smoke)]
    clear = clear[np.isfinite(clear)]
    if smoke.size < 2 or clear.size < 2 or np.mean(clear) <= 0:
        return np.nan, np.nan
    smoke_idx = rng.integers(0, smoke.size, size=(n_resamples, smoke.size))
    clear_idx = rng.integers(0, clear.size, size=(n_resamples, clear.size))
    sm_mean = smoke[smoke_idx].mean(axis=1)
    cl_mean = clear[clear_idx].mean(axis=1)
    ok = cl_mean > 0
    if ok.sum() < n_resamples * 0.90:
        return np.nan, np.nan
    pct = 100.0 * (sm_mean[ok] - cl_mean[ok]) / cl_mean[ok]
    alpha = (1.0-confidence)/2
    return tuple(np.quantile(pct, [alpha, 1-alpha]))


def small_sample_mean_ci(values, confidence=TREND_CONFIDENCE_LEVEL,
                         minimum_days=MIN_REPRESENTATIVE_CI_DAYS):
    """Student-t CI for a sample mean (exploratory with 3 selected days).

    Return mean, lower, upper; missing CI when n < minimum_days. This CI
    describes selected days only, NOT sensor calibration or plume errors.
    """
    vals = np.asarray(values, dtype=float)
    vals = vals[np.isfinite(vals)]
    if not len(vals):
        return np.nan, np.nan, np.nan
    center = float(vals.mean())
    if len(vals) < minimum_days:
        return center, np.nan, np.nan
    se = vals.std(ddof=1) / np.sqrt(len(vals))
    tcrit = stats.t.ppf((1 + confidence) / 2, df=len(vals)-1)
    return center, float(center-tcrit*se), float(center+tcrit*se)


def save_ci_plot(fig, folder, filename):
    """Save existing 300-dpi PNG and optional manuscript-ready SVG."""
    path = folder / filename
    fig.savefig(path, dpi=300, bbox_inches="tight")
    if SAVE_ADDITIONAL_CI_SVG:
        fig.savefig(path.with_suffix(".svg"), bbox_inches="tight")


def cloud_text(threshold):
    return (f"MODIS cloud fraction ≤ {threshold:.0%}" if APPLY_CLOUD_FILTER
            else "Cloud filter disabled")


def annual_smoke_days(df, folder, tables):
    """Annual HMS smoke days: 90%-coverage years only, with 95% mean-trend CIs."""
    records = []
    for station in STATION_ORDER:
        for year in range(START_YEAR, END_YEAR + 1):
            group = df[(df.station == station) & (df.year == year)]
            known = group[group.hms_known]
            days = sum(calendar.monthrange(year, m)[1] for m in MONTHS)
            fraction = len(known) / days
            count = int(known.smoke_present.eq(1).sum())
            records.append({"station": station, "year": year,
                            "hms_known_days": len(known),
                            "hms_coverage": fraction, "smoke_days": count,
                            "plotted_count": count if fraction >= MIN_HMS_COVERAGE_ANNUAL
                            else np.nan})
    result = pd.DataFrame(records)
    result.to_csv(tables / "annual_hms_smoke_day_counts.csv", index=False)

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 8.5), sharex=True)
    trend_rows = []
    for i, (ax, station) in enumerate(zip(axes.flat, STATION_ORDER)):
        s = result[result.station == station]
        good = s[s.plotted_count.notna()]
        color = STATION_COLORS[station]
        ax.scatter(good.year, good.plotted_count, color=color, s=48,
                   zorder=3, label="Annual smoke-day count")
        title = f"({chr(97+i)}) {STATIONS[station]}"
        if len(good) >= 3:
            xx = np.linspace(good.year.min(), good.year.max(), 150)
            band = ols_mean_confidence_band(good.year, good.plotted_count, xx)
            if band is not None:
                fit, yy, lo, hi = band
                ax.plot(xx, yy, color=color, lw=2, zorder=2, label="OLS trend")
                if SHOW_95_PERCENT_TREND_BANDS:
                    ax.fill_between(xx, lo, hi, color=color, alpha=0.20,
                                    linewidth=0, zorder=1, label="95% mean-trend CI")
                tcrit = stats.t.ppf((1 + TREND_CONFIDENCE_LEVEL)/2, df=len(good)-2)
                trend_rows.append({
                    "station": station, "station_name": STATIONS[station],
                    "n_years": len(good), "first_eligible_year": int(good.year.min()),
                    "last_eligible_year": int(good.year.max()),
                    "smoke_days_per_year_slope": fit.slope,
                    "slope_days_per_decade": fit.slope*10,
                    "slope_ci_lower_per_decade": 10*(fit.slope - tcrit*fit.stderr),
                    "slope_ci_upper_per_decade": 10*(fit.slope + tcrit*fit.stderr),
                    "p_value_ols_annual": fit.pvalue,
                    "r_squared": fit.rvalue**2,
                })
                title += f" | {fit.slope*10:+.1f} days/decade, p={fit.pvalue:.2g}"
        else:
            title += " | insufficient eligible years"
        ax.set_title(title, fontsize=10.5)
        ax.set_xlim(START_YEAR-0.5, END_YEAR+0.5)
        ax.set_xticks(range(START_YEAR, END_YEAR + 1, 4))
        ax.set_ylabel("HMS-detected smoke days")
        ax.set_ylim(bottom=0)
        ax.grid(alpha=0.25)
    for ax in axes[1, :]:
        ax.set_xlabel("Year")
    trends = pd.DataFrame(trend_rows)
    trends.to_csv(tables / "annual_hms_smoke_trend_statistics.csv", index=False)
    fig.suptitle(f"Annual HMS Smoke Days, June–October ({START_YEAR}–{END_YEAR})",
                 fontsize=15, y=.99)
    handles = [Line2D([0], [0], linestyle="None", marker="o", color="gray",
                      label="Observed annual count"),
               Line2D([0], [0], linestyle="-", color="gray", label="OLS trend")]
    if SHOW_95_PERCENT_TREND_BANDS:
        handles.append(Patch(facecolor="gray", alpha=.20,
                             label="Pointwise 95% CI of mean trend"))
    fig.legend(handles=handles, loc="upper center", ncol=len(handles),
               frameon=False, bbox_to_anchor=(.5, .915))
    fig.text(.5, .035,
             f"Fitted years require ≥{MIN_HMS_COVERAGE_ANNUAL:.0%} HMS classification coverage; incomplete 2005 not fitted.",
             ha="center", fontsize=9)
    fig.text(.5, .017,
             "Shading shows OLS uncertainty in the mean linear trend, not individual-year variation. HMS detection practices may change.",
             ha="center", fontsize=8.5)
    fig.tight_layout(rect=[0, .075, 1, .865])
    target = folder / f"{START_YEAR}-{END_YEAR}_Annual_HMS_Smoke_Days.png"
    fig.savefig(target, dpi=300, bbox_inches="tight")
    if SAVE_ANNUAL_TRENDS_SVG:
        fig.savefig(target.with_suffix(".svg"), bbox_inches="tight")
    plt.close(fig)
    print("Saved:", target)
    return result, trends


def annual_solar_resource_trends(df, folder, tables, min_annual_coverage=MIN_ANNUAL_SOLAR_COVERAGE,
                                 min_radiation_coverage=MIN_SURFRAD_COVERAGE):
    """Measure June–October ALL-SKY GHI/DNI/DHI availability over time.

    This is intentionally NOT cloud filtered and NOT HMS smoke filtered.
    Days must have quality-screened radiation for all three quantities.
    Annual trend fits exclude years with insufficient measured-day coverage.
    """
    expected = {year: sum(calendar.monthrange(year, m)[1] for m in MONTHS)
                for year in range(START_YEAR, END_YEAR + 1)}
    records = []
    for station in STATION_ORDER:
        for year in range(START_YEAR, END_YEAR + 1):
            observed = df[(df.station == station) & (df.year == year)]
            valid = observed[observed.rad_ok]
            n = len(valid)
            row = {
                "station": station, "station_name": STATIONS[station],
                "year": year, "expected_days": expected[year],
                "valid_days": n,
                "annual_coverage": n / expected[year],
                "eligible_for_trend": n / expected[year] >= min_annual_coverage,
            }
            for col, (metric, _) in IRR.items():
                row[f"{metric.lower()}_mean"] = valid[col].mean() if n else np.nan
            records.append(row)
    annual = pd.DataFrame(records)
    annual.to_csv(tables / f"annual_allsky_solar_resource_{START_YEAR}_{END_YEAR}.csv", index=False)

    trend_rows = []
    for station in STATION_ORDER:
        good = annual[(annual.station == station) & annual.eligible_for_trend]
        for col, (metric, _) in IRR.items():
            values = good[f"{metric.lower()}_mean"]
            usable = good[values.notna()]
            if len(usable) < 3:
                continue
            fit = stats.linregress(usable.year.to_numpy(float),
                                   usable[f"{metric.lower()}_mean"].to_numpy(float))
            baseline = usable[f"{metric.lower()}_mean"].mean()
            crit = stats.t.ppf(0.975, len(usable)-2)
            trend_rows.append({
                "station": station,
                "station_name": STATIONS[station],
                "metric": metric,
                "n_years": len(usable),
                "first_eligible_year": int(usable.year.min()),
                "last_eligible_year": int(usable.year.max()),
                "mean_kwh_m2_per_day": baseline,
                "slope_kwh_m2_per_day_per_decade": fit.slope*10,
                "slope_ci_lower_per_decade": (fit.slope-crit*fit.stderr)*10,
                "slope_ci_upper_per_decade": (fit.slope+crit*fit.stderr)*10,
                "percent_change_per_decade": 100*10*fit.slope/baseline if baseline else np.nan,
                "p_value_ols_annual": fit.pvalue,
                "r_squared": fit.rvalue**2,
                "min_annual_coverage": min_annual_coverage,
            })
    trends = pd.DataFrame(trend_rows)
    trends.to_csv(tables / f"annual_allsky_solar_resource_trend_statistics_{START_YEAR}_{END_YEAR}.csv",
                  index=False)

    # Three different outcome plots, in one folder; four stations per plot.
    for col, (metric, color) in IRR.items():
        mean_col = f"{metric.lower()}_mean"
        fig, axes = plt.subplots(2, 2, figsize=(14, 8.7), sharex=True)
        for ax, station in zip(axes.flat, STATION_ORDER):
            s = annual[annual.station == station]
            good = s[s.eligible_for_trend & s[mean_col].notna()]
            excluded = s[(~s.eligible_for_trend) & s[mean_col].notna()]
            ax.scatter(good.year, good[mean_col], color=color, s=48,
                       zorder=3, label="Year in trend fit")
            if not excluded.empty:
                ax.scatter(excluded.year, excluded[mean_col], s=48,
                           facecolors="none", edgecolors="gray", linewidths=1.5,
                           zorder=3, label="Incomplete year (not fitted)")
            match = trends[(trends.station == station) & (trends.metric == metric)]
            if not match.empty:
                tr = match.iloc[0]
                xx = np.linspace(good.year.min(), good.year.max(), 150)
                band = ols_mean_confidence_band(good.year, good[mean_col], xx)
                if band is not None:
                    _, fitted, lower, upper = band
                    ax.plot(xx, fitted, color=color, lw=2, zorder=2,
                            label="Linear trend")
                    if SHOW_95_PERCENT_TREND_BANDS:
                        ax.fill_between(xx, lower, upper, color=color,
                                        alpha=0.20, linewidth=0, zorder=1,
                                        label="95% mean-trend CI")
                label = f"({chr(97 + STATION_ORDER.index(station))}) {STATIONS[station]} | {tr.percent_change_per_decade:+.1f}%/decade, p={tr.p_value_ols_annual:.2g}"
            else:
                label = f"({chr(97 + STATION_ORDER.index(station))}) {STATIONS[station]} | insufficient eligible years"
            ax.set_title(label, fontsize=11)
            ax.set_ylabel(f"Mean daily {metric} (kWh m⁻² d⁻¹)")
            ax.set_xlim(START_YEAR-.5, END_YEAR+.5)
            ax.set_xticks(range(START_YEAR, END_YEAR+1, 4))
            ax.grid(alpha=.25)
        for ax in axes[1, :]:
            ax.set_xlabel("Year")
        fig.suptitle(f"Long-term {metric} availability, June–October {START_YEAR}–{END_YEAR}\n"
                     "All-sky SURFRAD observations (includes smoke and clouds)",
                     fontsize=15, y=.99)
        handles = [Line2D([0], [0], marker="o", linestyle="None", color=color,
                          label="Annual mean included in fit"),
                   Line2D([0], [0], marker="o", linestyle="None", color="gray",
                          markerfacecolor="none", label="Low-coverage year"),
                   Line2D([0], [0], linestyle="-", color=color,
                          label="Linear trend")]
        if SHOW_95_PERCENT_TREND_BANDS:
            handles.append(Patch(facecolor=color, alpha=.20,
                                 label="Pointwise 95% CI of mean trend"))
        fig.legend(handles=handles, loc="upper center", ncol=len(handles), frameon=False,
                   bbox_to_anchor=(.5, .915))
        fig.text(.5, .032,
                 f"Trend years: ≥{min_annual_coverage:.0%} June–October day coverage; daily radiation completeness ≥{min_radiation_coverage:.0%}. "
                 "No HMS or MODIS cloud restriction.", ha="center", fontsize=9)
        fig.text(.5, .015,
                 "Shading is the pointwise 95% OLS CI for the fitted mean trend, not a prediction interval or measurement-uncertainty band.",
                 ha="center", fontsize=8.5)
        fig.tight_layout(rect=[0, .072, 1, .86])
        target = folder / f"{START_YEAR}-{END_YEAR}_Annual_All_Sky_{metric}_Trends.png"
        fig.savefig(target, dpi=300, bbox_inches="tight")
        if SAVE_ANNUAL_TRENDS_SVG:
            fig.savefig(target.with_suffix(".svg"), bbox_inches="tight")
        plt.close(fig)
        print("Saved:", target)
    return annual, trends

def daily_irradiance(df, folder, tables, cloud_threshold):
    """Six plots: July–September for both 2020 and 2021."""
    for year in FIGURE2_YEARS:
        for month in FIGURE2_MONTHS:
            sub = df[(df.year == year) & (df.month == month) & df.analysis_ok].copy()
            sub["severity"] = sub.smoke_density.map(SEVERITY)
            sub.to_csv(tables / f"{year}-{month:02d}_daily_irradiance.csv", index=False)
            fig, axes = plt.subplots(2, 2, figsize=(18, 10), sharex=True)
            n_days = calendar.monthrange(year, month)[1]
            for ax, station in zip(axes.flat, STATION_ORDER):
                g = sub[sub.station == station].sort_values("day")
                ax.set(title=STATIONS[station],
                       ylabel="Daily irradiation (kWh/m²)",
                       xlim=(0.5, n_days + 0.5))
                ax.set_xticks(range(1, n_days + 1, 2))
                ax.grid(alpha=0.25)
                rhs = ax.twinx()
                rhs.set(ylim=(0, 3.4))
                rhs.set_yticks([0, 1, 2, 3], ["None", "Light", "Medium", "Heavy"])
                if station in ["fpk", "bon"]:
                    rhs.set_ylabel("HMS smoke severity")
                if g.empty:
                    ax.text(0.5, 0.5, "No qualifying data",
                            transform=ax.transAxes, ha="center", va="center")
                    continue
                rhs.bar(g.day, g.severity,
                        color=[SMOKE_COLORS[s] for s in g.smoke_density],
                        alpha=0.40, width=0.8)
                for col, (name, color) in IRR.items():
                    ax.scatter(g.day, g[col], color=color, s=35, zorder=4)
            for ax in axes[1, :]:
                ax.set_xlabel(f"Day of {calendar.month_name[month]} {year}")
            handles = [Line2D([0], [0], marker="o", linestyle="None",
                              color=color, label=name) for name, color in IRR.values()]
            handles += [Patch(facecolor=SMOKE_COLORS[s], alpha=0.4,
                              label=f"{s.title()} smoke")
                        for s in ["none", "light", "medium", "heavy"]]
            fig.suptitle(f"Daily Solar Irradiation and HMS Smoke Severity — "
                         f"{calendar.month_name[month]} {year}\n"
                         f"{cloud_text(cloud_threshold)}", fontsize=15, y=0.985)
            fig.legend(handles=handles, loc="upper center", ncol=7,
                       frameon=False, bbox_to_anchor=(0.5, 0.910))
            fig.tight_layout(rect=[0, 0, 1, 0.855])
            filename = f"{year}-{month:02d}_Daily_Irradiation_and_Smoke_Severity.png"
            fig.savefig(folder / filename, dpi=300)
            plt.close(fig)
            print("Saved:", filename)


def monthly_differences(df, folder, tables, cloud_threshold,
                        min_smoke, min_clear, hms_min):
    records = []
    rng = np.random.default_rng(MONTHLY_BOOTSTRAP_SEED)
    for month in MONTHS:
        for station in STATION_ORDER:
            for year in range(START_YEAR, END_YEAR + 1):
                g = df[(df.station == station) & (df.month == month)
                       & (df.year == year)]
                valid = g[g.analysis_ok]
                smoky = valid[valid.smoke_present == 1]
                clear = valid[valid.smoke_present == 0]
                coverage = g.hms_known.sum() / calendar.monthrange(year, month)[1]
                enough = (len(smoky) >= min_smoke and len(clear) >= min_clear
                          and coverage >= hms_min)
                row = {"year": year, "month": month, "station": station,
                       "hms_coverage": coverage, "smoke_days_used": len(smoky),
                       "no_smoke_days_used": len(clear), "valid": enough}
                for col, (name, _) in IRR.items():
                    sm, cl = smoky[col].mean(), clear[col].mean()
                    row[f"{name.lower()}_smoke_mean"] = sm
                    row[f"{name.lower()}_clear_mean"] = cl
                    row[f"{name.lower()}_percent_diff"] = (
                        100 * (sm - cl) / cl if enough and pd.notna(cl)
                        and cl > 0 else np.nan)
                    lo, hi = (bootstrap_percent_difference_ci(
                        smoky[col], clear[col], rng) if enough
                        else (np.nan, np.nan))
                    row[f"{name.lower()}_percent_ci_lower"] = lo
                    row[f"{name.lower()}_percent_ci_upper"] = hi
                records.append(row)
    table = pd.DataFrame(records)
    table.to_csv(tables / "monthly_smoke_vs_no_smoke_irradiation.csv", index=False)
    years = np.arange(START_YEAR, END_YEAR + 1)
    for month in MONTHS:
        fig, axes = plt.subplots(2, 2, figsize=(18, 10), sharex=True, sharey=True)
        for ax, station in zip(axes.flat, STATION_ORDER):
            sub = table[(table.month == month) & (table.station == station)]
            sub = sub.set_index("year").reindex(years)
            for dx, (col, (name, color)) in zip([-0.23, 0, 0.23], IRR.items()):
                values = sub[f"{name.lower()}_percent_diff"].to_numpy(float)
                keep = np.isfinite(values)
                xpos = years[keep] + dx
                ax.bar(xpos, values[keep], width=0.22,
                       color=color, alpha=0.85, zorder=2)
                if SHOW_MONTHLY_DIFFERENCE_95CI and keep.any():
                    low = sub[f"{name.lower()}_percent_ci_lower"].to_numpy(float)[keep]
                    high = sub[f"{name.lower()}_percent_ci_upper"].to_numpy(float)[keep]
                    valid_ci = np.isfinite(low) & np.isfinite(high)
                    if valid_ci.any():
                        middle = values[keep][valid_ci]
                        # Draw the percentile interval at its actual endpoints.
                        # A very small-sample bootstrap CI need not contain
                        # the observed sample statistic, so do not stretch it.
                        ci_x = xpos[valid_ci]
                        ci_lo, ci_hi = low[valid_ci], high[valid_ci]
                        ax.vlines(ci_x, ci_lo, ci_hi, color="black",
                                  linewidth=0.9, alpha=0.80, zorder=4)
                        ax.hlines(ci_lo, ci_x-0.035, ci_x+0.035,
                                  color="black", linewidth=0.9, zorder=4)
                        ax.hlines(ci_hi, ci_x-0.035, ci_x+0.035,
                                  color="black", linewidth=0.9, zorder=4)
            ax.set_title(f"{STATIONS[station]} | {int(sub.valid.sum())} valid years")
            ax.set_ylabel("Smoke vs non-smoke difference (%)")
            ax.axhline(0, color="black", linewidth=1)
            ax.grid(axis="y", alpha=0.25)
            ax.set_xticks(years[::2])
            ax.tick_params(axis="x", rotation=45, labelbottom=True)
        for ax in axes[1, :]:
            ax.set_xlabel("Year")
        fig.suptitle(f"{calendar.month_name[month]} Smoke vs Non-Smoke Solar Irradiation "
                     f"({START_YEAR}–{END_YEAR})\n"
                     f"{cloud_text(cloud_threshold)} | ≥{min_smoke} smoke days, "
                     f"≥{min_clear} no-smoke days | HMS coverage ≥{hms_min:.0%}",
                     fontsize=15, y=0.985)
        handles = [Patch(facecolor=color, label=name)
                   for name, color in IRR.values()]
        if SHOW_MONTHLY_DIFFERENCE_95CI:
            handles.append(Line2D([0], [0], color="black", marker="|",
                                  markersize=9, linestyle="none",
                                  label="95% bootstrap CI"))
        fig.legend(handles=handles, loc="upper center", ncol=len(handles),
                   frameon=False, bbox_to_anchor=(0.5, 0.910))
        fig.text(0.5, 0.017,
                 "Error bars: exploratory 95% percentile bootstrap of daily smoke/no-smoke means; "
                 "some groups include only two days per class.",
                 ha="center", fontsize=9)
        fig.tight_layout(rect=[0, 0.045, 1, 0.855])
        filename = (f"{START_YEAR}-{END_YEAR}_{month:02d}_"
                    f"{calendar.month_name[month]}_Smoke_vs_No_Smoke.png")
        save_ci_plot(fig, folder, filename)
        plt.close(fig)
    print("Valid month/station/year comparisons:", int(table.valid.sum()),
          "of", len(table))


def monthly_trends(df, folder, tables, cloud_threshold, hms_min):
    records = []
    trend_rows = []
    for month in MONTHS:
        for station in STATION_ORDER:
            for year in range(START_YEAR, END_YEAR + 1):
                g = df[(df.month == month) & (df.station == station)
                       & (df.year == year)]
                known = g[g.hms_known]
                valid = g[g.analysis_ok]
                coverage = len(known) / calendar.monthrange(year, month)[1]
                row = {"year": year, "month": month, "station": station,
                       "valid_irradiance_days": len(valid), "hms_coverage": coverage}
                for density in ["light", "medium", "heavy"]:
                    row[f"{density}_days"] = (
                        int(known.smoke_density.eq(density).sum())
                        if coverage >= hms_min else np.nan)
                for col, (name, _) in IRR.items():
                    row[f"mean_{name.lower()}"] = (
                        valid[col].mean()
                        if len(valid) >= MIN_VALID_DAYS_FOR_MONTHLY_MEAN
                        else np.nan)
                records.append(row)
    table = pd.DataFrame(records)
    table.to_csv(tables / "monthly_irradiation_and_smoke_trends.csv", index=False)
    years = np.arange(START_YEAR, END_YEAR + 1)
    for month in MONTHS:
        fig, axes = plt.subplots(2, 2, figsize=(18, 10), sharex=True)
        for ax, station in zip(axes.flat, STATION_ORDER):
            sub = table[(table.month == month) & (table.station == station)]
            sub = sub.set_index("year").reindex(years)
            rhs = ax.twinx()
            for dx, density in [(-0.24, "light"), (0, "medium"), (0.24, "heavy")]:
                rhs.bar(years + dx, sub[f"{density}_days"], width=0.24,
                        color=SMOKE_COLORS[density], alpha=0.40)
            rhs.set_ylim(0, 32)
            if station in ["fpk", "bon"]:
                rhs.set_ylabel("HMS smoke days")
            for col, (name, color) in IRR.items():
                y = sub[f"mean_{name.lower()}"]
                ax.scatter(years, y, color=color, s=32, zorder=4)
                good = np.isfinite(y.to_numpy(float))
                if good.sum() >= 3:
                    xs = np.linspace(years[good].min(), years[good].max(), 150)
                    band = ols_mean_confidence_band(years[good],
                                                    y.to_numpy(float)[good], xs)
                    if band is not None:
                        model, fitted, lower, upper = band
                        ax.plot(xs, fitted, color=color, linewidth=1.8, zorder=3)
                        if SHOW_MONTHLY_TREND_95CI:
                            ax.fill_between(xs, lower, upper, color=color,
                                            alpha=0.12, linewidth=0, zorder=2)
                        tcrit = stats.t.ppf((1+TREND_CONFIDENCE_LEVEL)/2,
                                            df=int(good.sum())-2)
                        trend_rows.append({
                            "month": month, "station": station,
                            "station_name": STATIONS[station], "metric": name,
                            "n_qualifying_years": int(good.sum()),
                            "slope_kwh_m2_per_day_per_decade": model.slope*10,
                            "slope_ci_lower_per_decade": (model.slope-tcrit*model.stderr)*10,
                            "slope_ci_upper_per_decade": (model.slope+tcrit*model.stderr)*10,
                            "p_value_ols": model.pvalue,
                            "r_squared": model.rvalue**2,
                        })
            ax.set(title=STATIONS[station],
                   ylabel="Mean daily irradiation (kWh m⁻² d⁻¹)")
            ax.set_xticks(years[::2])
            ax.tick_params(axis="x", rotation=45)
            ax.grid(alpha=0.25)
        handles = [Line2D([0], [0], color=color, marker="o", label=name)
                   for name, color in IRR.values()]
        handles += [Patch(facecolor=SMOKE_COLORS[s], alpha=0.40,
                          label=f"{s.title()} smoke days")
                    for s in ["light", "medium", "heavy"]]
        if SHOW_MONTHLY_TREND_95CI:
            handles.append(Patch(facecolor="gray", alpha=0.20,
                                 label="95% mean-trend CI"))
        fig.suptitle(f"{calendar.month_name[month]} {START_YEAR}–{END_YEAR}: "
                     f"Monthly Solar Irradiation Trends and Smoke Severity\n"
                     f"{cloud_text(cloud_threshold)} | HMS coverage ≥{hms_min:.0%}",
                     fontsize=15, y=0.985)
        fig.legend(handles=handles, loc="upper center", ncol=len(handles),
                   frameon=False, bbox_to_anchor=(0.5, 0.910))
        fig.text(0.5, 0.017,
                 "Shading: pointwise 95% OLS CI of the fitted monthly mean trend; "
                 "not a prediction interval or instrument uncertainty.",
                 ha="center", fontsize=9)
        fig.tight_layout(rect=[0, 0.045, 1, 0.855])
        filename = (f"{START_YEAR}-{END_YEAR}_{month:02d}_"
                    f"{calendar.month_name[month]}_Irradiation_and_Smoke_Trends.png")
        save_ci_plot(fig, folder, filename)
        plt.close(fig)
    pd.DataFrame(trend_rows).to_csv(
        tables / "monthly_irradiation_trend_statistics_95ci.csv", index=False)


def choose_days(df, year, station):
    """Select up to 3 days per class, prioritizing a short calendar span."""
    classes = ["none", "light", "heavy"]
    eligible = df[(df.year == year) & (df.station == station)
                  & (df.month == CASE_STUDY_MONTH) & df.analysis_ok]
    groups = {cat: eligible[eligible.smoke_density == cat]
              .sort_values("day").to_dict("records") for cat in classes}
    counts = {cat: len(groups[cat]) for cat in classes}
    desired = {cat: min(FIGURE5_DAYS_PER_CLASS, counts[cat]) for cat in classes}
    chosen = {cat: [] for cat in classes}
    if sum(desired.values()) == 0:
        return chosen, counts, np.nan
    days_in_month = calendar.monthrange(year, CASE_STUDY_MONTH)[1]
    best_score, best_span = None, np.nan
    for first in range(1, days_in_month + 1):
        for last in range(first, days_in_month + 1):
            sets = {}
            for cat in classes:
                candidates = [r for r in groups[cat]
                              if first <= r["day"] <= last]
                if len(candidates) < desired[cat]:
                    break
                middle = (first + last) / 2
                candidates.sort(key=lambda r: (abs(r["day"] - middle),
                                               r["cloud_fraction"], r["day"]))
                sets[cat] = sorted(candidates[:desired[cat]],
                                   key=lambda r: r["day"])
            else:
                all_rows = [r for seq in sets.values() for r in seq]
                dates = [r["day"] for r in all_rows]
                clouds = [r["cloud_fraction"] for r in all_rows]
                span = max(dates) - min(dates)
                score = (span, max(clouds) - min(clouds), sum(clouds), first)
                if best_score is None or score < best_score:
                    best_score, chosen, best_span = score, sets, span
    return chosen, counts, best_span


def draw_representative_panel(ax, station, chosen, counts, span, detail=False):
    """Selected-day bar charts with t CIs for means where n >= 3.

    The selected days are not a random sample; these CIs are descriptive,
    unstable for n=3, and are not causal estimates of smoke impacts.
    """
    categories = ["none", "light", "heavy"]
    values = [r[col] for cat in categories for r in chosen[cat] for col in IRR]
    all_lowers, all_uppers = [], []
    for days in chosen.values():
        if len(days) < MIN_REPRESENTATIVE_CI_DAYS:
            continue
        for col in IRR:
            mean, lo, hi = small_sample_mean_ci([r[col] for r in days])
            if np.isfinite(lo):
                all_lowers.append(lo)
                all_uppers.append(hi)
    ymax = max(2.5, max(values, default=10)*1.22,
               max(all_uppers, default=0)*1.12)
    ymin = min(0.0, min(all_lowers, default=0)*1.12)
    for i, cat in enumerate(categories):
        ax.axvspan(i-0.48, i+0.48, color=SMOKE_COLORS[cat],
                   alpha=0.09, zorder=0)
        days = chosen[cat]
        if not days:
            ax.text(i, 0.36*ymax, "No qualifying\ndays", ha="center",
                    va="center", fontsize=10, color="#666666")
        else:
            for dx, (col, (name, color)) in zip([-0.22, 0, 0.22], IRR.items()):
                readings = np.array([r[col] for r in days], dtype=float)
                center = i + dx
                mean, lower, upper = small_sample_mean_ci(readings)
                ax.bar(center, mean, width=0.18,
                       color=color, alpha=0.74, zorder=2)
                if SHOW_REPRESENTATIVE_95CI and np.isfinite(lower):
                    ax.errorbar(center, mean,
                                yerr=[[mean-lower], [upper-mean]],
                                fmt="none", ecolor="#232323", elinewidth=1.2,
                                capsize=3, capthick=1.2, zorder=4)
                jitter = np.linspace(-0.035, 0.035, len(readings))
                ax.scatter(center+jitter, readings, color=color,
                           edgecolor="black", linewidth=0.45,
                           s=19 if detail else 14, zorder=5)
    labels = []
    for cat in categories:
        dates = chosen[cat]
        label = f"{cat.title()} smoke\nn={len(dates)}"
        if detail and dates:
            day_str = ", ".join(str(r["day"]) for r in dates)
            label += f"\n{calendar.month_abbr[CASE_STUDY_MONTH]} {day_str}"
        labels.append(label)
    ax.set_xticks(range(3), labels)
    ax.set_xlim(-0.52, 2.52)
    ax.set_ylim(ymin, ymax)
    ax.set_ylabel("Mean daily irradiation (kWh m⁻² d⁻¹)")
    ax.grid(axis="y", alpha=0.25)
    ax.set_axisbelow(True)
    ax.set_title(f"{STATIONS[station]} | eligible: "
                 f"none={counts['none']}, light={counts['light']}, "
                 f"heavy={counts['heavy']} | "
                 f"{int(span)}-day span" if pd.notna(span) else
                 f"{STATIONS[station]} | no qualifying days", fontsize=10)


def representative_days(df, folder, tables, cloud_threshold):
    selected, records, ci_records = {}, [], []
    for year in FIGURE5_YEARS:
        for station in FIGURE5_STATIONS:
            chosen, counts, span = choose_days(df, year, station)
            selected[(year, station)] = chosen, counts, span
            for cat in ["none", "light", "heavy"]:
                for col, (name, _) in IRR.items():
                    vals = [r[col] for r in chosen[cat]]
                    mean, lo, hi = small_sample_mean_ci(vals)
                    ci_records.append({
                        "year": year, "station": station, "month": CASE_STUDY_MONTH,
                        "smoke_density": cat, "metric": name,
                        "n_selected_days": len(vals), "mean_kwh_m2_day": mean,
                        "ci_lower_95_t": lo, "ci_upper_95_t": hi,
                        "ci_available": np.isfinite(lo),
                    })
                for r in chosen[cat] or [None]:
                    row = {"year": year, "station": station,
                           "month": CASE_STUDY_MONTH, "smoke_density": cat,
                           "qualifying_days": counts[cat],
                           "selected_days": len(chosen[cat]),
                           "selection_span_days": span,
                           "date": r["date"].strftime("%Y-%m-%d") if r else "",
                           "cloud_fraction": r["cloud_fraction"] if r else np.nan}
                    row.update({col: r[col] if r else np.nan for col in IRR})
                    records.append(row)
    pd.DataFrame(records).to_csv(
        tables / "representative_smoke_days_all_stations.csv", index=False)
    pd.DataFrame(ci_records).to_csv(
        tables / "representative_selected_day_means_95ci.csv", index=False)
    handles = [Patch(facecolor=color, alpha=0.74, label=f"Mean {name}")
               for name, color in IRR.values()]
    handles += [Line2D([0], [0], marker="o", linestyle="None",
                       markerfacecolor="gray", markeredgecolor="black",
                       color="white", label="Individual day")]
    if SHOW_REPRESENTATIVE_95CI:
        handles.append(Line2D([0], [0], marker="|", color="#232323",
                              linestyle="none", markersize=10,
                              label="95% t CI (n≥3 only)"))
    month_name = calendar.month_name[CASE_STUDY_MONTH]
    if FIGURE5_MAKE_YEAR_OVERVIEWS:
        for year in FIGURE5_YEARS:
            fig, axes = plt.subplots(2, 2, figsize=(18, 11))
            for ax, station in zip(axes.flat, FIGURE5_STATIONS):
                draw_representative_panel(ax, station, *selected[(year, station)])
            for ax in list(axes.flat)[len(FIGURE5_STATIONS):]:
                ax.set_visible(False)
            fig.suptitle(f"{month_name} {year}: Solar Irradiation by HMS Smoke Severity\n"
                         f"Up to {FIGURE5_DAYS_PER_CLASS} days per smoke class | "
                         f"{cloud_text(cloud_threshold)}", fontsize=15, y=0.985)
            fig.legend(handles=handles, loc="upper center", ncol=len(handles),
                       frameon=False, bbox_to_anchor=(0.5, 0.905))
            fig.text(0.5, 0.017,
                     "Bars = selected-day mean; dots = days; whiskers = exploratory 95% t CI (only n≥3). "
                     "Very small, selectively chosen samples.",
                     ha="center", fontsize=9)
            fig.tight_layout(rect=[0, 0.06, 1, 0.847])
            filename = (f"{year}-{CASE_STUDY_MONTH:02d}_All_Stations_"
                        "Smoke_Severity_Comparison.png")
            save_ci_plot(fig, folder, filename)
            plt.close(fig)
            print("Saved:", filename)
    if FIGURE5_MAKE_STATION_FIGURES:
        for year in FIGURE5_YEARS:
            for station in FIGURE5_STATIONS:
                fig, ax = plt.subplots(figsize=(11.5, 7))
                draw_representative_panel(ax, station,
                                          *selected[(year, station)], detail=True)
                fig.suptitle(f"{STATIONS[station]} — {month_name} {year}: "
                             f"Irradiation by Smoke Severity\n"
                             f"Up to {FIGURE5_DAYS_PER_CLASS} days per class | "
                             f"{cloud_text(cloud_threshold)}", fontsize=14, y=0.985)
                fig.legend(handles=handles, ncol=len(handles), frameon=False,
                           loc="upper center", bbox_to_anchor=(0.5, 0.865))
                fig.text(0.5, 0.018,
                         "Bars = selected-day means; dots = individual days; exploratory 95% t CI for n≥3 only. "
                         "Exact dates in CSV.",
                         ha="center", fontsize=9)
                fig.tight_layout(rect=[0, 0.085, 1, 0.79])
                filename = (f"{year}-{CASE_STUDY_MONTH:02d}_{station}_"
                            "Smoke_Severity_Comparison.png")
                save_ci_plot(fig, folder, filename)
                plt.close(fig)
                print("Saved:", filename)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-dir", type=Path,
                        default=Path(__file__).resolve().parents[1])
    parser.add_argument("--input", type=Path)
    parser.add_argument("--max-cloud", type=float, default=MAX_CLOUD_FRACTION)
    parser.add_argument("--min-coverage", type=float,
                        default=MIN_SURFRAD_COVERAGE)
    parser.add_argument("--min-hms-coverage", type=float,
                        default=MIN_HMS_COVERAGE_MONTHLY)
    parser.add_argument("--min-days-figure3", type=int)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--only-figure2", action="store_true")
    group.add_argument("--only-figure3", action="store_true")
    group.add_argument("--only-figure5", action="store_true")
    group.add_argument("--only-monthly-trends", action="store_true")
    group.add_argument("--only-smoke-trends", action="store_true")
    group.add_argument("--only-annual-trends", action="store_true")
    group.add_argument("--only-solar-trends", action="store_true")
    parser.add_argument("--min-annual-solar-coverage", type=float,
                        default=MIN_ANNUAL_SOLAR_COVERAGE)
    args = parser.parse_args()
    if any(not 0 <= x <= 1 for x in
           [args.max_cloud, args.min_coverage, args.min_hms_coverage]):
        parser.error("Fraction settings must be between 0 and 1")
    if not 0 < args.min_annual_solar_coverage <= 1:
        parser.error("--min-annual-solar-coverage must be in (0, 1]")
    if args.min_days_figure3 is not None and args.min_days_figure3 < 1:
        parser.error("--min-days-figure3 must be at least 1")
    path = args.input or (args.project_dir / "data" / "processed" /
                          "master_station_days.csv")
    if not path.is_file():
        parser.error(f"Cannot find processed data: {path}")
    df = load_data(path, args.max_cloud, args.min_coverage)
    folders, tables = setup_dirs(args.project_dir)
    only = ("daily" if args.only_figure2 else
            "compare" if args.only_figure3 else
            "cases" if args.only_figure5 else
            "monthly" if args.only_monthly_trends else
            "solar" if args.only_solar_trends else
            "smoke" if args.only_smoke_trends else
            "annual" if args.only_annual_trends else None)
    if only in [None, "solar", "annual"] and MAKE_ANNUAL_SOLAR_RESOURCE_TRENDS:
        annual_solar_resource_trends(df, folders["solar"], tables,
                                    min_annual_coverage=args.min_annual_solar_coverage,
                                    min_radiation_coverage=args.min_coverage)
    if only in [None, "smoke", "annual"] and MAKE_FIGURE_1:
        annual_smoke_days(df, folders["annual"], tables)
    if only in [None, "daily"] and MAKE_FIGURE_2:
        daily_irradiance(df, folders["daily"], tables, args.max_cloud)
    if only in [None, "compare"] and MAKE_FIGURE_3:
        minimum_smoke = (args.min_days_figure3 or MIN_SMOKE_DAYS_PER_GROUP)
        minimum_clear = (args.min_days_figure3 or MIN_NO_SMOKE_DAYS_PER_GROUP)
        monthly_differences(df, folders["compare"], tables, args.max_cloud,
                            minimum_smoke, minimum_clear, args.min_hms_coverage)
    if only in [None, "monthly"] and MAKE_MONTHLY_TRENDS:
        monthly_trends(df, folders["trends"], tables, args.max_cloud,
                       args.min_hms_coverage)
    if only in [None, "cases"] and MAKE_FIGURE_5:
        representative_days(df, folders["cases"], tables, args.max_cloud)
    print("Finished. CI figures saved under figures/Final Figures 95CI/.")
    print("No data downloaded.")


if __name__ == "__main__":
    main()
