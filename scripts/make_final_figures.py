"""Final wildfire smoke and solar irradiation plots (offline-only).
Run: python scripts/make_final_figures.py
Optional: --only-solar-trends, --only-figure2, --only-figure3, --only-figure5, --max-cloud 0.25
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
    figures = root / "figures" / "Final Figures"
    tables = root / "data" / "processed" / "final_figures"
    for name in FOLDERS.values():
        (figures / name).mkdir(parents=True, exist_ok=True)
    tables.mkdir(parents=True, exist_ok=True)
    return {key: figures / value for key, value in FOLDERS.items()}, tables


def line_fit(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    good = np.isfinite(x) & np.isfinite(y)
    return np.polyfit(x[good], y[good], 1) if good.sum() >= 2 else None


def cloud_text(threshold):
    return (f"MODIS cloud fraction ≤ {threshold:.0%}" if APPLY_CLOUD_FILTER
            else "Cloud filter disabled")


def annual_smoke_days(df, folder, tables):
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
    fig, ax = plt.subplots(figsize=(12, 7))
    for station in STATION_ORDER:
        s = result[result.station == station]
        color = STATION_COLORS[station]
        ax.scatter(s.year, s.plotted_count, color=color, s=45,
                   label=STATIONS[station])
        fit = line_fit(s.year, s.plotted_count)
        if fit is not None:
            xs = np.array([s.loc[s.plotted_count.notna(), "year"].min(),
                           s.loc[s.plotted_count.notna(), "year"].max()])
            ax.plot(xs, np.polyval(fit, xs), color=color, linewidth=2)
    ax.set(title=f"Annual HMS Smoke Days, June–October ({START_YEAR}–{END_YEAR})",
           xlabel="Year", ylabel="Number of HMS-detected smoke days")
    ax.set_ylim(bottom=0)
    ax.set_xticks(range(START_YEAR, END_YEAR + 1, 2))
    ax.grid(alpha=0.25)
    ax.legend()
    fig.tight_layout()
    fig.savefig(folder / f"{START_YEAR}-{END_YEAR}_Annual_HMS_Smoke_Days.png", dpi=300)
    plt.close(fig)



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
                fit = stats.linregress(good.year, good[mean_col])
                xx = np.linspace(good.year.min(), good.year.max(), 50)
                ax.plot(xx, fit.intercept + fit.slope*xx, color=color, lw=2,
                        label="Linear trend")
                label = f"{STATIONS[station]} | {tr.percent_change_per_decade:+.1f}%/decade, p={tr.p_value_ols_annual:.2f}"
            else:
                label = f"{STATIONS[station]} | insufficient eligible years"
            ax.set_title(label, fontsize=11)
            ax.set_ylabel(f"Mean daily {metric} (kWh/m²/day)")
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
        fig.legend(handles=handles, loc="upper center", ncol=3, frameon=False,
                   bbox_to_anchor=(.5, .915))
        fig.text(.5, .025,
                 f"Yearly trends require ≥{min_annual_coverage:.0%} of June–October days with ≥{min_radiation_coverage:.0%} daytime radiation coverage. "
                 "No HMS or MODIS cloud restriction.", ha="center", fontsize=9)
        fig.tight_layout(rect=[0, .055, 1, .86])
        target = folder / f"{START_YEAR}-{END_YEAR}_Annual_All_Sky_{metric}_Trends.png"
        fig.savefig(target, dpi=300, bbox_inches="tight")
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
                ax.bar(years[keep] + dx, values[keep],
                       width=0.22, color=color, alpha=0.85)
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
        fig.legend(handles=[Patch(facecolor=color, label=name)
                            for name, color in IRR.values()],
                   loc="upper center", ncol=3, frameon=False,
                   bbox_to_anchor=(0.5, 0.910))
        fig.tight_layout(rect=[0, 0, 1, 0.855])
        filename = (f"{START_YEAR}-{END_YEAR}_{month:02d}_"
                    f"{calendar.month_name[month]}_Smoke_vs_No_Smoke.png")
        fig.savefig(folder / filename, dpi=300)
        plt.close(fig)
    print("Valid month/station/year comparisons:", int(table.valid.sum()),
          "of", len(table))


def monthly_trends(df, folder, tables, cloud_threshold, hms_min):
    records = []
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
                fit = line_fit(years, y)
                if fit is not None:
                    xs = np.array([START_YEAR, END_YEAR])
                    ax.plot(xs, np.polyval(fit, xs), color=color, linewidth=1.8)
            ax.set(title=STATIONS[station],
                   ylabel="Mean daily irradiation (kWh/m²)")
            ax.set_xticks(years[::2])
            ax.tick_params(axis="x", rotation=45)
            ax.grid(alpha=0.25)
        handles = [Line2D([0], [0], color=color, marker="o", label=name)
                   for name, color in IRR.values()]
        handles += [Patch(facecolor=SMOKE_COLORS[s], alpha=0.40,
                          label=f"{s.title()} smoke days")
                    for s in ["light", "medium", "heavy"]]
        fig.suptitle(f"{calendar.month_name[month]} {START_YEAR}–{END_YEAR}: "
                     f"Monthly Solar Irradiation Trends and Smoke Severity\n"
                     f"{cloud_text(cloud_threshold)} | HMS coverage ≥{hms_min:.0%}",
                     fontsize=15, y=0.985)
        fig.legend(handles=handles, loc="upper center", ncol=6,
                   frameon=False, bbox_to_anchor=(0.5, 0.910))
        fig.tight_layout(rect=[0, 0, 1, 0.855])
        filename = (f"{START_YEAR}-{END_YEAR}_{month:02d}_"
                    f"{calendar.month_name[month]}_Irradiation_and_Smoke_Trends.png")
        fig.savefig(folder / filename, dpi=300)
        plt.close(fig)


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
    categories = ["none", "light", "heavy"]
    values = [r[col] for cat in categories for r in chosen[cat] for col in IRR]
    ymax = max(2.5, max(values, default=10) * 1.22)
    for i, cat in enumerate(categories):
        ax.axvspan(i - 0.48, i + 0.48, color=SMOKE_COLORS[cat],
                   alpha=0.09, zorder=0)
        days = chosen[cat]
        if not days:
            ax.text(i, 0.36 * ymax, "No qualifying\ndays", ha="center",
                    va="center", fontsize=10, color="#666666")
        else:
            for dx, (col, (name, color)) in zip([-0.22, 0, 0.22], IRR.items()):
                readings = np.array([r[col] for r in days])
                center = i + dx
                ax.bar(center, readings.mean(), width=0.18,
                       color=color, alpha=0.74, zorder=2)
                jitter = np.linspace(-0.035, 0.035, len(readings))
                ax.scatter(center + jitter, readings, color=color,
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
    ax.set_ylim(0, ymax)
    ax.set_ylabel("Mean daily irradiation (kWh/m²)")
    ax.grid(axis="y", alpha=0.25)
    ax.set_axisbelow(True)
    ax.set_title(f"{STATIONS[station]} | eligible: "
                 f"none={counts['none']}, light={counts['light']}, "
                 f"heavy={counts['heavy']} | "
                 f"{int(span)}-day span" if pd.notna(span) else
                 f"{STATIONS[station]} | no qualifying days", fontsize=10)


def representative_days(df, folder, tables, cloud_threshold):
    selected, records = {}, []
    for year in FIGURE5_YEARS:
        for station in FIGURE5_STATIONS:
            chosen, counts, span = choose_days(df, year, station)
            selected[(year, station)] = chosen, counts, span
            for cat in ["none", "light", "heavy"]:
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
    handles = [Patch(facecolor=color, alpha=0.74, label=f"Mean {name}")
               for name, color in IRR.values()]
    handles += [Line2D([0], [0], marker="o", linestyle="None",
                       markerfacecolor="gray", markeredgecolor="black",
                       color="white", label="Individual day")]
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
            fig.legend(handles=handles, loc="upper center", ncol=4,
                       frameon=False, bbox_to_anchor=(0.5, 0.905))
            fig.text(0.5, 0.017,
                     "Bars = mean of selected days; dots = individual days. "
                     "Cloud and seasonal differences limit causal interpretation.",
                     ha="center", fontsize=10)
            fig.tight_layout(rect=[0, 0.06, 1, 0.847])
            filename = (f"{year}-{CASE_STUDY_MONTH:02d}_All_Stations_"
                        "Smoke_Severity_Comparison.png")
            fig.savefig(folder / filename, dpi=300, bbox_inches="tight")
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
                fig.legend(handles=handles, ncol=4, frameon=False,
                           loc="upper center", bbox_to_anchor=(0.5, 0.865))
                fig.text(0.5, 0.018,
                         "Bars = selected-day means; dots = individual days. "
                         "Exact dates and cloud fractions are in the CSV.",
                         ha="center", fontsize=9)
                fig.tight_layout(rect=[0, 0.085, 1, 0.79])
                filename = (f"{year}-{CASE_STUDY_MONTH:02d}_{station}_"
                            "Smoke_Severity_Comparison.png")
                fig.savefig(folder / filename, dpi=300, bbox_inches="tight")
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
            "solar" if args.only_solar_trends else None)
    if only in [None, "solar"] and MAKE_ANNUAL_SOLAR_RESOURCE_TRENDS:
        annual_solar_resource_trends(df, folders["solar"], tables,
                                    min_annual_coverage=args.min_annual_solar_coverage,
                                    min_radiation_coverage=args.min_coverage)
    if only is None and MAKE_FIGURE_1:
        annual_smoke_days(df, folders["annual"], tables)
    if only in [None, "daily"] and MAKE_FIGURE_2:
        daily_irradiance(df, folders["daily"], tables, args.max_cloud)
    if only in [None, "compare"] and MAKE_FIGURE_3:
        minimum_smoke = (args.min_days_figure3 or MIN_SMOKE_DAYS_PER_GROUP)
        minimum_clear = (args.min_days_figure3 or MIN_NO_SMOKE_DAYS_PER_GROUP)
        monthly_differences(df, folders["compare"], tables, args.max_cloud,
                            minimum_smoke, minimum_clear, args.min_hms_coverage)
    if only is None and MAKE_MONTHLY_TRENDS:
        monthly_trends(df, folders["trends"], tables, args.max_cloud,
                       args.min_hms_coverage)
    if only in [None, "cases"] and MAKE_FIGURE_5:
        representative_days(df, folders["cases"], tables, args.max_cloud)
    print("Finished. All figures saved under figures/Final Figures/.")
    print("No data downloaded.")


if __name__ == "__main__":
    main()
