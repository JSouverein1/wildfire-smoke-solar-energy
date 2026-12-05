# Wildfire Smoke and Solar Irradiance in the United States (2005–2025)

**EN 530.637 — Energy Meteorology | Graduate Semester Project | Johns Hopkins University**

This repository investigates how often satellite-detected wildfire smoke occurs over selected U.S. solar-radiation stations and how measured solar irradiance differs between **smoky and non-smoky days** under relatively low-cloud conditions. The project joins NOAA smoke maps, ground-based irradiance observations, and MODIS satellite cloud information into a reproducible station-by-day dataset.

**Study period:** June 1–October 31 each year, 2005–2025  
**Stations:** Table Mountain (CO), Fort Peck (MT), Desert Rock (NV), Bondville (IL)  
**Main variables:** global horizontal irradiation (GHI), direct normal irradiation (DNI), diffuse horizontal irradiation (DHI), HMS smoke presence/severity, MODIS cloud fraction

> **Scope:** The results are observational associations, not causal estimates of smoke-related reductions in solar generation. HMS smoke can be aloft rather than at ground level, and satellite cloud detection can mistake dense smoke for cloud.

## 1. Research question and hypotheses

**Research question:** How did the frequency of wildfire-smoke days change at selected U.S. locations from 2005 to 2025, and how did measured solar irradiance differ between smoke and no-smoke days when substantial cloud contamination was excluded?

The study evaluates two questions without assuming the direction of the results:

1. **Smoke frequency:** Has the annual number of HMS-detected smoke days changed at each station?
2. **Irradiance response:** How do daily GHI, DNI and DHI differ between smoke-classified and non-smoke-classified days, and how do those associations vary by station, month, cloud threshold and smoke severity?

The final figures include **July, August and September of 2020 and 2021** for daily observations; **September 2020 and 2021** multi-day smoke-severity case studies at all four stations; and monthly/annual comparisons across June–October 2005–2025. A separate statistical script tests matched differences, regression associations, smoke severity, temporal trends and sensitivity to cloud filtering.

## 2. Data sources and stations

| Source | Role in the analysis | Native coverage / considerations | Access |
| --- | --- | --- | --- |
| **NOAA Hazard Mapping System (HMS)** smoke polygons | Classifies each station-day as smoke detected, no smoke detected, or unavailable; retains plume density when reported | Historical daily polygon archive; detection/coverage are not uniform across all years | [NOAA HMS annual archives](https://satepsanone.nesdis.noaa.gov/pub/FIRE/web/HMS/Smoke_Polygons/Shapefile/Annual_Bundles/) |
| **NOAA SURFRAD** | Ground-observed GHI, DNI, DHI integrated into daily irradiation (kWh/m²) | Daily observation files; 3-minute samples in earlier years and 1-minute samples from 2009 onward | [SURFRAD](https://gml.noaa.gov/grad/surfrad/) · [Data directory](https://gml.noaa.gov/aftp/data/radiation/surfrad/) |
| **NASA MCD06COSP_D3_MODIS, Collection 6.2** | Independent satellite estimate of cloud-mask fraction for filtering cloud-affected days | Daily **1° × 1°** grid; cloud value represents a grid cell, not the point directly above the station | [LAADS archive](https://ladsweb.modaps.eosdis.nasa.gov/archive/allData/62/MCD06COSP_D3_MODIS/) · [Product DOI](https://doi.org/10.5067/MODIS/MCD06COSP_D3_MODIS.062) |

The station coordinates used by the analysis are defined in [`scripts/settings.py`](scripts/settings.py).

| Station ID | SURFRAD station | Latitude | Longitude |
| --- | --- | ---: | ---: |
| `tbl` | Table Mountain, Colorado | 40.12498 | −105.23680 |
| `fpk` | Fort Peck, Montana | 48.30783 | −105.10170 |
| `dra` | Desert Rock, Nevada | 36.62373 | −116.01947 |
| `bon` | Bondville, Illinois | 40.05192 | −88.37309 |

June–October covers **153 days per year**. Across 21 years and four stations, the complete study grid contains **12,852 possible station-days**, before missing observations and quality screening. NOAA HMS historical coverage begins **August 5, 2005**; June and July 2005 must be treated as unavailable for smoke classification, not as no-smoke days.

## 3. Methodology

### 3.1 Identify smoke days

The program intersects the geographic coordinates of each station with that day's NOAA HMS smoke polygons. It assigns:

- `smoke_present = 1` when a detected plume overlaps the station;
- `smoke_present = 0` when a usable HMS classification has **no** overlapping plume;
- missing/unknown when the HMS data are unavailable or could not be processed.

Where available, the strongest intersecting HMS density classification (light, medium, or heavy) is retained. These classifications reflect **satellite-detected plumes**, not continuous local PM2.5 measurements.

### 3.2 Process measured solar irradiance

SURFRAD observations of GHI, DNI, and DHI (W/m²) are quality-screened and integrated over the day to obtain **daily irradiation (kWh/m²)**. The default quality threshold in the offline figure scripts requires at least **98% estimated daytime measurement coverage** for each radiation component. Days failing required measurement checks are excluded from quantitative comparisons.

DNI is radiation incident on a surface kept normal to the sun; its daily integrated total should **not** be interpreted as electricity delivered by a fixed horizontal PV panel.

### 3.3 Reduce cloud contamination

For each station-day, the pipeline extracts `Cloud_Mask_Fraction/Mean` and its observation count from NASA MCD06COSP_D3_MODIS. The primary low-cloud subset requires:

- MODIS cloud fraction **≤ 0.10 (10%)**;
- a valid MODIS observation and adequate SURFRAD measurements;
- a known HMS classification.

The threshold is a screening choice, not a perfect separation of cloud and smoke effects. The scripts allow sensitivity checks at **1%** and **25%** cloud fraction. Thick smoke can be misidentified as clouds, and MODIS cloud fraction has coarse spatial resolution.

### 3.4 Compare smoke and no-smoke days

For each **station, year, and month** independently, the script calculates the mean daily irradiation of retained smoke and no-smoke days. For GHI, DNI, and DHI, the percentage difference is:

$$
\%\,\mathrm{difference} =
100\,\frac{\overline{I}_{\mathrm{smoke}}-\overline{I}_{\mathrm{no\ smoke}}}
{\overline{I}_{\mathrm{no\ smoke}}}.
$$

A negative percentage means the observed mean on smoke days is lower. The grouped-bar analysis requires at least **two valid days in each group** and **90% HMS coverage** in that station/month/year; comparisons without adequate data are shown as missing, **not as 0%**.

*Smoke-day counts in the monthly dual-axis figures include HMS-classified smoke days regardless of the cloud filter. Irradiance means use low-cloud, radiation-QC-passing days. These are intentionally different subsets.*

## 4. Repository structure

```text
wildfire-smoke-solar-energy/
├── README.md
├── requirements.txt
├── .gitignore
├── run_2005_2025.bat               # optional Windows data runner
├── scripts/
│   ├── run_project.py             # data collection and processing
│   ├── hms.py                     # daily HMS plume classifications
│   ├── surfrad.py                 # SURFRAD daily measurements and QC
│   ├── download_laads_cosp.py     # authenticated MODIS retrieval
│   ├── extract_modis_cosp_cloud.py
│   ├── analysis.py                # initial merged analysis
│   ├── make_final_figures.py      # 27 final figures; offline only
│   ├── analyze_smoke_statistics.py # statistical tests and results tables; offline only
│   └── ...                        # supplementary scripts
├── tests/
├── data/
│   ├── raw/                       # source downloads; exclude from Git
│   ├── cache/                     # per-day download caches; exclude from Git
│   └── processed/
│       ├── master_station_days.csv
│       └── final_figures/        # derived figure CSVs
├── figures/
│   └── Final Figures/
│       ├── Annual Smoke Days/                       # 1 PNG
│       ├── Daily Irradiance and Smoke Severity/     # 6 PNGs
│       ├── Monthly Smoke vs No-Smoke Comparisons/   # 5 PNGs
│       ├── Monthly Irradiance and Smoke Trends/     # 5 PNGs
│       └── Representative Smoke Day Comparisons/   # 10 PNGs
└── results/
    └── statistics/               # CSV tables, Markdown reports, PNG
```

The figure and statistics output folders are created automatically by their scripts. Results are generated from the existing `data/processed/master_station_days.csv`; neither analysis script downloads raw data.

## 5. Installation

Requires **Python 3.10+**. From the repository root in **VS Code / Windows PowerShell**:

```powershell
py -3 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python -m pytest -q
```

If PowerShell prevents activation, use `.venv\Scripts\python.exe` in place of `python`, or activate from Command Prompt. The project uses pandas, NumPy, Matplotlib, requests, GeoPandas, Shapely, h5py and pytest. **The statistical analysis also requires `scipy` and `statsmodels`.** Add both to `requirements.txt` if they are not already listed, so other users can reproduce the analysis:

```text
scipy
statsmodels
```

For an existing Python environment, install them directly if Python reports `ModuleNotFoundError: No module named 'statsmodels'`:

```powershell
python -m pip install scipy statsmodels
```

Use `python -m pip` to install packages into the same interpreter used by the scripts.

### NASA authentication (only for new downloads)

NASA LAADS downloads require a NASA Earthdata account and an authentication token. Supply the token locally when prompted; **never commit it, share it publicly, or store it in the README**. Text pasted into a `getpass` prompt is intentionally invisible. The downloader also supports a `curl` fallback for NASA redirects.

## 6. Reproduce the analyses

### A. Original download and processing pipeline (internet required)

> **Skip this step if the data are already downloaded.** The offline plotting commands in Section 6B do **not** contact NOAA or NASA.

Small validation run:

```powershell
python scripts/run_project.py --start-year 2020 --end-year 2020 --months 9
```

Full study, June–October, 2005–2025:

```powershell
python scripts/run_project.py
```

The downloader caches successful observations. It can resume interrupted downloads, but the full MODIS study would require substantial network transfer. To rebuild the master table from **existing local cache files**, without requesting the raw observations again, use:

```powershell
python scripts/run_project.py --steps merge analyze
```

**Caution:** This merge command rebuilds `master_station_days.csv` from cache records and may overwrite a pre-existing master CSV. If you have only CSV exports and not the cache, **do not use it**; run the offline scripts directly instead.

### B. Final figures from existing data (no redownloading)

The final figure generator reads **`data/processed/master_station_days.csv`**, without contacting NASA or NOAA. From the repository root:

```powershell
python scripts/make_final_figures.py
```

To regenerate only the **six daily July–September 2020 and 2021** plots:

```powershell
python scripts/make_final_figures.py --only-figure2
```

To regenerate only the five monthly smoke-vs-no-smoke comparison plots:

```powershell
python scripts/make_final_figures.py --only-figure3
```

To regenerate only the ten September 2020 and 2021 representative-smoke-day plots:

```powershell
python scripts/make_final_figures.py --only-figure5
```

Specify the CSV explicitly if it is stored elsewhere:

```powershell
python scripts/make_final_figures.py --input "C:\path\to\master_station_days.csv"
```

For an exploratory 25% MODIS cloud threshold:

```powershell
python scripts/make_final_figures.py --only-figure3 --max-cloud 0.25
```

The `--only-figure2`, `--only-figure3` and `--only-figure5` flags are retained from the script's internal plot-family numbering. **The generated PNG titles and filenames do not use figure numbers.** Re-running with different cloud thresholds may overwrite existing figures, so preserve copies of alternative analyses separately.

### C. Statistical analysis from existing data (no redownloading)

The second script runs data-availability audits, annual smoke-day trend tests, within-month smoke-versus-no-smoke comparisons, regression models, severity comparisons and cloud-threshold sensitivity tests. It uses the same processed CSV.

```powershell
python scripts/analyze_smoke_statistics.py
```

Results are saved automatically in **`results/statistics/`**; the terminal displays the primary adjusted GHI/DNI/DHI results table. For a different cloud limit:

```powershell
python scripts/analyze_smoke_statistics.py --max-cloud 0.25
```

The 1%, 10% and 25% cloud-cover sensitivity runs are performed internally by default, regardless of the primary `--max-cloud` value. To save an alternative main analysis without overwriting the default results, use:

```powershell
python scripts/analyze_smoke_statistics.py --max-cloud 0.25 --output results/statistics_cloud25
```

The script saves **CSV and Markdown tables**; it does **not** create an Excel workbook automatically. The key outputs are:

- `results/statistics/ALL_STATISTICAL_RESULTS_TABLE.csv` — one consolidated table containing the calculated statistics.
- `results/statistics/STATISTICAL_RESULTS_TABLES.md` — human-readable tables by analysis category.
- `results/statistics/STATISTICAL_FINDINGS.md` — methods, numerical findings and interpretation notes.
- `results/statistics/adjusted_smoke_vs_no_smoke_statistics.csv` — primary adjusted GHI/DNI/DHI estimates, intervals, sample counts and p-values.
- `results/statistics/adjusted_smoke_severity_statistics.csv` — adjusted results for light, medium and heavy smoke.
- `results/statistics/within_month_median_comparison_statistics.csv` — matched medians and year-resampled uncertainty, including station-level results.
- `results/statistics/annual_smoke_trend_statistics.csv` — station-specific annual smoke-day trend slopes.
- `results/statistics/cloud_threshold_sensitivity.csv` — sensitivity to cloud filtering.
- `results/statistics/data_quality_counts.csv` — full-sample HMS classification counts.
- `results/statistics/2005-2025_adjusted_smoke_severity_effects.png` — severity-response plot for GHI/DNI/DHI.

Additional audit CSVs are also written. **Diffuse fraction is not included in this statistical analysis.**

### D. Settings at the top of `make_final_figures.py`

All important analysis choices are grouped under **`USER SETTINGS — EDIT HERE`** near the top of the Python script. Defaults:

| Setting | Default | Meaning |
| --- | --- | --- |
| `START_YEAR`, `END_YEAR` | `2005`, `2025` | Study interval |
| `MONTHS` | `[6, 7, 8, 9, 10]` | June through October |
| `APPLY_CLOUD_FILTER` | `True` | Exclude days above the MODIS cloud threshold |
| `MAX_CLOUD_FRACTION` | `0.10` | Allow up to 10% cloud fraction |
| `MIN_SURFRAD_COVERAGE` | `0.98` | At least 98% valid daytime observations for each irradiation component |
| `MIN_HMS_COVERAGE_MONTHLY` | `0.90` | At least 90% of month-days classified by HMS for monthly counts/comparisons |
| `MIN_HMS_COVERAGE_ANNUAL` | `0.90` | At least 90% of seasonal days classified for the annual smoke-count plot |
| `MIN_SMOKE_DAYS_PER_GROUP` | `2` | At least two qualifying smoke days in each station–month–year comparison |
| `MIN_NO_SMOKE_DAYS_PER_GROUP` | `2` | At least two qualifying non-smoke days in the same comparison |
| `MIN_VALID_DAYS_FOR_MONTHLY_MEAN` | `1` | Minimum valid days for monthly mean irradiation |
| `FIGURE2_YEARS`, `FIGURE2_MONTHS` | `[2020, 2021]`, `[7, 8, 9]` | Daily scatter plots: July, August, September in both years |
| `CASE_STUDY_MONTH` | `9` | September representative-day comparisons |
| `FIGURE5_DAYS_PER_CLASS` | `3` | Select up to three low-cloud days per no-smoke/light/heavy smoke category, per station and year |
| `FIGURE5_YEARS` | `[2020, 2021]` | September representative-day comparisons |
| `FIGURE5_STATIONS` | `["tbl", "fpk", "dra", "bon"]` | Stations for these comparisons |

`MAKE_FIGURE_1`, `MAKE_FIGURE_2`, `MAKE_FIGURE_3`, `MAKE_MONTHLY_TRENDS`, and `MAKE_FIGURE_5` enable or disable plot families. The numerical names are internal code switches only.

HMS coverage is a **data-availability check**, not the percentage of days with smoke. A missing HMS record is *unknown* and must not be treated as a no-smoke day. A valid monthly comparison must also meet the cloud, SURFRAD and minimum-group-size requirements. Consequently, some plotted years have missing bars rather than false zeros.

### E. Statistical settings

The `USER SETTINGS` section of `analyze_smoke_statistics.py` separately controls `MAX_CLOUD_FRACTION = 0.10`, `MIN_SURFRAD_COVERAGE = 0.98`, `MIN_HMS_COVERAGE_MONTH = 0.90`, `MIN_HMS_COVERAGE_YEAR = 0.90`, `MIN_SMOKE_DAYS = 2`, `MIN_NO_SMOKE_DAYS = 2`, `BOOTSTRAP_ITERATIONS = 3000`, and `CLOUD_SENSITIVITIES = [0.01, 0.10, 0.25]`.

The figure and statistics scripts are independently configured: changing a filter in one script **does not automatically change** the other. Keep threshold choices consistent when comparing figure and statistical results.

### F. Earlier exploratory scripts (optional)

For supplementary plots and data validation, the project also has earlier scripts such as:

```powershell
python scripts/plot_offline_scatter.py
python scripts/verify_september_tbl.py --no-yearly-plots
```

If present in your local copy, `plot_monthly_site_trends.py` and `plot_smoke_irradiance_percent_bars_fixed.py` produce earlier versions of monthly analyses. The **authoritative final presentation figures** are generated by `make_final_figures.py`.

## 7. Final figures and result tables

Under **`figures/Final Figures/`**, each plot family has its own folder. Plot titles describe the content without a figure number. PNG filenames begin with the **observation year or year range** (`YYYY-MM` or `YYYY-YYYY`). The current defaults generate **27 PNGs**:

| Final-figure folder | Plots | Contents |
| --- | ---: | --- |
| **Annual Smoke Days** | 1 | Number of HMS smoke days during each June–October season, with station-specific scatter points and linear trend lines; insufficient-coverage years are omitted. |
| **Daily Irradiance and Smoke Severity** | **6** | Daily GHI, DNI and DHI scatter points plus smoke-severity bars for **July–September 2020 and 2021**, with four station panels per figure. |
| **Monthly Smoke vs No-Smoke Comparisons** | 5 | Separate June–October plots of percentage differences in mean GHI/DNI/DHI by station and year, comparing days **within the same month**. Missing comparisons are not zero-filled. |
| **Monthly Irradiance and Smoke Trends** | 5 | Mean daily GHI/DNI/DHI scatter points and linear fits by year and station, accompanied by light, medium and heavy HMS smoke-day counts. |
| **Representative Smoke Day Comparisons** | **10** | September 2020 and 2021: two four-station overview plots and eight station-specific plots, using **up to three days per no-smoke/light/heavy category**. Bars show category means and dots show individual days; actual sample counts are labeled. |

**Example filenames:**

```text
2005-2025_Annual_HMS_Smoke_Days.png
2020-07_Daily_Irradiation_and_Smoke_Severity.png
2020-08_Daily_Irradiation_and_Smoke_Severity.png
2020-09_Daily_Irradiation_and_Smoke_Severity.png
2021-07_Daily_Irradiation_and_Smoke_Severity.png
2021-08_Daily_Irradiation_and_Smoke_Severity.png
2021-09_Daily_Irradiation_and_Smoke_Severity.png
2005-2025_09_September_Smoke_vs_No_Smoke_Percent_Differences.png
2005-2025_09_September_Irradiation_and_Smoke_Trends.png
2020-09_All_Stations_Smoke_Severity_Comparison.png
2021-09_tbl_Smoke_Severity_Comparison.png
```

The Figure 5 selection procedure prioritizes dates close together **subject to data-quality requirements**, but cannot perfectly match clouds, solar angle or meteorology. Some station-year categories have fewer than three qualifying days or none at all; these are reported honestly, without substitutes. The script writes corresponding audit tables into `data/processed/final_figures/`:

| Output CSV | Contents |
| --- | --- |
| `annual_hms_smoke_day_counts.csv` | Annual counts, known HMS days and annual coverage |
| `YYYY-MM_daily_irradiance.csv` | Filtered observations for each of the six daily case-study months |
| `monthly_smoke_vs_no_smoke_irradiation.csv` | Within-month/year/station mean comparisons, percentage differences and counts |
| `monthly_irradiation_and_smoke_trends.csv` | Monthly mean irradiation and severity-specific smoke counts |
| `representative_smoke_days_all_stations.csv` | Selected dates, cloud fractions, class sample sizes and GHI/DNI/DHI |

**Units:** Daily integrated GHI, DNI and DHI use **kWh/m²/day**. Differences as percentages use the corresponding non-smoke mean as the reference.

## 8. Statistical analysis and preliminary findings

The separate `analyze_smoke_statistics.py` script goes beyond descriptive plots. It conducts the following analyses **without selecting findings based on whether they agree with an initial hypothesis**:

1. **Data-coverage audit and trend analysis:** Count HMS-classified smoke days, distinguish missing data, and fit annual station-level linear trends for eligible years (2006–2025, ≥90% HMS coverage).
2. **Within-month comparisons:** For each station/year/month, compare mean smoke-day and non-smoke-day GHI/DNI/DHI after requiring ≥2 qualifying days per group, ≥90% HMS classification coverage, ≥98% SURFRAD daytime coverage, and MODIS cloud fraction ≤10% by default. Summarize median percentage differences; bootstrap 95% intervals by resampling calendar years. Wilcoxon p-values are exploratory.
3. **Adjusted regressions:** Fit station × year × month fixed-effect models of daily GHI, DNI and DHI with HMS smoke classification as a predictor, controlling for MODIS cloud fraction and estimated extraterrestrial irradiation. Approximate 95% intervals and p-values use standard errors clustered by calendar year.
4. **Smoke-severity models:** Estimate separate adjusted associations for light, medium and heavy HMS smoke, relative to no smoke. No monotonic relationship is imposed by the regression.
5. **Cloud sensitivity:** Recalculate matched-sample regression estimates for maximum MODIS cloud fractions of **1%, 10% and 25%**.

### Summary of the primary adjusted model

Using the supplied processed dataset and default filters, **118 station–month–year groups** provided **1,505 qualifying station-days** (623 smoke; 882 no smoke), spanning 17 calendar years. The following are **observational associations**, not causal effects:

| Measurement | Adjusted smoke versus no-smoke difference | Approximate 95% confidence interval | Relative to observed no-smoke mean |
| --- | ---: | ---: | ---: |
| GHI | −0.202 kWh/m²/day | −0.249 to −0.155 | −2.7% |
| DNI | −0.928 kWh/m²/day | −1.127 to −0.730 | −9.3% |
| DHI | +0.335 kWh/m²/day | +0.272 to +0.399 | +31.0% |

The unadjusted median **within-month percent differences** were −1.4% for GHI, −7.5% for DNI and +27.2% for DHI. These are medians over the 118 matched groups, **not** pooled raw-day differences. The adjusted findings are exploratory: residual confounding, weather-event dependence, selection by cloud filtering, and limited year clusters affect the strength of inference. **Positive, negative, null and inconsistent observations should all be reported**; the model specification does not establish a smoke-caused change.

For the full severity, station-level, trend and sensitivity results, see `results/statistics/STATISTICAL_RESULTS_TABLES.md` and `results/statistics/ALL_STATISTICAL_RESULTS_TABLE.csv` **after running the script**.

## 9. Key columns and quality flags

| Column | Meaning |
| --- | --- |
| `date`, `station` | UTC observation date and station ID (`tbl`, `fpk`, `dra`, `bon`) |
| `smoke_present` | `1` = HMS smoke detected; `0` = no detected plume; missing = unknown |
| `hms_status`, `surfrad_status`, `modis_status` | Whether each source returned usable information |
| `smoke_density` | Reported HMS light, medium, or heavy plume classification, if available |
| `cloud_fraction` | MODIS cloud-mask fraction, between 0 and 1 |
| `modis_pixel_count` | Number of observations contributing to the MODIS statistic |
| `ghi_kwh_m2`, `dni_kwh_m2`, `dhi_kwh_m2` | Daily integrated irradiance components (kWh/m²) |
| `ghi_coverage`, `dni_coverage`, `dhi_coverage` | Estimated fraction of required daytime measurements that passed QC |
| `clearness_index` | Daily GHI divided by estimated extraterrestrial horizontal irradiation in this pipeline; **not** an independently derived cloud-free flag |

## 10. Limitations and interpretation

- **Smoke detection:** HMS polygons identify detected smoke in the atmospheric column, not necessarily smoke at the ground or during the entire solar day. Detection methods and completeness can change over time.
- **Missing coverage:** Missing HMS records and the pre-August 2005 period are **unknown**, not smoke-free. Station-year or station-month trends should require a coverage threshold.
- **Cloud filtering:** The MODIS 1° cloud statistic may not describe local sky conditions, and dense smoke can be classified as cloud. A stricter filter can remove the very smoky days of interest.
- **Solar geometry and weather:** Monthly grouping reduces—but does not eliminate—seasonality and meteorological confounding. The comparison is **not a causal attribution** of irradiance loss to smoke.
- **Small samples and selection bias:** The primary adjusted analysis retains 1,505 of 12,852 available station-days after coverage, classification and within-month group-size requirements. The retained low-cloud subset may not represent days with the densest smoke; HMS also has ungraded-smoke observations not used in severity comparisons.
- **Statistical uncertainty:** The inferential model clusters by calendar year only. With 17 year clusters, spatial and multi-day weather dependence could affect confidence intervals and p-values. These exploratory tests should be checked using alternative assumptions before making strong claims.
- **Measurement uncertainty:** Daily SURFRAD integration depends on sample frequency, QC flags and availability. Consult [NOAA SURFRAD quality notices](https://gml.noaa.gov/grad/surfrad/problems.html) for known station/instrument issues.
- **Timestamp alignment:** Data are merged by **UTC calendar date**; daily HMS polygons and satellite overpasses are not perfectly synchronized with each station's daylight hours.

## 11. Reproducibility and GitHub submission

Commit the code, documentation, small processed tables (when appropriate), and the final figure PNGs—not bulk source downloads or authentication credentials. From the repository root in VS Code PowerShell:

```powershell
git status
git add README.md requirements.txt
git add scripts/make_final_figures.py scripts/analyze_smoke_statistics.py
git add "figures/Final Figures"
git add data/processed/final_figures
git add results/statistics
git status
git commit -m "Update figures, statistics, and reproducibility documentation"
git push origin main
```

If an output folder is intentionally excluded by `.gitignore`, check the rules with `git check-ignore -v "figures/Final Figures"` or `git check-ignore -v data/processed/final_figures/annual_hms_smoke_day_counts.csv` before using a force-add. Do **not** force-add raw observations or secrets.

For the instructor, ensure that:

1. The repository contains `README.md`, `requirements.txt`, the source scripts, and representative final graphs from multiple figure types.
2. Every claimed plot and output CSV is actually present in the GitHub commit, or clearly described as locally generated.
3. The figures are accompanied by the cloud/HMS/measurement filters and data-source credits.
4. `data/raw/`, local `data/cache/`, huge `.nc` archives, `.env` files, and NASA Earthdata tokens are not committed. Ensure `scipy` and `statsmodels` are actually listed in the committed `requirements.txt`.

The separate [NOAA SURFRAD quality notices](https://gml.noaa.gov/grad/surfrad/problems.html) can identify problematic station periods that need explicit discussion in a formal report.

## 12. References and scientific context

- Juliano et al. (2022), *Smoke from 2020 United States wildfires responsible for substantial solar energy forecast errors*. [DOI: 10.1088/1748-9326/ac5143](https://doi.org/10.1088/1748-9326/ac5143).
- Corwin et al. (2025), *Solar energy resource availability under extreme and historical wildfire smoke conditions*. [DOI: 10.1038/s41467-024-54163-8](https://doi.org/10.1038/s41467-024-54163-8).
- Keelin et al. (2021), *Quantifying the solar impacts of wildfire smoke in western North America*. [DOI: 10.1109/PVSC43889.2021.9518440](https://doi.org/10.1109/PVSC43889.2021.9518440).
- Additional study suggested for distinguishing smoke and non-smoke days: [DOI: 10.1029/2022JD037446](https://doi.org/10.1029/2022JD037446).
- Data: [NOAA SURFRAD](https://gml.noaa.gov/grad/surfrad/), [NOAA HMS](https://satepsanone.nesdis.noaa.gov/pub/FIRE/web/HMS/Smoke_Polygons/Shapefile/Annual_Bundles/), and [NASA MCD06COSP_D3_MODIS Collection 6.2](https://doi.org/10.5067/MODIS/MCD06COSP_D3_MODIS.062).

---

*Project code and documentation are intended for research and coursework. Interpretation of trends and smoke-related differences should be accompanied by data-coverage and cloud-screening sensitivity checks.*
