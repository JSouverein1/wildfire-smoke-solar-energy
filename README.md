# Wildfire Smoke and Solar Energy Resources in the United States (2005–2025)

**EN 530.637 — Energy Meteorology | Graduate Programming Project | Johns Hopkins University**  
**Author:** Joey Souverein

This project examines changes in satellite-detected wildfire smoke exposure and its relationship to measured solar radiation at four U.S. locations between **2005 and 2025**. A Python workflow merges ground-based NOAA SURFRAD measurements, NOAA Hazard Mapping System (HMS) smoke polygons, and NASA MODIS cloud information to evaluate smoke-day differences and longer-term solar-resource trends.

The analysis asks two related but distinct questions:

1. **Smoke exposure:** Have the numbers of HMS-detected smoke days changed over the study period?
2. **Solar resource:** How do global horizontal irradiation (GHI), direct normal irradiation (DNI), and diffuse horizontal irradiation (DHI) differ between smoke-classified and non-smoke days? Have their overall seasonal means changed over time?

**Main finding:** Under the primary low-cloud filtering and adjusted regression, smoke-classified days are associated with **lower GHI and DNI and higher DHI**. The longer-term **all-sky** annual irradiation series do not show statistically significant trends at the four stations. These are observational associations, **not causal estimates** of the effects of smoke or measurements of PV electricity production.

## Study area and datasets

**Period:** June–October, 2005–2025 (21 seasons; 12,852 possible station-day records).  
**Stations:**

| ID | NOAA SURFRAD station | State | Coordinates (approx.) |
| --- | --- | --- | --- |
| `tbl` | Table Mountain | Colorado | 40.125° N, 105.237° W |
| `fpk` | Fort Peck | Montana | 48.308° N, 105.102° W |
| `dra` | Desert Rock | Nevada | 36.624° N, 116.019° W |
| `bon` | Bondville | Illinois | 40.052° N, 88.373° W |

| Dataset | What it contributes | Official source |
| --- | --- | --- |
| **NOAA SURFRAD** | Ground observations of GHI, DNI, and DHI; quality and measurement coverage | [NOAA Global Monitoring Laboratory](https://gml.noaa.gov/grad/surfrad/) |
| **NOAA HMS smoke polygons** | Whether a satellite-detected smoke plume overlaps each station; qualitative light/medium/heavy smoke classification | [NOAA HMS](https://www.ospo.noaa.gov/products/land/hms.html) |
| **NASA MODIS MCD06COSP_D3_MODIS, Collection 6.2** | Daily cloud-mask fraction on a 1° × 1° grid for cloud screening | [NASA dataset DOI](https://doi.org/10.5067/MODIS/MCD06COSP_D3_MODIS.062) |

The processed data use **UTC calendar dates**. SURFRAD irradiance observations (W m⁻²) are integrated into daily irradiation (kWh m⁻²). In figures comparing average days, mean daily irradiation is reported in kWh m⁻² day⁻¹. DNI is measured normal to the Sun's rays and is not directly equivalent to radiation on a fixed horizontal surface.

HMS satellite records do **not** represent direct ground-level aerosol concentrations. Where HMS classifications are missing (including the period before the 2005 HMS archive begins), days are treated as **unknown**, not smoke-free.

## Data-processing and analysis workflow

```text
NOAA SURFRAD daily measurements    NOAA HMS smoke polygons    NASA MODIS daily cloud data
                \                         |                         /
                 \________________________|________________________/
                                          |
                              Python processing and QC
                                          |
                    data/processed/master_station_days.csv
                                          |
                 +------------------------+------------------------+
                 |                                                 |
       Smoke and low-cloud comparisons                       All-sky trends
       (matched station/year/month)               (June–October seasonal means)
                 |                                                 |
       Adjusted regression + figures                  Annual GHI/DNI/DHI trends
       + smoke-severity analyses                       + annual smoke-day trends
```

1. **SURFRAD processing:** Parse measurements, apply radiation quality checks, integrate GHI/DNI/DHI to daily energy per unit area, and record the fraction of valid daytime measurements.
2. **HMS classification:** Check station coordinates against the daily plume polygons. Retain smoke/no-smoke/unknown and the strongest applicable smoke-density classification.
3. **MODIS extraction:** Extract the cloud-mask fraction from the 1° grid cell containing each station. Cloud fraction is a satellite estimate rather than a continuous local sky observation.
4. **Merge and filter:** Join the three sources by station and UTC date into the master dataset; retain eligible records for each analysis.
5. **Statistical analysis:** Compute station/year/month matched comparisons, adjusted smoke-day regression estimates, station-specific estimates, smoke-severity associations, and sensitivity to the cloud threshold.
6. **Figures:** Produce annual trends, daily and monthly irradiation plots, smoke/no-smoke comparisons, and September 2020/2021 representative-day figures. An independent script adds confidence intervals to selected plots.

### Primary smoke-versus-no-smoke analysis settings

| Quality rule | Default |
| --- | ---: |
| Months included | June–October |
| Maximum MODIS cloud fraction | **10%** |
| Minimum valid daytime SURFRAD observations per radiation component | **98%** |
| Minimum HMS classification coverage in a matched station/year/month | **90%** |
| Minimum qualifying smoke days per matched group | **2** |
| Minimum qualifying non-smoke days per matched group | **2** |

The primary analysis retains **1,505 station-days** (623 smoke, 882 non-smoke) across **118 station-year-month comparison groups**. These filtered observations are not representative of every weather or smoke condition.

**Adjusted model:** Station-year-month fixed-effects regressions for each radiation component, controlling for residual MODIS cloud fraction and calculated daily extraterrestrial horizontal irradiation. Uncertainty is estimated with **calendar-year-clustered standard errors**. The script also runs sensitivity comparisons using **1%, 10%, and 25%** maximum cloud-fraction thresholds.

**Annual smoke trends** use HMS-known observations for seasons with at least 90% classification coverage. **Annual solar-resource trends** use quality-screened, **all-sky** SURFRAD days (without the low-cloud or HMS smoke filter) and require at least 80% June–October daily measurement coverage. Keeping these two samples separate avoids interpreting selected low-cloud observations as total seasonal solar availability.

## Main results

### Pooled adjusted smoke versus non-smoke associations

| Solar component | Adjusted change (kWh m⁻² day⁻¹) | Relative change | 95% CI (kWh m⁻² day⁻¹) | p-value |
| --- | ---: | ---: | ---: | ---: |
| **GHI** | −0.202 | −2.7% | [−0.249, −0.155] | 1.1 × 10⁻⁷ |
| **DNI** | −0.928 | −9.3% | [−1.127, −0.730] | 3.0 × 10⁻⁸ |
| **DHI** | +0.335 | +31.0% | [+0.272, +0.399] | 5.4 × 10⁻⁹ |

The percentage changes are relative to the corresponding observed non-smoke reference means. These regressions provide **associations**, not estimates of smoke-induced causal changes. Differences in cloudiness, smoke detection, solar geometry, measurement availability, and sampling remain possible sources of bias.

A larger *percentage* increase in DHI is plausible because diffuse radiation has a smaller clear-sky baseline; more scattered light may partly offset the decrease in direct horizontal radiation. However, separate regression estimates should not be treated as an exact daily radiation-energy balance.

### Long-term context

- Annual **HMS-detected smoke-day counts** show positive fitted trends at the four stations, subject to satellite observation and coverage changes.
- The four stations do **not** exhibit statistically significant linear trends in annual mean June–October **all-sky GHI, DNI, or DHI** in the qualifying observational years.
- Increased smoke exposure can coincide with an undetectable change in the seasonal mean because smoke occurs on only some days and cloud/weather variability also influences the measured solar resource.
- Station-specific regression results and smoke-severity comparisons should be interpreted alongside confidence intervals and sample sizes. A pooled significant effect does not imply significance at each individual station.

See [`results/statistics/adjusted_smoke_vs_no_smoke_statistics.csv`](results/statistics/adjusted_smoke_vs_no_smoke_statistics.csv) and [`results/statistics/STATISTICAL_RESULTS_TABLES.md`](results/statistics/STATISTICAL_RESULTS_TABLES.md) **after generating the statistical outputs**.

## Repository organization

The project uses the following structure. Optional acquisition scripts and local raw/cached datasets may differ depending on which version of the project has been checked out; the key scripts documented below should be copied into `scripts/` before running.

```text
wildfire-smoke-solar-energy/
├── README.md
├── requirements.txt
├── .gitignore
├── scripts/
│   ├── run_project.py                    # Original download/merge workflow (if present)
│   ├── hms.py, surfrad.py, ...           # Source-specific processing (if present)
│   ├── make_final_figures.py            # Original 30-figure generator
│   ├── make_final_figures_95CI.py       # Separate confidence-interval figure generator
│   └── analyze_smoke_statistics.py      # Regression, trends, and result tables
├── data/
│   ├── raw/                              # Optional bulk source downloads; typically ignored
│   ├── cache/                            # Optional source caches; typically ignored
│   └── processed/
│       ├── master_station_days.csv       # Input for both offline analysis scripts
│       ├── final_figures/                # Original figure CSV outputs
│       └── final_figures_95CI/           # Confidence-interval figure CSV outputs
├── figures/
│   ├── Final Figures/                    # Original figures (six subfolders)
│   └── Final Figures 95CI/               # 95%-CI figures (six subfolders)
└── results/
    └── statistics/                       # Adjusted comparisons, trends, sensitivity, plots
```

Both figure scripts make **30 PNG plots** across six categories when run with their default settings:

| Category | Number of plots |
| --- | ---: |
| Annual HMS smoke-day trends | 1 |
| Annual all-sky GHI/DNI/DHI trends | 3 |
| Daily irradiation and smoke severity (July–September 2020 and 2021) | 6 |
| Monthly smoke versus no-smoke comparisons (June–October) | 5 |
| Monthly irradiation and smoke trends (June–October) | 5 |
| Representative smoke-day comparisons (September 2020 and 2021) | 10 |
| **Total** | **30** |

The 95%-CI script also exports SVG versions of applicable plots, useful for inserting into a report.

## Setup and installation

Use Python 3.10 or newer. From the **repository root** in VS Code / Windows PowerShell:

```powershell
py -3 -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

The requirements include NumPy, pandas, SciPy, Statsmodels, Matplotlib, requests, GeoPandas, Shapely, h5py, and supporting dependencies. Running the figure/statistical scripts is **offline** and does not require new downloads once `data/processed/master_station_days.csv` exists.

If the master CSV is stored elsewhere, both scripts support `--input "path/to/master_station_days.csv"`.

### Reproduce results from the processed dataset (recommended)

```powershell
# Original figures (30 plots)
python scripts/make_final_figures.py

# Separate version with confidence intervals (30 plots)
python scripts/make_final_figures_95CI.py

# Statistical analysis, sensitivity tests, and tables
python scripts/analyze_smoke_statistics.py
```

To regenerate selected figure families without running every plot:

```powershell
python scripts/make_final_figures_95CI.py --only-annual-trends
python scripts/make_final_figures_95CI.py --only-monthly-trends
python scripts/make_final_figures_95CI.py --only-figure3
python scripts/make_final_figures_95CI.py --only-figure5
```

`--only-figure3` generates the **five monthly smoke versus no-smoke comparison plots**; `--only-figure5` generates the **ten September representative-day plots**. These names are retained from the script's internal plot-family numbering, not the manuscript figure numbers.

Example of changing the cloud threshold:

```powershell
python scripts/analyze_smoke_statistics.py --max-cloud 0.25 --output results/statistics_cloud25
python scripts/make_final_figures_95CI.py --only-figure3 --max-cloud 0.25
```

**Important:** Regenerating figures with a different cloud threshold overwrites matching files in that script's output folder. Preserve earlier outputs or use a separate working copy for alternate scenarios. The **latest standalone 95%-CI script** saves to `figures/Final Figures 95CI/` and `data/processed/final_figures_95CI/`; if an older downloaded copy saves to `Final Figures/` instead, update that copy before running it so it does not overwrite original figures.

### Rebuild source data (optional; network access required)

If the original acquisition scripts are present, `scripts/run_project.py` orchestrates NOAA/NASA data processing. Consult its built-in `--help` and the project settings before running the full 2005–2025 downloads. NASA LAADS downloads may require Earthdata credentials. **Do not commit authentication tokens, bulk raw NetCDF files, cached credentials, or private `.env` files.** Rebuilding the master CSV can overwrite an existing processed dataset; back it up first.

## Understanding the confidence intervals

The standalone `scripts/make_final_figures_95CI.py` adds uncertainty displays suited to each plot type:

| Figure | Interval or uncertainty display | Interpretation |
| --- | --- | --- |
| Annual smoke-day and all-sky solar trends | Pointwise 95% OLS confidence bands | Uncertainty in the fitted **mean trend**, not individual-year variability |
| Monthly irradiation trendlines | Pointwise 95% OLS confidence bands | Uncertainty in fitted trends of annual monthly means |
| Monthly smoke/no-smoke percentage differences | 95% percentile-bootstrap intervals (3,000 resamples) | Exploratory intervals from resampling eligible smoke/non-smoke days within each group |
| Representative-day category averages | 95% Student-t intervals where **at least 3 selected days** exist | Uncertainty across selected days only; may be unstable due to very small samples |
| Individual daily irradiation plots | Individual observations (no confidence bands) | Not fitted means; no interval is inferred for a single daily observation |

Confidence bands do **not** incorporate instrument calibration biases, HMS smoke misclassification, imperfect MODIS cloud detection, or all forms of temporal dependence. In particular, a confidence band for a regression line is **not** a prediction interval and should not be interpreted as uncertainty in solar resource in a particular future year.

## Key generated outputs

**Statistical results — `results/statistics/`:**

- `adjusted_smoke_vs_no_smoke_statistics.csv` — pooled GHI/DNI/DHI adjusted results and 95% confidence intervals.
- `adjusted_smoke_vs_no_smoke_by_station.csv` — adjusted differences separately by station.
- `adjusted_smoke_severity_statistics.csv` — light/medium/heavy smoke associations relative to no smoke.
- `cloud_threshold_sensitivity.csv` — alternative MODIS cloud fraction thresholds.
- `annual_smoke_trend_statistics.csv` — annual smoke-day trend slopes.
- `annual_allsky_solar_resource_trend_statistics_2005_2025.csv` — seasonal all-sky GHI/DNI/DHI trends.
- `ALL_STATISTICAL_RESULTS_TABLE.csv`, `STATISTICAL_RESULTS_TABLES.md`, `STATISTICAL_FINDINGS.md` — consolidated reports.

**Confidence-interval figure data — `data/processed/final_figures_95CI/`:**

- `monthly_irradiation_trend_statistics_95ci.csv` — monthly trend slopes and confidence intervals.
- `monthly_smoke_vs_no_smoke_irradiation.csv` — monthly differences and bootstrap intervals.
- `representative_selected_day_means_95ci.csv` — representative-day category means, selected sample sizes, and available intervals.

These outputs are generated by the scripts; their presence in the public GitHub repository depends on what has actually been committed.

## Limitations

- **Smoke is not an aerosol measurement:** HMS polygons and light/medium/heavy labels do not quantify aerosol optical depth, smoke duration, or ground-level particulate exposure.
- **Cloud classification is imperfect:** The MODIS 1° grid is coarse relative to station conditions, and smoke can interfere with cloud detection; filtering may exclude important severe-smoke days.
- **Selected sample:** The matched analysis uses a restricted low-cloud subset (1,505 of 12,852 station-days), so its results should not be generalized automatically to all weather conditions.
- **Measurement changes and coverage:** SURFRAD instrumentation, sample frequency, quality control, and station availability vary across the study period. Review the [SURFRAD quality notices](https://gml.noaa.gov/grad/surfrad/problems.html).
- **Temporal alignment:** HMS polygons, MODIS overpasses, and ground observations are not fully synchronized despite matching by UTC day.
- **Model uncertainty:** Year-clustered regressions rely on observational model assumptions and have limited year clusters; confidence intervals are not comprehensive total measurement uncertainty.

## Data availability and citations

The input observations are publicly available from [NOAA SURFRAD](https://gml.noaa.gov/grad/surfrad/), [NOAA HMS](https://www.ospo.noaa.gov/products/land/hms.html), and [NASA MCD06COSP_D3_MODIS Collection 6.2](https://doi.org/10.5067/MODIS/MCD06COSP_D3_MODIS.062). Local processed datasets, figures, and result tables are produced by this repository's code and may be included in the repository subject to file size and licensing considerations.

Related research:

- Juliano et al. (2022), *Smoke from 2020 United States wildfires responsible for substantial solar energy forecast errors*, [DOI: 10.1088/1748-9326/ac5143](https://doi.org/10.1088/1748-9326/ac5143).
- Corwin et al. (2025), *Solar energy resource availability under extreme and historical wildfire smoke conditions*, [DOI: 10.1038/s41467-024-54163-8](https://doi.org/10.1038/s41467-024-54163-8).
- Gilletly et al. (2023), *Evaluating the impact of wildfire smoke on solar photovoltaic production*, [DOI: 10.1016/j.apenergy.2023.121303](https://doi.org/10.1016/j.apenergy.2023.121303).

**AI-use acknowledgment:** OpenAI ChatGPT assisted with Python workflow development, data acquisition automation, statistical-analysis and figure-generation code, and documentation. The author is responsible for evaluating the resulting methods, data, and scientific conclusions.

## Uploading the updated README to GitHub

Copy this file to the **root** of your local repository as `README.md` (replacing the old one), review the diff, and push:

```powershell
git status
git diff -- README.md
git add README.md
git commit -m "Document final smoke analysis, figures, and confidence intervals"
git push origin main
```

To upload additional changed scripts and figures as well, inspect `git status` and stage those files deliberately before committing. Nothing is pushed to GitHub automatically by this README.
