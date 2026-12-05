# Statistical findings: wildfire smoke and solar irradiation

**Study:** June–October, 2005–2025, four SURFRAD stations.
**Primary filters:** MODIS cloud fraction ≤ 10%; SURFRAD daylight coverage ≥ 98%; monthly HMS coverage ≥ 90%; minimum 2 smoky and 2 nonsmoky days per station-year-month.

## Data audit

- 12,852 station-days in the full study; 3,347 HMS smoke days, 9,061 HMS non-smoke days, 444 missing HMS station-days.
- 2,150 light, 659 medium, 283 heavy smoke days; 255 smoke days with unknown density (excluded from primary matched analysis).
- **Primary inferential sample:** 118 matched station-year-month blocks; 1,505 station-days; 17 unique calendar years.

## Primary result: adjusted smoke versus non-smoke comparisons

Within each station-year-month, the model subtracts the block mean (equivalent to station × year × month fixed effects), then adjusts for MODIS cloud fraction and extraterrestrial horizontal irradiation. Standard errors are clustered by calendar year; approximate two-sided t-based p-values use number of year clusters minus one degrees of freedom.

| Metric | Adjusted smoke difference (95% CI) | Relative to no-smoke mean | Approx. p |
|---|---:|---:|---:|
| GHI | -0.202 (-0.249, -0.155) kWh/m²/day | -2.7% | 1.1e-07 |
| DNI | -0.928 (-1.127, -0.730) kWh/m²/day | -9.3% | 3e-08 |
| DHI | 0.335 (0.272, 0.399) kWh/m²/day | 31.0% | 5.4e-09 |

**Important:** These are conditional observational associations, not causal estimates of what the smoke alone did. The sample is limited to matched, low-cloud station-month-year blocks.

## Unadjusted matched-block medians

Median of each block's percentage change: `100 × (mean smoke-day irradiation − mean no-smoke-day irradiation) / mean no-smoke-day irradiation`. Bootstrap confidence intervals resample **calendar years** (not individual station-days), retaining all eligible stations and months for sampled years.

| Metric | Median within-month percent difference (95% bootstrap CI) | Blocks with positive change |
|---|---:|---:|
| GHI | -1.4% (-2.5%, -0.3%) | 46/118 |
| DNI | -7.5% (-10.9%, -5.0%) | 24/118 |
| DHI | 27.2% (23.6%, 36.9%) | 101/118 |

## Changes in HMS-detected smoke-day counts

Linear regression of **number of smoke days per June–October season** versus calendar year. The first partial HMS season (2005) is excluded; years with <90% valid HMS classifications are excluded. All detected smoky days are counted, including ones with unknown density.

| Station | Years | Change in smoke days per year (95% CI) | Approx. p |
|---|---:|---:|---:|
| Table Mountain | 19 | +3.60 (2.06, 5.14) | 0.00012 |
| Fort Peck | 19 | +3.60 (1.94, 5.26) | 0.00027 |
| Desert Rock | 19 | +2.00 (0.57, 3.42) | 0.0089 |
| Bondville | 19 | +4.88 (3.11, 6.65) | 2.1e-05 |

**Caution:** A trend in satellite-detected smoke-day classifications cannot, by itself, establish a climate-driven trend. HMS detection practices and the availability of imagery can change over time.

## Smoke-density association: adjusted effect versus no smoke

| Metric | Light | Medium | Heavy |
|---|---:|---:|---:|
| GHI | -1.8% | -4.2% | -8.2% |
| DNI | -6.3% | -14.4% | -27.4% |
| DHI | +20.9% | +49.0% | +90.2% |

These are associations from the same matched blocks, not three randomized groups. HMS light/medium/heavy classifications are categorical plume labels, not calibrated aerosol optical depth or surface PM2.5.

## Cloud threshold sensitivity

| Max MODIS cloud fraction | Matched blocks | Station-days | GHI change (kWh/m²/day) | DNI change | DHI change |
|---:|---:|---:|---:|---:|---:|
| 1% | 59 | 744 | -0.225 | -1.016 | 0.366 |
| 10% | 118 | 1505 | -0.202 | -0.928 | 0.335 |
| 25% | 169 | 2334 | -0.179 | -0.852 | 0.312 |

## Statistical interpretation and limitations

1. Positive DHI and decreasing DNI are consistent with aerosol scattering/attenuation, but station-level smoke classification cannot establish the actual optical depth of the plume at the measurement time.
2. Restricting to low-cloud days reduces obvious cloud confounding, but MODIS cloud fractions refer to a 1° grid cell, not exact station-level cloud. Thick smoke may also be misclassified as cloud.
3. Using station-year-month blocks minimizes seasonal and geographic mixing; adding day-specific extraterrestrial irradiation helps account for solar geometry. Unmeasured weather/aerosol conditions and within-month variability remain.
4. P-values and confidence intervals are **exploratory** given only a modest number of calendar-year clusters, spatial/weather dependence, selective matching, multiple outcomes and possible HMS detection changes.
5. The analysis uses irradiance **integrated over the day** (kWh/m²/day), so the reported effects should not be labeled hourly W/m² changes.
6. The descriptive HMS smoke count includes smoke-positive days with unknown density, while the radiation comparisons exclude them to match the current graph-generation code. These rules should be made explicit in the methods.

## Reproduce

```powershell
python scripts/analyze_smoke_statistics.py
```

This script reads only `data/processed/master_station_days.csv`; it does not download NOAA or NASA data.

