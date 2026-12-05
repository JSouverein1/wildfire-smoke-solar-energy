# Statistical results — wildfire smoke and solar irradiation

Study period: June–October 2005–2025, four SURFRAD stations. Primary maximum MODIS cloud fraction: 10%.

Each table includes all results, regardless of significance or direction. Results are observational, not causal.

## Adjusted smoke versus non-smoke (primary model)

| Measurement | Difference (kWh/m²/day unless stated) | 95% CI | Relative change | p-value | Sample |
|---|---:|---:|---:|---:|---:|
| GHI | -0.202 kWh/m²/day | [-0.249, -0.155] | -2.7% | 1.1e-07 | 1,505 days / 118 blocks |
| DNI | -0.928 kWh/m²/day | [-1.127, -0.730] | -9.3% | 3e-08 | 1,505 days / 118 blocks |
| DHI | +0.335 kWh/m²/day | [+0.272, +0.399] | +31.0% | 5.4e-09 | 1,505 days / 118 blocks |

## Unadjusted within-month matched comparisons (all stations)

| Measurement | Median difference | 95% year-bootstrap CI | Positive blocks | p-value (exploratory Wilcoxon) |
|---|---:|---:|---:|---:|
| GHI | -1.4% | [-2.5%, -0.3%] | 46/118 | 0.062 |
| DNI | -7.5% | [-10.9%, -5.0%] | 24/118 | 4.4e-11 |
| DHI | +27.2% | [+23.6%, +36.9%] | 101/118 | 1.6e-17 |

## Adjusted smoke-severity comparison

| Measurement | Severity | Difference | 95% CI | Relative change | p-value |
|---|---|---:|---:|---:|---:|
| GHI | Light | -0.134 | [-0.182, -0.087] | -1.8% | 1.9e-05 |
| GHI | Medium | -0.319 | [-0.379, -0.258] | -4.2% | 6.3e-09 |
| GHI | Heavy | -0.617 | [-0.757, -0.477] | -8.2% | 6.9e-08 |
| DNI | Light | -0.629 | [-0.777, -0.482] | -6.3% | 1.1e-07 |
| DNI | Medium | -1.446 | [-1.644, -1.249] | -14.4% | 4.7e-11 |
| DNI | Heavy | -2.745 | [-3.394, -2.096] | -27.4% | 1.2e-07 |
| DHI | Light | +0.226 | [+0.181, +0.272] | +20.9% | 1.2e-08 |
| DHI | Medium | +0.530 | [+0.456, +0.605] | +49.0% | 7.3e-11 |
| DHI | Heavy | +0.977 | [+0.780, +1.175] | +90.2% | 1.4e-08 |

## Annual smoke-day trends

| Station | Years included | Change in smoke days per year | 95% CI | p-value |
|---|---:|---:|---:|---:|
| Table Mountain | 19 | +3.60 | [+2.06, +5.14] | 0.00012 |
| Fort Peck | 19 | +3.60 | [+1.94, +5.26] | 0.00027 |
| Desert Rock | 19 | +2.00 | [+0.57, +3.42] | 0.0089 |
| Bondville | 19 | +4.88 | [+3.11, +6.65] | 2.1e-05 |

## Sensitivity to cloud threshold

| Max cloud fraction | Measurement | Difference | 95% CI | Relative change | Matched blocks | Days |
|---:|---|---:|---:|---:|---:|---:|
| 1% | GHI | -0.225 | [-0.292, -0.159] | -2.9% | 59 | 744 |
| 1% | DNI | -1.016 | [-1.270, -0.763] | -9.6% | 59 | 744 |
| 1% | DHI | +0.366 | [+0.280, +0.451] | +37.1% | 59 | 744 |
| 10% | GHI | -0.202 | [-0.249, -0.155] | -2.7% | 118 | 1505 |
| 10% | DNI | -0.928 | [-1.127, -0.730] | -9.3% | 118 | 1505 |
| 10% | DHI | +0.335 | [+0.272, +0.399] | +31.0% | 118 | 1505 |
| 25% | GHI | -0.179 | [-0.236, -0.122] | -2.5% | 169 | 2334 |
| 25% | DNI | -0.852 | [-1.042, -0.661] | -9.0% | 169 | 2334 |
| 25% | DHI | +0.312 | [+0.260, +0.364] | +26.0% | 169 | 2334 |

## Interpretation

- Report positive, negative, and inconclusive results; do not filter findings by p-value.
- Adjusted estimates account for station-year-month fixed effects, MODIS cloud fraction, and extraterrestrial irradiation.
- Confidence intervals and p-values are exploratory due to spatial and temporal dependence and data selection.
- The full CSV contains sample counts, station-specific matched medians, and data-quality counts.
