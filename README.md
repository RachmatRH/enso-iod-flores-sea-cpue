# ENSO–IOD ocean variability and purse-seine CPUE, Flores Sea (2023 vs 2025)

Code accompanying the manuscript *Month-scale oceanographic anomalies in the western Flores Sea during contrasting El Niño–Southern Oscillation and Indian Ocean Dipole conditions: a purse-seine case study*.

Baseline: 1993–2022. Case seasons: September–December 2023 and 2025. Unit of effort: one georeferenced purse-seine set (35 sets in 2023, 68 in 2025).

## Run order
1. `python revision_analyses.py DATA_DIR OUT_DIR` — writes `klim_dmi_psl.csv` (fishing-box monthly means and indices) and `setting_unik.csv` (one row per set, with daily GLORYS12V1 values), and prints the results below.
2. `recompute_base.py` — reads `klim_dmi_psl.csv`, writes `z_bulanan_base1993_2022.csv`.
3. The other scripts read these files, the GLORYS12V1 and MODIS files, and the climate indices.

## Which script gives which result
| Manuscript | Script |
|---|---|
| Tables 1, 3, 4 (seasonal correlations, seasonal and calendar-month z; Equations 1–5) | `recompute_base.py` |
| Table 2, partial and lag correlations, November 2025 mixed layer depth | `revision_analyses.py` |
| Tables 5 and 7, October–December comparison, 70-record sensitivity test, Spearman tests | `revision_analyses.py` |
| Hurdle model (GEE clustered by trip) and exploratory GAMs (section 3.5) | `cpue_models_review.py` |
| Surface-current divergence (Equation 6, section 3.4, Figure S2) | `fig_upw.py`; values at set locations in `revision_analyses.py` |
| Method checks: GLORYS12V1 vs MODIS SST, divergence vs chlorophyll-a, trend and correlation assumptions, bootstrap of the SST sign reversal, Gamma vs lognormal (sections 2.2, 2.5, 2.7, 3.1, 3.4) | `method_checks.py` |
| Sensitivity of the CPUE comparisons to uncertain dates in the 2023 records (section 2.7) | `date_checks.py` |
| R replication: Table 2, partial correlations, Table 4, CPUE comparison (base R) | `korelasi_bulanan_dan_cpue.R` |
| R replication: seasonal anomalies and correlation with DMI (terra, dplyr, ggplot2) | `analisis_ENSO_IOD_LautFlores.R` |
| Maps and time series | `fig_peta.py`, `fig_anom.py`, `fig_trend.py`, `fig_line.py`, `fig_ts.py`, `fig_3frame.py`, `fig_10y.py` |
| Figure 7 (CPUE) | `fig_cpue2.py` |
| Figure 6 (calendar-month z) | `fig_cpue.py` (its CPUE panel is an earlier version, replaced by `fig_cpue2.py`) |
| Monthly GeoTIFF export | `export_raster.py` |
| Not used in the manuscript (early version, trend fitted on 1993–2025) | `fig_klim.py` |

## Data (not included)
- GLORYS12V1 monthly and daily: Copernicus Marine, GLOBAL_MULTIYEAR_PHY_001_030, https://doi.org/10.48670/moi-00021
- MODIS-Aqua L3 chlorophyll-a: NASA OB.DAAC
- Niño 3.4 and Dipole Mode Index (HadISST): NOAA PSL
- Catch records: available from the corresponding author on request.

## Notes
- The figure scripts read inputs from fixed local paths (for example `/mnt/user-data/uploads/JurnalUpwelling/...` and `/home/claude/out/...`); edit these to your own locations. Download credentials are never stored in this repository.
- Current speed in the fishing box is the magnitude of the box-mean velocity.
- `fig_upw.py` also draws a trial upwelling-potential index. It was not supported by MODIS chlorophyll-a (see `method_checks.py`) and is no longer used in the manuscript.
- Vorticity is still exported as a raster by `fig_upw.py` but is not used in the manuscript.
- Python 3 (see `requirements.txt`) and R 4.x.

## Changes, December 2026
- `fig_upw.py`: fixed the nearest-cell search (masked coordinates had left most 2025 sets without a value) and switched to the 68-set table.
- `fig_peta.py`, `fig_ts.py`, `fig_cpue.py`: now read the 68-set table `setting_unik.csv`.
- Added `revision_analyses.py`, `cpue_models_review.py`, `korelasi_bulanan_dan_cpue.R`, `method_checks.py` and `date_checks.py`.
- Removed the upwelling-potential index from `revision_analyses.py`.

## Funding
Universitas Hasanuddin, Thematic Research Group (TRG) Batch 4 research grant scheme, Fiscal Year 2026 (Contract No. 03489/UN4.1.7/PT.01.03/2026).

## Licence
MIT (see `LICENSE`).
