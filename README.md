# ENSO–IOD ocean variability and purse-seine CPUE, Flores Sea (2023 vs 2025)

Code accompanying the manuscript *Contrasting seasonal ocean conditions in the 2023 El Niño–positive IOD year and the 2025 weak La Niña–negative IOD year, and their relation to purse-seine CPUE of small and large pelagic fishes in the Flores Sea*.

## Contents
- `python/` — analysis and figure scripts used for the manuscript (baseline 1993–2022).
  - `recompute_base.py` seasonal correlations, trends, z-scores (baseline 1993–2022)
  - `fig_anom.py`, `fig_peta.py`, `fig_trend.py`, `fig_line.py`, `fig_ts.py`, `fig_3frame.py`, `fig_10y.py` maps and time-series figures
  - `fig_upw.py` surface-current divergence and exploratory upwelling-potential proxy
  - `fig_cpue.py`, `fig_cpue2.py` CPUE and monthly z-score figures
  - `export_raster.py` monthly GeoTIFF export
- `R/analisis_ENSO_IOD_LautFlores.R` — R replication of the seasonal anomaly and correlation analysis in the fishing box (terra, dplyr, ggplot2).

## Data (not included)
- GLORYS12V1 monthly/daily: Copernicus Marine, GLOBAL_MULTIYEAR_PHY_001_030, https://doi.org/10.48670/moi-00021
- MODIS-Aqua L3 Chl-a and SST: NASA OB.DAAC
- Niño 3.4 and Dipole Mode Index (HadISST): NOAA PSL
- Catch records: available from the authors on reasonable request.

## Notes
- Scripts read inputs from local paths (e.g. `/mnt/user-data/uploads/JurnalUpwelling/...`); edit these to your own data locations. Download credentials are never stored in this repository.
- The upwelling-potential index is an exploratory proxy only, not evidence of upwelling.
- Scripts were run in Python 3 (numpy, pandas, netCDF4, matplotlib, scipy, statsmodels, rasterio) and R 4.x.
