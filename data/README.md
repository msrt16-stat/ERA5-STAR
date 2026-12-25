# Data (not under version control)

## Paper1_v2 (current): buffered domain, 2019-2025

| | |
|---|---|
| Files | `era5_buf15_<year>_daily_h24.rds`, years 2019-2025 (git-ignored; archived with the submission release) |
| Source | ERA5 hourly data on single levels (Hersbach et al. 2018, DOI 10.24381/cds.adbb2d47), Copernicus Climate Change Service. Ten variables from the ECMWF ARCO store of the same dataset (`scripts/download_era5_arco.R`), snow depth and volumetric soil water layer 1 from the CDS API (`scripts/download_era5_hourly.R`). Licence: CC-BY 4.0; "Contains modified Copernicus Climate Change Service information". |
| Daily value | mean of the 24 hourly values 00-23 UTC; accumulated variables (precipitation, solar radiation) use hours 01-23 and 00 of the next day (`scripts/era5_hourly_to_daily.R`, `SAMPLE = "h24"`) |
| Grid | 108 x 83 cells at 0.25 deg, lon 2.00-28.75 E, lat 38.25-58.75 N (`scripts/domain_buf15.R`, `domain_buf15_crop.R`) |
| Shape | 8964 cells x days rows, 20 columns |

| Year | MD5 |
|---|---|
| 2019 | a144adf219f852798ff5bbadce01bfa4 |
| 2020 | e4b97a86ebc79e11f4a5307fd0262e06 |
| 2021 | 5bc7053b710512fd8241503754aea4c2 |
| 2022 | 56c192ff28e7e824c949295ccff6547c |
| 2023 | 0a6828ea890ffd07990b26b901d5e365 |
| 2024 | d3f4f025ca074054cc1d600c0c486963 |
| 2025 | f029004a920f73a6b0b5f35c21c73909 |

## Paper1 (previous, 2023 only)

| | |
|---|---|
| File | `era5_europe_2023_full_all_vars.rds` (place it in this folder; it is git-ignored) |
| Source | ERA5 hourly reanalysis on single levels, Copernicus Climate Change Service (C3S), Climate Data Store |
| Period | 2023-01-01 to 2023-12-31, one value per day (column `hour`) |
| Domain | Europe, 81 x 53 grid at 0.25 deg (lon index `x`, lat index `y`); N = 4293 cells, T = 365 days |
| Variables | 2 m temperature (`temp_C`, response), 10 m wind u/v, 2 m dewpoint, mean sea-level pressure, skin temperature, snow depth, surface pressure, surface solar radiation downwards, total cloud cover, total precipitation, volumetric soil water layer 1, elevation, land-sea mask |
| Size | 66,060,369 bytes; data frame 1,566,945 x 20 |
| MD5 | `765f4c3bad69cdfdfb17428b85aa0e47` |

**How this file was built (established 2026-12-02 by reconstruction, not from a record):** each value is the
mean of the four ERA5 values stamped 00, 06, 12 and 18 UTC of that day, for every variable, including the
accumulated ones (precipitation and solar radiation, no time shift) -- i.e. the CDS dataset
`derived-era5-single-levels-daily-statistics` with `daily_statistic = daily_mean`, `frequency = 6_hourly`,
`time_zone = utc+00:00`. The column `hour` ("00:00") is only a date stamp. Evidence: daily means recomputed
from hourly `reanalysis-era5-single-levels` data for January 2023 (scripts/download_era5_hourly.R) correlate
1.00000 with this file for t2m, msl, ssrd, tp and tcc under that definition, against 0.94-0.998 for the 24-hour
mean and 0.67-0.97 for the 00 UTC value. The download date and the student's conversion script are still unknown.

New years (and a rebuilt 2023) come from scripts/download_era5_hourly.R + scripts/era5_hourly_to_daily.R, with
`SAMPLE = "h24"` (24-hour mean, accumulated variables shifted by one hour; default) or `SAMPLE = "h6"`
(reproduces the definition above).

Verify the file before any run:
```r
tools::md5sum("data/era5_europe_2023_full_all_vars.rds")   # must be 765f4c3bad69cdfdfb17428b85aa0e47
```
Every analysis script also records the MD5 of the file it used in its `results/*_meta.txt`.

**Decision (2026-12-02, option (a)):** all analyses, including 2023, use the 24-hour means (`SAMPLE = "h24"`,
files `data/era5_europe_<year>_daily_h24.rds`). The old file is kept only to document the earlier results;
the 2023 analysis is rerun with `bash scripts/rerun_h24.sh` (results in `run_h24/results/`).
