## Changes

`load_CARRA_data` (`lib/io.py`) can now read the new CARRA forcing files (`Data/CARRA/latest`), and it handles incomplete forcing records.

### 1. One station per file
In the new files, each file holds one station, with its ID in the file attributes (`stid`), and there is no `station` dimension. The reader selected the station with `ds.where(ds.stid == c.station)`, which raised `TypeError: cond argument is True but must be a Dataset or DataArray`. Now:
- files with a `stid` variable (several stations, as in `test_data/`) are read as before;
- otherwise the whole file is used, with a warning if its `stid` attribute differs from the station name.

### 2. Incomplete records
The new files (version of 2026-11-30) have gaps at the same dates for all stations:

| Gap | Variables |
|---|---|
| first time step (1990-09-01 00:00) | `ssrd`, `strd`, `tp` (accumulated fluxes) |
| after 2026-09-30 21:00 (`tp`: 18:00) to the end of the file (2026-11-30) | all |
| March 2024 (31 days) | `r2` (not used by the model, which uses `sh2`) |
| 219 steps, longest gap 2 days | `sh2` |

The reader interpolated gaps linearly, which cannot fill a gap at the start: that NaN stopped the model ("LongwaveRadiationDownWm2 has NaNs"). At the end, it would have repeated the last values for two months.
- **Start and end:** the forcing is now trimmed to the period where all forcing variables are available, with a message. For the new files: 1990-09-01 03:00 to 2026-09-30 18:00 (105,430 steps).
- **Inside that period:** gaps are still filled by linear interpolation, and gaps longer than one day are reported.

### 3. Other loading fixes
- **Hourly runs** (`c.freq = 'h'`) failed with recent pandas: `resample('H')` is now `resample('h')`. The text column `timestamp` of the new files then stopped the interpolation, so text columns are now dropped before resampling.
- **Missing altitude** (NaN for `Aurora` and `T2m`): the altitude is now estimated from the mean surface pressure (standard atmosphere), with a message. It is only used to choose the initial profile (below or above 1500 m). With NaN, both stations would have been given the accumulation-zone profile without notice.
- **Forcing with NaNs after loading:** `load_surface_input_data` now raises a `ValueError` naming the variable, instead of returning `None` and failing with `cannot unpack non-iterable NoneType`.

### 4. Plotting after a run
After every run, `plot_output.main` failed and no figure was made:
- **`constants.csv` could not be read** (`ParserError: Expected 2 fields in line 146, saw 3`). `Struct.write` (`lib/initialization.py`) wrote every attribute as `key,value` without quoting. Since #21, the constants object also holds `c.budget`, the per-step accumulator of the closure diagnostics, which is a dict with a comma in it. `Struct.write` now skips containers (dict, list, array) and quotes values when needed (`csv` module). `budget` is the only container, so the file is otherwise unchanged.
- **Reading `constants.csv` with pandas 3** (`TypeError: Invalid value for dtype 'str'`): the value column is read as `object`, so numbers can be put back in it. Same fix in `tools/prepare_initial_state_from_spin_up.py` and `tools/track_layers.py`.
- **SUMup density profiles** (`TypeError: expected non-empty vector for x` in `plot_density_time_series`): a profile split where the depths decrease can leave an empty part; parts with fewer than 3 points are now skipped.

The figures of DY2 from the 2026-11-30 run (`output/new version`) are now all produced.

New script `tools/replot_and_compare.py` redoes the figures of every run in a folder (default `output/new version`), reporting stations that fail. It then runs `tools/compare_versions.py` against an earlier run (default `output/2026-03-16`, the March 2026 CARRA run).

### Check against the raw files
All 128 files of `Data/CARRA/latest` load, except `NUK_B` and `WEG_B`, where every forcing variable is NaN in the file (both are coastal bedrock sites). Averages over the loaded period, raw file vs model input, at KAN_M, Summit, DY2 and Aurora, both 3-hourly and hourly:
- `t2m`, `sh2`, `si10`, `sp`, `ssrd`, `strd` and `al` agree in units and means. The only differences come from the interpolated gaps.
- Precipitation: model input is 2 % above the raw `tp` sum (KAN_M 517 vs 506 mm/yr), because negative 3 h values are clipped to 0.

The test files have neither layout change nor gaps, and sections 3 and 4 do not change the model: the test outputs are identical. The loaded test forcing was also compared column by column with `main`, and it is identical.

## Effect on the test runs

Totals over each test case in m w.e. (fix/carra-single-station-files vs main). Constant Tdeep = 263 K, no spin-up (initial profiles from input/initial state).

**All compared variables are identical.**

| Test case | Variable | main | fix/carra-single-station-files | Difference | Difference (%) |
|---|---|---|---|---|---|
| DY2_2012 | Total melt | 0.707 | 0.707 | +0.000 | +0.0 |
| DY2_2012 | Surface melt | 0.661 | 0.661 | +0.000 | +0.0 |
| DY2_2012 | Internal melt | 0.046 | 0.046 | +0.000 | +0.0 |
| DY2_2012 | Runoff | 0.023 | 0.023 | +0.000 | +0.0 |
| DY2_2012 | Refreezing | 0.710 | 0.710 | +0.000 | +0.0 |
| DY2_2012 | Sublimation | 0.001 | 0.001 | +0.000 | +0.0 |
| DY2_2012 | SMB | 0.565 | 0.565 | +0.000 | +0.0 |
| DY2_2019 | Total melt | 0.262 | 0.262 | +0.000 | +0.0 |
| DY2_2019 | Surface melt | 0.247 | 0.247 | +0.000 | +0.0 |
| DY2_2019 | Internal melt | 0.016 | 0.016 | +0.000 | +0.0 |
| DY2_2019 | Runoff | 0.000 | 0.000 | +0.000 | n/a |
| DY2_2019 | Refreezing | 0.248 | 0.248 | +0.000 | +0.0 |
| DY2_2019 | Sublimation | 0.006 | 0.006 | +0.000 | +0.0 |
| DY2_2019 | SMB | 0.279 | 0.279 | +0.000 | +0.0 |
| KAN_L_2012 | Total melt | 4.297 | 4.297 | +0.000 | +0.0 |
| KAN_L_2012 | Surface melt | 2.905 | 2.905 | +0.000 | +0.0 |
| KAN_L_2012 | Internal melt | 1.391 | 1.391 | +0.000 | +0.0 |
| KAN_L_2012 | Runoff | 4.298 | 4.298 | +0.000 | +0.0 |
| KAN_L_2012 | Refreezing | 0.176 | 0.176 | +0.000 | +0.0 |
| KAN_L_2012 | Sublimation | 0.042 | 0.042 | +0.000 | +0.0 |
| KAN_L_2012 | SMB | -3.727 | -3.727 | +0.000 | +0.0 |
| KAN_L_2019 | Total melt | 4.609 | 4.609 | +0.000 | +0.0 |
| KAN_L_2019 | Surface melt | 2.423 | 2.423 | +0.000 | +0.0 |
| KAN_L_2019 | Internal melt | 2.186 | 2.186 | +0.000 | +0.0 |
| KAN_L_2019 | Runoff | 4.515 | 4.515 | +0.000 | +0.0 |
| KAN_L_2019 | Refreezing | 0.121 | 0.121 | +0.000 | +0.0 |
| KAN_L_2019 | Sublimation | -0.032 | -0.032 | +0.000 | +0.0 |
| KAN_L_2019 | SMB | -4.298 | -4.298 | +0.000 | +0.0 |


### Closure checks

Mass and energy closure of the subsurface column and agreement of the conductive flux between the surface energy budget and the subsurface (OK: within tolerance, FAIL: not, n/a: not written by this version).

| Test case | Check | Tolerance | main | fix/carra-single-station-files |
|---|---|---|---|---|
| DY2_2012 | Mass error, max per step | 1e-09 m w.e. | OK 3.7e-14 | OK 3.7e-14 |
| DY2_2012 | Energy error, mean of abs | 1e-06 W m-2 | OK 2.5e-10 | OK 2.5e-10 |
| DY2_2012 | Energy error, max per step | 1e-06 W m-2 | OK 5.5e-10 | OK 5.5e-10 |
| DY2_2012 | SEB vs subsurface conductive flux, max | 1e-06 W m-2 | OK 4.9e-13 | OK 4.9e-13 |
| DY2_2019 | Mass error, max per step | 1e-09 m w.e. | OK 2.8e-14 | OK 2.8e-14 |
| DY2_2019 | Energy error, mean of abs | 1e-06 W m-2 | OK 2.5e-10 | OK 2.5e-10 |
| DY2_2019 | Energy error, max per step | 1e-06 W m-2 | OK 6.2e-10 | OK 6.2e-10 |
| DY2_2019 | SEB vs subsurface conductive flux, max | 1e-06 W m-2 | OK 4.9e-13 | OK 4.9e-13 |
| KAN_L_2012 | Mass error, max per step | 1e-09 m w.e. | OK 3e-14 | OK 3e-14 |
| KAN_L_2012 | Energy error, mean of abs | 1e-06 W m-2 | OK 2.7e-10 | OK 2.7e-10 |
| KAN_L_2012 | Energy error, max per step | 1e-06 W m-2 | OK 4.6e-10 | OK 4.6e-10 |
| KAN_L_2012 | SEB vs subsurface conductive flux, max | 1e-06 W m-2 | OK 3.5e-12 | OK 3.5e-12 |
| KAN_L_2019 | Mass error, max per step | 1e-09 m w.e. | OK 2.9e-14 | OK 2.9e-14 |
| KAN_L_2019 | Energy error, mean of abs | 1e-06 W m-2 | OK 2.6e-10 | OK 2.6e-10 |
| KAN_L_2019 | Energy error, max per step | 1e-06 W m-2 | OK 4.7e-10 | OK 4.7e-10 |
| KAN_L_2019 | SEB vs subsurface conductive flux, max | 1e-06 W m-2 | OK 2.8e-12 | OK 2.8e-12 |

### DY2_2012

<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-single-station-files/docs/PR_results/2026-11-27_carra-single-station-files/DY2_2012_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-single-station-files/DY2_2012_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-single-station-files/docs/PR_results/2026-11-27_carra-single-station-files/DY2_2012_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-single-station-files/DY2_2012_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-single-station-files/docs/PR_results/2026-11-27_carra-single-station-files/DY2_2012_lwc_profiles.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-single-station-files/DY2_2012_lwc_profiles.png?raw=true" alt="">

### DY2_2019

<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-single-station-files/docs/PR_results/2026-11-27_carra-single-station-files/DY2_2019_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-single-station-files/DY2_2019_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-single-station-files/docs/PR_results/2026-11-27_carra-single-station-files/DY2_2019_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-single-station-files/DY2_2019_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-single-station-files/docs/PR_results/2026-11-27_carra-single-station-files/DY2_2019_lwc_profiles.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-single-station-files/DY2_2019_lwc_profiles.png?raw=true" alt="">

### KAN_L_2012

<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-single-station-files/docs/PR_results/2026-11-27_carra-single-station-files/KAN_L_2012_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-single-station-files/KAN_L_2012_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-single-station-files/docs/PR_results/2026-11-27_carra-single-station-files/KAN_L_2012_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-single-station-files/KAN_L_2012_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-single-station-files/docs/PR_results/2026-11-27_carra-single-station-files/KAN_L_2012_lwc_profiles.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-single-station-files/KAN_L_2012_lwc_profiles.png?raw=true" alt="">

### KAN_L_2019

<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-single-station-files/docs/PR_results/2026-11-27_carra-single-station-files/KAN_L_2019_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-single-station-files/KAN_L_2019_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-single-station-files/docs/PR_results/2026-11-27_carra-single-station-files/KAN_L_2019_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-single-station-files/KAN_L_2019_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-single-station-files/docs/PR_results/2026-11-27_carra-single-station-files/KAN_L_2019_lwc_profiles.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-single-station-files/KAN_L_2019_lwc_profiles.png?raw=true" alt="">


🤖 Generated with [Claude Code](https://claude.com/claude-code)
