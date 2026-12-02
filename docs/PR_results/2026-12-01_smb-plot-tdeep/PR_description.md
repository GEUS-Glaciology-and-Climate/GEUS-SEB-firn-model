## Changes

### 1. SMB figure did not add up (`plot_smb_components`, `lib/plot.py`)
The SMB is `snowfall + rainfall - runoff + sublimation_mweq`, with `sublimation_mweq > 0` for deposition. The figure subtracted `sublimation_mweq` instead. Wherever there is net deposition, the stacked components were therefore 2 × deposition below the SMB line. At CP1, for example, the stack ended at 20.0 m w.e. and the SMB at 21.6 m w.e. over 1990–2026.

The components are now stacked with the same signs as `smb_mweq`:
- snowfall and rainfall are stacked from 0;
- sublimation is a band on top, going up for deposition and down for sublimation;
- runoff is shown below 0.

The top of the stack minus the runoff is the SMB line.

### 2. Deep temperature taken from the test file (`tools/test_runs/run_test_cases.py`, `main_SEB_firn.py`)
`run_test_cases.py` writes a constant 2 × 2 `T10m` field (263 K) to `input/T10m_prediction.nc` of the folder it runs in. Through `compare_branches.py` that is a temporary copy. Run directly in the repository, it overwrote the real dataset, and every later run used `Tdeep = 263 K` at all sites.
- `run_test_cases.py` now sets an existing `input/T10m_prediction.nc` aside during the test runs and puts it back afterwards, even if a run fails. Tested by running it in the repository with a placeholder file, which was restored.
- `main_SEB_firn.py` prints a warning when `input/T10m_prediction.nc` has a 2 × 2 grid (the test file). It also prints one when there is no T10m at the site and `Tdeep` falls back to 273.15 K.

### 3. AWS observations for Summit and THU_U2
`name_alias` now maps `Summit` → `SUM` and `THU_U2` → `THU_U`. These are the file names in `thredds-data/level_3_sites/csv/hour/`, so the evaluation figures are now made for these stations as well.

### 4. Option to bias-correct the CARRA downward longwave radiation (`lib/io.py`, `input/constants/const_sim.csv`)
The commented-out line `LongwaveRadiationDownWm2 + 18  # bias adjustment` in `load_CARRA_data` is replaced by a constant, `carra_lrin_bias_correction` (W m⁻², in `const_sim.csv`), which is added to CARRA's downward longwave.

**The default is 0, so nothing changes in this PR.** Switching the correction on is left to a separate PR. That PR will hold its evidence: CARRA's longwave down is 13–21 W m⁻² below the PROMICE/GC-Net AWS at seven stations, and without a correction the model gives net deposition where the AWS measure net sublimation.

### 5. Metadata of the output NetCDF files (`lib/io.py`, `input/constants/output_variables_info.csv`)
**Global attributes.** All output files (`<station>_surface.nc` and the 2D files) now share one set of global attributes, made by `global_attributes()`.
- *Model version.* `model_git_commit` holds the full commit hash, so each output can be traced back to the code that produced it. With it come:
  - `model_git_branch` and `model_git_describe` (for example `d6b4cda-dirty`);
  - `model_git_uncommitted_changes`, the tracked files changed since that commit ("none" for a clean checkout), so the commit alone may not reproduce the output;
  - `model_code_url`, a link to the code at that commit.

  If git is not available (for example in a copy of the code without `.git`), `model_git_commit` is "unknown".
- *Description (ACDD-1.3).* `summary`, `institution`, `source`, `references`, `Conventions`, `date_created` (UTC date and time), `history` and the `geospatial_lat/lon` limits.
- *Run settings.* Written when they are defined:
  - forcing driver and file;
  - time step and number of layers;
  - `Tdeep_K`, `surface_slope`, `sw_penetration`, `carra_lrin_bias_correction_W_m2`;
  - spin-up and initial state.

  `contact`, `production_date`, `run_name`, `station`, `latitude`, `longitude` and `altitude` are kept as before.

**Variable attributes.** `output_variables_info.csv` is now the only source for the variable attributes of both file types. It gains `standard_name` (CF) and `comment` columns:
- the sign conventions are written out: `SHF` and `LHF` are positive towards the surface, and `sublimation_mweq` is positive for deposition;
- units are in CF form (`W m-2`, `m s-1`). Wrong ones are corrected: `q_2m` was labelled `g m^-3` but is in `kg kg-1`.

`time` is described as the end of the time step, `depth` as the depth of the layer bottom (positive down), and `level` as the layer index.

Nothing reads these attributes in the code. Sections 1, 3, 4 and 5 do not change the model outputs, and section 2 only adds warnings: the test outputs are identical (below).

## Effect on the test runs

Totals over each test case in m w.e. (fix/smb-plot-tdeep vs main). Constant Tdeep = 263 K, no spin-up (initial profiles from input/initial state).

**All compared variables are identical.**

| Test case | Variable | main | fix/smb-plot-tdeep | Difference | Difference (%) |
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

| Test case | Check | Tolerance | main | fix/smb-plot-tdeep |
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

<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/smb-plot-tdeep/docs/PR_results/2026-12-01_smb-plot-tdeep/DY2_2012_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-12-01_smb-plot-tdeep/DY2_2012_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/smb-plot-tdeep/docs/PR_results/2026-12-01_smb-plot-tdeep/DY2_2012_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-12-01_smb-plot-tdeep/DY2_2012_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/smb-plot-tdeep/docs/PR_results/2026-12-01_smb-plot-tdeep/DY2_2012_lwc_profiles.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-12-01_smb-plot-tdeep/DY2_2012_lwc_profiles.png?raw=true" alt="">

### DY2_2019

<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/smb-plot-tdeep/docs/PR_results/2026-12-01_smb-plot-tdeep/DY2_2019_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-12-01_smb-plot-tdeep/DY2_2019_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/smb-plot-tdeep/docs/PR_results/2026-12-01_smb-plot-tdeep/DY2_2019_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-12-01_smb-plot-tdeep/DY2_2019_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/smb-plot-tdeep/docs/PR_results/2026-12-01_smb-plot-tdeep/DY2_2019_lwc_profiles.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-12-01_smb-plot-tdeep/DY2_2019_lwc_profiles.png?raw=true" alt="">

### KAN_L_2012

<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/smb-plot-tdeep/docs/PR_results/2026-12-01_smb-plot-tdeep/KAN_L_2012_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-12-01_smb-plot-tdeep/KAN_L_2012_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/smb-plot-tdeep/docs/PR_results/2026-12-01_smb-plot-tdeep/KAN_L_2012_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-12-01_smb-plot-tdeep/KAN_L_2012_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/smb-plot-tdeep/docs/PR_results/2026-12-01_smb-plot-tdeep/KAN_L_2012_lwc_profiles.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-12-01_smb-plot-tdeep/KAN_L_2012_lwc_profiles.png?raw=true" alt="">

### KAN_L_2019

<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/smb-plot-tdeep/docs/PR_results/2026-12-01_smb-plot-tdeep/KAN_L_2019_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-12-01_smb-plot-tdeep/KAN_L_2019_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/smb-plot-tdeep/docs/PR_results/2026-12-01_smb-plot-tdeep/KAN_L_2019_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-12-01_smb-plot-tdeep/KAN_L_2019_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/smb-plot-tdeep/docs/PR_results/2026-12-01_smb-plot-tdeep/KAN_L_2019_lwc_profiles.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-12-01_smb-plot-tdeep/KAN_L_2019_lwc_profiles.png?raw=true" alt="">

🤖 Generated with [Claude Code](https://claude.com/claude-code)
