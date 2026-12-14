## Changes

The reader (`load_CARRA_data`, `lib/io.py`) now aligns the accumulated CARRA variables with the model time step.

Rebased on current main (after #22 and #23); the test results below are from main at 50dd8c0 vs this branch.

**Production runs on `Data/CARRA/latest` (3-hourly) are not affected**: those files are already labelled at the end of the window, and the detection leaves them unchanged. Checked at DY2 for summer 2024: the CARRA `ssrd` correlates with the top-of-atmosphere radiation at 0.90 when read as the mean over (t - 3 h, t], 0.64 as the mean over (t, t + 3 h]. The model output `SRin` is in phase with the DY2 AWS once the AWS hourly values (labelled at the start of their hour) are compared over the same windows. The PR matters for the `test_data/` files, the earlier `CARRA_at_AWS` extraction and any hourly run.

### Time convention
A model time step k goes from `time[k-1]` to `time[k]`: it starts from the state at k-1 and uses the forcing at k. Instantaneous variables (temperature, humidity, wind, pressure, albedo) are therefore taken at `time[k]`. Accumulated variables (shortwave and longwave down/up, turbulent fluxes, precipitation) are means or amounts over a 3 h window, which should be the window (`time[k-1]`, `time[k]`].

The two CARRA extractions label that window differently:

| Files | Value at label t is the mean over |
|---|---|
| `Data/CARRA/latest` (new extraction) | (t - 3 h, t]: matches the model |
| `test_data/`, and the earlier `CARRA_at_AWS` files | (t, t + 3 h]: **3 h too early** |

Check: after shifting, `ssrd`, `strd` and `t2m` of `test_data/DY2_2019.nc` equal those of `Data/CARRA/latest/DY2.nc` exactly. Before, the radiation of the step ending at 15:00 was the mean over 15:00–18:00, so the radiation peak came 3 h before the temperature peak.

### Changes
- **Convention detection.** The convention is not written in the older files, so it is found from the data: `ssrd` is correlated with the top-of-atmosphere radiation averaged over (t - 3 h, t] and over (t, t + 3 h]. If the convention is unclear, a warning is printed. Start-labelled files have all accumulated variables (`ssrd, strd, ssru, stru, slhf, sshf, tp, tirf, titspf, sf, rf`) moved one step later, with a message. The first time step then has no fluxes and is dropped by the existing trimming.
- **Hourly runs** (`c.freq = 'h'`). Interpolating the 3 h means as if they were values at their labels moved the fluxes 1–1.5 h early. Now:
  - mean fluxes are placed at the centre of their window and interpolated to the centre of each hourly window;
  - precipitation amounts are spread evenly over the three hours of their window, instead of being interpolated and divided by 3, so the total is kept exactly;
  - instantaneous variables are interpolated linearly, as before.
- The hourly path no longer divides precipitation by 3 afterwards (the amounts are already per hour).
- `tools/test_runs/compare_runs.py`: the LWC figure compares the time steps the two runs have in common, because the head runs are one step shorter.

The 3-hourly runs on `Data/CARRA/latest` are not changed by this PR (those files are already end-labelled). Runs with the earlier CARRA files are, as shown below.

### Effect
With the radiation in phase with the temperature, melt at DY2 increases by 11 % (2012) and 26 % (2019). Most of it refreezes, so the SMB changes by less than 2 %. At KAN_L, melt and runoff increase by 1–2 %.

## Effect on the test runs

Totals over each test case in m w.e. (fix/carra-flux-timing vs main). Constant Tdeep = 263 K, no spin-up (initial profiles from input/initial state).

| Test case | Variable | main | fix/carra-flux-timing | Difference | Difference (%) |
|---|---|---|---|---|---|
| DY2_2012 | Total melt | 0.707 | 0.783 | +0.077 | +10.8 |
| DY2_2012 | Surface melt | 0.661 | 0.732 | +0.071 | +10.7 |
| DY2_2012 | Internal melt | 0.046 | 0.051 | +0.006 | +12.4 |
| DY2_2012 | Runoff | 0.023 | 0.030 | +0.007 | +29.1 |
| DY2_2012 | Refreezing | 0.710 | 0.776 | +0.066 | +9.3 |
| DY2_2012 | Sublimation | 0.001 | 0.007 | +0.006 | +460.8 |
| DY2_2012 | SMB | 0.565 | 0.564 | -0.001 | -0.2 |
| DY2_2019 | Total melt | 0.262 | 0.330 | +0.068 | +25.7 |
| DY2_2019 | Surface melt | 0.247 | 0.300 | +0.053 | +21.6 |
| DY2_2019 | Internal melt | 0.016 | 0.030 | +0.014 | +89.5 |
| DY2_2019 | Runoff | 0.000 | 0.000 | +0.000 | n/a |
| DY2_2019 | Refreezing | 0.248 | 0.318 | +0.070 | +28.3 |
| DY2_2019 | Sublimation | 0.006 | 0.010 | +0.004 | +58.6 |
| DY2_2019 | SMB | 0.279 | 0.283 | +0.004 | +1.3 |
| KAN_L_2012 | Total melt | 4.297 | 4.340 | +0.043 | +1.0 |
| KAN_L_2012 | Surface melt | 2.905 | 2.914 | +0.008 | +0.3 |
| KAN_L_2012 | Internal melt | 1.391 | 1.426 | +0.035 | +2.5 |
| KAN_L_2012 | Runoff | 4.298 | 4.337 | +0.039 | +0.9 |
| KAN_L_2012 | Refreezing | 0.176 | 0.170 | -0.007 | -3.9 |
| KAN_L_2012 | Sublimation | 0.042 | 0.042 | +0.001 | +1.9 |
| KAN_L_2012 | SMB | -3.727 | -3.766 | -0.038 | -1.0 |
| KAN_L_2019 | Total melt | 4.609 | 4.692 | +0.082 | +1.8 |
| KAN_L_2019 | Surface melt | 2.423 | 2.502 | +0.079 | +3.3 |
| KAN_L_2019 | Internal melt | 2.186 | 2.190 | +0.003 | +0.2 |
| KAN_L_2019 | Runoff | 4.515 | 4.585 | +0.070 | +1.6 |
| KAN_L_2019 | Refreezing | 0.121 | 0.124 | +0.003 | +2.6 |
| KAN_L_2019 | Sublimation | -0.032 | -0.029 | +0.002 | +7.7 |
| KAN_L_2019 | SMB | -4.298 | -4.366 | -0.068 | -1.6 |


### Closure checks

Mass and energy closure of the subsurface column and agreement of the conductive flux between the surface energy budget and the subsurface (OK: within tolerance, FAIL: not, n/a: not written by this version).

| Test case | Check | Tolerance | main | fix/carra-flux-timing |
|---|---|---|---|---|
| DY2_2012 | Mass error, max per step | 1e-09 m w.e. | OK 3.7e-14 | OK 4.1e-14 |
| DY2_2012 | Energy error, mean of abs | 1e-06 W m-2 | OK 2.5e-10 | OK 2.6e-10 |
| DY2_2012 | Energy error, max per step | 1e-06 W m-2 | OK 5.5e-10 | OK 5.7e-10 |
| DY2_2012 | SEB vs subsurface conductive flux, max | 1e-06 W m-2 | OK 4.9e-13 | OK 5.3e-13 |
| DY2_2019 | Mass error, max per step | 1e-09 m w.e. | OK 2.8e-14 | OK 2.5e-14 |
| DY2_2019 | Energy error, mean of abs | 1e-06 W m-2 | OK 2.5e-10 | OK 2.5e-10 |
| DY2_2019 | Energy error, max per step | 1e-06 W m-2 | OK 6.2e-10 | OK 5.7e-10 |
| DY2_2019 | SEB vs subsurface conductive flux, max | 1e-06 W m-2 | OK 4.9e-13 | OK 5.1e-13 |
| KAN_L_2012 | Mass error, max per step | 1e-09 m w.e. | OK 3e-14 | OK 2.7e-14 |
| KAN_L_2012 | Energy error, mean of abs | 1e-06 W m-2 | OK 2.7e-10 | OK 2.6e-10 |
| KAN_L_2012 | Energy error, max per step | 1e-06 W m-2 | OK 4.6e-10 | OK 5.3e-10 |
| KAN_L_2012 | SEB vs subsurface conductive flux, max | 1e-06 W m-2 | OK 3.5e-12 | OK 3.5e-12 |
| KAN_L_2019 | Mass error, max per step | 1e-09 m w.e. | OK 2.9e-14 | OK 3.1e-14 |
| KAN_L_2019 | Energy error, mean of abs | 1e-06 W m-2 | OK 2.6e-10 | OK 2.6e-10 |
| KAN_L_2019 | Energy error, max per step | 1e-06 W m-2 | OK 4.7e-10 | OK 5.2e-10 |
| KAN_L_2019 | SEB vs subsurface conductive flux, max | 1e-06 W m-2 | OK 2.8e-12 | OK 2.9e-12 |

### DY2_2012

<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-flux-timing/docs/PR_results/2026-11-27_carra-flux-timing/DY2_2012_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-flux-timing/DY2_2012_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-flux-timing/docs/PR_results/2026-11-27_carra-flux-timing/DY2_2012_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-flux-timing/DY2_2012_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-flux-timing/docs/PR_results/2026-11-27_carra-flux-timing/DY2_2012_lwc_profiles.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-flux-timing/DY2_2012_lwc_profiles.png?raw=true" alt="">

### DY2_2019

<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-flux-timing/docs/PR_results/2026-11-27_carra-flux-timing/DY2_2019_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-flux-timing/DY2_2019_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-flux-timing/docs/PR_results/2026-11-27_carra-flux-timing/DY2_2019_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-flux-timing/DY2_2019_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-flux-timing/docs/PR_results/2026-11-27_carra-flux-timing/DY2_2019_lwc_profiles.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-flux-timing/DY2_2019_lwc_profiles.png?raw=true" alt="">

### KAN_L_2012

<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-flux-timing/docs/PR_results/2026-11-27_carra-flux-timing/KAN_L_2012_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-flux-timing/KAN_L_2012_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-flux-timing/docs/PR_results/2026-11-27_carra-flux-timing/KAN_L_2012_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-flux-timing/KAN_L_2012_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-flux-timing/docs/PR_results/2026-11-27_carra-flux-timing/KAN_L_2012_lwc_profiles.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-flux-timing/KAN_L_2012_lwc_profiles.png?raw=true" alt="">

### KAN_L_2019

<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-flux-timing/docs/PR_results/2026-11-27_carra-flux-timing/KAN_L_2019_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-flux-timing/KAN_L_2019_cumulative_melt_smb.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-flux-timing/docs/PR_results/2026-11-27_carra-flux-timing/KAN_L_2019_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-flux-timing/KAN_L_2019_cumulative_runoff_refreezing.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/fix/carra-flux-timing/docs/PR_results/2026-11-27_carra-flux-timing/KAN_L_2019_lwc_profiles.png?raw=true" alt="">
<img src="https://github.com/GEUS-Glaciology-and-Climate/GEUS-SEB-firn-model/blob/main/docs/PR_results/2026-11-27_carra-flux-timing/KAN_L_2019_lwc_profiles.png?raw=true" alt="">

🤖 Generated with [Claude Code](https://claude.com/claude-code)
