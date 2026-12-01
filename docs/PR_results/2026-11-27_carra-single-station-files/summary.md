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
