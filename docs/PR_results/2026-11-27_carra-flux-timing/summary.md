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
