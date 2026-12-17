gsi_source: /scratch3/NCEPDEV/da/Xin.C.Jin/git/osw_gsi/src/gsi
example netcdf files: /scratch4/NAGAPE/gpu-ai4wp/Xin.C.Jin/my_data/example_data/20250616
converter code: /scratch3/NCEPDEV/da/Xin.C.Jin/git/my_scripts/ai_rtma/read_rtma_diag_src
urma analysis files are downloaded from hpss and convert to netcdf by script: /scratch3/NCEPDEV/da/Xin.C.Jin/git/my_projects/ai_rtma/anal_retrieve_from_hpss_prod_ursa.sh
rtms/urma source: /scratch3/NCEPDEV/da/Xin.C.Jin/git/EMC_rtma


task: 
1. details of the variables in the diag files
2. the relationship with its sources for the major variables, e.g., t, q, u, v, ps, etc
3. details of the variables in the urma anal files
4. any relationship between input and anal if available 

# Variables in the URMA diag and analysis files

Based on one example cycle, 2025-06-16 23Z, URMA 2.5 km CONUS. "Checked" means tested numerically on that cycle; other cycles were not tested, except in 5.1.

Code references: GSI = `osw_gsi/src/gsi`; converter = `read_rtma_diag_src/read_diag_conv_rtma.f90`; production = `EMC_rtma/` (`urma.v2.10.8` scripts and post, `rtma.v2.10.11` GSI source).

## Main points

1. The three diag files hold the **same 1,885,747 rows in the same order**. Only the use flags, O-F and errors differ, so they can be joined by row index.
2. `O - (O-F)` from the `ges` and `anl` diags reproduces the `2dvarges` and `2dvaranl` grids almost to rounding, for every variable **except u/v in the analysis**.
3. The published analysis `UGRD`/`VGRD` are not GSI's u/v. The post keeps GSI's direction and rescales the vector to the separately analysed wind speed (`wst`). Differences from `diag_conv_anl` are about 0.5 m/s rms.
4. Units differ: diag `ps` is hPa and `q` is g/kg; the grids use Pa and kg/kg.
5. Diag winds are **earth-relative**. Grid `UGRD`/`VGRD` are **grid-relative**. Grid `WDIR` is earth-relative.
6. Held-out (cross-validation) obs have `floor(Prep_Use_Flag) == 3`. They are independent in `diag_conv_ges` and `diag_conv_03`, but **not** in `diag_conv_anl` or `2dvaranl`.
7. The backgrounds for the hours before the analysis are **previous URMA analyses**. O-B for obs before the analysis hour is therefore too good, including for held-out obs (see 5.1).
8. ORCA's station loss currently mixes earth-relative wind obs with grid-relative model winds (see 6.3).

## 1. Diag files

### 1.1 The three files

GSI runs three outer loops (`miter=3`, 50/50/25 iterations) and writes a diag at the start of each, plus one at the end.

| File | H(x) is computed from | O-F means |
|---|---|---|
| `diag_conv_ges` | background (first guess) | O-B |
| `diag_conv_03` | state after loop 2, before held-out obs enter | O-A of the cross-validation analysis |
| `diag_conv_anl` | final GSI analysis | O-A |

A `diag_conv_02` also exists in production but is not in the example folder.

### 1.2 Fields

One row is one observation of one variable. `rdiagbuf(n)` is the slot in the GSI binary record.

| NetCDF field | GSI source | Meaning |
|---|---|---|
| `Variable` | record header | Variable code, see 1.3 |
| `Station_ID`, `Provider_Name`, `Subprovider_Name` | `cdiagbuf`, `cprvstg`, `csprvstg` | Blank provider becomes `EMPTY`. GOES sky cover is set to `GOESSKY` |
| `Observation_Type` | 1 | Prepbufr report type, see 1.4 |
| `Latitude`, `Longitude` | 3, 4 | Degrees; longitude is 0-360 |
| `Pressure` | 6 | hPa. For `ps` it equals `Observation`. -999 for `vis`, `cei`, `tca` |
| `Height` | 7 | Observation height, m above sea level. For wind it includes the sensor height. Can be -999, 9999 or 1e9 (`tca`) when unknown |
| `Time` | 8 | Hours relative to the analysis time, within +/-0.5 (12 scatterometer winds, type 290, go to -2.7) |
| `Prep_Use_Flag` | 11 | Usage code, see 1.5 |
| `Analysis_Use_Flag` | 12 | 1 = assimilated in that loop, -1 = not |
| `Observation_Error` | 1 / slot 16 | Final error std. dev. in the units of the variable. **0 = rejected by QC.** Very large values (about 1e9, seen in `ps`) also mean no weight |
| `Observation` | 17 | Observed value. u component for `uv` |
| `Obs_Minus_Forecast_adjusted` | 18 | O-F used by GSI. u component for `uv` |
| `V_Observation`, `V_Obs_Minus_Forecast_adjusted` | 20, 21 | v component, `uv` only; otherwise -9.99e9 |
| `Wind_Factor` | 23 (`uv`), 20 (`wst`, `gst`) | Factor reducing the 10 m model wind to sensor height; otherwise -9.99e9 |
| `Dominant_Sfc_Type` | 21; 22 (`q`); 26 (`uv`); 20 (`hwv`) | 0 water, 1 land, 2 ice. +3 if the four surrounding grid points differ, so 3 = coastal, dominant point water; 4 = coastal, dominant point land (see 1.6) |
| `date_time` (global) | file header | Analysis time, yyyymmddhh |

Missing observations are 1e9 in `Observation` and in O-F. They dominate some variables: 95% of `vis` rows and 68% of `gst` rows.

The converter also writes these fields since 2026-12-14. Files converted before that have only the fields above. Values that do not apply are -9.99e9.

| NetCDF name | Slot | Meaning |
|---|---|---|
| `Observation_Subtype` | 2 | Prepbufr subtype; 0 except for some winds (5) |
| `Station_Elevation` | 5 | m; 9999 and larger set to missing |
| `Model_Elevation` | last | Model terrain at the station (m). For `hwv` it goes down to about -5100, so it looks like water depth there |
| `Prep_QC_Mark` | 9 | Prepbufr quality mark; always 0 for `vis`, `cei`, `hwv` |
| `Setup_QC_Mark` | 10 (`t`) | 1 = sensible, 0 = virtual temperature. Always 1 in URMA |
| `Nonlinear_QC_Var_Jb` | 10 (`ps`, `q`, `uv`); 13 (`t`) | Nonlinear QC parameter |
| `Nonlinear_QC_Rel_Wgt` | 13 | Nonlinear QC relative weight. In the `t` binary it is packed as `var_jb*1e6 + weight`, which limits its precision to 0.03-0.06 |
| `Errinv_Input`, `Errinv_Adjust` | 14, 15 | Inverse error from prepbufr, and after `read_prepbufr`. `q`: per g/kg |
| `Obs_Minus_Forecast_unadjusted` | 19 | `ps`: O-F before the station height adjustment. `vis`, `cei`: O-F in transformed space. Others: same as the adjusted value |
| `V_Obs_Minus_Forecast_unadjusted` | 22 (`uv`) | v component |
| `Forecast_Saturation_Spec_Hum` | 20 (`q`) | Background saturation specific humidity, g/kg |

### 1.3 Variables

Counts are for `diag_conv_anl`. RMS is over the obs used in the final analysis; "03" is not listed because most used obs are not held out (see 4.4).

| Code | Quantity | Units | Rows | Used | O-B rms | O-A rms | Median error | GSI routine |
|---|---|---|---:|---:|---:|---:|---:|---|
| `t` | 2 m temperature (sensible) | K | 288,594 | 40,128 | 1.571 | 1.139 | 0.78 | `setupt` |
| `q` | 2 m specific humidity | g/kg | 262,888 | 34,828 | 1.73 | 1.185 | 1.79 | `setupq` |
| `ps` | station pressure | hPa | 179,250 | 17,796 | 1.311 | 1.025 | 0.58 | `setupps` |
| `uv` | wind components (rms is for u) | m/s | 279,171 | 12,445 | 2.191 | 1.73 | 2.04 | `setupw` |
| `wst` | wind speed | m/s | 279,171 | 12,438 | 1.951 | 1.265 | 2.04 | `setupwspd10m` |
| `gst` | wind gust | m/s | 229,181 | 7,818 | 2.659 | 1.899 | 5.01 | `setupgust` |
| `vis` | visibility, capped at 16000 | m | 316,312 | 2,477 | 2457 | 1536 | 4000* | `setupvis` |
| `cei` | cloud ceiling, capped at 16000 | m | 5,451 | 2,135 | 5750 | 4176 | 4000* | `setupcldch` |
| `tca` | total cloud amount | % | 45,230 | 35,980 | 35.39 | 19.97 | 25 | `setuptcamt` |
| `hwv` | significant wave height | m | 499 | 338 | 0.266 | 0.191 | 0.3 | `setuphowv` |

\* 4000 m is a constant hardcoded for output. GSI assimilates `vis` and `cei` in a transformed space with errors of 2.61 and 2.3716.

`wst` has the same rows in the same order as `uv`, and `wst = sqrt(u^2 + v^2)` exactly. They are two views of the same reports, assimilated separately.

Daily min/max temperature (`mit`, `mxt`) is assimilated only at certain hours and is absent here.

### 1.4 Report types

Mass variables (`t`, `q`, `ps`, `vis`, ...) use 1xx; `uv` and `wst` use 2xx for the same platforms. `gst` contains both, but only the 1xx rows are used.

| Type | Source |
|---|---|
| 180 / 280 | Ship, buoy, C-MAN, with pressure |
| 181 / 281 | Land synoptic, with pressure |
| 183 / 284 | Synoptic or METAR, without pressure |
| 187 / 287 | METAR |
| 188 / 288 | Mesonet |
| 192-195 / 292-295 | As synoptic (192), METAR (193), marine (194) and mesonet (195), with station pressure missing |
| 290 | Scatterometer wind |
| 154 | GOES sky cover (`tca` only) |
| 547 | Satellite altimeter wave height (`hwv` only) |

The descriptions for 183/284 and 192-195 follow general prepbufr usage; they were not looked up in the fix files.

Mesonets (188 + 195) supply 91% of the used `t`. GOES supplies 94% of the used `tca`.

### 1.5 `Prep_Use_Flag`

| Value | Meaning | Set in |
|---|---|---|
| 0 | Eligible | `read_prepbufr.f90` |
| 3 | Held out for cross-validation (with any duplicates at the same site) | `support_2dvar.f90` |
| 100 | Type is monitored only | `read_prepbufr.f90` |
| 101, 102 | Bad prepbufr quality mark | `read_prepbufr.f90` |
| 103 | Value missing | `read_prepbufr.f90` |
| 5000, 5100 | On the reject list; 5100 = day- or night-specific list | `sfcobsqc.f90` |
| 6000 | Mesonet wind or visibility not on an accept list | `sfcobsqc.f90` |
| 6100, 6200 | Wind on the reject list; on / not on an accept list | `sfcobsqc.f90` |
| + 0.25 | `t`, `q` in valley terrain: the gross-error limit is relaxed | `valley_adjustment` |
| + 0.50 | `t` passed the buddy check: the gross-error limit is relaxed | `setupt.f90` |

The fractions are not rejections. Use `floor(Prep_Use_Flag)` to classify.

**Why an eligible ob can be unused.** Only 14% of `t` rows with flag 0-0.75 are assimilated. Most of the rest are repeat reports: with `l_closeobs=.true.`, GSI keeps only the report closest to the analysis time at each location. Checked: 38,112 of 38,254 eligible `t` sites have a used report, on average 1.02 per site. Others fail the gross-error check (`Observation_Error = 0`).

### 1.6 Coastal stations

`Dominant_Sfc_Type >= 3` marks a coastal station. GSI compares the four grid points around the station; if they are not all the same surface type, it adds 3 to the type of the dominant point (`deter_sfc_mod.f90`, `deter_sfc2`).

| Value | Meaning | Used `t` obs, example cycle |
|---|---|---:|
| 0 | All water | 571 |
| 1 | All land | 37,469 |
| 2 | All ice | 0 |
| **3** | **Coastal, dominant point is water** | 764 |
| **4** | **Coastal, dominant point is land** | 1,324 |
| 5 | Mixed, dominant point is ice | 0 |

Coastal share of used obs: 5.2% for `t`, 4.4% for `q`, 7.7% for `ps`, 6.2% for `wst`, 7.6% for `gst`.

```python
coastal = ds["Dominant_Sfc_Type"] >= 3
```

- **Very local.** Only stations in a 2.5 km grid cell with both surface types are marked. A station 5 km inland counts as plain land. A wider coastal zone needs a distance to the coast, computed from a land/water mask.
- **Describes the grid, not the station.** Value 3 can be a station on land. Of the 764 used `t` obs with value 3, 616 are mesonet reports, which are probably on land.
- **No special treatment found in URMA.** The two GSI coastline options are off in production: `lshoreline=.false.`, and `i_coastline` is left at its default of 0.
- **Fit to the final analysis** (`t` O-A rms, this cycle only): 1.14 K for value 1, 1.14 K for value 3, 1.21 K for value 4.

## 2. How each O-F is computed

General form: `O-F = observation - H(x)`. H is bilinear in space and linear in time between hourly backgrounds (FGAT), so obs away from the analysis time differ slightly from the analysis-time grid. The earlier backgrounds are previous URMA analyses, not forecasts (see 5.1).

| Variable | H(x) |
|---|---|
| `t` | 2 m sensible temperature, bilinear. No height correction. If a report holds virtual temperature, GSI reads the earlier sensible value from the prepbufr event stack |
| `q` | 2 m specific humidity, bilinear. Prepbufr mg/kg is converted to kg/kg by GSI, then to g/kg by the converter. Error = relative error x background saturation q |
| `ps` | Background surface pressure moved hydrostatically from model terrain to station height: `p * exp(-g*(z_stn - z_model)/(Rd*T))`. T averages the model value with the station temperature when available |
| `uv` | Bilinear u and v x `Wind_Factor`, then rotated to earth-relative for output |
| `wst` | Background wind speed, bilinear, x `Wind_Factor` |
| `gst` | Background gust, bilinear, x `Wind_Factor` |
| `vis`, `cei` | Bilinear in transformed space `g = (x^p - 1)/p`, with p = 0.2 (`vis`) and 0.1 (`cei`), then converted back to m |
| `tca`, `hwv` | Bilinear |

`Wind_Factor` is 1 for sensors at 10 m or higher. Mesonet sensors lower than that use similarity theory. It is below 1 for 38% of used `uv`.

## 3. Analysis files

Each file is converted from GRIB2 by `wgrib2 -netcdf` (`g2n_check.sh`), so the names and units are GRIB2's.

| File | Content |
|---|---|
| `2dvarges` | First guess, built from downscaled HRRR, RAP and NAM forecasts (RRFS replaced NAM on 2025-10-02); waves from GFS-Wave and the Great Lakes wave model |
| `2dvaranl` | Analysis |
| `2dvarerr` | Estimated analysis error |

**Grid:** 2345 x 1597, 2539.703 m spacing, Lambert conformal, tangent at 25N, central longitude 265E, sphere radius 6371.2 km. Checked: these parameters reproduce the file's lat/lon to numerical precision. The NetCDF does not store the projection parameters, so keep them with the code.

Ranges are from `2dvaranl`. The last column is the rms of analysis minus first guess.

| NetCDF name | Quantity | Units | Range | Increment rms |
|---|---|---|---|---:|
| `TMP_2maboveground` | Temperature | K | 266.3 - 323.8 | 0.729 |
| `DPT_2maboveground` | Dew point | K | 243.5 - 301.0 | 1.195 |
| `SPFH_2maboveground` | Specific humidity | kg/kg | 0.0003 - 0.0239 | 0.00071 |
| `PRES_surface` | Surface pressure | Pa | 61599 - 102516 | 41.5 |
| `UGRD_10maboveground` | u, grid-relative | m/s | -16.6 - 18.1 | 0.828 |
| `VGRD_10maboveground` | v, grid-relative | m/s | -17.1 - 16.4 | 0.831 |
| `WIND_10maboveground` | Wind speed | m/s | 0 - 19.6 | 0.855 |
| `WDIR_10maboveground` | Direction wind blows from, earth-relative | deg | 0 - 360 | - |
| `GUST_10maboveground` | Gust | m/s | 0 - 35.8 | 1.219 |
| `VIS_surface` | Visibility | m | 1 - 16000 | 1007 |
| `CEIL_cloudceiling` | Cloud ceiling; 16000 = cap | m | 1 - 16000 | 4382 |
| `TCDC_entireatmosphere_...` | Total cloud cover | % | 0 - 100 | 26.8 |
| `HTSGW_surface` | Significant wave height; masked over land (64% of points) | m | 0 - 3.0 | 0.043 |
| `HGT_surface` | Model terrain, not analysed | m | -81 - 4226 | 0 |

Relations between fields (checked):
- `WIND = sqrt(UGRD^2 + VGRD^2)` to about 0.01 m/s.
- `DPT` follows from `SPFH` and `PRES`. Differences are 0.02 K rms, with isolated outliers up to 12 K. It is never above `TMP`.
- `GUST >= WIND` everywhere. The post raises the analysed gust to the wind speed where needed; the two are equal at 3.9% of points.

**Definition of `UGRD` and `VGRD`** (from the post code; the line numbers below are the same in URMA v2.10.8 and RTMA v2.10.11):

- **Quantity:** U- and V-component of wind, m/s, 10 m above ground. GRIB2 discipline 0, category 2, number 2 (`UGRD`) and 3 (`VGRD`); `cnv_to_grib2_mpi.f90` lines 2281 and 2432.
- **Direction:** along the grid's x and y axes, not true east and north. The GRIB2 component flag is set to grid-relative (`ifield3(12) = 8`, line 2240).
- **`WDIR` is earth-relative:** the post rotates u and v to true east and north before computing it (`wspdwdir`, line 1518).
- **Length:** rescaled to the wind speed field (`WIND`), see 4.3 and 4.5.

In `2dvarerr`, each field is the error of the matching field, in the same units. Exception: **`HGT_surface` is not an error**. It is the modified terrain used for background-error covariances, with water points lowered by 200 m (5.2; read from `bckg_z.dat` in the post).

## 4. Relation between observations and analysis

### 4.1 Which diag variable matches which grid

| Diag | Grid | Conversion (grid to diag) |
|---|---|---|
| `t` | `TMP` | none |
| `q` | `SPFH` | x 1000 |
| `ps` | `PRES` | / 100, then adjust to station height |
| `uv` | `UGRD`, `VGRD` | rotate to earth-relative, x `Wind_Factor`; background only: the published analysis u, v are rescaled after GSI, see 4.3 |
| `wst` | `WIND` | x `Wind_Factor` |
| `gst` | `GUST` | x `Wind_Factor` |
| `vis`, `cei`, `tca`, `hwv` | `VIS`, `CEIL`, `TCDC`, `HTSGW` | none (`vis`, `cei`: interpolate in g space) |

`DPT` and `WDIR` have no diag record of their own.

Rotation from grid to earth:

```
a   = sin(25 deg) * (lon - 265)          # degrees; convert to radians for cos/sin
u_e =  cos(a) * u_g + sin(a) * v_g
v_e = -sin(a) * u_g + cos(a) * v_g
```

Skipping it costs about 0.4-0.6 m/s rms in u and v.

### 4.2 Numerical check

`H(x) = Observation - Obs_Minus_Forecast_adjusted` compared with the grid interpolated to the station, for used obs within 0.02 h of the analysis time:

| Variable | n | `ges` rms difference | `anl` rms difference |
|---|---:|---:|---:|
| `t` (K) | 25,193 | 0.007 | 0.007 |
| `q` (g/kg) | 22,204 | 0.006 | 0.006 |
| `ps` (hPa), height-adjusted | 12,327 | 0.023 | 0.019 |
| `ps` (hPa), no adjustment | 12,327 | 7.5 | 7.5 |
| `u` / `v` (m/s) | 6,702 | 0.006 / 0.008 | **0.54 / 0.46** |
| `wst` (m/s) | 6,696 | 0.006 | 0.005 |
| `gst` (m/s) | 5,343 | 0.008 | 0.082 (gust raised by the post) |
| `vis` (m) | 394 | 25 | 24 |
| `cei` (m) | 186 | 31 | 92 |
| `tca` (%) | 33,990 | 0.022 | 0.019 |
| `hwv` (m) | 40 | 0.0005 | 0.002 |

With obs at all times included, the time interpolation raises the `t` difference to 0.13 K.

The increment is constant in time, so this holds for obs at any time:

```
(O-F)_ges - (O-F)_anl  =  Wind_Factor * interp(2dvaranl - 2dvarges)
```

(no factor for non-wind variables). Checked with correlation >= 0.999 and slope 0.985-1.002 for all scalar variables except `cei` (0.976, slope 0.956), where the transform is strongly nonlinear.

It gives a way to score any other gridded field with GSI's own operator:

```
H(field) = [O - (O-F)_ges] + Wind_Factor * interp(field - 2dvarges)
```

### 4.3 Why u/v do not match in the analysis

The URMA post sets `usectrwspd10m=.true.`. In `cnv_to_grib2_mpi.f90` (about line 912) the GSI u/v vector is rescaled so that its length equals the analysed wind speed.

Checked: speeds differ by 0.78 m/s rms, while directions agree (median 0.03 degrees). After applying the same rescaling to the diag values, they match the grid to 0.02 m/s rms.

So do not use `uv` O-F from `diag_conv_anl` (or `diag_conv_03`) as the fit of the published `UGRD`/`VGRD`. Interpolate and rotate the grid instead. `2dvarges` u/v is not affected.

### 4.4 Held-out observations

Each cycle, GSI withholds one spatially spread group of stations: 1 of 5 groups for `t`, `q`, `ps`; 1 of 8 for wind, gust, visibility and ceiling. Held-out obs are ignored in loops 1-2 and enter in loop 3.

O-F rms on this cycle, for obs used in the final analysis:

| Variable | Group | n | `ges` | `03` | `anl` |
|---|---|---:|---:|---:|---:|
| `t` (K) | normal | 38,777 | 1.567 | 1.136 | 1.137 |
| | held out | 1,351 | 1.676 | **1.435** | 1.197 |
| `q` (g/kg) | normal | 33,549 | 1.732 | 1.185 | 1.187 |
| | held out | 1,279 | 1.691 | **1.394** | 1.138 |
| `ps` (hPa) | normal | 16,814 | 1.319 | 1.031 | 1.034 |
| | held out | 982 | 1.172 | **1.040** | 0.858 |
| `wst` (m/s) | normal | 11,522 | 1.959 | 1.264 | 1.272 |
| | held out | 916 | 1.854 | **1.658** | 1.178 |
| `gst` (m/s) | normal | 7,232 | 2.666 | 1.898 | 1.907 |
| | held out | 586 | 2.570 | **2.247** | 1.796 |

Bold values are the independent measure of URMA quality. The held-out fit drops again from `03` to `anl` because loop 3 assimilates those obs. Nearly every held-out site then contributes its nearest-in-time report (`t`: 1,340 of 1,346 sites), so the final analysis is not independent of held-out **stations**, even though most held-out **rows** have `Analysis_Use_Flag = -1`.

For machine learning with `2dvaranl` as the target, held-out stations have therefore influenced the target.

### 4.5 Summary: `ps` and `uv`, from grid to diag

The model value at a station is `Observation - Obs_Minus_Forecast_adjusted`. Observations are never rotated, multiplied by the wind factor or rescaled; these steps act on the model value only.

**`ps`**

```
ps_station (hPa) = PRES / 100 * exp(-g * (z_stn - z_model) / (Rd * T))
```

- `z_stn` is the diag's `Height`; `z_model` is the model terrain at the station,  Model_Elevation in diag (need to check) 
- `T` is the model's virtual temperature, averaged with the station's reported temperature when there is one. Without one, GSI averages two model values instead and lowers T slightly when the station is below the model terrain (section 2).
- `PRES` is interpolated in space and in time to the ob time, as for every variable (FGAT, below). `2dvarges` alone therefore matches GSI exactly only for obs at the analysis hour.

**Time correction (FGAT).** FGAT means First Guess at Appropriate Time: GSI compares each ob with the background at the ob's own time. Obs lie up to 0.5 h either side of the analysis hour, and GSI interpolates linearly between the hourly backgrounds around each ob (5.1):

| Ob time | Background used |
|---|---|
| -0.4 h | 0.4 x the -1 h background + 0.6 x the analysis-hour background |
| 0 | the analysis-hour background |
| +0.3 h | 0.7 x the analysis-hour background + 0.3 x the +1 h background |

The -1 h background is the previous URMA analysis, which is why O-B is too small for early obs (5.1).

The diag's O-B already includes this time interpolation, so nothing needs to be added:

| Diag field | Time interpolation | Height correction (`ps`) |
|---|---|---|
| `Obs_Minus_Forecast_adjusted` | Yes | Yes |
| `Obs_Minus_Forecast_unadjusted` | Yes | No |

Check (4.2): against `2dvarges`, which is valid at the analysis hour only, `t` matches to 0.007 K for obs at the analysis hour and to 0.13 K for obs at all times.

In ORCA, the `omb` input is the diag's O-B, so it includes the time interpolation, and with it the early-obs problem. The `t` and `q` station loss instead compares each ob with the analysis-hour background, without time interpolation. vs10's I1 would do the same for the inputs: no early-obs problem, but a background up to 0.5 h off the ob time.

**`uv`**

- In the diag, `Observation`, `V_Observation` and both O-F fields are in m/s and earth-relative.
- `UGRD`, `VGRD` are grid-relative in both `2dvarges` and `2dvaranl`.
- The post rescales the analysis (4.3): it keeps the direction of GSI's analysed wind and sets its length to the separately analysed speed (`wst`, stored as `WIND`). The background u, v are left as GSI's (0.006 m/s rms). In both files, `WIND = sqrt(UGRD^2 + VGRD^2)` to 0.004 m/s rms (2025-06-16 23Z), so the rescaling cannot be seen from inside one file.
- The post applies this step to both files (`retrieve_gesanl` in `cnv_to_grib2_mpi.f90`: background `sigges` and analysis `siganl`, lines 364-365 and 828; rescaling, lines 912-1024): `UGRD = u / sqrt(u^2 + v^2) * speed`, and the same for `VGRD`. The analysis changes because its speed is analysed separately. The background does not, which means its speed field already equals the length of (u, v); this is inferred from the 0.006 m/s match.

```
background:  model u, v at station (diag_conv_ges) = Wind_Factor * rotate(UGRD, VGRD of 2dvarges)
analysis:    UGRD, VGRD of 2dvaranl = GSI analysis u, v * (WIND / GSI speed)
```

So `Wind_Factor * rotate(UGRD, VGRD of 2dvaranl)` differs from the `diag_conv_anl` model value by the same ratio of speeds. With the background the match is 0.006 m/s rms; with the analysis it is 0.02 m/s only after the rescaling is undone (4.3).

## 5. Special processing in RTMA/URMA

Both systems run GSI as a surface-only 2DVar (`twodvar_regional=.true.`): one level, static background errors, no ensemble. Settings below are from `exurma2p5_getguess.sh`, `exurma2p5_gsianl.sh` and `exurma2p5_post.sh` (v2.10.8). RTMA differences are in 5.6.

### 5.1 First guess

| Background | Source |
|---|---|
| Analysis hour | HRRR, with RAP filling where HRRR has no data, blended with RRFS (NAM before 2025-10-02). Blend weight = 1/sqrt(forecast hour). Waves from GFS-Wave and the Great Lakes model |
| +1 h | The same models, valid one hour later |
| -1, -2, -3 h | **The previous URMA analyses** (`2dvaranl` of those hours) |

- **`t` bias correction:** only the analysis-hour `t` background is corrected, using a bias field from the same hour of the previous day (`tbiascor=0.1`).
- **O-B is not fully independent for early obs.** For an ob before the analysis hour, H(x) is a time-weighted mix of the analysis-hour background and the previous analysis, which has already used obs from the same stations. Cross-validation does not prevent this, because the held-out group changes each hour.

Check: rms of `diag_conv_ges` O-F for `t` (K), by ob time, for obs that pass QC.

| Cycle | Group | -0.50 to -0.35 h | -0.05 to +0.05 h | +0.35 to +0.50 h |
|---|---|---:|---:|---:|
| 2025-01-15 06Z | eligible | 1.54 | 2.02 | 1.91 |
| | held out | 1.55 | 1.99 | 1.99 |
| 2025-03-15 15Z | eligible | 1.04 | 1.40 | 1.31 |
| | held out | 0.96 | 1.48 | 1.35 |
| 2025-06-16 23Z | eligible | 1.23 | 1.48 | 1.45 |
| | held out | 1.09 | 1.42 | 1.39 |
| 2025-07-10 03Z | eligible | 1.13 | 1.41 | 1.40 |
| | held out | 1.18 | 1.46 | 1.44 |
| 2025-10-20 18Z | eligible | 1.08 | 1.33 | 1.27 |
| | held out | 1.02 | 1.28 | 1.16 |

Early obs fit better in all five cycles. Some of the differences between columns may come from different station mixes. To score the background, or a model against it, use obs near or after the analysis hour.

### 5.2 Background errors

Corrections spread further along similar terrain than across it (anisotropic recursive filter). From `anisofilter.f90` and `&parmcardanisof`:

**Height field.** The first guess's model terrain (`HGT_surface` in `2dvarges`), lightly smoothed. Station elevation is not used here; it enters only the pressure adjustment (section 2). Some variables use a version with the water points lowered. This makes an artificial step at the coast, which somewhat reduces spreading between land and water. The effect is mild, because 200 m is only a quarter of the 800 m scale (see 5.7).

| Variable | Height scale | Terrain version |
|---|---:|---|
| `t`, `q`, `ps`, `mxt`, `mit` | 800 m | Water lowered by 200 m |
| `hwv` | 800 m | Water lowered by 200 m |
| `wst` | 1400 m | Great Lakes water lowered by 150 m |
| `gst` | 1400 m | Not lowered |
| `vis`, `cei` | 2000 m | Not lowered |
| u, v | 50,000 m: almost no terrain effect | Not lowered |
| `tca` | No terrain effect | Not lowered |

The height scale is the height difference that counts as much as one horizontal length scale. On a steady slope, height alone reduces the correction by about `exp(-0.5 * (dz / scale)^2)`. For `t` that is about 0.6 at 800 m and 0.14 at 1600 m. This is an approximation from the formula, not measured in URMA output.

`HGT_surface` in `2dvarerr` is the version with water lowered by 200 m. Checked: over water it is 200 m below the real terrain at most points, and within about 4 m of it at half of the other points.

**Length scale.** x 2 over water for `t`, `q`, gust and visibility. x 1.5 over the Great Lakes for wind.

### 5.3 Observation selection

- **Reject lists:** fixed lists, separate day and night lists for `t` and `q`, and lists updated every cycle from the previous hour's results (`t`, `q`, `p`).
- **Accept lists:** mesonet wind and visibility are used only from listed providers or stations.
- **One report per site:** the one nearest the analysis time (`l_closeobs=.true.`), see 1.5.
- **Cross-validation:** one station group is withheld from loops 1 and 2, see 4.4.

### 5.4 Quality control

- **Gross-error check:** obs too far from the background are rejected (`Observation_Error = 0`).
- **Buddy check, `t` only:** the gross-error limit is 3.5 times larger if nearby stations agree. Failing the buddy check does not reject an ob.
- **Valley check, `t` and `q`:** the limit is also relaxed in valley terrain.
- **Nonlinear QC (`njqc`):** outliers that pass the gross check get less weight.

### 5.5 Treatment by variable

| Variable | Treatment |
|---|---|
| `t` | Always sensible temperature |
| `ps` | Background moved to station height |
| `uv`, `wst`, `gst` | Background reduced from 10 m to sensor height (`Wind_Factor`) |
| `wst` | Speed assimilated separately from u and v |
| `vis`, `cei` | Assimilated in transformed space, capped at 16000 m |
| `tca` | Surface reports plus GOES sky cover |
| `hwv` | Buoys and ships plus satellite altimeters |
| `mxt`, `mit` | Daily max at 08Z, daily min at 20Z |

After the analysis, the post rescales u and v to the analysed wind speed (4.3) and raises gust to at least the wind speed (section 3).

### 5.6 RTMA and URMA

The 2.5 km GSI settings are the same except that only URMA:
- assimilates wave height and daily max/min temperature;
- lowers the Great Lakes water by 150 m in the wind-speed terrain (5.2);
- uses the longer wind length scale over the Great Lakes.

URMA also runs several hours later than RTMA, so it includes more late reports. This is general knowledge, not checked in the scripts.

### 5.7 For machine learning

- Filter raw obs with the QC results; many reports are never used by GSI.
- Apply the pressure height adjustment and `Wind_Factor` when comparing a gridded field with obs.
- Use `diag_conv_03` for independent scores of URMA, and allow for the early-ob effect in 5.1.
- **The previous hours' URMA analyses enter each analysis** through the early backgrounds, so consecutive targets are not independent.
- For ORCA's inputs, target and O-B, see section 6.
- Terrain and land/water mask are useful inputs, because they shape how corrections spread (explained below).

**Why terrain and land/water matter**

Suppose a valley station reads 2 K colder than the first guess. URMA also cools the grid points around it, but not equally in every direction:

- **Terrain:** points at a similar height get much of the correction. A ridge at the same distance but much higher gets less: for `t`, roughly 60% at 800 m higher and 15% at 1600 m higher.
- **Water:** the spreading distance is doubled over water for `t`, `q`, gust and visibility, so a buoy's correction reaches further over water than a land station's does over land.
- **Coast:** for `t`, `q` and `ps`, an artificial 200 m step slightly reduces spreading between land and water (5.2).

Points equally far from the station can therefore get very different corrections. The numbers here are illustrative, not from URMA output:

| Grid point | Distance | Height difference | Correction |
|---|---|---|---|
| Along the valley | 20 km | 50 m | large, e.g. -1.2 K |
| Part-way up | 20 km | 800 m | medium, e.g. -0.7 K |
| On the ridge | 20 km | 1600 m | small, e.g. -0.2 K |

**What the coastal step does**

For `t`, `q` and `ps`, URMA treats the water surface as 200 m lower than it is, so the coast looks like a 200 m cliff even where the land is flat. This weakens a correction that crosses the coast, but does not block it. What counts is the cliff's height relative to the 800 m height scale (formula in 5.2):

| Height difference | Share of the `t` correction that remains |
|---|---:|
| 200 m (the coastal step) | about 97% |
| 800 m | about 60% |
| 1600 m | about 14% |

Example: if a station right at the coast corrects `t` by -1.0 K, a water point just offshore still gets about -0.97 K. These shares are for height alone; distance reduces the correction further.

The formula assumes a steady slope. The coastal step is abrupt, so its effect adds to the distance already travelled and is larger further from the station: at one length scale away, the correction could be about 25% smaller than without the step. All of these are estimates from the formula, not measured in URMA output.

Some spreading between land and water is therefore part of the `2dvaranl` target, and is not necessarily a model error.

A model trained to reproduce `2dvaranl` from obs and first guess alone has little to tell these points apart. The likely result is corrections that are too smooth, with valley obs spreading too far onto ridges, and land and water treated alike.

Suggested inputs:

- **Grid:** terrain height (`HGT_surface` from `2dvarges` or `2dvaranl`) and a land/water mask. `HGT_surface` in `2dvarerr` is the modified terrain used for spreading, not the real height (section 3).
- **Station:** `Station_Elevation` and `Model_Elevation`. Their difference shows how well the grid represents the station. `Dominant_Sfc_Type` marks coastal stations (1.6), and can also be used to split scores.

The benefit is expected from how URMA works, but has not been tested. To test it, train with and without these inputs and compare held-out scores, especially in mountains and along coasts.

## 6. Using the data in ORCA: inputs, target and O-B

"ORCA now" is the vs9 V1 setup: `ocelot3` tag v4.0.0, `rocm_env/vs9/run_u2p5_v9_base_mi300x.sh`, and `obs_config_urma_2p5.py` in `orca-common`, read on 2026-12-14. Numbers are from the example cycle only. None of the suggested changes has been tested in training. The wind mismatch was first found in vs9 (2026-12-12). The best vs9 run is V2_vit, which uses the same station data and losses as V1.

Experiment plan: `ocelot3-vs10/experiments/urma_2p5_vs10.md`.

**Main point:** the station loss compares earth-relative wind obs with grid-relative model winds.

### 6.1 Inputs

| Input | ORCA now | Suggested change |
|---|---|---|
| Background `t`, `q`, `ps`, u, v | Yes | None. u, v are grid-relative |
| Terrain, land/water mask | Yes | None. `--decoder_terrain` (terrain shape) is an existing option that V1 does not use |
| `t`, `q`, `ps` obs and O-B | Yes | None for units (`q` g/kg, `ps` hPa): each input is normalised. For O-B of early obs see 6.3 |
| **u, v obs and O-B** | Earth-relative | **Rotate to the grid** (6.3) |
| **`Wind_Factor`** | No | **Add for u, v.** Below 1 for 39% of used winds, with a median of 0.84 among those |
| Station height | Yes | None. A vs9 check found that height minus model terrain explains at most 0.7% of the held-out error |
| Coastal flag | No | Add `Dominant_Sfc_Type >= 3` (1.6) |
| `Observation_Error` | No | Add, so the model knows how much URMA trusted each ob |
| QC filter | `Analysis_Use_Flag = 1` | Keep. With `diag_conv_ges` it also removes held-out stations |

The `v2` training tables have no wind factor, observation error or surface type. The `v3` tables, rebuilt on 2026-12-16 for 2023-2025, have all three, plus station and model elevation, the other wind component and the unadjusted `ps` O-B: see `orca-data-v3/docs/urma_2p5_v3_tables.md`.

**Two Lambert projections.** ORCA's mesh does not use the projection of the URMA grid:

| | URMA grid | ORCA mesh |
|---|---|---|
| Tangent latitude | 25N | 38.5N |
| Central longitude | 265E | 262.5E |
| Earth shape | Sphere, 6371.2 km | WGS84 |

This is not an error. ORCA places grid points, stations and mesh nodes from their lat/lon with the same mesh projection, and the analysis stays on the URMA grid points. **Wind rotation must use the URMA values (25, 265)**, because they define the direction of u and v. The mesh values would give directions wrong by up to about 9 degrees.

### 6.2 Target

- **Keep `2dvaranl - 2dvarges`.** Both are on the same grid with the same units and wind direction, so no correction is needed.
- **Recompute the increment scaling.** `STATE_INCREMENT_STATS` is marked as a placeholder in the config. In this cycle the `q` increments are about 50% larger than the placeholder, and u, v about 15% larger. Use the full training period for the new values.
- **Do not use `2dvaranl` for independent scores** (4.4). The `_cv03wf` tests already avoid this.

### 6.3 O-B

**Which O-F can be an input.** Only the one from `diag_conv_ges`. The warning in 4.3 does not apply to it.

| File | O-F is measured against | Use as an ORCA input? |
|---|---|---|
| `diag_conv_ges` | Background | **Yes.** This is O-B, ORCA's `omb` input |
| `diag_conv_03` | Analysis without the held-out stations | No |
| `diag_conv_anl` | Final analysis | No |

The last two are known only after URMA has made its analysis, so as inputs they would give ORCA part of the answer it should predict. Their wind O-F also misses the rescaling described in 4.3.

O-B is worth keeping as an input: it tells the model directly how far the background is from each station. Two improvements are planned in vs10: rotating the u, v O-B to the grid (W2), and recomputing the `t` and `q` O-B from the analysis-hour background (I1).

Target of the station loss:

| Variable | ORCA now | Should be |
|---|---|---|
| `t` | obs - background | No change |
| `q` | obs x 0.001 - background | No change |
| `ps` | GSI O-B x 100 (not used in V1) | Keep GSI's O-B; it includes the station-height adjustment |
| **u, v** | earth-relative obs - grid-relative background | **rotated obs - `Wind_Factor` x background** |

Rotation from earth to grid, the inverse of 4.1:

```
a   = sin(25 deg) * (lon - 265)          # degrees; convert to radians for cos/sin
u_g = cos(a) * u_e - sin(a) * v_e
v_g = sin(a) * u_e + cos(a) * v_e
```

The predicted u, v increment must also be multiplied by `Wind_Factor` before it is compared with this target.

Rms difference between the station-loss target and GSI's own O-B, for 11,459 used wind obs:

| Station-loss target | u (m/s) | v (m/s) |
|---|---:|---:|
| ORCA now | 0.76 | 0.72 |
| With rotation | 0.62 | 0.49 |
| With rotation and `Wind_Factor` | 0.19 | 0.19 |

What remains is mostly the time interpolation in GSI. For comparison, URMA's own wind increments are about 0.83 m/s rms.

**Early obs.** GSI's O-B, used as an input, is too small before the analysis hour because the background there is partly the previous analysis (5.1). For `t` obs more than 0.2 h early its rms is 1.84 K, against 2.02 K with the analysis-hour background. Recomputing O-B from `2dvarges` avoids this. The `t` and `q` station loss already does so.

**Surface pressure.** Besides units and station height, two things matter:

- **Temperature in the height correction.** GSI's O-B for `ps` depends on the temperature used to move the background pressure to the station height (section 2). GSI averages the model value with the station's reported temperature. Without a station temperature it uses model values only, with an extra lapse-rate adjustment when the station is below the model terrain. For a 100 m height difference the correction is about 12 hPa, and a 10 K error in temperature changes it by about 0.4 hPa. That is as large as URMA's own `ps` increments (0.4 hPa rms). So use `Obs_Minus_Forecast_adjusted` rather than recomputing O-B.
- **Duplicate input.** For `ps`, the diag's `Pressure` equals `Observation`, and ORCA's `pressure` input is its logarithm. It is harmless but adds no information.

### 6.4 Suggested order

1. Rotate the winds in the station loss, then in the inputs. This should help the wind scores.
2. Recompute the increment scaling.
3. Test `Wind_Factor` separately. URMA's post-style score does not use it, so that score may get worse even if the GSI-style score improves.
4. Recompute O-B for `t` and `q`, then add the new station inputs, one at a time.

## 7. Converter notes

- **Operational GSI layout only.** The converter stops with an error if the number of slots per observation differs from the operational v2.9/v2.10 layout. `osw_gsi` has a different `q` layout (slot 22 is dry temperature, surface type is at 24), so its files are rejected.
- **Min/max temperature.** Converters built before 2026-12-14 never set `Dominant_Sfc_Type` for `mit`/`mxt` (always -999). This is fixed and checked at 08Z and 20Z on 2025-06-01: only `mit`/`mxt` rows changed, all from -999 to a valid type.
- **`lobsdiagsave=.true.` is not supported** (it adds slots). Production uses `.false.`.
- Negative `tca`, `cei`, `vis` and `gst` values are set to missing (1e9).

Suggested filter for used obs: `Analysis_Use_Flag == 1`. For held-out scoring: `floor(Prep_Use_Flag) == 3`, `0 < Observation_Error < 1e5`, and `abs(O-F) < 1e8`, with `Observation_Error` taken from `diag_conv_ges`.
