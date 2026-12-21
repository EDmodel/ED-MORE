# Example 04, Harvard Forest — the column at NEON's HARV tower (prototype)

Example 04's pipeline at a second tower: a temperate broadleaf and conifer forest in Massachusetts,
NEON's HARV tower (AmeriFlux US-xHA, 39 m), 2019–2024. As at BCI, the forcing is the tower's own
meteorology, the stand is the ForestGEO census around the tower, and the runs are compared with the
tower's fluxes. **Status: prototype.**

The example:

1. builds the forcing from the tower's meteorology and NEON's precipitation gauge;
2. starts a frozen stand from the 2019 census, its leaves following the phenology fitted in example 02;
3. calibrates the fast parameters of both PFTs against the tower;
4. compares the default and the calibrated runs with the tower's fluxes, the leaf area, the snow and
   the albedo;
5. reruns ten days of the 2022 drought at half-hourly output.

## Run

```bash
cd examples/example04_column_biophysics/sites/harvard
python run_site.py --data <harvard data> --ameriflux AMF_US-xHA_FLUXNET_2019-2024_v1.3_r1.zip
python run_site.py ... --forcing-only          # the tower file and the forcing only
python run_site.py ... --calibrate --workers 40
```

`<harvard data>` is example 07's data folder (its `fetch_data.py`), with NEON's weighing gauge
(DP1.00044.001) and soil megapit (DP1.00096.001) in `neon/`, and MODIS leaf area (MCD15A3H) and NASA
AppEEARS's MCD43A3 albedo extract (`mcd43a3_appeears/`) in `modis/`. The FLUXNET zip needs an
AmeriFlux account. Six years take about 7 minutes on 8 threads with the dev build; with `--calibrate`,
every step takes 59 minutes on one 40-core node.

## The data

| Input | Source |
|---|---|
| Meteorology and fluxes | AmeriFlux US-xHA FLUXNET (ONEFlux v1.3_r1), CC-BY-4.0. Measured values only: [`prepare_tower.py`](prepare_tower.py) blanks the product's fills, and [`make_tower_forcing.py`](../../../../scripts/prepare_input/flux_tower/make_tower_forcing.py) fills the gaps by its own rules |
| Precipitation | NEON's weighing gauge (DP1.00044.001, 1.5 km west), split to half hours by the tower bucket's timing. The tower's tipping bucket misses snow (389 against 1,246 mm below 0 °C) and stands in only for the gauge's snow-free outages |
| Stand | ForestGEO 35-ha plot (HF253), census 2 (2018–19): the 161 cells within 200 m of the tower, 6.4 ha, 10,014 trees (12,075 stems, lumped per tree), 41.6 m² ha⁻¹; broadleaves 74 % of the basal area ([`harvard_census.toml`](harvard_census.toml)) |
| Traits | wood density (Global Wood Density Database), sun-leaf mass per area (NEON DP1.10026.001), the soil column (NEON megapit): [`harvard_traits.py`](harvard_traits.py) |
| Leaf area | MODIS MCD15A3H (4-day, 500 m), and the LAI-2000 surveys of the 33 plots around the EMS tower, 1 km away (Harvard Forest HF069, CC0) |

## 1. The model

[`ed_config_eval.toml`](ed_config_eval.toml) runs 2019–2024; the scoring starts in 2020.
- **The stand is the 2019 census, frozen** (`demography_on = false`): every cohort keeps its size and
  number, and only the leaves change. It starts at LAI 2.8 (broadleaf, in leaf) + 1.8 (conifer) and
  15.0 kgC m⁻² aboveground; 2019 takes the canopy from the census's full leaf to its own season.
- **Two PFTs** ([`pft_parameters.toml`](pft_parameters.toml)): a cold-deciduous broadleaf and an
  evergreen conifer, with example 07's Harvard allometry and foliage optics. The conifer's needles exchange
  vapour on both sides (`leaf_stomata_sides = 2`, as for any amphistomatous leaf; Drake et al. 2019). The
  broadleaves' leaf area
  is scaled so that the summer canopy is the mean of MODIS and the LAI-2000 surveys. Both PFTs'
  capacities fall away near freezing (ED2's low-temperature limit).
- **The phenology** is fitted in [example 02, part 2](../../../example02_canopy_phenology/README.md#part-2--fitting-a-stand-harvard-forest)
  on this stand, every cohort reading the canopy air around it and the light at its top. The
  broadleaves follow HF003's tagged trees; the conifers keep two thirds of their needles from October to
  June and grow new shoots in June.
- **The soil** is 1.5 m of stony sandy loam: the NEON megapit's 1.09 m above a dense till, and 0.4 m
  of the till's top, which the trees draw on in a dry August. One van Genuchten curve from the megapit's
  horizons; the base drains freely.
- **CO₂** is held at 418 µmol mol⁻¹ (the repository's CO₂ file ends in 2022).

## 2. The calibration

![The Harvard calibration: each fitted key's prior z, and the validation scores](calibration.png)

[`calibration.toml`](calibration.toml) fits the fast parameters of both PFTs with
[`scripts/calibrate_fast`](../../../../scripts/calibrate_fast/README.md). Harvard's choices:
- **Windows in two seasons:** April, when the broadleaves are bare and the tower sees the conifers
  alone, and June–September, the full canopy. Four calibration and four validation windows, at a
  coverage of 0.4 (HARV's tower measures fewer hours than BCI's). The rule leaves out 3–9 April 2024,
  when the model makes a snow pack the snow pillow never saw.
- **Chains with the season:** the stand is frozen, so each window's chain runs a year of phenology to
  bring the canopy to the window's season (`chain_lead_days = 365`).
- **One seasonal run, 2022's drought:** 90 days to its deepest water deficit (412 mm on 4 September),
  scored on LE. Its LE does not inform the water-stress keys: with 1.5 m of soil the stand transpires
  through the drought, so they keep the PFT file's value.
- **κ and the energy-balance gap, as at BCI:** the tower closes to 0.76, and the gap goes to H (H/Rnet
  rises 77 % from calm to turbulent hours, LE/Rnet does not).
- **Roughness from the drag:** each PFT's `drag_coefficient` (prior 0.2, ED2's, within the registry's 0.02–0.7)
  is fitted; the roughness is the drag profile's, and the tower's u\* informs it.
- **The conifers' capacity** has a needleleaf prior (Kattge et al. 2009) and is set by the April
  windows, which tell the two PFTs apart.

| key | calibrated (68 % range) | prior centre |
|---|---|---|
| `vcmax25` [µmol m⁻² s⁻¹] | 89.0 (84.6–93.2) | 74.0 (from the climate) |
| `vcmax25_pft2` [µmol m⁻² s⁻¹] | 19.5 (17.4–22.1) | 58 (Kattge et al. 2009, evergreen conifers) |
| `capacity_low_temp_pft2` [°C] | 0.95 (0.25–2.85) | 4.7 (ED2's) |
| `stomatal_g1`, `stomatal_g1_pft2` [kPa^0.5] | 4.12 (3.90–4.35), 2.02 (1.55–2.68) | 1.99 (from the climate) |
| `stomatal_g0`, `stomatal_g0_pft2` [mol m⁻² s⁻¹] | 0.00054, 0.0031 (each within a factor 2.0–2.6) | 0.01 |
| `drag_coefficient`, `drag_coefficient_pft2` | 0.26 (0.21–0.31), 0.30 (0.21–0.39) | 0.2 (ED2's cdrag0; Massman 1997) |
| `leaf_angle_mean` [°] | 25.9 (19.7–34.4) | 33.9 (example 07's fit) |
| κ | 0.937 (0.898–0.976) | 1 |

The broadleaves' `vcmax25` is the capacity of a leaf at the canopy top. It falls with the leaf area
above, to about 65 averaged over the canopy, and it rests on the leaf area: the tower sets capacity
times leaf area. The conifers' `vcmax25` sits 3 prior sd below its prior centre and the broadleaves'
`stomatal_g0` 2.8 sd below theirs; the report flags them. The conifers' low-temperature
limit is at 0.95 °C, 0.07 of the way up the registry's log range from its lower bound (0 °C), so the lower
bound limits it. On the validation windows (RMSE in units of each target's error) the calibration
improves GPP (2.83 → 2.08) and LE (2.03 → 1.78), leaves u\* (0.58 → 0.58) and H (3.39 → 3.39), and does worse
on the upwelling longwave (2.14 → 2.31, 8 %). **The validation passes.** The fit took 718 runs, 47 minutes
on one 40-core node. The calibrated configs,
the fit and its report are in [`calibration/`](calibration).

## 3. Against the tower

![ED-MORE against NEON's HARV tower, 2020-2024, default and calibrated: summer and winter diurnal cycles and the seasonal cycle](evaluation.png)

Means over the tower's measured hours, 2020–2024, every hour of the day weighted alike
([`evaluation.py`](../../evaluation.py)). The dashed lines and the target column are the tower as the
calibration scores it: GPP with κ, and H with the energy-balance gap.

| | tower | target | default | calibrated |
|---|---|---|---|---|
| GPP [µmol m⁻² s⁻¹] | 4.56 | 4.68 | 4.93 | 5.19 |
| LE [W m⁻²] | 41.1 | 41.1 | 52.4 | 45.6 |
| H [W m⁻²] | 25.2 | 51.3 | 39.3 | 44.9 |
| NEE [µmol m⁻² s⁻¹] | −1.33 | | −2.91 | −3.04 |
| net radiation [W m⁻²] | 87.3 | | 87.4 | 86.5 |

- **Summer (June–August):** the calibration brings LE from 9 W m⁻² above the tower to 2 below, and H
  to 7 W m⁻² below its target. GPP goes from 0.4 µmol m⁻² s⁻¹ below its target to 0.5 above. The model's sink is the
  larger (NEE 1.9 µmol m⁻² s⁻¹ more negative), mostly at night: on the measured summer nights its NEE is
  4.4 against the tower's 5.8.
- **Winter and spring: the conifers.** With the broadleaves bare the tower sees the conifers alone. It
  measures no photosynthesis in January and February, and its NEE stays at +0.87 µmol m⁻² s⁻¹ in
  December–February (the model's +0.09). April's mean GPP is 0.83 against the tower's 0.72 (all measured
  hours), October's 6.3 against 4.1 and November's 1.11 against 0.46: the broadleaves' last leaves keep their
  full capacity until they fall. March–May's NEE is −1.3 against the tower's +0.5.
- **Winter LE is too high on snow days.** With snow on the ground the calibrated LE is 33 W m⁻² against
  the tower's 10 (December–March, days with 5 mm or more of snow); on bare winter days it is 12.5 against
  12.4. Nearly all of it is sublimation from the
  snow pack, which draws heat from the canopy air. With the broadleaves bare, the open
  fraction e^−(LAI+WAI) is about 0.5 in the broadleaf cells, so the snow exchanges with the canopy air
  almost as in the open, and the open ground's conductance has no stability correction. The model's
  winter LE peaks at noon, as the tower's does, but stays near its peak two hours longer, following the
  snow's and the soil surface's temperature.
- **Soil water.** The tower's own soil water is gap-filled in every summer, and NEON's sensors read low
  and pass their quality flag on 15–60 % of the readings. Harvard Forest's TDR record near the EMS
  tower (HF006, top 15 cm, 1995–2004) gives summer means of 0.19–0.33 m³ m⁻³ and 0.06–0.07 in dry
  summers. With the
  megapit's 1.09 m alone the column runs dry by mid-August 2022 and LE falls a third below the tower's;
  with 1.5 m the calibrated LE is 96 W m⁻² against the tower's 100 over 15–28 August.
- **Reading the tower's curves:** the grey band is the tower's mean ±2 standard errors. A summer
  night-time hour averages only 31–55 measured hours (the u\* filter keeps few calm nights), so the steps
  between neighbouring night hours are sampling noise.

## 4. Leaf area

![The model's leaf area by PFT against MODIS and the LAI-2000 surveys: the mean seasonal cycle, 2020-2024](lai.png)

[`plot_lai.py`](plot_lai.py) compares the calibrated run's leaf area with MODIS (the median of the
3 × 3 500 m pixels around the tower) and the LAI-2000 surveys around the EMS tower.
- **Summer:** LAI 4.5 in July–August (broadleaves 2.8, conifers 1.7), the mean of the surveys' 4.6 and
  MODIS's 4.5 by construction.
- **Leaf-out** (halfway to the summer canopy) comes within 4 days of the surveys' in 2021–2024, and 9
  days later in 2020, when the tower measured almost nothing in spring and the forcing is filled.
  **Leaf fall** comes within 3 days in three of the five years, and 10 and 14 days late in 2024 and
  2022; in 2022, the drought year, the surveys' canopy fell early, and the model's phenology has no
  water cue.
- **The conifers** keep 1.2 in January–March, against the surveys' leaf-off reading of 1.66 (stems
  included); MODIS reads 0.74, under snow and a low sun.

## 5. Snow and albedo

![Snow water equivalent against the snow pillow, and the midday albedo against NEON's radiometer and MODIS](snow_albedo.png)

[`plot_snow_albedo.py`](plot_snow_albedo.py) compares the model's snow pack with the Harvard Forest
snow pillow (HF155, in a canopy opening 1.2 km west of the tower), and its midday albedo with the
tower's radiometer and MODIS (MCD43A3).

| winter (Nov–Apr) | 2019 | 2020 | 2021 | 2022 | 2023 | 2024 |
|---|---|---|---|---|---|---|
| peak SWE [mm], pillow / model | 85 / 86 | 82 / 55 | 89 / 59 | 69 / 40 | 108 / 79 | 31 / 51 |
| days with ≥ 5 mm, pillow / model | 88 / 98 | 100 / 106 | 102 / 103 | 83 / 78 | 94 / 80 | 52 / 39 |

- **The pack comes and goes on the right days** in 2019–2022 but is shallower than the pillow's in
  2020–2023, and its season is 14 days short in 2023: the model melts more of it in the mid-winter thaws.
  In 2024 its peak is 20 mm above the pillow's.
- **Albedo:** in leaf, 0.156 against the tower's 0.159 in June–August, but the model's leaves do not age
  as the tower's do from August. The leafless canopy is too bright (0.143 against 0.125 in
  days without snow, December–March), and a little too bright with snow on the ground (0.170 against
  0.165).
- **MODIS** reads lower all year (0.15 in summer, 0.11 in winter): its 500 m pixels take in clearings
  and roads, and its value is modelled from 16 days of retrievals.

## 6. Ten days inside the column

![Ten days in one patch at half-hourly resolution: forcing, temperatures, canopy-air CO2, the two PFTs' top cohorts, soil moisture and temperature](window.png)

The example runs the calibrated model to 28 August 2022, then restarts it for ten days with every
patch's and cohort's states written each half hour ([`output_window.toml`](output_window.toml)). These
are the last days of the 2022 drought: eight bright days with showers of 5.5 mm (31 August) and 2.7 mm
(4 September), then 97 mm on 5–6 September. The figure shows the largest patch holding both PFTs (8.7 %
of the site, LAI 6.6) and each PFT's tallest cohort, both 28 m.
- **The patch's soil is not dry:** every layer down to 1.5 m holds 0.15–0.16 m³ m⁻³ on 28 August (the
  residual is 0.079), and 0.14–0.15 by 4 September. The leaves' water potential hardly moves: the
  broadleaf's falls to −0.7 MPa at midday (−0.9 at the lowest) and the conifer's to −0.5, and both refill to
  −0.28 each night.
- **Both trees keep assimilating:** the broadleaf at 13 µmol m⁻² s⁻¹ from 10 to 15 h until 3 September,
  the conifer at 3.9. On 28–30 August, 10–15 h, the tower's LE is 213 W m⁻² and its GPP 26 µmol m⁻² s⁻¹;
  the model's 196 and 29. After the storm the model overshoots (LE 246 against 224 on 8–10 September).
- **Temperatures:** only the air at 38.5 m is forcing. From 10 to 16 h on the bright days (28 August to
  3 September) the broadleaf's leaves run 2.5 K above it on average and the conifer's 3.2 K.
- **Canopy-air CO₂** rises to 427 µmol mol⁻¹ on the night after the shower and falls to 404 at midday on
  4 September.
- NEON's soil sensors are not drawn: in these days 26 of their 28 plot-depths fail the quality flag,
  and the rest read 0.01–0.03 m³ m⁻³, below any soil's residual water.

## Open

- **Snow sublimation under a leafless canopy:** the snow-to-canopy-air conductance in winter (Against
  the tower).
- **The upwelling longwave:** the one validation score that worsens (8 %), not yet diagnosed.
- **The conifers' capacity across the seasons:** the April windows' 19.5 serves the summer too; a
  capacity that recovers by summer needs a cold-season course the low-temperature limit cannot give.
- **November and spring:** the broadleaves' last leaves keep full capacity until they fall, and
  March–May's NEE is −1.3 against +0.5.
- **Drought:** the column's last 0.4 m is not measured, the water-stress keys stay uninformed, and the
  broadleaves' phenology has no water cue.
- **Night-time respiration:** the model's summer-night NEE is 24 % below the tower's, and its winter NEE
  a tenth of it.
- **Snow in the crowns and leaf optics:** the albedo with snow, the leafless canopy's brightness and
  autumn's leaf ageing.
- **The conifers' phenology** rests on climatologies (HF003 to 2001, HF069 to 2015).

## Files

| File | What it is |
|---|---|
| [`run_site.py`](run_site.py) | runs every step |
| [`prepare_tower.py`](prepare_tower.py), [`harvard_site.toml`](harvard_site.toml) | the tower file (measured values only) and its declaration |
| [`harvard_census.toml`](harvard_census.toml), [`harvard_traits.py`](harvard_traits.py) | the census declaration, and the traits and soil from the site's data |
| [`ed_config_eval.toml`](ed_config_eval.toml), [`pft_parameters.toml`](pft_parameters.toml), [`output_variables.toml`](output_variables.toml) | the ED-MORE run, its PFTs and its output |
| [`calibration.toml`](calibration.toml) | the calibration's Harvard choices |
| [`calibration/`](calibration) | the calibrated configs, the fit (`fit.json`) and its report |
| [`output_window.toml`](output_window.toml) | the ten-day window's output |
| [`plot_evaluation.py`](plot_evaluation.py), [`plot_lai.py`](plot_lai.py), [`plot_snow_albedo.py`](plot_snow_albedo.py), [`plot_window.py`](plot_window.py) | the figures (the readers are the example's [`evaluation.py`](../../evaluation.py)) |
