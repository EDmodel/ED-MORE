# ED-MORE changelog, version 0

ED-MORE continues [MEDS v0.4.0](https://github.com/xiangtaoxu/MEDS/releases/tag/v0.4.0). Everything
up to that release is in
[MEDS's changelog](https://github.com/xiangtaoxu/MEDS/blob/v0.4.0/CHANGELOG.md). The first ED-MORE
release is v0.4.1.

This file covers every 0.x release; version 1.0 starts `CHANGELOG-v1.md`. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

<!-- How to write an entry: CONTRIBUTING.md, "The changelog". -->

## [Unreleased]

## [0.5.0] - 2026-12-21

The v0.5 biophysics: one column from tundra to tropical forest. Four growth forms (moss, grass, shrub
and tree) stand over a ground of layered snow, litter and ponded water; the soil, the wood and the leaves
are one water network, and the crowns catch rain and snow by PFT; the canopy air, its aerodynamics and
the forcing's move to it rest on the canopy's drag profile; and the output closes the water and energy
budgets. Example 04 holds four flux towers, from Toolik's tundra to Barro Colorado's forest, and example
07 sets the canopy's light against NEON's PAR sensors. The performance work (#135-#141) runs the regional
example in 3,235 core-hours, as v0.4.1 did, down from about 10,900 before it. Nearly every number moves:
Answer changes says how, and Upgrading what to change in a config, an io_config or a script.

### Upgrading

- `[output.<tier>].file_chunk = "run"` is now `"all"`, one file for all of the run's records; `"run"`
  stops the run. A monthly file can no longer be a day long, nor an annual one shorter than a year.
  (#55)
- A run stops before its first step if a diagnostic file it would write exists: remove the old files,
  give `[output].dir` or `prefix` another value, or set the new `[output].overwrite = true` (default
  `false`) to replace them, as the examples' configs and scripts do. (#55)
- The daily, monthly and yearly files carry about thirty more polygon variables by default: the
  water and energy budgets' terms and `mean_reco_py`. To write the files as before, switch them off
  in `[output].io_config`; `ed_io_config.toml` lists each with its default. (#56)
- The files' `time` is now CF: each record's start in days since the run's start, with `calendar =
  "proleptic_gregorian"` and the bounds `time_bnds` (the start and the end of its last step), so
  xarray and CDO decode it. It was the decimal calendar year; read the `year`, `month` and `day`
  companions, or decode `time`. (#58)
- `mean_transp_leaf_py` is now `mean_leaf_transp_py`, in the `ecophys` group and off by default, and
  its cohort source `mean_transp_co` is `mean_leaf_transp_co`: both are per leaf area, apart from
  `mean_transp_py`, the transpiration in kg m⁻² s⁻¹. Rename them in an io_config. (#58)
- `mean_soil_temp_top_pa` is on the daily tier by default, as its siblings are. (#58)
- `mean_rh_py` and `mean_rh_pa` are now `mean_rhet_py` and `mean_rhet_pa`: "rh" read as relative
  humidity. (#58)
- `mean_ca_co` and `mean_pressure_co` are removed: they repeated the patch's canopy-air CO2 and the
  forcing's air pressure for every cohort. Read `mean_cas_co2_pa` (the previous sub-step's, the CO2
  the leaf solve saw) and `mean_psurf_py`. (#58)
- `mean_cas_depth_py` is in the `forcing` group, beside `mean_cas_depth_pa`, and reads the depth the
  fast loop used (the patches' area-weighted), as `mean_cas_depth_pa` does; it moves by millimetres.
  (#60)
- The daily, monthly and yearly files carry three more polygon variables by default, the canopy air's
  capacity budget terms `mean_budget_cas_cap_{energy,water,co2}_py`; switch them off in
  `[output].io_config`. State files gain `cas_air_mass_capacity_pa` and `cas_air_molar_capacity_pa`;
  a state file without them still loads. (#66)
- Every PFT file needs `[pft].wood_angle_mean` and `wood_angle_std`, the inclination of the wood
  surface [deg]. The shipped files use 75 and 20; giving the wood the PFT's leaf angles keeps a run's
  earlier light to round-off, unless equally tall cohorts of PFTs with different leaf angles share a
  layer. An angle spread too wide for a Beta distribution, with the standard deviation at or above
  `sqrt(mean (90 - mean))`, is refused, for the leaves too. (#84)
- The C API's `ed_canopy_two_stream` takes one more output array, `coh_incid_vis` (hours by cohorts),
  after `coh_leaf_vis`; `edmore.canopy` passes it. (#85)
- `[demography].demography_on = false` now freezes the whole stand: no growth in size and no mortality,
  as well as no recruitment or restructuring. For growth and mortality without restructuring, set
  `demography_on = true` with `recruitment_on`, `cohort_fusion_on`, `cohort_fission_on`,
  `patch_disturbance_on` and `patch_fusion_on` false, as example 05's inventory run now does. (#87)
- Example 04 holds one folder per site: BCI's files are in `examples/example04_column_biophysics/sites/bci/`,
  and its `run_example.py` is `run_site.py` there. (#91)
- `[hydraulics]` has a new required key, `leaf_kmax` [mmol m⁻² s⁻¹ MPa⁻¹]: the leaves' hydraulic
  conductance per unit leaf area, in series with the sapwood's. `vessel_curl` is removed and stops the run.
  The shipped and example PFT files carry measured values, each with its source; add the key to your own
  PFT files. (#93)
- `[pft].is_woody` is replaced by the required `[pft].growth_form`, `"tree"` or `"grass"`, one name for
  every PFT or one per PFT; `is_woody` stops the run. Replace `is_woody = [1, 1]` with
  `growth_form = "tree"`. The PFT parameter CSV a run writes has a `growth_form` column after `pft`
  (1 tree, 2 grass). (#95)
- `[demography].min_cohort_agb` is now `min_cohort_carbon` [kgC m⁻²], the cull's threshold on a cohort's
  carbon in its four pools; the old name stops the run. (#95)
- `dbh` is now `diameter`, the model's stem diameter [cm], with the results unchanged: the census column
  (a `dbh` column stops the run), the outputs `diameter_co`, `mean_diameter_co`, `mean_diameter_growth_co`,
  `mean_diameter_py` and `mean_diameter_pft_py`, the size axis `diameter_class` (edges `diameter_lower`,
  `diameter_upper`), `[output].diameter_class_edges` (`dbh_class_edges` stops the run) and the Python field
  `diameter`. Rename them in your census files, io_configs and scripts. (#99)
- `[pft].min_cohort_height` is now `[pft].min_recruit_height` [m], the height a PFT's recruits are born at,
  one value for every PFT or one per PFT; `min_cohort_height` stops the run. A tree's must be below its
  `hgt_max`. (#99)
- `make_census.py` counts plants, not stems: a stem table's stems with one `treeID` are one plant.
  Map `treeID` to the table's tree id (`tree.id` in a ForestGEO stem table), and `stemID` to its stem
  id. The summary's `stems_in_file` and `stems_per_ha` are now `plants_in_file` and `plants_per_ha`.
  (#99)
- `[snow]` is replaced by `[ground_surface_layer]`, the layers on the soil top down: a water layer
  (snow, ice and ponded water) and the litter, one table per material (`water`, `litter`) beside
  `min_depth`. A key that moved stops the run, naming the key that holds its value:
  `[snow].rho_snow` is `water.fresh_density`, `k_snow` is `water.conductivity_at_fresh`, `snow_emiss`
  is `water.emissivity`, `albedo_*` are `water.albedo_*`, `ny07_a` and `ny07_m` are
  `water.cover_scale_factor` and `cover_density_exponent`, `liquid_holding_frac` is
  `water.liquid_holding_frac`; `[soil].w_pond_max` is `water.pond_capacity`; `[fast].snow_init_swe`
  and `snow_init_temp` are `water.initial_mass` and `initial_temp`; and `min_new_snow_mass` and
  `tiny_snow_mass` give way to `[ground_surface_layer].min_depth`, the depth from which water is a
  layer (0.1 mm, 0.025 kg m⁻² of fresh snow). (#100)
- The water layer's outputs are renamed: `mean_swe_py` and `_pa` are `mean_water_layer_mass_py` and
  `_pa` (its water: snow, ice and the pond), `mean_w_surface_py` and `_pa` are `mean_free_water_py`
  and `_pa`, `mean_snow_depth_py` is `mean_water_layer_depth_py`, `mean_snowmelt_py` is
  `mean_ice_melt_py`, and `mean_sublimation_py` is `mean_water_layer_evap_py`, the pond's evaporation
  included. An io_config that names an old one stops the run. `mean_ground_evap_py`,
  `mean_h_ground_py`, `mean_heat_gain_surface_py` and `mean_infiltration_py` keep their names and
  take in the new layers (docs/science/ground_surface_layers.md §7). (#100)
- A state file carries the ground's surface layers, one variable per field over the patch and the
  layer (`surface_layer_{dry_mass,water,energy,depth,temp,fliq}_pa`), and names its layers in the
  global attribute `surface_layers`; a file whose layers are not the run's is refused, naming both. A
  v0.4.1 file is read with its snow pack and its pond joined into the water layer, the pack's depth its
  matrix's, and the litter is built at the restart from its pool; such a restart is not bit for bit
  with the run that wrote the file. (#100)
- `[soil].ground_albedo_vis` and `ground_albedo_nir` are removed and stop the run. The bare soil's
  albedo follows its colour class and its top layer's water: `albedo_vis_dry`, `albedo_nir_dry`,
  `albedo_vis_saturated` and `albedo_nir_saturated` (CLM5's class 9 by default; the 20 classes are in
  docs/science/canopy_radiation_transfer.md §4). For the old constant albedo, set dry and saturated
  equal to it. A litter's albedo is `[ground_surface_layer.litter].albedo_vis` and `albedo_nir`. (#107)
- The C API's `ed_canopy_two_stream` takes the ground's albedo, `ground_albedo_vis` and
  `ground_albedo_nir`, after `wai`, and `edmore.canopy.Canopy.radiation` takes `ground_albedo=(vis,
  nir)`: the caller's ground, no longer the configuration's bare soil. The daily, monthly and yearly
  files carry `mean_litter_cover_py` by default. (#107)
- `[ground_surface_layer.water]`'s `fresh_density`, `conductivity_at_fresh` and the four snow albedos
  `albedo_{vis,nir}_{fresh,aged}` are removed and stop the run, naming what replaced them: new snow's
  density follows the air and the wind (`new_snow_density_*`), and snow's albedo its grains
  (`grain_*`). A state file holds the pack's layers and their grains (`surface_layer_grain_pa`); an
  older file's water layer is one layer of new snow's grains, which the first step lays out. (#111)
- The daily, monthly and yearly files carry three more polygon variables by default: the crowns' snow
  `mean_canopy_snow_py`, the vapour it gives `mean_canopy_sublimation_py` and what the wind unloads
  `mean_canopy_unload_py`; `mean_intercept_py` is now rain and snow. Switch them off in
  `[output].io_config`. (#112)
- `[fast].intercept_k` is removed and stops the run. Each PFT file needs `[pft].leaf_intercept_k`
  and `wood_intercept_k`, the rain and snow a unit of leaf and of wood area catches; run
  `scripts/prepare_input/pft_traits/pft_traits.py --pft-file <file>`, which computes them from the
  PFT's angles and clumping, and paste its two lines. The shipped PFT files carry them.
  calibrate_fast's registry no longer has `intercept_k`. (#114)
- The daily, monthly and yearly files carry `mean_growth_water_py` by default, the soil water the
  slow step gives new tissue (below, Fixed); switch it off in `[output].io_config`. The slow ledger's
  report has a tenth phase, growth water. (#115)
- The diagnostic files gain the fast step's numerics counters (`mean_work_stage_unconverged_py` and
  ten more) and `mean_veg_surface_clamp_cut_py` / `_fill_py`; no existing variable changes. A copy
  of `ed_io_config.toml` made before this needs the new lines to set their tiers. (#117)
- `[run].dt_slow` must be a whole number of days (`"1d"`, `"7d"`); a sub-daily value such as `"12h"`
  stops the run. The calendar already advanced by whole days, so such a run was not what its
  configuration said. (#118)
- A state file holds the canopy air a start still owes its first window (`seed_canopy_air_py`), and
  with `[run].slow_on = false` it records `restructure_pending = "none"`: nothing runs a
  restructuring, so none is raised. A state file without `seed_canopy_air_py` still loads. (#118)
- State files gain the calendar day in progress and the last completed one: `day_open_seconds_py`,
  `tair_day_sum_si`, `tair_day_n_si`, and per cohort `light_hours_accum_co`, `pheno_temp_accum_co`,
  `light_hours_day_co`, `pheno_temp_day_co` and `predawn_psi_leaf_co`; a state file without them still
  loads (the last window's `dmax_psi_leaf_accum_co` becomes the predawn value, and the other sums start
  empty). A state file written at midnight holds an empty `dmax_psi_leaf_accum_co`. (#118)
- A state file written with `[output].enabled` holds the diagnostics' open periods and the records closed
  but not yet written, in groups named `output_<F|D|M|Y>_*`, and the files' time origin
  (`output_time_origin`); the file of a run's last step holds only the origin. A state file without them
  still loads, and a restart from it starts partial records as before. A run restarted from a state file
  into the folder of the run it continues continues that run's files instead of stopping at them; a file
  that cannot be continued still stops it, and the message names the condition that failed. Nothing needs
  doing: a run that is not a restart is unchanged. (#119)
- `[forcing].precip_all_snow_temp`, `precip_all_rain_temp` and `precip_wet_bulb_weight` are new optional
  keys for the rain/snow ramp; the defaults (272.16 K, 274.16 K, 0) are the values the code held, so
  nothing changes unless you set them. (#120)
- `[forcing].sw_partition = "logistic"` is a new choice, with the optional keys `kd_midpoint` (0.60) and
  `kd_slope` (9.0); nothing changes unless you choose it. (#120)
- `[pft].leaf_stomata_sides` is a new optional key, the leaf sides that carry stomata (1 to 2); the default, 1,
  is the value the code held, so nothing changes unless you set it. (#120)
- `[forcing].fpar_beam` and `fpar_diffuse` are new optional keys, the PAR shares of the beam and diffuse
  shortwave for `sw_partition = "clearidx"` or `"logistic"`; the defaults, 0.43 and 0.52, are the values the code held, so
  nothing changes unless you set them. They stop a run with another `sw_partition`. (#120)
- `[aerodynamics].z0m_ratio` and `d_ratio` are removed, and a configuration that sets either stops the run:
  a canopy's roughness length and displacement height come from its drag (`ed_canopy_flow_lib`), not from
  fixed shares of its height. Delete the two keys; a fitted `z0m_ratio` is not carried over, so refit the
  canopy-air coupling through `[pft].drag_coefficient`. Every example configuration that set one has it
  removed, and its committed results are not rerun. (#121)
- `[pft].drag_coefficient` is a new optional key, the drag coefficient of a PFT's leaves and wood (default
  0.2 each, ED2's `cdrag0`). `[aerodynamics].stress_ratio_dense` (0.320), `stress_ratio_rate` (15.1) and
  `roughness_sublayer` (0.193) are new optional keys, Massman (1997)'s constants as ED2 holds them. (#121)
- `[aerodynamics].cs_dense` is renamed `ground_eddy_scale` (0.004, the same value), and `ground_eddy_floor`
  (0, in m2/s; ED2's `kvwake` is 0.001), `prandtl_turbulent` (0.74) and `litter_roughness` (default
  `soil_rough`) are new optional keys. A configuration that sets `cs_dense` stops the run: rename the key.
  The run also stops if `ground_eddy_scale` and `ground_eddy_floor` are both 0. (#121)
- `[aerodynamics].snow_rough` and `soil_rough` mean the roughness of the ground the canopy stands on: the pack's
  and the soil's, by the pack's cover of the ground. A deep pack no longer buries the canopy's roughness by a
  burial fraction; the canopy stands on the pack's top. (#121)
- The reference output-selection file `ed_io_config.toml` is renamed `ed_config_io.toml`, to sit with
  `ed_config_main.toml` and `ed_config_pft.toml`, and `edmore --dump-io-config` writes the new name. Rename
  your own copy or point `[output].io_config` at it by its path; the keys are unchanged. The examples'
  output-selection files follow the same pattern: `io_config_regeneration.toml`, `io_config_inventory.toml`,
  `io_config_regrowth.toml` and `io_config_region.toml` are now `ed_config_io_<name>.toml`. (#124)
- The Python floor is 3.11 (`requires-python` was `>=3.9`, which the code never ran on), and `tomli` is no
  longer a dependency. `edmore.forcing.write_forcing_file` raises `ValueError`, not `SystemExit`, for a
  missing value or a wrong humidity set; the command-line tools still exit with the message. Calibrated files
  carry every digit of a fitted value (they were rounded to six), so a calibrated run reads the best trial's
  value. A calibration on a directory queue stops, naming the queue, when no task has finished for longer
  than the longest timeout plus a grace. (#124)
- A forcing file that cannot drive the run stops it at open, naming the cause, where it was read as if it
  could: a variable whose `units` attribute is missing or is not the unit the model reads (rain in mm/h, a
  temperature in degC), a `time:calendar` other than standard, Gregorian or proleptic Gregorian, a `Snowf`
  variable (`Rainf` is the total precipitation rate), and a run that ends after the file's last record (it
  was held to the last record for the rest of the run). Add the attributes, convert the file, or shorten
  the run. Files written by `forcing.write_forcing_file` carry the attributes. (#124)
- An `[init].init_mode` that is not 0, 1 or 2, a `[pft]` `leaf_angle_mean` or `wood_angle_mean` outside 0.09 to
  89.91 degrees (the beta fit moved it into that range), or a negative `growth_resp_factor` or
  `fineroot_turnover_rate` or a `retained_carbon_fraction` outside [0, 1] (the allocation read each as the
  nearest valid value) stops the run, naming the key and its value. Correct the value.
  (#124)
- State files record `state_format` (1). A file of a later format stops the run, and a file with none (written
  by v0.4.1 or an earlier beta) is read as before, with a message saying it has none. (#124)
- `mean_work_stack_vapour_held_py` is removed, and an IO configuration that names it stops the run: drop the name. (#125)
- The calibration tools stop where they filled in a missing input. A u* threshold table that lacks a year of the
  data (calibrate_fast) stops the run, naming the years, where the median filled it. The phenology step
  (`edmore.plant.pheno`) needs `temp_day`, `par_hours` and `doy` and stops, naming what is missing, where it took
  298.15 K and 12 h; only `predawn_leaf_psi` (0) and `hemis_north` (true) keep a default. calibrate_fast's CO2
  over years outside the CO2 file takes the file's nearest end year, as the model holds the end values, where it
  took the latest year of the file whenever no year matched. calibrate_phenology's undefined model value counts
  as the named `UNDEFINED_RESIDUAL` (10). calibrate_fast's Priestley-Taylor evaporation reads the model's
  saturation curve and its slope where it had its own Tetens formula, which moves the PET by about 1e-3 relative
  and so can move a drought-window selection: rerun a selection you rely on. (#129)
- A tree recruit now costs its whole plant at `min_recruit_height` (leaves, wood, fine roots, storage), not
  its aboveground biomass, so `[pft].recruit_carbon_efficiency` buys fewer recruits: 3.8 to 5.1 times fewer
  with example 05's BCI PFTs, 5.0 with example 04's BCI PFT, 6.3 to 10.5 with Palo Verde's and 10 to 13 with
  the reference PFT file. Refit `recruit_carbon_efficiency`, or multiply it by that ratio, to keep a run's
  parent-funded recruitment. (#134)
- State files are `state_format` 2: the canopy air is held per kilogram of dry air, as
  `cas_can_mixr_pa`, `cas_can_dry_enthalpy_pa` and `cas_dry_air_mass_pa`, where `cas_can_shv_pa`,
  `cas_can_enthalpy_pa` and the two `cas_air_*_capacity_pa` were. An earlier state file still loads and is
  converted exactly as it is read; a state file this version writes is not read by an earlier one. The
  outputs `mean_cas_shv_*` and `mean_cas_vpd_*` keep their names and units. (#134)
- `[run]` has three new keys, each defaulting to today's behaviour, so a config without them runs as before:
  `numerics_report` (false), `slow_ledger_level` (`"phases"`, or `"closure"`) and `state_check_every` (1). (#135)
- The diagnostic files store each variable in chunks of up to 512 records along time, not one record per
  chunk. Their variables and values are the same, and a site's files are up to 7 times smaller (less where
  its records are wide, and a file of a few dozen records or fewer can grow by up to 16 %); a script that
  reads one record at a time now decompresses the chunk that holds it, while reading a time series is
  faster. A run that continues an existing file keeps that file's chunks. (#141)

### Answer changes

- The latent heat flux (`mean_le_pa`, `mean_le_py`) rises by 13 % on average (January 2021: 16.6 to
  18.8 W/m2), and by at most 3.2 W/m2 on a day, in the region test's synthetic January-February
  2021 run, where the canopy air is mostly below freezing and the vapour takes the latent heat of
  sublimation. At the warm BCI site, LE declined by about 2.5 % (66.87 W/m2 to 65.12 W/m2 for
  calibrated runs). The energy budget's outflows (`mean_outflow_enth_py`) change by the same amount,
  but in the opposite direction, so the energy residual is unchanged. Evapotranspiration and the
  model state are bit for bit. (#49)
- Saturation vapour pressure follows Ambaum (2020) instead of Bolton and Magnus. In the region
  test's synthetic January-February 2021 run the latent heat flux (`mean_le_pa`) and
  evapotranspiration (`mean_et_pa`) rise by 0.22 % on average (at most 0.09 W/m2 on a day), the snow
  water equivalent falls by 0.16 %, and the sensible heat flux, canopy air specific humidity and VPD
  change by 0.052 % or less. (#51)
- The leaf and wood boundary-layer conductances combine the forced and free Nusselt numbers as the
  cube root of the sum of their cubes (Churchill 1977), not their sum. `leaf_gbh`, `leaf_gbw`,
  `wood_gbh` and `wood_gbw` fall wherever both terms are non-zero: for a leaf 10 K above the canopy
  air at 20 °C, by 29 % at 0.5 m/s and 15 % at 3 m/s (wood: 24 % and 12 %); isothermal elements are
  unchanged. (#54)
- The canopy air uses its own density, its temperature and humidity at the pressure of its top; the
  forcing's pressure moves to that top along its temperature's dry adiabat, from the ground for a
  tower and from the zero plane for a reanalysis; a tower's humidity is converted at its sensor's
  pressure. BCI (example 04, default/calibrated): LE +0.12/−0.05 %, H −0.18/−0.03 %, GPP
  −0.10/−0.13 %; Palo Verde (example 05, ERA5-Land): LE +0.21 %, H −0.24 %, ET +2.1 mm/yr. (#65)
- The canopy-air Newton of each ESDIRK2 stage keeps its forward-difference source slopes over a
  patch's day and takes fresh ones only when it holds none or a step converges poorly, so a stage
  evaluates the surface about 45 % less often: the fast loop runs 10–14 % faster (BCI August −10 %,
  March −14 %; example 06 region 06 −14 % on 40 threads). Results move within the Newton's
  tolerance: at BCI (example 04) the five-year mean GPP, LE, H and ET by less than 1e-5 relative, in
  the region test's January–February run LE and snow water equivalent by about 1e-4. (#76)
- The irradiance above the atmosphere follows the Earth–Sun distance (about ±3.3 % over the year)
  in the clearness index, the Erbs and Weiss–Norman shortwave partitions, the longwave synthesis and
  the slope beam cap. Total shortwave is unchanged; its beam/diffuse and PAR/NIR split shift with
  the season. BCI (example 04, default/calibrated): LE +0.03/+0.04 %, GPP +0.04/+0.04 %; Palo Verde
  (ERA5-Land inventory check): LE +0.07 %, GPP +0.06 %. A passthrough partition with longwave from
  file is bit for bit. (#79)
- A forcing record's humidity is held to saturation whatever its kind (relative humidity, dewpoint
  or specific humidity) and whether the terrain lapse is on or off, and the terrain lapse takes the
  relative humidity at the humidity sensor's pressure at both ends. The pressure lapses (the terrain
  lapse, the lift to the canopy-air top, a tower's sensor height) and the air density use the gas
  constant of moist air. BCI (example 04) and Palo Verde (ERA5-Land): the means move by less than
  1e-4 relative (Palo Verde LE −0.003 %). (#80)
- ERA5-Land's longwave, a mean over the hour ending at each stamp, is centred at the stamps, from the
  archive and in the files `make_forcing_file.py` cuts alike; it acted half an hour late. Every
  ERA5-Land run moves at the sub-daily scale (Palo Verde: hourly longwave by up to 10 W/m2, LE
  −0.11 %, H +0.14 %, GPP −0.03 %); tower runs are bit for bit. (#81)
- Rubisco's Michaelis constants Kc and Ko, partial pressures, become mole fractions over the dry-air
  pressure P − e, the basis of the canopy air's CO2 and O2, instead of over P (and the C4 PEP slope
  likewise); the Rubisco-limited rate was about 1.3–1.5 % high in humid air. BCI (example 04,
  default/calibrated): GPP −0.45/−0.54 %, LE −0.28/−0.38 %; Palo Verde (ERA5-Land): GPP −0.36 %,
  LE −0.13 %. (#82)
- The leaves' stomatal and boundary-layer conductances convert between mol m⁻² s⁻¹ and m s⁻¹ at the
  canopy air's temperature, the air the flux uses, not the leaf's; and every sensible flux into the
  canopy air, the reported H included, uses the canopy air's own specific heat, (1 − q) c_p,d +
  q c_p,v, not the dry one. BCI (example 04, default/calibrated): H +1.86/+1.82 % (mostly the moist
  c_p in the reported split; `mean_outflow_enth_py` moves the other way), LE −0.23/−0.25 %; Palo
  Verde (ERA5-Land): H +1.42 %, LE −0.07 %. (#83)
- The wood intercepts the beam with its own angle distribution, 75° ± 20° by default (unpublished TLS
  data), and leaves and wood share the beam by the area each shows the sun, not by their areas: steep
  wood passes more of a high sun and less of a low one, most visibly in a leafless canopy. BCI (example
  04, calibrated, August 2012 to July 2013): GPP +0.26 %, LE +0.46 %, H +0.03 %, upwelling shortwave
  −1.0 %. Examples 03–06 are not rerun. (#84)
- The phenology temperature cue reads the canopy air around each cohort (its patch's canopy-air
  temperature, the day's mean) instead of the site's air temperature above the canopy; the light cue
  already read each cohort's own top. At Harvard Forest (example 04's tower forcing, the frozen stand,
  example 02's broadleaf parameters, 2019–2021) the broadleaf canopy's half-green and half-fallen days
  move by under a day above 10 m and by up to 2.7 days below it. The region test's January–February
  run is bit for bit: its canopy air stays below the warmth base. (#88)
- Every PFT's Vcmax, Jmax and TPU fall away near freezing on the leaf's own temperature (ED2's
  low-temperature limit; the optional `[pft]` keys `capacity_low_temp` and `capacity_low_temp_slope`,
  default 4.7 °C and 0.4 K⁻¹). At Harvard Forest the conifers' sunny-hour GPP in January falls from
  2.05 to 0.38 µmol m⁻² s⁻¹ (tower 0.01), and December–February's NEE turns from a sink to a source;
  BCI moves by about 0.1 % or less. (#91)
- The wood-to-leaf conductance is the sapwood's and the leaves' in series, without ED2's path factor 1.5.
  At BCI the stand's conductance is about unchanged: the top tree's midday leaf water potential rises by
  0.07–0.15 MPa, and GPP, LE and H move by under 0.1 %. At Harvard Forest the broadleaves' midday potential
  falls by 0.13–0.24 MPa in the August 2022 drought and their assimilation by up to 1.6 µmol m⁻² s⁻¹ on
  1–4 September; the six-year means move by under 0.1 %. (#93)
- The cull removes a cohort whose carbon in all four pools, not its aboveground biomass, is below
  `min_cohort_carbon`, so a dying cohort leaves a little later. Frozen stands are bit for bit (example
  04's BCI and Harvard runs, Palo Verde's inventory). Example 03 first moves in 1990 (from the census) and
  in year 138 (from bare ground), its biomass by at most 0.03 % and 0.3 % and its stems by 0.9 % and 1.4 %.
  (#95)
- A dormant canopy (flush rate at most 10⁻⁶ day⁻¹) does not flush: a bare canopy stays bare until its
  flush starts, instead of growing leaves too few to count, whose temperature a leafless grass ran to a
  NaN. Harvard's means move in the fifth digit and its LAI by at most 1.4·10⁻⁴; BCI is bit for bit. With the
  cull, Palo Verde's 150-year regrowth ends with 1.6 % more biomass and 2.1 % more LAI (7.57 to 7.69 kgC
  m⁻², 4.85 to 4.95). (#95)
- A plant is one individual: a tree with several stems is one plant at the diameter of their summed basal
  area, $`\sqrt{\sum_i D_i^2}`$, as `make_census.py` now lumps a stem table. Harvard's stand (examples 04 and
  07) is 10,014 trees from 12,075 stems at the same 41.6 m² ha⁻¹: its allometric LAI falls 2.7 %, its AGB
  rises 2.4 % and its biomass mortality falls from 0.82 to 0.72 % yr⁻¹. BCI's tree tables keep each tree's
  main stem (the tool warns). (#99)
- The ground has surface layers, top down: one water layer, snow, ice and ponded water together, then the
  litter, the above-ground metabolic litter pool's dry matter (docs/science/ground_surface_layers.md). Each
  layer has its own temperature, and their energies are solved together over the soil top, each emitting and
  exchanging at its own; a layer's heat to the one below crosses its whole depth. The litter is a node of
  the soil-plant water network on its material's retention curve, and every store on the ground evaporates
  through its own dried top and one shared aerodynamic leg. The pond is the water layer's free water and
  freezes in it; the canopy intercepts rain only, its snowfall passing to the ground; a pack buries the
  crowns it reaches; and the above-ground litter decays at the litter's temperature and moisture. Litter is
  on by default, so every run with litter pools moves. Example 04's first year at its default parameters,
  beta against this release with gfortran: BCI LE 77.8 to 76.6 and H 62.2 to 63.3 W/m² (GPP −0.1 %); Harvard
  LE 53.9 to 57.8 and H 35.8 to 32.6 W/m² (GPP −1.5 %; with #99's census); Tonzi LE 41.4 to 42.7, H 46.2 to
  47.4 and net radiation 84.2 to 86.3 W/m² (GPP −1.1 %). Examples 02 (its Harvard stand), 04, 05 and 07 are
  refit and rerun on this release; their READMEs give the results. (#100)
- A soil's solids conduct heat by their quartz content, the geometric mean of quartz (7.7 W m⁻¹ K⁻¹)
  and the other minerals (2.0), with the quartz taken as the sand and silt and clay counting with the
  other minerals (Johansen 1975; Peters-Lidard et al. 1998; docs/science/soil_biophysics.md eq. (9)).
  CLM5's arithmetic mean of sand and clay left silt out and gave a loam of 45 % sand 7.0 W m⁻¹ K⁻¹,
  where this gives 3.7. It applies where the soil comes from the maps: over example 06's 983 cells the
  solids' conductivity falls from a median of 5.6 to 3.1 W m⁻¹ K⁻¹. Sites with their own `[soil]` keys,
  example 04's among them, do not move. (#100)
- Frozen ground and the water solve. A frozen soil layer's roots take up no water, and its ice
  supplies the water drawn out of it; the top layer's evaporation stops at its residual. The
  soil-plant water solve treats its small and inert stores by one rule (docs/science/soil_plant_water.md
  §3): a store that relaxes within the sub-step is solved on its own and eliminated, a group the solve
  cannot see is detached, a cohort's leaves are classified as the soil's stores are, and a sub-step
  that fails holds out its worst store rather than committing an unconverged state. A tundra column's
  freeze-up and spring, which forced sub-steps through or ended a run in NaN, now solve. Example 04's
  first year moves with the surface layers above. (#100)
- The soil water faces are Kirchhoff half-cells (docs/science/soil_biophysics.md eqs. (3)–(4)): each
  side of a face conducts as its own node's material, two materials in series, exact for steady flow
  but for gravity's part. ED2's geometric mean gave a thin litter over clay about 2,000 times the series
  flow. An empty pond's head is the ground's spare capacity; frozen ground takes no more than it
  conducts. Example 04's first year against the previous faces, gfortran: LE +1.8 % (BCI), +2.1 %
  (Harvard), +8.1 % (Tonzi, most of it from October to December); H −1.9, −2.9, −4.5 %; GPP +0.03,
  −0.14, +5.2 %. (#100)
- A patch mix (patch fusion, a treefall gap) follows one rule: it mixes what is stored and conserved,
  each on the weight that conserves it, and reads what those amounts imply off them afterwards
  (docs/science/coupled_biophysics.md, "Mixing two patches"). A gap now takes its share of the shed
  water and the CO₂ its donors are still owed, which had been lost; the canopy air's CO₂ mixes on the
  dry air's moles; the snow's matrix follows its ice when litter water spills into it. (#105)
- The litter layer follows its pool after a treefall gap and patch fusion too, not a day later, and
  falling litter enters it at its tissue's temperature: leaves, fruit and seed at the leaf
  temperature, wood and its storage at the wood temperature (docs/science/ground_surface_layers.md
  §5). With the mixing rule above, example 04's first year moves its yearly means by 2e-5 relative or
  less; its largest hourly changes are 3e-3 in LE and, in one hour, 2e-2 in NEE, at Tonzi. (#105)
- The litter covers the ground by its mass, 1 − exp(−Ω A_m M) with the pieces' area per mass A_m and
  clumping Ω (`[ground_surface_layer.litter].area_per_mass`, `clumping`), and the bare soil takes its
  radiation and exchanges heat and vapour over the share the litter and the water layer leave
  (docs/science/ground_surface_layers.md, "The ground's radiation"). The litter has its own albedo
  (CLM5's dead tree material) and emissivity, and the bare soil's albedo brightens as it dries. Example
  04's first year at its default parameters, beta against this release with gfortran: Tonzi net
  radiation 87.2 to 86.6, H 45.2 to 44.9 and LE 46.2 to 45.8 W/m² (GPP +0.8 %); Harvard H 31.3 to 31.6
  and LE 59.3 to 58.7 W/m²; BCI within 0.3 W/m². Examples 02, 04, 05 and 07 are refit and rerun on
  this release; their READMEs give the results. (#107)
- The snow pack's layers, new snow's density, settling and grains (below, Added) move example 04's
  snow sites, against beta with gfortran. At Toolik snow's February-April albedo rises from 0.77-0.78
  to 0.79-0.84 (the tower's 0.70-0.80), peak SWE moves by -0.4 to +4.6 kg/m2 and melt-out 0 to 4 days
  earlier; the years' net radiation moves by -1.5 to +0.8 W/m2, H by -1.7 to +0.3 and LE by -0.5 to
  +0.4. Harvard's lighter pack peaks at 0.32 m against 0.24 (LE +0.2, H -0.4 W/m2); BCI is bit for
  bit and Tonzi moves at 1e-7. (#111)
- Snow in the crowns (below, Added) moves example 04's sites, against #111 with gfortran. At Harvard
  (2020-2021, the broadleaves bare in winter) the crowns sublimate 28 of a winter's 137 mm of snow:
  LE rises from 53.2 to 55.1 W/m2, by 5 to 9 in December-February, H falls from 38.7 to 37.1 and the
  ground's pack peaks at 50 kg/m2 against 66. At Toolik LE, H and net radiation move by under 0.1 W/m2
  and peak SWE by under 1 kg/m2; BCI and Tonzi, without snow, by under 0.02 W/m2. (#112)
- The ground's exchange under the canopy (below, Fixed) moves example 04's sites, against #112 with
  gfortran. At Harvard (2020-2021) LE on December-February hours with snow on the ground and none in
  the crowns falls from 40.0 to 28.8 W/m2 (tower 6.9), and the pack lies 96 and 99 days against 64 and
  91 (the pillow's 100 and 102); the years' LE falls from 55.1 to 53.2 W/m2. Toolik moves by under
  0.05 W/m2, and Tonzi's and BCI's LE by -0.2 and -0.3. (#113)
- Each PFT's interception extinction (below, Changed) moves example 04's sites little, against beta
  with gfortran: a canopy dense enough to fill its capacity catches the same. Tonzi's crowns catch
  69.8 mm of rain a year against 73.9 (LE -0.11 W/m2) and Toolik's 14.6 against 16.8 (LE -0.03).
  Harvard's catch 134.4 against 132.6 (2020-2021) and sublimate 28.4 mm of a winter's snow against
  27.6 (LE +0.12 W/m2); BCI's move by under 0.1 mm. (#114)
- New tissue taking its water from the soil (below, Fixed) moves example 04's sites little, against
  beta with gfortran. #102's Toolik case (2019-2024) has no unconverged soil-water solve against 460
  (ifx 473), 351 of which held its water still to the end of a fast step; its transpiration rises
  by 0.18 % and LE by 0.01 W/m2. BCI's root uptake falls to its transpiration (1.8751 to 1.8725
  mm/d), its new tissue taking 0.98 kg/m2 a year from the soil; its fluxes, Harvard's and Tonzi's
  move by under 0.01 %. (#115)
- `[demography].recruitment_on = false` no longer lets the recruit pool grow. The carbon the parents
  give their recruits leaves the stand as frozen growth carbon, the way a frozen stand's does
  (`demography_on = false`), the seed rain is not credited, and the pool stays as it was; before, the
  pool filled for ever and the carbon sat in it. The trees, the fluxes and the soil do not change (nothing
  read the pool), and with `recruitment_on = true` every result is bit for bit. What moves in a run with
  it off, example 05's inventory run: the recruitment density flux (`mean_nplant_recruit_*`, zero now), the frozen
  growth carbon (`mean_frozen_growth_carbon_*`, the recruits' share now), the state file's
  `recruit_pool_pa` (constant) and the slow ledger's carbon out. (#118)
- The phenology and the thermal acclimation read calendar days. The fast loop closes the day at each
  UTC midnight, whatever `dt_slow` is, and the slow step reads the last completed day: a one-day step
  reads the day its own window completed, a longer step the mean temperature and light of the days
  each cohort saw complete (a cohort born mid-step, the days after its birth) and the latest predawn
  leaf potential. A PFT with a water cue
  (`CUE_WATER` in its phenology masks) used to read the predawn potential of the window before the
  step; it reads its own window's, one day earlier. With `dt_slow = "1d"` and no water cue every
  result is bit for bit (the harness: 2926 variables identical, 0 differing, apart from the state
  files' empty `dmax_psi_leaf_accum_co`, which holds the running maximum of the day in progress, and
  an empty one at midnight). In a six-day run of the synthetic-forcing test with every PFT given a
  water cue and a turgor-loss point near 0, the shed tendency of day 6 is 0.00589 against 0.00559,
  the flush tendency, GPP and the energy fluxes agree to the fifth digit and net ecosystem exchange
  differs by 0.015 % on day 3. (#118)
- With `[leaf_physiology].thermal_acclimation = true`, the site growth temperature
  (`t_growth_avg`, in the output and the state file) is one step earlier: it takes a step's daily
  mean air temperature at that step's end, and used to take it at the next step's start. The
  trajectory is bit for bit. A restart of such a run now continues exactly as the run that wrote
  its state; it used to start its first window on the un-acclimated leaf table and miss one update
  of the running mean, a difference that decayed over the acclimation window. (#118)
- A run with `[run].slow_on = false` does not repeat the last slow step's growth respiration and shed
  water every window: what a state file owes is dropped when the run starts, and the fast loop's own
  tissue-water settle is still delivered. Net ecosystem exchange in such runs (the `calibrate_fast`
  trials) falls by the growth respiration the state file carried, 0.14 to 2.5 umol m-2 s-1 in the
  state files of 151 calibration chains; the shed water was at most 0.004 mm/day, and latent heat,
  sensible heat and GPP barely move. Runs with both tiers on, and with the fast loop off, are bit for
  bit.
  (#118)
- With `[leaf_physiology].use_boundary_layer = true`, the stomatal laws read the vapour deficit at the leaf
  surface, D_s = D g_b / (g_s + g_b), in place of the canopy air's: Leuning's and Medlyn's deficit, and
  Katul's water cost. Stomatal laws are defined on leaf-surface conditions, as the CO2 they read already
  was. The explicit laws find g_s from the deficit it sets (a bracketed solve inside each trial of the
  leaf's Ci solve); with the boundary layer off, every result is bit for bit. No shipped configuration
  turns it on. What moves is stated in the pull request. (#120)
- Every leaf's evaporating sites hold Kelvin's humidity, h_L = exp(g psi_L / (R_v T_L)) of saturation, in the
  energy balance's dry latent pathway (transpiration through the stomata): the leaf's transpiration demand
  falls as its potential does, by 1.4 % at -2 MPa and 2.8 % at -4 MPa of the saturation vapour pressure,
  and a leaf drier than the air takes vapour up. Only a leaf without stomata, a moss, held it before.
  Water on the leaf's surface still evaporates at saturation, and the stomatal laws still read the
  deficit on e_sat, whose fitted g1 and D0 it would re-tune. A moss's results are bit for bit.
  There is no switch. (#120)
- The surface layer solves each patch from its own displacement to the forcing's heights, $z_m - d$ for the
  wind and $z_T - d$ for the temperature and humidity, instead of from the patch's canopy-air top: an
  open-terrain wind is taken at its blending height with the gridded temperature and humidity (potential
  temperature and humidity conserved), a tower's sensor stays at its own height for every patch, and a
  sensor below a patch's canopy-air top is moved up to it along the neutral log profile. The canopy-air top
  stays the capacity and the temperature reference, and the wind the snow laws read is still the one at it.
  (#121)
- The ground's conductance to the canopy air is one equation for any canopy, in series: the ground's sublayer
  (CLM5's soil coefficient, summed over the pack, litter and soil by their exposed shares, each over its own
  roughness), then the air above it, under an eddy diffusivity that follows the canopy's wind and has a floor.
  It replaces the blend of the bare-soil and dense-canopy values by the open fraction exp(-(LAI + WAI)), which
  is removed; the stability factor acts on the air's resistance alone. Bare ground, and a vanishing plant
  area, keep CLM5's bare-soil conductance. In the harness run (one cohort, three June days) the ground
  conductance doubles (0.0106 to 0.0228 m/s), the ground's evaporation rises 44 %, LE +5.9 %, H -18 %, the
  ground's sensible heat goes from +1.4 to -3.7 W m-2 and the ground's top is 0.19 K cooler. (#121)
- A canopy's roughness length, displacement height and in-canopy winds come from its drag, as ED2's
  `icanturb = 2` takes them (Massman 1997): each cohort's drag coefficient times its leaf and wood area,
  spread over its crown, gives the stress ratio u*/u_h, and the wind profile it gives sets the displacement
  and the roughness. They replace the fixed 0.13 h and 0.63 h and the per-layer exponential extinction. The
  canopy stands on the pack's top, in place of the burial fraction that blended its roughness toward the snow's;
  a patch without plants has the roughness 1.21 z0g, with the displacement at the pack's top. In the
  harness run (a one-cohort stand, three June days, gfortran): u* -0.5 %, H +22 % (22.3 to 27.1 W m-2), LE
  -4.8 %, GPP +0.14 %, the ground's sensible heat -8.8 %, canopy-air temperature +0.03 K, ground top
  temperature +0.02 K. (#121)
- The evaporation of the leaves' and wood's surface water is held to the water the surface holds by a
  smooth law, $E = S(1 - e^{-d/S})$ for a demand $d$ and a supply $S$ (`supply_limit`), applied to the wet
  latent pathway inside the energy balance, so the tissue's temperature and the canopy air's Newton
  solve see the limited flux and its slope. It replaces the cap that scaled the surface-water
  conductance between the two solves of the step. It has no parameter. (#123)
- A surface-water pathway's evaporation over the step is the supply-limited law applied to the demand's line at
  the step's mean temperature, not to its tangent at the canopy air's, which left the supply by the line's
  curvature and drove the surface water below zero, 0.15 mm per year of water filled in at the tropical forest site and
  0.02 at the temperate one. The surface water now ends the step non-negative up to round-off, so the update's
  fill is removed and a surface below zero by more than round-off stops the run, naming the cohort and its
  amounts (`check_surface_water`); `mean_veg_surface_clamp_fill_py` and the water and enthalpy terms it
  carried in the whole-column budgets are removed. Upgrading: drop `mean_veg_surface_clamp_fill_py` from an IO
  configuration. (#123)
- The surface water above a capacity drips to the ground and no longer leaves the column. The update used
  to cut what dew left above the capacities and book it as water and energy exported by the whole
  column, 1.4 to 2.1 mm per year at the forest sites; the water now stays on its surface to the step's end and drips
  at the next step's capture, the drip law already there (`intercept_cohort`), carrying the energy its tissue
  holds for it, so the whole-water and whole-energy budgets carry no term for it. `mean_veg_surface_overflow_py` and
  `mean_veg_surface_clamp_cut_py` are replaced by `mean_veg_surface_drip_py`, the water that dripped, which is
  inside the throughfall and not a budget term. Upgrading: rename the two removed names in an IO
  configuration to the new one. (#123)
- A node of the ground surface stack gives its live vapour as the saturating flux of the water it holds
  over the step, $E = S(1 - e^{-d/S})$ (`supply_limit`), instead of the full saturation flux cut at the
  water that empties it, so the vapour goes to zero smoothly as the node empties and its slope enters the stack's
  Jacobian. The closed-form test of a cold pack's root asserts the limited linearisation. (#123)
- ESDIRK2's third stage is evaluated at the canopy air extrapolated in the logarithm of the humidity and of
  the temperature instead of a straight line clamped to a physical range, so the extrapolation is
  positive by construction. It equals the straight line to second order in the stage's relative change, so
  results move by that second-order term, a median of 5e-7 in a variable's relative change over a week of the
  synthetic test run and at most 1e-3; `mean_work_clamp_stage_py` counts, for ESDIRK2, the evaluations with no
  logarithm to form. RK45's stage clamp is unchanged. (#123)
- The line search of the canopy air's stage Newton judges a step by the two residuals each over its
  tolerance, not in their own units. The enthalpy residual (W/m2) outweighed the humidity's (kg/m2/s) by about six
  orders, so a step that moved the humidity toward its balance was refused for the enthalpy's round-off and the
  solve stopped at its cap of evaluations with the humidity unsolved: every unconverged stage of the temperate
  site's calibrated run was a humidity one. The supply-limited evaporation had raised their number by half; with
  the scaled merit that rise is gone and the base's own count falls by a third. No tolerance or cap changes. (#123)
- Stem and fine-root maintenance respiration follow `[leaf_physiology].temp_response_form`, as leaf
  respiration does: with `"arrhenius"` they now use the Arrhenius response where they used the peaked one.
  Under the default `"peaked"` nothing changes. (#124)
- The ground stack's live vapour is solved on its supply curve, not on its tangent at the start temperature: where
  Newton ends, each tangent is compared with the curve and retaken there until they agree, so the vapour never
  passes the water a node holds and the hold that cut it there (`mean_work_stack_vapour_held_py`, removed) is
  gone. A stack Newton that does not converge still falls to the sweeps, counted in `_stack_fallback_py`. Four tower
  sites, 5 to 10 years: the hold fired 170 to 490 times a year and the fallbacks stay at 0; mean LE moves by under
  0.1 % (Toolik, -0.07 %), GPP not at all; the stack's Newton iterations rise by 0 to 50 %, the wall time by under
  2 %. (#125)
- A leaf's surface holds no more vapour than saturation at its temperature. Where the stomata and the boundary
  layer in series would put it above, the dry share of the leaf sits on a saturated surface: the boundary layer
  carries the dew, the stomata carry rho g_s q_sat (h - 1) from the surface to the leaf's sites (Kelvin's humidity
  h: an uptake while the water potential is below zero, nothing at zero, an outflow above it) and the rest of the
  dew wets the surface, with its latent heat in the leaf's balance. The two fluxes agree where the surface just
  reaches saturation, and the edge is rounded over a flux width so the canopy air's Newton solve meets no corner
  (`leaf_gas_exchange.md` section 3.5). Before, a cold leaf in humid air got its dew only on its wetted share and
  took the rest of the inward vapour through the stomata with no limit, so a grass leaf filled past saturation at
  night, to water potentials of +0.26 MPa, and its wood after it. Four tower sites, 5 to 10 years, ifx, 8 threads:
  the cohort-days with a leaf potential above zero fall from 409 (Tonzi) and 76 (Toolik) to 0 and 4 (none above
  1e-3 MPa) and those of wood above 1e-3 MPa from 1536, 349 and 437 (Tonzi, Harvard, Toolik) to 0, at the
  temperate site the wood's remaining potential being at most 5e-4 MPa; the tropical site's wood (up to 0.007 MPa,
  leaf-independent) does not move. Leaf dew is 8.4, 4.4, 3.0 and 5.7 mm/yr (Tonzi, Harvard, Toolik, BCI) and the
  stomata's uptake from it 0.007, 0.002, 0.65 and 0.002 mm/yr. Night transpiration into the leaf (negative
  hours) falls from 7544 to 1114 hours at Tonzi. Mean LE moves by 0.17, 0.05, 0.16 and 0.00 %, GPP by -0.37, -0.01,
  +0.52 and +0.01 % (Tonzi, Harvard, Toolik, BCI), the ledgers close as before (worst whole-energy residual
  under 8e-6 J/m2 per check, no failure), and the water network's Newton iterations per fast step change by 0 %
  (Harvard, BCI) to 4 % (Toolik). (#126)
- A flux tower's sensor (`[forcing].height_above = "ground"`) stands a fixed height above the site's mean zero
  plane, and every patch takes the measured wind, temperature and humidity at that offset above its own zero
  plane, as `"zero_plane"` heights always did, so a patch much taller than the site's mean no longer takes the
  wind of a sensor near its crown up its own log profile. A site whose patches share one displacement is as
  before, and `"zero_plane"` is bit for bit (heights above the zero plane, three harness scenarios, gfortran and
  ifx). When the stand outgrows the sensor the floor of 2 z0 holds, the new `mean_work_aero_ref_floor_py` counts
  the steps and one warning names the declaration `"zero_plane"` for a tower over a different stand. Four tower
  sites, 5 to 10 years, ifx, 8 threads: at the tropical site (34 % of its area has a canopy-air top above the
  41 m sensor) the site's u* over the tower's falls from 1.66 to 1.32, the night u* bias from +0.33 to +0.16 m/s
  and the day bias from +0.35 to +0.17 m/s, the u*/U of patches above 36 m from 0.44 to 0.22 and of patches under
  15 m rises from 0.14 to 0.20; mean H moves by -0.6 %, LE by +0.2 %, GPP by -0.5 %, net radiation by -0.3 %
  and the radiometric temperature bias from -1.66 to -1.60 K. Mean u* moves by +0.002 m/s at the temperate forest
  (Harvard), -0.016 m/s at the savanna (Tonzi, where the night bias goes from -0.017 to -0.033 m/s) and not at
  the tundra (Toolik). The ledgers close as before, wall time does not change (alone on a node, 379 to 378 s at
  the tropical site), and the output is the same at 1 and 8 threads. (#127)
- Example 04's Harvard and Toolik sites are refitted on the v0.5 physics. Harvard's conifers take
  `leaf_stomata_sides = 2` and its fit takes `drag_coefficient` where it took the roughness ratio. Calibrated
  GPP, LE and H at Harvard: 5.16, 45.9 and 49.5 (were 5.08, 44.7 and 51.6); Toolik's calibrated GPP is 0.75
  (was 0.76). BCI's and Tonzi's refits are not adopted (BCI's fails its validation; Tonzi's summer GPP is 1.6
  times the tower's), so both keep their earlier fits. `calibrate_fast` now finds the model's default of a
  per-PFT key the PFT file leaves out and writes it for every PFT. (#128)
- The water's specific energy has one definition (`ed_therm_lib`), where the surface stack held a copy beside its
  callers, and the RK45 stage and the backward-Euler stage fill their canopy-air and surface ledger rates in one
  routine (`canopy_air_bflux`). The results move at round-off under ifx and not under gfortran: in a 30-day run
  at the temperate forest site (Harvard) the largest relative change is 1e-5 (GPP 7e-6, H 7e-6, LE 5e-7), and the
  tundra, savanna and tropical forest sites and all four test scenarios, the default and RK45, with a zero plane
  and without, are bit-identical. (#129)
- Every example is rerun on the newest v0.5 code, with the physics of #134 and the performance plan; their
  READMEs quote the new results. Example 01's A_net maximum is 21.1 (was 21.3) for *F. insipida* and 7.5 (was
  7.6) for *G. madruno*; example 03's stands move by under 1 %. Example 04's H is lower at every tower, the
  canopy air now counted per kg of dry air (#134), while LE and net radiation move by 1 W/m² or less: the
  default and calibrated H are 69.1 and 81.7 W/m² at BCI (were 77.5 and 88.8), 39.3 and 44.9 at Harvard (were
  44.6 and 49.5) and 52.0 and 61.1 at Tonzi (were 54.7 and 63.4), and the default's summer H at Toolik is 40.7
  (was 45.1); BCI's default H is now 5 % below its closure-corrected target, and Harvard's calibrated summer H
  7 W/m² below its. Example 05's census check gives GPP 30.6 (was 31.2) and wood NPP 4.2 (was 4.4) MgC/ha/yr;
  at Barro Colorado the early PFT peaks at 10 MgC/ha in 1615, the mid PFT holds 93-96 % of the biomass from
  1650 (the early PFT held 68 % in 1650) and 2010's biomass is 118 MgC/ha against the census's 117; at Palo
  Verde 150 years give 72 MgC/ha and 462 trees of 10 cm and more (was 71 and 421), the evergreen PFT passing
  the soft-wooded deciduous one at 147 years. Example 02's part 1 is unchanged; part 2's Harvard fit, rerun
  with fresh coupled runs, lands within 4 % of each key's range of example 04's values for nine of its twelve
  keys and 12-26 % from them for the broadleaves' shed rate and the conifers' shed day length and needle loss
  through the season; example 04 keeps its values. Example 07's calibrated cost is 0.16 in 2019 and 0.20 in
  2021 (was 0.19), the sun's declination now Spencer's. Example 06 runs as nine regions in one leg (Changed);
  its median peak LAI is 7.1 (was 6.9) against MODIS's 5.4, its leaf cover follows MODIS's at r = 0.69 (was
  0.68), and a cell evaporates a median 68 % of its rain (was 74 %). Example 03's and example 05's
  `vital_rates.json` and `calibration.json` end with a newline. (#132)
- The leaves' supply limit, which keeps a drying leaf from losing its last water, acts on a loss only: it also
  scaled a demand below zero, the stomatal vapour uptake of a dry leaf or moss, so the drier the leaf the less it
  could take up. An uptake now passes whole (docs/science/soil_plant_water.md eq. (3)). At the tundra site
  (Toolik, January to September 2019) June-August GPP rises by 0.20 %, autotrophic respiration by 0.11 % and LE
  by 0.006 W m⁻² (at most 4.9 W m⁻² in an hour), and the ledgers close; at the tropical forest site (BCI, one
  year) the results move at round-off only, by at most 0.04 W m⁻² in LE after a year from a last-bit start.
  (#134)
- The solar declination follows Spencer's (1971) Fourier series, within 0.49° of the almanac's daily mean
  (0.34° rms over 2025-2028), where Cooper's (1969) one-term formula was up to 0.93° off (0.51° rms). A window-mean
  sun angle takes each sub-sample's declination and equation of time from its own UTC date, and the
  reconstruction of an end-stamped record anchors on the interval's start and its date, so a record at 00:00 UTC
  no longer averages the evening before on the new day's date. The flux-tower preparation mirrors both. In a
  year at the tropical forest site (BCI, August 2012 to July 2013) mean reflected shortwave moves by -0.09 % over
  the first five months and -0.02 % over the last seven, GPP by +0.05 % and +0.02 %, LE by +0.05 % and +0.01 %,
  and the year's ET by +0.03 %; an hour's reflected shortwave by at most 0.8 W/m2 and its LE by at most 1.8 W/m2.
  The per-sample date alone moves the site's sun by 1e-8 relative, as UTC midnight falls after its sunset; it
  matters where the sun is up then, from East Asia across the Pacific to Alaska. (#134)
- The parents and the seed rain pay for a recruit's whole plant, as for a grass or a moss and as in ED2: the
  carbon per recruit (c_min) was a tree's aboveground biomass, and the recruitment drew the rest of the founded
  sapling from outside the model. The recruitment now draws only heat and water, and the seed rain brings the
  whole plant. In a year at BCI from the 2010 census (example 04), where parents fund three quarters of the
  recruits, the recruitment falls from 0.045 to 0.017 plants m⁻² yr⁻¹, the carbon drawn at recruitment from
  1.2e-3 kgC m⁻² to 0, LAI by 0.03 % and GPP by 0.01 %. Example 05's BCI regrowth, 99.6 % seed rain, recruits
  0.3 % fewer over 1600-1660, with NPP within 0.1 % and the decades' AGB between -5.6 % and +0.9 % as the
  stand's trajectory drifts. A frozen stand (Toolik, example 04) is bit for bit. (#134)
- The reported sensible heat (`mean_h_py`) falls and the canopy air cools slightly, with the canopy air now
  counted per kilogram of dry air (see Fixed). In a year at the tropical forest site (BCI): H 72.5 to
  65.0 W/m2 (midday 277 to 255), LE 66.4 to 65.7 W/m2, net radiation +0.15 W/m2, GPP +0.2 %, canopy-air
  temperature -0.03 K, and the annual Rnet - H - LE from -7.7 to +0.5 W/m2. At the tundra site
  (January-September): H 2.7 to 0.8 W/m2 and LE 26.4 to 25.8 W/m2. Every flux-site fit predates this. (#134)
- Every tissue's and ground surface's net longwave is the two-stream's, at the start-of-step
  temperatures, for the whole fast step, as in ED2: the emission slope leaves their balances, and the
  reported upwelling longwave is the two-stream's own instead of carrying the change in emission
  within the step. At BCI the hourly `mean_lw_up_py` no longer swings (roughness 19 to 2.6 W/m2, a
  storm hour 327 to 488); yearly means move by 0.2 W/m2 or less (LE -0.21, H +0.12), GPP by -0.13 %.
  Costs and the dependence on `dt_fast`: `vegetation_energy_dynamics.md`, "The longwave is held over
  the step". (#134)
- The iterative solves stop where what reads them needs them to, and start nearer their answer. In the
  soil-plant water network, the head of a face between two materials starts from the one the last
  evaluation found at that face, and each step starts afresh. Its two halves' flows need agree only to
  a millionth, not 1e-10, because the face's flow folds in one more Newton step, so its error is second
  order in that mismatch. The pond's own balance is solved by Newton first: an empty pond's balance is a
  line in its head, solved in one step, where the bracket search's smallest step overshot it. Results
  move within the solvers' tolerances. At BCI (one year) the annual means of H, LE, net radiation, GPP,
  NEE, ET, runoff, upwelling longwave, canopy-air temperature and LAI move by less than 1e-6 relative.
  In region 06 over January and February, GPP, ET and runoff move by less than 3e-6. At Toolik, outside
  the snowmelt days, whose state flips under round-off, they move by less than 3e-4 relative (H, whose
  mean is near zero, by 3e-4 W/m2). The water network's thread time falls by 5 % at BCI, 15 % in region
  06 and 28 % at Toolik, and the fast step's by 2 %, 4 % and 13 %. With a texture per soil layer (BCI,
  seven layers), fast nodes' own balances were left unsolved 6.9 million times in a year and the water
  network took 91 % of the fast step. With each face started from its last head it takes 46 %, the
  unsolved balances fall to 28,000, and the year runs 4.3 times faster.
  In the march, a dry tissue's step response is read off its line in the canopy-air temperature: with no
  surface water and its transpiration held, a tissue's balance is linear in that temperature, so its lines
  are taken once a step, and every evaluation of either integrator reads a cohort whose wood and leaf are
  on them and whose leaf is below its dew edge there, which is the balance itself to round-off; any other
  cohort is relaxed as before. Each implicit stage's canopy-air Newton is held to a tenth of the march's
  error tolerance instead of 50 J/kg and 1e-6 kg/kg: at the defaults about 60 J/kg, and 4e-6 kg/kg in
  warm, moist air and 6e-7 in cold, dry air; a tighter `rtol` or `atol_scale` now tightens it too. A
  partly frozen layer's temperature is sought from its temperature at the step's start, in one or two
  iterations where it took several. Over the three, at BCI the annual means move by less than 2.2e-5
  relative (LE, ET and H; GPP 1.5e-6), in region 06 by less than 4e-6, and at Toolik outside the snowmelt
  days by less than 3e-5, except H and NEE, whose means are near zero (H by 5e-4 W/m2, NEE by 2.3e-4
  relative). The fast step's thread time falls by a further 7 % at BCI, 5 % in region 06 and 23 % at
  Toolik. (#140)
- The soil-plant water network balances each cohort on its own inside every trial of its Newton.
  Newton moves the pond, the porous layers and the soil layers; at each trial step, each cohort's wood
  and leaf balances, storage included, are solved together with the soil held, by a two-unknown Newton
  that starts from the network step's linear prediction for the cohort. The network's matrix at the
  balanced cohorts is the Jacobian of the soil's balances with the cohorts solved, so the answer is
  still the whole network's implicit Euler balance, to the same tolerances, and every cohort store
  stays in the error estimate. The woods' balances, behind most of the steps Newton's line search
  shortened, no longer turn it back: its backtracks fall from 1.7 to 0.7 per fast step at BCI and from
  17 to 3.7 at Toolik. The fast-leaf class is gone: every cohort's leaves take their curve's water at a
  sub-step's commit, their wood absorbing the slack (the post-hoc adjustment "leaves set to their
  curve", formerly "fast leaves set to their curve"), and the solver counts report the cohorts' own
  solves. The batch that took every cohort's sapflow together is removed; each cohort's is its own.
  Results move within the solvers' tolerances. At BCI (one year) the annual means of H, LE, net
  radiation, GPP, NEE, ET, runoff, upwelling longwave, canopy-air temperature, soil water and LAI move
  by less than 2e-7 relative, as they do with a texture per soil layer. In region 06 over January and
  February, GPP moves by 2e-5 and ET and runoff by less than 4e-6. At Toolik, outside the snowmelt days,
  NEE moves by 2e-4 relative, H (whose mean is near zero) by 2e-4 W/m2 and the others by less than
  2e-5. The water network's thread time falls by 1 % at BCI, 17 % with a texture per BCI soil layer,
  14 % in Palo Verde's inventory, 31 % in region 06 and 59 % at Toolik. Wall time falls by 3 % on
  BCI's ten wet days on one thread, 8 % in region 06 over January and February and 6 % to September,
  and 27 % at Toolik; over BCI's year on 40 threads it is unchanged. (#140)
- The water network's error filter no longer raises a sub-step's error (Fixed, below). Over five years of
  example 04, BCI's forced water sub-steps fall from 1 to 0 (default parameters) and from 3 to 0
  (calibrated); the core nodes held out for the rest of a step fall from 71 to 50 and from 75 to 44.
  Harvard's rejected sub-steps fall by 3 % and Toolik's by 8 %. ET moves by at most 0.02 mm/yr (990.01,
  840.37, 662.19 and 224.60 mm/yr before) and the mean fluxes by less than 0.01 W/m2. The largest hourly
  change in LE is 0.1 W/m2 at BCI and 2.7 at Harvard; at Toolik 0.2 % of hours move by more than 1 W/m2,
  all in the snowmelt of May and June (by up to 13 W/m2, over an evening in June 2024). The example
  outputs were not rerun for this change. (#143)

### Added

- Four output variables split evapotranspiration by where the vapour comes from:
  `mean_transp_py` (transpiration), `mean_veg_surface_evap_py` (evaporation of the water on the
  leaves' and wood's surfaces), `mean_ground_evap_py` (bare soil and snow) and `mean_dew_py`
  (condensation). ET is
  the first three less the dew. They are written daily, monthly and yearly by default, and hourly
  on request. Results are bit for bit. (#56)
- The water and energy budgets close from the output alone (docs/science/diagnostics.md §4, The
  budgets): every term the whole-column ledgers book is a variable, written daily, monthly and
  yearly by default. Water: `mean_shed_water_py`, `mean_veg_surface_overflow_py`, `mean_water_store_gain_py`,
  the paths inside the column (`mean_intercept_py`, `mean_throughfall_py`, `mean_infiltration_py`,
  `mean_snowmelt_py`, `mean_sublimation_py`), the stores (`mean_veg_surface_water_py`,
  `mean_soil_water_total_py`, `mean_plant_water_py`) and the leaves' wet fraction
  (`mean_wet_fraction_py`; per cohort `mean_wet_fraction_co`, off by default). Energy:
  `mean_heat_bottom_py`, the enthalpy the precipitation carries in and the outflows carry out
  (`mean_precip_enth_py`, `mean_outflow_enth_py`), the stores' gains (`mean_heat_gain_soil_py`,
  `mean_heat_gain_canopy_py`, `mean_heat_gain_surface_py`) and H by source (`mean_h_canopy_py`,
  `mean_h_ground_py`). A test closes both budgets from a run's files. (#56)
- Carbon and radiation: autotrophic respiration `mean_raut_py` ($`R_{eco} - R_{het}`$), the ecosystem's
  carbon `mean_eco_carbon_py` (vegetation plus soil), the leaves' absorbed PAR `mean_apar_py`, and
  patch evapotranspiration `mean_et_pa`. (#56)
- The mean diel cycle: `diel_<x>`, for every `mean_<x>` with a sub-daily value, is its mean at each
  time of day over a daily, monthly or yearly record (D and M on the cohort and patch axes), on a
  new `diel` axis with the coordinate `diel_hour`. New key `[output].diel_interval`: `"1 hour"`
  (default) to `"4 hours"`. Off by default; results are bit for bit (docs/science/diagnostics.md §4,
  The mean diel cycle). (#57)
- Per-patch ET sources and budget residuals, off by default: `mean_transp_pa`,
  `mean_veg_surface_evap_pa`, `mean_ground_evap_pa`, `mean_dew_pa`, `mean_resid_energy_pa` and
  `mean_resid_water_pa`. (#60)
- The canopy air's content change when its capacity (density times depth) moves between fast steps
  is booked as a budget term, `mean_budget_cas_cap_{energy,water,co2}_py` and `_pa`, so its stored
  amounts add up across steps. H, LE, NEE and the model state are unchanged. (#66)
- `edmore.canopy.Canopy.radiation` also returns `cohort_incid_vis`, the downwelling VIS at the top of
  each cohort's layer, what an upward-facing sensor there reads. (#85)
- Example 07, canopy radiation against NEON's PAR sensors at six heights and on the floor at Harvard
  Forest, leaf-off and leaf-on, with stands from the ForestGEO census and the foliage optics calibrated
  to the light below the crowns in 2019 and tested on 2021. (#85)
- A frozen stand (`[demography].demography_on = false`): the leaves follow the season on a fixed stand,
  for flux-tower biophysics or a spin-up. The wood and recruits the stand cannot build leave it as
  frozen growth carbon (`mean_frozen_growth_carbon_py`, `_co`, on request), and a census start is
  restructured whatever `demography_on` is (docs/science/demography.md §7). (#87)
- Each cohort's phenology cues as output, off by default: `mean_pheno_temp_co` [K], the daily-mean
  canopy air around it, and `mean_pheno_light_hours_co` [h/day], the hours of PAR at its top above
  `par_min`. (#88)
- The C API's `ed_phenology_run` and `edmore.plant.pheno.run`: the phenology kernel and leaf rule over
  many cohorts and days in one call, each with its own daily cues and leaf turnover rate; day by day
  what `Phenology.step` gives, bit for bit. (#88)
- `scripts/calibrate_phenology`: fits a stand's leaf phenology to observations of its canopy (satellite
  and LAI-2000 LAI, tagged trees, litter baskets, bud-break dates) with each cohort's own cues. It
  alternates coupled runs of the frozen stand, which give every cohort's daily cues, with fits of the
  offline stand (the model's kernel and leaf rule, every cohort a column), after checking that the
  offline stand reproduces the coupled run; it writes the PFT file with the fitted values. (#89)
- Example 04's Harvard Forest site (prototype): NEON's HARV tower, 2019–2024, the ForestGEO stand
  frozen with a deciduous and a conifer PFT, both calibrated, against the tower's fluxes, the leaf area,
  the snow pack and the albedo. Example 02's part 2 fits the stand's phenology with
  `scripts/calibrate_phenology`, every cohort reading its own cues; example 04 runs with the values. (#91)
- `calibrate_fast`: `[fit].pfts` and `plant_types` fit each per-PFT key for several PFTs
  (`vcmax25_pft2`, ...); `[windows].months` and `[windows].exclude` choose the window months and leave
  out spans; a seasonal run's coverage counts its own targets, and `[seasonal_runs].days` sets its
  length; a frozen stand's chains run the phenology. (#91)
- `make_census.py` reads other ForestGEO tables: their column names, diameters in cm, a PFT per
  species, and the cells within a circle around a tower. (#91)
- A grass growth form, `[pft].growth_form = "grass"`: a plant with no stem, whose individual is a
  tiller. It stands at its PFT's `hgt_max` with leaves, fine roots and storage; one tiller's leaf area
  follows its height alone; it has no stem respiration; and its water path runs from its fine roots
  through its leaves alone. A census gives its rows dbh 0. Its cohorts are not split at the LAI cap,
  and a patch's grass of one PFT fuses into one cohort. It runs in a frozen stand only
  (`demography_on = false`) until its growth in number, mortality and recruitment are written. (#95)
- A `[soil]` texture per layer: each texture key (`theta_sat`, `theta_res`, `ksat`, `curve_par_a`,
  `curve_par_n` and the three thermal ones) may be a list with one value per layer, top down, for a site
  whose soil changes with depth; each layer then starts at its own field capacity, as with the soil
  maps, and `[init].soil_theta` is refused. (#96)
- `calibrate_phenology` fits the WATER cue, the turgor-loss point derived from the leaf's pressure-volume
  curve as in the model, and when its fits do not settle it keeps the values whose own coupled run scored
  best. (#96)
- Example 04's Tonzi Ranch site (prototype): the blue-oak savanna tower AmeriFlux US-Ton, 2010–2019, the
  oaks at the field survey's size distributions over a C3 annual grass, against the tower, MODIS
  leaf area and the clip LAI, with ten April days at hourly resolution under the oaks and in the open.
  Vaira Ranch's longwave, pressure and rain stand in where US-Ton has none. The oaks' water path is blue
  oak's (the site's sapwood, the leaf's pressure-volume curve, a leaf conductance and stomatal closure
  fitted to their measured midday leaf water potential), over 1 m of loam on weathered rock, the ground's
  albedo from MODIS; it is calibrated with H and LE as measured. Example 02's part 3 fits the stand's
  phenology, the oaks' and the grass's. (#97)
- `[allometry].diameter_height` [m]: the height a PFT's stem diameter is measured at, one value or one per
  PFT; 1.3 m (breast height) by default, results unchanged; 0 (the root collar) for a shrub. A tree's lies in
  [0, `hgt_max`) and `"chave2014"` needs 1.3 m or more. `make_census.py` takes the table's measuring height
  as `[source].diameter_height` and refuses a PFT measured elsewhere. The PFT parameter CSV a run writes
  gains `diameter_height` and `min_recruit_height` columns. (#99)
- `[init].soil_temp` may list one temperature per soil layer, top down, for a column whose start differs
  with depth, such as a thawed top over permafrost; a list needs one value per layer. (#99)
- The ground's surface layers and what reads them: `[ground_surface_layer]`'s materials (the litter's
  bulk density, conductivity dry and saturated, and water retention as a soil layer's; the water
  layer's solid-ice and standing-water albedos), and per PFT `[allometry].crown_base_fraction` and
  `snow_bending`; the outputs `mean_water_layer_ice_py`, `mean_water_layer_cover_py`,
  `mean_litter_water_py` and `mean_ground_top_temp_py` (the last two with `_pa` twins); and a run's
  log ends with the water solve's forced sub-steps by reason (`forced[water]`) and the ground stack's
  Newton iterations and fallbacks (`surface stack`). (#100)
- Example 04's Toolik site (prototype): NEON's TOOL tower (AmeriFlux US-xTL) in moist acidic tussock tundra
  over permafrost, 2019–2024, from a 30-year spin-up: an 18 m column with peat over mineral soil, a tussock
  sedge, evergreen and deciduous dwarf shrubs and live moss, from a harvest and NEON's cover near the tower.
  `calibrate_fast` fits the three vascular types' capacity as one group in July, the stomata held at
  measured or default values, and example 02's part 4 fits their phenology to NEON's tagged plants. (#102)
- `scripts/prepare_input/soil/soil_horizons.py`: the model's texture formulas (hydraulic and thermal),
  CLM5's blend of a mineral soil with peat by its organic fraction, and a reader for NEON's soil pits, shared
  by the sites' soil scripts; Harvard's `[soil]` values are unchanged. (#102)
- A flux-tower site may declare `[clock].night_shortwave_max`, with its reason: the share of its shortwave
  the clock check V2 accepts where the model sees night, for a high latitude's twilight. (#102)
- `calibrate_phenology` starts the offline stand of a run from a state file (`[init].init_mode = 2`) from
  that file's phenology memory and the run's first-day leaf, so a winter start stays bare and closes against
  its own coupled run. A run from a census is unchanged. (#102)
- The decomposition's environment scalars as output, off by default: `mean_decomp_xi_grnd_py`, the
  litter's on the ground, and `mean_decomp_xi_soil_py`, the soil's, each the day's mean before the
  lignin brake (docs/science/soil_carbon.md §8). `calibrate_fast`'s registry has the litter's area per
  mass, `litter_area_per_mass`, as an optional site key. (#107)
- A third growth form, the moss: `[pft].growth_form = "moss"`, a grass with no roots and no stomata.
  Its water is the rain and dew its shoots catch, held as surface water that its cells take in; it
  has no wood store. It exchanges through `stomatal_g0` alone and dries only to the air's humidity
  (Kelvin's law). It needs a frozen stand and `[fast].canopy_water_on`; no new key. Every other PFT
  is bit for bit (docs/science/plant_hydraulics.md §1; docs/science/leaf_gas_exchange.md §3.4). (#108)
- Snow in the crowns, with `[fast].canopy_water_on`: the leaves' and wood's surface water is water of
  either phase, freezing and melting on a 0 °C plateau of its tissue's energy. The crowns catch snow by
  the rain's law up to `[pft].leaf_surf_snow_max` and `wood_surf_snow_max` (6 kg/m2, CLM5's); it
  sublimates, the wind unloads it (`[fast].canopy_snow_unload_length`) and it lends the crowns its
  optics (`surf_snow_*`; docs/science/vegetation_energy_dynamics.md). (#112)
- `calibrate_fast`: `[fit].groups` fits each per-PFT key once for PFTs the tower cannot tell apart,
  as one factor on their PFT-file values (a log key scales them, a linear key shifts them), their
  priors taken as one piece of evidence; the report lists each PFT's value at the MAP. The report
  also gives each key's posterior/prior sd ratio with the other keys held: a key informed alone but
  not jointly trades with others. (#116)
- Eleven output variables count where the fast step's numerics settle for an answer that is not
  solved. They are in the `numerics` group, written daily, monthly and yearly by default, as counts per fast
  step. `mean_work_stage_unconverged_py` and `mean_work_stage_singular_py` count the ESDIRK2 stages
  whose canopy-air Newton did not converge and those that took its singular-Jacobian step;
  `mean_work_march_floor_error_py`, `_nonfinite_py` and `_trial_cap_py` count the sub-steps accepted
  at the floor length with an error above tolerance, the non-finite ones committed there, and the
  marches that stopped at the trial cap; `mean_work_soil_heat_fail_py` counts the soil-heat
  Newton solves left unconverged; `mean_work_stack_fallback_py` and `_stack_sweep_cap_py` count the
  ground surface stack's fall-backs to Gauss-Seidel sweeps and the sweeps that reached their cap;
  `mean_work_water_forced_newton_py`, `_forced_held_py` and `_held_out_py` split the water
  network's forced sub-steps. Two water variables, `mean_veg_surface_clamp_cut_py` and
  `mean_veg_surface_clamp_fill_py`, give the two parts of the surface-water clamp whose net is
  `mean_veg_surface_overflow_py`. Results are bit for bit. (#117)
- A run restarted on any slow-step boundary writes the diagnostic files the continuous run writes, bit for
  bit, `time`, `time_bnds` and the calendar companions included. A state file written inside a period
  holds each tier's open period (the sums, weights and counts of every variable, slot and diel bin), the
  closed records not yet written, the month's cohort order and the files' time origin
  (docs/science/diagnostics.md §4, Restarting); a restart whose `[output]` settings differ from the state's
  says so, drops that tier's period and starts a partial record with its true span. State file sizes are in
  the pull request. (#119)
- A run started from a state file continues the existing diagnostic file that holds its first record of a tier
  (one with the layout the run writes, whose last record ends where that record begins), counting `time`
  from the file's own origin, and refuses any other existing file with the failed condition named.
  `[output].overwrite` replaces files as before. (#119)
- The rain/snow split is one equation with three `[forcing]` keys: `precip_all_snow_temp` and
  `precip_all_rain_temp` [K], the temperatures at and below and at and above which all precipitation is
  snow or rain, and `precip_wet_bulb_weight` in [0, 1], the weight of the wet-bulb temperature against the
  air's in the temperature the ramp follows (0 is the air's). The defaults, the triple point minus and plus
  1 K and 0, are the ramp the model used, bit for bit; another published ramp is another pair of
  temperatures, and a wet-bulb method is weight 1. The wet bulb comes from `wet_bulb_temperature`
  (`ed_therm_lib`), solved only when the weight is above 0. (#120)
- The leaf sides that carry stomata are a PFT trait, `[pft].leaf_stomata_sides` (1 to 2, optional, 1 where it is
  absent): the leaf's gases cross that many boundary layers in parallel, in the leaf solve and in the energy
  balance, while the stomatal conductance stays the whole leaf's. It was a constant of 1; the
  shipped and example PFT files do not set it, so every result is bit for bit. The PFT parameter CSV a run
  writes gains a `leaf_stomata_sides` column after `capacity_low_temp_slope`. (#120)
- The diffuse fraction of shortwave can be one logistic of the clearness index, `sw_partition =
  "logistic"`, its midpoint and slope the keys `kd_midpoint` and `kd_slope` (0.60 and 9.0, a fit to hourly
  records of seven SURFRAD stations, where the Erbs correlation is 6 % low in diffuse). The Erbs
  correlation stays the default: bit for bit. (#120)
- The PAR shares of shortwave, 0.43 of the beam and 0.52 of the diffuse, are the `[forcing]` keys
  `fpar_beam` and `fpar_diffuse` (each in (0, 1)), with the same defaults: bit for bit. (#120)
- `ed_canopy_flow_lib`: the laws of the wind through a canopy of arbitrary structure (Massman 1997), their
  tests and a docs section, and the surface layer's separate heights for the wind and for the temperature
  and humidity (both the canopy-air top for now). Results are bit for bit. (#121)
- `canopy_flow_geometry` sets a window's stress ratio, displacement, roughness and each cohort's wind share
  from the cohorts' drag over the pack's top (`set_canopy_flow` in `ed_fast_state`). (#121)
- Ten counters in the `numerics` group of the daily tier, for the guards that no output observed:
  `mean_work_aero_ustar_floor_py`, `_aero_zeta_held_py`, `_aero_wind_floor_py`, `_aero_stab_cap_py`,
  `_aero_coh_wind_floor_py` and `_aero_gbh_floor_py` (the surface layer's friction-velocity, stability and
  wind floors and caps, and the boundary-layer conductance floor), `_leaf_at_g0_py` and `_leaf_vpd_floor_py`
  (the leaf solve's cuticular conductance and vapour-deficit floor) and `_water_neg_read_py` (tissue or surface
  water read negative and taken as zero). Each is a count per fast step, listed in the reference IO configuration and in
  `docs/science/diagnostics.md`; the counters change no result. (#123)
- The start-up log lists the keys a run reads and the options it chose leave without effect, one line per
  switch (`leaf_physiology.temp_response_form = arrhenius` with its `hd_*` and `ds_*` keys, the stomatal law
  with the other laws' keys, `colimitation = min`, the demography switches with their settings). Every key
  stays required; the list is `INERT_KEYS` in `src/config/ed_config_inert.f90`, and a test holds it to keys
  the references list. Results are unchanged. (#124)
- `mean_work_leaf_unconverged_py` counts the leaf solves whose Ci solve ended without meeting its tolerance,
  after the retry at the cuticular conductance. The batch kernel had dropped that flag; the counter is a count per
  fast step, listed in the reference IO configuration and in `docs/science/diagnostics.md`, and changes no
  result. (#125)
- `mean_work_tissue_overfull_py`, a count per fast step in the `numerics` group of the daily tier of the cohorts whose
  leaf or wood store ends the step above saturation (beyond `water_atol`), and two fast-tier outputs in the
  `water` group, `mean_stomatal_uptake_py` and `mean_leaf_dew_py` [kg/m2/s], the vapour the leaves take up
  through their stomata and the dew that forms on them, wetted and dry share together. They change no result. (#126)
- Tests for the dew rule's frost branch (a frosted leaf: the boundary-layer and stomatal fluxes and the heat
  closure), a leaf with no humidity at its sites, the wet bulb from -20 to -3.5 degC against a supercooled-water
  wet bulb made with Murphy and Koop (2005) (Stull's fit is of the ice bulb below 0 degC and lies up to 1.7 K
  from it, so it is not the reference), Kelvin's humidity at a potential far below air-dry, and the regional
  run's split of cells into regions. (#129)
- `examples/example06_regional_run/run_regions.py` takes `--threads` as one value or one per region and splits the
  cost in proportion to the threads, for nodes of different core counts; one value splits as before. `--submit`
  takes one batch command or one per region, and `--share` sets each region's share of the cost where it should
  not follow its threads (threads that are two to a core). (#129)
- The science pages state the evidence for the night-time settings `zeta_max_stable`, `ustmin` and `ugbmin`
  (`docs/science/canopy_aerodynamics.md`), and that carrying specific humidity unchanged to the reference
  height neglects the surface layer's humidity gradient (`docs/science/forcing.md`). (#129)
- Measurement and checks for the performance work, all off or at today's behaviour by default, so results are bit
  for bit (docs/configuration.md, "Checks and reports"). `[run].numerics_report = true` prints at the end of the
  run timers for the run, the polygon's day and the patch's step, every fast solve's iterations, retakes,
  rejections and skips (the tissue sweep's cohorts by regime, the store behind each water-network backtrack, the
  ground stack, soil heat and canopy-air iterations among them), and the post-hoc adjustments: each place the fast
  step adjusts its own results, with a count and an amount, one row each in `docs/science/numerical_scheme.md` §5c.
  `[run].slow_ledger_level = "closure"` closes the slow ledger once per window between fast loops, and
  `[run].state_check_every` checks each polygon's state every so many slow steps. New lints keep the adjustments
  and their table in step and list each allocation inside the fast step with its reason; new tests check that a
  reused or resized workspace steps as a fresh one, that the numerics report changes nothing, that the leaf batch
  is the scalar solve, and the ledger's closure level. The end-of-run warning now counts the enthalpy outflow-split
  breaches, and a canopy-air CO2 below zero at a step's commit stops the run. (#135)

### Changed

- The Fortran sources use one comment format: `!--- text` for a comment line, a comment of
  several lines between two `!---~---` lines, and a plain `! text` after a statement. Results are
  bit for bit; only comments change. (#48)
- Saturation vapour pressure, over liquid water and over ice, is Ambaum's (2020) closed form of
  the Clausius-Clapeyron equation, built on the model's latent heat, so its slope with temperature
  is Clausius-Clapeyron by definition and both phases meet at the triple point. It replaces the
  empirical Bolton and Magnus forms with no option; it is within 0.25 % of Murphy and Koop (2005)
  from -30 to 40 C. The flux-tower tools use it too, with its ice branch and liquid-fraction
  blend, and `ambaum` is the first of their saturation curves, with `bolton` kept. (#51)
- The Python tools and the phenology example use pandas' `day_of_year`, not its deprecated
  `dayofyear`, which pandas 4 warns about and will remove. Results are bit for bit. (#52)
- Each tier's `file_chunk` is honoured as written. A tier with a cohort or patch variable used to be
  cut to monthly files (sub-daily: daily), so the default monthly output was a file a month; it is now
  a file a year, its cohort and patch axes growing to the file's largest live count. (#55)
- The sub-daily (F) tier reaches every fast-loop quantity, and the daily and monthly tiers every
  formerly sub-daily-only one. On request, F now writes the respiration split, Rh, ET, runoff, the
  soil potential, wetness and liquid fraction by layer, per-cohort NPP and any per-cohort row reduced
  to the patch or polygon (`mean_leaf_temp_py`, `mean_gsw_py`, ...). `mean_reco_py` is written daily,
  monthly and yearly by default, and `mean_reco_pa`, `mean_sw_up_*`, `mean_lw_up_pa`, `mean_ustar_pa`,
  `mean_cas_co2_pa` and `mean_rainf_py` daily or monthly on request. `mean_et_py` and the runoff
  variables are now read from the fast loop's own exports; they differ from before at round-off.
  Model state is bit for bit. (#56)
- Clearer labels: `mean_abs_par_co` is the incident-equivalent PAR (the absorbed VIS over the leaf
  absorptance), as its long name now says; `mean_cas_co2_pa` is in the `energy` group with its
  polygon twin; the radiation group's description no longer promises an albedo. (#58)
- The water the leaves and wood hold on their surfaces is called surface water throughout the code
  and the docs (it was a "film"), as its state, keys and outputs already were; no key, state-file
  variable or output changes. Bit for bit. (#59)
- Region runs and threaded site runs built with ifx hand out their polygons and patches costliest
  first, as intended: the loops now ask OpenMP for a monotonic schedule, which ifx's runtime needs
  to follow the order. Bit for bit; example 06's region 02 runs about 11 % faster on 40 threads,
  and example 04 about 4 % faster on 20. (#74)
- A region run on the ED_ERA5land archive reads each month's forcing on one thread while its
  polygons step through the month before, instead of making every thread wait for the read: 5 to 7 %
  less wall time in example 06's regions when the archive is not cached, about 1 % when it is. The
  log's forcing lines give the seconds the polygons waited and the seconds spent reading ahead. Bit
  for bit; the run holds one more month of forcing, about 24 kB per cell. (#75)
- The soil's water and heat are one record per patch, `soil_state_t` (`theta`, `energy`, `temp`,
  `fliq` by layer), with one mix, `blend_soil`, as the ground's surface layers are; the patch holds
  `patch%soil`. A patch mix reads the temperatures, liquid fractions and depths off its mixed amounts
  once (`settle_patch_stores`), and the fast loop reads them as stored. Bit for bit. The kernels lint
  lists the new type and mix in place of the old. (#105)
- Three values the code held are keys: the snow-cover law's reference density,
  `[ground_surface_layer.water].cover_density_ref` (100 kg m⁻³); the snow conductivity law's
  coefficients, `conductivity_coeffs`, a quadratic in density (Calonne et al. 2011's); and the canopy
  wetted fraction's power, `[fast].surf_water_cover_exponent` (2/3, Deardorff 1978). A config reads a
  fixed-length list with `toml_real_list`. Bit for bit with gfortran; with ifx the snow sites move at
  round-off, a constant now read at run time. (#110)
- The snow is a pack of up to twelve layers in CLM5's layering, each step's snowfall a new top layer at
  new snow's density (Anderson 1976; van Kampenhout et al. 2017). Each layer settles by metamorphism,
  the weight above it and wind drift (Vionnet et al. 2012), and its grains grow dry and wet (Flanner and
  Zender 2006; Brun 1989); snow's albedo per band follows the top layer's grains and the sun (Kokhanovsky
  and Zege 2004), from two files in `data/snow/` (docs/science/ground_surface_layers.md §1-2). (#111)
- Canopy interception's extinction is each PFT's, per unit of leaf and of wood area
  (`[pft].leaf_intercept_k`, `wood_intercept_k`), where one `[fast].intercept_k` of 0.5 took the plant
  area. `scripts/prepare_input/pft_traits` computes it as Omega G(1) from the tissue's angles and
  clumping, the area vertical rain and snow meet: 0.53 for leaves at 45 +- 20 degrees clumped at 0.8,
  0.12 for wood (docs/science/vegetation_energy_dynamics.md). calibrate_fast computes it again when a
  fit moves a leaf angle. (#114)
- The test suite is consolidated and its gaps for a biophysics release are closed; no model result
  changes. The fatal `check_close` fails on a NaN. The ground-exchange tests run on the shipped
  layered snow pack as well as on one layer, with tests of conduction between layers, of water
  moving through them and of a split and a fuse; the interception cascade, the cap on surface
  evaporation and the surface-water clamp have unit tests; `restart_exact` has a cold case whose
  restart and whose 4-thread run pass through a layered pack and crown snow; `example_configs_load`
  reads every shipped example configuration. `test/slow` mirrors `src/slow_dynamics/driver`
  (`test_slow_state`, `test_slow_dynamics`, `test_slow_update`, `test_slow_ledger`), the
  water-network test is split by source file (`test_fast_integ_derivs`,
  `test_fast_integ_backward_euler`, `test_linear_algebra`), and the C API's phenology shim has its
  own test. Duplicate cases are removed (two refusal launches, the `output_closure` run, two cull
  fixtures), and shared helpers (`fd_agrees`, `one_stand`, a forcing writer) replace copies. (#117)
- What crosses a boundary between the tiers and the steps is stated in one place, `ed_state_coupling`,
  with the rules for each kind (an owed amount crosses one boundary, is restart state, is cleared on
  delivery and delivered only when both tiers run; a step accumulator is filled and read within a
  step; a deferred flag is restart state; a derived table is rebuilt) and what fusion keeps and
  blends. The patch holds its owed rates as one record, `owed`, and the polygon holds its deferred
  flags as one, `deferred` (the restructuring owed and the canopy air a start owes its first
  window); the growth ring buffer's clock advances in one routine, used by the slow step and the C
  API. Results are bit for bit, and the state file keeps its names for the owed rates
  (`shed_water_rate_pa`, `shed_water_enth_pa`, `slow_co2_rate_pa`). New tests check that a patch
  fusion and a treefall gap conserve each owed channel and that the survivor of a cohort fusion keeps
  what the rules say. (#118)
- The calendar day is one clock in the fast loop (`plan_day_closes`, `close_cohort_day`): the day's
  hours of light, canopy-air temperature, the sites' air temperature and the running maximum of the
  leaf potential close at each midnight, and the slow phenology, the stomata and the acclimation read
  the closed day. A day open at a state write is restart state. Thermal acclimation advances only when
  a day completed, weighted by the days. (#118)
- One routine, `open_step`, empties every accumulator the fast loop fills and the slow step reads
  (the cohorts' GPP and respiration, the patches' decomposition scalars and litter, the step's count
  of completed days) at the start of every step; the stepper and the C API's slow step call it. It replaces the reset at the
  fast window's open, the one at its end, the litter clear at the slow step's end and the C API's
  own. The step records how many seconds the fast loop covered (`fast_seconds`), and the stand-ins
  for an absent window (`gpp_ref`, `spinup_xi`) and the phenology and acclimation gates read that,
  not a config switch or a temperature count. The accumulators' fusion rule is one routine
  (`fuse_step_accumulators`). Results are bit for bit. The C API's slow step reads the stand-ins
  whatever the config's fast switch says, as no window ran. (#118)
- The surface-water pathway's iteration in the tissue energy balance stops when the tangent is on the curve, and
  does not run at all for a dry surface, one with no water to give, or a demand that is small or below zero
  (dew). The iteration took one relaxation more than it needed, to confirm the last change, and ran for every wet
  surface: on the tropical site's first four months an evaporating surface took 2.8 relaxations and now takes 1.5,
  and a surface with a demand of zero or below took 1.6 and now 0.5. It reaches the same fixed point, to 1e-10 K
  of the balance's coupling: the mean latent heat flux over the tropical site's six years is 65.761 W/m2 both
  before and after. (#123)
- A tridiagonal solve whose pivot had to be replaced to stay finite is refused instead of used. The
  surface stack takes its Gauss-Seidel sweeps, the soil-heat solve is reported unconverged
  (`mean_work_soil_heat_fail_py`), and the water network's block solve takes no Newton step from it
  (`thomas_solve` reports the replacement through `floored`). Runs that never replace a pivot are
  bit-for-bit unchanged. (#123)
- Dead code is removed with no change to a result: six procedures nothing called (`freq_tier_index`,
  `liquid_energy_to_temp` and the diagnostics' `free_cohort_diag`, `free_patch_diag`, `copy_patch_diag`,
  `clear_patch_diag`), four fields nothing read (`water_drive_t%t_soil`, `march_tend_t%uptake_rate`,
  `integ_buffer_t%var_id`, `pending_record_t%used`), the stem kernel's `is_woody` gate (a stemless plant has
  no sapwood, so it already gave zero), two clamps that cannot bind (the water layer's cover and the
  diffuse-fraction fit's), and the unused locals and imports the compiler reports. `snowfac` is renamed
  `water_cover`. A new test, `cohort_lockstep`, fails when a per-cohort array is missing from one of
  the routines that allocate, free, expand, move, reorder or copy cohorts. (#124)
- The large modules are split along their seams, with no change to a result: the surface water layers
  (`ed_water_layer`) and the ground's optics (`ed_ground_optics`) leave `ed_surface`; the integrator's stage
  (`ed_fast_integ_stage`), water derivatives (`ed_fast_integ_water_derivs`), march types (`ed_fast_integ_march`)
  and water network types (`ed_fast_integ_water_types`) leave their modules, and `ed_fast_integ_backward_euler`
  is renamed `ed_fast_integ_water` (its test `fast_integ_water`); the cohorts' and the patches' resolution
  leave `ed_slow_update` for `ed_slow_restructure_cohorts` and `ed_slow_restructure_patches`; the spatial
  reductions move from `ed_output_reduce` to `ed_state_reduce`, since state owns them. (#124)
- The `n_threads` comment in the reference configuration and its documentation say that threads beyond the
  number of patches are idle (a site of three patches gains nothing from a fourth thread). (#125)
- The fixed constants of the C3 rate equations (4 and 8 of Farquhar et al. (1980), the 3 of the triose-phosphate
  limit and the 0.5 of the second photosystem's light share) are named constants, and the leaf, wood, water-layer
  and transpiration-limiter constants that had none say what they are and their source, or that no source was
  found (the ED2 effective areas of heat and evaporation, the circumference of the wood's exchange area).
  No value changes. (#129)
- `docs/ed2_comparison.md` is rewritten process by process, each process rated against ED2 (equal, better,
  different by design or ED2 only), with the settings that give ED2's choices, what ED2 has that ED-MORE does
  not, and an ED2 day-length defect. The science and configuration pages are checked against the code: the
  oxygen fraction 20.9 %, the dew and interception laws, the ground's roughness with its litter, the rain/snow
  ramp against ED2's, the forcing heights, the work counters written by default, the state file's format and
  the stale names and section links. No result changes. (#131)
- `examples/example06_regional_run/run_regions.py` balances the regions by `cell_cost.csv`, which replaces
  `cell_hours.csv`: each cell's hours on a 40-core node for the 150 years, its cohort counts at an earlier v0.5
  run's saved dates (1896-2021) priced by a law fitted to 30 one-year runs of that run's ten regions (busy
  thread-seconds a simulated year: 0.164 a cohort, 0.101 more a cohort times the rain's wetness
  P^3.7/(P^3.7 + 1500^3.7), and 12.3 a cell; rms 5.4 %, at most 12.5 %). By it that run's regions' shares of
  the time come out within 12 % (rms 5 %), against 22 % (9 %) by the v0.4 hours. A region's threads share all
  its polygons' patches, so its time is its summed cost over its node's speed (its threads, or `--share`); the
  one-thread-per-cell time model and the last halving's cut by it are gone. Where the speeds differ,
  `split_balanced` tries every order of the regions that puts a different speed somewhere (up to 5,000) and
  keeps the split whose slowest region is fastest, and each region's time against the balance is printed.
  `--cost rain`, the fallback without a cost file, is refitted to `cell_cost.csv` (half the wettest cell's
  cost at 1,850 mm, power 2.5; within 20 %, rms 12 %). Example 06 now runs as nine regions in one leg, seven
  on 40-core nodes and two on 128-thread nodes given 2.7 times the share, in 7.3-8.7 h each and 3,235
  core-hours (the earlier v0.5 run: ten regions in two legs, 18-37 h each, about 10,900 core-hours). The
  model is untouched. (#132)
- `leaf_absorptance` is documented as what it is: the radiation divides the leaves' absorbed visible light by it
  and the leaf kernel multiplies it back, so it cancels in the canopy's photosynthesis and is not a calibration
  key. It changes only the incident-equivalent PAR the diagnostics report (`mean_abs_par_co`,
  `mean_leaf_par_co`) and a leaf computed alone from an incident PAR, as the Python leaf API does. The soil's
  evaporating temperature is its top node's (it has no skin temperature of its own), the canopy air's three
  conductances take one profile factor, and the water network's page names its seven output counters, its
  modules and its gravity ramp as the code has them. No result changes. (#134)
- The fast step keeps its working records from step to step instead of allocating them again. The
  frozen record is reset by its structure, a plain part set back to its defaults and one reset routine
  for each record with arrays, rather than by a hand-kept list; the march's start and end states, its
  boundary-flux amounts and the two-stream's records live in each thread's workspace; the water network
  exchanges its two Newton systems rather than copying one every sub-step; the error norm packs only the
  canopy air and the soil it counts; and each thread keeps its workspace for the whole run, sized and
  first written by that thread. A run reads its census in two passes, sized once, and a restart opens its
  state file once and reads each polygon's growth history in one call. Every cohort and patch field is
  listed once, in `src/state/state_fields.toml`, and `scripts/lint/check_state_fields.py --write` writes
  the types, the lockstep routines and the state file's cohort variables from it (the lint fails when
  they differ); the state file's variables and values are unchanged. A reorder copies only the slots
  from the first to the last that move, so a day whose cohort order holds copies nothing. The polygon's
  work counters are one array indexed by the counters' names (`src/share/ed_numerics_diagnostics.f90`). The
  output staging is zeroed, and a period's slabs reset and filled, only over their live part; the writer
  and the fast driver keep their buffers over the run; and the snow file keys moved out of the record
  the fast step copies. Bit for bit. BCI's year on 40 threads takes 21 % less CPU and 37 % less wall
  time (starting its polygon, mostly the census read, fell from 13 to 1.3 s; the daily slow step from
  3.0 to 2.2 s); example 06's region 06 over January and February 9 % less CPU and 8 % less wall time;
  a 10-day BCI run on one thread 8–10 % less. (#137)
- Work the fast step, the slow step and the output did twice is done once. The water network keeps
  its start's evaluation when no node's own solve moved a node, finds the woods' potentials only where a
  soil layer's own solve reads them, and reads each node's Kirchhoff state at its own head once per
  evaluation. The start-of-step transpiration demand solves the leaves alone, without the wood, whose
  result nothing read. The surface-layer solve keeps the sweep it settled on. The march keeps one vapour
  export (the whole-water ledger's was a copy of it), computes the canopy-air box tendencies only for
  RK45, which reads them, and has one routine each for the stage Newton's residual, the ground's net
  all-wave radiation and a ground node's vapour curve where its balance ends. A tower's pre-pass gathers
  each patch's canopy alone, and a patch-fusion pass that fused none leaves the stand as it is. The output
  reads a variable once per step for all of its daily, monthly and annual tiers, with the cohorts'
  weights and their slots in the month's order found once per step, and the cohort and patch diagnostic
  blocks share one lifecycle. Bit for bit. BCI's year on 40 threads takes 7 % less CPU and 5 % less wall
  time; example 06's region 06 over January and February 7 % less CPU and 5 % less wall time; a 10-day
  BCI run on one thread 9 % less. (#138)
- The fast step builds what a patch's day fixes once, when the patch is gathered (the day record,
  `build_day_structure`), instead of every step: the error control, the crowns' capture fractions and
  capacities, the canopy's layers, areas and each band's diffuse optics and layer coefficients for the
  two-stream, each leaf's parameters at its capacities with the peaked temperature form's reference
  factors and the stomatal control on the previous day's predawn potential, the soil carbon's
  decomposition matrix, and what the forcing's heights make of the patch. It skips work whose answer it
  knows exactly: a beam band with no beam is solved as a diffuse one, a leaf no PAR reaches goes
  straight to shut stomata, and a dry cohort with nothing falling catches nothing; the invariance test
  checks each skip bit for bit against the work it skips. It evaluates once what it evaluated several
  times: each leaf's water potential, the saturation humidity with its slope, Vcmax's temperature factor
  for TPU and the PEPcase slope, and each tissue's T⁴; and the boundary layer evaluates only the Nusselt
  law that holds at its Reynolds and Grashof numbers. The march builds the ground's stack once per step
  (`build_surface_stack`), not at every evaluation, and each soil layer's profile holds its saturated
  thermal conductivities all liquid and all ice. In the water network each cohort's uptake runs over its
  rooted layers only, by a ramp without branches; the cohorts' sapflow is taken together by
  `xylem_sapflow`'s own formula (`xylem_sapflow_cohorts`); a soil layer's head and conductivity share
  their powers on either branch, the dry branch's from two logarithms; the roots' uptake is summed once
  per step; and the step's finite tests read the numbers' exponent bits inline. `exp_minus_one`'s series
  takes multiplications only, and `supply_limit` takes its slope below a tenth of its supply from it
  rather than from an exponential. The output staging tests its aggregation once per slab and keeps a
  cohort's staged rows together. Built with gfortran, BCI, Toolik and region 06 are bit for bit apart
  from the Vcmax factor, the Nusselt laws, `exp_minus_one`'s series and the dry branch's logarithms; the
  optimised ifx build moves results at round-off. The fast step takes 11 % less thread time at BCI and
  in region 06: the frozen record 13–16 % less, the march 11–14 %, the water network 2–11 %. BCI's year
  on 40 threads takes 8 % less CPU and 6 % less wall time, region 06 over January and February 11 % less
  CPU and 10 % less wall time, a 10-day BCI run on one thread 11 % less. The sun's position,
  `ed_solar_geometry`, leaves the end of the calendar's file for its own among the laws
  (`src/share/functions/ed_solar_geometry.f90`): with gfortran the runs are bit for bit, and the ifx
  build, which no longer compiles it with the calendar routines it calls, moves them at round-off (BCI's
  annual H and LE by less than 1 ppm; at Toolik the snowmelt's worst hour by 7 W/m2 in H and 11 in LE). (#139)
- A run's threads share its polygons and their patches. Each patch's day is an OpenMP task, so a thread
  with no polygon left runs the patches of the polygons still stepping, and a site and a region run on
  one code path, with one parallel region per stretch of steps instead of two a day. Each thread keeps
  one workspace for the whole run, which it sizes and first writes itself, and a polygon folds its
  patches' results in patch order, so no result depends on which thread ran a patch. Before any month
  or day is timed, the polygons and the patches with the most cohorts go first, and the next month's
  forcing is read ahead whenever the run has more than one thread. The numerics report counts a thread
  busy while it steps a polygon outside its patch loops or runs a patch's day, any polygon's. The I/O
  phase writes every tier in runs of records, one netCDF call per variable for a run instead of one per
  record and variable, and a coarse tier syncs once a month instead of after each record. A variable's
  chunks span up to 512 records along time, fewer where a record is wide (at most 1 MiB of values),
  where each record was a chunk of its own: a site's half-hourly files are 5–7 times smaller and its
  daily ones 2–3 times (Palo Verde's inventory, whose records are wide, 26 % smaller), and Palo Verde's
  monthly file over ten years 2.3 times; a file of a few dozen records or fewer, such as a short run's
  monthly one, can be up to 16 % larger. Built with gfortran, or with ifx without interprocedural
  optimisation, every value is bit for bit at any thread count, and BCI, Toolik and region 06 are in
  the production build too; there ifx compiles the restructured driver differently and moves three of
  Palo Verde's daily means (the transpiration and the surface and ground evaporation) by their last bit
  on 14 of 2,742 values. On 40 threads region 06 takes 18 % less wall time over January and February
  (its threads are busy 99 % of the compute phase, 80 % before) and 20 % less from January to
  September; BCI's year takes 21 % less (its output write fell from 6.7 to 1.0 s). Toolik on 8 threads
  takes 20 % less; a 10-day BCI run on one thread is level. (#141)
- The heat through the soil column's bottom (`mean_heat_bottom_py`), the throughfall (`mean_throughfall_py`) and
  the ecosystem and autotrophic respiration (`mean_reco_py`, `mean_raut_py`) are summed from the fluxes that make
  them, not formed as a budget's remainder: the bottom face's heat as the soil heat booked it, the rain and snow
  that pass the shortest cohort, and the respiration parts NEE is made of (`mean_raut_py`'s long name now says
  so). Every fast step checks each against the remainder it was, as it checks the enthalpy outflow
  (`inflow_split`, `precip_split`, `nee_split`), and the end-of-run warning counts their breaches. The state
  and the fluxes are bit for bit; these four diagnostics move by round-off. `docs/science/numerical_scheme.md`
  §5c lists the residual-defined diagnostics, with the melt and the crowns' sublimation, which stay remainders.
  A region run's table lists each polygon's split breaches beside its energy, water and slow-ledger fails, and
  warns for each polygon with a whole-column breach. The end-of-run warning on unconverged soil-water solves no
  longer says that `[fast].debug_error` makes them fatal: it does not, and the configuration's description of
  `debug_error` now says so. (#136)
- The calendar module `ed_time` is `ed_calendar` (`src/share/ed_calendar.f90`), and the sun's position, its
  declination, the Earth-Sun distance factor, the zenith angle and its mean over a window, its incidence on a
  slope and the day length, is a module of its own, `ed_solar_geometry`. No result changes. (#135)

### Fixed

- The latent heat of vaporisation depends on temperature (Kirchhoff's law), as in ED2, instead of
  being a constant, and the latent heat of sublimation for the ice share of the water that
  vaporises. The reported latent heat flux and the energy budget's outflows use it at the canopy
  air's temperature, so latent heat is no longer evapotranspiration times a constant: both are
  reported (`mean_et_py`, `mean_et_pa`). (#49)
- Cohort output under daily growth: the stand is re-sorted every day, so a monthly cohort record could
  average two cohorts in one slot. Every record of a month is now written in the month's end order,
  keyed by cohort id, and a fast-loop row reduced to a coarser axis pairs each cohort with the weight
  the fast loop used (docs/science/diagnostics.md §3). Model state is bit for bit. (#55)
- Example 03: `prepare_census.py` stops and lists any species code without a wood density, instead
  of putting its trees in PFT 3 and dropping their biomass. The wood-density table gains the three
  codes of the current Dryad download (`ingaun`, `sipacr`, `tremsp`). (#63)
- Example 04: `run_example.py` runs to its end. `plot_window.py` looked for the window's daily output
  as `window-D-*.nc`, while the example writes it as one file, `window-D.nc`. (#78)
- `make_census.py`'s steady-state litter counts a deciduous PFT's yearly leaf fall and the share it
  resorbs: Harvard Forest's leaf litter rises from 0.055 to 0.168 kgC m⁻² yr⁻¹; BCI's is unchanged. (#91)
- The flux-tower forcing reads a declared FLUXNET column's own `_QC` flags, so the provider's fills of
  `TA_F_MDS` or `SW_IN_F_MDS` count as fills, not observations. (#91)
- `calibrate_fast.py check` rebuilds its trials from the values the prior trial ran with, so a key
  whose transform does not round-trip exactly no longer stops it. (#91)
- `calibrate_fast` with `[closure].shares = "none"` no longer stops at the closure alternative: with H and LE
  scored as measured there is no closure factor, and the alternative is skipped with that reason. (#96)
- `calibrate_fast` runs its trials again after the model is rebuilt: it named its trials, chains and
  parameter record by the configs alone, so a run after a rebuild reused the old build's results. Each
  name now hashes the model's compiled code too, and `calibrate_fast.py check` finds the trials it ran.
  (#100)
- `[fast].canopy_water_on` defaults to true: the canopy intercepts rain and snow, holds them as surface water
  and evaporates them, as the shipped examples already set. Upgrading: a configuration that relied on the
  old default (the key absent) must now set `canopy_water_on = false` to keep its results; its interception,
  throughfall, evapotranspiration and canopy temperatures differ otherwise. A moss PFT, which needs the
  switch, no longer has to set it. (#130)
- Asking for a cohort or patch diagnostic no longer changes the other outputs. The leaf loop that sums the
  canopy's GPP stored the per-cohort GPP diagnostic inside the sum, and the optimizer made two versions of the loop
  that summed in different orders, so a run that asked for a cohort diagnostic moved its fluxes in the last bits
  (GPP by up to 8e-9 relative in three days at the tropical forest site). The store, and the slow step's
  diagnostic stores that sat in summing loops (frozen growth, unrecruited carbon, the cull's mortality carbon),
  now follow their loops; three days with and without `mean_leaf_temp_py` are bit-identical. (#134)
- A patch with no diagnostic samples is fill on the patch axis and left out of the polygon's value, as a cohort
  with none is, where it read 0 and was averaged in, and a fused patch blends the weight of its diagnostics with
  their sums. The order of a step never leaves such a patch at an output tick, so no output changes. (#134)
- The water network's error filter raised a sub-step's error where it should only lower it, and forced
  sub-steps through at the shortest length. The filter divides the error by the Newton matrix, which damps
  where a store's flows drain it as it fills. A soil layer on a van Genuchten curve of n < 2 crossing
  saturation in a storm (BCI's clay, n = 1.23) is the opposite case: its conductivity falls steeply as it
  starts to dry, so its drying cuts its inflow faster than its outflow, and with only the specific storage
  to hold it, the matrix nears singular. The 2e-5 kg/m2 a 9 ms sub-step moved read as an error of
  1.3 kg/m2, ten times the tolerance, at every sub-step length. Each store's error is now the smaller of
  its filtered and its unfiltered estimate (docs/science/soil_plant_water.md §3, "Hard cases"). (#143)

- A cohort that had dropped every leaf could keep a vanishing film of surface water on its leaf store (the
  evaporation law drains a film exponentially and never reaches zero), which left the store with no energy
  and a temperature of 0 K, and the run stopped at the tissue-temperature check (seen in AVX-512 builds).
  The daily shed of excess tissue water now sends a leafless cohort's leaf
  surface water to the ground with the energy the leaf store holds, and the empty store takes the wood's
  temperature. Water and energy are conserved; only runs in which a leafless cohort held leaf surface water
  differ. (#130)
- With `[fast].canopy_water_on = false`, the dew rule for a dry leaf still condensed vapour onto the leaves and
  booked it in their surface water, which nothing then drained (interception, drip and evaporation are off
  with the switch), so the store grew without limit while the ledgers stayed closed. The dew rule belongs to
  the surface-water store and is now absent without it: no dew forms on the leaves. Runs with the switch on are
  unchanged. (#130)
- The model sets abrupt underflow itself, in the executable, in each call of the Python library that
  computes, and in every thread of its parallel loops, so a number too small to represent at full precision
  is zero in every run. The Python library used to compute with gradual underflow while an ifx executable
  flushes to zero, and a snowfall that left a denormal rate at a cohort divided into itself as a NaN: a run
  through `python -m edmore.model` on an ifx build stopped on the first slow day. Only runs in which denormal
  numbers arose differ, on any compiler, at round-off; the library gives its caller's floating-point mode back
  when a call returns. (#130)
- A restart reads each litter layer's depth from the state file and does not compute it again from the dry
  matter, which production (IPO) builds rounded one unit in the last place differently from the run that wrote
  the file, so a restart from such a build was not bit-exact. Restarts on IPO builds are now bit-exact, as on
  the other builds; continuous runs are unchanged. (#130)
- A water layer a sublimating pack left with round-off water, and so a meaningless temperature, no longer has that
  temperature read: the stage fuses it into its neighbour, or lets a lone one skip the compaction and grain growth
  that read it (a Debug build stopped on the overflow). Water and energy are conserved exactly; only runs that
  leave such a layer differ, at round-off. (#125)
- The negative-water-read counter (`mean_work_water_neg_read_py`) counts a surface whose water is below zero by
  more than round-off. A cohort whose leaf has no area hands all its surface water to its wood, and the leaf's
  water after that pass is zero to round-off (about 5e-20 kg/m2 against 5e-4 held), which the counter had read
  as negative: every count at the temperate, savanna and tundra sites was of this kind, and no store was read
  negative by more than round-off. (#123)

- The slow conservation ledger reported "every phase closes" for a NaN residual, because its test was
  "residual above tolerance". It now fails on any residual that is not a number; the end-of-step check
  stops the run on a non-finite slow-ledger sum or soil-carbon seam check (the fast ledgers were already
  checked); a run of many polygons prints each polygon's slow-ledger failures; and the soil-heat debug
  check and the per-layer face check read a NaN as a failure. Bit-for-bit for every run whose residuals are
  finite. (#123)

- A restart is exact with thermal acclimation on: the thermal acclimation runs after the fast loop
  of its step, and the state file's growth temperature rebuilds each site's leaf table when the
  file is read. `test_restart_exact` has a case with acclimation on. (#118)
- The rates the slow step owes the next fast window (shed tissue water, its heat, growth respiration)
  are cleared once a window has delivered them, by one writer (`add_owed_rates`), and are blended in
  `blend_patch_stores` at a fusion; they were overwritten each slow step and, without one, stale. The
  C API's slow step drops them, as there is no fast loop to deliver them. Results are bit for bit with
  both tiers on and with the fast loop off. (#118)
- `calibrate_fast` with a base config that restarts from a state file (`[init].init_mode = 2`) runs: a
  restart continues from its state's time, so the parameter record's run and every chain now start at the
  state's date and keep the restart. The record run started at the first window and stopped in the forcing
  reader, and the chains started from the census a lead before each window, not from the spin-up's soil.
  A window before the state's date stops with a message. (#102)
- The calibrated config of a base that restarts from a state file sets `init.reacclimate_traits = true`,
  unless `[calibrated]` says otherwise: without it every cohort kept the traits its state held, and the
  fitted `vcmax25`, `stomatal_g1` and `capacity_low_temp` never reached the calibrated run. Census bases
  are unchanged. (#102)
- `calibrate_fast`'s `[fit].keys`, `add`, `remove` and `[priors]` take `<key>_pft1` for PFT 1 alone. Its
  key has the registry's plain name, which means every PFT's copy, so a fit of several PFTs could not name
  PFT 1's by itself. (#102)
- A cohort whose leaves have decayed to round-off no longer takes the two-stream's round-off as its
  absorbed light. Each layer's absorption now comes from its own absorptances, so it scales with the
  area like every other term, down to an area index of 10⁻²⁰. A grass cohort at Tonzi, at 10⁻¹⁸, had
  gone below absolute zero and stopped the run with gfortran. A tissue at 0 K or NaN now stops the
  run and names its cohort. Examples 02, 04 and 05 are refit after #100's soil water faces; their
  READMEs give the results. (#104)
- Example 02's `fetch_phenology_data.py` downloads the two Harvard Forest files part 2 reads, HF003's
  spring record and HF069's LAI-2000 surveys; from a fresh download part 2 stopped in
  `prepare_observations.py`. (#104)
- The water solve no longer filters a sub-step's error through a factorisation it never made: a
  sub-step whose start balances once a group of nodes is detached, at its first iteration, took no
  Newton step, so its error is zero. It read a stale matrix, or stopped the run when there was none.
  (#108)
- ESDIRK2's second stage is evaluated at its extrapolated base clamped to a physical range, but its
  stores start from the base itself, so the step's fluxes account for its whole change. The clamped
  base was also the stores' start, so a canopy air the extrapolation drew below dry kept the water
  the clamp gave it: 5 g/m2 once in six years at the tundra site, when snow off buried shrubs made a
  thin layer whose frost took more vapour than the canopy air held. (#112)
- Under a leafless canopy a snow pack exchanged with the canopy air as on a neutral day: only the
  dense-canopy share of the ground's conductance was damped by the stable air under the canopy, read
  from the soil beneath the pack. The damping now acts on the whole conductance, from the surface the
  canopy air meets, over the canopy's height above the pack, and the in-canopy wind slows through the
  wood as through the leaves (canopy_aerodynamics eqs. (7)-(9)). (#113)
- Growth diluted each wood store, its carbon rising and its water not, and new leaves drew on it; the
  next fast step refilled it from the soil in one stiff burst (#73), which a store relaxing in
  microseconds (a sedge's roots over wet soil) left unconverged. Growth's and recruits' water now
  comes from the soil layers the roots reach, by each layer's liquid above air-dry, with its
  enthalpy: the store keeps its potential, and new leaves fill to it less the crown's head. (#115)
- A restart is exact with thermal acclimation on: the thermal acclimation runs after the fast loop
  of its step, and the state file's growth temperature rebuilds each site's leaf table when the
  file is read. `test_restart_exact` has a case with acclimation on. (#118)
- The rates the slow step owes the next fast window (shed tissue water, its heat, growth respiration)
  are cleared once a window has delivered them, by one writer (`add_owed_rates`), and are blended in
  `blend_patch_stores` at a fusion; they were overwritten each slow step and, without one, stale. The
  C API's slow step drops them, as there is no fast loop to deliver them. Results are bit for bit with
  both tiers on and with the fast loop off. (#118)
- The negative-water-read counter (`mean_work_water_neg_read_py`) counts a surface whose water is below zero by
  more than round-off. A cohort whose leaf has no area hands all its surface water to its wood, and the leaf's
  water after that pass is zero to round-off (about 5e-20 kg/m2 against 5e-4 held), which the counter had read
  as negative: every count at the temperate, savanna and tundra sites was of this kind, and no store was read
  negative by more than round-off. (#123)
- The slow conservation ledger reported "every phase closes" for a NaN residual, because its test was
  "residual above tolerance". It now fails on any residual that is not a number; the end-of-step check
  stops the run on a non-finite slow-ledger sum or soil-carbon seam check (the fast ledgers were already
  checked); a run of many polygons prints each polygon's slow-ledger failures; and the soil-heat debug
  check and the per-layer face check read a NaN as a failure. Bit-for-bit for every run whose residuals are
  finite. (#123)
- A water layer a sublimating pack left with round-off water, and so a meaningless temperature, no longer has that
  temperature read: the stage fuses it into its neighbour, or lets a lone one skip the compaction and grain growth
  that read it (a Debug build stopped on the overflow). Water and energy are conserved exactly; only runs that
  leave such a layer differ, at round-off. (#125)
- The canopy air is counted per kilogram of dry air (a mixing ratio, an enthalpy per kilogram of dry air
  and one dry-air mass), so evaporation adds vapour to the box without displacing air from it. Counted per
  kilogram of moist air at a fixed mass, the box pushed out as much air as the vapour it took in, and
  that air's enthalpy (about 8 W/m2 at 3 mm/day of evaporation) was reported as sensible heat and taken
  back in the outflow-enthalpy term, where the energy budget closed over it. The outflow enthalpy is now
  summed from its fluxes, and a new budget checks every step that the reported H, the exported vapour's
  enthalpy and the drainage's are all the enthalpy the column exported. (#134)

## [0.4.1] - 2026-10-26

The first ED-MORE release: MEDS v0.4.0 renamed and moved to the EDmodel organization, with its
model, Python package, tools and examples. A run gives MEDS v0.4.0's numbers bit for bit, hence a
patch version; the names change, and the Upgrading notes list them.

### Upgrading

- MEDS is now ED-MORE. The config files are `ed_config_main.toml`, `ed_config_pft.toml` and
  `ed_io_config.toml`, and output files start with `ED` instead of `meds`; config keys and output
  variables keep their names. The executable is `edmore` (was `meds_main`), the library
  `libedmore.so` (was `libmeds.so`), the CMake options `ED_*` (were `MEDS_*`), and source files and
  modules start with `ed_` (were `meds_`). (#4)
- The Python package is `edmore` (was `meds`): `import edmore.plant`, `python -m edmore.model`. It
  finds the library through `EDMORE_LIB` and the program through `EDMORE_MAIN` (were `MEDS_LIB` and
  `MEDS_MAIN`). The forcing-file writer is `edmore.forcing` (was `scripts/meds_forcing_file.py`). (#40)
- The input tools are in `scripts/prepare_input/`: `era5/`, `flux_tower/`, `census/`, `co2/` and
  `pft_traits/` (were `scripts/prepare_era5/`, `prepare_flux_tower/`, `prepare_census/`, `prepare_co2/`
  and `pft_traits/`); `scripts/calibrate_fast/` stays. The install scripts read `EDMORE_ASSUME_YES`
  (was `MEDS_ASSUME_YES`). (#41)
- `post_proc/` is gone; its plotters live with the examples that use them:
  `plot_site_timeseries.py`, `plot_forest_structure.py`, `plot_landscape_3d.py` and
  `animate_landscape_growth.py` in `examples/example03_demography/`, `plot_pft_size.py` in
  `examples/example05_forest_regeneration/`. The examples' configs are `ed_config_*.toml` (were
  `meds_config_*.toml`), and their scripts take `--edmore` (was `--meds-main`). (#42)
- The conda environment is `edmore` (was `meds`): `mamba env create -f environment.yml`, then
  `conda activate edmore`. It needs Python 3.11 or later and brings CMake. (#43)
- ERA5-Land forcing files cut with `scripts/prepare_input/era5/make_forcing_file.py` before #81 hold
  the longwave as hourly means ending at the stamps, which the model reads half an hour late: cut
  them again. The archive is read correctly without any change. (#81)
- `edmore.plant.leaf.rubisco_kinetics` requires `vpd` [Pa], the leaf-to-air vapour pressure deficit,
  as a keyword argument, and the C function `ed_rubisco_kinetics` takes it after `pressure`: the
  constants depend on the air's vapour pressure. (#82)

### Added

- The model from MEDS v0.4.0: its source, science documentation, CMake build and shipped data (the
  CO₂ record and an example census). Its output is bit-for-bit that of MEDS v0.4.0. (#4)
- The Python package from MEDS v0.4.0: the leaf, phenology and canopy kernels, the demography
  engine, the whole coupled model with the time loop in Python, and config editing; `pip install
  python/` builds it with the library inside. (#40)
- The tools from MEDS v0.4.0, with their tests: ERA5-Land and flux-tower forcing, a census from a
  ForestGEO table, the CO₂ record, the PFT traits that follow published fits, and the calibration of
  the fast processes' parameters against a flux tower. (#41)
- The six examples from MEDS v0.4.0, with their figures: leaf gas exchange, canopy phenology,
  demography, a flux-tower column, forest regeneration and a regional run. Example 03's two
  animations are assets of the release. A test checks that the PFT and DBH-class axes of the output
  add up to the polygon totals. (#42)

[Unreleased]: https://github.com/EDmodel/ED-MORE/compare/v0.5.0...beta
[0.5.0]: https://github.com/EDmodel/ED-MORE/compare/v0.4.1...v0.5.0
[0.4.1]: https://github.com/EDmodel/ED-MORE/releases/tag/v0.4.1
