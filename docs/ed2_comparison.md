# ED-MORE for people who use ED2

ED-MORE is a ground-up reimplementation of [ED2](https://github.com/EDmodel/ED2) in Fortran 2018. This page
is for ED2 users. It goes process by process: what ED2 does, what ED-MORE does, where ED-MORE configures and
documents it, and how the two compare.

**The aim.** ED-MORE's biophysics is meant to do all that ED2's does, and more where the science allows:
radiation, canopy aerodynamics, the canopy air, leaf gas exchange, tissue energy and intercepted water, the
ground's surface, snow, soil heat and water, and plant hydraulics (§2). Plant ecophysiology (phenology,
respiration, allocation), demography, disturbance and soil biogeochemistry run in ED-MORE with schemes of
their own. Matching ED2 there is the work of later releases; §3 says where each stands.

**How each process is rated.**

- **Equal**: the same law with the same constants, at the shipped values or at a setting (§1.2).
- **Better**: ED-MORE does what ED2 does and more, or does it more exactly; the row says in what.
- **Different by design**: a different law, chosen on purpose; no setting gives ED2's.
- **ED2 only**: ED2 has it and ED-MORE does not. For plant ecophysiology, demography, disturbance and soil
  biogeochemistry, the later release of that area owns it.

A setting that reproduces an ED2 choice is an option ED-MORE offers; §1.2 lists them.

**Reference points.** ED2 is the mainline ED-2.2 code (Longo et al. 2019), read in its source and its
shipped `ED/run/ED2IN`: an ED2 option is named by its `ED2IN` key and "ED2's default" is the value in that
file; an ED2 routine is named as in the source. ED2's behaviour was read in the source, not found by running
ED2. ED-MORE keys are written `[block].key` and live in the main config, `ed_config_main.toml`, or the PFT
config, `ed_config_pft.toml` ([configuration](configuration.md)). Each ED-MORE claim names its key or the
section of its science page.

**ED-MORE has not been benchmarked against ED2.** No EDTS-style regression suite and no flux-for-flux
comparison exists. The examples fit and evaluate parts of ED-MORE against observations (their READMEs
report how well); what is verified across the whole code is internal: unit tests on several compilers,
per-step conservation ledgers, an exact restart and thread-invariant output. Treat the numbers an ED-MORE
run produces as a working model's numbers.

---

## 1. Summary

**What is the same.** An ecosystem is a size- and age-structured demographic hierarchy advanced on two
coupled timescales. Cohorts are plants of one plant functional type (PFT) in one size class; patches are
land sharing a disturbance history; fusion and fission keep resolution bounded. Underneath runs a
sub-daily biophysics loop (the fast loop): a multi-layer two-stream canopy radiative transfer, a prognostic
canopy air space, Monin–Obukhov aerodynamics, leaf photosynthesis with stomatal coupling, and a soil carried
as internal energy. It feeds the slow dynamics, run once per slow step (a day in the shipped configs):
growth, mortality, recruitment and disturbance.

### 1.1 Process by process

| Process | Status | In short |
|---|---|---|
| Radiation (§2.1) | equal; better | ED2's `ICANRAD = 2` two-stream for every band. Better: leaf and wood each with their own angle distribution and clumping, snow in the crowns, crowns buried in part, ED2's defects avoided (§9). ED2 only: horizontal shading, finite crowns, big leaf, shortwave into the snow pack, a soil-colour map |
| Canopy aerodynamics (§2.2) | equal; different by design | ED2's Massman closure with ED2's constants. Different: a constant drag coefficient, CLM5's surface layer and ground sublayer, the leaf boundary layer's Reynolds number and Churchill's combination |
| Canopy air space (§2.3) | equal; different by design | the same capacity bookkeeping. Different: its state per kilogram of dry air, its depth and a condensation sink |
| Leaf gas exchange (§2.4) | different by design; better | Farquhar–von Caemmerer–Berry with TPU; two water-stress limbs on the leaf water potential. Equal at a setting: Leuning stomata with the leaf boundary layer, two-sided conifer leaves, the tropical cold limit. Better: Medlyn stomata, Kelvin humidity, thermal acclimation |
| Tissue energy, intercepted water (§2.5) | better | separate leaf and wood energies relaxed exactly; per-PFT catch, liquid and snow capacities, unloading, a supply limit on evaporation. Interception is on by default and a setting turns it off. ED2 only: dew on dry wood |
| Ground surface (§2.6) | better; different by design | a litter layer ED2 does not have. Different: the pond inside the water solve; the ground's evaporation |
| Snow (§2.7) | better; equal | up to 12 layers, compaction, drift, grain albedo, partial burial. Equal: cover fraction and liquid holding. ED2 only: shortwave into the pack |
| Soil heat and water (§2.8) | different by design; better | implicit Richards on exact faces; ice-aware heat conduction. Equal: retention curves, three of four bottom boundaries. ED2 only: Cosby's pedotransfer, slope drainage, a peat class |
| Plant hydraulics (§2.9) | better; different by design | always on; nonlinear pressure–volume curves, solved implicitly with the soil. No setting turns it off as ED2's default does |
| Phenology (§3.1) | different by design | one cue kernel with per-PFT masks. ED2 only: prescribed phenology, chill days, a soil-water cue |
| Respiration (§3.2) | different by design | one temperature response for all tissues at 25 °C. ED2 only: storage respiration |
| Allocation (§3.3) | different by design | FATES PARTEH's daily ladder in place of `growth_balive` and `structural_growth` |
| Demography (§3.4) | different by design; equal | one growth-based mortality hazard; ED2's fusion and fission. ED2 only: frost and hydraulic mortality, seeds shared among patches, a curated PFT set |
| Disturbance (§3.5) | equal; ED2 only | ED2's treefall gaps. ED2 only: survivorship of the understory below one, fire, land use and harvest |
| Soil carbon (§3.6) | different by design; better | the CENTURY network as a carbon matrix with a steady-state spin-up. ED2 only: its shipped response forms, nitrogen |
| Numerics (§4) | better; equal at a setting | L-stable ESDIRK2 by default; ED2's Cash–Karp pair as an option; more conservation ledgers |
| Forcing (§5) | better; equal at a setting | terrain lapse, measurement heights, longwave synthesis. ED2's diffuse fraction and Weiss–Norman split as options. Different: the rain/snow ramp |
| Output, state files, restart (§6) | different by design; better | netCDF with every variable selectable per timescale; a restart that continues its files |
| Parallel runs and regions (§7) | different by design | OpenMP, byte-identical at any thread count; sites that differ in terrain. ED2 only: MPI |

### 1.2 Settings that give ED2's choice

| ED2's choice | ED-MORE setting | Read |
|---|---|---|
| canopy interception, always on (`LEAF_MAXWHC`) | `[fast].canopy_water_on = true` (the default) | [vegetation_energy_dynamics](science/vegetation_energy_dynamics.md), "The canopy's surface water" |
| Leuning stomata with the leaf boundary layer resolved (`ISTOMATA_SCHEME = 0`) | `[leaf_physiology].stomatal_model = "leuning"`, `use_boundary_layer = true` | [leaf_gas_exchange](science/leaf_gas_exchange.md) §3, §3.1 |
| Katul stomata (`ISTOMATA_SCHEME = 1`) | `stomatal_model = "katul"` | [leaf_gas_exchange](science/leaf_gas_exchange.md) §3.3 |
| conifer leaves transpiring from both sides (`effarea_transp = 2`) | `[pft].leaf_stomata_sides = 2` | [leaf_gas_exchange](science/leaf_gas_exchange.md), Parameters |
| tropical PFTs' cold limit of capacity at 10 °C (`Vm_low_temp`) | `[pft].capacity_low_temp = 283.15` | [leaf_gas_exchange](science/leaf_gas_exchange.md) eq. (3b) |
| the Cash–Karp Runge–Kutta pair (`INTEGRATION_SCHEME = 1`) | `[fast].time_integrator = "rk45"` (the soil water stays outside it, §4) | [numerical_scheme](science/numerical_scheme.md) §3 |
| Campbell retention | `[soil].retention = "campbell"`, with its parameters | [soil_biophysics](science/soil_biophysics.md) eq. (2) |
| van Genuchten from texture (`SOIL_HYDRO_SCHEME = 2`) | the `[maps]` soil maps | [soil_biophysics](science/soil_biophysics.md), "The column from the soil maps" |
| bedrock, free drainage, aquifer (`ISOILBC` 0, 1, 3) | `[soil].water_bottom_bc = "bedrock"`, `"free_drain"`, `"aquifer"` | [soil_biophysics](science/soil_biophysics.md), "Boundary conditions" |
| the bulk-wind floor (`UBMIN = 1.0`) | `[aerodynamics].ubmin = 1.0` | [canopy_aerodynamics](science/canopy_aerodynamics.md), Parameters |
| the eddy diffusivity under the canopy, with the plants' wakes (`kvwake`) | `[aerodynamics].ground_eddy_floor = 0.001`, `ground_eddy_scale = 0`, `gamma_g = 0`: ED2's form of the diffusivity (the ground's sublayer and the integral's limits stay ED-MORE's) | [canopy_aerodynamics](science/canopy_aerodynamics.md) §3 |
| the diffuse fraction of `IMETRAD = 5` | `[forcing].sw_partition = "logistic"`, `kd_midpoint = 0.5816`, `kd_slope = 8.6025` | [forcing](science/forcing.md) §6, eq. (7a) |
| the Weiss–Norman split (`IMETRAD = 2`) | `sw_partition = "weiss_norman"` | [forcing](science/forcing.md) §6 |
| the end points of ED2's rain/snow ramp | `[forcing].precip_all_snow_temp = 273.16`, `precip_all_rain_temp = 275.66` | [forcing](science/forcing.md) §7 |
| `INITIAL_CO2 = 410` | `[forcing].co2_source = "const"`, `co2_const = 410` | [forcing](science/forcing.md) §12 |
| `TREEFALL_DISTURBANCE_RATE = 0.0125` | `[demography].patch_disturbance_rate = 0.0125` | [demography](science/demography.md) §1 |
| no vegetation dynamics (`IVEGT_DYNAMICS = 0`) | `[demography].demography_on = false` (what still runs differs, §3.4) | [demography](science/demography.md) §7 |

The logistic and rain/snow rows give ED2's law only in part: §5 says how far.

### 1.3 What ED2 has that ED-MORE does not

- Fire (`INCLUDE_FIRE`), land use and logging (`IANTH_DISTURB`, `SL_*`, `CL_*`), nitrogen (`N_PLANT_LIM`,
  `N_DECOMP_LIM`).
- Horizontal shading (`IHRZRAD`), finite crowns (`CROWN_MOD`), the big-leaf mode (`IBIGLEAF`).
- Shortwave absorbed through the snow pack's layers; a soil-colour map (`SLCOL_DATABASE`) and the peat class.
- A drag coefficient that falls with leaf area density (`ICANTURB = 2`).
- Dew and frost on dry wood.
- Cosby's pedotransfer functions for Campbell's curve; slope-reduced drainage (`ISOILBC = 2`, `SLDRAIN`).
- A PAR share of shortwave that follows the clearness index (`IMETRAD = 5`); instantaneous and centred
  forcing records (`IMETAVG` 0 and 3).
- Prescribed phenology (`IPHEN_SCHEME = 1`), chill days, a soil-water drought cue.
- Storage respiration (`STORAGE_RESP_SCHEME`).
- Frost mortality, hydraulic mortality, carbon-balance mortality (`CBR_SCHEME`), seed exchange among a
  polygon's patches (`REPRO_SCHEME = 2`), understory survivorship of treefall below one.
- Vegetation, land-use and thermal-sum map databases (`VEG_DATABASE`, `LU_DATABASE`, `THSUMS_DATABASE`).
- ED2's 17-PFT parameter set, MPI, coupling to an atmospheric model (BRAMS), and any published
  benchmarking of ED-MORE against ED2.

**Who should use which.** If you need fire, land use, a nitrogen cycle, MPI or ED2's PFT parameter set,
stay on ED2. If you work on canopy biophysics, plant hydraulics, snow, sub-daily carbon–water coupling or
numerics, ED-MORE is a smaller codebase with its conservation and determinism properties spelled out.

---

## 2. Biophysics

### 2.1 Radiation

| | ED2 | ED-MORE | Status |
|---|---|---|---|
| Canopy solver | `ICANRAD = 2`: a multi-layer two-stream, one layer per cohort (`sw_two_stream`, `lw_two_stream`) | the same two-stream for every band (visible, near infrared, thermal), one layer per cohort, by an O(N) adding method in absolute W m⁻² ([canopy_radiation_transfer](science/canopy_radiation_transfer.md) §3) | equal |
| Leaf and wood angles, clumping | one orientation factor per PFT for leaf and wood together; clumping on the leaves only | a Beta angle distribution each for leaf and wood with the exact Ross G (`[pft].leaf_angle_*`, `wood_angle_*`); `leaf_clumping` and `wood_clumping` (§1–§2) | better: the wood has its own angles and clumping |
| Sunlit and shaded leaves | none: each cohort's mean light | none | equal |
| Snow on the crowns | no optics of its own | the crowns' snow reflects and transmits on its cover (`[fast].surf_snow_reflect_*`, `surf_snow_transmit_*`) | better |
| Bare soil | CLM's dry and saturated albedos by colour class (`ISOILCOL`), brightening as the top layer dries; a colour map; a peat branch | the same law, its class's albedos set per site (`[soil].albedo_*`; CLM5 class 9 by default) (§4) | equal; ED2 only: the map and the peat branch |
| Shortwave in the snow pack | penetrates the layers, falling as exp(−20 d) over the depth (`sfcrad_ed`) | the pack's top layer absorbs it all ([ground_surface_layers](science/ground_surface_layers.md) §3) | ED2 only |
| Horizontal shading, finite crowns, big leaf | `IHRZRAD`, `CROWN_MOD`, `IBIGLEAF` (none is the default) | none | ED2 only |

ED2's own surface-water albedo and its two-stream carry defects that ED-MORE's port avoids (§9). How the
code maps onto ED2's is in §9 too.

### 2.2 Canopy aerodynamics

| | ED2 | ED-MORE | Status |
|---|---|---|---|
| Roughness, displacement, wind in the crowns | `ICANTURB = 2`: Massman (1997) from the canopy's drag profile, with `c1_m97`, `c3_m97`, `infunc` | the same closure over the cohorts' crowns, exact with no layer grid, with ED2's constants (`stress_ratio_dense`, `stress_ratio_rate`, `roughness_sublayer`) ([canopy_aerodynamics](science/canopy_aerodynamics.md) §5) | equal |
| Drag coefficient | falls with the leaf area density, `cdrag1 + cdrag2/(1 + exp(cdrag3·LAD))` | constant per PFT, `[pft].drag_coefficient` (0.2, ED2's `cdrag0`) | different by design |
| Surface layer | `ISFCLYRM = 3`: Beljaars–Holtslag, `RIBMAX = 0.5`; one roughness for heat and momentum | CLM5's Monin–Obukhov functions (`zeta_m`, `zeta_t`, `zeta_max_stable` 0.5); one roughness for heat and momentum (§2) | different by design |
| Floors | `UBMIN` 1.0, `UGBMIN` 0.25, `USTMIN` 0.10 m s⁻¹ | `ubmin` 0.65, `ugbmin` 0.25, `ustmin` 0.10 | equal at a setting (`ubmin = 1.0`) |
| Ground to canopy air | a bare-ground term in series with the integral of the canopy's eddy diffusivity, ED2's `kvwake` plus a term following the wind, `tprandtl` 0.74 | CLM5's soil sublayer over the pack, litter and soil by their exposed shares, in series with the same integral (`prandtl_turbulent` 0.74), its floor `ground_eddy_scale` (0.004) and `ground_eddy_floor` (0), times a stability factor `gamma_g` (§3, eq. (7)) | different by design; ED2's form of the diffusivity at a setting |
| Leaf and wood boundary layers | flat-plate and cylinder Nusselt numbers, forced and free added; Re formed with the thermal diffusivity | ED2's coefficients; Re with the kinematic viscosity (1.42 times ED2's); forced and free combined as Churchill (1977) (§4) | different by design |
| Conductances within a step | re-solved at each integrator stage (`canopy_turbulence8`) | re-solved at each stage (§2, "Re-solved at every integrator stage") | equal |

ED2's bare-ground conductance is $`u_*\,\mathrm{temp1}`$, the canopy air's own factor to the atmosphere, so
bare ground crosses the surface layer twice. ED-MORE takes CLM5's soil coefficient,
$`\kappa u_*/(0.13\,(z_{0g}u_*/\nu)^{0.45})`$, which spans only the layer between the ground and its
roughness height, so bare ground's resistance to the reference height is CLM5's. The ground's roughness is
the log mean of `snow_rough`, `litter_roughness` and `soil_rough` by their exposed shares (§1). With
`ground_eddy_scale = 0`, `ground_eddy_floor = 0.001` and `gamma_g = 0` the air's diffusivity takes ED2's
form, the wind-following term plus `kvwake`; its integral runs from the ground's roughness height to the
canopy air's level, and its stability is the CLM5 surface layer's. The leaf boundary layer's Reynolds
number is $`u\ell/\nu`$, its definition, where ED2 forms $`u\ell/\alpha`$, so a laminar leaf's forced
conductance is 1.19 times ED2's; the cube root of the sum of cubes is below the sum wherever both terms are
non-zero.

### 2.3 Canopy air space

| | ED2 | ED-MORE | Status |
|---|---|---|---|
| State | enthalpy and specific humidity per kilogram of moist air, and CO₂, in the integrator's state | the enthalpy and the vapour per kilogram of dry air (a mixing ratio), and CO₂, implicit in each stage's exchange with the atmosphere; evaporation adds vapour to the box's dry air and displaces none ([canopy_air_space_biophysics](science/canopy_air_space_biophysics.md), "The canopy air's three variables") | different by design |
| Depth | the canopy cohorts' mean height weighted by basal area, at least 5 m (`update_patch_derived_props`) | the tallest cohort plus `[aerodynamics].canopy_freeboard` (5 m), at least `min_canopy_depth` (5 m) | different by design |
| Change of depth | the air's capacity change booked in the budgets | the same on the box's dry-air mass, `cas_capacity_change`, written as `mean_budget_cas_cap_*_py` ("The dry-air mass between steps") | equal |
| Saturated air | `supersat_ok = .false.`: evaporation into saturated air stops; no sink | supersaturated air condenses through a sink of time scale 300 s (`cas_condensation`); the condensate joins the ground's water layer | different by design |

### 2.4 Leaf gas exchange

| | ED2 | ED-MORE | Status |
|---|---|---|---|
| Photosynthesis | `IPHYSIOL = 2`: Collatz et al. (1991) with Q10 responses | Farquhar–von Caemmerer–Berry with Rubisco, RuBP-regeneration and triose-phosphate limits; Collatz C4; Arrhenius or peaked responses (`[leaf_physiology].temp_response_form`) ([leaf_gas_exchange](science/leaf_gas_exchange.md) §2) | different by design; closest to `IPHYSIOL = 3` |
| Cold limit of capacity | `Vm_low_temp` 4.7137 °C, 10 °C for tropical PFTs | `[pft].capacity_low_temp` 277.8637 K (4.7137 °C), slope `capacity_low_temp_slope` 0.4 (eq. (3b)) | equal; tropical at a setting |
| Stomata | `ISTOMATA_SCHEME`: Leuning (default) or Katul | `[leaf_physiology].stomatal_model`: Leuning, Medlyn (the reference config's) or Katul, one Cᵢ solver for the three (§3, §5) | better: Medlyn added; equal at a setting |
| Leaf boundary layer in the solve | always: the leaf-surface CO₂ and vapour deficit | with `use_boundary_layer = true`: the leaf-surface CO₂ and deficit $`D_s`$ (eq. (5a)); without it the canopy air's | equal at a setting |
| Stomata on both sides | conifers (`effarea_transp = 2`) | `[pft].leaf_stomata_sides` (1 by default, 2 for both sides) | equal at a setting |
| Water stress | `H2O_PLANT_LIM = 2`: a supply–demand factor from the rooting zone's water | two limbs on the leaf water potential: capacity on the current, stomata on the predawn (`[pft].wstress_*`, `stomata_psi_onset`) (§4, §4.3) | different by design |
| Humidity in the leaf | saturated | Kelvin's humidity of the leaf's water, which lets a moss dry and rewet (§3.4) | better |
| Thermal acclimation | none | Kattge and Knorr (2007), `[leaf_physiology].thermal_acclimation`, off by default (§2, "Thermal acclimation") | better (an option) |

The C4 initial slope: ED2 sets `kp = klowco2·vm`, so it inherits Vcmax's temperature response, its
high-temperature deactivation included; ED-MORE gives `kp25` Vcmax's activation and deactivation set, as it
does TPU. The leaf water potential the stomata read is the step's start, held through the stages, as ED2
holds it through `DTLSM`.

### 2.5 Tissue energy and intercepted water

| | ED2 | ED-MORE | Status |
|---|---|---|---|
| Leaf and wood energy | `IBRANCH_THERMO = 1`: branches and leaves as one pool | separate leaf and wood energies per cohort, each relaxed exactly over the step ([vegetation_energy_dynamics](science/vegetation_energy_dynamics.md), "One formulation: the tissue relaxes exactly") | better: as `IBRANCH_THERMO = 2`, exact |
| Longwave within a step | the canopy radiation runs once per `DTLSM`; each tissue's and the ground's net longwave is held over the step, at the temperatures of its start | the same: every emitter at its start-of-step temperature, no emission slope in any balance, so a temperature change reaches the longwave one step later ([vegetation_energy_dynamics](science/vegetation_energy_dynamics.md), "The longwave is held over the step") | equal |
| Heat capacity | the leaves plus a share of the branches (`calc_veg_hcap`) | the leaves; the whole wood with the water it holds ("The store is ON, and how its capacity is sized") | different by design |
| Interception | always on: the catch scaled by the closed-canopy fraction, one capacity (`LEAF_MAXWHC` 0.11) | with `[fast].canopy_water_on = true` (the default): a Beer catch per cohort (`[pft].leaf_intercept_k`, `wood_intercept_k`), drip to the cohort below, liquid and snow capacities (`*_surf_water_max` 0.1, `*_surf_snow_max` 6 kg m⁻²), the wind unloading snow (`canopy_snow_unload_length`) ("The canopy's surface water") | better; equal at a setting |
| Evaporation of the caught water | from the wet fraction, $`(W/W_{max})^{2/3}`$; capped by the water held only in the hybrid integrator | from the wet fraction, the same power (`[fast].surf_water_cover_exponent`), at most the water held and caught in the step: a supply limit with no parameter ("The canopy's surface water") | better: the supply limit on every integrator |
| Dew and frost | on the whole leaf and wood area (`rk4_derivs`) | the leaves' on their wet share and, through the stomatal pathway, on their dry share ([leaf_gas_exchange](science/leaf_gas_exchange.md) §3.5); the wood's on its wet share only | leaves equal; ED2 only: dew on dry wood |
| Heat of rain and snow | rain at max(T₃, T), snow at min(T₃, T) | rain at the canopy-air top's temperature, snow no warmer than T₃ ([forcing](science/forcing.md) §8, Step 2) | snow equal; rain different by design |
| Buried plants | a cohort no taller than the pack is buried whole, at the snow's temperature (`initp2modelp`) | the pack buries a crown from its base (`[allometry].crown_base_fraction`, `snow_bending`) ("Buried tissue"; [ground_surface_layers](science/ground_surface_layers.md) §6) | better |

### 2.6 Ground surface

| | ED2 | ED-MORE | Status |
|---|---|---|---|
| Litter | none on the ground (litter is soil carbon only) | a porous layer of the litter's mass that insulates, holds and evaporates water and carries its own energy (`[ground_surface_layer.litter]`; [ground_surface_layers](science/ground_surface_layers.md) §1, §3, §4) | better |
| Ponded water, infiltration, runoff | temporary surface-water layers; `IPERCOL = 0`; runoff after `RUNOFF_TIME` (3600 s) | the pond is the water layer's free water, a node of the soil–plant water solve; above `[ground_surface_layer.water].pond_capacity` (5 kg m⁻²) it runs off (§4) | different by design |
| Ground evaporation | `IED_GRNDVAP = 0`: a modified Lee–Pielke factor | Philip's humidity of the pores through a dry surface layer (`[soil].dsl_dmax`, `dsl_theta_init`); the litter and the soil evaporate as separate stores ([soil_biophysics](science/soil_biophysics.md), "The soil water column") | different by design |

### 2.7 Snow

| | ED2 | ED-MORE | Status |
|---|---|---|---|
| Layers | up to `NZS` (4) | up to 12, CLM5's layering, five at the default `[ground_surface_layer.water].layer_bottoms` ([ground_surface_layers](science/ground_surface_layers.md) §2) | better |
| Density | no compaction | fresh snow's density from the air temperature and the wind; compaction; wind drift (§2) | better |
| Albedo | 0.518 visible, 0.435 near infrared, blended with the damp soil's by the liquid fraction (reversed, §9) | from the grains' radius, which grows; liquid, ice and firn albedos (`albedo_*_liquid`, `albedo_*_ice`) (§3, "The ground's radiation") | better |
| Cover of the ground | Niu and Yang (2007), capped at 0.99 | the same law and constants (eq. (11)) | equal |
| Liquid held in the pack | a tenth of its mass | `liquid_holding_frac` 0.10 | equal |
| Shortwave inside the pack | penetrates the layers | absorbed by the top layer | ED2 only |

### 2.8 Soil heat and water

| | ED2 | ED-MORE | Status |
|---|---|---|---|
| Water flow | explicit in the integrator's state; a face takes the thickness-weighted geometric mean of its nodes' conductivities | implicit mixed-form Richards on adaptive sub-steps, one network with the pond and the plants; faces of Kirchhoff half-cells in series ([soil_biophysics](science/soil_biophysics.md), "Why half-cells"; [soil_plant_water](science/soil_plant_water.md) §3) | different by design |
| Retention | `SOIL_HYDRO_SCHEME = 0`: Campbell with Cosby's pedotransfer; `= 2`: van Genuchten after Hodnett and Tomasella (2002) | `[soil].retention`: van Genuchten or Campbell from parameters; with the `[maps]` soil maps, Hodnett and Tomasella with Ottoni et al. (2019) conductivity ("Hydraulic parameters from soil texture") | equal; ED2 only: Cosby's pedotransfer |
| Frozen soil | ice impedes the flow | ice impedes each half-cell, $`10^{-6\,\theta_{ice}/\theta_{sat}}`$ (CLM5); cryosuction ("Frozen soil") | different by design |
| Bottom | `ISOILBC`: bedrock, free drainage, slope drainage (`SLDRAIN`), aquifer | `[soil].water_bottom_bc`: `"bedrock"`, `"free_drain"`, `"aquifer"`; a leaky base only from the soil maps ("Boundary conditions") | equal for 0, 1, 3; ED2 only: slope drainage |
| Heat | in the integrator's state; conductivity counts liquid water only | implicit backward Euler on internal energy, ice-aware conductivity (eqs. (9)–(11)); a no-flux base or an anchor below the column (`thermal_bottom_bc`, `deep_temp`, `deep_depth`) ("The soil thermal column") | better: ice in the conductivity |
| Organic soil | a peat texture class | per-layer values; the maps' organic carbon enters the saturated water content | ED2 only: the peat class |

Freezing needs no option in either model: both carry the soil as internal energy. The residual water content
is floored as ED2 floors it and the pore connectivity −1 is ED2's. The aquifer face keeps ED2's mean
conductivity.

### 2.9 Plant hydraulics

| | ED2 | ED-MORE | Status |
|---|---|---|---|
| On or off | `PLANT_HYDRO_SCHEME` 0 (off, the default), 1, 2 | always on ([plant_hydraulics](science/plant_hydraulics.md)) | different by design: no setting turns it off |
| Stores | leaf and wood with constant capacitance, outside the integrator (`plant_hydro`) | leaf and wood with nonlinear pressure–volume curves (§2) | better |
| Conductance | xylem vulnerability | Kirchhoff-integrated xylem conductance (§3), the leaf's conductance in series (`leaf_kmax`), a Gardner soil-to-root conductance per layer (§4) | better |
| Solve | once per step, explicit | implicit with the soil water, one network ([soil_plant_water](science/soil_plant_water.md) §3) | better |
| Redistribution | none | none: a layer drier than the wood gives and takes nothing (§4) | equal |

The sapwood conductivity against wood density is Xu et al. (2016) as ED2 codes it (`PLANT_HYDRO_SCHEME = 2`),
computed outside the model by `scripts/prepare_input/pft_traits`. Rooting depth follows height. Growing tissue
takes its water from the rooted soil, with its enthalpy ([conservation](science/conservation.md) §3).

---

## 3. Ecophysiology, demography and soil carbon

ED-MORE runs each of these with a scheme of its own. Parity with ED2 is the work of later releases: plant
ecophysiology (phenology, respiration, allocation), demography, disturbance and soil biogeochemistry.

### 3.1 Phenology and leaf traits

| | ED2 | ED-MORE | Status |
|---|---|---|---|
| Leaf phenology | `IPHEN_SCHEME` −1…4 (2 shipped), one scheme per run | one cue kernel: daily cues set smoothed flush and shed tendencies; per-PFT masks choose temperature (degree days), hours of light and water (the predawn leaf potential against the turgor-loss point); evergreen is a leaf-cover floor (`[phenology]` in the PFT file; [plant_phenology](science/plant_phenology.md) §1–§6) | different by design; deciduous habits coexist in one run |
| Prescribed phenology, chill days, a soil-water cue | `IPHEN_SCHEME = 1` (`PHENPATH`); chill days; soil water | none | ED2 only |
| Leaf traits in shade | `TRAIT_PLASTICITY_SCHEME` (0 shipped) | SLA, Vcmax25, Rd25 and leaf turnover acclimate to the leaf area above, `[trait_dynamics].trait_plasticity_on`, off by default ([plant_traits](science/plant_traits.md)) | closest to option 3; it ports `update_cohort_plastic_trait` |

Phenology's thresholds are site- and biome-specific: a bright-hours senescence trigger set for a tropical
dry season, used at a temperate site, strips the canopy every summer. Fit the cues to the site, as
[example 02](../examples/example02_canopy_phenology/README.md) does.

### 3.2 Respiration

| | ED2 | ED-MORE | Status |
|---|---|---|---|
| Maintenance | Q10 at 15 °C with logistic limits; stem after Chambers et al. (2004) (`ISTEM_RESPIRATION_SCHEME = 1`); root at the soil temperature over each cohort's rooting depth | one temperature response for leaf, stem and root, at 25 °C (`temp_response_form`); stem after Chambers et al. (2004), surface-based, with an optional sapwood term (`stem_resp_sapwood25`); root per soil layer on the patch's root profile ([plant_respiration](science/plant_respiration.md) §2–§4) | different by design |
| Growth respiration | a tax on GPP at `growth_resp_factor`, split among the tissues by `GROWTH_RESP_SCHEME = 1` | on realized growth, emitted to the canopy air over the next day's fast steps (`[pft].growth_resp_factor`; §5–§6) | different by design |
| Storage respiration | a flux to the canopy air, split among the tissues by `STORAGE_RESP_SCHEME = 1` | none (§7) | ED2 only |

A rate taken from ED2 or from Chambers et al. is converted once from 15 °C to 25 °C, when the PFT parameters
are written.

### 3.3 Allocation and allometry

| | ED2 | ED-MORE | Status |
|---|---|---|---|
| Allocation | `growth_balive` daily, `structural_growth` monthly (`ISTRUCT_GROWTH_SCHEME = 1`) | FATES PARTEH hypothesis 1: four pools with allometric targets, a priority ladder each slow step, wood the residual; resorption of shed leaves and roots ([plant_carbon_allocation](science/plant_carbon_allocation.md) §1–§2) | different by design |
| Allometry | `IALLOM = 3` | biomass after Chave et al. (2014) eq. 4; height `IALLOM = 3`'s power law or Chave's curve, per PFT (`[allometry]`; "The size allometry") | height equal; biomass different by design |

The leaf-area coefficient `lai_b1` = 0.4677/2 comes from ED2's `size2bl` leaf fit,
bleaf = `c14f15_bl_xx(1)`/(SLA·C2B)·(D²H)^0.6410495: SLA·bleaf, the leaf area, does not depend on SLA, so
ED-MORE uses it directly. The wood area index is ED2's `wai` form, b1·D^b2, and the sapwood fraction ED2's
`dbh2sf`. `root_to_leaf_ratio` is ED2's `q`.

### 3.4 Demography

| | ED2 | ED-MORE | Status |
|---|---|---|---|
| Mortality | `CARBON_MORTALITY_SCHEME = 0`, a density-independent rate, frost mortality, treefall; `HYDRAULIC_MORTALITY_SCHEME` (off) | one hazard, Camac et al. (2018), on the moving-average diameter growth, plus treefall; a cohort with no leaves and no storage dies (`[pft].mort_*`; [demography](science/demography.md) §1) | different by design, closest to `CARBON_MORTALITY_SCHEME = 2`; ED2 only: frost and hydraulic mortality |
| Recruitment | `REPRO_SCHEME = 2`: seeds shared among the polygon's patches; a recruit costs its whole plant at `hgt_min`, live tissue, structural wood and storage (`reproduction_driver`) | recruits in the parent patch plus a per-PFT seed rain (`seed_rain_recruits`), each costing its whole plant at `min_recruit_height` (§1, Recruitment) | ED2 only: seeds shared among patches |
| Fusion and fission | `fuse_fiss_utils`; `MAXCOHORT` 80, `MAXPATCH` 30 | ED2's criteria: cohorts by height, patches by cumulative-LAI light profiles (`max_cohort` 60, `max_patch` 12) (§3, §4) | equal |
| A frozen stand | `IVEGT_DYNAMICS = 0`: the initial state is kept | `[demography].demography_on = false`: no growth in size, mortality, recruitment or restructuring; phenology, allocation, storage and soil carbon run, and the growth the stand cannot take leaves it as frozen growth carbon (§7) | different by design |
| Growth forms | trees, grasses, lianas | `[pft].growth_form`: tree, grass, moss; a grass or moss runs only in a frozen stand ([configuration](configuration.md), "The PFT file") | different by design |

Each restructuring operator has its own switch under `demography_on` (`recruitment_on`, `cohort_fusion_on`,
`cohort_fission_on`, `patch_disturbance_on`, `patch_fusion_on`); the cull and patch termination run whenever
`demography_on` does. Cohort and patch ids are never reused, so a reader can follow a cohort through the
output ([diagnostics](science/diagnostics.md) §3).

### 3.5 Disturbance

| | ED2 | ED-MORE | Status |
|---|---|---|---|
| Treefall | `TREEFALL_DISTURBANCE_RATE` 0.0125 yr⁻¹; plants of 10 m or more die (`treefall_hite_threshold`), shorter ones survive with a probability of 0.10 (0.25 for grasses, `treefall_s_ltht`) | `[demography].patch_disturbance_rate` 0.014 yr⁻¹; plants of `disturbance_survive_height` (10 m) or more die, shorter ones all survive ([demography](science/demography.md) §1, §4) | equal form, rate at a setting; ED2 only: understory mortality |
| Fire | `INCLUDE_FIRE` | none | ED2 only |
| Land use, harvest | `IANTH_DISTURB` | none | ED2 only |

### 3.6 Soil carbon

| | ED2 | ED-MORE | Status |
|---|---|---|---|
| Pools | `DECOMP_SCHEME` 0–5 (2 shipped): CENTURY pools, three active (0–4) or five (5) | a seven-pool CENTURY carbon matrix with a lignin tracer; `"ed2"` has the topology of schemes 0–4, `"century5"` of scheme 5 ([soil_carbon](science/soil_carbon.md) §2) | equal topology |
| Rates | by scheme | `[soil_carbon]` keys, scheme 2's by default | equal to scheme 2 |
| Temperature and moisture | scheme 2: logistic limbs; scheme 5: power laws | scheme 0's capped exponential in temperature and its exponential moisture limbs (§4) | different by design: the shipped scheme's forms are not offered |
| Steady state | none | a semi-analytic spin-up (§8) | better |
| Nitrogen | `N_PLANT_LIM`, `N_DECOMP_LIM` | none | ED2 only |

---

## 4. Numerics

The reference is [numerical_scheme](science/numerical_scheme.md); this section gives what an ED2 user needs
first.

| | ED2 | ED-MORE | Status |
|---|---|---|---|
| Integrator | `INTEGRATION_SCHEME = 1`, named fourth-order Runge–Kutta: the Cash–Karp 5(4) pair, committing the fifth order (`rk4_coms`); Euler and Heun deprecated, a hybrid under development | `[fast].time_integrator = "esdirk2"`: two stages, second order, L-stable, the leaf and canopy air solved by a 2×2 Newton in every stage (§3) | better: stable on stiff steps |
| Explicit option | the same | `"rk45"`: the same Cash–Karp tableau; a step it cannot finish is redone on ESDIRK2 (`mean_work_rk45_rescue_py`) | equal tableau at a setting |
| Tolerance | `RK4_TOLERANCE` 0.01, a maximum over the state | `[fast].rtol` (2×10⁻³; at most 10⁻⁴ for `"rk45"`), a weighted RMS over the canopy air and the soil heat (eq. (3)) | different by design |
| Soil water | in the integrator's state | the soil–plant water network, once per step, on both integrators ([soil_plant_water](science/soil_plant_water.md) §3) | different by design |
| Frozen coefficients | photosynthesis and plant hydraulics once per step, before the integrator | the same (`build_frozen`, §2) | equal |
| Fast step | `DTLSM` (600 s) | `[fast].dt_fast`, required (900 s in the shipped configs), an accuracy setting (§5a) | equal |
| Budgets | energy, water, CO₂ and carbon every step, relative tolerances; a breach stops the run | seven ledgers every fast step (the canopy air's energy, water and CO₂; the soil's energy and water; the whole patch's energy and water), the split of the enthalpy outflow into its named parts, the soil faces' water, and a slow-step ledger; a breach is reported, and stops the run with `[fast].debug_error = true` (§5b; [conservation](science/conservation.md)) | better: more ledgers, the slow step's too |
| Work counters | error tallies (not compared) | `mean_work_*_py` outputs, written by default ([diagnostics](science/diagnostics.md) §4, "The numerics counters") | better |
| Vapour pressure | Murphy and Koop (2005); latent heat linear in temperature | Ambaum (2020) over liquid and ice, blended on the liquid fraction; latent heat linear in temperature | different by design |

**What is frozen.** Both models make the same semi-discretisation choice: photosynthesis, stomatal
conductance, dark respiration, canopy radiative transfer and plant hydraulic fluxes are computed once per
fast step and held while the integrator advances the state. Refining the step refines the freeze and the
discretisation together, so a more accurate integrator at a given step eventually stops helping. The
canopy-air to atmosphere conductances are not frozen: both models re-solve them at every stage. Freezing them
gave a sustained period-2 oscillation in canopy-air temperature while every budget closed: conservation is
not stability.

**The run loop.** ED2's `ed_model` is one time loop at `DTLSM`: each step the canopy radiation and the
integrator advance every site, the step that ends a day calls `veg_dynamics_driver`, with the month's and
year's operators at their boundaries, and the output is written at its intervals. ED-MORE's loop is the slow
step, with the fast loop nested in it (`polygon_step`, `advance_one_step`); a month's or year's
restructuring is marked owed at the boundary and done at the start of the next slow step
([order_of_processes](science/order_of_processes.md) §1–§2, §5). The energy-to-temperature inverter is ED2's `uextcm2tl` and `uint2tl`.

---

## 5. Forcing

| | ED2 | ED-MORE | Status |
|---|---|---|---|
| Format | HDF5 drivers listed in `ED_MET_DRIVER_HEADER` | `[forcing].format`: `"default"` (time series at a list of points) or `"ERA5land"` (one netCDF file per variable per month on the 0.1° grid; a region requires it) ([forcing](science/forcing.md) §1) | different by design |
| Gaps | — | none filled: a NaN in a required field stops the run (§10) | — |
| Record averaging | `IMETAVG` 0–3 (instantaneous, ending, beginning, centred) | `[forcing].avg_convention`: `"end"` or `"begin"`; sub-daily shortwave conserves the interval mean on the model sun (§3, §5) | equal for 1 and 2; ED2 only: 0 and 3 |
| Shortwave partition | `IMETRAD` 0–5; 5 shipped: a logistic diffuse fraction of the clearness index (`short_bdown_clearidx`) with a PAR share that follows it (Tsubo and Walker 2005) | `[forcing].sw_partition` (required): `"clearidx"` (Erbs et al. 1982), `"logistic"`, `"weiss_norman"` (ED2's `short_bdown_weissnorman`) or `"passthrough"`; PAR shares `fpar_beam`, `fpar_diffuse` (ED2's constants) (§6) | equal at a setting for the diffuse fraction and Weiss–Norman; ED2 only: the varying PAR share |
| Longwave | required in the driver | from the file, or synthesized (`lwdown_source = "synthesize"`, `lw_clear_form` Brutsaert or Idso, a cloud correction) (§11) | better |
| Rain and snow | Jin et al. (1999): liquid share 0.2 (T − T₃) up to T₃ + 2 K, then all rain by T₃ + 2.5 K | linear between `precip_all_snow_temp` and `precip_all_rain_temp` (T₃ ∓ 1 K by default), optionally on the wet bulb (`precip_wet_bulb_weight`) (§7) | different by design; ED2's end points at a setting |
| Heights | one reference height | `tq_height`, `wind_height`, `height_above` (`"zero_plane"` or `"ground"`); a reanalysis's open-terrain wind brought to the canopy (`wind_exposure`); each patch's surface layer from its own displacement (§8) | better |
| Terrain | `calc_met_lapse` exists but is bypassed | temperature, pressure, humidity and longwave lapsed from the forcing cell's elevation to each site's; each site's slope and aspect on the direct beam (§8, Step 1) | better |
| CO₂ | `INITIAL_CO2` or the driver | `[forcing].co2_source`: a constant (`co2_const`) or a series (`co2_file`) read on model time (§12) | equal |
| Recycling | `METCYC1`, `METCYCF` | `recycle`, `recycle_start`, `recycle_end`, day-of-year exact (§9) | equal |

What the forcing code takes from ED2: the sample a step reads is ED2's `cgrid%metinput`, passed as an
argument; wind is interpolated as a squared speed, as ED2's `vels`; the Weiss–Norman split keeps ED2's visible
diffuse term and its behaviour just above the grazing cutoff (§6); `great_circle_distance` ports ED2's
`dist_gc` and `nearest_grid_index` the loop of `match_poly_grid`; a recycled year maps into its window as
ED2's `year_use` does, with 29 February becoming 28 February in a non-leap file year. With ED2's logistic
coefficients the clearness index still differs a little: ED2 divides by 1353.3 W m⁻² times cos z, and
ED-MORE's extraterrestrial irradiance carries the Earth–Sun distance factor (§6).

---

## 6. Output, state files and restart

| | ED2 | ED-MORE | Status |
|---|---|---|---|
| Format | HDF5 | netCDF through the C library | different by design |
| Statistics | means; `IQOUTPUT` adds a mean diurnal cycle | `mean_<x>`, the period's mean; `<x>`, the state at its end; `diel_<x>`, the mean diel cycle (`[output].diel_interval`) ([diagnostics](science/diagnostics.md) §4) | equal |
| Selection | a schema per file type (`IFOUTPUT`, `IDOUTPUT`, `IMOUTPUT`, `IQOUTPUT`, `IYOUTPUT`, `ITOUTPUT`) | each variable selectable per tier by name or pattern in `[output].io_config`; four tiers, sub-daily, daily, monthly, annual (§5) | better |
| Axes | polygon, site, patch, cohort | also soil layer, PFT, diameter class, and patch × soil layer (§3) | better |
| Discovering variables | the source | `edmore --dump-io-config` | better |
| State files | `ISOUTPUT`, `FRQSTATE` | `[output].state_write`, `state_interval`, and one at the end; a `state_format` attribute ([order_of_processes](science/order_of_processes.md) §6, "The state file") | equal |
| Restart | `RUNTYPE = 'HISTORY'` | `[init].init_mode = 2`; the run continues the output files its first record belongs to; the restart is exact (the test `restart_exact`) ([configuration](configuration.md), "Output") | better: tested exact |

Three conventions matter for analysis code. Sub-daily variables share a name with their coarse namesakes, and
a variable put on a tier it has no value for is rejected at start-up. Cohort and patch axes are forbidden on
the annual tier, because a window longer than a month would straddle the disturbance restructuring. And
**the cohort order of the output is the month's, not the day's**: ED2 changes its plants' size and number
once a month, so its stand keeps one order through the month, while ED-MORE changes them every slow step;
every record of a month is written in the month's end order, keyed by cohort id
([diagnostics](science/diagnostics.md) §3, "The cohort order of a month's records").

What the output takes from ED2: the temporal reduction follows ED2's `integrate_` / `normalize_` / `zero_`
family; the diameter size classes are ED2's, a cohort landing whole in the class of its diameter; the relative
saturation `soil_wetness`, (θ − θr)/(θs − θr), carries ED2's name. The fast-to-slow maintenance-respiration
accumulators mirror ED2's `today_leaf_resp`, `today_stem_resp` and `today_root_resp`, kept apart from gross
GPP.

---

## 7. Parallel runs and regions

| | ED2 | ED-MORE | Status |
|---|---|---|---|
| Parallelism | MPI over polygons, OpenMP within a rank | OpenMP over a site's patches or a region's polygons (`[run].n_threads`), costliest first; output byte-identical at any thread count ([numerical_scheme](science/numerical_scheme.md) §6a) | different by design; ED2 only: MPI |
| Regions | grids of polygons | `[run].mode = "region"`: every selected ERA5-Land cell of `[region].box_nwse` its own polygon, its soil and site properties from the `[maps]` maps; with more than one polygon, one thread reads the next month's forcing while the polygons step ([configuration](configuration.md), "Regional runs") | different by design |
| Sites of a polygon | at the default `IED_INIT_MODE = 6`, sites differ in soil only; mode 3 reads elevation, slope and aspect per site | `[[sites]]`: each its `area_fraction`, soil column, `elevation`, `slope`, `aspect` and `census_site_id`; a region refuses `[[sites]]` ("Several sites") | better at ED2's default |
| Coupling | BRAMS | none | ED2 only |

A larger domain is split into regions run as separate jobs.

---

## 8. Configuration, initialization and the code

| | ED2 | ED-MORE |
|---|---|---|
| Format | `ED2IN` namelist, optional XML (`IEDCNFGF`), `EVENT_FILE` | two TOML files: the main file and the PFT file it names in `[init].pft_config` |
| Keys | defaults in `ed_params.f90`, XML overrides | most keys required; optional keys (solver settings, switches, whole blocks, optional PFT traits) take the default the reference configs list. Missing, unknown and inapplicable keys are collected and the run stops naming them all ([configuration](configuration.md), "The parameter philosophy") |
| Scheme selectors | about 40 `I*` flags | few; a choice stays where both branches are defensible |
| Derived traits | `ed_params.f90` | computed outside the model by `scripts/prepare_input/pft_traits` and written into the PFT file |
| Provenance | `ATTACH_METADATA` | every key the run read, its value and whether the file set it, in `<prefix>_parameters.csv` beside the output (and beside the state files); the PFT table in `<state_file_prefix>_pft_parameters.csv` beside the state files |
| Starts | `IED_INIT_MODE` −1…7 | `[init].init_mode`: 0 near-bare ground, 1 a cohort census, 2 a state file ([configuration](configuration.md), "How a run starts") |
| Site properties | `VEG_DATABASE`, `SOIL_DATABASE`, `SLCOL_DATABASE`, `SOILDEPTH_DB`, `LU_DATABASE`, `THSUMS_DATABASE` | `[site]` and `[soil]`; for a region, per cell from the `[maps]` maps on the forcing grid: soil depth, texture, chemistry, bottom boundary, deep temperature, Chave's E ("Input maps") |
| Build | `make` with per-platform `include.mk` | CMake; ifx, gfortran and nvfortran ([building](building.md)) |
| Dependencies | HDF5, optionally MPI | netCDF-C |
| Tests | the EDTS regression suite on whole-model output | CTest, one test per module in a tree mirroring `src/`, Release and Debug; no EDTS equivalent |

A near-bare start's `[pft].nbg_init_density` is ED2's `init_density`: each patch gets one cohort of every PFT
whose density is above zero, at its `min_recruit_height` (ED2's `hgt_min`). ED-MORE reads no vegetation
database.

**The model state.** ED-MORE's `src/state/ed_{cohort,patch,site,polygon}_state_vars.f90` do the job of ED2's
`memory/ed_state_vars.F90` and are named after it. No module holds the state: it is passed as an argument,
where ED2 holds it in `edgrid_g`. Every cohort and patch field is listed once, in `src/state/state_fields.toml`,
from which a lint writes the few lockstep routines (allocate, free, grow, move, reorder, copy), and every sort,
fusion and compaction goes through them. Rates are
not state: the tendencies are computed into a separate bundle each step and applied at once, where ED2 keeps
`ddiameter_dt`, `dagb_dt` and `mort_rate` in the cohort type.

---

## 9. ED2 defects found during the port

Defects in ED2's radiation code, found while porting it and checked against the sibling routines
(`lw_two_stream`, `old_twostream_rad.f90`, `multiple_scatter.f90`) and the CLM, Sellers (1985) and SCOPE
references, and one in its phenology (D1). ED-MORE targets `ICANRAD = 2`: `ICANRAD` is namelist-restricted
to 1 or 2, and option 2 forbids `CROWN_MOD = 1`, so the crown area index is identically 1, and ED-MORE
implements that closed-crown path. Each was read in the source; none was confirmed by running ED2.

| # | ED2 location | Severity | What | ED-MORE |
|---|---|---|---|---|
| B1 | `twostream_rad.f90`, `sw_two_stream` | high | In the `diffuseloop`, `ipft` is never assigned: it keeps `pft(ncoh)` from the earlier `directloop`, so every cohort's diffuse ω and β use the canopy-top cohort's PFT. Area weights are per cohort and the direct beam is right; the longwave solver and both siblings index correctly. Wrong diffuse PAR and NIR, sub-canopy light and albedo on any patch with two or more PFTs of differing optics | Impossible by construction: the per-cohort optics are gathered into arrays, so no reused scalar index goes stale. `test_canopy_radiation`'s multi-PFT case guards it |
| B6 | `radiate_driver.f90`, the bedrock branch of the ground albedo | high (narrow) | It self-assigns an uninitialised local (`albedo_damp_nir = albedo_damp_nir`); it should be `albedo_soil_nir`. Bites on bedrock top soil under snow or surface water | No bedrock branch: the bare soil's albedo follows its colour class and its top layer's water |
| B8 | `radiate_driver.f90`, the surface water's albedo | high where snow lies | The surface water's albedo blends from the damp soil's to the snow's by the top layer's liquid fraction, the reverse of its comment: an all-ice layer takes the damp soil's albedo and an all-liquid one the snow's | The pack's albedo comes from its grains, and liquid water and ice have their own albedos |
| B7 | `radiate_driver.f90`, the longwave leaf/wood split | low | The longwave leaf/wood absorption split omits the clumping factor that the shortwave split and the solver's own `elai`/`etai` weighting use. Total longwave is conserved; only the leaf/wood partition shifts | Impossible by construction: one formula for every band, from the same clumping-corrected areas and (1 − ω) the solver used |
| B5 | `radiate_driver.f90`, the fast-mean albedo | low (diagnostic) | The fast-mean albedo is accumulated with no daytime guard, though its daily-mean sibling has one, so night-time soil albedo biases it | Avoided: the output gives the incident and upwelling fluxes per band, so a reader forms Σ up / Σ down over any period |
| B2/B3 | `twostream_rad.f90` | low (latent) | The shortwave diffuse μ drops the `cai` factor that the longwave μ and the beam μ0 carry; and a contested `cai`-weighted longwave blackbody source. Reachable only at `cai < 1`, which `ICANRAD = 2` forbids | Moot at `cai = 1`; revisit only with finite crowns |
| D1 | `phenology_aux.f90`, `daylength` | high where day length is read | The polar-day branch tests `arg <= 1` where it should test `arg <= -1`, so every day is 0 or 24 hours long and the general branch is never reached; `phenology_driv` reads it | `ed_solar_geometry`'s `daylength` takes the polar-day branch at `arg <= -1` |

Four suspected defects were rejected as non-bugs, so they are not investigated again: the `etai = 0` division
(resolvable cohorts have positive area), the `rlong` zero guard (downwelling longwave is always positive at the
surface), the unused `fvis_*_def` fallback fractions, and the backscatter and μ̄ singularities (reachable only
through out-of-range XML overrides). ED-MORE checks its inputs when the run starts, which keeps these
unreachable.

**How the radiative transfer maps onto ED2's.** ED-MORE keeps ED2's multi-layer vertical structure (one
radiation layer per cohort, the interface-continuity two-stream) and replaces the shortwave and longwave
duplication and the CLM leaf-angle optics.

| ED-MORE | ED2 | Mapping |
|---|---|---|
| `ed_canopy_radiation` (`canopy_radiation`) | `radiate_driver.f90` `sfcrad_ed` | per-patch orchestration: per-cohort optics, band loop, leaf/wood split, absorbed radiation and albedo; arrays in and a result record out, changing no site state |
| `solve_band`, `layer_modes` | `sw_two_stream` and `lw_two_stream` | one routine for both: shortwave is beam without emission, longwave emission without beam, and the diffuse operator is the same. Absolute W m⁻², not ED2's normalised incidence; an O(N) adding method in place of the dense `lisys_solver8` |
| `ed_pft_derive` (`derive_rad_optics`) | `init_can_rad_params` | ED2's and CLM's `(1+χ)²` backscatter fit becomes SCOPE's: a Beta angle distribution gives `bf`, an exact Ross `G(μ)`, and `β = ½(1 + bf(ρ−τ)/ω)`, exact for near-horizontal leaves |
| `ground_optics`, `ed_ground_optics` | `sfcrad_ed`'s ground-albedo block | per-band albedo and thermal emission of the soil, litter and pack |
| the argument records of `ed_canopy_radiation` | `canopy_radiation_coms.f90` | ED2's module globals become derived types passed as arguments |

---

## 10. Where to look

| Topic | ED-MORE | ED2 |
|---|---|---|
| Time integration | `src/fast_dynamics/integrator/`; [numerical_scheme](science/numerical_scheme.md) | `rk4_driver.F90`, `rk4_integ_utils.f90`, `rk4_derivs.f90`, `euler_driver.f90`, `heun_driver.f90`, `hybrid_driver.f90` |
| Radiation | `ed_canopy_radiation`, `ed_ground_optics`; [canopy_radiation_transfer](science/canopy_radiation_transfer.md) | `twostream_rad.f90`, `radiate_driver.f90` |
| Aerodynamics | `ed_canopy_aerodynamics`; [canopy_aerodynamics](science/canopy_aerodynamics.md) | `canopy_struct_dynamics.f90` |
| Canopy air | `ed_canopy_air_space`; [canopy_air_space_biophysics](science/canopy_air_space_biophysics.md) | `rk4_derivs.f90`, `update_derived_utils.f90` |
| Photosynthesis | `ed_leaf_gas_exchange`; [leaf_gas_exchange](science/leaf_gas_exchange.md) | `farq_leuning.f90`, `farq_katul.f90`, `photosyn_driv.f90` |
| Tissue energy, canopy water | `ed_plant_energy`, `ed_canopy_water`; [vegetation_energy_dynamics](science/vegetation_energy_dynamics.md) | `rk4_derivs.f90` |
| Ground surface, snow | `ed_surface`, `ed_water_layer`, `ed_snow_physics`; [ground_surface_layers](science/ground_surface_layers.md) | `rk4_misc.f90`, `radiate_driver.f90` |
| Soil | `ed_soil_water`, `ed_soil_heat`, `ed_fast_integ_water`; [soil_biophysics](science/soil_biophysics.md), [soil_plant_water](science/soil_plant_water.md) | `rk4_derivs.f90`, `rk4_misc.f90`, `soil_coms.F90` |
| Hydraulics | `ed_plant_hydraulics`; [plant_hydraulics](science/plant_hydraulics.md) | `plant_hydro.f90` |
| Phenology, traits | `ed_plant_phenology`, `ed_plant_traits`; [plant_phenology](science/plant_phenology.md), [plant_traits](science/plant_traits.md) | `phenology_driv.f90`, `phenology_aux.f90` |
| Respiration | `ed_respiration`; [plant_respiration](science/plant_respiration.md) | `stem_resp_driv.f90` |
| Allocation | `ed_plant_carbon_allocation`; [plant_carbon_allocation](science/plant_carbon_allocation.md) | `growth_balive.f90`, `structural_growth.f90` |
| Demography | `ed_demography`, `ed_slow_update`, `ed_slow_restructure_cohorts`, `ed_slow_restructure_patches`; [demography](science/demography.md) | `mortality.f90`, `reproduction.f90`, `disturbance.f90`, `fuse_fiss_utils.f90` |
| Soil carbon | `ed_soil_carbon`; [soil_carbon](science/soil_carbon.md) | `soil_respiration.f90`, `decomp_coms.f90` |
| Forcing | `src/io/met/`; [forcing](science/forcing.md) | `ed_met_driver.f90`, `radiate_utils.f90` |
| Parameters | `src/config/`; [configuration](configuration.md) | `ed_params.f90`, the `*_coms` modules, `ED2IN` |
| State | `src/state/` | `memory/ed_state_vars.F90` |
| Output | `src/io/output/`; [diagnostics](science/diagnostics.md) | `io/` |
| Run loop | `ed_region`, `ed_polygon`, `ed_stepper`; [order_of_processes](science/order_of_processes.md) | `ed_model.F90`, `vegetation_dynamics.f90` |

Background reading for both: Moorcroft et al. 2001 (*Ecol. Monogr.*), Medvigy et al. 2009 (*JGR*), and
Longo et al. 2019 (*GMD* 12:4309), the ED-2.2 technical description, whose Supporting Information is the
reference ED-MORE was written against.
