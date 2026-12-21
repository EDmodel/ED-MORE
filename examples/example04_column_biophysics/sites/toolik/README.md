# Example 04, Toolik — tussock tundra over permafrost (prototype)

The coupled column in moist acidic tussock tundra on the northern foothills of the Brooks Range, Alaska, at
NEON's TOOL tower (AmeriFlux US-xTL, 8.9 m), 2019–2024. It is ED-MORE's first site over permafrost: an 18 m
soil column whose base is the permafrost's temperature, a mat of dead moss and peat over mineral soil, live
moss between the plants, a layered snow pack that buries them, and dwarf shrubs, woody plants sized by their
stems' diameter at the ground.
**Status: prototype.** Its phenology is fitted in example 02's part 4 and its fast parameters by
`calibrate_fast` (section 2).

The example:

1. builds the forcing from the tower's measured meteorology, with a nearby station's humidity and
   precipitation and the FLUXNET product's ERA5 wind and pressure where the tower measured nothing;
2. builds the soil column from NEON's soil pit and Imnavait Creek's peat, and a frozen stand from a harvest
   10 km away and the plant cover near the tower, each vascular plant type on its own land-cover patch;
3. spins the permafrost column up for 30 years on the six tower years;
4. runs the six tower years with the default and the calibrated parameters, compares them with the tower's
   fluxes, and draws the soil column day by day, its temperature against NEON's sensors and its liquid water.

## Run

```bash
cd examples/example04_column_biophysics/sites/toolik
python run_site.py --data <toolik> --ameriflux AMF_US-xTL_FLUXNET_2019-2024_v1.3_r1.zip
python run_site.py ... --forcing-only          # the tower file and the forcing only
python run_site.py ... --calibrate --workers 40   # also redo the fast-parameter fit (section 2)
python plot_evaluation.py --calibrated "output/cal-F-*.nc"   # evaluation.png, output/evaluation_stats.json
python plot_soil.py                            # soil.png: the soil column, day by day
```

`<toolik>` holds:
- `neon/`: NEON's soil pit (DP1.00096.001), soil temperature (DP1.00041.001) and plant cover (DP1.10058.001);
- `ornl_above/`: ORNL DAAC's Imnavait soil pits (`Arctic_Soil_Properties`, dataset 2149) and the Toolik
  Lake vegetation plots (`Toolik_Lake_Veg_Plots`, dataset 1333);
- `arc_lter/`: the ARC LTER MAT06 harvest (knb-lter-arc.20158.2);
- `uscrn_toolik/hourly02/`: the USCRN station's hourly files;
- `berner2015/`: Appendix A of Berner et al. (2015), the harvested shrubs (Elsevier's supplementary file
  `1-s2.0-S0378112714006094-mmc1.csv`);
- `organic_layer/jorgenson_thermokarst_soil_db_2009-2011/`: Jorgenson's (2016) permafrost soil database
  (Arctic Data Center, doi:10.18739/A2CP5C, CC-BY 4.0).

The FLUXNET zip needs an AmeriFlux account. [`toolik_traits.py`](toolik_traits.py) prints the soil
column's values in [`ed_config_eval.toml`](ed_config_eval.toml). The spin-up's 30.5 years and the six tower
years take about 8 minutes on 4 threads with the production build; the fit takes about 16 minutes on 40 workers.

## The data

| Input | Source |
|---|---|
| Meteorology and fluxes | AmeriFlux US-xTL FLUXNET (NEON TOOL; ONEFlux v1.3_r1), CC-BY-4.0. Measured values only: [`prepare_tower.py`](prepare_tower.py) blanks the product's fills, and [`make_tower_forcing.py`](../../../../scripts/prepare_input/flux_tower/make_tower_forcing.py) fills the gaps by its own rules. The product has no turbulent fluxes in 2020 |
| Humidity and precipitation | the tower's, and where it has none NOAA USCRN Toolik Lake 5 ENE's, 1.6 km away (public domain): its humidity, and its shielded gauge's precipitation, else the product's ERA5 |
| Wind and pressure | the FLUXNET product's ERA5 where the tower has none: its sonic misses 2020 and a third of the other years |
| Soil | NEON's soil pit (DP1.00096.001, April 2016): Oi 0–6 cm, Oe and Oa peat to 21 cm, then gleyed silt loam with gravel (Bg, Cg) to 73 cm. The peat's water retention from the Imnavait Creek pit IMN-1 (ORNL DAAC 2149, Bakian-Dogaheh et al. 2023) |
| Permafrost | −4.4 °C at 20 m: the Galbraith Lake borehole, 25 km south (Romanovsky, Cable & Kholodov 2015), carried to 2021 at its trend. Below the thaw, the dry density of the region's loamy permafrost, 0.66 g/cm³: the median of 20 loamy layers below the thaw depth at Jorgenson's (2016) Toolik sites, two thirds of their volume ice |
| Stand | the ARC LTER MAT06 control plots' harvest (2012, 10 km away; knb-lter-arc.20158.2), split among the plant types by the cover of NEON's three plots near the tower (DP1.10058.001, TOOL_041–043, 2019–2024). **Not measured plants** ([`make_toolik_census.py`](make_toolik_census.py)) |
| Roots | the same MAT06 harvest's fine roots: the graminoids' over their blades for the sedge, the rest over the shrubs' leaves for both shrub types |
| Moss | the same harvest's green moss; its area per mass, optics, capacity and water relations from the moss literature ([`pft_parameters.toml`](pft_parameters.toml)) |
| Shrub allometry | the dwarf birch harvested by Berner et al. (2015, Appendix A); the shrubs' heights from Walker & Barry's Toolik Lake plots (ORNL DAAC 1333) and the Tundra Trait Team (Bjorkman et al. 2018) |
| Traits | from the site literature, each value's source in [`pft_parameters.toml`](pft_parameters.toml) |
| Phenology | fitted in [example 02, part 4](../../../example02_canopy_phenology/README.md#part-4--a-tundra-toolik) to NEON's tagged plants at TOOL (DP1.10055.001) and the tower camera's greenness (PhenoCam, NEON.D18.TOOL.DP1.00033) |

## 1. The model

[`ed_config_eval.toml`](ed_config_eval.toml) runs 2019–2024 from the spin-up's state; every day is scored.

- **The stand is frozen** (`demography_on = false`): only the leaves change. Plants that do not compete for
  light do not share a patch, so each vascular type is one cohort on its own land-cover patch, and the live
  moss a second cohort under both shrubs:

  | patch | share of the ground | plant type | height | stem diameter, plants per m² of the site | leaf area [m² m⁻² of the site] |
  |---|---|---|---|---|---|
  | 1 | 11.4 % (NEON's cover) | deciduous dwarf shrubs (Betula nana, Salix pulchra) | 20 cm | 2.6 mm, 125 m⁻² | 0.22 |
  | 2 | 11.5 % (NEON's cover) | tussock sedge (Eriophorum vaginatum, Carex bigelowii), a grass | 14.6 cm | 1,000 tillers m⁻² | 0.23 |
  | 3 | the rest, 77.1 % | evergreen dwarf shrubs (Rhododendron tomentosum, Vaccinium vitis-idaea, Empetrum, Cassiope) between the tussocks | 8 cm | 0.89 mm, 5,830 m⁻² | 0.47 |
  | 1 and 3 | | live moss (Sphagnum, Hylocomium and others) | 3 cm | – | 0.75 |

- **The stand is the tower's, as far as the data allow.** The leaf area is MAT06's green leaves at each type's
  specific leaf area, 0.91 for the vascular plants, split by the cover of NEON's three plots 0.5–0.6 km from
  the tower, which NEON places in its airshed. The site's other 30 plots, 2–13 km away, hold fewer evergreens
  and more deciduous shrubs; splitting by every plot (`--cover-plots all`) gives the sedge, the evergreens
  and the deciduous shrubs 0.25, 0.36 and 0.31, and lowers the default's June–August GPP by 6 %. The total
  stays the harvest's, 10 km away. Each shrub type keeps MAT06's stems per leaf area.
- **The moss is a plant** without stem, roots or stomata: it photosynthesises, exchanges water through its wet
  shoots' film and wets with rain. Its dead mat, the pit's Oi, is the soil column's top layer.
- **The shrubs' allometry** is fitted on Berner et al.'s 52 harvested dwarf birch, the stem's diameter D at
  the ground (`diameter_height = 0`): height 62.7 D^0.85 cm, wood (stem and branch) 25.9 D^2.92 g, and the
  leaf area following the new growth, 4.8 D^2.41 g. The paper finds the same birch allometry in tundra and
  boreal forest, and its tundra willows from the foothills near Toolik give nearly the same height law. No
  evergreen dwarf shrub was harvested, so both shrub types take the birch's laws. The deciduous shrubs stand
  at the shrub height of Walker & Barry's six tussock-tundra plots at Toolik Lake (median 20 cm); there the
  birch's new growth is 0.37 of its wood, as MAT06's deciduous new leaves and stems are 0.40 of their old
  stems. The evergreens stand at Ledum palustre's median height north of 60° N (Tundra Trait Team, 190
  plants), Ledum holding three quarters of their stems.
- **The phenology** is fitted in [example 02, part 4](../../../example02_canopy_phenology/README.md#part-4--a-tundra-toolik):
  every vascular type flushes on warmth and long days and sheds on cold and short days. The canopy is full in
  July and the season ends in August, as NEON's tagged plants' does. The deciduous shrubs break bud about a
  week late: their crowns are under the snow until it melts. The evergreens keep half their leaves through
  the winter and the sedge two fifths; the moss stays green.
- **The roots** reach Alaska's maximum rooting depths for the species (Chapin et al. 1996), measured from the
  top of the mat: 40 cm for the sedge, 20 for the deciduous shrubs, 15.5 for the evergreens. Their mass is
  MAT06's fine roots over leaves: 2.8 for the sedge (the graminoids' 122 g m⁻² over their blades' 43) and 9.9
  for the shrubs (the other fine roots' 743 g m⁻², the shrubs' with a few forbs', over the shrubs' leaves' 75).
- **The soil** is 18 m in 20 layers, 4–9 cm thick through the horizons and the active layer. The Oi, the Oe and
  the Oa take the Imnavait pit's fibric, hemic and sapric peat; the mineral horizons, the model's texture
  formulas on the pit's texture. Below 0.63 m, the bottom of the layer holding NEON's deepest sensors that
  thaw, the Cg takes the ice-rich permafrost's dry density, 0.66 g/cm³ against the pit's 1.93: porosity 0.62
  against 0.24. Its ice lenses push the grains apart (texture and carbon would give it about twice that
  density), and the model has no excess ice, so the extra pore space stands in for it. The permafrost seals
  the base (no drainage), and the base conducts to the borehole's −4.4 °C at 20 m.
- **The snow** is the model's pack of up to twelve layers, each settling and its grains growing
  ([`docs/science/ground_surface_layers.md`](../../../../docs/science/ground_surface_layers.md#1-the-layers-and-their-state)),
  and it buries the plants from their crowns' base up
  ([§6](../../../../docs/science/ground_surface_layers.md#6-burial-by-snow)).
- **The roughness comes from the plants' drag,** at the default drag coefficient (0.2, held in the fit): the
  patches' roughness, blended at the tower (Mason 1988), averages 0.011 m in June–August and 0.0013 m in
  December–February. The tower's near-neutral roughness is 0.0076 m in June–August (u\* over the log law at 8.9 m,
  |z/L| < 0.05, 2019–2024) and 0.0019 m over snow.
- **The spin-up** runs 30.5 years from 2 July 1988 on the six tower years, recycled. It starts from the
  census in midsummer, when its full leaf is the stand's own, and NEON's soil temperatures of 1–2 July 2019;
  the soil carbon starts at its steady state with the stand's litter. Its state on 2 January 2019 starts the
  run ([`run_site.py`](run_site.py)). Every budget closes in the spin-up and in both runs, and no soil-water
  solve is forced through.

## 2. The calibration

[`calibration.toml`](calibration.toml) fits three numbers: one factor on the three vascular types' `vcmax25`, the
moss's film conductance (`stomatal_g0`) and the tower's respiration bias `kappa`. The leaves' angle was offered
too; the tower does not inform it, so it keeps its prior. The results are in [`calibration/`](calibration/)
([`report.md`](calibration/report.md)).

**The windows** are in July, when every type's canopy is full: the leaf area is then the stand's, and the fit is
of the leaves' biophysics, not of the phenology. There are three calibration and three validation windows of
seven days, in 2022–2023 and in 2024, each scoring only its measured records.

**Why one factor for three plant types.** The tower cannot tell them apart. A type can be fitted alone where the
others are leafless, as Tonzi's grass is in winter; at Toolik the evergreens and the sedge keep leaves all
year, and the deciduous shrubs are in leaf only when both are. Fitted per type, the result depends on the
stand's uncertain make-up and not on the fluxes: with the cover of the plots near the tower and of every plot,
two fits of the same fluxes, equally good on the validation windows, gave

| `vcmax25` [µmol m⁻² s⁻¹], fitted per type | tussock sedge | evergreen shrubs | deciduous shrubs |
|---|---|---|---|
| leaf area by the cover near the tower | 14 | 50 | 16 |
| leaf area by every plot's cover | 17 | 28 | 106 |

The types therefore share one factor and keep their measured ratios (`[fit].groups`). Total leaf area, light and
temperature alone explain about 80 % of the variation in tundra's net CO₂ exchange, whatever the plants (Shaver
et al. 2007).

**Why the stomata are held.** `stomatal_g1` is measured on arctic plants (2.22, Lin et al. 2015), and the model
gives the air more heat and vapour than the tower measures for reasons outside the leaves (section 3). A free
stomatal key takes that up by turning H into LE:

| fitted besides `vcmax25`, the moss and `kappa` | where the key goes | validation cost (default 8,294) | June–August LE (tower 38) |
|---|---|---|---|
| `stomatal_g1` and `stomatal_g0` | g1 to 7.5, 3.1 prior sd above its centre | 3,875 | 58 W m⁻² |
| `stomatal_g0` | g0 to 0.067, 3.2 prior sd above its centre | 3,699 | 54 W m⁻² |
| neither (adopted) | – | 3,473 (default 8,389) | – |

(The first two rows here, and the per-type fits above, were not rerun on the current physics; the adopted row
is its fit.)

**The result.** Validation passed: GPP's RMSE falls by 57 % and LE's by 5 %, and H's by 2 %.
- **`vcmax25` falls to 0.50 of the leaf-level values** (68 % interval 0.47–0.54): 34.6, 31.0 and 39.1 µmol m⁻² s⁻¹
  for the sedge, the evergreens and the deciduous shrubs. It is an effective capacity, not a leaf's. The factor
  depends more on which of the tower's records count than on its formal error: it is 0.76 with only the GPP of
  windier records (u\* ≥ 0.35 m s⁻¹), and 0.42 with the stomata free.
- **The moss's conductance goes to 0.095,** against its upper bound (0.1), and the tower barely informs it.
- **`kappa` is 0.85:** the fit reads the tower's GPP with its respiration 1.17 times larger.

## 3. Against the tower

![ED-MORE against the US-xTL tower: the green season's and midwinter's mean diurnal cycles and the mean seasonal cycle of GPP, NEE, LE, H and net radiation](evaluation.png)

The default and the calibrated runs against the tower, 2019–2024 ([`plot_evaluation.py`](plot_evaluation.py)).
June–August: the means over the tower's measured hours, every hour of the day weighted alike; the tower's GPP
and its daytime H and LE as the calibration scores them (GPP with its respiration over `kappa`, H and LE with
the closure gap shared by the Bowen ratio). December–February: the mean difference over the measured hours.

| | June–August tower | default | calibrated | December–February bias, default / calibrated |
|---|---|---|---|---|
| GPP [µmol m⁻² s⁻¹] | 2.42 | 4.18 | 2.64 | −0.05 / −0.05 |
| NEE [µmol m⁻² s⁻¹] | −0.89 | −2.27 | −1.12 | +0.22 / +0.19 |
| LE [W m⁻²] | 46.9 | 53.9 | 51.0 | +4.1 / +4.1 |
| H [W m⁻²] | 35.0 | 40.7 | 42.8 | −17.3 / −17.3 |
| net radiation [W m⁻²] | 98.6 | 110.9 | 110.4 | +0.1 / +0.0 |

- **The calibrated summer follows the tower's carbon,** GPP 9 % over it and NEE 0.23 µmol m⁻² s⁻¹ more
  negative; the default's GPP is 1.7 times the tower's. Of the calibrated vascular GPP the evergreens make
  58 %, the sedge 22 % and the deciduous shrubs 20 %, shares the one factor leaves as the leaf area sets them.
- **The model gives the summer air too much heat and vapour.** Over the 4,257 June–August hours with every term
  measured, the default's H + LE is 33 W m⁻² above the tower's: the tower's own energy gap is 30 (its H + LE
  is 0.73 of its net radiation less its ground heat) and the model's net radiation is 14 larger, less the 4 W m⁻²
  more that it puts into the soil (section 4) and 7 that the water carries as its own heat: over these mostly
  dry daytime hours the evaporated and drained water take out more than the rain brings in, a term the four
  reported fluxes leave out (the whole column's budget, [diagnostics](../../../../docs/science/diagnostics.md),
  closes with it). Against the closure-corrected tower the calibrated LE is 4 W m⁻² high and H 8.
- **The summer stand is too dark.** Its albedo is 0.13 against the tower's 0.22 over 2021–2024, so it absorbs
  15 W m⁻² more sunlight, part of which it radiates away. The moss reflects little (0.07 of the visible and 0.33
  of the near infrared, measured on Sphagnum from Imnavait Creek) and covers the ground between the plants;
  the stand leaves out the pale lichens, 70 g m⁻² in MAT06's harvest against 60 of green moss, and the
  standing dead, and the tower's June keeps snow patches.
- **The snow takes too much heat from the air and sublimes too much.** Over the measured hours of 2021–2024:

  | W m⁻², tower / default run | October–November | December–February | March–April |
  |---|---|---|---|
  | LE | 3.0 / 9.2 | 1.9 / 5.0 | 1.9 / 10.0 |
  | H | −13.4 / −19.8 | −16.4 / −33.1 | −7.2 / −21.5 |

  The open-path towers at Imnavait Creek, 12 km east, measure an LE of 1.5–3.6 W m⁻² in the same seasons. The
  snow's surface temperature is right, within 0.7 °C of the tower's radiometer in each season, and so is the
  forcing's humidity (the tower's probe, its eddy-covariance analyser and its profile analyser agree). A bulk
  formula fed only the tower's own surface temperature, humidity, u\* and stability gives about as much LE
  as the model (10, 5 and 11 W m⁻²), and at Toolik and all three Imnavait towers too much downward H: the bulk
  exchange is too strong over a cold, stable surface.

## 4. The soil and the snow

![The Toolik column day by day, 2019-2024: the snow's depth; the soil's temperature in its top 2 m with the model's 0 °C line and NEON's sensors' thaw front; the soil's liquid water](soil.png)

The column's top 2 m day by day ([`plot_soil.py`](plot_soil.py)): the snow, the soil's temperature with
the model's 0 °C line and the thaw front of NEON's sensors at the tower (2–56 cm), and its liquid water.
The depth is below the top of the mat of dead moss, the column's first layer, as NEON measures its sensors. The
default run's daily soil temperature against those sensors (FLUXNET's TS_F_MDS_1, 4 and 7), 2019–2024:

| °C | 2 cm, tower / ED-MORE | 26 cm | 56 cm |
|---|---|---|---|
| annual mean | −0.6 / −0.6 | −1.3 / −1.9 | −1.5 / −2.0 |
| June–August | 7.7 / 8.9 | 1.7 / 2.1 | −0.2 / 0.5 |
| December–February | −4.7 / −5.4 | −2.6 / −4.3 | −1.6 / −3.4 |
| maximum | 19.6 / 16.7 | 5.5 / 6.1 | 1.1 / 3.3 |

- **The ground's year is right, its swing too large.** The annual means are within 0.6 °C at the three depths;
  June–August is 0.4–1.2 °C too warm and December–February 0.7–1.8 °C too cold.
- **The heat into the soil is a little high in summer:** 17.9 W m⁻² over June–August against the plates' 14.2. In
  December–February the soil loses 8.2 W m⁻², 1.9 times the plates' 4.3.
- **The thaw goes too deep,** to 0.8 m in most years and 1.0 m in 2019 (the deepest layer above 0 °C), against CALM's 45 cm on the moist
  acidic tundra plots; NEON's 56 cm sensor peaks at 1.1 °C. The ice-rich permafrost holds it there: the layers
  from 0.9 to 2.4 m hold 0.3–0.4 m³ m⁻³ of ice. The Cg above them holds little ice (its residual water of 0.153
  stays liquid when frozen), so little heat thaws it.
- **The active layer stays wet.** In June–August the mat holds 0.74 m³ m⁻³ of water (its porosity is 0.89) and the
  peat 0.82 (0.88), and the mineral soil under them is at its porosity on about half the days: tundra over
  permafrost drains downslope above the frost table, which a single column cannot (Limitations).
- **The snow comes and goes on time:** 0.29–0.45 m deep in April (0.75 in 2019) and gone by 15–25 May; the Toolik
  Field Station's sonic sensor peaks at 26–60 cm with the ground bare by 3–27 May, and the Imnavait SNOTEL, 6 km
  away, at 58–114 cm, bare by 19 May–19 June.

## Limitations

1. **The stand is not a census.** One cohort per plant type, its total leaf area from a 2012 harvest 10 km away
   (each type's leaves known to 16–41 %, one standard error) and its make-up from three plots near the tower.
2. **The capacity is effective, and shared.** One tower cannot give each type its own (section 2): the fit says what
   the stand does, not how its plants differ.
3. **July's fit is warm-season only.** July spans two fifths of the year's range of air temperature; the cold
   limits on photosynthesis keep the literature's values.
4. **The summer's energy.** The stand absorbs too much sunlight, and H and LE stay above the closure-corrected
   tower (section 3). No fitted key acts on it: the stomata are held so that they do not hide it, and the
   upwelling longwave, which shows it too, is reported in the figure and not fitted.
5. **The permafrost's ice stands in as pore space.** The model has no excess ice, so the permafrost below the
   thaw takes the ice-rich cores' low dry density: frozen it is right, but a layer that thawed would keep its
   water as liquid, where the real ground would drain and settle.
6. **No lateral drainage.** The column drains only through its base, which the permafrost seals. Tussock tundra
   drains downslope above the frost table, keeping its water table below the moss; a drainage of the perched
   water above the frost table, as CLM4.5 added (Swenson, Lawrence & Lee 2012), would let the mat dry.
7. **The winter's turbulent fluxes.** The snow sublimes 3–6 times what the towers measure and takes too much heat
   from the air (section 3), which no fitted parameter reaches.
8. **The evergreens are upright shoots.** The height law is for erect stems, whose height is their length;
   Toolik's evergreens creep, their stems longer than the canopy is tall, so at 8 cm the stand holds 5,830
   stems m⁻² of 0.89 mm.
9. **The roughness is the drag's, not the tower's.** The model's June–August roughness is 0.011 m against the
   tower's near-neutral 0.0076 m (all June–August hours for the model, near-neutral hours for the tower); the
   drag coefficient is held at its default.

## Files

| File | What it is |
|---|---|
| [`run_site.py`](run_site.py) | runs every step |
| [`prepare_tower.py`](prepare_tower.py), [`toolik_site.toml`](toolik_site.toml) | the tower file and its declaration |
| [`toolik_traits.py`](toolik_traits.py) | the soil column's horizons and its starting temperature |
| [`make_toolik_census.py`](make_toolik_census.py) | the stand from the harvest and the cover, the shrubs' allometry, the moss, and the steady litter input for the soil carbon |
| [`ed_config_eval.toml`](ed_config_eval.toml), [`pft_parameters.toml`](pft_parameters.toml), [`output_variables.toml`](output_variables.toml) | the ED-MORE run, its PFTs and its output |
| [`calibration.toml`](calibration.toml) | the calibration's Toolik choices |
| [`calibration/`](calibration/) | the fit's results: the calibrated configuration and PFT file, `fit.json` and `report.md` |
| [`plot_evaluation.py`](plot_evaluation.py), [`plot_soil.py`](plot_soil.py) | the figures: the fluxes against the tower, and the soil column day by day |
