# Example 04, Tonzi Ranch — a blue-oak savanna and its grass (prototype)

The coupled column at a savanna: deciduous blue oaks over a C3 annual grass in the Sierra Nevada foothills
of California, at the AmeriFlux tower US-Ton (23.5 m), 2010–2019. It is ED-MORE's first stand with a plant
that is not a tree: the grass has no stem, stands at its plant type's height and changes only its leaf area
([`docs/science/plant_carbon_allocation.md`](../../../../docs/science/plant_carbon_allocation.md) §2).
**Status: prototype.**

The example:

1. builds the forcing from the tower's meteorology, with Vaira Ranch's where Tonzi measured nothing;
2. starts a frozen stand: oaks at the field survey's size distributions, and the grass beneath and between
   them, with the phenology fitted in example 02, part 3;
3. calibrates the fast parameters of both plant types against the tower;
4. compares the default and the calibrated runs with the tower, and the leaf area with MODIS;
5. follows ten April days hour by hour: a canopy oak, the grass beneath it and the grass in the open.

## Run

```bash
cd examples/example04_column_biophysics/sites/tonzi
python run_site.py --ameriflux AMF_US-Ton_FLUXNET_2001-2025_v1.3_r1.zip --badm <base> --modis <modis>
python run_site.py ... --forcing-only          # the tower file and the forcing only
python run_site.py ... --calibrate --workers 60
```

`<base>` holds AmeriFlux's BASE-BADM zips of US-Ton and US-Var (`AMF_US-Ton_BASE-BADM_27-5.zip`,
`AMF_US-Var_BASE-BADM_27-5.zip`); they and the FLUXNET zip need an AmeriFlux account. `<modis>` holds ORNL
DAAC's MCD15A3H subset around the tower (`us_california_tonzi_ranch_mcd15a3h_{Lai_500m,FparLai_QC}.csv`).
Every step but the calibration takes about 5 minutes with the dev build; with `--calibrate`, 20 minutes on
40 cores.

## The data

- **Tower:** AmeriFlux US-Ton FLUXNET (ONEFlux v1.3_r1), CC-BY-4.0, measured values only. Rain and pressure
  come from US-Ton's BASE file, and where Tonzi has none from Vaira Ranch's (US-Var, 2.4 km away);
  longwave before 2014, Tonzi's first year of it, is Vaira's less its mean excess over Tonzi's
  ([`prepare_tower.py`](prepare_tower.py)). Cite US-Ton's BASE as Ma, Xu, Verfaillie & Baldocchi,
  doi:10.17190/AMF/1245971, and US-Var's as doi:10.17190/AMF/1245984.
- **Stand:** the oaks at the field survey's size distributions, from a figure of Miriam Johnston's PhD
  dissertation: their basal area by 10 cm DBH class and the density of their DBH and height (the survey's
  gray pines left out). **Not measured trees** ([`make_tonzi_census.py`](make_tonzi_census.py)).
- **Traits:** from the site literature, each value's source in [`pft_parameters.toml`](pft_parameters.toml),
  among them the oaks' sapwood area (Miller 2009) and their leaf water potentials in the dry summers of
  2007–2008 (Osuna et al. 2015; Miller et al. 2010).
- **Leaf area and phenology:** the BADM's clip LAI and phenology dates, PhenoCam's `tonzi_GR_1000` greenness
  (example 02, part 3), and MODIS MCD15A3H (doi:10.5067/MODIS/MCD15A3H.061). The litter's albedo is set from
  MODIS MCD43A over the tower.

## 1. The model

[`ed_config_eval.toml`](ed_config_eval.toml) runs 2010–2019; the scoring starts in 2011.

- **The stand is frozen** (`demography_on = false`): only the leaves change. The census's 100 cells of
  10 m restructure to 11 patches and 84 cohorts.
  - **The oaks** are 285 stems ha⁻¹ and 10.5 m² ha⁻¹ on the 40 % of the cells they cover, each DBH class at
    the survey's basal area. Their height curve, H = 0.84 D^0.74, matches the survey's DBH and height
    distributions, up to 16.6 m; their leaf area gives the trees' LAI, 0.65.
  - **The grass** is one row per cell, 0.3 m tall, at Vaira's open-grassland peak LAI in the open (2.55)
    and the Tonzi understory's under the oaks (1.31).
- **Two plant types:** blue oak and a C3 annual grass (`growth_form = "grass"`). The phenology is fitted in
  [example 02, part 3](../../../example02_canopy_phenology/README.md#part-3--a-savanna-tonzi-ranch): the
  oaks flush on warmth and long days and drop their leaves on cold or drought; the grass grows and dies on
  water alone.
- **The oaks' water path is blue oak's:** the site's sapwood area, blue oak's pressure–volume curve
  (turgor loss at −3.3 MPa), and a leaf conductance and stomatal closure fitted to their measured midday
  leaf water potential:

  | oak leaf water potential [MPa], predawn / midday | measured | ED-MORE |
  |---|---|---|
  | May | −0.2 to −0.8 / −0.85 to −2.7 | −0.38 / −2.26 |
  | early July, dry summers | −1.3 to −2.6 / −2.9 to −4.0 | −2.80 / −4.06 |
  | late August, dry summers | −3.7 to −5.2 / −3.2 to −4.8 | −2.88 / −4.15 |

  Measured at Tonzi in 2007–2008, read off Osuna et al. (2015) and Miller et al. (2010); ED-MORE's are the
  dry summers 2012–2015, leaf-area weighted, at 4–6 h and 12–15 h.
- **The soil** is 1 m of loam over weathered rock to the water table at 9 m, which the oaks' roots reach,
  as the real oaks draw on the groundwater 7–12 m down (Miller 2009). The rock holds a fifth of the loam's
  water, a texture per layer (`[soil]`).
- **The litter's albedo** (0.08 in the visible, 0.25 in the near infrared), the dry season's ground under the
  dead grass, gives the stand MODIS's midday albedo, 0.15–0.16. The bare soil between takes CLM5's colour
  class at the site, 14. The landscape's roughness is floored at Vaira's aerodynamic canopy height, 0.65 m.

## 2. The calibration

[`calibration.toml`](calibration.toml) fits both plant types' capacity and stomata on the grass's months
(January–February), the oaks' (July–August) and April. Three choices are Tonzi's own:

- **H and LE are scored as measured:** the tower's net radiometer and soil heat flux plates do not see the
  fluxes' footprint (Baldocchi, Xu & Kiang 2004, §2.4), so its energy-closure gap is not shared out.
- **The oaks' g1 takes the meta-analysis prior** for deciduous broadleaf trees (4.45, Lin et al. 2015), not
  the least-cost value of the site's year, whose climate includes the grass's winter.
- **The leaf angles stay at the measured** (the oaks' 63°, 1200 leaves).

It passes its own validation: on the windows it held out the cost falls by 2 % and GPP's error by almost
a fifth ([`calibration/report.md`](calibration/report.md)). It takes the oaks' Vcmax to 33 and their g1 to
1.35, far beyond its prior (4.45, Lin et al. 2015; z −3.3), pushed by LE: the model's LE is 1.4–2.1 times
the tower's from 15:00 to 18:00 on the calibration windows, and the low g1 cuts it at every hour. So the
calibrated summer LE falls short of the tower's while the default's follows it (Against the tower): **the
default run is the better reference for the oaks' summer.**

## 3. Against the tower

![ED-MORE against the US-Ton tower: the wet and the dry season's mean diurnal cycles and the mean seasonal cycle of GPP, NEE, LE, H and net radiation](evaluation.png)

Means over the tower's measured hours, 2011–2019, every hour of the day weighted alike
([`plot_evaluation.py`](plot_evaluation.py)):

| | tower | default | calibrated |
|---|---|---|---|
| GPP [µmol m⁻² s⁻¹] | 2.85 | 3.65 | 2.40 |
| LE [W m⁻²] | 31.9 | 37.8 | 26.5 |
| H [W m⁻²] | 57.8 | 52.0 | 61.1 |
| net radiation [W m⁻²] | 103.3 | 89.3 | 87.8 |
| June–August LE / H bias [W m⁻²] | | +0.7 / −4.2 | −6.6 / +3.3 |

The default run, month by month:
- **The grass's season is right in timing, its spring too productive.** In December and January GPP and
  LE are within 0.4 µmol m⁻² s⁻¹ and 3 W m⁻² of the tower's each month; in February and March GPP runs
  1.2–1.4 µmol m⁻² s⁻¹ and LE 7–8 W m⁻² high. In April and May, with the oaks leafing out over the grass at
  its peak, GPP runs 3.1–3.2 µmol m⁻² s⁻¹ and LE 15–21 W m⁻² high.
- **The oaks' summer follows the tower:** from June to August LE is within 5 W m⁻² each month, and GPP within
  0.4 µmol m⁻² s⁻¹ in July and August (1.4 high in June), though the oaks close too little late in the day:
  at 17:00 and 18:00 LE is 1.3 and 2.0 times the tower's (Limitations). In September and October LE runs
  6–8 W m⁻² high.
- **The litter holds the ground's heat near the plates':** at midday (10–15 h) in June–August the model
  puts 30 W m⁻² into the ground, where Tonzi's plates measure 41 and Vaira's open grassland 53, and its H is
  408 against the tower's 358 W m⁻². The model's net radiation is 27 W m⁻² below the tower's in summer, 15
  of them the tower's radiometer reading above its own four components.

## 4. Leaf area

![The mean seasonal cycle of the oaks' and the grass's leaf area, 2011–2019, against MODIS MCD15A3H and the clip LAI of the Tonzi understory](lai.png)

Each plant type's daily leaf area in the default run, the mean seasonal cycle over 2011–2019
([`plot_lai.py`](plot_lai.py)), against MODIS (the median of the 3 × 3 pixels of 500 m around the tower)
and the understory's clips, each on its day of the year.

- **The grass fills over the winter** after the first big rain and dies in June; its peak ranges from
  1.28 in 2014 to 1.99 in 2019. In March–April the stand's LAI is 1.82 against MODIS's 1.65.
- **The spring is about a week late:** the model peaks on 28 April, MODIS on 20 April, and the model's
  stand fades about three weeks after MODIS's.
- **The summer is low against MODIS** by about 0.25: the oaks' 0.65 is the survey's LAI, and a 500 m
  pixel also holds standing dead grass and branches, which the retrieval does not tell from leaves. In
  December–January the filling grass is 0.08 above MODIS (0.70 against 0.62) and at the clips' 0.71.

## 5. Ten days inside the column

![Ten April days at hourly resolution: shortwave and rain; air, canopy-air and leaf temperature; canopy-air CO2; gross assimilation and leaf water potential of a canopy oak, the grass beneath it and the grass in the open; soil moisture and temperature under the oaks and in the open](window.png)

The default run to 18 April 2016, restarted for ten days with every patch's and cohort's states written
each hour ([`output_window.toml`](output_window.toml), [`plot_window.py`](plot_window.py)): four warm,
clear days, 13.5 mm of rain on the 22nd and 31 mm on the 27th. Two patches: the largest under the oaks
(8 % of the site, LAI 2.1) with its tallest oak (12 m) and the grass beneath it, and the largest in the
open (60 %, LAI 2.5).

- **The open's canopy air is the warmer.** At midday on the warm days it is 4.6 °C above the forcing's air
  (1.3 under the oaks). Under the litter the soil 2.5 cm down reaches 20 °C in both.
- **The light sets the assimilation:** 21 µmol m⁻² s⁻¹ at midday for the canopy oak's leaves, 12 for the
  open grass's and 10 for the shaded grass's.
- **The leaves' water potential** falls each afternoon and recovers each night: −2.5 MPa for the oak, −1.1
  for the grass, in the open as in the shade.
- **The storms wet the top 10 cm** from 0.12–0.17 to 0.26–0.38 m³ m⁻³; deeper down the soil dries through
  the ten days, faster in the open.

## Limitations

1. **The stand is not the ground census.** The oaks carry the field survey's size distributions, read off a
   figure, not its trees; its tree list would replace them. Their 2.7 kgC m⁻² above ground is below the
   BADM's 4.24.
2. **Vcmax does not decline over the season.** Blue oak's falls by more than 60 % through the summer (Xu &
   Baldocchi 2003; Osuna et al. 2015); the model's oaks keep their spring capacity, and the calibration
   stands in for it with a lower Vcmax. A capacity that declines with leaf age and drought would serve
   deciduous and evergreen canopies alike.
3. **The oaks close too little in the late afternoon.** At 17:00 and 18:00 the default's summer LE is 1.3
   and 2.0 times the tower's, and on the calibration windows the model's is 1.4–2.1 times it from 15:00 to
   18:00. The calibration compensates with a g1 of 1.35, which cuts LE at every hour and leaves the
   calibrated summer LE 7 W m⁻² short of the tower's.
4. **The drought's predawn potential is too wet.** In late summer the model's oaks sit near −3 MPa before
   dawn, against −3.7 to −5.2 MPa measured: their roots meet a water table held at 9 m, where the real
   oaks do not come to equilibrium with the groundwater (Miller 2009). The well's water table (2–9 m) as
   the column's bottom would test it.

## Files

| File | What it is |
|---|---|
| [`run_site.py`](run_site.py) | runs every step |
| [`prepare_tower.py`](prepare_tower.py), [`tonzi_site.toml`](tonzi_site.toml) | the tower file and its declaration |
| [`make_tonzi_census.py`](make_tonzi_census.py) | the oaks at the survey's distributions, the grass, and the steady litter input for the soil carbon |
| [`ed_config_eval.toml`](ed_config_eval.toml), [`pft_parameters.toml`](pft_parameters.toml), [`output_variables.toml`](output_variables.toml) | the ED-MORE run, its PFTs and its output |
| [`calibration.toml`](calibration.toml), [`calibration/`](calibration) | the calibration's Tonzi choices, the calibrated configs, the fit and its report |
| [`output_window.toml`](output_window.toml) | the ten-day window's output |
| [`plot_evaluation.py`](plot_evaluation.py), [`plot_lai.py`](plot_lai.py), [`plot_window.py`](plot_window.py) | the figures |
