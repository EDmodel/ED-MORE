# Ground surface layers

The ground surface layers are what lies on the soil, top down: the **water layer** (snow, ice and ponded water, a pack of one or more layers) and the **litter**. Each layer has its own temperature. Where a layer exists it is part of the ground's surface: it absorbs the radiation the ground receives, exchanges heat and vapour with the canopy air, holds and passes water, and insulates what lies below it. Without any layer the ground is the bare soil.

This page gives each layer's state and laws, the stage that prepares them before each fast step's radiation (the pack's new snow, settling, grains and layering among them), their energy balance (one coupled stack over the soil top), their water (nodes of the soil-plant water network), how they come and go, how a snow pack buries plants, and what reads them. It is one of the per-store pages under [coupled_biophysics](coupled_biophysics.md); the water network they belong to is [soil_plant_water](soil_plant_water.md).

---

## 1. The layers and their state

| Slot | Layer | Prognostic | Derived and stored | Diagnosed |
|---|---|---|---|---|
| 2 to 13, `WATER_LAYER` up | the water layer, a pack of up to `N_WATER_MAX` (12) layers, bottom first: snow, ice and ponded water | each layer's water $W$ [kg m⁻²], energy $E$ [J m⁻²], ice matrix's depth $`d_m`$ [m] and ice grains' radius $r$ [m] | | temperature $T$, liquid fraction $`f_{liq}`$ |
| 1, `LITTER_LAYER` | litter (the porous layer) | dry matter $M$ [kg m⁻²], water $W$ [kg m⁻²], energy $E$ [J m⁻²] | depth $d$ [m] | $T$, $`f_{liq}`$ |

One record per patch, `ground_surface_state_t`, holds each field as an array over the slots, counted up from the soil as the soil's layers are held, `dry_mass`, `water`, `energy`, `depth`, `temp`, `fliq` and `grain`; a slot's `depth` is its frame's, the litter's matter or a pack layer's matrix, and `grain` is a pack layer's alone. An absent layer holds nothing. The pack fills its slots from the bottom, `WATER_LAYER` its bottom layer, and the slots above its top hold nothing (`water_layer_count`); the fast step takes its layers top down (`pack_of`) and writes them back (`put_pack`). `surface_layer_of` returns one slot as a `surface_layer_t`, a `ground_store_t` (water, energy, temperature, liquid fraction) with its dry matter, depth and grain radius, and `put_surface_layer` writes it back, so one move serves every hand-off between layers: `store_move` moves water with its energy. The helpers that keep the record whole are the patch state's, as a cohort's are: the temperatures read off the energies (`set_surface_layer_temps`), the litter's depth from its matter (`set_surface_layer_depth`), the litter from its pool (`set_litter_layer_from_carbon`), new matter's water (`set_surface_layer_water`), the spill (`spill_surface_layer_water`) and the pack's sums over its layers (`pack_water`, `pack_ice`, `pack_matrix_depth`, `pack_total_depth`).

**One threshold.** Matter is a layer from `[ground_surface_layer].min_depth` (0.1 mm) deep. A porous layer's matter is registered whole from that depth and not at all below it (`porous_layer_matter`); its carbon stays in its pool either way. A pack thinner than that, its layers' depths summed, is a **film** (§2): one layer that holds its water at the temperature of what it lies on and exchanges nothing. The pack's top layer is a layer from that depth too (§2, "Layering").

**The pack.** Each of its layers is a store of its own. Its phase is read off its energy as pure water's, on the plateau at the triple point $`T_{3ple}`$ (`internal_energy_to_temp`): ice below it, liquid above it, a mixture on it. Its ice $`I = (1-f_{liq})W`$ forms a matrix of depth $`d_m`$, and its liquid $L$ fills the matrix's pores first. The ice holds liquid up to the share `liquid_holding_frac` $h$ of the layer's mass, LEAF-3's 1:9; the liquid beyond that passes to the layer below (§2), and in the bottom layer it is the **free water** $F$, the pond, which the water network moves (`water_layer_free_water`):

```math
F = \max\!\left(0,\ L - \frac{h}{1-h}\,I\right) \qquad(1)
```

A layer's depth is its matrix's, or its water's own volume where that is larger (`surface_layer_total_depth`), so a pond, which has no matrix, is as deep as its water; the pack's depth is its layers' summed:

```math
d = \max\!\left(d_m,\ \frac{I}{\rho_{ice}} + \frac{L}{\rho_w}\right) \qquad(2)
```

Each layer's matrix follows its ice (`matrix_depth_update`). Ice that forms in it, rain, percolating water or free water that freezes, or vapour that deposits, fills the pores first and deepens the matrix only once it is solid ice; ice that is lost, to melt or sublimation, takes its share of the depth, so the matrix keeps its density:

```math
d_m' = \begin{cases}
\max\!\left(d_m,\ I'/\rho_{ice}\right) & I' \ge I \\
d_m\,I'/I & I' < I
\end{cases} \qquad(3)
```

with $I$ the ice before and $I'$ after. Rain therefore adds mass and no depth. Snowfall is a layer of its own, at new snow's density, and the matrix settles (§2).

**The grains.** Each layer's ice is grains of one effective radius $r$ (`grain`), which sets snow's albedo and how readily the wind drifts it (§2). Snow falls with new snow's grains, and they grow, dry and wet (§2). Ice that forms in a layer, wherever eq. (3) deepens or fills its matrix, has grains of `refrozen_radius` $`r_{rf}`$ (1 mm; `refrozen_grain_radius`, `follow_ice`); ice that melts or sublimates leaves the grains as they are. Where ice of different grains mixes, two layers fusing, two patches blending or ice forming in a layer, the mix keeps the ice's surface, so its specific surface area $`3/(\rho_{ice} r)`$ is the mean of its parts' by ice mass (`grain_radius_mix`):

```math
r = \frac{\sum_k I_k}{\sum_k I_k / r_k} \qquad(4)
```

Ice without grains and grains without ice take no part in the mix; a layer whose ice is all gone keeps its last radius, which the next ice to form in it replaces.

**The litter.** A porous layer's depth is its matter over its material's bulk density, $`d = M/\rho_b`$, stored and derived again after every change of its matter and every blend (`set_surface_layer_depth`), and it holds $`W_{max} = \theta_s\,\rho_w\,d`$ saturated, $`\theta_s`$ its retention curve's water at saturation; its fill is $`W/W_{max}`$ (`porous_layer_depth`, `porous_layer_capacity`, `porous_layer_fill`). Its water freezes on its material's freezing curve, as a soil layer's does ([soil_biophysics](soil_biophysics.md), "Frozen soil"; `porous_layer_temp`, `porous_energy_state`): at temperature $T$ its liquid is the curve's water at the head $`L_f(T - T_{3ple})/(gT)`$, and its energy is

```math
E = C_d T + W\left[f_{liq}\,u_{liq}(T) + (1 - f_{liq})\,c_{ice} T\right], \qquad C_d = c_{org} M \qquad(5)
```

with $`c_{org}`$ = 1926 J kg⁻¹ K⁻¹ for dry organic matter (Farouki 1986). Water above saturation freezes at $`T_{3ple}`$, on a plateau.

## 2. The stage before the radiation

At each fast step's start, before the radiation, `ground_stage` (called first by `build_frozen`) prepares the layers, so that the two-stream's ground and the ground's balance see one cover of the water layer and one temperature of each layer:

1. The ledgers take the layers' water and energy before anything moves (`surface_layer_totals`): the pack's layers' and the litter's.
2. The canopy intercepts rain and snow (`intercept_precip`; [vegetation_energy_dynamics](vegetation_energy_dynamics.md), The canopy's surface water); what passes it, with its energy, is the throughfall.
3. The litter's water above saturation joins the pack's bottom layer, with the energy that keeps the litter at its temperature; a slot with no matter passes all it holds (`spill_surface_layer_water`). The bottom layer's matrix and grains follow its ice, eqs. (3)–(4).
4. The pack's layers, top down (`pack_of`), enter the water layer's stage (`water_layer_stage`, steps 4–10). Over the step they settle (`pack_compact`, eqs. (7)–(8)) and their grains grow (`pack_grain_growth`, eqs. (9)–(10)), at their state as the step starts.
5. The throughfall's snow is a new top layer, at the energy it carries: the snowfall's, ice at $`\min(T_{3ple}, T_{air})`$, $`T_{air}`$ the air temperature at the canopy-air top, and the ice the crowns let go, at their tissues' temperatures. It takes new snow's density and grains (eq. (6)).
6. The throughfall's rain, at the energy it carries (the rainfall's, liquid at $`T_{air}`$, and the crowns' drip, at their tissues' temperatures), and the water the tissues shed, with its own enthalpy, join the top layer. Its matrix and grains follow the ice it then holds, eqs. (3)–(4): rain that freezes in cold snow fills its pores as refrozen grains.
7. The layers settle into their layering (`pack_settle`; "Layering" below).
8. Each layer's liquid beyond what its ice holds passes down (`pack_percolate`; "Liquid water" below).
9. A pack thinner than `min_depth` is a film: its layers fuse into one. On the litter, the film and the litter come to one temperature, the layer on its freezing curve (`film_on_porous_layer`); on the soil, the film takes the top soil node's temperature and phase. The heat that moves is taken from that layer or that node. A film holds no liquid in its ice: all its liquid is free water.
10. The free water, eq. (1) of the bottom layer, is set apart at that layer's temperature: it becomes the water network's inflow to the pond for the step. A bottom layer all liquid, a pond, sets all of its water apart.
11. The cover of the pack's layers and its free water together (`water_layer_cover_of`) is the step's, and the pack's top layer as it lies exposed, with the free water where it is also the bottom layer (`water_layer_exposed`), gives the pack's optics.

The radiation then runs through the canopy onto the ground the stage leaves (`canopy_ground_radiation`).

**New snow.** The step's snowfall $S$ is a new top layer, its depth $`S/\rho_{new}`$ at new snow's density (`fresh_snow_density`, `new_snow_density`): Anderson (1976)'s law in the air temperature $`T_a`$, with van Kampenhout et al. (2017)'s cold branch and wind term, as CLM5 takes them (Lawrence et al. 2018, eq. 2.8.9):

```math
\rho_{new} = \rho_T + \rho_U\left(\frac{1 + \tanh(U/U_s)}{2}\right)^{n_U}, \qquad
\rho_T = \begin{cases}
\rho_{min} + c_A\left[\min(T_a, T_{high}) - T_{low}\right]^{e_A} & T_a > T_{low} \\
a_1 x - a_2 x^2, \quad x = \min\!\left(T_0 - T_a,\ a_1/(2a_2)\right) & T_a \le T_{low}
\end{cases} \qquad(6)
```

with $`T_0`$ = 273.15 K (0 °C), $U$ the wind, and $`a_1 = \rho_{min}/(T_0 - T_{low}) + a_2\,(T_0 - T_{low})`$, which joins the two branches at $`T_{low}`$. From $`T_{low}`$ = `new_snow_temp_low` (−15 °C), where it falls at $`\rho_{min}`$ = 50 kg m⁻³, snow falls denser as it falls warmer: 104 kg m⁻³ at −5 °C, 149 at 0 °C and 169 from $`T_{high}`$ = `new_snow_temp_high` (+2 °C) up. Colder than $`T_{low}`$, van Kampenhout et al.'s quadratic in the degrees below 0 °C (their eq. 3), of curvature $`a_2`$, rises again, to 85 kg m⁻³ at −30 °C and 110 at its peak, −57.55 °C, below which it is held, as CLM5's code holds it. The wind packs it (their eq. 4): calm air adds 0.6 kg m⁻³, a wind of 5 m s⁻¹ 87 and one of 10 m s⁻¹ 227. The air temperature and the wind are the forcing's at the patch's canopy-air top ([forcing](forcing.md) §8). New snow's grains have the radius of CLM5's ramp in the air temperature (`new_snow_radius`): `new_snow_radius_cold` (54.5 µm, a specific surface area of 60 m² kg⁻¹) at and below `new_snow_radius_temp_cold` (−30 °C), rising linearly to `new_snow_radius_warm` (204.5 µm) at 0 °C and above.

**Settling.** Each layer whose matrix has pores settles over the step (`pack_compact`): its matrix's depth shrinks at the sum of three fractional rates, CLM5's terms, taken at its state as the step starts, and no further than its ice as solid ice:

```math
\begin{gathered}
d_m' = \max\!\left(d_m\,e^{(\dot\varepsilon_1 + \dot\varepsilon_2 + \dot\varepsilon_3)\,\Delta t},\ \frac{I}{\rho_{ice}}\right), \qquad
\dot\varepsilon_1 = -\dot\varepsilon_0\,f_w\,e^{-a_m (T_{3ple} - T) - b_m [\rho - \rho_d]^+},\\
\dot\varepsilon_2 = -\frac{g\,(M_a + W/2)}{\eta}, \qquad
\eta = \frac{\eta_0\,(\rho/c_\eta)\,e^{a_\eta (T_{3ple} - T) + b_\eta \rho}}{1 + f_1\,\theta_l}
\end{gathered}
\qquad(7)
```

with $`\rho = I/d_m`$ the matrix's density, $T$ the layer's temperature, $`M_a`$ the water of the layers above it and $W$ its own, $`\theta_l = L/(\rho_w d_m)`$ its liquid's share of its volume, and $`f_w`$ = `metamorphism_wet_factor` (2) where it holds liquid, 1 where it does not. The rates combine in the exponent, so a step of any length leaves a positive depth, and no layer settles past solid ice. A layer's water and energy do not change as it settles.

- $`\dot\varepsilon_1`$ is the destructive metamorphism of its grains (Anderson 1976, as Oleson et al. 2013 give it, eqs. 7.43–7.44): $`\dot\varepsilon_0`$ = 2.777×10⁻⁶ s⁻¹ at the freezing point, falling exponentially with the degrees of cold, at $`a_m`$ = 0.04 K⁻¹, and with the density above $`\rho_d`$ = 175 kg m⁻³, at $`b_m`$ = 0.046 m³ kg⁻¹ (van Kampenhout et al. 2017, eq. 5).
- $`\dot\varepsilon_2`$ is the overburden (Vionnet et al. 2012, eqs. 5–9): the stress of the layers above and of half the layer's own weight, in pascals, $g$ times their mass as Vionnet et al.'s stress is, over the matrix's viscosity $\eta$, which grows with its density and the cold and falls as liquid fills its pores. $`\eta_0`$ = `overburden_viscosity` folds in Vionnet et al.'s grain-shape factor $`f_2`$ at its largest, 4, where van Kampenhout et al. (2017, eq. 8) fix it, and $`c_\eta`$ = 250 kg m⁻³ is Vionnet et al.'s (van Kampenhout et al. 2017 take 358 to fit firn cores; CLM5's code takes 450, with the weight in kg m⁻²).
- $`\dot\varepsilon_3`$ is wind drift (Vionnet et al. 2012, eqs. 10–12 and Table 3, after Guyomarc'h & Mérindol 1998): from the top down, while the wind can lift each layer's snow, its density relaxes towards $`\rho_{max}`$ = 350 kg m⁻³ over $`\tau_d`$ = 48 h shortened by the drift's strength $\Gamma$ there. That rate of its density, divided by the density, is a fractional rate of its depth:

```math
\begin{gathered}
\dot\varepsilon_3 = -\frac{\Gamma\,[\rho_{max} - \rho]^+}{\tau_d\,\rho}, \qquad
\Gamma = S\,e^{-z/z_d}, \qquad
S = 1 + M - a_U\,e^{-b_U U},\\
M = M_0 - m_d\,2r - m_\rho\,[\rho - \rho_{min}]^+, \qquad
z = \sum_{k<j} d_{m,k}\,(S_{max} - S_k) + \tfrac{1}{2}\,d_{m,j}\,(S_{max} - S_j)
\end{gathered}
\qquad(8)
```

The mobility $M$ is Vionnet et al.'s for rounded grains (sphericity one), lower for coarser grains, the layer's own of diameter $`2r`$, and for snow denser than new snow's least, $`\rho_{min}`$; the drift index $S$ grows with the wind $U$; and $z$, the depth of layer $j$'s middle below the surface, counts each layer above it, and half of its own, at its matrix's depth times $`S_{max}`$ = 3.25 less its index, so mobile snow above shields less than packed snow. A layer whose index is not positive, or whose matrix has no pores, does not drift, and shields every layer below it. Calm air drifts nothing ($`1 + M_0 - a_U < 0`$); the lightest new snow drifts from a wind of about 5.5 m s⁻¹.

**Grains.** Each layer's grains grow over the step (`pack_grain_growth`), at its state as the step starts, as CLM5's do (Lawrence et al. 2018, eq. 2.3.73). Dry grains grow at the rate Flanner & Zender (2006) fitted,

```math
\frac{dr}{dt} = \dot r_0\left(\frac{\tau}{r - r_0 + \tau}\right)^{1/\kappa}, \qquad
\Delta r = \tau\left[\left(y^p + \frac{p\,\dot r_0\,\Delta t}{\tau}\right)^{1/p} - y\right], \quad
y = 1 + \frac{[r - r_0]^+}{\tau}, \quad p = 1 + \frac{1}{\kappa} \qquad(9)
```

from the radius $`r_0`$ = 54.5 µm the fit starts at, with its parameters $\tau$, $\kappa$ and $`\dot r_0`$ fitted at each point of a grid of temperature (223–273 K), temperature gradient (0–300 K m⁻¹) and density (50–400 kg m⁻³), read from `grain_growth_file` (`load_snow_tables`). Grains finer than $`r_0`$ grow as grains of $`r_0`$ do. The step solves the law exactly at each of the eight grid points around the layer's temperature, the size of its temperature gradient and its matrix's density, and weighs the eight growths linearly between them, a value beyond the grid's edge held at the edge (`dry_growth`, `fit_growth`): the fitted parameters vary too wildly from one grid point to the next to be weighed themselves ($\kappa$ spans 0.002 to 2×10⁸ over the grid, and $\tau$ 10⁻³⁸ to 73 m). A layer's temperature gradient is across its thickness, from its top's temperature to its bottom's, each the mean of the temperatures either side weighted by the other side's thickness, a linear profile between the layers' middles: the top layer's top is its own temperature, and the bottom layer's bottom is shared with the node below, the litter or the top soil layer, over that node's depth. At −10 °C and 250 kg m⁻³, grains of 0.1 mm grow by 1.5 µm in a day with no gradient and by 10 µm across 50 K m⁻¹. Wet grains then grow by Brun (1989)'s law, solved exactly over the step:

```math
\frac{dr}{dt} = \frac{C\,f^3}{4\pi r^2}, \qquad
r'^3 = r^3 + \frac{3\,C\,f^3\,\Delta t}{4\pi}, \qquad
f = \min(f_{liq},\ f_{max}) \qquad(10)
```

with $C$ = `grain_wet_growth_coef` and $f$ the liquid's share of the layer's water, held at $`f_{max}`$ = `grain_wet_liquid_max` (0.1), the largest in Brun's data: a layer one tenth liquid grows grains of 0.1 mm to 0.21 mm in a day. A layer without ice grows no grains.

**Layering.** The pack's layers keep to a layering of target thicknesses (`pack_settle`). `layer_bottoms` lists each layer's target bottom below the pack's top, CLM5's 0.02, 0.07, 0.18 and 0.41 m by default, so the targets, each bottom less the one above (`target_thickness`), are 2, 5, 11 and 23 cm from the top; the pack holds one layer more than the list, the deepest bounded by none: five at the defaults. A layer's thickness is its depth, eq. (2). Once the snowfall and the rain have joined it, the pack applies three rules in rounds, until none applies:

1. The topmost layer thicker than `split_ratio` (1.5) times its target splits in place (`pack_split`): it keeps its target, and the rest, alike in all but amount (its temperature, liquid fraction, density and grains), becomes a layer just below it.
2. A pack of more layers than it may hold fuses the adjacent pair whose grains are nearest in radius, the topmost of equals, among the pairs whose sum lies within the upper one's split point: the deepest pair always does, the deepest layer being bounded by none.
3. Where neither applied, the topmost layer thinner than its least (`least_thickness`) fuses with its neighbour of nearer grain radius, the one above of equals: the top layer's least is `min_depth`, a lower one's `merge_ratio` (0.5) times the target of the layer above it.

A fuse (`pack_fuse_pair`) adds the two layers' water, energy and matrix depths and mixes their grains by eq. (4); where the mixed energy melts or freezes some of their ice, the matrix and grains follow it, eqs. (3)–(4). The step's snowfall, a layer of its own, thus stays the pack's top with its own density and grains until it is too thin or the pack too full, and fusing the pair of nearest grains keeps unlike snow, fine new snow over coarse old grains, apart longest: a storm's next snowfall joins the storm's earlier snow, their grains alike. Each target is at least `merge_ratio` times the one above, and `split_ratio` at least 1 + `merge_ratio`, so a split's remainder is never thin enough to merge back.

**Liquid water.** Each layer, top down, passes its liquid beyond what its ice holds, eq. (1) of its own water, to the layer below at its own temperature (`pack_percolate`): in a colder layer it freezes, warming it, and that layer's matrix and grains take the ice it gains, eqs. (3)–(4). A layer its liquid leaves thinner than its least, a top of rain or melt that is all or nearly all liquid, does not stay a layer of its own: what is left of it joins the layer below. The water passes the whole pack within the stage. What the bottom layer's ice does not hold is the free water, which the water network moves over the step (§4).

**Cover.** The pack covers the fraction of Niu & Yang (2007), over its depth $d$, its layers' eq. (2) summed with its free water in the bottom one, and its bulk density $`\rho = W/d`$, its water over that depth (`water_layer_cover`, `water_layer_cover_of`):

```math
f = \tanh\!\left(\frac{d}{s}\right), \qquad s = a\,z_{0g}\left(\frac{\rho}{\rho_{ref}}\right)^{m} \qquad(11)
```

with $a$ = `cover_scale_factor` (2.5), $`z_{0g}`$ = `[aerodynamics].soil_rough` (0.01 m), $`\rho_{ref}`$ = `cover_density_ref` (100 kg m⁻³) and $m$ = `cover_density_exponent` (1). New snow of 100 kg m⁻³ has a scale of 2.5 cm, so 1 cm of it covers 38 % of the ground; a pack of 250 kg m⁻³ has one of 6.25 cm: 1 cm covers 16 % and 10 cm covers 92 %. A film covers nothing. The same law covers a pond, at the density of water: a 5 mm pond covers 2 %.

**Optics.** The pack's albedo is its top layer's as it lies exposed (`snow_albedos`). Snow's albedo in each band follows its grains' radius and the light (`snow_albedo`), by asymptotic radiative transfer (Kokhanovsky & Zege 2004; Libois et al. 2013, eq. 15): at each wavelength $\lambda$ a snow of grains of radius $r$ reflects

```math
\alpha_\lambda(r, u) = \exp\!\left(-\frac{8}{3}\,u\,\sqrt{\gamma_\lambda\,\frac{B\,r}{1 - g^G}}\right), \qquad
\gamma_\lambda = \frac{4\pi\,m_{im,\lambda}}{\lambda}, \qquad
u_{dir} = \frac{3\,(1 + 2\mu_0)}{7}, \quad u_{dif} = 1 \qquad(12)
```

with $`\gamma_\lambda`$ ice's absorption coefficient, $`m_{im}`$ the imaginary part of its refractive index (Warren & Brandt 2008), $`B/(1 - g^G)`$ = `grain_shape_ratio`, the grains' absorption enhancement $B$ over one less their geometric asymmetry $`g^G`$ (5.714, from Libois et al. 2014's $B$ = 1.6 and $`g^G`$ = 0.72), and $u$ the light's escape factor: $`u_{dir}`$ for the sun's beam at the cosine $`\mu_0`$ of its zenith angle, and one for diffuse light, $`u_{dir}`$'s mean over an even sky. A band's albedo averages eq. (12) over the band's wavelengths, the visible below 0.7 µm, where the forcing splits sunlight, and the near infrared above, each weighted by the sunlight's share $`w_\lambda`$ there in the direct beam or in the diffuse light (`snow_optics_file`), and the beam's share $`\beta_b`$ of the band's light above the canopy, the forcing's, weighs the two (`canopy_ground_radiation`):

```math
\alpha_{snow,b} = \beta_b\,\frac{\sum_{\lambda\in b} w_{dir,\lambda}\,\alpha_\lambda(r, u_{dir})}{\sum_{\lambda\in b} w_{dir,\lambda}}
 + (1 - \beta_b)\,\frac{\sum_{\lambda\in b} w_{dif,\lambda}\,\alpha_\lambda(r, 1)}{\sum_{\lambda\in b} w_{dif,\lambda}} \qquad(13)
```

The two averages are tabled once, as the snow files are read (`read_snow_optics`), against the grains' optical size $`u\sqrt{B r/(1 - g^G)}`$, and read off the table linearly (`table_albedo`). In diffuse light, new cold snow's grains (55 µm) reflect 0.99 of the visible and 0.80 of the near infrared, and grains of 1 mm 0.96 and 0.53; a low sun's beam is reflected more than a high one's (for 55 µm grains, 0.70 of the near infrared at 60° from the zenith against 0.64 overhead). Snow's albedo ages as its grains grow, dry and wet, not with time.

The layer's albedo in each band weighs three surfaces (`water_layer_albedo`, `water_layer_optics_shares`): the water standing above the matrix, the share $`s = \min(1, \max(0, I/\rho_{ice} + L/\rho_w - d_m)/d)`$ of the depth, at standing water's albedo; and the matrix, at snow's albedo, eq. (13), over its porous share $p$, and at solid ice's over the rest:

```math
\alpha = s\,\alpha_{liq} + (1 - s)\left[p\,\alpha_{snow} + (1 - p)\,\alpha_{ice}\right], \qquad
p = \min\!\left(1,\ \max\!\left(0,\ \frac{\rho_{co} - \rho_m}{\rho_{co} - \rho_{firn}}\right)\right) \qquad(14)
```

with $`\rho_m = I/d_m`$ the matrix's density, $`\rho_{firn}`$ = `firn_density` (550 kg m⁻³), firn's, up to which a matrix is snow, and $`\rho_{co}`$ = `ice_closeoff_density` (830 kg m⁻³), from which its pores are closed and it is ice. New snow has $s = 0$ and $p = 1$; a pond has $s = 1$; a pond frozen solid has $p = 0$.

**Conduction.** Each layer's matrix conducts at a quadratic law of snow's effective conductivity in its density, with coefficients `conductivity_coeffs` $`c_1, c_2, c_3`$, by default Calonne et al. (2011)'s regression (as Brondex et al. 2023 give it, their eq. A3, fitted at 271 K over about 100–550 kg m⁻³) (`snow_matrix_conductivity`); the water standing above the matrix conducts as still liquid water, $`k_w`$ = 0.57 W m⁻¹ K⁻¹ (`water_layer_resistance`):

```math
k_m = c_1 + c_2\,\rho_m + c_3\,\rho_m^2, \qquad
R_w = \frac{d_m}{k_m} + \frac{d - d_m}{k_w} \qquad(15)
```

At Calonne's coefficients new snow of 100 kg m⁻³ conducts 0.037 W m⁻¹ K⁻¹, a pack of 250 kg m⁻³ 0.15 and one of 400 kg m⁻³ 0.37. Outside its fitted range the law is used as it is: the lightest new snow, 50 kg m⁻³, conducts 0.024 W m⁻¹ K⁻¹, and a matrix at solid ice's density about 2.0.

A porous layer holds its water in its lower part and dries from its top (§4), so its heat crosses the dried top at the material's dry conductivity, in series with the wet part at its wet one (`porous_layer_resistance`):

```math
R_p = d\left[\frac{1 - W/W_{max}}{k_{dry}} + \frac{W/W_{max}}{k_{wet}}\right] \qquad(16)
```

3 cm of dried litter over 3 cm of wet litter conduct 0.11 W m⁻¹ K⁻¹.

## 3. Energy: one stack over the soil top

Every evaluation of the march solves the layers' energy together (`surface_stack_exchange`, at every stage of either integrator), against the canopy air and the top soil node as the march holds them there. The nodes themselves, all but the top soil node's temperature and the heat of the water rising out of it, are the same for the whole step, so they are built once, when the step's record is (`build_surface_stack`); `ground_surface_exchange` builds and solves at once. The **nodes** are the pack's layers, where it holds water and covers some ground, and the litter where it lies, top down; the top soil node is the stack's held lower boundary. Only the pack's top layer takes the pack's radiation and exchanges with the canopy air; the layers beneath it exchange heat with their neighbours alone. The node of the pack's bottom layer also holds, over the step, the free water, as much of it as the water network leaves at the step's end, and the plant tissue the pack buries (§6), as a dry heat capacity at its temperature; the water it gives the ground leaves it at its temperature.

**The top-face convention.** A node's one temperature is its top face's: it emits, and exchanges heat and vapour with the canopy air, at that temperature, and its heat to the node below crosses its whole depth. The pack's layering keeps a thin layer at its top, 2 cm at the default targets, so its surface, which the air and the emission read, is that layer's, and the layers below it hold the pack's cold content at their own temperatures. The conductance between node $i$ and the node below it is $`c_i/R_i`$, and between the bottom node and the top soil node $`c_n/(R_n + r_{soil})`$, with $R$ the layer's resistance, eq. (15) or (16), $`r_{soil} = |z_1|/k_{soil,1}`$ the top soil node's half layer at its conductivity at the step's start, and $c$ the contact: the pack's cover for each of the pack's layers, 1 for a porous layer. The pack thus passes heat only over its cover, and a deepening pack decouples the soil.

**Each node's balance.** Over the step, node $i$'s energy $`e_i`$ satisfies a backward-Euler balance (`stack_residual`):

```math
e_i - e_i^0 = \Delta t\left[A_i\left(R_{sw,i} + \varepsilon_i\left(L^{\downarrow} - \sigma T_i^4\right) - H_i - \lambda_i E_i\right) - \Lambda_i + Q_i\right] \qquad(17)
```

- $`A_i`$ is the node's exposed share, eq. (18): the pack's cover for its top layer, none for the layers beneath it; the litter's cover of what the pack leaves.
- $`R_{sw,i}`$ is the shortwave it absorbs at its own optics, and its longwave is formed at its own temperature at the step's start, $`T_i^0`$ in eq. (17)'s $`\sigma T_i^4`$, and held over the step, as each tissue's is and as the two-stream took it ([vegetation_energy_dynamics](vegetation_energy_dynamics.md), "The longwave is held over the step"; §3, "The ground's radiation").
- $`H_i = g_a\rho c_p(T_i - T_{cas})`$ is its sensible heat through the ground's one aerodynamic conductance $`g_a`$, the leg its vapour takes too (§4).
- $`\lambda_i E_i`$ is the pack's top layer's vapour, live in the march: $`E = g_a\rho\,[q_{sat}(T, f_{liq}) - q_{cas}]`$ over its cover, saturated over its own mixture of ice and liquid, eq. (19), and leaving at the layer's state. The flux is limited by the water the layer holds, as a tissue's surface-water evaporation is: with $`S`$ the layer's water over the step per unit of its cover and $`d`$ the flux above, the layer gives $`S\,(1 - e^{-d/S})`$ (`supply_limit`), which never passes what the layer holds and goes to zero smoothly as it empties, so a top layer that sublimates whole leaves with all its energy.
- $`\Lambda_i`$ is the litter's vapour, held at the water network's rate (§4), which takes its whole enthalpy $`h_{vap}(T_i)`$ from the layer's energy at the layer's temperature. The layer's phase law then reads what is left, so the balance does not depend on which phase gave the vapour.
- $`Q_i`$ is conduction to and from its neighbours, and the heat of the water that moves through the stack (`link_heat`, `advect_through`): water passing down leaves a node at that node's temperature and arrives at the next at the giver's, and water rising from the soil arrives at the top soil node's.

The sensible heat, the vapour and the conduction are linearised about the node's start temperature, as each tissue's are, except the pack's live vapour, a curve: Newton solves the stack on the vapour's tangent, then compares the tangent with the curve at the temperature it ended at and, where they differ by more than the stack's tolerance, retakes the tangent there and solves again, so the stack converges onto the curve itself. (A node's own balance, in the sweeps below, does the same: it is solved again on the tangent where it ended, until the tangent lies on the curve to within the stack's temperature tolerance.) A pack layer's energy is on the pure-water plateau (`water_phase`), and a porous node's on its freezing curve, eq. (5) (`porous_energy_state`). **Newton** on the node energies, with the tridiagonal Jacobian of eq. (17), solves the stack (`surface_stack_balance`); should it not converge, Gauss–Seidel sweeps solve each node in turn with its neighbours held (`surface_node_balance`: on a plateau, the ice line or the liquid line in closed form; on a freezing curve by a bracketed Newton, `curve_node_root`). Each balance is implicit in its own temperature through its sensible heat, its vapour and its conduction (not its emission, which is held), so a node of little heat capacity relaxes towards its balance and cannot overshoot it. A run's log reports the stack's Newton iterations and fallbacks at its end (`surface stack`).

**The soil's top face.** The top soil node receives the bottom node's conduction, the heat of the water crossing into it at the temperature it leaves the stack at, less what rises from it, and less its own evaporation's latent heat. The bare soil, the ground no layer covers, exchanges over its exposed share, eq. (18), at the top soil node: its net radiation at the step's start and its sensible heat.

**Commit.** After the march each layer takes the time integral of its exchange (`water_layer_commit`, `commit_surface_layer_exchange`, in `ed_water_layer`, as a tissue's is `commit_tissue_energy`): its energy and the vapour it lost; the pack's bottom layer also the free water the network returns, and its top layer the canopy air's condensate. Each pack layer's matrix and grains then follow the ice it holds, eqs. (3)–(4), from the ice it held over the step: ice that melted or sublimated takes its share of the matrix, and ice that formed fills its pores as refrozen grains. The layers, the canopy air and the soil close together in the whole-column ledgers.

### The ground's radiation

Each layer is one node over the whole patch (§1), and the pack's surface is its top layer's, but the layers below a surface show through its gaps. A layer's **cover** $`c_k`$ is one less its gap fraction seen from above, as a canopy layer's is $`1 - e^{-k\,\Omega L}`$ with $\Omega$ its clumping index ([canopy_radiation_transfer](canopy_radiation_transfer.md) §2): the pack's is eq. (11), whose depth law gives a patchy pack's gap fraction directly. The litter is flat pieces, fallen leaves, of one-sided area $`A_m`$ per dry mass, so its matter $M$ is a layer of area index $`A_m M`$, and its cover is that layer's, $`c_L = 1 - e^{-\Omega A_m M}`$ (`porous_layer_cover`), with $\Omega$ the pieces' clumping index, one where they lie at random: Gregory (1982)'s cover of crop residue by its mass. Flat pieces project $`G/\mu = 1`$ whatever the direction, so the cover is the same for the sun's beam and the sky's diffuse light. A thinning litter's cover goes to zero with its matter, at the slope $`\Omega A_m`$, so the litter leaves the radiation and the air as it leaves the ground: from `min_depth` (4.5 g m⁻²) it covers 4 % of the ground at the defaults. The layers' gaps lie at random over one another, so their gap fractions multiply, and a surface's **exposed share** $`a_k`$, the share of the ground on which a ray looking straight down first meets it, is the ground's analogue of a canopy's sunlit fraction (`exposed_shares`, `ground_exposed_shares`). Over the surfaces top down, the pack, the litter and the bare soil beneath them all,

```math
a_k = c_k \prod_{j<k} (1 - c_j), \qquad a_{soil} = \prod_j (1 - c_j), \qquad
\bar\varepsilon\,\sigma T_{eff}^4 = \sum_k a_k\,\varepsilon_k\,\sigma T_k^4 \qquad(18)
```

The shares sum to one. Each surface takes its radiation and exchanges with the canopy air over its exposed share (eq. (17)'s $`A_i`$), and passes heat to the node below it over the whole patch.

The two-stream sees one ground. Its layers lie on one another with no space between, so the light a lower surface reflects in a layer's gap leaves through that same gap: the ground's albedo in each band and its emissivity $`\bar\varepsilon`$ are its surfaces' own weighted by their exposed shares, with no light passing back and forth between them. A canopy's layers, which stand apart, take the two-stream's adding instead. The ground emits at the temperature $`T_{eff}`$ at which $`\bar\varepsilon`$ emits what the surfaces emit at their own temperatures, eq. (18) (`ground_optics_mix`); a single exposed surface is the ground exactly. The pack takes its own optics, its top layer's (eqs. (12)–(14), at its grains, the sun's angle and the sky's share of beam, and `[ground_surface_layer.water].emissivity`) at that layer's temperature, the litter its material's (`albedo_vis`, `albedo_nir`, `emissivity`, the pieces opaque) at its own temperature, and the bare soil the soil's (`[soil].albedo_*_dry`, `albedo_*_saturated` and `ground_emissivity`) at the top soil node's.

What reaches the ground in each band is then shared at each surface's own optics, per unit of its exposed share (`surface_shortwave`): each layer's shortwave, whose longwave its node forms at its own temperature, and the bare soil's net radiation, at its albedo by its colour and its top layer's water ([canopy_radiation_transfer](canopy_radiation_transfer.md) eq. (14)). Weighted by the shares they sum to what the two-stream gives the ground, so the canopy and the ground agree on the ground's radiation. The shortwave is split by albedo, not by area: on half-covered ground the snow's half absorbs far less than the uncovered half.

### Vapour saturates over ice

The pack's top layer's saturation humidity is taken over its own mixture of ice and liquid, through the saturation vapour pressure

```math
e_{sat}(T,f_{liq}) = f_{liq}\,e_l(T) + (1-f_{liq})\,e_i(T), \qquad
e_p(T) = e_{3ple}\left(\frac{T_{3ple}}{T}\right)^{(c_p-c_{p,v})/R_v}
         \exp\left[\frac{L_p(T_{3ple})}{R_v\,T_{3ple}} - \frac{L_p(T)}{R_v\,T}\right] \qquad(19)
```

with $p$ the phase: liquid ($`c_p=c_{p,l}`$, $`L_p=L_v`$) or ice ($`c_p=c_{p,i}`$, $`L_p=L_s`$), $`L_v(T)`$ and $`L_s(T)`$ the latent heats of [canopy air space biophysics](canopy_air_space_biophysics.md) (`latent_heat_vap`), $`R_v`$ the vapour's gas constant and $`e_{3ple}`$ the saturation vapour pressure at the triple point (`es_3ple`, 611.655 Pa; Ambaum 2020, eq. 14). This is Ambaum's (2020) closed form of the Clausius–Clapeyron equation for a latent heat that is linear in temperature, so the slope is **by definition**

```math
\frac{\partial e_p}{\partial T} = \frac{L_p(T)\,e_p(T)}{R_v\,T^2} \qquad(20)
```

(`sat_vapor_pressure_temp_deriv`), with the same $`L_p`$ the energy budget uses: the second law holds between the vapour pressure and the heat a flux of vapour carries. An empirical fit such as Bolton's or Magnus's has no such link. Ice's latent heat at $`T_{3ple}`$ is the liquid's plus the heat of fusion, so both branches equal $`e_{3ple}`$ **exactly** at $`T_{3ple}`$, where a melting pack sits, and the blend is continuous in temperature and in $`f_{liq}`$: a pack that freezes or melts slides between the curves rather than stepping. The slope of the blend is taken at fixed $`f_{liq}`$.

$`f_{liq}`$ is the layer's own liquid fraction, not a temperature threshold. Its energy is ice-aware (vapour that leaves an ice-referenced store takes vaporisation plus fusion), so its vapour must be too. Over ice $`e_{sat}`$ is 9 % lower at −10 °C, 18 % at −20 °C and 26 % at −30 °C, so the liquid curve would overstate it, and with it the driving gradient, by 10 %, 22 % and 34 %. With the model's own heat capacities and latent heat, the ice form is within 0.01 % of Murphy & Koop (2005) at −10 °C and 0.1 % at −30 °C, and the liquid form within 0.04 % at −10 °C, 0.09 % at 20 °C and 0.24 % at 40 °C.

A frozen litter or soil layer does not use the blend: its liquid sits on its freezing curve, whose potential puts the liquid's vapour pressure at the ice's, so Philip's humidity on that potential over liquid saturation already carries the ice ([soil_biophysics](soil_biophysics.md), "Frozen soil"). The blend is not used for dewpoint conversion or a diagnostic vapour-pressure deficit: dewpoint is defined over liquid.

## 4. Water

**Nodes of the water network.** The free water of the pack's bottom layer is the network's top node, the pond, and the litter where it lies is a node between the pond and the top soil layer ([soil_plant_water](soil_plant_water.md) §1). The network moves water only; the heat it carries is the stack's (§3). The litter is a soil layer to the solver, on its material's retention curve and saturated conductivity at its depth, rebuilt each step (`surface_layer_curve`), so it fills, drains to the soil and is drawn on by a drying soil as a soil layer is. Its ice is held over the step as a soil layer's is (`soil_ice_state`): it adds its water, impedes the flow by $`10^{-6\,\theta_{ice}/\theta_s}`$ (CLM5) and leaves its pores to the liquid. A layer holding less than its residual carries what it lacks as an offset over the step, one rule for porous and soil layers. The roots take nothing from the litter. A litter pushed past saturation stores through the specific storage and pushes water up to the pond, and what it holds past saturation joins the pack's bottom layer at the next stage (§2).

**Faces.** Each side of a face is a half-cell of its own node's material, the litter's or the soil's, whose steady flow is exact in that material's Kirchhoff potential; the litter's face onto the top soil layer is the two halves in series, and the pond's face onto the litter is the litter's half-cell from the pond's head ([soil_biophysics](soil_biophysics.md) eqs. (3)–(4), "The faces"). A thin litter therefore passes no more water to the soil than the soil's own half takes, and an empty pond's head over it measures what more the litter could take.

**Evaporation: one law, one leg.** The litter and the top soil layer evaporate by the soil's law: Philip's pore humidity $`\alpha(\psi) = \exp(\psi g/R_vT)`$ at the store's potential, implicit in the network, with its supply limit at residual. The litter holds its water in its lower part and dries from its top, as the soil's top layer does under its dry surface layer (Swenson & Lawrence 2014), and by the same law (`dry_layer_resistance`, `slot_evaporation_setup`): a dried depth that is the whole layer when it holds nothing, crossed at water vapour's diffusivity in air $`D_v`$ times the Millington–Quirk tortuosity of its open pores, $`\theta_{s}^{4/3}`$. Layer $i$'s path to the ground's surface node is

```math
g_i = \frac{1}{r_{dry,i} + \sum_{j<i} r_{cover,j}}, \qquad
r_{dry,i} = \frac{d_i\,(\theta_{s,i} - \theta_i)/\theta_{s,i}}{D_v\,\theta_{s,i}^{4/3}}, \qquad
r_{cover,j} = \frac{d_j\,\theta_{s,j}^2}{D_v\,\epsilon_j^{10/3}} \qquad(21)
```

with $`r_{cover,j}`$ the open pores $`\epsilon_j = \theta_{s,j} - \theta_j`$ of each porous layer above it that the vapour crosses: the top soil layer's vapour crosses the litter's open pores, in series with its own dry surface layer. A saturated layer has no open pores and passes no vapour. The ground beneath the pack's gaps is **columns**, one under each surface's exposed share, eq. (18): under the litter's share the litter and the soil beneath it evaporate, the soil's vapour crossing the litter's pores, and under the bare soil's share the soil alone, through no litter. In each column the paths of its stores meet at its surface node in parallel, and the node passes their sum to the canopy air through the ground's one aerodynamic leg $`1/g_a`$, the leg its sensible heat takes (`ground_vapour`, `network_vapour`). The node's humidity is in closed form, $`q_s = (g_a q_{cas} + \sum_k g_k q_k)/(g_a + \sum_k g_k)`$ over the stores that evaporate into it, and store $i$ evaporates

```math
E_i = a_c\,\rho\,g_i\,\left[q_i - q_s\right]^+ \qquad(22)
```

over its column's share $`a_c`$, summed over the columns it lies in. A store drier than the node takes nothing, from the air or from the other stores: there is no dew into the litter. Its supply limit tapers its path to nothing at residual (`evaporation_supply`). The layer's dried depth is its own, set by its water, so it is implicit in the network. 3 cm of dry litter add about 1,400 s m⁻¹ at 280 K, many times the ground's aerodynamic resistance. A drying litter comes to equilibrium with the canopy air: at 30 % relative humidity near −1.7×10⁴ m and θ ≈ 0.012.

**Condensate.** Vapour the canopy air condenses onto the ground joins the pack's top layer, the ground's top water store.

## 5. How the layers come and go

**The litter follows its pool**, as a cohort's size follows its carbon. The pool is the state: wherever it changes, the layer's dry matter is set from what its material's `mass_source` gives (`set_litter_layer_from_carbon`, which the slow step's `commit_litter_layer` calls). That is at a run's start, at a restart, at every slow step after the soil-carbon step (and with it off too), and after a treefall gap and patch fusion, which mix the pools and the layers' matter apart: a patch whose pool makes less than `min_depth` of litter has a pool and no layer.

- `metabolic_litter`: $`M = 2\,C_{fast,grnd}`$, the above-ground metabolic litter pool's carbon over half of dry organic matter being carbon (`c2b`), a layer from `min_depth` (`porous_layer_matter`). The structural pool holds the coarse woody debris too, which spread over a gap patch would make a layer tens of centimetres deep, so it is left out.
- `none`: no layer.

Litter that falls enters at the temperature its tissue fell at: the leaves', fruit's and seed's at the leaf temperature, the wood's and the storage it held at the wood temperature. The litter accumulator carries that dry heat with the above-ground labile stream (`litter_input_t`'s `heat_grnd`, set in `add_necromass`), as the shed water carries its enthalpy; litter that falls where there is no layer brings none. The rest of a change, the matter that decomposed or that a mix brought, moves its dry heat at the layer's temperature (the top soil layer's, for a layer it starts). Both are a declared term of the slow ledger, and the layer's depth follows its matter. New matter then takes its water from the top soil layer, as new leaves take theirs from the wood (`fill_new_litter_water`): the water its own volume holds at the matric head it and the top soil layer share once that water has left the soil layer (`shared_matric_head`), with that water's energy there, at the soil's temperature and liquid fraction (`set_surface_layer_water`): a matched move, which the slow ledger needs no declaration for. A large fall of litter on dry soil so takes what the soil can give at a shared head, and never draws the soil below its air-dry head (CLM5's −10⁴ m, `PSI_AIR_DRY`). At a run's start the water comes from outside, at the top soil layer's head, temperature and liquid fraction. Water above what the litter's new depth holds saturated, and all of its water and energy when its matter is gone, joins the pack's bottom layer (`spill_surface_layer_water`). A restart rebuilds a layer its state file lacks and removes one its `mass_source` does not give.

**The pack** starts a run as one layer of `initial_mass` of ice at `initial_temp`, new snow at that temperature in calm air: its matrix at eq. (6)'s density and its grains at new snow's radius (`seed_snow`). The first step's layering splits it if it is thicker than the layering allows its top layer (§2).

**The state file** holds each field of the record as one variable over (patch, slot), `surface_layer_{dry_mass,water,energy,depth,temp,fliq,grain}_pa`, and names its slots in the global attribute `surface_layers` (`litter`, then `water` once for each of the pack's `N_WATER_MAX` slots). A file of the run's porous layers and of one to `N_WATER_MAX` pack slots is read, a pack of fewer slots leaving those above its top empty; any other file is refused, naming both. A file without the grains gives each pack layer new snow's grains at its temperature. A file that holds the snow pack (`snow_*_layer_pa`) and the pond (`soil_w_surface_pa`) apart, is read into the pack's bottom layer: the pond joins it, the pack's depth is its matrix's, its matrix follows its ice by eq. (3), and its temperature is read off the sum (`read_snow_pack`; the older layout of state files, with no `state_format`); the litter is built from its pool at the restart.

**Mixing two patches.** Fusion and gap formation area-weight each porous layer's water, energy, matter and depth (`blend_ground_surface`), and mix the two packs layer by layer (`blend_pack`): the pack of more layers keeps its layers, and each layer of the other gives each of them what of it lies at the same shares of its own pack's depth, top down, so each pack's top snow mixes with the other's (a pack of no depth counts each layer an equal share). Each amount passes whole, and each layer's water, energy and matrix depth mix as amounts, area-weighted, and its grains by eq. (4); where the mixed energy melts or freezes some of the ice, its matrix and grains follow by eqs. (3)–(4). The site's totals are kept. Then what those amounts imply is read off them once (`settle_patch_stores`), as a fused cohort's size and temperatures are: the litter's depth from its blended matter, and the temperatures and liquid fractions from the blended energies.

## 6. Burial by snow

A snow pack buries the crowns it reaches (`gather_patch`, `crown_exposed_fraction`). A cohort's crown spans from its base, `[allometry].crown_base_fraction` of its top, to its top, its height bent down by the pack by the share `snow_bending`; the crown's share above the pack's matrix depth $`d_m`$, its layers' summed (`pack_matrix_depth`), is exposed:

```math
x = \begin{cases} 1 & d_m \le z_b \\ (z_t - d_m)/(z_t - z_b) & z_b < d_m < z_t \\ 0 & d_m \ge z_t \end{cases}, \qquad
z_t = H\,(1 - b), \quad z_b = c\,z_t \qquad(23)
```

with $H$ the height, $b$ = `snow_bending` and $c$ = `crown_base_fraction`. A pond, which has no matrix, buries nothing. The exposure holds over each slow step's fast loop.

- **What the canopy sees.** Each cohort's leaf and wood area take its exposed share: its radiation, gas exchange and transpiration, its canopy-air exchange and its interception. While a pack lies, the canopy stands at its bent tops, $`H_j(1 - b_j)`$, on the pack's top, for the roughness and displacement ([canopy_aerodynamics](canopy_aerodynamics.md) §1).
- **Respiration.** Leaf and stem respiration run on the whole tissue, buried or not.
- **Buried tissue's heat.** A cohort's buried share joins the node of the pack's bottom layer: its heat capacity and energy join the node's, and after the step it takes the node's temperature, the heat it gains or loses a matched pair with that layer's energy (`buried_tissue_store`, `commit_tissue_energy`). The heat of the water that reaches a cohort splits between its exposed and buried shares the same way (`tissue_water_heat`).
- **Phenology.** A wholly buried cohort's cues read no light, and its buried share reads the ground top's temperature ([plant_phenology](plant_phenology.md)).

## 7. What reads the layers

- **The aerodynamics:** the under-canopy stability reads the temperature of the surface the canopy air meets: the pack's top layer's over the pack's cover, eq. (11), and elsewhere the ground top's beneath the pack: the litter's and the top soil node's, weighted by their exposed shares in the pack's gaps (`surface_layer_top_temp`), so it is the litter's under a whole sheet and moves to the soil's as the litter thins.
- **Decomposition:** the above-ground litter pools (metabolic and structural, both lying on the ground) take the ground top's temperature and, as their moisture, the litter's saturation above residual, $`(W - W_{res})/(W_{max} - W_{res})`$, as the soil's moisture is read, instead of the top soil layer's ([soil_carbon](soil_carbon.md)).
- **The ledgers:** the layers' water and energy are stores of the whole-column budgets and of the slow ledger (`surface_layer_totals`). The water they exchange with the soil and each other is a transfer between stores with its enthalpy; their vapour leaves through the canopy air.
- **The outputs:**

| Output | Meaning |
|---|---|
| `mean_water_layer_mass_py`, `_pa` | the pack's water over its layers: snow, ice and the liquid they hold, the pond included |
| `mean_water_layer_ice_py` | its ice |
| `mean_water_layer_depth_py` | its depth, eq. (2) summed over its layers |
| `mean_water_layer_cover_py` | its cover, eq. (11) |
| `mean_free_water_py`, `_pa` | the pond the water network ends the step with |
| `mean_litter_water_py`, `_pa` | the litter's water |
| `mean_litter_cover_py` | the litter's cover, $`c_L`$ |
| `mean_ground_top_temp_py`, `_pa` | the ground top's temperature: the litter's and the top soil node's by their exposed shares |
| `mean_ice_melt_py` | the pack's net ice to liquid, over its layers |
| `mean_water_layer_evap_py` | the pack's vapour, its top layer's: sublimation and the pond's evaporation, deposition negative |
| `mean_infiltration_py` | the pond's flow into the ground: into the litter where there is one |
| `mean_ground_evap_py` | the vapour from the pack, the litter and the soil |

## 8. Limitations

- **Each pack layer is one mixture.** A layer holds its ice and liquid as one mixture on the plateau, so a pond, the bottom layer's free water, cannot hold an ice lid over liquid, and still water's conductivity understates a convecting pond's heat transport. Liquid passes the whole pack within the stage, with no travel time.
- **Clean snow.** Snow's albedo is pure ice's, with no impurities, dust or soot, so clean new snow reflects 0.98–0.99 of the visible, more than snow darkened by deposits does.
- **The wind above the canopy.** New snow's density, eq. (6), and its drift, eq. (8), read the wind at the canopy-air top, which overstates both on the ground under a forest's canopy.
- **The sky's beam share.** The pack's albedo weighs its beam and diffuse albedos by the beam's share of the light above the canopy, eq. (13), not of the light that reaches the ground.
- **The grain-growth fit's grid.** Eq. (9)'s fit spans 223–273 K, 0–300 K m⁻¹ and 50–400 kg m⁻³; a layer beyond an edge grows its grains as at the edge.
- **The pond's contact area.** The free water infiltrates and runs off over the whole patch, while its energy exchanges and conducts over its cover, eq. (11): a 5 mm pond covers 2 % of the ground.
- **One litter material.** The litter's pieces have one area per mass and clumping, and its cover follows its matter alone: a litter of needles or grass, or one that has settled and overlaps, differs only by the parameters a site sets.
- **The litter's hydraulics.** The litter is a continuum porous layer on the retention and conductivity curves the config gives (by default Letts et al. 2000's surface moss, as CLASS takes it), so a thin litter over a wet layer below draws water up and evaporates near the rate the air allows. Forest-floor measurements support continuum flow through the forest floor as a whole (Kosugi et al. 2001). Models of the litter layer itself instead exclude capillary rise into it (Napoly et al. 2017), and the evidence is mixed (Matthews 2014).
- **No moss mat.** A tundra's live moss is a plant ([plant_hydraulics](plant_hydraulics.md) §1), but its dead mat, most of its mass and its insulation, is not yet a layer of the ground.
- **The litter's optics are fixed**: CLM5's dead tree material for its albedos, opaque, with no change as it wets or decays, and CLM5's soil emissivity, since no measured emissivity of litter is used.
- **What reads the ground's temperature** (decomposition, a buried cohort's phenology) reads the litter's and the soil's, never the pack's.
- **The litter's decomposition moisture.** The litter pools read the litter's saturation through the soil's water response, whose optimum lies at 0.89 of saturation. A litter layer rarely comes near it, so at the examples' sites the litter's water factor stays near 0.02, and the litter accumulates through a run (`mean_decomp_xi_grnd_py`, [soil_carbon](soil_carbon.md) §8).
- **Held rates.** The litter's and the soil's evaporation are the water network's, held over the march at the step's start humidity; the next step's network restores the response. Burial holds over each slow step's fast loop.

## Parameters

The `[ground_surface_layer]` block, every key optional ([configuration](../configuration.md)): `min_depth` (0.1 mm), the depth from which matter is a layer, and one table per material.

`[ground_surface_layer.water]`:

| Symbol | Key | Default | Meaning | Source |
|---|---|---|---|---|
| | `layer_bottoms` | 0.02, 0.07, 0.18, 0.41 m | the layers' target bottoms below the pack's top, at most `N_WATER_MAX` − 1 (11); the pack holds one layer more, the deepest bounded by none, and `[]` makes it a single layer | CLM5's (CTSM's `dzmax_u` summed; Lawrence et al. 2018, snow layer subdivision) |
| | `split_ratio` | 1.5 | a layer thicker than this times its target splits in place | CLM5's bottom layer splits at `dzmax_l`, 1.5 times its `dzmax_u` |
| | `merge_ratio` | 0.5 | a layer thinner than this times the target above it fuses with a neighbour (the top one below `min_depth`) | CLM5's `dzmin`, half the `dzmax_u` of the layer above |
| | `new_snow_radius_cold` | 54.526 µm | new snow's grain radius at and below `new_snow_radius_temp_cold` | CLM5's `snw_rds_min`, a specific surface area of 60 m² kg⁻¹ (Flanner et al. 2007) |
| | `new_snow_radius_warm` | 204.526 µm | new snow's grain radius at 0 °C and above, the ramp's end | CLM5's `fresh_snw_rds_max` (Lawrence et al. 2018, §2.3.2.3) |
| | `new_snow_radius_temp_cold` | 243.15 K | the ramp's start, −30 °C | CLM5's (CTSM's `FreshSnowRadius`) |
| $`\rho_{min}`$ | `new_snow_density_min` | 50 kg m⁻³ | new snow's density at $`T_{low}`$, eq. (6) | Anderson (1976) |
| $`c_A`$, $`e_A`$ | `new_snow_density_coef`, `new_snow_density_exponent` | 1.7 kg m⁻³ K⁻¹·⁵, 1.5 | its rise with the degrees above $`T_{low}`$, and the rise's power | the same |
| $`T_{low}`$, $`T_{high}`$ | `new_snow_temp_low`, `new_snow_temp_high` | 258.15 K, 275.15 K | −15 °C, from which it rises; +2 °C, above which snow falls at this temperature's density | the same |
| $`a_2`$ | `new_snow_density_cold_curvature` | 0.0333 kg m⁻³ K⁻² | the curvature of the cold branch, a quadratic in the degrees below 0 °C, held from its peak down | van Kampenhout et al. (2017), eq. 3; held as CLM5's code holds it |
| $`\rho_U`$, $`n_U`$ | `new_snow_wind_density`, `new_snow_wind_exponent` | 266.861 kg m⁻³, 8.8 | the wind's packing and its power | van Kampenhout et al. (2017), eq. 4 |
| $`U_s`$ | `new_snow_wind_scale` | 5 m s⁻¹ | the wind's scale | CLM5's `wind_snowcompact_fact` (its parameter file) |
| $`\dot\varepsilon_0`$ | `metamorphism_rate` | 2.777×10⁻⁶ s⁻¹ | destructive metamorphism at 0 °C, eq. (7) | $`c_3`$ of Anderson (1976), as Oleson et al. (2013) give it, eqs. 7.43–7.44 |
| $`a_m`$ | `metamorphism_temp_coef` | 0.04 K⁻¹ | its fall with the degrees below 0 °C | $`c_4`$, the same |
| $`\rho_d`$ | `metamorphism_density_limit` | 175 kg m⁻³ | the density above which it slows | van Kampenhout et al. (2017), eq. 5 |
| $`b_m`$ | `metamorphism_density_decay` | 0.046 m³ kg⁻¹ | how fast it slows above that | Oleson et al. (2013), eq. 7.44 |
| $`f_w`$ | `metamorphism_wet_factor` | 2 | its speed-up in a layer holding liquid | $`c_2`$, the same |
| $`\eta_0`$ | `overburden_viscosity` | 3.048948×10⁷ Pa s | the matrix's viscosity scale, eq. (7) | Vionnet et al. (2012)'s $`\eta_0`$, 7.62237×10⁶ Pa s, times their grain-shape factor $`f_2`$ at its largest, 4, where van Kampenhout et al. (2017, eq. 8) fix it |
| $`c_\eta`$ | `overburden_density_scale` | 250 kg m⁻³ | the density the viscosity scales with | Vionnet et al. (2012); van Kampenhout et al. (2017) take 358 to fit firn cores |
| $`a_\eta`$, $`b_\eta`$ | `overburden_temp_coef`, `overburden_density_coef` | 0.1 K⁻¹, 0.023 m³ kg⁻¹ | the viscosity's rise with the degrees below 0 °C and with density | Vionnet et al. (2012) |
| $`f_1`$ | `overburden_liquid_coef` | 60 | the viscosity's fall with the liquid's share of the layer's volume | the same |
| $`M_0`$ | `drift_mobility_const` | 0.825 | the drift's mobility index for rounded grains (sphericity one), eq. (8) | Vionnet et al. (2012)'s eq. 10 folded: 0.66 × 1.25 |
| $`m_d`$ | `drift_grain_coef` | 198.22 m⁻¹ | its fall per metre of grain diameter | the same: 0.34 × 0.583 mm⁻¹ |
| $`m_\rho`$ | `drift_density_coef` | 2.772×10⁻³ m³ kg⁻¹ | its fall per kg m⁻³ above `new_snow_density_min` | the same: 0.66 × 0.0042 |
| $`a_U`$, $`b_U`$ | `drift_wind_coef`, `drift_wind_decay` | 2.868, 0.085 s m⁻¹ | the drift index's rise with the wind | the same, eq. 11 |
| $`S_{max}`$ | `drift_index_max` | 3.25 | the shield of the layers above, each one's depth times this less its drift index | the same, eq. 12 |
| $`z_d`$ | `drift_decay_depth` | 0.1 m | the drift's fading with depth | the same |
| $`\tau_d`$ | `drift_time_scale` | 172 800 s (48 h) | the density's relaxation time, over the drift's strength | the same |
| $`\rho_{max}`$ | `drift_density_max` | 350 kg m⁻³ | the density drift packs snow to | the same, Table 3 |
| $`c_1, c_2, c_3`$ | `conductivity_coeffs` | 0.024 W m⁻¹ K⁻¹, −1.23×10⁻⁴ W m² kg⁻¹ K⁻¹, 2.5×10⁻⁶ W m⁵ kg⁻² K⁻¹ | the matrix's conductivity law in its density, constant term first, eq. (15) | Calonne et al. (2011), as Brondex et al. (2023) give it (their eq. A3) |
| | `grain_growth_file` | `""` | the dry growth fit's $\tau$, $\kappa$ and $`\dot r_0`$ over its grid, and $`r_0`$, eq. (9); `""` is ED-MORE's `data/snow/snow_grain_growth_fz06.txt` | Flanner & Zender (2006)'s fit, as CLM5's SNICAR reads it |
| | `snow_optics_file` | `""` | ice's imaginary refractive index and the sunlight's spectrum, direct and diffuse, eqs. (12)–(13); `""` is ED-MORE's `data/snow/snow_optics_wb08.txt` | Warren & Brandt (2008); CLM5's SNICAR spectra, mid-latitude winter |
| $C$ | `grain_wet_growth_coef` | 4.22×10⁻¹³ m³ s⁻¹ | wet growth, eq. (10) | Brun (1989)'s 4.22×10⁻¹⁰ mm³ s⁻¹ per percent cubed, as CLM5 takes it |
| $`f_{max}`$ | `grain_wet_liquid_max` | 0.1 | the liquid's share the wet law holds to | its largest in Brun (1989)'s data (9–10 %), where CLM5 holds it |
| $`r_{rf}`$ | `refrozen_radius` | 1 mm | the radius of grains that freeze in a layer | CLM5's `snw_rds_refrz` (its parameter file) |
| $`B/(1-g^G)`$ | `grain_shape_ratio` | 5.714 | the grains' absorption enhancement over one less their geometric asymmetry, eq. (12) | Libois et al. (2014)'s $B$ = 1.6 and $`g^G`$ = 0.72 |
| $`\rho_{firn}`$ | `firn_density` | 550 kg m⁻³ | the density up to which a matrix has snow's optics, eq. (14) | firn's, the end of settling by grains packing (Cuffey & Paterson 2010, p. 21) |
| $`\rho_{co}`$ | `ice_closeoff_density` | 830 kg m⁻³ | the density from which it has solid ice's, its pores closed, linear between | Lundin et al. (2017) |
| $`\alpha_{ice}`$ | `albedo_vis_ice`, `albedo_nir_ice` | 0.60, 0.40 | solid ice's albedo | CLM5's lake ice (Lawrence et al. 2018, eqs. 2.3.61–2.3.62) |
| $`\alpha_{liq}`$ | `albedo_vis_liquid`, `albedo_nir_liquid` | 0.10, 0.10 | standing water's albedo | CLM5's diffuse open lake water (the same, eq. 2.3.60) |
| $`\varepsilon_w`$ | `emissivity` | 0.97 | longwave emissivity | CLM5's snow (the same, §2.4), as ED2's |
| $h$ | `liquid_holding_frac` | 0.10 | a layer's mass share its ice holds as liquid | LEAF-3's 1:9 (Walko et al. 2000), as ED2 percolates |
| $a$, $m$ | `cover_scale_factor`, `cover_density_exponent` | 2.5, 1.0 | the cover's scale over the ground's roughness, and its growth with density, eq. (11) | Niu & Yang (2007), eq. 4, with the exponent they give for CLM (Oleson et al. 2010, eq. 3.50) |
| $`\rho_{ref}`$ | `cover_density_ref` | 100 kg m⁻³ | the density the cover's scale is referenced to, eq. (11) | Niu & Yang (2007)'s fresh snow (their eq. 4) |
| | `pond_capacity` | 5 kg m⁻² | the free water above which it runs off | no verified source: CLM's surface water has no fixed capacity, its runoff threshold set by the slope (Oleson et al. 2013, §7.3.2), and CLM4.5's 10 kg m⁻² is the top soil layer's allowance above saturation before drainage (the same, §7.6), another store |
| | `initial_mass`, `initial_temp` | 0 kg m⁻², 270 K | the pack at a fresh start, new snow at that temperature in calm air | |

`[ground_surface_layer.litter]`. Its hydraulics are a parameter set the config gives: a retention curve, van Genuchten's or Campbell's, and a saturated conductivity, as a soil layer's.

| Key | Default | Meaning | Source |
|---|---|---|---|
| `mass_source` | `metabolic_litter` | where the dry matter comes from: `none` or `metabolic_litter` | |
| `bulk_density` | 45 kg m⁻³ | dry mass per volume | Napoly et al. (2017) |
| `k_dry`, `k_wet` | 0.10, 0.1294 W m⁻¹ K⁻¹ | conductivity dry and saturated, eq. (16) | de Vries (1963)'s 0.1 + 0.03 θ, via Napoly et al. (2017), at θ = 0 and `theta_sat` |
| `retention` | `campbell` | the retention curve's form | Letts et al. (2000)'s surface moss, as CLASS takes it for litter (Wu et al. 2016) |
| `theta_sat`, `theta_res` | 0.98, 0.01 | water at saturation and residual [m³ m⁻³] | Wu et al. (2016) Table 1, surface moss (0–10 cm) |
| `curve_par_a`, `curve_par_n` | −0.0103 m, 2.3 | Campbell's air-entry head and $b$ (van Genuchten's α and $n$ for `van_genuchten`) | the same |
| `ksat` | 1.83×10⁻³ m s⁻¹ | saturated conductivity | the same |
| `area_per_mass` | 10 m² kg⁻¹ | $`A_m`$, the pieces' one-sided area per dry mass, which with the matter makes the litter's area index | fallen broadleaf leaves, a leaf mass per area of 100 g m⁻²: a site sets its own litter's, and `calibrate_fast` can fit it (an optional key of its registry) |
| `clumping` | 1 | $\Omega$, the pieces' clumping index: 1 at random, below 1 clumped | Gregory (1982)'s random cover of residue |
| `albedo_vis`, `albedo_nir` | 0.16, 0.39 | the litter's albedo per band, the pieces opaque | CLM5's dead tree material (Lawrence et al. 2018, Table 2.3.1, after Dorman & Sellers 1989) |
| `emissivity` | 0.96 | the litter's thermal emissivity | CLM5's soil's (Lawrence et al. 2018) |

The checks refuse a non-positive bulk density, conductivity or saturated conductivity, a residual outside $`[0, \theta_s)`$, a saturation outside (0, 1), a non-positive `area_per_mass`, a `clumping` outside (0, 1], curve parameters of the wrong sign (van Genuchten's α > 0 and n > 1; Campbell's air-entry head < 0 and b > 0), an albedo outside [0, 1), an emissivity outside (0, 1], and a `liquid_holding_frac` outside [0, 1). For the pack they refuse:

- `layer_bottoms` of more than 11 entries, not positive and rising, or with a target less than `merge_ratio` times the one above it; a `merge_ratio` not positive, or a `split_ratio` below 1 + `merge_ratio`, which would let a split's remainder merge back;
- a `new_snow_radius_cold` not positive, a `new_snow_radius_warm` below it, or a `new_snow_radius_temp_cold` not below 0 °C;
- a `new_snow_density_min` or `new_snow_density_exponent` not positive, a negative `new_snow_density_coef`, a `new_snow_temp_low` not below 0 °C or a `new_snow_temp_high` not above `new_snow_temp_low`, a `new_snow_density_cold_curvature` not positive, a negative `new_snow_wind_density`, a `new_snow_wind_exponent` or `new_snow_wind_scale` not positive, and a law whose densest new snow is not lighter than solid ice;
- a negative settling or drift coefficient, a scale that is not positive (`metamorphism_wet_factor`, `overburden_viscosity`, `overburden_density_scale`, `drift_decay_depth`, `drift_time_scale`), a `drift_index_max` below the largest drift index, 1 + `drift_mobility_const`, and a negative `metamorphism_density_limit` or `drift_density_max`;
- `conductivity_coeffs` whose conductivity is not positive at every density from 0 to solid ice's;
- a negative `grain_wet_growth_coef`, a `refrozen_radius` or `grain_shape_ratio` not positive, a `grain_wet_liquid_max` outside (0, 1], and a `firn_density` not positive, an `ice_closeoff_density` not above it, or one denser than solid ice;
- a `cover_scale_factor` or `cover_density_ref` not positive, and a negative `pond_capacity` or `initial_mass`, or an `initial_temp` not positive;
- a snow file that cannot be read, a grain growth file whose axes do not rise or whose radius, $\tau$ or $\kappa$ are not positive or rates negative, and an optics file whose wavelengths are not positive and rising, whose values are negative, or that lacks sunlight in either band, direct or diffuse.

A key that names a value the table holds under another key, the `[snow]` block's and `fresh_density`, `conductivity_at_fresh` and the fresh and aged snow albedos, stops a run, naming the key that holds it.

Fixed in the code: $`k_w`$ = 0.57 W m⁻¹ K⁻¹ for still water, $`c_{org}`$ = 1926 J kg⁻¹ K⁻¹ (Farouki 1986), the pack's most layers `N_WATER_MAX` (12), the visible band's edge at 0.7 µm (`VISIBLE_EDGE`), the albedo table's `N_ALBEDO_Z` (161) optical sizes, spaced evenly in log from `ALBEDO_Z_MIN` (10⁻⁴ m^0.5) to `ALBEDO_Z_MAX` (1 m^0.5), and, as numerical limits, the stack solver's iteration limits and tolerance (`STACK_*` in `ed_surface`) and the layering's bound of `SETTLE_ROUNDS_MAX` (4 `N_WATER_MAX`) rounds. A pack layer thinner than `NEGLIGIBLE_SHARE` (10⁻⁹) of `min_depth` is round-off from a sublimating pack and fuses into its neighbour (`layer_negligible`); the share is a numerical choice with no source.

## Code map

| Concept | Routine |
|---|---|
| the `[ground_surface_layer]` block | `ed_ground_surface_params`: `ground_surface_layer_params_t`, `water_material_t`, `porous_material_t`, `snow_tables_t`, `LITTER_LAYER`, `WATER_LAYER`, `N_POROUS`, `N_WATER_MAX`, `N_SURFACE`, `N_SURFACE_LAYER_MAX`, `SURFACE_LAYER_KINDS`, `MASS_FROM_*`, `N_ALBEDO_Z`, `ALBEDO_Z_MIN`, `ALBEDO_Z_MAX`; `ed_config_io`: `load_ground_surface_params`; `ed_config_check`: `check_ground_surface_layer`, `check_water_material`, `new_snow_density_peak`, `quadratic_positive`, `check_porous_material`, `MOVED_KEYS` |
| the snow files: the grain growth fit and the albedo tables | `ed_snow_tables`: `load_snow_tables`, `snow_file_path`, `read_grain_growth`, `read_snow_optics`, `albedo_table_z`, `VISIBLE_EDGE`; the files: `data/snow/`, written by `scripts/prepare_input/snow/make_snow_files.py` |
| the state, its helpers and the moves between stores | `ed_patch_state_vars`: `ground_store_t`, `surface_layer_t`, `ground_surface_state_t`, `surface_layer_of`, `put_surface_layer`, `store_move`, `surface_layer_totals`, `surface_layer_top_temp`, `surface_layer_curve`, `surface_layer_energy_at`, `set_surface_layer_temps`, `set_water_layer_temp`, `set_surface_layer_depth`, `set_litter_layer_from_carbon`, `set_surface_layer_water`, `spill_surface_layer_water`, `water_layer_ice`, `water_layer_count`, `pack_water`, `pack_ice`, `pack_matrix_depth`, `pack_total_depth`, `blend_ground_surface`, `blend_pack`, `pack_depth_shares`, `settle_patch_stores` |
| the layers' laws: phase, depth, matrix, grains, new snow, cover, exposed shares, optics, conduction, the film | `ed_ground_surface_lib`: `exposed_shares`, `porous_layer_cover`, `porous_layer_temp`, `porous_energy_state`, `porous_energy_at_temp`, `film_on_porous_layer`, `porous_layer_depth`, `porous_layer_capacity`, `porous_layer_fill`, `porous_layer_resistance`, `porous_layer_matter`, `shared_matric_head`, `water_layer_free_water`, `surface_layer_total_depth`, `matrix_depth_update`, `grain_radius_mix`, `refrozen_grain_radius`, `new_snow_density`, `new_snow_radius`, `water_layer_bulk_density`, `water_layer_cover`, `water_layer_albedo`, `water_layer_optics_shares`, `snow_matrix_conductivity`, `water_layer_resistance` |
| the pack's snow physics: new snow, settling, grain growth, albedo | `ed_snow_physics`: `fresh_snow_density`, `pack_compact`, `pack_grain_growth`, `dry_growth`, `fit_growth`, `grid_cell`, `snow_albedo`, `table_albedo` |
| the stage, and the radiation after it | `ed_fast_integ_frozen`: `ground_stage`, `intercept_precip`; `ed_water_layer`: `water_layer_stage`, `pack_of`, `put_pack`, `follow_ice`, `pack_settle`, `pack_split`, `pack_fuse_pair`, `target_thickness`, `least_thickness`, `layer_thickness`, `pack_percolate`, `water_layer_exposed`, `water_layer_cover_of`; `ed_fast_integ_radiation`: `canopy_ground_radiation`; `ed_ground_optics`: `ground_exposed_shares`, `ground_optics_mix`, `surface_shortwave`, `snow_albedos` |
| the stack's energy balance and its commit | `ed_surface`: `build_surface_stack`, `surface_stack_exchange`, `ground_surface_exchange`, `surface_stack_balance`, `surface_node_balance`, `stack_residual`, `link_heat`, `advect_through`, `curve_node_root`, `matrix_conductivity`; `ed_water_layer`: `water_layer_commit`, `commit_surface_layer_exchange`; `ed_fast_integ_update`: `update_dynamic_state` |
| saturation vapour pressure, eqs. (19)–(20) | `ed_therm_lib`: `sat_vapor_pressure`, `sat_vapor_pressure_temp_deriv`, `sat_specific_humidity` |
| the layers in the water network | `ed_fast_integ_frozen`: `porous_network_drive`, `ground_inflow`, `porous_nodes`; the network: [soil_plant_water](soil_plant_water.md) |
| evaporation through the dried tops and the shared leg, by column | `ed_fast_integ_water_derivs`: `network_vapour`; `ed_soil_water`: `ground_vapour`, `store_vapour_path`, `evaporation_supply`, `slot_evaporation_setup`, `dry_layer_resistance`, `porous_cover_path` |
| the litter follows its pool; its new matter's water; the start; the state file | `ed_slow_update`: `commit_litter_layer`; `ed_slow_state`: `fill_new_litter_water`; `ed_init`: `seed_porous_layers`, `seed_snow`; `ed_init_restart`: `get_patch_vars`, `surface_kinds_fit`, `read_snow_pack` |
| burial | `ed_allometry_lib`: `crown_exposed_fraction`; `ed_fast_state`: `gather_patch`; `ed_patch_state_vars`: `pack_matrix_depth`; `ed_fast_integ_frozen`: `buried_tissue_store`; `ed_plant_energy`: `commit_tissue_energy`, `tissue_water_heat` |

## References
- Ambaum, M. H. P. (2020), *Q. J. R. Meteorol. Soc.* 146:4252, doi:10.1002/qj.3899 — saturation vapour pressure over water and ice.
- Anderson, E. A. (1976), *A Point Energy and Mass Balance Model of a Snow Cover*, NOAA Technical Report NWS 19, National Weather Service — new snow's density in the air temperature and the snow's destructive metamorphism.
- Brondex, J., et al. (2023), *Geosci. Model Dev.* 16:7075, doi:10.5194/gmd-16-7075-2023 — gives Calonne et al. (2011)'s regression and its fitted range (eq. A3).
- Brun, E. (1989), *Ann. Glaciol.* 13:22–26, doi:10.3189/S0260305500007576 — the growth of wet snow's grains with its liquid content.
- Calonne, N., Flin, F., Morin, S., Lesaffre, B., Rolland du Roscoat, S., and Geindreau, C. (2011), *Geophys. Res. Lett.* 38:L23501, doi:10.1029/2011GL049234 — snow's effective thermal conductivity against its density.
- Cuffey, K. M. & Paterson, W. S. B. (2010), *The Physics of Glaciers*, 4th ed., Butterworth-Heinemann — firn's density, the end of settling by grains packing (p. 21).
- de Vries, D. A. (1963), in *Physics of Plant Environment*, North-Holland — thermal properties of soils.
- Dorman, J. L. & Sellers, P. J. (1989), *J. Appl. Meteorol.* 28:833–855 — the optics of dead plant material in SiB, as CLM5 takes them.
- Farouki, O. T. (1986), *Thermal Properties of Soils*, Trans Tech — the heat capacity of organic matter.
- Flanner, M. G. & Zender, C. S. (2006), *J. Geophys. Res.* 111:D12208, doi:10.1029/2005JD006834 — the growth of dry snow's grains with temperature, temperature gradient and density, and its fit.
- Flanner, M. G., Zender, C. S., Randerson, J. T. & Rasch, P. J. (2007), *J. Geophys. Res.* 112:D11202, doi:10.1029/2006JD008003 — new snow's specific surface area, CLM5's smallest grain radius.
- Gregory, J. M. (1982), *Trans. ASAE* 25:1333–1337 — the cover of crop residue by its mass, $`1 - e^{-A_m M}`$.
- Guyomarc'h, G. & Mérindol, L. (1998), *Ann. Glaciol.* 26:138–143, doi:10.3189/1998AoG26-1-138-143 — the drift of snow by the wind, from its grains and density.
- Kokhanovsky, A. A. & Zege, E. P. (2004), *Appl. Opt.* 43(7):1589, doi:10.1364/AO.43.001589 — snow's albedo by asymptotic radiative transfer.
- Kosugi, K., Mori, K. & Yasuda, H. (2001), *J. Hydrol.* 246:96–108, doi:10.1016/S0022-1694(01)00366-3 — the hydraulic properties of a forest floor.
- Lawrence, D. et al. (2018), *Technical Description of version 5.0 of the Community Land Model (CLM)*, NCAR — the snow's layering, new snow's density (eq. 2.8.9) and grains (§2.3.2.3), the grains' growth (eq. 2.3.73), lake ice, open-water, snow and dead-material optics, and the soil's emissivity.
- Letts, M. G. et al. (2000), *Atmosphere-Ocean* 38:141 — the hydraulic parameters of organic soils.
- Libois, Q., Picard, G., France, J. L., Arnaud, L., Dumont, M., Carmagnola, C. M. & King, M. D. (2013), *The Cryosphere* 7:1803–1818, doi:10.5194/tc-7-1803-2013 — snow's albedo from its grains' size and shape (eq. 15).
- Libois, Q., Picard, G., Dumont, M., Arnaud, L., Sergent, C., Pougatch, E., Sudul, M. & Vial, D. (2014), *J. Glaciol.* 60(222):714–724, doi:10.3189/2014JoG14J015 — the absorption enhancement and geometric asymmetry of snow's grains, measured.
- Lundin, J. M. D. et al. (2017), *J. Glaciol.* 63(239):401–422, doi:10.1017/jog.2016.114 — firn models compared, and the density at which firn's pores close.
- Matthews, S. (2014), *Int. J. Wildland Fire* 23:78–92, doi:10.1071/WF13005 — a review of the water dynamics of litter and fuels.
- Murphy, D. M. & Koop, T. (2005), *Q. J. R. Meteorol. Soc.* 131:1539 — vapour pressure over ice.
- Napoly, A. et al. (2017), *Geosci. Model Dev.* 10:1621–1644 — the ISBA-MEB forest-floor litter layer.
- Niu, G.-Y. & Yang, Z.-L. (2007), *J. Geophys. Res.* 112:D21101, doi:10.1029/2007JD008674 — snow-cover fraction (eq. 4).
- Oleson, K. W. et al. (2010), *Technical Description of version 4.0 of the Community Land Model (CLM)*, NCAR/TN-478+STR, doi:10.5065/D6FB50WZ — the snow-cover fraction's density exponent for CLM (eq. 3.50).
- Oleson, K. W. et al. (2013), *Technical Description of version 4.5 of the Community Land Model (CLM)*, NCAR/TN-503+STR, doi:10.5065/D6RR1W7M — the snow's destructive metamorphism (eqs. 7.43–7.44); surface water (§7.3.2) and soil ponding (§7.6).
- Swenson, S. C. & Lawrence, D. M. (2014), *J. Geophys. Res. Atmos.* 119:10299 — the dry surface layer's resistance to evaporation.
- van Kampenhout, L., Lenaerts, J. T. M., Lipscomb, W. H., Sacks, W. J., Lawrence, D. M., Slater, A. G. & van den Broeke, M. R. (2017), *J. Adv. Model. Earth Syst.* 9(7):2583–2600, doi:10.1002/2017MS000988 — CLM5's new snow density in the cold and the wind, and its settling.
- Vionnet, V., Brun, E., Morin, S., Boone, A., Faroux, S., Le Moigne, P., Martin, E. & Willemet, J.-M. (2012), *Geosci. Model Dev.* 5:773–791, doi:10.5194/gmd-5-773-2012 — Crocus: snow's settling under its weight (eqs. 5–9) and wind drift (eqs. 10–12, Table 3).
- Walko, R. L. et al. (2000), *J. Appl. Meteorol.* 39(6):931–944, doi:10.1175/1520-0450(2000)039<0931:CABHMF>2.0.CO;2 — LEAF-3, its snow's liquid holding.
- Warren, S. G. & Brandt, R. E. (2008), *J. Geophys. Res.* 113:D14220, doi:10.1029/2007JD009744 — the optical constants of ice, its imaginary refractive index.
- Wu, Y., Verseghy, D. L. & Melton, J. R. (2016), *Geosci. Model Dev.* 9:2639 — CLASS's organic soil parameters, Table 1.
