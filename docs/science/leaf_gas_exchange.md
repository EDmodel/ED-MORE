# Leaf gas exchange

How ED-MORE computes the CO₂ uptake and water loss of a leaf: the photosynthetic demand for CO₂, the
stomatal conductance that supplies it, the effect of drought on both, and the solver that makes them
consistent. The code is
[`src/fast_dynamics/processes/ed_leaf_gas_exchange.f90`](../../src/fast_dynamics/processes/ed_leaf_gas_exchange.f90);
the public entry points are `solve_leaf_gas_exchange` and `leaf_gas_exchange_batch`. Each PFT's
(plant functional type's) parameters are flattened from the configuration once, at load, into the
leaf table of the PFT table (`ed_pft_derive`).

The kernel takes one leaf's environment as given (incident PAR, leaf temperature, vapour pressure
deficit, CO₂, pressure, the air's vapour pressure, water potentials, boundary-layer conductance) and
does no radiation, energy balance or hydraulics itself. The radiation page gives how the cohort's PAR
is formed ([canopy_radiation_transfer](canopy_radiation_transfer.md), "PAR passed to photosynthesis");
the cohort code divides it by the leaf area index (`cohort_leaf_par`). The solve's conductances are
molar; the fast loop converts between them and the velocities the leaf energy balance takes at the
canopy air's molar density, $`P/(R\,T_{cas})`$ ([vegetation_energy_dynamics](vegetation_energy_dynamics.md),
eq. (2)).

Symbols: $A$ = net CO₂ assimilation, $A_g$ = gross assimilation, $R_d$ = leaf (dark) respiration
($A = A_g - R_d$); $C_a, C_s, C_i$ = CO₂ mole fraction of dry air (µmol mol⁻¹) in the ambient air,
at the leaf surface and in the intercellular space; $g_s$ = stomatal conductance **to water vapour**;
$g_b$ = leaf boundary-layer conductance to water vapour; $D$ = leaf-to-air vapour deficit,
$e_{sat}(T_L) - e_a$; $D_s$ = the deficit at the leaf surface, $e_{sat}(T_L) - e_s$ (eq. (5a)); $\psi$ =
water potential. Two fixed diffusion constants appear throughout: the H₂O:CO₂ diffusivity ratios $1.6$
through the stomata (`gsw_2_gsc`) and $1.4$ through the boundary layer (`gbw_2_gbc`).

---

## 1. The coupled A–Cᵢ–gₛ system

Assimilation is fixed by the intersection of two curves in $C_i$:

- **Biochemical demand** — the Farquhar–von-Caemmerer–Berry (C3) or Collatz (C4) rate $A(C_i)$
  (§2), which *rises* with $C_i$.
- **Diffusive supply** — CO₂ drawn down through the stomata:

```math
A = \frac{g_s}{1.6}\,(C_s - C_i), \qquad C_s = C_a - 1.4\,\frac{A}{g_b} \qquad(1)
```

  (the $C_s$ term applies only when the boundary layer is resolved, `use_boundary_layer`;
  otherwise $C_s = C_a$). This *falls* with $C_i$.

The stomatal models set $g_s$ as a function of $A$, $C_s$ and the vapour deficit at the leaf surface
$D_s$ (eq. (5a)), so the whole system reduces to **one nonlinear equation in $C_i$**, solved on a
bracket by the Illinois method (§5).

---

## 2. Photosynthetic demand $A(C_i)$

**C3 (Farquhar et al. 1980).** Three potential rates, co-limited:

```math
A_c = V_{cmax}\frac{C_i-\Gamma^*}{C_i + K_c\left(1 + O/K_o\right)},\quad
A_j = J\frac{C_i-\Gamma^*}{4C_i + 8\Gamma^*},\quad
A_p = 3\,\mathrm{TPU} \qquad(2)
```

where $A_c$ is Rubisco-limited, $A_j$ RuBP-regeneration (light) limited and $A_p$
triose-phosphate-limited; $`\Gamma^*`$ is the CO₂ compensation point without respiration, and $K_c, K_o$
are the Rubisco Michaelis constants for CO₂ and O₂ ($O$ is the O₂ concentration). The
electron-transport rate $J$ is the smaller root of the non-rectangular hyperbola
$`\theta_J J^2 - (I_2 + J_{max})J + I_2 J_{max}=0`$, with
$`I_2 = \tfrac12\,\phi_{\text{PSII}}\,\alpha_{\text{leaf}}\,\mathrm{PAR}`$ (`electron_transport_j`). The 4 and 8 of $A_j$ are Farquhar et al. (1980)'s; no source was found for the 3 of $A_p$ or the ½ of $I_2$. They are named constants of the kernel (`E_CARBOXYLATION`, `E_OXYGENATION`, `TPU_CO2`, `PSII_LIGHT_SHARE`), not keys. The shipped
$`\phi_{\text{PSII}}`$ = 0.74 gives $J$ an initial slope of 0.37 electrons per absorbed photon. At four
electrons per CO₂ (the $4C_i + 8\Gamma^*$ in $A_j$) that is 0.093 CO₂ per absorbed photon, the measured
maximum quantum yield of C3 leaves (Long et al. 1993). The maximum PSII efficiency Fv/Fm (0.85) in
its place would give the O₂-evolution yield, 0.106 (Björkman & Demmig 1987).

**The CO₂ and the O₂ are mole fractions of dry air.** The canopy air carries its CO₂ per mole of
dry air ([canopy_air_space_biophysics](canopy_air_space_biophysics.md)), as CO₂ records report it,
and `o2_mol_frac` (0.209) is O₂'s share of dry air. A gas's partial pressure is its dry mole fraction
times the dry air's pressure $`P - e`$, with $e$ the air's vapour pressure (`dry_air_pressure` in
`ed_therm_lib`).

**$`\Gamma^*`$ is proportional to the oxygen partial pressure**, because it is set by Rubisco's
specificity for CO₂ over O₂: $`\Gamma^* = \tfrac{1}{2} O / S_{c/o}`$. The O₂ partial pressure is
the O₂ mole fraction times the dry air's pressure, as the CO₂ one is, so $`\Gamma^*`$ as a mole
fraction depends on the O₂ mole fraction and **not on pressure**. ED-MORE computes it as a mole
fraction from the O₂ mole fraction and the pressure its reference value is stated at. $`K_c`$ and
$`K_o`$, the Michaelis constants of dissolved CO₂ and O₂, are partial pressures, and are divided by
the dry air's pressure:

```math
\Gamma^*(T, O) = \frac{\Gamma^*_{25}}{P_\mathrm{ref}}\,f_{\mathrm{Arr}}(T)\;\frac{O}{O_\mathrm{ref}},
\qquad K_{c,o}(T) = \frac{K_{c,o,25}\,f_{\mathrm{Arr}}(T)}{P - e},
\qquad O_\mathrm{ref} = 0.209,\quad P_\mathrm{ref} = 100\ \mathrm{kPa} \qquad(3)
```

The shipped `gstar25` = 4.275 Pa is Bernacchi et al. (2001)'s 42.75 µmol mol⁻¹ at 20.9 % O₂, written
as a partial pressure at 100 kPa, so $`\Gamma^*`$ at 25 °C is 42.75 µmol mol⁻¹ at any elevation.
$`O/K_o`$ is the ratio of the two partial pressures, and $`C_i + K_c(1 + O/K_o)`$ adds a CO₂ mole
fraction to a Michaelis constant on the same basis (`rubisco_kinetics` in `ed_leaf_gas_exchange`;
`edmore.plant.leaf.rubisco_kinetics` in Python). Dividing `gstar25` by the local pressure instead
would raise $`\Gamma^*`$ with elevation and cut gross photosynthesis in dim light, where
photorespiration sets the quantum yield. Dividing $`K_c`$ and $`K_o`$ by the total pressure $P$
would state them per mole of moist air while the CO₂ is per mole of dry air: in humid lowland air
($`e/P \approx 3\,\%`$) they would be 3 % low, and the Rubisco-limited rate at $`C_i`$ = 280 µmol mol⁻¹
1.3 % high at 25 °C and 1.5 % at 30 °C. The light- and TPU-limited rates do not involve them.

The O₂ factor makes `[leaf_physiology].o2_mol_frac` reach both places oxygen enters the C3 demand,
the Michaelis term $`K_c(1 + O/K_o)`$ and the compensation point. It equals 1 in any default run. It
matters for palaeo-atmosphere work (Carboniferous and Permian O₂ is reconstructed near 30–35 %) and for
the low-O₂ sensitivity experiment, the standard way to isolate photorespiration.

**C4 (Collatz et al. 1992):** $A_c = V_{cmax}$; $A_j = \phi_{C4}\,\alpha_{\text{leaf}}\,\mathrm{PAR}$ is a
light-limited slope with the quantum yield $\phi_{C4}$ (`quantum_yield_c4`); and $A_p = k_p C_i$ is the
PEP-carboxylase CO₂ limitation. $`\Gamma^* \approx 0`$ because the CO₂-concentrating mechanism suppresses
photorespiration. `kp25` is a slope on the CO₂ partial pressure stated at standard pressure, so the
code scales $`k_p`$ by the dry air's pressure, $`(P - e)/p_{std}`$, and $`k_p C_i`$ follows the CO₂
partial pressure at any altitude and humidity.

The three rates are combined into $A_g$ either as a sharp $\min(A_c,A_j,A_p)$
(`[leaf_physiology].colimitation = "min"`) or as two nested smoothing quadratics
(`"quadratic"`, the same `quadratic_smaller_root` used for $J$). Then $A = A_g - R_d$.

**Temperature.** $`K_c`$, $`K_o`$ and $`\Gamma^*`$ scale from 25 °C by the plain Arrhenius form
$`f_{\mathrm{Arr}}`$ of eq. (3), with the activation energies of Bernacchi et al. (2001).
$`V_{cmax}`$, $`J_{max}`$, TPU, $`R_d`$ and the C4 $`k_p`$ take the form that
`[leaf_physiology].temp_response_form` selects, plain or peaked (`ed_therm_lib`;
[plant_respiration](plant_respiration.md) eq. (5)). TPU and $`k_p`$ have no temperature parameters of
their own: both take $`V_{cmax}`$'s, and with them its high-temperature deactivation under the peaked
form.

**The low-temperature limit.** Neither form shuts a leaf down in the cold: at 0 °C the peaked form still
keeps about a tenth of $`V_{cmax,25}`$, and evergreen conifers photosynthesize through the winter where
flux towers measure none. Every PFT's capacities are therefore divided by ED2's low-temperature term
(Moorcroft et al. 2001; ED2's `Vm_low_temp`):

```math
V_{cmax},\ J_{max},\ \mathrm{TPU} \;\leftarrow\; \frac{V_{cmax},\ J_{max},\ \mathrm{TPU}}{1 + \exp\!\left[s_{\mathrm{low}}\left(T_{\mathrm{low}} - T_\ell\right)\right]}
\qquad(3b)
```

with $`T_{\mathrm{low}}`$ = `capacity_low_temp` and $`s_{\mathrm{low}}`$ = `capacity_low_temp_slope`
(optional PFT keys; by default ED2's temperate and conifer values, 4.71 °C and 0.4 K⁻¹; ED2 gives its
tropical PFTs 10 °C). The term is a half at $`T_{\mathrm{low}}`$, 0.13 at 0 °C and 0.02 at −5 °C, and
above 0.99 from 17 °C. It acts on the leaf's own temperature, hour by hour, and on every PFT alike.
$`R_d`$ keeps its own response (ED2 limits it too by default). At Harvard Forest it takes the conifers'
GPP in sunny January hours from about 2 µmol m⁻² s⁻¹ toward the tower's near zero, and leaves the summer
unchanged ([example 04's Harvard site](../../examples/example04_column_biophysics/sites/harvard/README.md)).

### The co-limitation curvatures are not $`\theta_J`$

When two limiting rates are combined smoothly, a curvature says how sharply the leaf switches from one
to the other. Each pathway has its own pair of these co-limitation curvatures, and neither is
`theta_j`:

| | first transition | second transition |
|---|---|---|
| C3 | `theta_cj_c3` — $A_c$ vs $A_j$ | `theta_ip_c3` — $\min(A_c,A_j)$ vs $A_p$ |
| C4 | `theta_cj_c4` — $A_c$ vs $A_j$ | `theta_ic_c4` — $\min(A_c,A_j)$ vs $A_p$ |

They share units and a functional form, and nothing else. `theta_j` is the curvature of the
electron-transport hyperbola and describes the light saturation of $J$. Implementations generally put the
co-limitation curvature much closer to 1 (CLM and FATES use about 0.98 for the C3 $A_c/A_j$ transition)
than the 0.7–0.9 that fits the $J$ hyperbola.

Using a $J$ curvature for the co-limitation would cost assimilation exactly where the model spends most
of its time, because $A_c$ and $A_j$ sit close together at ambient CO₂. The table gives the loss against
the sharp $\min(A_c,A_j,A_p)$ at 25 °C, 101.325 kPa and $C_i = 280$ µmol mol⁻¹, with the ratios of the
first shipped PFT ($`J_{max} = 1.8\,V_{cmax}`$, $`\mathrm{TPU} = 0.167\,V_{cmax}`$,
$`R_d = 0.015\,V_{cmax}`$); the net-rate column spans PAR 1500–2000 µmol m⁻² s⁻¹ and
$V_{cmax,25}$ from 60 to 150, with $J$ from the hyperbola:

| `theta_cj_c3` / `theta_ip_c3` | gross $A$, saturating light ($J = J_{max}$) | net $A$, PAR 1500–2000 µmol m⁻² s⁻¹ |
|---|---|---|
| 0.85 / 0.85 (a $J$ curvature on both transitions) | about −27 % | −31 to −34 % |
| 0.85 / 0.95 (on $A_c$/$A_j$ only) | about −24 % | −27 to −31 % |
| 0.98 / 0.95 (shipped) | about −10 % | −12 to −15 % |

At saturating light the shortfall is the same at every $V_{cmax,25}$, because all three rates scale
with $V_{cmax}$. The net rate loses more than the gross because $R_d$ does not shrink with it. The loss
is a systematic offset and not a regime effect, so no measured $V_{cmax}$ would reproduce a measured
assimilation rate if a $J$ curvature were used here. The shipped $V_{cmax,25}$ presets sit mid-range for
their PFT descriptions and are not tuned to offset a smoothing loss.

Kernels: `rubisco_kinetics`, `assimilation_demand_c3`, `assimilation_demand_c4`, `electron_transport_j`,
`combine_limits`.

---

### Thermal acclimation (opt-in)

Photosynthetic capacity adapts to the temperature a stand has grown in. With
`[leaf_physiology].thermal_acclimation = true` (default `false`), the peaked form's entropy term and
the capacity ratio follow the growth temperature $T_g$ (Kattge & Knorr 2007):

```math
\Delta S_{V} = 668.39 - 1.07\,T_g, \qquad
\Delta S_{J} = 659.70 - 0.75\,T_g, \qquad
\frac{J_{max,25}}{V_{cmax,25}} = 2.59 - 0.035\,T_g \qquad(4)
```

with $T_g$ in °C. The coefficients are `acclim_ds_vcmax_a`, `acclim_ds_vcmax_b`, `acclim_ds_jmax_a`,
`acclim_ds_jmax_b`, `acclim_jv_a` and `acclim_jv_b`, at the values shown; the capacity ratio is
floored at 0.1 far outside the fitted range. $`\Delta S`$ sets where the response peaks, so a
warm-grown stand runs a higher optimum: the $V_{cmax}$ optimum is 28.2 °C for $T_g$ = 10 °C and 38.2 °C
for $T_g$ = 30 °C.

Three choices here are deliberate:

- **The ratio acclimates too.** Shifting $`\Delta S`$ alone would change the shape of each response
  but pin the two branches in a fixed proportion, which is not what the study measured: a warm-grown
  plant invests relatively less in electron transport.
- **$T_g$ is the growth temperature, not the leaf temperature.** The fit is calibrated against the
  mean air temperature of the preceding weeks, so ED-MORE tracks an exponential running mean of the
  daily-mean air temperature (window `acclim_window_days`, default 30 d) and feeds that. An
  instantaneous leaf temperature would use the relation far outside what it was fitted to.
- **It is one value per site, not per cohort**, for the same reason: each site keeps a running mean of
  its own air temperature, after its terrain correction ([forcing](forcing.md) §8), and its own leaf
  table. Per-cohort acclimation would need a relation calibrated on leaf temperature.

The running mean is prognostic and slow, so it is written to the state file; rebuilding a month of
memory after every restart would make the acclimated optimum jump. A mean not yet seeded takes the
first day's value outright, so the optimum starts from the site's own climate. It is applied by
refreshing the per-PFT leaf table after the step's fast loop, once the loop has completed a calendar
day (the mean air temperature of the days it completed, weighted by their number), from the reference
coefficients in the configuration, which are never overwritten, so the refresh is idempotent
(`acclimate_site_leaf_tables` in `ed_slow_state`, `acclimate_leaf_photo_table` in `ed_plant_traits`).
The table is derived from the mean, so a state file holds the mean and the reader rebuilds the table
(`rebuild_site_leaf_tables`): a restarted run's first window reads the table the continuous run's
does. Acclimation runs with `[run].slow_on = false`: its input, the fast loop's air temperature, and
its consumer, the leaf, are both in the fast tier. `thermal_acclimation`
requires the peaked form: with the Arrhenius form there is no $`\Delta S`$ to shift, and the loader
refuses the combination.

## 3. Stomatal-conductance models

The model is selected by `[leaf_physiology].stomatal_model` (`"leuning"`, `"medlyn"` or `"katul"`;
`SM_LEUNING`, `SM_MEDLYN`, `SM_KATUL` in the code). The first two give an **explicit** $g_s$ law;
Katul defines $g_s$ **implicitly** through an optimization.

**The humidity the laws read.** A stomatal law is a statement about the conditions at the leaf surface,
where the guard cells sit: its $C_s$ is the surface CO₂ (eq. (1)) and its deficit is the surface
deficit $D_s$. With the leaf boundary layer resolved (`use_boundary_layer`), the water leaving the
stomata crosses the boundary layer in series, $g_s\,(e_i - e_s) = g_b\,(e_s - e_a)$, so the leaf-to-air
deficit $D = e_i - e_a$ is shared between the two conductances and the stomata see

```math
D_s = D\,\frac{g_b}{g_s + g_b} \qquad(5a)
```

($e_i = e_{sat}(T_L)$, §4.4). $D_s < D$ whenever the leaf transpires, and $D_s \to D$ as $g_b \to \infty$,
which is also the whole of the case without a boundary layer. Every law below takes $D_s$ in place of
$D$. For the explicit laws $g_s$ then appears on both sides, and the solve finds it for each trial
$C_i$ (§5); for Katul's law $g_s = 1.6\,A/(C_s - C_i)$ is already known at each trial $C_i$. The
water the leaf loses, $E = g_s D_s / P = g_s g_b D/\bigl((g_s + g_b)P\bigr)$, is the same flux whichever side it is
counted at.

### 3.1 Leuning (1995)

```math
g_s = g_0 + \frac{g_1\,A}{(C_s - \Gamma^*)\,(1 + D/D_0)} \qquad(5)
```

A semi-empirical law: conductance tracks assimilation, discounted by the CO₂ drawdown
$`(C_s-\Gamma^*)`$ and by a hyperbolic humidity response $(1 + D/D_0)$. Parameters: `stomatal_g0`
($g_0$), `stomatal_g1` ($g_1$), `stomatal_d0` ($D_0$, in Pa). Code: `stomata_gs_leuning`.

### 3.2 Medlyn et al. (2011) — unified stomatal optimization (USO)

```math
g_s = g_0 + 1.6\left(1 + \frac{g_1}{\sqrt{D}}\right)\frac{A}{C_s}, \qquad D \text{ in kPa} \qquad(6)
```

with $D$ floored at `[leaf_physiology].vpd_min` (0.05 kPa), since $g_1/\sqrt{D}$ is undefined at 0.
It comes from the same $\max(A-\lambda E)$ optimization as Katul's model, solved analytically under a
linearized $A(C_i)$, which gives a closed form. Here $g_1 \propto \lambda^{-1/2}$, a relation the
water-stress limbs use (§4). Parameters: `stomatal_g0`, `stomatal_g1`. Code: `stomata_gs_medlyn`.

### 3.3 Katul et al. (2010) — marginal-WUE optimality

Stomata are assumed to **maximize carbon gain net of a water cost**:

```math
\max_{g_s}\bigl(A - \lambda E\bigr) \qquad(7)
```

where $E = g_s D_s$ is the stomatal water loss at the leaf-surface deficit (eq. (5a); $D_s = D$ without
a boundary layer) and $\lambda$ is the **marginal water-use efficiency**, the
"price" of water (µmol CO₂ per mol H₂O, the unit `katul_lambda25` is given in). The optimum satisfies
$\partial A/\partial E = \lambda$.
Writing both fluxes in $C_i$-space (with $A = \tfrac{g_s}{1.6}(C_s - C_i)$, so
$`g_s = 1.6\,A/(C_s-C_i)`$ and $`E = 1.6\,D_s\,A/(C_s-C_i)`$) and setting
$`dA/dC_i = \lambda\,dE/dC_i`$ rearranges to the residual root-found on $C_i$:

```math
A'\,(C_s - C_i)^2 \;=\; 1.6\,D_s\,\lambda\,\bigl(A'(C_s - C_i) + A\bigr), \qquad A' \equiv \frac{dA}{dC_i} \qquad(8)
```

$A'$ is taken by central difference, because the co-limited $A(C_i)$ has no clean analytic slope. Unlike
the explicit models, $g_s$ is recovered after solving, as $`g_s = 1.6\,A/(C_s-C_i)`$; if that would
fall below the cuticular floor $g_0$, the solver solves again with $g_s$ pinned at $g_0$ (§5).
Parameters: `katul_lambda25` ($\lambda_{25}$) and the water-stress terms below. Code:
`residual_optimality`, `katul_lambda`.

### 3.4 A leaf without stomata: a moss

A moss has no stomata (`[pft].growth_form = "moss"`, [plant_carbon_allocation](plant_carbon_allocation.md) §2). Its leaf exchanges through the floor $g_0$ alone, whatever `stomatal_model`: the solve pins $g_s = g_0$ from the start, the pass §5 takes when Katul's optimum falls below the floor. Setting $g_1 = 0$ would not do it, since Medlyn's eq. (6) keeps its $1.6\,A/C_s$ term at $g_1 = 0$. For a moss, $g_0$ is its whole conductance, the thin leaves' and cell walls', far above a vascular leaf's cuticular floor; it is a trait to fit.

**It dries to the air's humidity.** With no stomata to close, a drying moss keeps losing water through $g_0$, and a moss dries far below a vascular leaf's closing potential. Its cells' water is then held so tightly that the air at its evaporating sites is no longer saturated: in equilibrium with water at potential $\psi_L$, it holds the humidity

```math
h_L=\exp\!\left(\frac{g\,\psi_L}{R_v\,T_L}\right) \qquad(8a)
```

of saturation (Kelvin's law; the soil's pores hold Philip's humidity by the same law, [soil_biophysics](soil_biophysics.md)), with $\psi_L$ as a head in metres. A moss's leaf transpires $\rho\,g_s\,(h_L\,q_{sat}(T_L)-q_{cas})$, so it stops drying at the potential where $h_L$ equals the air's relative humidity, tens of MPa below zero, and takes vapour up from air more humid than that, as dry mosses do. $h_L$ is read once per step at the step's start, as the stomatal control reads $\psi_L$. Every leaf holds it, a vascular leaf's too (§4.4): at its potentials, a few MPa, $h_L$ is within a few percent of 1. Code: `kelvin_humidity` in `ed_therm_lib`, `plant_energy_env_t%leaf_humidity`, set in `tissue_coefficients` and used in `canopy_tissue_energy`'s dry latent pathway.

**A water film.** Water on a moss's shoots covers its cells, and CO₂ diffuses through liquid water about ten thousand times more slowly than through air, so a moss wetter than its optimum takes up less CO₂ while its conductance to water vapour holds (Williams & Flanagan 1996). The solve leaves the film out: at equilibrium the film holds the air's CO₂ (Henry's law), so it acts only as a further conductance in series with $g_0$, and a moss is wet mostly in rain and cloud, when light, not CO₂, limits it. Code: the solve's `gs_rule`, from `leaf_photo_pft_t%stomata`.

### 3.5 Dew on the dry leaf

A leaf's surface cannot hold more vapour than saturation at its own temperature. The stomata and the boundary layer in series carry the flux $`F = \rho\,g_{tr}\,(h_L\,q_{sat}(T_L)-q_{cas})`$ out of the leaf, with $`g_{tr}=g_b g_s/(g_b+g_s)`$ (`leaf_transp_coeff`), and put the surface at $`q_s = q_{cas}+F/(\rho g_b)`$. A cold leaf in humid air has $`q_{cas} > q_{sat}(T_L)`$, so $`F<0`$ (vapour in), and where the series would put $`q_s`$ above $`q_{sat}(T_L)`$ the surface is instead saturated. The rule, for the dry share $`1-f_{wet}`$ of the leaf (the wetted share already evaporates and condenses at saturation through its own pathway, [vegetation_energy_dynamics](vegetation_energy_dynamics.md)):

```math
F_b=\rho\,g_b\,(q_{sat}(T_L)-q_{cas}),\qquad F_s=\rho\,g_s\,q_{sat}(T_L)\,(h_L-1)\qquad(8b)
```

The boundary layer carries $`F_b`$ out (negative: dew, the vapour the air gives up), the stomata carry $`F_s`$ from the saturated surface to the evaporating sites, and the rest of the dew, $`F_b-F_s`$, is liquid water on the leaf's surface (it joins the surface water, and with it wets the leaf from the next step on). The rule belongs to the surface-water store: with `[fast].canopy_water_on` off there is no store and no dew branch. $`F_s`$ is an uptake while $`\psi_L<0`$ ($`h_L<1`$), zero at $`\psi_L=0`$ and an outflow above it, so the symplast fills toward $`\psi_L=0`$ and no further, with no limiter and no parameter. The dry share is on this branch where

```math
F > F_b ,\quad\text{i.e. where } \rho\,g_{tr}\,(h_L\,q_{sat}-q_{cas}) > \rho\,g_b\,(q_{sat}-q_{cas}) \qquad(8c)
```

and on the series otherwise. At the edge, $`F=F_b`$ is the condition that the surface just reaches saturation, $`g_b(q_{cas}-q_{sat}) = g_s(1-h_L)\,q_{sat}`$; there $`F_s=F_b=F`$ (the series' flux and the saturated branch's agree, since $`q_{cas}-h_L q_{sat} = (q_{cas}-q_{sat})+(1-h_L)q_{sat}`$ splits the deficit between the two conductances), and the surface's share of the dew, $`F_b-F_s`$, is zero, so the flux and the stomata's share of it are continuous across the edge. A corner in the flux would reach the canopy-air Newton solve, which differentiates the leaf's balance by differences, so the edge is rounded: with $`e(u)`$ the cubic rounding of $`\max(u,0)`$ over a width $`w`$ (as for the water network's one-way flows, [soil_plant_water](soil_plant_water.md) eq. (1)) and $`u=F-F_b`$, the flux into the air is $`F-e`$, the stomata's share $`F-e'\,(F-F_s)`$ and the surface's the difference. At $`u\le 0`$ the leaf is the series exactly and at $`u\ge w`$ the saturated surface exactly. The width is $`10^{-2}\,\rho g_b q_{sat}`$, the flux the boundary layer carries for a humidity step of one hundredth of saturation, some 0.2 K of dew-point depression, so the rounding changes the flux, within the band alone, by under $`w/4`$.

The leaf pays the vapour's enthalpy for the stomata's share and the surface water's ($`h_{vap}-u_{surf}`$) for the rest, as the wetted share does, with the surface water's energy credited at the step's commit: the tissue, the surface water and the canopy air close. The curve's tangent at the canopy-air temperature is retaken at the step's mean temperature until the two agree, the iteration a held pathway uses ([vegetation_energy_dynamics](vegetation_energy_dynamics.md)); where the series holds, the curve is the stomatal line and the balance is linear, as without dew. With the network's transpiration held ([soil_plant_water](soil_plant_water.md) §4), $`F_s`$ is the network's flux and the surface gets $`F_b`$ less that.

The stomatal laws read the saturated deficit $`e_{sat}(T_L)-e_a`$ (§4.4), which is negative under dew and reaches them as zero (`air_vpd`); Leuning's law takes it at zero and Medlyn's and Katul's at the floor `vpd_min` (counted in `mean_work_leaf_vpd_floor_py`), so a leaf under dew has its law's conductance at that floor deficit, at night $`g_0`$ (no assimilation to scale it). The stomata's conductance sets only $`F_s`$, an uptake of the order of a percent of the leaf's water per hour at $`\psi_L=-0.5`$ MPa, relaxing toward $`\psi_L=0`$ over hours. Wood has no stomata and its only surface pathway is the wetted share's, which already condenses at saturation, so the rule has no wood counterpart. The leaf's dew is reported as `mean_leaf_dew_py` (the wetted share's and the dry share's together) and the stomata's uptake as `mean_stomatal_uptake_py`. Code: `dew_pathway_t`, built in `canopy_tissue_energy` from the leaf's boundary-layer and stomatal conductances (`g_bl_leaf`, `g_st_leaf`).

---

## 4. Water stress — a fast and a slow control

Drought reduces carbon gain in two ways, and ED-MORE treats them separately, following the two-factor
decomposition of Sabot et al. (2022) and Zhou et al. (2013): it lowers the photosynthetic **capacity**
(biochemistry) and it narrows the **stomatal** aperture. The two act on different time scales, as in
Xu et al. (2016)'s ED2 scheme: capacity follows the leaf's own current water potential, the aperture
follows the previous day's predawn potential.

### 4.1 The fast control: capacity, on the current leaf potential — $\beta_{ns}$

A linear ramp in the **current leaf** water potential (the step-start $`\psi_{leaf}`$ that the
plant-water solver holds) scales the potential rates. It applies to all stomatal models, because
capacity downregulation is a biochemistry effect that does not depend on the aperture scheme. It scales
$V_{cmax}$, $J_{max}$ and TPU for C3, and $V_{cmax}$, the light-limited slope $A_j$ and $k_p$ for C4.
$R_d$ is not scaled.

```math
\beta_{ns} = \mathrm{clamp}\!\left(\frac{\psi_{leaf} - \psi_{close}}{\psi_{open} - \psi_{close}},\,0,\,1\right),
\qquad \{V_{cmax}, J_{max}, \mathrm{TPU}\}_{C3},\ \{V_{cmax}, A_j, k_p\}_{C4} \mathrel{*}= \beta_{ns} \qquad(9)
```

$`\psi_{open}`$ is the PFT's leaf turgor-loss point $`\psi_{tlp}=\pi_0\varepsilon/(\pi_0+\varepsilon)`$
and $`\psi_{close}`$ is twice it, both from the pressure–volume curve the hydraulics solver stores leaf
water on (each PFT's own `[hydraulics]` `leaf_pi0` and `leaf_elastic_mod`; `pft_wstress_psi_open`,
`pft_wstress_psi_close`). A PFT file may set `wstress_psi_open` and `wstress_psi_close` instead. A leaf
keeps its capacity while it holds turgor and loses it as it wilts.

Every stomatal model ties $`g_s`$ to $`A`$, so this ramp closes the stomata within the day: as the leaf
wilts, $`A`$ and with it $`g_s`$ fall continuously to the cuticular $`g_0`$. At
$`\psi_{leaf}\le\psi_{close}`$ the leaf by day has $`A_g=0`$, $`A=-R_d`$ and $`g_s=g_0`$, and it loses only
the cuticular water $`g_0 D`$. That makes $`g_0`$ the leaf's minimum conductance, a physical trait and
not a fitted intercept: a large $`g_0`$ keeps transpiration running from a wilted leaf.

### 4.2 The slow control: stomatal aperture, on the predawn potential — $\beta_s$ (Sabot 2022)

An exponential in the **predawn** water potential narrows the stomatal aperture:

```math
\beta_s = \min\!\bigl(1,\ \exp\bigl(s_{ref}\,(\psi - \psi_{onset})\bigr)\bigr) \qquad(10)
```

- **Leuning and Medlyn:** scale the slope, $`g_{1,\text{eff}} = g_1\,\beta_s`$.
- **Katul:** raise the marginal price, $`\lambda = \lambda_{25}\,\beta_s^{-e}`$ (`katul_lambda`).
  Because Medlyn gives $g_1 \propto \lambda^{-1/2}$, the exponent $e = 2$ makes the Katul and Medlyn
  responses identical for the same $\beta_s$. Leuning's $g_1$ has no such link to $\lambda$.

Parameters: `wstress_sref_stomata` ($s_{ref}$, 2 MPa⁻¹ in the shipped PFT file), `wstress_lambda_exp`
($e$) and `stomata_psi_onset` ($`\psi_{onset}`$, default half the PFT's turgor-loss point, so the gravity
head a tall tree has in wet soil does not read as drought). Above the onset $`\beta_s = 1`$: Sabot et
al. (2022, eq. 5) apply no stress while the soil is at field capacity, and $`\psi_{onset}`$ stands in
for that threshold because a tall tree's gravity head is present even in wet soil.

**What drives $`\beta_s`$.** The stomatal driver is a supply-side potential $\psi$ (`leaf_env_t%psi`;
the default 0 is well-watered), while the capacity driver is the current $\psi_{leaf}$, the
demand-side tension. Sabot writes $\psi$ as the soil or predawn potential. ED-MORE supplies the cohort's
own predawn potential, taken as the **previous day's daily-maximum leaf water potential**. That is the
quantity the field measurements behind $`s_{ref}`$ describe. It is also the plant's own integration over
its rooted profile, so it carries rooting depth, per-PFT vulnerability and the gravity head, which no
single soil layer's $`\psi`$ does. Cohorts with no value yet are seeded from the surface-layer soil
potential, the one place a soil $`\psi`$ enters this path. The kernel field is named plainly `psi`
because the supply potential equals the soil's only in wet soil: the wood–soil relaxation time runs
from seconds in wet soil to days in dry soil, so a droughted cohort does not equilibrate overnight.
This mirrors ED2's Katul `stoma_beta` ($`s_{ref}\,e`$ is ED2's `stoma_beta`, and $\psi$ is ED2's
`dmax_leaf_psi`); the differences are in §4.3.

The value is carried on the cohort block as three fields: `dmax_psi_leaf`, the published value the
kernel reads; `dmax_psi_leaf_accum`, the running accumulator of the calendar day in progress; and
`predawn_psi_leaf`, the maximum of the last completed day. The fast loop closes the day at each UTC
midnight, moving the accumulator to `predawn_psi_leaf`; the next step's opening publishes it as
`dmax_psi_leaf`, so a window's stomata read a value fixed for the whole window, and the slow phenology
reads `predawn_psi_leaf` the step the day completes. The first two are a double buffer, not a
redundant pair. Within a day one is read-only and the other write-only. A single field cannot do both:
reset at the start of the day, it leaves nothing to read; never reset, its running maximum ratchets to
the least negative $`\psi`$ the run has ever seen and disables the closure. Merging them would also
change the physics, because the kernel would read the partial maximum of the current day, which early in
the morning barely differs from the instantaneous $`\psi_{leaf}`$, the tight sub-step feedback the slow
control exists to avoid. A one-field design would have to sample $`\psi_{leaf}`$ once a day at true
predawn, which adds a clock dependency to the fast loop and a sensitivity to which sub-step is caught.

### 4.3 Where this diverges from ED2

ED2's `farq_katul.f90` (Xu et al. 2016's scheme, `H2O_PLANT_LIM = 4`) has the same two time scales: a
turgor-loss capacity term on the leaf potential at the start of each step, and a Manzoni-style
`stoma_beta` on the day's running maximum potential. The forms differ:

| | ED-MORE | ED2 (`farq_katul.f90`) |
|---|---|---|
| **capacity shape** | linear ramp in $\psi_{leaf}$ from $\psi_{tlp}$ to $2\psi_{tlp}$ | $`1/\bigl(1+0.1(\psi_{leaf}/\psi_{tlp})^{6}\bigr)`$, a 6th-power turgor-loss curve |
| **capacity targets** | $V_{cmax}$, $J_{max}$ **and** TPU | $J_{max}$ and quantum yield $\alpha$ only ($V_{cmax}$ and TPU are commented out) |
| **stomatal scope** | Leuning/Medlyn $g_1$ **and** Katul $\lambda$ | Katul $\lambda$ only |
| **stomatal driver** | predawn (previous-day daily-max) leaf $\psi$ | `dmax_leaf_psi`, the current day's running maximum |
| **parameter split** | $s_{ref}$ (shared with the $g_1$ limb) $\times$ $e$ (Katul-only) | one `stoma_beta` |

**Capacity shape and targets.** Both anchor the capacity term on $\psi_{tlp}$. ED2 applies it to
$J_{max}$ and $\alpha$ and leaves $V_{cmax}$ untouched, so it acts only on the light-limited branch.
ED-MORE downregulates all three potential rates together, which is what the underlying observations
describe, and so the effect does not depend on which limitation a leaf is under. ED-MORE also applies it
for every stomatal model, not just Katul, because capacity downregulation is biochemistry. The ramp is
linear, so its response to an error in $\psi_{leaf}$ is linear too; ED2's sixth power would amplify the
same error more.

**Stomatal scope.** Restricting $\beta_s$ to Katul, as ED2 does, would leave the two explicit schemes
with no stomatal drought response. ED-MORE applies it to all three; for Medlyn the exponent $e = 2$ makes
it equivalent to Katul's, because Medlyn gives $`g_1 \propto \lambda^{-1/2}`$ (§4.2).

**Parameter split.** ED-MORE's $`s_{ref}\,e`$ is ED2's `stoma_beta`, the same exponential in the same
potential, so a value calibrated for one transfers to the other as
$`\texttt{stoma\_beta} = -s_{ref}\,e`$. For Katul alone only the product matters, so the split is
degenerate there; it is useful because $s_{ref}$ alone drives the Leuning and Medlyn limb, which ED2
has no equivalent of.

### 4.4 No separate shut-off

$`\beta_s`$ scales $`g_1`$ only, so on its own it leaves a drought-stressed leaf the conductance
$`g_0 + 1.6\,A/C_s`$ (Medlyn's "1 +" term) for as long as it still photosynthesises. The fast control
removes the $`A`$-driven part as the leaf wilts, so no further factor on $`g_s`$ is needed. What is left
is $`g_0`$, the cuticular loss, which a real leaf has too. At a VPD of 3.5 kPa the 0.01 mol m⁻² s⁻¹ of
the shipped PFT file loses 0.35 mmol m⁻² s⁻¹, whereas a measured minimum conductance of
0.3 mmol m⁻² s⁻¹ loses about 0.01 mmol m⁻² s⁻¹. That is why $`g_0`$ should be set to a measured minimum
conductance.

**The substomatal air holds Kelvin's humidity.** It is in equilibrium with the leaf's water at
$`\psi_{leaf}`$, so its relative humidity is $`h_L`$, eq. (8a), and not 1, for every leaf. The leaf's latent
flux through the stomata is built from $`h_L\,q_{sat}(T_{leaf})`$ and its temperature slope
$`h_L\,dq_{sat}/dT`$, both linearised about the canopy air with $`h_L`$ held over the step
(`latent_pathway_t`, [vegetation_energy_dynamics](vegetation_energy_dynamics.md)), so the vapour
gradient shrinks continuously as the leaf dries and reverses once $`h_L\,q_{sat} < q_{cas}`$, at
$`\psi = \rho_w R_v T \ln(\mathrm{RH}_{air})`$, where a leaf takes up vapour. At 25 °C, $`e_{sat} - e_i`$ is
46 Pa at −2 MPa and 91 Pa at −4 MPa (1.4 % and 2.8 % of $`e_{sat}`$). Scaling the already linearised flux
and its slope by $`h_L`$ would move the base point and the slope inconsistently and give condensation at
midday on a nearly turgid leaf, so the flux is rebuilt from $`h_L\,q_{sat}`$ before it is linearised.

Two things stay at saturation on purpose. Water on the leaf's surface is free water, and evaporates at
$`q_{sat}`$ (its own pathway). And the stomatal laws read $`e_{sat}(T_{leaf}) - e_a`$ for $D$ (and $D_s$,
eq. (5a)): the Medlyn and Leuning $`g_1`$ and $`D_0`$ were fitted against a deficit on $`e_{sat}`$, so feeding
them a Kelvin deficit would silently re-tune them. The transpiration the solve returns
(`leaf_out_t%transpiration`, read by the C API) is on the same saturated deficit, so it is the stomata's
demand, not the energy balance's flux.

---

## 5. The coupled solver

`solve_leaf_gas_exchange` brackets $`C_i \in (\Gamma^*, C_{i,open}]`$ and finds the root of the residual
by the Illinois method (the module's private `root_ci`, on the Illinois steps of `ed_numerics`):
regula falsi on the bracket, which halves the kept end's residual whenever the same end is kept twice,
so both ends close in. It needs far fewer residual evaluations than bisection and stops when the
bracket is narrower than the tolerance `CI_TOL_PPM` (10⁻³ µmol mol⁻¹):

- **Night / closed branch** — if the best-case net rate $A(C_a) \le 0$, stomata sit at $g_0$ and
  the solve returns immediately. A leaf no PAR reaches goes there before the rates are evaluated: its
  electron transport is zero, so at $C_a$ its gross rate is zero (for a C3 leaf where $C_a$ is above
  $\Gamma^*$, so that Rubisco's rate is not negative) and $A(C_a) = -R_d$.
- **The bracket's top** — $`C_{i,open}`$ is $C_i$ with the stomata fully open, where $`C_i = C_s`$:
  $C_a$ without a boundary layer, and with one the root of $`C_i = C_a - 1.4\,A(C_i)/g_b`$, found by
  the same root finder (`GS_OPEN`). Katul's residual, eq. (8), is $`-1.6\,D\lambda A < 0`$ there, so it
  brackets; at $C_a$ the boundary layer can leave it positive, which would send a well-lit leaf to the
  cuticular fallback. The explicit models bracket to $C_a$, which holds their root as well.
- **Two residual providers**, chosen by `ci_residual` — `residual_explicit_gs` (Leuning/Medlyn
  diffusion identity, eq. (1), and the g0-pinned fallback with $g_s := g_0$) and
  `residual_optimality` (Katul, eq. (8)). Both are `pure`.
- **The surface deficit** — with the boundary layer resolved, an explicit law's $g_s$ solves
  $g_s = \mathrm{law}(D_s(g_s))$ at each trial $C_i$ (`explicit_gs_at_surface`). The law never falls
  below $g_0$ and never exceeds its value at $D_s = 0$, and it falls as $g_s$ rises, so the root is
  unique and bracketed by those two values; the Illinois method finds it to `GS_TOL` (10⁻¹⁰ mol m⁻² s⁻¹).
  Katul's residual takes $D_s$ at $g_s = 1.6\,A/(C_s - C_i)$, floored at `vpd_min` like the air's. Without
  a boundary layer $D_s = D$ and none of this runs.
- **Cuticular fallback** (`GS_CUTICULAR`) — if the model yields no sign change (for example Katul
  under strong stress wanting $g_s < g_0$), the solver retries with $g_s$ pinned at $g_0$, which
  always brackets when $A(C_a) > 0$.
- **Guards** — $`g_s = g_0`$ where $`A \le 0`$; Leuning floors $`C_s-\Gamma^*`$ and Medlyn $`C_s`$ just
  above zero, and Medlyn's and Katul's VPD at `vpd_min` (at $D = 0$ water costs nothing, so Katul's
  optimum would open the stomata without bound); Katul's $\lambda$ takes $`\beta_s`$ no lower than
  `BETA_FLOOR` (10⁻⁴), so it stays finite (a numerical guard with no source); the lower bracket sits `LO_EPS_PPM` (10⁻³ µmol mol⁻¹) above
  $`\Gamma^*`$; Katul's derivative in $C_i$ is a finite difference of 10⁻³ $C_i$, at least 10⁻² µmol mol⁻¹.

Then $g_s$, $C_s$, $C_i$ and the transpiration $E$ are assembled consistently. $E$ uses the vapour
deficit over the total pressure, the vapour's mole fraction in the moist air, and, with the boundary
layer resolved, $g_s$ and $g_b$ in series.

---

## Parameters

Per-PFT traits are in the PFT file (`[pft]`, one value per PFT); the shared biochemistry and the model
selectors are in `[leaf_physiology]`.

| Symbol | Config key | Meaning |
|---|---|---|
| $V_{cmax,25}$, $J_{max}/V_{cmax}$, $\mathrm{TPU}/V_{cmax}$, $R_{d,25}/V_{cmax}$ | `[pft]` `vcmax25`, `jmax_vcmax_ratio`, `tpu_vcmax_ratio`, `rd_vcmax_ratio` | capacities at 25 °C and their ratios (a cohort's plastic $V_{cmax,25}$ and $R_{d,25}$ replace the table's) |
| $k_{p,25}$, $\phi_{C4}$ | `[pft]` `kp25`, `quantum_yield_c4` | C4 PEP-carboxylase slope and light-limited quantum yield |
| $\theta_J$ | `[pft]` `theta_j` | curvature of the electron-transport hyperbola only |
| $T_{\mathrm{low}}$, $s_{\mathrm{low}}$ | `[pft]` `capacity_low_temp`, `capacity_low_temp_slope` | the low-temperature limit, eq. (3b) [K], [K⁻¹] (optional: 277.86 K, 0.4 K⁻¹) |
| co-limitation curvatures | `[pft]` `theta_cj_c3`, `theta_ip_c3`, `theta_cj_c4`, `theta_ic_c4` | the two transitions of each pathway (§2) |
| $n_s$ | `[pft]` `leaf_stomata_sides` | the leaf sides that carry stomata (optional: 1; 2 for stomata on both sides): the gases cross $n_s$ boundary layers in parallel, $n_s g_b$, here and in the energy balance ([vegetation_energy_dynamics](vegetation_energy_dynamics.md) eq. (2)); $g_s$ is the whole leaf's |
| $g_0$ | `[pft]` `stomatal_g0` | cuticular (minimum) conductance; a moss's whole conductance (§3.4) |
| $g_1$ | `[pft]` `stomatal_g1` | stomatal slope (Leuning dimensionless, Medlyn kPa⁰·⁵) |
| $D_0$ | `[pft]` `stomatal_d0` | Leuning humidity sensitivity [Pa] |
| $\lambda_{25}$ | `[pft]` `katul_lambda25` | Katul marginal water-use efficiency (well-watered) |
| $\psi_{open},\psi_{close}$ | `[pft]` `wstress_psi_open`, `wstress_psi_close` | fast-limb ramp bounds (optional; default $`\psi_{tlp}`$, $`2\psi_{tlp}`$) |
| $\psi_{onset}$ | `[pft]` `stomata_psi_onset` | where the stomatal limb starts (optional; default $`\psi_{tlp}/2`$) |
| $s_{ref}$ | `[pft]` `wstress_sref_stomata` | stomatal-limb sensitivity (Sabot) |
| $e$ | `[pft]` `wstress_lambda_exp` | exponent of $\beta_s$ in the Katul $\lambda$ |
| none | `[leaf_physiology]` `stomatal_model`, `temp_response_form`, `colimitation`, `use_boundary_layer` | model selectors (the reference configuration's: `"medlyn"`, `"peaked"`, `"quadratic"`, `false`) |
| $K_c,K_o,\Gamma^*$ | `[leaf_physiology]` `kc25`, `ko25`, `gstar25`, `ea_kc`, `ea_ko`, `ea_gstar` | Rubisco kinetics at 25 °C [Pa] and their activation energies |
| none | `[leaf_physiology]` `ea_vcmax`, `ea_jmax`, `ea_rd`, `hd_*`, `ds_*` | activation, deactivation and entropy terms of the temperature responses |
| $O$ | `[leaf_physiology]` `o2_mol_frac` | atmospheric O₂ mole fraction (0.209) |
| $\alpha_{leaf}$, $\phi_{PSII}$ | `[leaf_physiology]` `leaf_absorptance`, `phi_psii` | leaf PAR absorptance (0.85), which the kernel applies to incident PAR: in the canopy the radiation divides the leaves' absorbed PAR by the same value ([canopy_radiation_transfer](canopy_radiation_transfer.md), "PAR passed to photosynthesis"), so it does not change the canopy's photosynthesis and must not be calibrated; electrons per photon in low light, times 2 (0.74) |
| none | `[leaf_physiology]` `vpd_min` | least VPD the Medlyn and Katul models use (0.05 kPa) |
| none | `[leaf_physiology]` `thermal_acclimation`, `acclim_*` | thermal acclimation (§2) |

## Code map

| Concept | Routine (`ed_leaf_gas_exchange` unless noted) |
|---|---|
| Rubisco kinetics $K_c$, $K_o$, $`\Gamma^*`$ in µmol mol⁻¹ of dry air, eq. (3) | `rubisco_kinetics`; the dry air's pressure, `ed_therm_lib`: `dry_air_pressure` |
| C3 and C4 demand, eq. (2) | `assimilation_demand_c3`, `assimilation_demand_c4`, `combine_limits` |
| electron transport $J$ | `electron_transport_j` |
| temperature responses and acclimation, eq. (4) | `ed_therm_lib`: `temp_response`, `kattge_knorr_entropy`, `kattge_knorr_jv_ratio`; `ed_plant_traits`: `acclimate_leaf_photo_table` |
| Leuning, Medlyn, Katul $\lambda$, eqs. (5)–(7) | `stomata_gs_leuning`, `stomata_gs_medlyn`, `katul_lambda` |
| dew on the dry leaf, eqs. (8b)-(8c) (§3.5) | `ed_plant_energy`: `dew_pathway_t`, `dew_curve`, `tissue_energy_balance`, `canopy_tissue_energy` |
| a leaf without stomata (§3.4) | `solve_leaf_gas_exchange` (`gs_rule`); `ed_pft_derive`: `leaf_photo_for_pft` |
| the two water-stress controls, eqs. (9)–(10) | `capacity_stress_factor` ($`\beta_{ns}`$), `stomatal_stress_factor` ($`\beta_s`$); `ed_pft_derive`: `pft_wstress_psi_open`, `pft_wstress_psi_close`, `pft_stomata_psi_onset` |
| coupled solve | `solve_leaf_gas_exchange`; over n leaves, `leaf_gas_exchange_batch` |
| a leaf's table entry with the cohort's capacities | `leaf_params_at_capacity` |
| what a leaf's parameters fix of its solve (the peaked form's reference deactivations, the stomatal control on the predawn potential), and the patch's leaves once per day | `leaf_day_of`, `build_leaf_structure` (`leaf_structure_t`) |
| a cohort's incident PAR per unit of its own leaf area | `cohort_leaf_par` |
| the leaf-surface deficit, eq. (5a) | `leaf_surface_deficit`; `explicit_gs_at_surface` |
| residuals, eqs. (1), (8) | `ci_residual`, then `residual_explicit_gs` or `residual_optimality` |
| root finder | `root_ci` (private), on `ed_numerics`' `root_bracket_t`, `regula_falsi_point` and `illinois_narrow` |

## References

- Farquhar, von Caemmerer & Berry (1980). *Planta* 149:78–90: FvCB C3 photosynthesis.
- Collatz, Ribas-Carbo & Berry (1992). *Aust. J. Plant Physiol.* 19:519–538: C4.
- Bernacchi et al. (2001). *Plant Cell Environ.* 24:253–259: Rubisco kinetics and their temperature response.
- Kattge & Knorr (2007). *Plant Cell Environ.* 30:1176–1190: thermal acclimation of photosynthetic capacity.
- Moorcroft, Hurtt & Pacala (2001). *Ecol. Monogr.* 71:557–586: ED's photosynthesis, with its
  low- and high-temperature limits on Vcmax.
- Long et al. (1993) and Björkman & Demmig (1987): maximum quantum yield of C3 leaves.
- Leuning (1995). *Plant Cell Environ.* 18:339–355: semi-empirical $g_s$.
- Medlyn et al. (2011). *Glob. Change Biol.* 17:2134–2144: USO $g_s$.
- Katul, Manzoni et al. (2010). *Ann. Bot.* 105:431–442: optimization theory ($\lambda$).
- Manzoni et al. (2011). *Funct. Ecol.* 25:456–467: $\lambda$ under water stress.
- Vico, Manzoni et al. (2013). *Agric. For. Meteorol.* 182–183:191–199.
- Sabot et al. (2022). *JAMES* 14(4):e2021MS002761: two-limb ($\beta_{stomata}$ and $\beta_{nonstomata}$).
- Zhou et al. (2013). *Agric. For. Meteorol.* 182–183:204–214: combined stomatal and non-stomatal.
- Xu et al. (2016). *New Phytol.* 212:80–95: the ED2 plant-hydraulics and Katul implementation.
- Williams & Flanagan (1996). *Oecologia* 108:38–46, doi:10.1007/BF00333212: a moss's photosynthesis and conductance against its water content (§3.4).
