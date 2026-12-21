# Vegetation energy dynamics

The leaf and wood energy balance of each cohort: how its canopy surfaces exchange radiation, sensible
heat and water vapour with the canopy air space, and how their temperatures relax over a fast step
toward their quasi-steady balance, with their own heat capacity. The page gives the balance, the
intercepted rain and snow that are part of each tissue, the exact relaxation, and the tissue energy
that is the stored state.

This page is one of the per-store pages under [coupled_biophysics](coupled_biophysics.md), which describes
the two cross-cutting principles (prognostic internal energy; closed-budget discipline) and how the
stores are woven each fast step. Absorbed shortwave and net longwave enter from the radiation kernel
([canopy_radiation_transfer](canopy_radiation_transfer.md)); the boundary-layer conductances come from
the aerodynamics kernel ([canopy_aerodynamics](canopy_aerodynamics.md)); the transpiration demand comes
from leaf gas exchange ([leaf_gas_exchange](leaf_gas_exchange.md)) and is supply-limited by plant
hydraulics ([plant_hydraulics](plant_hydraulics.md)).

---

## Leaf and wood energy balance

`tissue_energy_balance` (`ed_plant_energy`) is the one kernel for a cohort's leaf **or** wood; wood
is the case without transpiration. Its conductances and absorbed radiation are frozen for the step
(Category 0, [numerical_scheme](numerical_scheme.md) §2), the saturation terms follow the canopy-air
state, and every turbulent flux is linearized about the canopy-air temperature $`T_{cas}`$; the net
longwave is held over the step, as explained below. The balance is then
linear in the tissue's offset $`\Delta T = T - T_{cas}`$: a forcing $`\mathrm{numer}`$ that does not
depend on $`\Delta T`$, and a coupling conductance $`\mathrm{denom}`$ that multiplies it,

```math
\mathrm{numer} = A_{sw} + A_{lw} + Q_{adv} - \mathrm{LE}_{ref}, \qquad
\mathrm{denom} = h + \mathrm{LE}_{slope} \qquad(1)
```

$`A_{sw}`$ and $`A_{lw}`$ are the absorbed shortwave and net longwave from the two-stream, the
longwave with every emitter at its start-of-step temperature ("The longwave is held over the step",
below); $`Q_{adv}`$ is
the enthalpy the sapflow carries in (`q_extra`). The sensible coefficient is
$`h=\rho\,c_{p,cas}\,g_{bh}\cdot2\,\mathrm{LAI}`$ for leaves (flat plates, both sides, `effarea_heat`) and
$`h=\rho\,c_{p,cas}\,g_{bh}\cdot\pi\,\mathrm{WAI}`$ for wood (cylinders: WAI is the stems' and branches' projected area, and the
heat leaves the full circumference, $`\pi`$ times it), with $\rho$ and $`c_{p,cas}`$
the density and specific heat, per kilogram of moist air, of the canopy air the heat goes into: the
product is the canopy air's heat capacity per volume, the same counted per kilogram of dry air
([canopy_air_space_biophysics](canopy_air_space_biophysics.md), "The canopy air's heat capacity"). Each
latent pathway with conductance $g$ linearizes the saturation deficit at $`T_{cas}`$:

```math
\mathrm{LE}_{ref} = h_v\,\rho\,g\,\big(q_{sat}(T_{cas}) - q_{cas}\big), \qquad
\mathrm{LE}_{slope} = h_v\,\rho\,g\,\frac{dq_{sat}}{dT}\bigg|_{T_{cas}} \qquad(2)
```

with $`h_v`$ the specific enthalpy of the vapour at $`T_{cas}`$, so the tissue pays what the canopy air
receives. The terms in eq. (1) sum the pathways, each weighted by its share of the surface: a leaf's
dry share $`1-f_{wet}`$ transpires through boundary layer and stomata in series; its wetted share
$`f_{wet}`$ evaporates the intercepted surface water through the boundary layer alone. The conductance of the dry share is
$`\mathrm{LAI}\,n_s g_b\,g_s/(n_s g_b+g_s)`$ with $`n_s`$ the sides of the leaf that carry stomata, the PFT's
`[pft].leaf_stomata_sides` (1 where the stomata are on one side, 2 where they are on both). $`g_s`$ is the whole
leaf's, per leaf area, so stomata on both sides share it, each side behind its own boundary layer: the layers
act in parallel, $`n_s g_b`$, and the leaf solve takes the same conductance for CO₂ and for the leaf-surface
deficit. Heat leaves a leaf from both sides whatever its
stomata, the 2 of `effarea_heat`, and surface water evaporates from one side, the 1 of `effarea_evap`; both are ED2's
(`rk4_coms`: two sides of the leaves exchange heat, and only one side is usually covered by water), as is the $`\pi`$ of
the wood's area (`rk4_derivs`: the full circumference of the branches). They are constants of the leaf's geometry, not keys. The leaf solve
gives $`g_s`$ and takes $`g_b`$ in mol m⁻² s⁻¹ ([leaf_gas_exchange](leaf_gas_exchange.md)); both turn into
the velocities of eq. (2) over one molar density, the canopy air's, $`\rho_{mol}=P/(R\,T_{cas})`$, the
same air whose $\rho$ multiplies them there. The dry share's pathway replaces $`q_{sat}`$ by $`h_L\,q_{sat}`$ in both terms
of eq. (2), the humidity at the evaporating sites inside the leaf, Kelvin's $`h_L`$ held over the step
([leaf_gas_exchange](leaf_gas_exchange.md) eq. (8a), §4.4); the surface-water pathway keeps $`q_{sat}`$, free
water being saturated. Where the stomata and the boundary layer in series would put the surface above saturation, the dry share is on the dew branch of [leaf_gas_exchange](leaf_gas_exchange.md) §3.5, eqs. (8b)-(8c): the boundary layer carries the dew at saturation, the stomata carry their flux from the saturated surface, and the rest of the dew joins the surface water (with `[fast].canopy_water_on` off there is no store, so no dew branch); the dry share is a curve there, and takes the held pathway's iteration. $\rho/\rho_{mol}$ is then the molar mass of the moist air,
so the transpiration $`\rho\,g\,\Delta q`$ is $`M_w\,g_{mol}\,\Delta e/P`$ to first order in the deficit,
whatever the leaf's temperature. The surface
water is part of its tissue, so this pathway pays $`h_v`$ less the liquid enthalpy the tissue's
energy holds for the water, $`u_{liq}`$ at the tissue's start-of-step temperature (The canopy's
surface water, below). Wood has only the surface-water pathway. Once the water network has
fixed the step's transpiration, the dry share carries it as a fixed latent term
($`\mathrm{LE}_{slope}=0`$), so the transpiration the leaf reports is exactly the water it lost.
The tissue is charged the full $`h_v`$, not the latent heat alone: charging it only $`L`$, with the
liquid part $`h_v-L`$ charged to the soil, would charge the soil twice beside the explicit soil → wood
→ leaf chain of advected enthalpy, and heat the leaf for free. $`h_v`$ is taken at $`T_{cas}`$, the
linearization base; the difference $`c_{p,vap}(T_{leaf}-T_{cas})`$ is about 0.2 % of $`h_v`$.
Linearizing $`q_{sat}`$ about $`T_{cas}`$ also understates a warmer leaf's saturation humidity by the
curve's curvature, $`\tfrac12\,(L/R_v T^2)^2\,\Delta T^2\,q_{sat}`$: about 0.2, 0.7 and 1.5 % of
$`q_{sat}`$ for a leaf 1, 2 and 3 K above the canopy air at 30 °C. At 70 % relative humidity that is
0.5 to 3 % of the deficit that drives its transpiration.

**A thin tissue is a small tissue.** Every term of eq. (1), and the heat capacity of eq. (8), is a
per-plant quantity times the plant density: the absorbed radiation, the sapflow's enthalpy, the
conductances. A cohort split into two at half the density therefore reaches the
same temperatures and each half carries half of every flux, however thin the cohort is. For a leaf
every term also scales with its leaf area, so a small leaf sits at the balance of a large one. Nothing
floors the coupling: the heat store bounds the step (eq. (5) below). ED2 instead slaves a tissue below
a resolvable size to the canopy air (`leaf_resolvable`/`wood_resolvable`); a floor of that kind, in
ground-area units, pulls a thin cohort toward the canopy-air temperature, and two half-density cohorts
then differ from one.

That holds in floating point only if every term is computed so that it vanishes with the area,
rather than as the difference of two large numbers. The coupling and heat capacity are products, so
they do. The absorbed radiation is the one term computed from fluxes of the whole column. Taken as the
difference of the fluxes above and below a layer, it would give a woodless grass cohort with leaves of
an area index of 10⁻¹⁸ that difference's round-off, about 10⁻¹³ W m⁻² of either sign. That is
a thousand times the leaves' coupling, and within a step it would put them below absolute zero. The two-stream therefore takes each layer's absorption
from its own absorptances (canopy_radiation_transfer.md, eq. (13)), so it scales with the area like
every other term, down to 10⁻²⁰ (tested). If a tissue ever reaches 0 K or NaN by some other path, the
run stops at the next step that reads it and names the cohort, before the energy reaches the sap flow
and the wood.

**A tissue with no area** — a leafless deciduous cohort's leaves, or wood with no wood area — has no
coupling and no heat capacity, so eq. (1) gives it no temperature. It takes the temperature of what
it grows from: a leafless leaf takes its wood's (a bud sits on its twig), and wood with no area takes
the canopy air's. Nothing weights that value, since every flux the tissue carries and its heat
capacity are zero, and a new leaf reaches its own balance within a step. In the kernel, "no area" is a
coupling and a heat capacity both below its divide guard (`tiny_num`), which is where a leafless
cohort's leaf carbon, decaying toward 10⁻¹⁹⁰, puts its leaves.

The tissue relaxes toward the zero-inertia offset $`\Delta T_{diag}=\mathrm{numer}/\mathrm{denom}`$ with
its own heat capacity (next section), and reports its fluxes over the step average, eqs. (5)–(6).

**The longwave is held over the step.** The two-stream runs once a fast step, with every emitter,
each tissue and each ground surface, at its start-of-step temperature
([canopy_radiation_transfer](canopy_radiation_transfer.md) §4, eq. (16)). The net longwave $`A_{lw}`$
it gives a tissue is the tissue's for the whole step: eq. (1) has no emission slope, and the ground's
nodes hold theirs the same way ([ground_surface_layers](ground_surface_layers.md) §3). This is ED2's
treatment (its radiation driver runs once per `DTLSM` and the integrator's stages read the absorbed
longwave as constants). It has four consequences.

- *One time level.* What every emitter sends and what every absorber receives belong to the same
  instant, the step's start, so the longwave exchanged inside the canopy sums to zero and the
  upwelling longwave is the one those temperatures give. A temperature change within a step reaches
  the radiation one step later.
- *No radiative damping within a step.* A tissue warming within a step does not emit more until the
  next one, so only its sensible and latent coupling and its heat capacity restrain it. Step to step
  the leaf temperature and the sensible heat are rougher than with an emission slope in the balance:
  at BCI the root-mean-square second difference of the 900 s series rises from 0.32 to 0.44 K for
  the leaf temperature and from 24 to 31 W m⁻² for the sensible heat; at Toolik in July from 0.70
  to 0.98 K and from 15 to 21 W m⁻². There is no ringing: the share of steps at which the change
  reverses is at most 0.26 at every site tested. On the half-hourly output the leaf temperature is
  nevertheless closer to the converged one (the table below).
- *The error is a lag, and it grows with the step.* The table gives the root-mean-square difference
  of the half-hourly output from a run at a 60 s step, for the step of 900 s and, in brackets,
  1800 s, with the emission slope this scheme replaced (before) and with the longwave held (now),
  from month-long runs (BCI August 2012; Toolik and Harvard Forest February and July 2019).

  | | upwelling longwave [W m⁻²] | sensible heat [W m⁻²] | latent heat [W m⁻²] | leaf temperature [K] | canopy-air temperature [K] |
  |---|---|---|---|---|---|
  | BCI, August, before | 9.2 (16.8) | 5.9 (10.5) | 4.8 (9.2) | 0.35 (0.64) | 0.03 (0.03) |
  | BCI, August, now | 1.9 (4.0) | 3.2 (6.5) | 3.6 (7.8) | 0.27 (0.55) | 0.06 (0.07) |
  | Harvard, July, before | 8.8 (16.1) | 5.8 (12.0) | 9.0 (18.1) | 0.41 | 0.09 (0.18) |
  | Harvard, July, now | 2.0 (4.0) | 5.4 (11.3) | 8.7 (17.4) | 0.30 | 0.13 (0.22) |
  | Harvard, February, before | 7.7 (13.0) | 4.8 (8.2) | 3.4 (5.8) | 0.53 | 0.08 (0.12) |
  | Harvard, February, now | 1.8 (3.1) | 3.0 (5.3) | 1.8 (3.2) | 0.41 | 0.10 (0.15) |
  | Toolik, July, before | 5.7 (11.1) | 1.7 (3.2) | 4.3 (16.5) | 0.62 | 0.08 (0.14) |
  | Toolik, July, now | 2.5 (5.8) | 3.7 (8.6) | 3.2 (17.5) | 0.45 | 0.24 (0.46) |
  | Toolik, February (snow), before | 0.4 (0.4) | 1.5 (1.3) | 0.6 | 0.07 | 0.11 (0.13) |
  | Toolik, February (snow), now | 1.1 (1.8) | 1.7 (1.7) | 0.6 | 0.07 | 0.14 (0.21) |

  The upwelling longwave and the net radiation, which follows it, are closer to converged everywhere
  but over snow, and so are the leaf temperature and the gross primary production (at 900 s its
  error falls from 0.24 to 0.19 µmol m⁻² s⁻¹ at BCI and from 0.20 to 0.17 at Toolik in July). The
  sensible heat is closer at BCI and at Harvard. The costs are a thin canopy and a snow pack: at
  Toolik in July the sensible heat's error is 3.7 against 1.7 W m⁻² at 900 s (8.6 against 3.2 at
  1800 s) and the canopy-air temperature's 0.24 against 0.08 K, and under snow the upwelling
  longwave's is 1.1 against 0.4 W m⁻². The lag error grows about in proportion to `dt_fast`, and it
  is largest where little else damps the leaf's and the surface's temperatures: a thin canopy with
  a small heat capacity over a ground that takes most of the radiation, or a pack's thin top layer.
  Check these fluxes against a shorter step before raising `dt_fast` above 900 s at such a site.
- *Two ways would remove the lag; neither is taken.* The first keeps an emission slope in each
  balance and routes the change in emission within the step to where it goes: the share that leaves
  the canopy's top in the same step, the shares the other tissues and the ground absorb in the
  next. The emitter then responds within the step, but its absorbers still receive a step late, the
  amounts in transit have to be carried between steps and saved with the state, and against the
  60 s reference it is not more accurate overall (at 900 s it has the smaller upwelling-longwave
  error, 0.4 to 1.7 W m⁻², and the larger leaf-temperature error at every site). The second solves
  the longwave exchange together with the tissue and ground temperatures, which removes the lag but
  couples every tissue to every other within each stage of the march.

**What the output reports.** The net radiation a run reports is what the tissues' and the ground's
balances booked over the step: the leaves', the wood's and the ground's. Because every emitter's
longwave is held, it is the two-stream's own, the ground's stage running before the two-stream so that
each ground surface emits at one temperature in both. The reported upwelling longwave is the
two-stream's (`ed_fast_diag`), and shortwave in − shortwave up + longwave down − longwave up is the
reported net radiation, to round-off (tested under a live sky over bare soil, wet litter and snow).

An emission slope in each balance without the routing, which this scheme replaced, booked the change
in emission within the step and sent all of it to the sky, though most of a canopy's emission is
absorbed by the canopy and the ground. The reported upwelling longwave then carried the whole change:
it swung from step to step (at BCI the root-mean-square second difference of its hourly series was
19 W m⁻², now 2.6), fell to 327 W m⁻² in an hour when a storm cooled the canopy (now 488, the value
its temperatures give), and, measured against the leaves' own emission, ran 18 W m⁻² higher in the
morning than in the afternoon at equal incoming shortwave (now 0.3).

## The canopy's surface water

With `[fast].canopy_water_on`, rain and snow are intercepted and held as surface water on each
cohort's leaves and wood: one store, of water of either phase, whose liquid share is its tissue's
energy's (Surface water of either phase, below). **Canopy interception** is a top-to-bottom cascade
(`intercept_cohort`, swept over the cohorts by `canopy_interception`, in `ed_canopy_water`): a
capacity-limited bucket with a Beer interception fraction
$`f = \alpha\,(1-e^{-(k_{leaf}\,\mathrm{LAI} + k_{wood}\,\mathrm{WAI})})`$ (`[fast].intercept_alpha`,
`[pft].leaf_intercept_k`, `wood_intercept_k`), one law for rain and snow, each cohort's throughfall
feeding the next, so the rain and snow that pass the canopy are what the ground's water layer
receives. Falling vertically, precipitation meets each unit of leaf or wood area as its projection on
the ground, the Ross G-function of a sun overhead, $`G(1) = \sum_c w_c \cos\theta_c`$ over the angle
classes of [canopy_radiation_transfer](canopy_radiation_transfer.md) eq. (3), times its clumping:

```math
k = \Omega\,G(1)
```

`scripts/prepare_input/pft_traits` computes it from the PFT's angles and clumping and writes it into
the PFT file; ED-MORE reads it. Spherical leaves at random give 0.50, CLM5's value for every PFT;
leaves at 45° ± 20° clumped at 0.8 give 0.53, and wood at 75° ± 20° clumped at 0.5 gives 0.12. A
cohort's capacity is its leaves' and wood's,

```math
W_{max} = \sum_{k} \left[f_c\,W_{liq,k} + (1-f_c)\,W_{ice,k}\right] A_k
```

with $`A_k`$ the leaf and wood area index, $`W_{liq}`$ the PFT's `leaf_surf_water_max` and
`wood_surf_water_max` (0.1 kg m⁻² of surface, CLM5's dewmx), $`W_{ice}`$ its `leaf_surf_snow_max` and
`wood_surf_snow_max` (6 kg m⁻², CLM5's snow storage; Pomeroy et al. 1998: values measured on snow, applied
to all frozen surface water, which the crowns mostly catch as snow), and $`f_c`$ the liquid share of
what the cohort holds and catches over the step. Its wetted fraction is
$`\sigma_w = \min(1, (W/W_{max})^{p})`$, with $`p = f_c\,p_{liq} + (1-f_c)\,p_{ice}`$: $`p_{liq}`$ =
`[fast].surf_water_cover_exponent` (2/3, Deardorff 1978's) and $`p_{ice}`$ = `[fast].surf_snow_cover_exponent`
(0.15, CLM5's snow cover of the canopy); its frozen part, $`\sigma_w(1-f_c)`$, is the share of the crown
the snow covers. Surface water above its capacity, when a cohort sheds leaf area while full or its ice
melts to the smaller liquid capacity, drips the excess to the layer below, so the water stays in the
column. The wind unloads the ice: each step it takes the share $`1-e^{-u\,\Delta t/L}`$ of each surface's
ice to the layer below as snow, $u$ the wind at the top of the canopy air and $L$ =
`[fast].canopy_snow_unload_length` (1.56×10⁵ m; Roesch et al. 2001). A cohort holds its
surface water per plant, as it holds its tissue water, and the fast loop works with it per m² of
ground. So a split, a patch fusion or a disturbance changes a cohort's density and leaves its surface
water alone, and the plants that die take their surface water to the ground with their tissue water.

In the fast loop the cascade runs once per fast step, at the step's start, as capture only; the
surface water's evaporation is the energy stages' own flux. Each cohort holds one combined
leaf-and-wood bucket, filled tallest first and shared between leaf and wood by capacity, and the
update reaches both integrators as a constant rate whose Euler step over the fast step reproduces it.

**The surface water evaporates no more than it holds.** The wet pathway's evaporation over the step is
held to the water the surface has after the step's catch, drip and unloading, $`S`$ [kg m⁻² s⁻¹ over the
step], by a smooth law. With the demand $`d = f_{wet}\,\mathrm{ref}/h_v`$ of the pathway's evaporation,
the flux that passes is

```math
E = S\,(1 - e^{-d/S}),
```

so $`E \to d`$ while $`d \ll S`$, $`E \to S`$ as $`d \gg S`$ and $`E = 0`$ on an empty surface, and its slope in
the demand is $`e^{-d/S}`$ (`supply_limit`). The pathway's
reference flux takes the share $`E/d`$ that passes and its slope in the tissue's temperature the factor
$`e^{-d/S}`$, which is the tangent the tissue's balance starts from and the canopy air's Newton solve
differentiates. The balance, eq. (1), then holds a curve, not a line: the latent heat the tissue pays is
the law applied to the demand's line at the step's mean temperature,
$`d = f_{wet}(\mathrm{ref}_0 + \mathrm{slope}_0\,\overline{\Delta T})/h_v`$ with the unheld line. The
tangent at the canopy-air temperature leaves $`S`$ by the curve's curvature once the demand outgrows it, so
the balance takes the tangent where the curve is at the mean temperature it found and relaxes again, until
the tangent and the curve there differ by less than $`10^{-10}`$ K of the balance's coupling or 8 passes
(`HELD_TOL`, `HELD_PASSES`): Newton's iteration on the balance. A dry surface, one with no water to give and
one whose demand is small or below zero starts on the curve and takes no pass; the rest take a few. The flux is the curve's at the last mean temperature, below $`S`$ whatever the tissue's warming,
and the surface water ends the step non-negative up to round-off. What the last tangent still differs from
the curve by stays in the tissue as stored heat, which joins the melt in the tissue's commit, so the tissue,
the canopy air and the water close exactly. A demand below zero (dew) is not limited; what a full surface
cannot hold drips at the next step's capture. The law has no parameter: its scale is the water the surface holds.
What passes a cohort carries its energy: the rain above the canopy at $`u_{liq}`$ of the air's
temperature, the snow at $`u_{ice}`$ of it below 0 °C; a cohort lets its liquid go as rain and its ice,
dripping or unloaded, as snow, each at its tissue's temperature. The crowns' snow sublimates through
its tissue's balance (below) and shades the crowns: the two-stream gives the snow-covered share of a
cohort's leaves and wood the snow's optics ([canopy_radiation_transfer](canopy_radiation_transfer.md) §2).

**A moss takes in its surface water.** A moss has no roots, and the rain and dew its shoots catch are
its only water, held as its leaves' surface water ([plant_hydraulics](plant_hydraulics.md) §1). Before
each fast step, before the cascade, its cells take the water on its leaves in, up to their saturation
(`absorb_surface_water`); the rest stays as surface water. Both waters are the leaf's, at its
temperature, so the leaf's energy and temperature, and the column's water and energy, are unchanged.

**A known bias under reanalysis rain.** Hourly reanalysis rain (ERA5-Land) falls as frequent light
drizzle: at BCI it wets about four times as many hours as the tower's rain does, for the same total. The
drizzle keeps the canopy wet, and its surface water evaporates between the showers. In example 04's
calibrated BCI stand over five years, with the rain's amount scaled to the tower's total and only its
timing taken from ERA5-Land, interception loss rises from about 10 % to about 44 % of the rain,
evapotranspiration from about 900 to 1,400 mm yr⁻¹, and transpiration falls by about a third. With
`[fast].canopy_water_on = false` the two rains give nearly the same evapotranspiration (about 740 and
750 mm yr⁻¹). The bias comes from the rain's timing, not its amount: switching the canopy's
surface water off removes most of it, at the cost of the interception process. The switch is on by
default.

Surface water above its capacity stays on the surface to the step's end, and drips to the ground at the
next step's capture (`intercept_cohort`), at the energy its tissue holds for it: the column loses no
water and no energy to a cut. Dew on a surface that is already full is the one source of such water, since
the catch itself is bounded by the room the capacity leaves. A capacity is a physical bound, a film can
hold no more, so the drip is the water above it, `min(water, capacity)` kept. The water dripped over a
step is reported as `mean_veg_surface_drip_py`; it is inside the throughfall, not a term of the water
budget. A surface's evaporation never exceeds the water it holds after the step's capture (above), so it
ends the step non-negative up to round-off; a surface that ends below zero by more than round-off stops the
run, naming the cohort and its amounts.

The surface water's evaporation is the wetted share's latent pathway of eqs. (1)–(2) above.

**Surface water is part of its tissue** (ED2's form). It joins the tissue's water in the heat
capacity, eq. (8), and in the energy, eqs. (9)–(10), so it sits at the tissue's temperature: rain that
lands on a warm leaf cools it, and a wet leaf's heat capacity rises with what it holds. Over a step the
tissue's energy gains the enthalpy of what its surface captures, the rain's and the snow's in the mix
it catches, and loses the vapour's, $`h_v`$, for what evaporates or sublimates; the commit values the
surface water's change at its specific energy at the tissue's start-of-step temperature and phase,
$`u_{s,0} = f_0\,u_{liq}(T_0) + (1-f_0)\,u_{ice}(T_0)`$, as it does the tissue's own water, and the
balance's surface-water terms are taken relative to that, so the
tissue, its surface water and the canopy air close exactly. Within a step the tissue's balance runs on
the tissue's own heat capacity, and the commit reads the temperature back with the end-of-step surface
water, so the surface water's share of the step's heat is a step behind. Surface water far heavier
than its tissue that evaporates within the step (a falling leaf's, or a stem's at the first rains)
would leave its sensible heat to the tissue alone if it were in the step's capacity; the step's balance
therefore runs on the tissue's own water, and the surface water joins at the commit. A cohort's drip
leaves at the store's own energy, $`u_{s,0}`$, and cost the tissue
nothing; its unloaded ice leaves as ice at the tissue's temperature, and the balance is charged its
difference from $`u_{s,0}`$. Surface water one tissue passes to the other within a
cohort, as the cohort's surface water is re-shared by capacity, leaves the giver at the giver's
enthalpy and reaches the receiver at it, so the giver is charged nothing: a falling leaf hands its
surface water to its wood, and a leaf with almost no area is not charged for it. The fast loop stops a
run whose tissue energies leave out the surface water a cohort holds, since the stored temperatures
then disagree with the energies.

### Surface water of either phase

The surface water is water of either phase, as the ground's water layer is: ice below 0 °C
(`t_3ple`), liquid above it, and on the plateau at `t_3ple` the liquid share $f$ its tissue's energy
gives (eqs. (9)–(10), `tissue_surface_energy`, `tissue_surface_state`). The tissue's own water stays
liquid. A tissue's balance meets the plateau when it heads across `t_3ple` holding the phase the
crossing turns, ice to warm past it or liquid to cool past it. It relaxes exactly along its line until
it reaches `t_3ple`, holds there while the net heat at `t_3ple` melts or freezes its surface water,
$`L_f(1-f_0)\,W_s`$ melting it all and $`L_f f_0\,W_s`$ freezing it all, and relaxes along its other line
once that phase is spent (`tissue_energy_balance`). Each piece is exact, so the step's average offset,
which every reported flux uses, and its endpoint close eq. (7) with the latent heat, which joins the
commit. The cohort keeps the liquid share beside its temperatures, so a step that ends on the plateau
starts the next one there, and a change of mass in the slow step holds it.

The wetted pathway evaporates or sublimates by the phase it holds: its saturation is the liquid's and
the ice's by the liquid share, $`q_{sat} = f_0\,q_{sat,liq} + (1-f_0)\,q_{sat,ice}`$
(`frozen_share_saturation`), and its vapour leaves at the canopy air's $`h_v`$, so ice pays the latent
heat of sublimation through its energy. A moss's cells take in only the liquid.

## One formulation: the tissue relaxes exactly

There is no diagnostic/prognostic mode. The tissue always carries a heat capacity and
`tissue_energy_balance` always relaxes it — **exactly**, because under the Category-0 coefficient
freeze the equation is linear with a known timescale:

```math
\mathrm{cap}\,\frac{dT}{dt}=\mathrm{numer}-\mathrm{denom}\,(T-T_{cas}),\qquad \tau=\frac{\mathrm{cap}}{\mathrm{denom}}
\qquad(3)
```

The step therefore has a closed form, and the kernel uses it rather than discretising it. Two
**different** weights fall out, and both are needed:

```math
x=\frac{\Delta t}{\tau}=\frac{\mathrm{denom}}{a_{\rm store}},\qquad
w_{\rm end}=e^{-x},\qquad
w_{\rm avg}=\frac{1-e^{-x}}{x} \qquad(4)
```

with $`a_{\rm store}=\mathrm{cap}/\Delta t`$. `w_end` weights the old state at the **endpoint** — the
committed temperature. `w_avg` weights it in the **step average** — every flux the canopy air actually
receives:

```math
\Delta T_{\rm end}=(1-w_{\rm end})\,\Delta T_{\rm diag}+w_{\rm end}\,\Delta T_{\rm prev},\qquad
\Delta T_{\rm avg}=(1-w_{\rm avg})\,\Delta T_{\rm diag}+w_{\rm avg}\,\Delta T_{\rm prev} \qquad(5)
```

where $`\Delta T_{\rm prev}`$ is the start-of-step offset. The kernel evaluates eq. (5) on the start-of-step
imbalance $`r=\mathrm{numer}-\mathrm{denom}\,\Delta T_{\rm prev}`$, as
$`\Delta T_{\rm end}=\Delta T_{\rm prev}+w_{\rm avg}\,r/a_{\rm store}`$ and
$`\Delta T_{\rm avg}=\Delta T_{\rm prev}+\frac{1-w_{\rm avg}}{x}\,r/a_{\rm store}`$, which is the same
relaxation written with no division by denom: it holds as denom → 0, where a store with no coupling
warms by $`r\,\Delta t/\mathrm{cap}`$, and it shows that the heat store bounds the step whatever the
coupling. The reported sensible heat and evaporation use $`\Delta T_{\rm avg}`$, and the net radiation
is the two-stream's:

```math
H = h\,\Delta T_{\rm avg}, \qquad
E = \frac{\mathrm{LE}_{ref}+\mathrm{LE}_{slope}\,\Delta T_{\rm avg}}{h_v}, \qquad
R_{net} = A_{sw} + A_{lw} \qquad(6)
```

($E$ per latent pathway; $`Q_{adv}`$ stays out of $`R_{net}`$ because it is an internal soil-to-plant
transfer, not a radiative input at the patch boundary: the soil's `water_heat_out` has already
debited it, and $H$ and $E$ carry it on into the canopy air through $`\Delta T_{\rm avg}`$, so counting
it in $`R_{net}`$ as well would count it twice in the whole-patch ledger). Using one weight for both is
what breaks conservation; pairing them closes the balance identically:

```math
a_{\rm store}\,(\Delta T_{\rm end}-\Delta T_{\rm prev})+\mathrm{denom}\cdot\Delta T_{\rm avg}=\mathrm{numer}
\qquad(7)
```

**"Diagnostic" is this kernel's zero-inertia limit, not a second code path.** As
$`a_{\rm store}\to 0`$ (no heat capacity) $`x\to\infty`$, both weights vanish, and the result is the
pure steady-state balance. As $`a_{\rm store}\to\infty`$ both weights → 1 and the tissue holds its
temperature. Nothing switches; the physics chooses, per cohort, every step, continuously.

### A dry tissue's step response is a line

Each evaluation of the march relaxes every tissue again, from its start-of-step temperature over the
whole step, against that evaluation's canopy air, so within a step the canopy's response is a fixed
function of the canopy-air state. For a tissue that is dry (no wetted share), has no surface water to
melt or freeze, and, for a leaf, transpires the water network's held rate
([soil_plant_water](soil_plant_water.md) §4), that function is a line in the canopy-air temperature
$`T_{cas}`$: the coupling $`\mathrm{denom}=h`$ and $`a_{\rm store}`$ are fixed over the step, and the
forcing $`\mathrm{numer}=A_{sw}+A_{lw}+Q_{adv}-h_v(T_{cas})\,E_{held}`$ is linear in $`T_{cas}`$, the
vapour's enthalpy being $`c_{p,v}\,(T_{cas}-T_{v,0})`$. With $`\Delta T_{\rm prev}=T_0-T_{cas}`$, eq. (5)'s
endpoint and mean offsets then rise with $`T_{cas}`$ at the fixed rates

```math
\frac{d\,\Delta T_{\rm end}}{dT_{cas}}=-1+w_{\rm avg}\,\frac{\mathrm{denom}+d\,\mathrm{numer}/dT_{cas}}{a_{\rm store}},\qquad
\frac{d\,\Delta T_{\rm avg}}{dT_{cas}}=-1+\frac{1-w_{\rm avg}}{x}\,\frac{\mathrm{denom}+d\,\mathrm{numer}/dT_{cas}}{a_{\rm store}}
\qquad(7a)
```

($`d\,\Delta T/dT_{cas}=(d\,\mathrm{numer}/dT_{cas})/\mathrm{denom}`$ for both with no heat store).
`set_tissue_lines` takes each such tissue's lines once a step, when the water network has held the
transpiration: their values at the canopy-air temperature of the step's start, by the relaxation
itself (`relax_segment`), and their slopes. Each evaluation then takes a cohort whose wood and leaf
are on their lines from them, a few multiplications in place of a relaxation (`line_cohort`). A leaf
is the stomatal line only below its dew edge ([leaf_gas_exchange](leaf_gas_exchange.md), "Dew on the
dry leaf"), which moves with the canopy air's humidity, so each evaluation checks it at the line's
mean temperature and relaxes a leaf past it as before. Nothing is approximated: at every evaluation,
under either integrator, the line is the relaxation to round-off. A wetted tissue is no line: its
surface water evaporates at the saturation humidity of the canopy air's temperature, held to its
supply on a curve (`limit_film_pathway`), and it is relaxed at every evaluation.

### The store is ON, and how its capacity is sized

The store is always on: each step's heat capacity is `tissue_hcap_per_dt` (`ed_plant_energy`), filled
per cohort by `tissue_coefficients` in `ed_fast_integ_frozen`. The capacity splits its two
halves across **different** masses, which is a physical distinction and not a detail:

- **dry tissue → ALL the wood**, at the dry specific heat. Heartwood is dead structure but still
  stores sensible heat, and a sapwood fraction defined on the bole under-counts branch wood, which is
  thin enough to be thermally active throughout.
- **water → the water network's whole wood store.** The network's wood store is the sapwood **plus
  the fine roots**, with one prognostic water mass $`W_{wood}`$ ([plant_hydraulics](plant_hydraulics.md)
  §1). The network moves all of that water at the wood's temperature
  ([soil_plant_water](soil_plant_water.md) eqs. (4)–(5)), so the heat capacity counts all of it, the
  fine roots' share included; heartwood holds none, which is what makes it heartwood. A store that
  drains through a dry season holds less heat.

Per unit ground area, with $B$ the dry biomass (carbon × 2 × $`n_{plant}`$):

```math
\mathrm{cap}_{wood} = c_{wood}\,B_{wood} + c_{liq}\,n_{plant}\,W_{wood}, \qquad
\mathrm{cap}_{leaf} = c_{leaf}\,B_{leaf} + c_{liq}\,n_{plant}\,W_{leaf} \qquad(8)
```

with $`c_{wood}`$ = 1217 J kg⁻¹ K⁻¹, ED2's specific heat of **dry** wood at 15 °C
(`tissue_c_wood_dry`; 103.1 + 3.867 T), $`c_{leaf}`$ = 3200 J kg⁻¹ K⁻¹ for dry leaf (`tissue_c_leaf`;
both in `ed_constants`), $`W_{wood}`$ the wood store's water per plant and $`W_{leaf}`$ the leaf's
internal water, both from the water network. Fresh wood's specific heat (about 2700 J kg⁻¹ K⁻¹ at
100 % moisture) is not used: the water is counted on its own, so a fresh-wood value would count it
twice. The fast loop and the state layer's `cohort_tissue_heat_capacity` build the capacity the same
way, so the fusion weights and the slow ledger use the same capacity. Each tissue's water includes the
surface water it carries, in the cohort's capacity and energy; a step's balance runs on the tissue's
own water (The canopy's surface water, above).

The wood's area and its sapwood come from stem-size allometries (`ed_allometry_lib`; each PFT's
`[allometry]` `wai_b1/b2`, `sapwood_area_b1/b2`), with $D$ the diameter [cm]. The wood area index is
$`\mathrm{WAI} = n_{plant}\,b_1\,D^{b_2}`$ (`diameter_to_wai`), and the sapwood is the share
$`f_{sap} = \min\big(1,\ b_{1SA}\,D^{b_{2SA}}/(\tfrac{\pi}{4} D^2)\big)`$ of the basal area
(`sapwood_fraction`), capped at one because a small stem is sapwood throughout. WAI follows the stem
rather than the leaf area on purpose: a wood area proportional to LAI would make
$`\tau_{wood}`$ (wood mass over wood area) nearly independent of size and far too short, and
would mis-scale the wood's boundary layer, longwave emission and sensible-heat coefficient, which all
take WAI (eq. (1)).

Sized this way, with a saturated store (`wood_water_sat` = 1 kg per kg of carbon),
$`\tau_{wood}`$ is of order 600–760 s and $`w_{end}`$ about 0.22–0.31 at `dt_fast = 900 s`: wood carries
genuine memory.

**Most of the wood's capacity is the sapwood and its water**: dry wood holds 1217 J kg⁻¹ K⁻¹ against
water's 4186, so the heartwood adds little. And because `w_end` is small for wood while `w_avg` is
not, **the store's effect lives in the FLUXES, not in the temperature**: "the wood barely lags" does
not imply "the wood barely matters", and comparing tissue temperatures alone makes the store look
negligible.

At night the store keeps the canopy air warmer, since leaf and wood carry a heat capacity comparable to
the canopy air's and pass their stored heat to it as they cool; it also absorbs part of the
net-longwave cooling signal. A test that thresholds nighttime cooling is therefore pinned against the
store-on control (`test_fast_driver`).

**Why not backward Euler.** BE is the $`w_{\rm end}=w_{\rm avg}=1/(1+x)`$ approximation. A leaf at
the default `dt_fast` has $`x`$ of order 100: the exact endpoint weight $`e^{-x}`$ is negligible, against
BE's $`1/(1+x)`$ of about 0.01, and an SDIRK2 tableau gives a small negative weight — a sign-alternating
artificial memory for a mode whose true memory is nil. Under BE the prognostic tissue's only measurable effect would be the
discretisation's own artefact.

Note `denom` **excludes** $`a_{\rm store}`$: it is the coupling conductance — a property of the
tissue's surroundings, not of its own inertia. Since $`a_{\rm store}=\mathrm{cap}/\Delta t`$, the
ratio $`\mathrm{denom}/a_{\rm store}`$ is $`\Delta t/\tau`$ and the step size cancels, so the kernel
needs no `dt` argument and stays a pure tendency-safe routine.

### What the timescales actually are

$`\tau_{\rm leaf}\approx 12`$–20 s, and — a useful result — it is **LAI-independent**: `cap` and
`denom` both scale with LAI, so every leaf cohort shares one τ and there is no per-cohort structure to
resolve. A leaf is genuinely at equilibrium at any `dt_fast` the model runs at.

Wood is different. The allometric sizing above gives $`\tau_{\rm wood}\approx 600`$–760 s with a
saturated store, less as it drains; a physical estimate (branch wood plus the bole's diurnal damping
depth) is ≈1300 s for branches and ≈3690 s for boles — so wood memory at `dt_fast = 900 s` is real,
not negligible. Wood is also treated as
**internally isothermal**, a deliberate simplification: Bi ≈ 7.45 for a bole skin against the Bi ≪ 0.1
lumped capacitance needs, so real wood is a diffusion problem with no single τ. That is a limitation of
the one-node wood store, not of the integrator.

## The tissue's energy is its state

Each cohort carries the internal energy of its leaves and of its wood, `leaf_energy` and `wood_energy`
[J per plant], and their temperatures are derived from them. The energy is counted in the soil's
datum, `temp_to_internal_energy` with the water liquid (`tissue_temp_to_energy`), which is the datum of every other store and of
every water flow:

```math
E = D\,T + W\,c_{liq}\,(T - T_{sc}) + W_s\left[f\,c_{liq}\,(T - T_{sc}) + (1-f)\,c_{ice}\,T\right] \qquad(9)
```

```math
T = \frac{E + (W + W_s)\,c_{liq}\,T_{sc}}{D + (W + W_s)\,c_{liq}} \qquad(10)
```

with $D$ the dry heat capacity, $W$ the tissue's water and $`W_s`$ its surface water of liquid share
$f$, per plant, and $`T_{sc}`$ `tsupercool_liq`; $`dE/dT`$ at fixed water is eq. (8)'s capacity
(`tissue_temp_to_energy`, `tissue_energy_to_temp`). Eq. (10) is the liquid line, for an energy at or
above the tissue's at `t_3ple` with its surface water liquid; below it the surface water is on its
plateau, at `t_3ple` with the liquid share the energy leaves, or frozen, on the ice line below
(Surface water of either phase, above). The water stays liquid at any temperature: a live tissue is taken not to
freeze, so a tissue below 0 °C is supercooled liquid. Water that comes or goes at the tissue's
temperature carries
$`u_{liq}(T)=c_{liq}(T-T_{sc})`$ with it, which leaves the temperature where it was.

**In the fast step.** The kernel relaxes each tissue in temperature, at the heat capacity held over the
step (eqs. (3)–(7)). The commit (`commit_tissue_energy`) then adds two things to the energy: the heat
the tissue relaxed through, $`\mathrm{cap}_0(\bar T-T_0)`$, with $`\bar T`$ the march's time-average; and
the enthalpy its own water gained ([soil_plant_water](soil_plant_water.md) eq. (5)). It takes the
temperature from that energy, eq. (10), with the water the tissue holds at the end of the step. The
water gained is thereby mixed in at the start-of-step temperature it was valued at,
$`T_{end}=(\mathrm{cap}_0\,\bar T+\Delta W\,c_{liq}\,T_0)/\mathrm{cap}_1`$. The next step starts from
that energy, and the whole-patch ledger counts the tissue store as the sum of the energies.

**In the slow step.** Matter that a slow operator adds or removes does so at its tissue's temperature.
That covers tissue grown or shed, and water taken into new leaves, shed to the ground, or held above a
store's capacity. The operator changes the mass and holds the temperature (`hold_cohort_tissue_temps`),
so the energy changes by the matter's heat, which the slow ledger declares.

- **Fusion** sums the energies, nplant-weighted per plant like the tissue water. The merged tissue's
  temperature follows from the merged masses, so a fusion conserves the tissue energy exactly.
- **A split** keeps the parent's temperatures in both daughters.
- **A leafless crown** holds no energy and takes its wood's temperature.

As the fast loop reads each cohort, it checks that the stored temperatures are the ones the energies
give.

**Why energy, and in this datum.** Valuing the tissue in the same datum as the water that crosses it
makes the tissue store a quantity the model can add up across steps, fusions and splits. Valued
instead as capacity × temperature, it sits $`W c_{liq} T_{sc}`$ (about 2.4×10⁵ J per kg of water) away
from the water's datum. The store a step ends with is then not the one the next step begins with: it
is re-valued by $`\Delta W c_{liq}(T_1-T_0+T_{sc})`$ each step, large when wet soil refills dry wood.

---

## Buried tissue

A snow pack buries the share $`b = 1 - e`$ of a cohort's crown that lies below its depth, $`e`$ its exposed share
(`crown_exposed_fraction`, [canopy_aerodynamics](canopy_aerodynamics.md)). The exposed share exchanges with the
canopy air through its leaf and wood area, which carry $`e`$, and its balance above runs on $`e`$ of the tissue's
heat capacity over the step. The buried share takes the temperature of the snow around it: its heat capacity
$`b\,C`$ (its dry matter and its water) and its heat at its start temperature join the pack's bottom layer's node in the
ground's stack as a dry heat capacity ([ground_surface_layers](ground_surface_layers.md) §6), so the node and the buried tissue
relax together to one temperature over the step. The heat the buried tissue gains,
$`Q_b = C_b T_w - \sum b\,C\,T^n`$ with $`C_b = \sum b\,C`$ over the cohorts, leaves the water layer's own store
and reaches each cohort's tissues as $`b\,C\,(\bar T - T^n)`$, with $`\bar T = (Q_b + \sum b\,C\,T^n)/C_b`$ the
temperature the march's integral of $`Q_b`$ brings the buried tissue to (`buried_tissue_store`,
`commit_tissue_energy`): a matched pair. The heat the water reaching a cohort brings beyond its own, its sapflow's
and its surface water's capture (`tissue_water_heat`, eq. (1)'s advected term), splits by the same shares: the
exposed share's balance takes $`e`$ of it, and the buried share's store $`b`$ of it at the commit. Given whole to
the exposed balance, the heat of the water reaching a cohort buried whole, whose balance has neither area nor heat
capacity, would be lost. Where the snow is a film, no node holds the buried tissue,
and its share keeps its heat and its share of the water's.

## Prognostic state

| Store | Type | Prognostic variable(s) | Diagnosed |
|---|---|---|---|
| Leaf / wood tissue | `cohort_block` (per plant); `fast_dynamic_state_t` (per m² of ground) | `leaf_energy`, `wood_energy` [J plant⁻¹], eq. (9) | `leaf_temp`, `wood_temp` [K], eq. (10); the surface water's liquid share `leaf_surf_fliq`, `wood_surf_fliq` [-], kept beside them |

## Code map

| Concept | Routine |
|---|---|
| leaf/wood balance + exact exponential relaxation, eqs. (1), (3)–(7) | `ed_plant_energy`: `tissue_energy_balance` |
| coefficients $h$, $g$ | `sensible_heat_coeff`, `leaf_transp_coeff`, `leaf_surface_evap_coeff` |
| a latent pathway, eq. (2) | `latent_pathway` (`latent_pathway_t`) |
| every cohort's wood and leaf at one canopy-air state | `canopy_tissue_energy` |
| a dry tissue's step response as a line in the canopy-air temperature, eq. (7a) | `set_tissue_lines` (`tissue_line_t`), read by `line_cohort` |
| tissue heat capacity, eq. (8), and $`a_{\rm store}`$ | `tissue_hcap_per_dt`, per cohort in `ed_fast_integ_frozen`'s `tissue_coefficients`; the dry part `derive_cohort_terms` (`ed_fast_state`) |
| tissue energy and temperature, eqs. (9)–(10) | `ed_therm_lib`: `tissue_temp_to_energy`, `tissue_energy_to_temp`; with its surface water of either phase `tissue_surface_energy`, `tissue_surface_state`, `surface_water_energy` |
| the wetted pathway's saturation over liquid and ice | `ed_plant_energy`: `frozen_share_saturation` |
| the fast step's energy commit | `ed_plant_energy`: `commit_tissue_energy` |
| a cohort's temperatures from its energies; holding them through a change of mass | `ed_cohort_state_vars`: `cohort_tissue_temps`, `set_cohort_tissue_temps`, `hold_cohort_tissue_temps` |
| ground surface (the snow/bare blend) and skin fluxes | `ed_surface`: `ground_surface_exchange`, `ground_surface_fluxes` |
| canopy interception, rain and snow, and unloading | `ed_canopy_water`: `intercept_cohort`, swept over the cohorts by `canopy_interception`; `check_surface_water` (the end-of-step floor check); the limit on the wet pathway, `limit_film_pathway` in `ed_plant_energy`, from `supply_limit` in `ed_numerics` |

## References
- Deardorff, J. W. (1978). Efficient prediction of ground surface temperature and moisture, with inclusion of a layer of vegetation. *Journal of Geophysical Research*, 83(C4), 1889–1903. doi:10.1029/JC083iC04p01889 — the wetted fraction's 2/3 power.
- ED2 `../ED2/ED/src/dynamics/rk4_derivs.f90` — the leaf/wood energy budget in the reference model.
- Lawrence, D. et al. (2018), *Technical Description of version 5.0 of the Community Land Model (CLM)*, NCAR, §2.7 — the canopy's snow: its capture (eq. 2.7.5), its storage of 6 kg m⁻² per unit of leaf and stem area (eq. 2.7.13), its cover's 0.15 power (eqs. 2.7.25–2.7.26) and its unloading by the wind.
- Pomeroy, J. W., Gray, D. M., Shook, K. R., Toth, B., Essery, R. L. H., Pietroniro, A. & Hedstrom, N. (1998). An evaluation of snow accumulation and ablation processes for land surface modelling. *Hydrological Processes*, 12(15), 2339–2367. doi:10.1002/(SICI)1099-1085(199812)12:15<2339::AID-HYP800>3.0.CO;2-L — the canopy's snow storage CLM5 takes.
- Roesch, A., Wild, M., Gilgen, H. & Ohmura, A. (2001). A new snow cover fraction parametrization for the ECHAM4 GCM. *Climate Dynamics*, 17(12), 933–946. doi:10.1007/s003820100153 — the wind's unloading of the canopy's snow, its run of 1.56×10⁵ m (as ECHAM5 takes it, Roeckner et al. 2003, MPI report 349, eq. 6.11).
