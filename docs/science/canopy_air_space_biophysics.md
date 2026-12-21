# Canopy-air-space biophysics

The **canopy air space (CAS)** is the well-mixed box of air in and just above the canopy. It is the
shared reservoir of the fast loop: every surface store (leaf, wood, ground, snow) exchanges heat, water
vapour and CO₂ with it, and it vents to the free atmosphere. This page gives the box, its three
prognostic variables (the enthalpy and the water vapour per kilogram of dry air, and the CO₂ mixing
ratio), the equation that advances each of them, and how the canopy air is set at the start of a run.

Each variable changes by the sum of its surface sources and an exchange with the atmosphere that
uses the conductance from the aerodynamics kernel ([canopy_aerodynamics](canopy_aerodynamics.md)). The
page is one of the per-store pages under [coupled_biophysics](coupled_biophysics.md), which describes
the two cross-cutting principles (prognostic internal energy; closed-budget discipline) and how the
stores are woven together each `dt_fast`.

---

## The canopy air's three variables

The CAS is a well-mixed box of air of depth $D_{can}$. **Its state is counted per kilogram of dry
air**, and the box holds a dry-air mass per ground area $`M_d=\rho_d\,D_{can}`$ [kg dry air m⁻²].
Here $`\rho_d = (P-e)/(R_d\,T)`$ is the density of the canopy air's dry air: the dry air's partial
pressure at the canopy air's temperature, with the pressure of the canopy's top
([forcing](forcing.md) eq. (15)), taken at the start of each fast step. The leaves and the ground use
that same pressure, though the ground sits deeper and its true pressure is higher
([forcing](forcing.md) §8, "One pressure for the whole patch").

The three variables are

- the **mixing ratio** $r$ [kg vapour (kg dry air)⁻¹];
- the **enthalpy per kilogram of dry air**, $`h = c_{p,d}\,T + r\,c_{p,v}\,(T - T_{sc,v})`$,
  in J (kg dry air)⁻¹: the dry air's own enthalpy plus that of the vapour it carries;
- the **CO₂ mixing ratio** [µmol (mol dry air)⁻¹].

Dry air is the natural unit because the surfaces exchange water and CO₂ with the box but no dry air.
Evaporation adds vapour to the box's dry air; it does not replace air that was there. A box counted per
kilogram of moist air at a fixed moist mass would have to push out as much air as the vapour it takes
in, and that displaced air carries enthalpy ($`E\,c_{p,d}\,T`$, about 8 W m⁻² at 3 mm d⁻¹ of
evaporation) out of the box; counted per kilogram of dry air, there is no such term to carry. The
specific humidity is $`q = r/(1+r)`$, and the enthalpy per kilogram of moist air is $`h/(1+r)`$: both
forms describe the same air.

**$D_{can}$ is the tallest cohort's height plus a freeboard** (`[aerodynamics].canopy_freeboard`,
default 5 m, floored by `min_canopy_depth`). The CAS is the well-mixed layer the canopy exchanges with,
which extends above the crowns; it is not the canopy volume. The depth is per-patch state owned by the
slow dynamics (`refresh_canopy_depth`), recomputed after growth, mortality, recruitment, fusion and
disturbance have settled, so the fast loop sees a constant box across every sub-step of a day.

Resizing the box is an open-control-volume operation. Growing the canopy does not create air; it
entrains air from just above at essentially the canopy-air state. The **intensive** state (enthalpy
and vapour per kilogram of dry air, CO₂ mixing ratio) therefore carries over unchanged, the extensive content
changes, and `cas_set_depth` reports that exchange. Conserving total energy instead, by rescaling
`can_enthalpy` by the dry-air mass ratio, would cool the canopy air simply because the trees grew.

$`M_d`$ sets the canopy air's heat capacity, so it sets how fast the CAS responds: a 1 m regenerating
gap and a 35 m tropical canopy need very different boxes. It also damps the ventilation feedback
described in [canopy_aerodynamics](canopy_aerodynamics.md) §2. That feedback does not bound `dt_fast`,
because the surface layer is solved again at every integrator stage; the stand that tests a lagged
feedback hardest is a mid-height canopy ([numerical_scheme](numerical_scheme.md) §5a′).

All three variables are advanced by the shared box kernel `cas_box_step_implicit` /
`cas_box_time_deriv` (`ed_canopy_air_space`), which is implicit in the atmosphere exchange. Each
obeys

```math
\mathcal{C}\,\frac{dX}{dt} = F_{surf} + g_{atm}\,(X_{atm}-X) \qquad(1)
```

with capacity $\mathcal{C}$, summed surface source $F_{surf}$ and atmosphere↔CAS conductance $g_{atm}$.
For the mixing ratio and the enthalpy the capacity is the dry-air mass and the conductance a dry-air
mass flux, $`G_d=\rho_d\,u_*\,f`$ [kg dry air m⁻² s⁻¹], with $f$ the profile factor of
[canopy_aerodynamics](canopy_aerodynamics.md) eq. (6):

```math
M_d\,\frac{dr}{dt} = E + G_d\,(r_{atm}-r), \qquad
M_d\,\frac{dh}{dt} = S_H + G_d\,(h_{atm}-h)
```

$E$ is the vapour the surfaces give the box, and $`S_H`$ the enthalpy they give it: their sensible heat
and the enthalpy of that vapour. The air above is counted the same way, $`r_{atm}=q_{atm}/(1-q_{atm})`$
and $`h_{atm}=c_{p,d}\,\theta_{atm}+r_{atm}\,c_{p,v}\,(\theta_{atm}-T_{sc,v})`$. The exchange is
the turbulent mixing of parcels with equal dry-air mass, so it moves no net dry air.

**What the exchange carries.** The enthalpy the box exports splits exactly, with no remainder, into a
sensible flux and the enthalpy of the vapour it exports:

```math
G_d\,(h-h_{atm}) = \underbrace{G_d\,\big(c_{p,d}+r_{atm}\,c_{p,v}\big)\,(T_{cas}-\theta_{atm})}_{H}
 \;+\; \underbrace{G_d\,(r-r_{atm})}_{E_x}\;c_{p,v}\,(T_{cas}-T_{sc,v}) \qquad(1a)
```

The first term is the **reported sensible heat flux** H: the heat that warms the exchanged air from the
temperature above to the canopy air's. The second is the net vapour export $`E_x`$ at the vapour's
enthalpy at the canopy air's temperature, which holds the reported latent heat $`\lambda E_x`$ and the
liquid enthalpy of that water ([diagnostics](diagnostics.md) §4). The model computes each of the two
terms directly (`cas_atm_export`) and checks every fast step that they and the drainage's enthalpy add
up to the enthalpy the column exported (the `outflow_split` budget, [conservation](conservation.md)).
In a steady box whose sources' vapour arrives at the canopy air's temperature, H is the surfaces'
sensible heat and $`E_x`$ their evaporation; vapour that arrives warmer than the canopy air adds
$`E\,c_{p,v}\,(T_{source}-T_{cas})`$ to H, the heat it gives up as it cools to the canopy air.

Under ESDIRK2 the atmospheric term is implicit in the box commit, which keeps the update L-stable (the
exchange is the stiff coupling), and the surface sources come out of the stage's Newton solve; RK45
integrates eq. (1) explicitly. For the enthalpy $h$:

```math
h^{n+1} = \frac{M_d\,h^n + \Delta t\,(S_H + G_d\,h_{atm})}{M_d + \Delta t\,G_d},
\qquad
\text{resid} = M_d\,(h^{n+1}-h^n) - \Delta t\big(S_H+G_d\,(h_{atm}-h^{n+1})\big) = 0 \qquad(2)
```

The **mixing ratio** follows the same form (heat and vapour share one roughness length, so they share
$`G_d`$). The **CO₂** differs only in units. CO₂ is a molar mixing ratio in dry air, so its capacity is
the same dry air counted in moles, $`M_d/M_{dry}`$ [mol m⁻²], and its conductance $`G_d/M_{dry}`$
[mol m⁻² s⁻¹], with $`M_{dry}`$ the dry air's molar mass. Its biotic source is
$`F_{bio}=R_a+R_h-\mathrm{GPP}`$ (net ecosystem exchange), assembled once per `dt_fast` by
`build_frozen` (`ed_fast_integ_frozen`) from four terms:

- the aggregated cohort GPP and leaf respiration ($`\times`$ LAI);
- the stem and root maintenance respiration ($`\times n_{plant}`$);
- the growth respiration the slow step charges on the growth it built, handed down as the
  rate `slow_co2_rate`;
- the heterotrophic soil flux (see [soil_biophysics](soil_biophysics.md#soil-heterotrophic-respiration)).

The CAS temperature is diagnosed from $(h^{n+1},r^{n+1})$ at each step by inverting the enthalpy
$`h = c_{p,d}\,T + r\,c_{p,v}\,(T - T_{sc,v})`$ (`cas_temp_to_enthalpy`,
`cas_enthalpy_to_temp`). Dry air is counted from 0 K, and vapour sits in the energy datum every store
shares, in which ice at 0 K holds no energy, so a vapour flux carries its latent heat with it. The latent heat is that datum's difference between the vapour and its source (`latent_heat_vap`; Kirchhoff's law). Liquid, supercooled or not, vaporizes with $`L_v(T) = L_{v,3ple} + (c_{p,v} - c_{p,l})\,(T - T_{3ple})`$ and ice sublimes with $`L_s(T) = L_f + L_{v,3ple} + (c_{p,v} - c_{p,i})\,(T - T_{3ple})`$. A mixture takes their average weighted by $`f_{liq}`$, the liquid share of the water that vaporizes: $`f_{liq}\,L_v + (1 - f_{liq})\,L_s`$. The reported latent heat flux takes as ice the vapour each of the ground's stores gave from its frozen share at the step's end (the snow pack's top layer's, each porous layer's and the top soil layer's), and the rest as liquid. The heat a kilogram takes depends on the temperature it leaves at, and enthalpy closes; $`L_{v,3ple}`$ is the constant `latent_heat_vap_3ple`. The saturation vapour pressure is built on these same $`L_v(T)`$ and $`L_s(T)`$ ([ground surface layers](ground_surface_layers.md) eq. (19)), so its slope with temperature (eq. (20)) is the Clausius–Clapeyron equation with the heat a vapour flux carries. All three
variables share $`u_*`$ and the profile factor, which keeps them on one turbulence basis; CO₂ without
the profile factor would be over-coupled to the free atmosphere and lose its nocturnal build-up (see
[canopy_aerodynamics](canopy_aerodynamics.md) eq. (6)).

**The canopy air's heat capacity.** At a fixed mixing ratio the enthalpy rises with temperature at
$`c_p(r) = \partial h/\partial T\,|_r = c_{p,d} + r\,c_{p,v}`$ per kilogram of dry air
(`cas_heat_capacity`), 3.2 % above the dry air's $`c_{p,d}`$ at 17 g kg⁻¹. Per kilogram of moist air
the same air's heat capacity is $`c_{p,cas} = (1-q)\,c_{p,d} + q\,c_{p,v}`$
(`moist_air_heat_capacity`), and the two give one heat capacity per volume:
$`\rho_d\,c_p(r) = \rho\,c_{p,cas}`$, with $\rho$ the moist air's density. That product is the
$`\rho\,c_p`$ of every sensible flux into the canopy air: the leaves' and the wood's
([vegetation_energy_dynamics](vegetation_energy_dynamics.md) eq. (1)), the bare ground's and the
snow's. Each is a conductance times $`\rho\,c_{p,cas}\,\Delta T`$, so the heat a flux carries per
kelvin of difference is what the canopy air's enthalpy gains per kelvin at its own humidity. The
reported H to the atmosphere takes the heat capacity at the mixing ratio of the air above, eq. (1a).
Like the densities, the surfaces' heat capacity is taken at the canopy air's state at the start of each
fast step and held for the step.

**The surfaces read the specific humidity.** Evaporation, transpiration, dew and sublimation are driven
by differences of specific humidity, $`\rho\,g\,(q_{sat}-q)`$, with the moist air's density. The
canopy air's mixing ratio is converted, $`q=r/(1+r)`$, where those kernels read it: at the start of the
step (for the densities and the stability of the surface layer) and at every evaluation of the
surfaces' fluxes. The vapour they return enters the box's balance as it is, a mass of water per ground
area and time.

Air that becomes supersaturated condenses through a smooth sink,
$`\mathrm{d}r/\mathrm{d}t=-(r-r_{sat})/\tau`$ with $\tau=300$ s (`cas_condensation`), where
$`r_{sat}`$ is the saturation mixing ratio. The condensate leaves as liquid at the air's temperature
and takes only its liquid enthalpy; the latent heat stays in the air. The driver adds this sink, like
the snow sublimation, to the source before the box is stepped.

The box has two forms, one for each integrator. `cas_box_step_implicit` is the backward-Euler box
commit of each ESDIRK2 stage (`ed_fast_integ_stage`); `cas_box_time_deriv` is the explicit
right-hand side the RK45 stepper integrates (`canopy_air_tendency`, `ed_fast_integ_derivs`). Both take one
record, `cas_env_t`, with the pre-assembled sources and the dry-air mass, conductances and atmospheric
boundary conditions. Any scheme-specific adjustment is folded into the source by the driver, so the box
math is shared by both schemes.

### The dry-air mass between steps

Each fast step takes the dry-air mass $`M_d`$ at its start and holds it through the step, so each
step's budgets close at its own mass. Between two steps it moves: the dry air's density follows the
canopy air's temperature, humidity and pressure every step, and the slow step resizes the depth once a
day. The box is open, so its state carries over and its content changes: air leaves or enters at the
canopy air's own state. That change is booked at the next step's start as a budget term,

```math
\Delta S_X = \big(\mathcal{C}^{\,n} - \mathcal{C}^{\,n-1}\big)\,X^{n} \qquad(3)
```

with $\mathcal{C}$ the capacity ($`M_d`$ for the enthalpy and the mixing ratio, $`M_d/M_{dry}`$ for the
CO₂) and $`X^n`$ the canopy air's state at the step's start (`cas_capacity_change`). The patch keeps the
last step's dry-air mass, in its state file too. A step with none to compare against books nothing: the
first after a start, the first after a restart from a state file that lacks it, and a fused patch
whose parts did not both have it. The output reports the term as `mean_budget_cas_cap_energy_py`,
`_water_py` and `_co2_py`, and per patch `_pa` ([diagnostics](diagnostics.md) §4, The budgets).

It is a budget term, not a flux: the reported H, LE and NEE leave it out. The step's storage, the
capacity times the change of state, is the storage a flux tower counts; this term makes the stored
amounts add up across steps. Its energy part also depends on the enthalpy's datum. Dry air counts
from 0 K, and at a fixed pressure of dry air a box of fixed depth holds the same dry-air enthalpy at
any temperature ($`\rho_d\,c_{p,d}\,T = (P-e)\,c_{p,d}/R_d`$), so the term nearly cancels the step's
sensible storage. The slow ledger values the canopy air at its own fixed dry-air density,
`rho_dry_air_ref`, and declares the depth change there ([conservation](conservation.md) §2, §3).

---

## Prognostic state

| Store | Type | Prognostic variable(s) | Diagnosed |
|---|---|---|---|
| Canopy air space | `cas_state_t` | `can_enthalpy`, `can_mixr`, `can_co2` | `can_temp`; the last step's dry-air mass, eq. (3) |

### The start

A bare-ground or census start puts the canopy air at the air above it. Setup stores a placeholder as
it lays the patches out, so the store is never unset: the reference climate (288 K, 0.008 kg kg⁻¹) and
the run's constant CO₂ (`[forcing].co2_const`). The fast loop's first window then sets each patch's
canopy air from its site's first sub-step sample, after the site's terrain correction: the air
temperature, the humidity (as a mixing ratio) and the CO₂, with the enthalpy computed from them. Each cohort's tissues are
held at that temperature and keep their water. The run then marches from that state. Without forcing,
the first sample is the reference climate, so the canopy air stays at the placeholder.

A restart keeps the canopy air its state file holds, which is the evolved state of the run that
wrote it. A state file written before the canopy air was counted per kilogram of dry air
(`state_format` 1) holds the specific humidity $q$ and the enthalpy $H$ per kilogram of moist air; it
is read as the same air, $`r=q/(1-q)`$ and $`h=H\,(1+r)`$, at the same temperature.

## Code map

| Concept | Routine |
|---|---|
| the canopy air's enthalpy, mixing ratio and CO₂ (two-form box), eqs. (1)–(2) | `ed_canopy_air_space`: `cas_box_step_implicit`, `cas_box_time_deriv` |
| what the box reads: dry-air mass, conductances, the atmosphere, the sources | `ed_canopy_air_space`: `cas_env_t` |
| the reported H and the exported vapour's enthalpy, eq. (1a) | `ed_canopy_air_space`: `cas_atm_export`; checked by the `outflow_split` budget (`update_dynamic_state`, `ed_fast_integ_update`) |
| dry-air mass $`M_d`$, and what a dry-air mass holds | `ed_patch_state_vars`: `cas_dry_air_mass` (the frozen build and the slow ledger), `cas_content` (`cas_set_depth`, `cas_capacity_change`) |
| conductances, eq. (6) of canopy_aerodynamics | `ed_canopy_aerodynamics`: `cas_atm_conductances`, `canopy_air_conductances` |
| condensation sink | `ed_canopy_air_space`: `cas_condensation` |
| temperature ↔ enthalpy, $r$ ↔ $q$, dry-air density | `ed_therm_lib`: `cas_temp_to_enthalpy`, `cas_enthalpy_to_temp`, `cas_heat_capacity`, `mixing_ratio_to_specific_humidity`, `specific_humidity_to_mixing_ratio`, `sat_mixing_ratio`, `dry_air_density`, `latent_heat_vap` |
| biotic CO₂ source $`F_{bio}`$ | `ed_fast_integ_frozen`: `build_frozen` |
| CAS depth and open-volume exchange | `refresh_canopy_depth` (`ed_slow_update`), `cas_set_depth` (`ed_patch_state_vars`) |
| the content change between steps, eq. (3) | `ed_patch_state_vars`: `cas_capacity_change`, called by `build_frozen`; the dry-air mass kept by `update_dynamic_state` (`ed_fast_integ_update`) |
| the start's canopy air | `seed_patch_stores` (`ed_init_bare_ground`, the placeholder); `seed_start_canopy_air` (`ed_fast_state`), called by `fast_dynamics` at the first window; both fill the box with `set_cas_air` (`ed_patch_state_vars`) |

## References

- ED2 `../ED2/ED/src/dynamics/canopy_struct_dynamics.f90`: the canopy-air budget in the reference model.
