# Canopy aerodynamics

How ED-MORE computes the turbulent transfer that couples the canopy air space (CAS) to the free
atmosphere above and to the leaf, wood and ground surfaces inside it. The page gives the roughness
geometry, the Monin–Obukhov surface layer, the conductances of the canopy air's three variables, the
ground conductance, the in-canopy wind and the leaf and wood boundary layers.

The kernel is a pure function of the free-atmosphere forcing, the CAS state and the canopy geometry. It
produces every turbulence quantity the other fast-loop kernels take as input: the friction velocity
$`u_*`$; the scalar profile factors that set the atmosphere↔CAS conductances of enthalpy, humidity and
CO₂; the per-cohort in-canopy wind and leaf and wood boundary-layer conductances; and the ground↔CAS
conductance. Like ED2's `canopy_turbulence8`, it carries no integrated state and is recomputed from the
current CAS and vegetation state. The physics combines ED2 and CLM: CLM5's four-range Monin–Obukhov
surface layer, ED2's Nusselt coefficients with forced and free convection combined as Churchill (1977)
(eq. (11)), the wind through the canopy's drag after Massman (1997) as ED2 takes it, and a CLM4-like ground conductance.

Symbols: $`u_*`$ = friction velocity; $\zeta = z/L$ = Monin–Obukhov stability parameter ($L$ = Obukhov
length); $`z_{0m}, z_{0h}, z_{0q}`$ = roughness lengths for momentum, heat and vapour; $d$ = displacement
height; $`\kappa`$ = von Karman constant; $`\Psi_m,\Psi_h`$ = integrated stability functions;
$`\mathrm{Rib}`$ = bulk Richardson number; temp1 and temp2 = the scalar transfer factors for heat and for
vapour and CO₂ (CLM's names; `heat_transfer_factor` and `vapour_transfer_factor` in `aero_out_t`).
Everything is per unit ground area. All routines are `pure` and write per-cohort outputs into
caller-owned arrays.

## 1. Roughness, displacement, and the reference geometry

The canopy's roughness length $`z_{0m}`$ and displacement height $d$ come from its drag (§5, eqs. (12)–(15);
`canopy_flow_geometry`): each cohort's drag coefficient times its leaf and wood area, spread over its crown,
sets the stress ratio $`\beta=u_*/u_h`$, and the wind profile it gives sets $d$ and $`z_{0m}`$. They are
set once per forcing window, from the cohorts' exposed areas and the pack at the window's start. The
canopy stands on a **bed**: the pack's top, so a pack that buries the canopy's crowns lifts the displacement
height to the pack's top and leaves the ground's roughness over it. The ground's roughness length $`z_{0g}`$ is the
pack's, `snow_rough`, the litter's, `litter_roughness`, and the soil's, `soil_rough`, by their exposed shares
of the ground at the window's start, in their logarithms, which is the roughness a surface of patches of
several roughnesses has (a log profile averages the logarithms; Mason 1988). The height of the canopy is its tallest drag-bearing top,
at least $`z_{0g}\,e^{\kappa/c_1}`$ above the bed, so a patch without cohorts has $`z_{0m}=z_{0g}\,e^{\psi_h}`$
(1.21 $`z_{0g}`$) and $d$ at the bed. The pack is distinct from the water layer's cover of the ground
([ground_surface_layers](ground_surface_layers.md) eq. (11)), which the cover above uses. The height
above the displacement, $`z_{ldis}=\max(z_{ref}-d,\,2z_{0m})`$, is the surface-layer thickness the
Monin–Obukhov solve integrates over. The CAS depth is
$`\max(\text{min\_canopy\_depth},\,h+\text{canopy\_freeboard})`$, the tallest cohort plus a freeboard
([canopy_air_space_biophysics](canopy_air_space_biophysics.md)); it sets the CAS air mass per ground
area and hence the storage capacity of each of its three variables.

### Snow on the canopy

A pack deep enough to reach a cohort's crown buries part of it. Each cohort's leaves and wood are
spread evenly over its crown, from its base, `crown_base_fraction` of the height, to its top; while a
pack lies on the plant it bends the top down by `snow_bending` of the height (`[allometry]`, per PFT).
The share of the crown above the pack is

```math
f_{exp} = \min\!\left(1,\ \max\!\left(0,\ \frac{h' - z_{snow}}{h' - c\,h'}\right)\right), \qquad h' = h\,(1 - b) \qquad(1b)
```

with $`c`$ the crown base fraction and $`b`$ the bending (`crown_exposed_fraction`), 1 with no pack or a
pack below the crown. The exposed share is the drag the crown carries (§5), over the pack's top. The leaves and wood under the pack leave the canopy for the window: the
cohort's LAI and WAI become their exposed shares, so the two-stream, the gas exchange, the
transpiration, the interception and the tissues' exchange all see only what
stands above the snow, and the buried part's ground is the pack's. Its gross photosynthesis is that
of its exposed leaves, and its leaves' transpiration is reported per area of those leaves, as their
photosynthesis is. Its respiration is the whole crown's: its leaves' and its stem's, the stem's surface
from its whole wood area, buried or not ([plant_respiration](plant_respiration.md)). Its phenology cues
read its own environment: no light while it is wholly
buried, and a temperature blended from the canopy air and, for its buried share, the ground's
surface under the pack ([plant_phenology](plant_phenology.md) §2). The defaults (canopy bottom
over top 0.5, CLM4.5's needleleaf trees, Oleson et al. 2013, Table 2.2; no bending) leave a tree taller
than twice the pack whole: CLM5's shrubs (0.2) and grasses (0.02) set their own (Lawrence et al. 2018,
Table 2.2.2), and CTSM bends grasses and crops by 0.2 of their height (Lombardozzi et al. 2018).

## 2. The CLM5 Monin-Obukhov surface layer

`mo_surface_layer` returns $`u_*`$ and the scalar profile factor from the gradients between the
atmosphere and the CAS. It starts from the analytic **MoninObukIni** bulk-Richardson guess and then
sweeps until the coupling $`u_*\cdot\mathrm{temp1}`$ moves by less than $`10^{-4}`$ of itself from one
sweep to the next, with at most `n_iter_mo` (20) sweeps. Near neutral two sweeps suffice. Under hot
canopy air and a weak wind the sweeps swing about the root, because $\zeta$ and the convective wind
feed each other, so the loop runs to convergence instead of a fixed count. With virtual potential
temperatures
$`\theta_v=\theta\,(1+0.60783\,q)`$ (the factor is $`M_{dry}/M_{h2o}-1`$, `virtual_temp_factor`) and the
CAS↔atmosphere differences $`\Delta\theta_v`$:

```math
\mathrm{Rib} = \frac{g\,z_{ldis}\,\Delta\theta_v}{\theta_{v,atm}\,u_m^2}, \qquad
u_m = \begin{cases}\bar u & \Delta\theta_v\ge0\ \text{(stable)}\\[2pt]
\sqrt{\bar u^2+w_c^2} & \Delta\theta_v<0\ \text{(convective)}\end{cases}, \qquad
\bar u = \max(u_{ref},\,u_{b,min}) \qquad(2)
```

($w_c$ = `wc`, the first guess's convective velocity; $`u_{b,min}`$ = `ubmin`, the reference-wind
floor). Each sweep evaluates the CLM5 momentum and scalar **profile denominators** $D_m(\zeta)$ and
$D_h(\zeta)$ over four stability ranges (very-unstable / unstable / stable / very-stable, `d_mom` and
`d_heat`), then updates $`u_*`$, the scalar factor, $\zeta$ and, as CLM5 does, the wind $u_m$ with a
convective velocity from the sweep's own buoyancy flux:

```math
u_* = \max\!\Big(u_{*,min},\,\frac{\kappa\,u_m}{D_m(\zeta)}\Big), \qquad
\mathrm{temp1} = \frac{\kappa}{D_h(\zeta)}, \qquad
\zeta = \frac{z_{ldis}\,\kappa\,g\,\theta_{v*}}{u_*^2\,\theta_{v,atm}} \qquad(3)
```

```math
u_m = \begin{cases}\bar u & \zeta\ge0\\[2pt]
\sqrt{\bar u^2+w_c^2},\ \ w_c = \beta\Big(\dfrac{-g\,u_*\,\theta_{v*}\,z_i}{\theta_{v,atm}}\Big)^{1/3} & \zeta<0\end{cases}
\qquad(4)
```

with $\beta = 1$ and the mixed-layer depth $`z_i`$ = 1000 m (CLM5's constants). As in CLM5, each sweep's
$\zeta$ is held in $`[-100,\ \zeta_{max,stable}]`$ (`zeta_max_stable`, 0.5). Without the upper bound a
stable night runs past $\zeta = 1$, where $`u_*`$ falls to $`u_{*,min}`$ and the coupling no longer
depends on the wind. CLM5 also keeps $|\zeta| \ge 0.01$ at each sweep; ED-MORE keeps it only in the first
guess, because nothing divides by $\zeta$ near neutral and the bound would put a jump in $`u_*`$ there.
The buoyancy flux $`-u_*\theta_{v*}`$ vanishes as the air turns neutral, so $w_c$ does too, and the
wind, with it $`u_*`$ and the conductances, passes through neutral without a jump. Only the first
guess, eq. (2), uses the fixed `wc`.

The unstable-range stability integrals are the standard Businger-Dyer / Paulson forms with
$`x=(1-16\zeta)^{1/4}`$:

```math
\Psi_m(\zeta) = 2\ln\frac{1+x}{2} + \ln\frac{1+x^2}{2} - 2\arctan x + \frac{\pi}{2}, \qquad
\Psi_h(\zeta) = 2\ln\frac{1+x^2}{2} \qquad(5)
```

(`stabfunc1` and `stabfunc2`; the stable branch is $`-5\zeta`$). The roughness term
$`\zeta_{0m}=z_{0m}\zeta/z_{ldis}=z_{0m}/L`$ is formed without dividing by $\zeta$, and $\zeta$ divides
only in the very unstable branches ($\zeta<-\zeta_m$ for momentum, $\zeta<-\zeta_t$ for scalars) and
the very stable branch ($\zeta>1$), so the solve is safe under floating-point trapping (`-fpe0`). The
neutral limit is $`u_*\to\kappa u/\ln(z_{ldis}/z_{0m})`$ and
$`\mathrm{temp1}\to\kappa/\ln(z_{ldis}/z_{0m})`$.

### The scalar transfer factors that couple the canopy air

The canopy uses $`z_{0h}=z_{0m}`$ and $`z_{0q}=z_{0h}`$, so the heat and vapour profile factors are equal:
$`\mathrm{temp2}=\mathrm{temp1}`$. These dimensionless Monin–Obukhov coefficients set the
**atmosphere↔CAS conductances** of the canopy air's three variables, the most important output of this
kernel:

```math
g_{ah} = \rho_d\,u_*\,\mathrm{temp1}, \qquad
g_{aw} = \rho_d\,u_*\,\mathrm{temp2}, \qquad
g_{ac} = g_{aw}/M_{dry} \qquad(6)
```

$g_{ah}$ [kg dry air m⁻² s⁻¹] drives the enthalpy, $g_{aw}$ the mixing ratio, and $g_{ac}$
[mol dry air m⁻² s⁻¹] the CO₂: the same dry-air flux counted in moles, $`M_{dry}`$ being the dry air's
molar mass. The canopy air's state is counted per kilogram of dry air
([canopy_air_space_biophysics](canopy_air_space_biophysics.md)), so its conductances are dry-air mass
fluxes: $`\rho_d=(P-e)/(R_d\,T)`$ is the density of the canopy air's dry air, at its temperature and
humidity and the pressure of its top. The profile factor matters: dropping it
($`\mathrm{temp1}=1`$) would over-couple the CAS to the free atmosphere by about $`1/\mathrm{temp1}`$
and damp the nocturnal CO₂ build-up under the canopy. The kernel also reports the temperature scale
$`t_*=\mathrm{temp1}\,\Delta\theta`$, and $`\mathrm{Rib}`$, $\zeta$ and $L$ as diagnostics.

**The reference heights.** The surface layer takes the wind at one height, $`z_{ref,wind}`$, and the
temperature and humidity at another, $`z_{ref,scalar}`$ (`aero_env_t`), each above the displacement, so $`z_{ldis}`$
of eqs. (2)–(3) is the wind's and the scalars' is $`z_{ldis,T}=\max(z_{ref,scalar}-d,\,2z_{0m})`$. The
stability parameter is the wind height's, and the scalar profile's is $`\zeta\,z_{ldis,T}/z_{ldis}`$ over
$`z_{ldis,T}`$, so neutral the scalar factor is $`\kappa/\ln(z_{ldis,T}/z_{0m})`$ while $`u_*`$ keeps the
log law at the wind's height. Each patch solves from its own displacement to the forcing's heights
(the sensor's, or the blending height for an open-terrain wind: [forcing](forcing.md) §8, "The
reference heights"), which are a fixed offset above the patch's own zero plane: the declared height for
a reanalysis, and for a tower the sensor's height above the ground less the site's mean displacement. A
sensor below the patch's canopy-air top is moved up to it and referenced there.

**The reference level.** The potential temperatures are referenced to the canopy-air top $`z_c`$, where the
forcing's temperature is moved to ([forcing](forcing.md) §8): the canopy air's capacity and the temperature
reference are the only things $`z_c`$ sets, and both potential temperatures are referenced to it: $`\theta_{atm}`$ is
the air temperature there and $`\theta_{CAS}`$ the canopy-air temperature, so
$`\Delta\theta = T_{atm} - T_{CAS}`$. That is the difference the canopy air's energy budget
exchanges, $`g_{ah}\,(h_{CAS}-h_{atm})`$ on actual temperatures, so the reported sensible heat
$`H = g_{ah}\,(c_{p,d}+r_{atm}\,c_{p,v})\,(T_{CAS}-T_{atm})`$, at the heat capacity per kilogram of dry
air of the air above ([canopy_air_space_biophysics](canopy_air_space_biophysics.md) eq. (1a)), is the
sensible part of the flux the budget books. The two temperatures must share the
reference. Referencing $`\theta_{atm}`$ to the ground, $`T_{atm}+(g/c_p)\,z_{ref}`$, while $`\theta_{CAS}`$
is not, would add $`(g/c_p)\,z_{ref}`$ (0.4 K at a 40 m canopy) of spurious stable stratification to every
solve and lower the reported H by $`g_{ah}\,g\,z_{ref}`$.

### Re-solved at every integrator stage

Most of what the fast loop computes per cohort (photosynthesis, stomatal conductance, the leaf boundary
layers, radiation, hydraulics) is held fixed for one `dt_fast` (see [numerical_scheme](numerical_scheme.md)
§2). The conductances of eq. (6) are the exception. `mo_surface_layer` is solved again at each stage of
the time integrator: under RK45 (Cash–Karp) at the stage's own canopy-air temperature and humidity, under
ESDIRK2 at the state the stage starts from, held through its Newton solve. Only $`g_{ah}`$, $`g_{aw}`$ and
$`g_{ac}`$ are updated (`canopy_air_conductances`, from the step's reference level and canopy geometry);
the per-cohort boundary layers stay fixed.

The reason is a feedback that runs through this kernel. A warmer canopy air makes the surface layer more
unstable, which raises $`u_*`$ and $`\mathrm{temp1}`$, which vents the canopy air harder and cools it.
The gain is strong: a canopy air a fraction of a kelvin warmer multiplies $`g_{ah}`$ severalfold.
Evaluated one whole `dt_fast` behind the state it responds to, this negative feedback becomes a numerical
oscillation of the canopy-air temperature between consecutive steps, even though every conservation
budget closes. Re-solving per stage removes it. The measurements, and the check that the other fixed
coefficients do not matter, are in [numerical_scheme](numerical_scheme.md) §2. The re-solve is cheap,
because the aerodynamics is a small part of the per-step work next to leaf gas exchange.

There is no switch for this. ED2 does the same (`update_diagnostic_vars` calls `canopy_turbulence8` at
every Runge–Kutta stage), and the fixed alternative is unstable at production step sizes on most stand
heights.

### The night-time settings

Three settings act where the air above a canopy is stable and the wind is weak, when the canopy air
decouples from the air above: `zeta_max_stable` and `ustmin` in the surface layer (eqs. (3)–(4)) and `ugbmin`
in the canopy (eq. (8)). Each was varied against the four towers' fluxes (BCI, Harvard Forest, Tonzi and
Toolik; shipped calibrated configurations over each site's evaluation period). "Binds" below is the share
of the surface-layer solves, from the model's work counters, in which the setting held a value.

- **`zeta_max_stable` (0.5)** caps $\zeta$ in each sweep, so $`u_*`$ keeps depending on the wind on a
  stable night. CTSM's code default is 0.5; the CLM5 technical note describes its stability functions for
  $0.01 \le |\zeta| \le 2$. ED2 has no $\zeta$ cap; it caps the bulk Richardson number at 0.5. A sweep was held
  at a bound in about 3 % of the solves at BCI, 17 % at Harvard Forest, 47 % at Tonzi and 33 % at Toolik. With
  no cap at all the sensible heat flux rises by about 9 % at Tonzi, 4 % at Harvard Forest and 35 % at Toolik
  and the latent heat flux falls by 2 to 4 %; BCI barely moves. Raising the cap to 1, 2 and 10 improves the
  night's sensible heat flux at Tonzi (bias against the tower $-15.3$ W m⁻² as shipped, $-9.2$, $-4.2$ and
  $-1.0$) and at Toolik ($-15.6$ to $-13.9$, $-12.6$ and $-12.3$), but it worsens the surface temperature at
  every site (Tonzi's night bias $-0.35$ K as shipped, $-1.11$, $-1.71$ and $-2.16$) and worsens Harvard
  Forest's night sensible heat flux (3.1 to 6.0, 7.9 and 8.5 W m⁻²).
- **`ustmin` (0.10 m s⁻¹)** is ED2's `USTMIN`. It binds in about 1 % (BCI), 2 % (Harvard Forest), 23 %
  (Tonzi) and 29 % (Toolik) of the solves, the calm and stable ones. Values from 0.02 to 0.10 m s⁻¹ are
  indistinguishable against the towers; 0.20 is worse. The towers' own friction velocity is below
  0.1 m s⁻¹ in 4 %, 7 %, 24 % and 32 % of the night hours, in the same order of sites, so the floor sits where
  the measurement is itself least reliable.
- **`ugbmin` (0.25 m s⁻¹)** is ED2's `UGBMIN`. It binds for most cohorts of a patch at BCI under a closed
  canopy. It is **not** redundant with free convection: the free part of the leaf's Nusselt number is 15
  to 25 % of the forced part the floor gives, and the understorey's leaf-to-air differences stay below
  0.15 K. Its effect on the fluxes is nevertheless small: 0 or 0.05 m s⁻¹ changes BCI's latent heat flux by
  0.4 W m⁻², and the other sites by less.

As shipped, the night's surface temperature falls below the air's by what the towers show at Tonzi and
Toolik (within about 0.4 K; Tonzi's low-$`u_*`$ bin $-5.8$ K against the tower's $-5.4$ K) and by 1.1 K too
much at Harvard Forest. The night's sensible heat flux is too negative at Tonzi and Toolik at low $`u_*`$ (by
about 15 W m⁻²). Every sensitivity run was stable and closed its budgets. The three defaults stay.

## 3. Ground ↔ CAS conductance

The ground exchanges with the canopy air through two layers in series: a thin sublayer between the
ground and its roughness height, then the air above it, up to the canopy air's level, where the
eddies are the canopy's. One equation holds for any canopy, bare ground to closed, with no weight for
the open ground:

```math
\frac{1}{g_g} = \frac{1}{g_{sub}} + (1+\gamma_g\,\mathrm{stab})\int_{z_{bed}+z_{0g}}^{\,d+z_{0m}e^{-\psi_h}}\frac{dz}{K(z)},
\qquad K(z) = K_h\,\frac{u(z)}{u_h} + a_K\,u_*\,h_a + k_K \qquad(7)
```

The sublayer is CLM5's soil coefficient (`soil_conductance`; Zeng & Dickinson 1998, $a = 0.13$, $b = 0.45$),
$`g_{sub}=\kappa\,u_*/[a\,(z_{0}\,u_*/\nu)^{b}]`$, with $\nu$ the air's kinematic viscosity at the canopy air's
temperature. The ground the canopy air meets is the pack, the litter and the bare soil side by side, so the
sublayer is the sum of their conductances by their exposed shares of the ground
([ground_surface_layers](ground_surface_layers.md) §3, eq. (18)), each over its own roughness: `snow_rough`,
`litter_roughness` (default `soil_rough`) and `soil_rough`. Their logarithmic mean, by the shares at the window's
start, is the roughness $`z_{0g}`$ of the ground the canopy stands on (§1). Under snow the sublayer conductance
is higher, because snow is smoother than the soil.

The air above it has the wind's eddy diffusivity at the canopy top, $`K_h=\kappa\,u_*\,(h-d)/(\mathrm{Pr}\,\phi_m(\zeta_h))`$,
following the wind of eq. (14) down into the canopy, plus a floor that does not follow it
(`ground_air_resistance`, `ground_eddy_resistance`: the integral is exact over the drag profile, eq. (16)).
$`\mathrm{Pr}`$ is the turbulent Prandtl number (`prandtl_turbulent`, 0.74, ED2's `tprandtl`), $`\zeta_h=\zeta\,(h-d)/z_{ldis}`$
and $`\phi_m`$ the slope of the momentum profile's denominator $D_m$ of eq. (3) in the logarithm of the height
(`momentum_profile_slope`): $`(1-16\zeta)^{-1/4}`$ unstable, $0.38\,(-\zeta)^{1/3}$ very unstable, $1+5\zeta$
stable and $5+\zeta$ very stable, so $\phi_m=1$ neutral. The upper limit of the integral is the canopy air's level
$`d+z_{0m}`$ without the roughness sublayer's lift, so that a patch without plants has no air to resist and its
ground conductance is the sublayer's, CLM5's bare-soil value; it is also the limit of a vanishing plant area.

The floor has two terms, each a key: $`a_K=`$ `ground_eddy_scale` (0.004) stands for the canopy-scale eddies a local
diffusivity misses, a share of $`u_*\,h_a`$ ($`h_a=h-z_{bed}`$); at that setting and $`k_K=0`$ the dense-canopy limit is
CLM4's $`g=0.004\,u_*`$. $`k_K=`$ `ground_eddy_floor` (default 0, in m² s⁻¹; ED2's `kvwake` is 0.001, the eddies of
the wakes of the plants) is the other: with $`a_K=0`$ and $`k_K=0.001`$ the air's resistance is the diffusivity
integral alone, and a closed canopy shuts the ground off far more (the diffusivity there is small, and does not
rise with $u_*$). The run stops unless one of them is positive. ED2 uses $`u_*\,\mathrm{temp1}`$ for the
ground's conductance, the canopy air's own factor, which counts the surface layer twice
([ED2 comparison](../ed2_comparison.md) §2.2).

The stability is a bulk Richardson number of the layer between the ground and the canopy top,

```math
\mathrm{stab} = \min\!\left(10,\ \max\!\left(0,\ \frac{2\,g\,h_a\,(T_{CAS}-T_g)}{(T_{CAS}+T_g)\,u_*^2}\right)\right),
\qquad h_a = h-z_{bed} \qquad(7b)
```

with $`T_g`$ the temperature of the surface the canopy air meets: the water layer's top layer where the
layer covers the ground and the ground's top beneath it elsewhere, mixed by the layer's cover
([ground_surface_layers](ground_surface_layers.md) eq. (11)), so a pack's own cold surface sets the
stability, not the soil the pack keeps near freezing. It is zero when that surface is warmer than the
canopy air. $`\gamma_g=`$ `gamma_g` (0.5; Sakaguchi and Zeng 2009) multiplies the air's resistance alone, since the
sublayer is the thin layer at the ground. A canopy the pack buries leaves no air above the pack between the
pack and the canopy air, so its ground conductance is the sublayer's and its exchange is damped once, by the
surface layer of eq. (6). The **soil-evaporation aerodynamic resistance** is $`r_{aero}=1/g_g`$, and $`g_g`$ is the
ground sensible and latent conductance in the surface energy balance.

## 4. In-canopy wind and the leaf/wood boundary layers

The in-canopy wind sets the forced convection at each cohort's leaves and wood.

**Canopy-top wind** is the friction velocity over the stress ratio, $`u_h=u_*/\beta`$ (§5), floored at
`ugbmin`. Each cohort meets the mean of the in-canopy wind of eq. (14) over its crown,

```math
u_{ico} = \max\!\big(u_{g,min},\ u_h\,\overline{u(z)/u_h}\big) \qquad(8)
```

(`crown_wind_ratio`, with the floor `ugbmin`, the wind of eq. (14)'s mean over the crown from the larger of
its base and the bed to its top). The wind meets the wood as it meets the leaves: the drag reads leaf and
wood area together, as the interception and the radiation read them, and a leafless crown slows the wind by
its branches. Cohorts of one height meet one wind, and a cohort split into two of half the density meets the
same wind as the whole one, because the profile depends on the cumulative drag alone. The ratios are set
once per window with the geometry, so the per-sample work is one division and a product.

**Boundary-layer conductance** of each cohort's leaves (flat plate) and wood (cylinder) is ED2's Nusselt
kernel `boundary_layer_conductance`: forced convection (Reynolds number) and free convection
(Grashof number) combined into one Nusselt number, where the free term matters at low wind. The Reynolds number is
$`\mathrm{Re}=u\,\ell/\nu`$ and the Grashof number
$`\mathrm{Gr}=g\,|T_{elem}-T_{CAS}|\,\ell^3/(T_{CAS}\,\nu^2)`$, over a characteristic length $\ell$
(leaf width or branch diameter). $`T_{elem}`$ is the leaf temperature for the leaf layer and the wood
temperature for the wood layer. For the cylinder each forced term carries an offset,
$`o+a\,\mathrm{Re}^{\,n}`$ (`ocyli_*`). Each Nusselt number is the larger of its laminar and turbulent
forms:

```math
\mathrm{Nu}_{forced}=\max\!\big(a_{lam}\mathrm{Re}^{\,n_{lam}},\,a_{turb}\mathrm{Re}^{\,n_{turb}}\big),
\qquad
\mathrm{Nu}_{free}=\max\!\big(b_{lam}\mathrm{Gr}^{\,m_{lam}},\,b_{turb}\mathrm{Gr}^{\,m_{turb}}\big)
\qquad(10)
```

```math
g_{bh} = \max\!\Big(g_{bh,min},\ \big(\mathrm{Nu}_{forced}^{3}+\mathrm{Nu}_{free}^{3}\big)^{1/3}\,
\frac{\alpha_{th}}{\ell}\Big) \qquad(11)
```

The cube root of the sum of cubes is the Churchill (1977) correlation for mixed convection. It tends to
the larger Nusselt number when one dominates, and is 37 % below the linear sum when the two are equal.
Churchill's exponent is 3, the usual choice; larger exponents, which keep the combination closer to the
larger term, are sometimes fitted to transverse flow over plates and cylinders. ED-MORE fixes it at 3
(`boundary_layer_conductance`).

The kinematic viscosity $\nu$ and thermal diffusivity $\alpha_{th}$ are linear-in-temperature about a
0 °C reference (`kin_visc0`, `dkin_visc`, `th_diff0`, `dth_diff`, `t_ref_air`): 1.52×10⁻⁵ and
2.15×10⁻⁵ m² s⁻¹ at 20 °C. ED2 forms the Reynolds number with $\alpha_{th}$; ED-MORE uses $\nu$, its
definition ([ED2 comparison](../ed2_comparison.md) §2.2). The floor is
$`g_{bh,min}=`$ `gbhmos_min`. The vapour conductance is $`g_{bw}=1.075\,g_{bh}`$ (`gbh_2_gbw`).
$g_{bh}$ is a velocity [m s⁻¹]; the energy kernel uses it directly, and the leaf gas exchange forms the
molar $`g_{b,mol}=g_{bw}\,\rho_{mol}`$ with $`\rho_{mol}=p/(R\,T_{cas})`$, the molar density of the canopy
air [mol m⁻³], the air the vapour goes into
([vegetation_energy_dynamics](vegetation_energy_dynamics.md), eq. (2)).

## 5. The wind through a canopy of arbitrary structure

The laws are in `ed_canopy_flow_lib`, as plain numbers, after Massman (1997), the closure ED2 uses
(`icanturb = 2` of `canopy_struct_dynamics`). Heights are above the ground; the profile starts at the
**bed**, the surface the plants stand on (the ground, or a snow pack's top). Cohort $i$ spreads its drag
area, the drag coefficient $`C_{d,i}`$ times its exposed leaf and wood area index, evenly over its crown from
$`b_i`$ (its base, or the bed if that is above it) to $`t_i`$ (its top). The **cumulative drag** below $z$ is

```math
\zeta(z)=\sum_i a_i\,\min\!\big(\max(z-b_i,\,0),\,t_i-b_i\big), \qquad a_i=\frac{C_{d,i}\,(L_i+W_i)}{t_i-b_i},
\qquad \zeta_h=\zeta(h)=\sum_i C_{d,i}\,(L_i+W_i) \qquad(12)
```

with $h$ the tallest top. It is piecewise linear between the crowns' bases and tops, so every integral
below is exact, with no layer grid (`drag_profile`; a crown with no drag, no depth or wholly under the bed
drops out). The wind's stress ratio $`\beta=u_*/u_h`$ rises from the bare ground's $`\beta_0`$ to the dense
canopy's $`c_1`$ with the drag (Massman 1997 eq. 6; ED2's `c1_m97` 0.320 and `c3_m97` 15.1, whose
$`c_1-c_2`$ is $`\beta_0`$), and the bare ground's is its own log law at the canopy's height:

**The crown here is where a cohort's drag sits, not a crown structure.** Its base is
`[allometry].crown_base_fraction` of the cohort's height (0.5 where the PFT file is silent), the same share
for every plant of a PFT whatever its size or its neighbours; the leaf and wood area are spread evenly
between base and top, the stem below the base carries none, and the cohorts' crowns add without competing
for space. The drag profile and the snow's burial of a crown (eq. (1b)) are its only uses: the radiation,
photosynthesis and the competition for light take each cohort as a thin layer at its height. A drag
profile needs some vertical spread (with all of a cohort's drag at one height the displacement would be
the canopy's height and the roughness length 0), and a stand of one cohort has an empty trunk space
below its crown base, where the ground's resistance (eq. (16)) is most sensitive to the fraction.

```math
\beta=c_1-(c_1-\beta_0)\,e^{-c_3\zeta_h}, \qquad
\beta_0=\min\!\Big(c_1,\ \frac{\kappa}{\ln\big((h-z_{bed})/z_{0g}\big)}\Big) \qquad(13)
```

with $`z_{0g}`$ the ground's roughness length (`stress_ratio`, `ground_stress_ratio`). Below the height
$`z_{0g}\,e^{\kappa/c_1}`$ (3.5 $`z_{0g}`$, `canopy_height_floor`) the log law would give more than $`c_1`$, and
$`\beta_0=c_1`$. Inside the canopy the wind falls with the drag it has passed,

```math
\frac{u(z)}{u_h}=\exp\!\Big(-\frac{\zeta_h-\zeta(z)}{2\beta^2}\Big) \qquad(14)
```

(Massman's $`n=\zeta_h/(2\beta^2)`$), the displacement height is the canopy's height less the wind
profile's integral (Massman 1997 eq. 10), and the roughness length follows from it (`flow_roughness`):

```math
d=h-\int_{z_{bed}}^{h}\exp\!\Big(-\frac{\zeta_h-\zeta(z)}{\beta^2}\Big)dz, \qquad
z_{0m}=(h-d)\,e^{-\kappa/\beta+\psi_h} \qquad(15)
```

$`\psi_h`$ being the roughness sublayer's influence function (0.193, ED2's `infunc`, after Raupach 1994; zero
ignores the sublayer). A cohort's wind is the mean of eq. (14) over its crown (`crown_wind_ratio`). For a
uniform canopy $`d/h=1-(\beta^2/\zeta_h)(1-e^{-\zeta_h/\beta^2})`$; at $`C_d=0.2`$, $`h=20`$ m and
$`z_{0g}=0.01`$ m, plant area indices 0.5, 2 and 6 give $\beta$ 0.26, 0.32 and 0.32, $d/h$ 0.48, 0.75 and
0.91, and $`z_{0m}/h`$ 0.137, 0.087 and 0.030. With no drag, $d=z_{bed}$ and $`z_{0m}=z_{0g}e^{\psi_h}`$
(1.21 $`z_{0g}`$); a carpet lower than $`z_{0g}\,e^{\kappa/c_1}`$ has $`z_{0m}=0.35\,(h-d)`$.

The **resistance of the air** between two heights under an eddy diffusivity that follows the wind and has a
floor, $`K(z)=K_w\,u(z)/u_h+K_0`$, is $`\int dz/K(z)`$ (`ground_eddy_resistance`). With $`w=u/u_h`$ and a
segment on which the exponent of $w$ changes by $\delta$ over a depth $\Delta z$, the exact value is
$`\Delta z\,[\ln(1+K_0/(K_w w_1))-\ln(1+K_0/(K_w w_2))]/(K_0\,\delta)`$, which is
$`\Delta z\,(1/w_1-1/w_2)/(K_w\delta)`$ with no floor and $`\Delta z/(K_w w+K_0)`$ at $\delta=0$ (eq. (16)).

## Parameters

The `[aerodynamics]` block, held in `aero_params_t`; every key is optional.

| Symbol | Config key | Meaning |
|---|---|---|
| $`\kappa`$ | none (`von_karman` in `ed_constants`) | von Karman constant (0.4) |
| $`c_1`$ | `stress_ratio_dense` | $`u_*/u_h`$ of a dense canopy (0.320, Massman 1997; ED2's `c1_m97`), eq. (13) |
| $`c_3`$ | `stress_ratio_rate` | the drag's rate of closing $`u_*/u_h`$ onto $`c_1`$ (15.1; ED2's `c3_m97`), eq. (13) |
| $`\psi_h`$ | `roughness_sublayer` | the roughness sublayer's influence function (0.193; ED2's `infunc`), eq. (15) |
| $`C_d`$ | `[pft].drag_coefficient` | the drag coefficient of a PFT's leaves and wood (0.2 each; ED2's `cdrag0`, its constant drag; ED2's `icanturb = 2` takes a drag that falls with the leaf area density, `cdrag1` + `cdrag2`/(1 + exp(`cdrag3`·LAD))), eq. (12) |
| $`z_{0,snow}`$ | `snow_rough` | snow-surface roughness (0.001 m): the pack's share of the ground's roughness, §1 |
| $`z_{0g}`$ | `soil_rough` | bare soil's roughness length (0.01 m, CLM's `zlnd`): the soil's share of the ground's roughness, the soil coefficient of eq. (7) and the length scale of the water layer's cover ([ground_surface_layers](ground_surface_layers.md) eq. (11)) |
| none | `n_iter_mo` | the most Monin–Obukhov sweeps (20); they stop when $`u_*\cdot\mathrm{temp1}`$ settles to $`10^{-4}`$ |
| $`\zeta_m,\zeta_t`$ | `zeta_m`, `zeta_t` | momentum and scalar range transitions of CLM5 (1.574, 0.465) |
| none | `zeta_max_stable` | cap on the stable $\zeta$, of the first guess and of each sweep (0.5) |
| $w_c$ | `wc` | convective velocity of the first guess, eq. (2) (0.5 m s⁻¹); the sweeps take $w_c$ from eq. (4) |
| $`u_{*,min}`$ | `ustmin` | friction-velocity floor (0.10 m s⁻¹) |
| $`u_{b,min}`$ | `ubmin` | reference-wind floor in eq. (2) (0.65 m s⁻¹) |
| none | `ugbmin` | floor on the canopy-top and in-canopy wind (0.25 m s⁻¹) |
| $`a_K`$ | `ground_eddy_scale` | the canopy-scale share of $`u_*\,h_a`$ in the diffusivity of the air above the ground (0.004, CLM4's dense-canopy value), eq. (7) |
| $`k_K`$ | `ground_eddy_floor` | the diffusivity that does not follow the wind (0 m² s⁻¹; ED2's `kvwake` is 0.001), eq. (7); $`a_K`$ or $`k_K`$ must be positive |
| $`\mathrm{Pr}`$ | `prandtl_turbulent` | the turbulent Prandtl number of that diffusivity (0.74, ED2's `tprandtl`) |
| $`z_{0,litter}`$ | `litter_roughness` | the litter's roughness length, its sublayer (default `soil_rough`) |
| $`\gamma_g`$ | `gamma_g` | the stability factor on the air's resistance (0.5), eq. (7b); the stability parameter is capped at 10 |
| none | `gbh_2_gbw` | boundary-layer heat-to-vapour conductance ratio (1.075) |
| $`g_{bh,min}`$ | `gbhmos_min` | boundary-layer conductance floor (10⁻⁹ m s⁻¹) |
| none | `kin_visc0`, `dkin_visc`, `th_diff0`, `dth_diff`, `t_ref_air` | the air's kinematic viscosity and thermal diffusivity, linear in temperature about `t_ref_air` (273.15 K) |
| none | `min_canopy_depth` | CAS depth floor (5 m) |
| none | `canopy_freeboard` | CAS depth above the tallest cohort (5 m) |
| none | `aflat_*`, `bflat_*` | flat-plate (leaf) Nusselt coefficients (`aero_params_t` only, no TOML key) |
| none | `ocyli_*`, `acyli_*`, `bcyli_*` | cylinder (wood) Nusselt coefficients (`aero_params_t` only, no TOML key) |

The leaf width and branch diameter that set $\ell$, and the drag coefficient, are PFT traits (`[pft]`).

## Code map

| Concept | Routine (`ed_canopy_aerodynamics` unless noted) |
|---|---|
| the per-patch entry point | `canopy_aerodynamics` (the canopy's flow from `canopy_flow_geometry`) |
| the canopy's flow, set once per window: $\beta$, $d$, $`z_{0m}`$ and each cohort's wind share, §1, §5 | `canopy_flow_geometry`, called by `set_canopy_flow` in `ed_fast_state` |
| a crown's share above the snow, eq. (1b) | `ed_allometry_lib`: `crown_exposed_fraction` (applied in `ed_fast_state`: `gather_patch`) |
| Monin–Obukhov solve ($`u_*`$, temp1, $\zeta$), eqs. (2)–(4) | `mo_surface_layer` |
| profile denominators $D_m, D_h$ | `d_mom`, `d_heat` |
| stability functions $`\Psi_m,\Psi_h`$, eq. (5) | `stabfunc1`, `stabfunc2` |
| atmosphere↔CAS conductances, eq. (6) | `cas_atm_conductances` |
| per-stage re-solve of eq. (6) | `canopy_air_conductances`, called by `refresh_cas_conductances` in `ed_fast_integ_derivs` |
| ground conductance, eq. (7) | `canopy_aerodynamics`: `ground_sublayer_conductance`, `soil_conductance`, `ground_air_resistance`; $`\phi_m`$: `momentum_profile_slope` |
| canopy-top wind $u_*/\beta$ and the cohorts' winds, eq. (8) | `canopy_aerodynamics` |
| leaf and wood Nusselt boundary layer, eqs. (10)–(11) | `boundary_layer_conductance`; the law that holds, `larger_law`, at the crossovers `derive_aero` finds (`ed_biophysics_params`) |
| types | `ed_biophysics_params`: `aero_params_t`; `aero_env_t`, `aero_args_t`, `aero_out_t` |
| filling the environment | `set_aero_env_atm` (the reference level), `set_aero_env_canopy` (the canopy air and ground) |
| the drag profile, stress ratio, displacement, roughness, crown winds and the resistance of the air, eqs. (12)–(16) | `ed_canopy_flow_lib`: `drag_profile`, `stress_ratio`, `ground_stress_ratio`, `canopy_height_floor`, `flow_roughness`, `crown_wind_ratio`, `profile_integral`, `ground_eddy_resistance` |

## References

- Churchill, S. W. (1977), A comprehensive correlating equation for laminar, assisting, forced and free
  convection, *AIChE J.* 23(1):10–16, doi:10.1002/aic.690230103: the mixed-convection combination of
  eq. (11).
- ED2 `../ED2/ED/src/dynamics/canopy_struct_dynamics.f90` (`canopy_turbulence8`): boundary layers and
  in-canopy wind.
- CLM5 Technical Note (Oleson et al. 2018): Monin–Obukhov surface layer, stability functions.
- Massman, W. J. (1997), An analytical one-dimensional model of momentum transfer by vegetation of
  arbitrary structure, *Boundary-Layer Meteorol.* 83:407–421: the stress ratio, wind profile and
  displacement of eqs. (13)–(15), with the constants ED2 holds (`ed_params.f90`); Raupach, M. R. (1994),
  *Boundary-Layer Meteorol.* 71:211–216: the roughness sublayer's $`\psi_h`$.
- Businger et al. (1971); Paulson (1970): surface-layer flux–profile relations.
- Zeng & Dickinson (1998), *J. Climate* 11:2628–2644: the bare-soil coefficient of eq. (7).
- Zeng, X., et al. (2005), Treatment of undercanopy turbulence in land models, *J. Climate* 18,
  5086–5094: the dense-canopy coefficient 0.004 (`ground_eddy_scale`) of eq. (7); Sakaguchi, K., and
  X. Zeng (2009), *J. Geophys. Res.* 114, D01107: its under-canopy stability factor.
- Oleson, K. W. et al. (2013), *Technical Description of version 4.5 of the Community Land Model (CLM)*, NCAR/TN-503+STR, doi:10.5065/D6RR1W7M, Table 2.2: the
  needleleaf trees' canopy bottom over top.
- Lawrence, D. et al. (2018), *Technical Description of version 5.0 of the Community Land Model (CLM)*,
  NCAR, Table 2.2.2: the shrubs' and grasses' canopy bottom over top.
- Lombardozzi, D. L. et al. (2018), Cover crops may cause winter warming in snow-covered regions,
  *Geophys. Res. Lett.* 45(18):9889–9897, doi:10.1029/2018GL079000: the snow bending of grasses and crops
  (CTSM's `CNVegStructUpdateMod`).
