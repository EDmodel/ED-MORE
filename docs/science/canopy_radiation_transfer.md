# Canopy radiative transfer

How ED-MORE shares the incident shortwave and longwave radiation among the cohorts of a patch and the
ground. The page gives the leaf-angle distribution, the optical properties of leaves and wood, the
multi-layer **two-stream** solution, the ground boundary, and the fluxes handed to photosynthesis, the
energy balance and the output.

The scheme is ED2's two-stream multi-layer canopy optics (`icanrad=2` in
`../ED2/ED/src/dynamics/twostream_rad.f90`; Liou 2002 ch. 6; Longo et al. 2019), solved by the adding
method of §3. One solver runs every band; the default bands are visible (VIS), near-infrared (NIR) and
thermal longwave (LW). Its products are, per cohort, the absorbed leaf VIS, which the leaf-photosynthesis
kernel takes as PAR (photosynthetically active radiation), and the absorbed leaf and wood shortwave and
longwave, which drive the leaf and wood energy balance. The code takes plain arrays and value types and
never a `polygon_t`.

Symbols: $\mu = \cos\theta_{sun}$ (cosine of the solar zenith angle; the beam extinction $k$ guards
$\mu\to0$); $\rho, \tau$ = leaf or wood reflectance and transmittance per band; $\omega = \rho+\tau$ =
single-scatter albedo; $g$ = leaf-angle scattering asymmetry; $\beta$ = diffuse **backscatter**
fraction; $\beta_0$ = direct-beam **upscatter** fraction; $k$ = direct-beam extinction per unit area
index; ELAI, EWAI = the clumping-corrected leaf and wood area indices. All fluxes are absolute
`W m⁻²`; nothing is normalized to unit incidence.

The pipeline has four stages: (1) the leaf-angle distribution and its integrals (`ed_optics_lib`);
(2) the per-PFT (plant functional type) scattering table, independent of $\mu$, built once at load
(`build_rad_optics`, `derive_rad_optics` in `ed_pft_derive`); (3) the per-cohort blend of leaf and wood
optics with the solar geometry (`band_diffuse_optics`, `blend_beam`); and (4) the single-band adding
solver. Stages 3 and 4 run inside `canopy_radiation` (`ed_canopy_radiation`). What the day fixes of them,
the cohorts' layers and areas and each band's diffuse optics and layer coefficients, a caller builds once
per day (`build_radiation_structure`); each step evaluates only the beam's part, which follows the sun,
the emission, and the shortwave diffuse optics of crowns that carry snow. The optical-property kernels are in the
shared library `ed_optics_lib` (`src/share/functions/`); the assembly, the solver and the per-patch
entry point are together in `ed_canopy_radiation`.

## 1. Leaf-angle distribution and the G-function

How leaves are tilted decides how much light a canopy intercepts and how it scatters it. The leaf
inclination distribution (LIDF) is a two-parameter **Beta** density on the normalized inclination
$`t=\theta/(\pi/2)\in[0,1]`$ (Goel & Strebel 1984; the SCOPE / 4SAIL family, Verhoef 1984,
van der Tol et al. 2009). One family covers the Verhoef archetypes (planophile, erectophile,
plagiophile, extremophile, and uniform $=\mathrm{Beta}(1,1)$). ED-MORE uses it in place of ED2/CLM's
$`\phi_1/\phi_2/\bar\mu`$ and $`(1+\chi_L)^2`$ backscatter approximation.

The class weights are integrals of the unnormalized Beta kernel over the SCOPE 13-class inclination
grid, renormalized to sum to one (the normalizing constant cancels):

```math
w_c \;\propto\; \int_{t_{c-1}}^{t_c} t^{\,p-1}(1-t)^{\,q-1}\,dt , \qquad \sum_c w_c = 1 \qquad(1)
```

evaluated by a 64-panel midpoint rule (`beta_lidf` over `beta_log_kernel`). It needs no special
function and never evaluates the integrable endpoint singularities at $t=0,1$. A shape parameter below 1
makes the density infinite at that end, as for near-vertical wood ($q<1$ at 90°), where a midpoint
undercounts the end panel; that panel takes the exact integral of its singular factor instead,
$`\int_0^h s^{a-1}\,ds = h^a/a`$, times the other factor at its middle. The kernel is summed
relative to its largest value on the grid, so a narrow distribution (a spread of a few degrees, or 0),
whose unnormalized density would underflow, still sums to one. The mean and standard deviation of the
leaf angle, $`(\overline{\theta},\,\sigma_\theta)`$, map to $(p,q)$ by moment matching
(`moments_to_beta_params`).

Two quantities feed the two-stream optics. The **second moment**, independent of $\mu$, sets the split
between back and forward scattering:

```math
\mathrm{bf} \;=\; \langle\cos^2\theta_{leaf}\rangle \;=\; \sum_c w_c\,\cos^2\theta_c \qquad(2)
```

($`\mathrm{bf}=1`$ for horizontal leaves, $0$ for vertical, $1/3$ for spherical; `leaf_bf`). The **Ross
G-function**, the mean leaf-area projection toward the sun, depends on $\mu$ and uses the SCOPE
`volscatt` projection $`\chi_s(\theta_c,\mu)`$:

```math
G(\mu) \;=\; \sum_c w_c\,\chi_s(\theta_c,\mu), \qquad
k \;=\; \frac{G(\mu)}{\mu} \qquad(3)
```

`gfun_direct` returns $G(\mu)$; the direct-beam extinction coefficient is $`k=G(\mu)/\mu`$. $G$ does
not depend on the band, so `canopy_radiation` evaluates it once per PFT present and reuses it for every
cohort of that PFT and every beam band.

**The wood surface has its own angle distribution.** A stem or branch is a cylinder: its surface
elements' normals lie perpendicular to its axis, so a vertical trunk is a set of vertical elements and
a horizontal branch spreads its elements over every inclination. The wood takes the same Beta family as
the leaves, with its own mean and spread (`[pft].wood_angle_mean`, `wood_angle_std`), and so its own
$`\mathrm{bf}_{wood}`$ (eq. (2)) and $`G_{wood}(\mu)`$ (eq. (3)). The default, 75° ± 20°, is the
area-weighted inclination of the woody surface in unpublished terrestrial lidar (TLS) data: cylinder
models (QSMs) of two leaf-off temperate stands give 72–76° mean and 18–21° spread, most of the area
being the near-vertical stems. QSMs miss the finest twigs, which lie flatter. A cohort's beam
extinction weights the two by their clumped areas (eq. (6)), so the beam crosses its layer as
$`\exp[-(k_{leaf}\,\mathrm{ELAI} + k_{wood}\,\mathrm{EWAI})]`$. Near-vertical wood intercepts little
of a high sun and much of a low one; leaves at 45° have the opposite tendency. In a leafless canopy
this sets how the light under it changes with the sun.

## 2. Single-scatter albedo, asymmetry, and the scattering coefficients

For each PFT and band the $\mu$-independent optics are built once (`derive_rad_optics` over
`scatter_pair`):

```math
\omega = \rho + \tau, \qquad
g = \mathrm{bf}\,\frac{\rho-\tau}{\omega} \qquad(4)
```

($g=0$ for a perfect absorber, $\omega\to0$). For the **thermal band** the optics table takes
$`\rho = 1-\varepsilon`$ and $\tau=0$ (ED2/SCOPE convention), so $`\omega = 1-\varepsilon`$ and
$`g=\mathrm{bf}`$, with no special case.

**The crowns' snow.** With `[fast].canopy_water_on`, the share $s$ of a cohort's leaves and wood that
the ice in their surface water covers ([vegetation_energy_dynamics](vegetation_energy_dynamics.md), The
canopy's surface water) takes the snow's optics in the shortwave bands (`snow_on_surface`). Each
tissue's $\omega$ and $`\omega g`$ are its own and the snow's mixed by $s$, the snow's by eq. (4) with the
tissue's own $`\mathrm{bf}`$, as CLM5 mixes them (Lawrence et al. 2018, eqs. 2.3.5–2.3.7):

```math
\omega' = (1-s)\,\omega + s\,(\rho_s+\tau_s), \qquad
\omega' g' = (1-s)\,\omega\,g + s\,\mathrm{bf}\,(\rho_s-\tau_s)
```

The snow's $`\rho_s`$ and $`\tau_s`$ are `[fast].surf_snow_reflect_vis`, `surf_snow_transmit_vis`,
`surf_snow_reflect_nir` and `surf_snow_transmit_nir`: 0.4 and 0.4 in the visible and 0.2 and 0.2 in the
near infrared, Sellers et al. (1986)'s single-scatter albedos 0.8 and 0.4 with an upscatter of one
half. The snow brightens the crowns in the visible and darkens them in the near infrared, where it
scatters less than leaves do. The longwave keeps the tissues' emissivities.

For each cohort and band, `band_diffuse_optics` (and, for the beam, `blend_beam`) weights the leaf and wood optics by their
clumping-corrected areas $`\mathrm{ELAI}=\Omega_{leaf}\,\mathrm{LAI}`$,
$`\mathrm{EWAI}=\Omega_{wood}\,\mathrm{WAI}`$ (weights $`w_l=\mathrm{ELAI}/\mathrm{ETAI}`$,
$`w_w=\mathrm{EWAI}/\mathrm{ETAI}`$, $`\mathrm{ETAI}=\mathrm{ELAI}+\mathrm{EWAI}`$), then adds the
solar geometry:

```math
\omega = w_l\,\omega_{leaf} + w_w\,\omega_{wood}, \qquad
g = w_l\,g_{leaf} + w_w\,g_{wood} \qquad(5)
```

The diffuse light meets leaves and wood in proportion to their areas; the beam meets them in
proportion to the area each shows the sun, $`h_{leaf}=k_{leaf}\,\mathrm{ELAI}`$ and
$`h_{wood}=k_{wood}\,\mathrm{EWAI}`$ ($`k_{leaf}`$, $`k_{wood}`$ from eq. (3) with each tissue's own
LIDF). The beam's extinction $k$, its upscatter fraction $\beta_0$ and the albedo $`\omega_0`$ of what
it hits are therefore

```math
k = w_l\,k_{leaf} + w_w\,k_{wood}, \qquad
\beta = \tfrac12\,(1 + g), \qquad
\beta_0 = \tfrac12\!\left(1 + \frac{g}{k}\right), \qquad
\omega_0 = \frac{h_{leaf}\,\omega_{leaf} + h_{wood}\,\omega_{wood}}{h_{leaf}+h_{wood}} \qquad(6)
```

$\beta$ is the diffuse backscatter fraction and $\beta_0$ the direct-beam upscatter fraction
(computed for beam bands only); $\beta_0$ is the tissues' $`\tfrac12(1+g_t/k_t)`$ averaged by the beam
each intercepts. Like $g$ in $\beta$, which is averaged by area, it is a simplification: the exact
weight is the light each tissue scatters, $`h_t\,\omega_t`$, and the two differ where leaves and wood
scatter unlike amounts. With the wood at the leaves' angle, $`k_{wood}=k_{leaf}`$ and
$`\omega_0=\omega`$. The
routine also returns the **leaf absorption shares**, the fraction of what a cohort absorbs that lands
on leaves rather than wood: of the diffuse light by absorptivity $1-\omega$ and clumped area, of the
beam's first hit by absorptivity and the area the sun sees:

```math
\mathrm{leaf\_frac} = \frac{(1-\omega_{leaf})\,\mathrm{ELAI}}
{(1-\omega_{leaf})\,\mathrm{ELAI} + (1-\omega_{wood})\,\mathrm{EWAI}}, \qquad
\mathrm{beam\_leaf\_frac} = \frac{(1-\omega_{leaf})\,h_{leaf}}
{(1-\omega_{leaf})\,h_{leaf} + (1-\omega_{wood})\,h_{wood}} \qquad(7)
```

## 3. The single-band two-stream (adding) solve

`solve_band` (`ed_canopy_radiation`) is the one single-band solver. It works on the vertical stack of
cohort layers, ordered from the bottom (index 1) to the top (index n), with the sky above. Shortwave
bands carry a direct beam and no emission; the thermal band carries emission and no beam. The diffuse
multiple-scattering operator is the same in every band; only the source terms and the boundary
conditions differ. The solver uses the **adding** (layer-recursion) method: two sweeps whose cost grows
linearly with the number of layers, bottom-up for the reflectance and upward source of the stack below
each layer, then top-down for the fluxes. Each layer covers the whole ground (crown area index 1). A
layer's diffuse operator, the beam it scatters and its emission are each the exact solution for a
homogeneous layer, so the adding method is exact for the stack, and a uniform canopy's light does not
depend on how it is cut into cohorts.

**Diffuse reflectance and transmittance of a layer.** For a homogeneous layer of effective area index
ETAI (ELAI + EWAI), `layer_modes` gives the classical Stokes two-stream coefficients, with backward and
forward diffuse scattering $`\sigma_b=\omega\beta`$, $`\sigma_f=\omega(1-\beta)`$, attenuation
$`\mathrm{att}=1-\sigma_f`$:

```math
m=\sqrt{\mathrm{att}^2-\sigma_b^2},\quad
r_\infty=\frac{\mathrm{att}-m}{\sigma_b},\quad
e=e^{-m\,\mathrm{ETAI}} \qquad(8)
```

```math
t_{dd}=\frac{(1-r_\infty^2)\,e}{1-r_\infty^2 e^2}, \qquad
r_{dd}=\frac{r_\infty(1-e^2)}{1-r_\infty^2 e^2} \qquad(9)
```

($\omega$ is capped at $1-10^{-6}$ to avoid the conservative-scattering singularity at $\omega\to1$;
$`\sigma_b\to0`$ collapses to pure Beer attenuation with $r_{dd}=0$.) The layer absorbs the rest of the
diffuse light reaching a face,

```math
a_{dd}=1-r_{dd}-t_{dd}=\frac{(1-r_\infty)(1-e)}{1+r_\infty e} \qquad(9a)
```

**A thin layer.** $`r_{dd}`$ and $`a_{dd}`$ vanish with the layer's depth, and so must everything it
absorbs, scatters and emits: a cohort whose leaves have decayed to round-off, an area index of
$`10^{-18}`$, is still a layer. Computed as differences, $`1-e^2`$ and $`1-r_{dd}-t_{dd}`$ are 0 below
an area index of about $`10^{-16}`$, where $e$ rounds to 1, and round-off above it. So $1-e$, $`1-e^2`$
and the like are taken as $`-\mathrm{expm1}(-x)`$ (`exp_minus_one` in `ed_numerics`, its Taylor series
at small $x$), and every quantity below that vanishes with the depth is written in such factors.

**Direct beam.** The collimated beam attenuates by Beer's law from the top down,

```math
I^\downarrow_0(i) = I^\downarrow_0(i{+}1)\,e^{-k_i\,\mathrm{ETAI}_i} \qquad(10)
```

and inside a layer, at depth $x$ in area index, it scatters $`\omega_0 k S_0 e^{-kx}`$ into the
diffuse field, a fraction $\beta_0$ of it upward ($`S_0 = I^\downarrow_0(i{+}1)`$, the beam at the
layer's top; $`\omega_0`$ of eq. (6)).
The layer's up- and down-sources are the part of this light that leaves its top and its bottom. They
come from the two-stream equations solved through the layer's depth with no diffuse entering either
face (`beam_sources`, from the layer's coefficients of `layer_modes`). With the attenuation att and backscatter $`\sigma_b`$ of eq. (8), the
particular solution is

```math
u_p = a\,e^{-kx},\quad d_p = b\,e^{-kx},\qquad
a = \frac{\omega_0 k S_0\,[\beta_0(\mathrm{att}-k) + \sigma_b(1-\beta_0)]}{m^2-k^2},\quad
b = \frac{\omega_0 k S_0\,[(1-\beta_0)(\mathrm{att}+k) + \sigma_b\beta_0]}{m^2-k^2} \qquad(11)
```

The diffuse modes $`e^{-mx}`$ and $`e^{m(x-\mathrm{ETAI})}`$, in the ratio $`r_\infty`$ of up to
down, take the boundary conditions. $k = m$ is a removable singularity, avoided by moving $k$ off $m$ by
a relative $`10^{-6}`$. With $`e_k=e^{-k\,\mathrm{ETAI}}`$ and $`D=1-r_\infty^2e^2`$, the light leaving
the top and the bottom is

```math
s^b_{up}=\frac{r_\infty(1-e^2)\,(r_\infty e\,e_k\,a-b)}{D}+a\,(1-e\,e_k) \qquad(11a)
```

```math
s^b_{dn}=\frac{b\,\big[(e_k-e)+r_\infty^2\,e\,(1-e\,e_k)\big]-r_\infty\,a\,e_k\,(1-e^2)}{D} \qquad(11b)
```

written in the three factors that vanish with the depth (the smaller exponential carries $`e_k-e`$, so
nothing overflows). Summed as the solution's terms instead, they cancel to round-off of the beam's size
in a layer whose $e$ and $`e_k`$ round to 1.

A thin layer's sources tend to the single-scatter split, $`\beta_0\,\omega_0\,\Delta I`$ up and
$`(1-\beta_0)\,\omega_0\,\Delta I`$ down of the beam it intercepts. A thick layer's do not, because light
scattered deep in the layer is absorbed on its way out. Injecting the single-scatter split at the faces
instead would make the result depend on how the canopy is cut into cohorts; the exact source gives the
same albedo for any cut.

For the thermal band each layer adds a blackbody source $`a_{dd}\,\sigma T^4`$ to both
faces. Each tissue emits at its absorptivity (Kirchhoff's law), so a cohort's $`\sigma T^4`$ is the
mean of its tissues' at their start-of-step temperatures, weighted as their absorption is, by the
thermal band's `leaf_frac` (eq. (7)):
$`\sigma T^4 = \mathrm{leaf\_frac}\,\sigma T_{leaf}^4 + (1-\mathrm{leaf\_frac})\,\sigma T_{wood}^4`$. The
longwave field therefore sees both tissues.

**The recursion.** The bottom-up sweep builds the reflectance $`r_{bel}`$ and upward source $`s_{bel}`$
of the growing stack {ground + layers $1..i$}. It starts from the ground reflectance and the ground's
upward source (thermal emission plus the reflected direct beam reaching the ground):

```math
r_{bel}(i) = r_{dd}(i) + \frac{t_{dd}(i)^2\,r_{bel}(i{-}1)}{1-r_{bel}(i{-}1)\,r_{dd}(i)},\qquad
s_{bel}(i) = s_{up}(i) + t_{dd}(i)\,\frac{s_{bel}(i{-}1)+r_{bel}(i{-}1)\,s_{dn}(i)}{1-r_{bel}(i{-}1)\,r_{dd}(i)}
\qquad(12)
```

The top-down sweep, which starts from the incident diffuse radiation at the canopy top, then recovers
the upward and downward diffuse fluxes at every interface. The radiation **absorbed by a layer** is what
its own absorptances take of the light reaching it, less its emission from both faces:

```math
A_i = \big(\Delta I_i - s^b_{up}(i) - s^b_{dn}(i)\big)
      + a_{dd}(i)\,\big(d^\downarrow_{in}(i)+u^\uparrow_{up}(i)\big)
      - 2\,a_{dd}(i)\,\sigma T_i^4,\qquad
\Delta I_i = I^\downarrow_0(i{+}1)\,\big(1-e^{-k_i\,\mathrm{ETAI}_i}\big) \qquad(13)
```

(the emission term in the thermal band only). This is the flux divergence, beam and diffuse in less
out, term by term: what leaves a layer is $`r_{dd}`$ and $`t_{dd}`$ of what enters it plus its sources.
The divergence itself is a difference of the column's fluxes, hundreds of W m⁻², so for a thin layer it
is their round-off, about $`10^{-13}`$ W m⁻² whatever the layer's area: for leaves of an area index of
$`10^{-18}`$, a thousand times what they absorb, which their energy balance turns into a temperature
hundreds of kelvin off. Eq. (13) keeps every term proportional to the layer's area, and the band's
energy then closes to round-off rather than by construction.

The solver also returns the downwelling flux below the canopy $`d_{ground}`$, the upwelling flux from
the ground $`u_{ground}`$, and the patch **albedo**, the upward flux leaving the top over the total
incident flux.

## 4. Ground optics and the returned fluxes

This section gives the lower boundary of the two-stream and the fluxes `canopy_radiation` returns.

`ground_optics` closes the two-stream at the bottom. For a shortwave band the ground reflectance is the
per-band soil albedo and its emission is zero. For the thermal band the reflectance is
$1-\varepsilon_{soil}$ and the emission is $`\varepsilon_{soil}\,\sigma\,T_{soil}^4`$. Its input
(`ground_optics_env_t`) is **the ground's surfaces mixed**: the water layer (snow, ice or standing
water), the litter and the bare soil, each exposed over its share of the ground, its cover times the
gaps of the layers above it (the ground's analogue of a sunlit fraction). The driver weights their
per-band albedos and emissivities by those shares, as flat layers lying on one another share their
gaps, so a layer that comes or goes changes the ground continuously. The mixed ground emits at the
temperature at which its emissivity emits what the surfaces emit at their own temperatures. What
reaches the ground in each band is then shared among the surfaces at their own optics, and in their
balances each layer forms its longwave at its own temperature, the one it emits at here: the layers'
after the ground's stage, which runs before the two-stream, and the top soil node's at the step's
start ([ground_surface_layers](ground_surface_layers.md), "The ground's radiation"). The tissues and
the ground surfaces hold that longwave over the fast step, so the net radiation their balances book
is the two-stream's ([vegetation_energy_dynamics](vegetation_energy_dynamics.md), "The longwave is
held over the step"). Standing water changes
the albedo through the water layer's optics, and the bare soil's own albedo follows its top layer's
water.

**The bare soil's albedo** in each shortwave band is CLM5's (Lawrence et al. 2018, eq. 2.3.61, after
Lawrence & Chase 2007): its colour class's saturated albedo, raised as its top layer dries, up to the
class's dry albedo:

```math
\alpha_{soil} = \min\big(\alpha_{dry},\ \alpha_{sat} + \max(0,\ a - b\,\theta_1)\big) \qquad(14)
```

with $`\theta_1`$ the top soil layer's volumetric water, ice included (`soil_surface_albedo`). With
CLM5's $a = 0.11$ and $b = 0.40$, a top layer wetter than 0.275 is at its saturated albedo. The 20
colour classes, which CLM5 maps at 0.25° (its `mksrf_soilcolor` dataset, built from MODIS albedo), give
the dry and saturated albedos ([soil] `albedo_vis_dry`, `albedo_nir_dry`, `albedo_vis_saturated`,
`albedo_nir_saturated`; class 9 by default):

| Class | Dry VIS | Dry NIR | Saturated VIS | Saturated NIR |
|---|---|---|---|---|
| 1 | 0.36 | 0.61 | 0.25 | 0.50 |
| 2 | 0.34 | 0.57 | 0.23 | 0.46 |
| 3 | 0.32 | 0.53 | 0.21 | 0.42 |
| 4 | 0.31 | 0.51 | 0.20 | 0.40 |
| 5 | 0.30 | 0.49 | 0.19 | 0.38 |
| 6 | 0.29 | 0.48 | 0.18 | 0.36 |
| 7 | 0.28 | 0.45 | 0.17 | 0.34 |
| 8 | 0.27 | 0.43 | 0.16 | 0.32 |
| 9 | 0.26 | 0.41 | 0.15 | 0.30 |
| 10 | 0.25 | 0.39 | 0.14 | 0.28 |
| 11 | 0.24 | 0.37 | 0.13 | 0.26 |
| 12 | 0.23 | 0.35 | 0.12 | 0.24 |
| 13 | 0.22 | 0.33 | 0.11 | 0.22 |
| 14 | 0.20 | 0.31 | 0.10 | 0.20 |
| 15 | 0.18 | 0.29 | 0.09 | 0.18 |
| 16 | 0.16 | 0.27 | 0.08 | 0.16 |
| 17 | 0.14 | 0.25 | 0.07 | 0.14 |
| 18 | 0.12 | 0.23 | 0.06 | 0.12 |
| 19 | 0.10 | 0.21 | 0.05 | 0.10 |
| 20 | 0.08 | 0.16 | 0.04 | 0.08 |

`canopy_radiation` (the per-patch entry point) loops over the bands, blends the optics per cohort and
passes each band to `solve_band`.

**Co-dominant cohorts share a layer.** Cohorts of exactly equal height form one radiative layer. Its
ETAI is the sum of the members', its $\omega$, $g$ (hence $\beta$, $\beta_0$) and $k$ are ETAI-weighted
means of theirs, its $`\omega_0`$ the mean weighted by the beam each intercepts, $`k_i\,\mathrm{ETAI}_i`$,
and its $`\sigma T^4`$ is weighted, as within a cohort, by the absorptivity-weighted area
$`(1-\omega_i)\,\mathrm{ETAI}_i`$. The solve's absorbed flux $`A_\ell`$ is net of the layer's emission.
Every member of the layer meets the same radiation, which it absorbs in two parts. The beam's first
hit, $`B_\ell=(1-\omega_{0,\ell})\,\big(I^\downarrow_0(\ell{+}1)-I^\downarrow_0(\ell)\big)`$, goes to
the members by the absorptivity-weighted area the sun sees; the rest, diffuse light, plus the emission
$`E_\ell=\sum_{j\in\ell}E_j`$ of its members, by absorptivity-weighted area (the weight `leaf_frac` is
built from); and each member is charged its own emission:

```math
A_{b,i} = \underbrace{B_{b,\ell}\,\frac{(1-\omega_{0,i})\,k_i\,\mathrm{ETAI}_i}{\sum_{j\in\ell}(1-\omega_{0,j})\,k_j\,\mathrm{ETAI}_j}}_{B_{b,i}}
          + \big(A_{b,\ell}+E_{b,\ell}-B_{b,\ell}\big)\,\frac{(1-\omega_i)\,\mathrm{ETAI}_i}{\sum_{j\in\ell}(1-\omega_j)\,\mathrm{ETAI}_j}
          - E_{b,i}
\qquad(15)
```

A cohort's emission is its tissues', each from both faces of its area at its absorptivity,
$`E^{leaf}_{b,i} = 2\,(1-\omega_{leaf})\,\mathrm{ELAI}_i\,\sigma T_{leaf}^4`$ and
$`E^{wood}_{b,i} = 2\,(1-\omega_{wood})\,\mathrm{EWAI}_i\,\sigma T_{wood}^4`$, zero in a shortwave
band. Every member sees the light reaching the layer's top. A one-member layer is exactly the per-cohort
solve. Stacking tied cohorts instead would put whichever sorts first on top, so the light split between
PFTs would follow the PFT index rather than the ecology; the canopy total hardly changes, so only the
split between the tied cohorts would show it. Ties arise at recruitment, when PFTs recruit at the same
`min_recruit_height`.

`canopy_radiation` then splits each cohort's absorbed radiation into leaves and wood the same way:
they share its first hit of the beam $`B_{b,i}`$ by `beam_leaf_frac` and the rest it takes in by
`leaf_frac` (eq. (7)), and each is charged its own emission:

```math
A^{leaf}_{b,i} = B_{b,i}\,\mathrm{beam\_leaf\_frac}_i + \big(A_{b,i}+E_{b,i}-B_{b,i}\big)\,\mathrm{leaf\_frac}_i - E^{leaf}_{b,i}
\qquad(16)
```

and the wood the complement. In a shortwave band, steep wood under a high sun therefore takes less of
the beam than its area's share, and more under a low sun. In the thermal band, which has no beam, it is
exact for the
two-stream's well-mixed layer: leaves and wood meet the same radiation through its depth and absorb it
in the proportion `leaf_frac`, and the solve's net is what the layer absorbs less what it emits. Wood
warmer than its leaves therefore warms them: with the sky, the ground and the leaves at one temperature
and the wood warmer, the leaves gain longwave and the wood loses it. Splitting the cohort's net by
`leaf_frac` alone would charge the cool leaves a share of the warm wood's emission.

A patch with no resolvable cohorts short-circuits: all radiation reaches the ground, and the albedo is
the ground's alone.

**PAR passed to photosynthesis.** The absorbed leaf VIS $`A^{leaf}_{\mathrm{VIS},i}`$ is an absorbed
flux, but the leaf gas-exchange kernel takes incident PAR, because it applies the leaf absorptance
itself when it forms the electron-transport light $`I_2`$ ([leaf_gas_exchange](leaf_gas_exchange.md)
§2). The fast step (`canopy_ground_radiation` in `ed_fast_integ_radiation`) therefore passes
$`A^{leaf}_{\mathrm{VIS}} / \alpha_{leaf}`$ as the incident-equivalent PAR. Passing the absorbed flux
would apply the absorptance twice. The absorbed leaf and wood shortwave and longwave go to the energy
balance as absorbed, with no division.

The division and the kernel's product cancel, in the C3 and the C4 pathway alike: the light the leaves
use is the VIS the two-stream absorbs, whatever $`\alpha_{leaf}`$ is. So `leaf_absorptance` does not
change the canopy's photosynthesis, apart from round-off, and must not be calibrated. It changes only the
incident-equivalent PAR the diagnostics report (`mean_abs_par_co`, `mean_leaf_par_co`), and a leaf
computed alone from an incident PAR, as the Python leaf API does.

## Surface radiative fluxes on the diagnostic path

To compare a run with a radiometer or a satellite product, the output carries the top-of-canopy
shortwave and longwave fluxes. The two-stream forms the upward flux every step as
`albedo(b) x incid(b)` for each band $b$. Five variables carry it:

| variable | meaning |
|---|---|
| `mean_sw_in_vis_py`, `mean_sw_in_nir_py` | incident shortwave at canopy top, per band |
| `mean_sw_up_vis_py`, `mean_sw_up_nir_py` | upwelling shortwave leaving the canopy top |
| `mean_lw_up_py` | upwelling longwave leaving the canopy top, the two-stream's own, with every tissue and ground surface emitting at its start-of-step temperature; the reported net radiation is the sky's radiation in less these upwelling fluxes ([vegetation_energy_dynamics](vegetation_energy_dynamics.md), "What the output reports") |

The output holds fluxes and not a time-averaged albedo. A period-mean albedo is the mean of a ratio,
which is not the ratio of the means, and at night the shortwave ratio is 0/0. The albedo a reader
wants, and what a satellite product reports, is

```math
\alpha_b = \frac{\sum_t \mathrm{SW}^\uparrow_b}{\sum_t \mathrm{SW}^\downarrow_b} \qquad(17)
```

over the period of interest. The contrast between the low VIS and high NIR albedo is the vegetation
red edge: chlorophyll absorbs the visible and leaves scatter the near-infrared, the signal that
vegetation indices are built on. A snow-covered ground raises both.

## Parameters

| Symbol | Source | Meaning |
|---|---|---|
| $`\overline{\theta}, \sigma_\theta`$ | `[pft].leaf_angle_mean`, `leaf_angle_std` | mean and standard deviation of the leaf inclination [deg] |
| $`\overline{\theta}_{wood}, \sigma_{\theta,wood}`$ | `[pft].wood_angle_mean`, `wood_angle_std` | the same for the wood surface [deg]; default 75, 20 (unpublished TLS cylinder models) |
| $p, q$ | derived from each mean and std (`moments_to_beta_params`) | Beta shape parameters, leaves and wood |
| $`\rho_{leaf},\tau_{leaf}`$ | `[pft].leaf_reflect_vis`, `leaf_reflect_nir`, `leaf_transmit_vis`, `leaf_transmit_nir` | leaf reflectance and transmittance |
| $`\rho_{wood},\tau_{wood}`$ | `[pft].wood_reflect_vis`, `wood_reflect_nir`, `wood_transmit_vis`, `wood_transmit_nir` | wood reflectance and transmittance |
| $`\varepsilon_{leaf},\varepsilon_{wood}`$ | `[pft].leaf_emissivity`, `wood_emissivity` | longwave: $`\rho=1-\varepsilon,\ \tau=0`$ |
| $`\rho_s,\tau_s`$ | `[fast].surf_snow_reflect_vis`, `surf_snow_reflect_nir`, `surf_snow_transmit_vis`, `surf_snow_transmit_nir` (0.4, 0.2, 0.4, 0.2: Sellers et al. 1986) | the crowns' snow's reflectance and transmittance |
| $`\Omega_{leaf},\Omega_{wood}`$ | `[pft].leaf_clumping`, `wood_clumping` | clumping factors in $(0,1]$ |
| $`\varepsilon_{soil}`$ | `[soil].ground_emissivity` (0.96, CLM5's soil, Lawrence et al. 2018, §2.4) | the bare soil's thermal emissivity |
| $`\alpha_{dry},\alpha_{sat}`$ | `[soil].albedo_vis_dry`, `albedo_nir_dry`, `albedo_vis_saturated`, `albedo_nir_saturated` (0.26, 0.41, 0.15, 0.30: CLM5's class 9) | the bare soil's shortwave albedo per band, dry and saturated (eq. (14)) |
| $a, b$ | `[soil].albedo_moisture_offset`, `albedo_moisture_slope` (0.11, 0.40 per m³/m³: CLM5's) | the rise of the bare soil's albedo as its top layer dries (eq. (14)) |
| $`\alpha_{leaf}`$ | `[leaf_physiology].leaf_absorptance` | leaf VIS absorptance (the PAR conversion above); it cancels in the canopy's photosynthesis, so it is not a calibration key |

## Code map

| Concept | Routine |
|---|---|
| Beta LIDF and its parameters | `ed_optics_lib`: `beta_lidf`, `beta_log_kernel`; `ed_pft_derive`: `moments_to_beta_params` |
| moments $`\mathrm{bf}`$, $G(\mu)$ | `ed_optics_lib`: `leaf_bf`, `gfun_direct` |
| $\omega, g$ single-scatter pair | `ed_optics_lib`: `scatter_pair` |
| per-PFT optics table ($\omega, g$), eq. (4) | `ed_pft_derive`: `build_rad_optics`, `derive_rad_optics`, once at load onto the PFT table (`cfg%pft%optics`) |
| per-cohort blend ($\beta, \beta_0, k, \omega_0$, `leaf_frac`, `beam_leaf_frac`), eqs. (5)–(7) | `ed_canopy_radiation`: `band_diffuse_optics` (diffuse), `blend_beam` (beam) |
| the canopy's structure and diffuse optics, once per day | `ed_canopy_radiation`: `build_radiation_structure` (`rad_structure_t`); `ed_fast_integ_frozen`: `build_day_structure` |
| the crowns' snow's optics on the leaves and wood | `ed_canopy_radiation`: `snow_on_surface`; its cover `ed_canopy_water`: `intercept_cohort` |
| ground reflectance and emission | `ed_canopy_radiation`: `ground_optics` (`ground_optics_env_t`) |
| the bare soil's albedo by colour and water, eq. (14) | `ed_ground_surface_lib`: `soil_surface_albedo`; `ed_fast_integ_radiation`: `canopy_ground_radiation` |
| single-band adding solve, eqs. (8)–(13) | `ed_canopy_radiation`: `solve_band`, `layer_modes`, `beam_sources`; `ed_numerics`: `exp_minus_one` |
| the per-patch entry point, tied-cohort layers, each tissue's emission and the leaf/wood split, eqs. (15)–(16) | `ed_canopy_radiation`: `canopy_radiation` |
| cohorts of one height are one layer (as in the wind and the overtopping LAI) | `ed_numerics`: `equal_height_layers` |
| types | `ed_pft_params`: `rad_pft_optics_t` and the bands `RAD_VIS`, `RAD_NIR`, `RAD_LW`; `ed_canopy_radiation`: `rad_env_t`, `rad_out_t`, `ground_optics_env_t` |
| fast-loop join (PAR conversion, cohorts bottom to top, top-of-canopy fluxes) | `ed_fast_integ_radiation`: `canopy_ground_radiation` |
| the ground's surfaces' exposed shares, their mixed optics, and each one's radiation | `ed_ground_optics`: `ground_exposed_shares`, `ground_optics_mix`, `surface_shortwave`; `ed_ground_surface_lib`: `exposed_shares` |

## References

- Longo et al. (2019), *GMD* 12:4309: ED-2.2 technical description (the `icanrad=2` two-stream).
- Liou (2002), *An Introduction to Atmospheric Radiation*, ch. 6: two-stream theory.
- Verhoef (1984), *Remote Sens. Environ.* 16:125–141: SAIL, the diffuse two-stream layer operator.
- van der Tol et al. (2009), *Biogeosciences* 6:3109: SCOPE (leaf angle and `volscatt`).
- Goel & Strebel (1984), *Agron. J.* 76:800: Beta leaf-inclination distribution.
- ED2 `../ED2/ED/src/dynamics/twostream_rad.f90`.
- Lawrence, D. et al. (2018), *Technical Description of version 5.0 of the Community Land Model (CLM)*, NCAR, §2.4: the soil's longwave emissivity; §3.2.2, eq. 2.3.61: the soil's albedo by colour and water.
- Sellers, P. J., Mintz, Y., Sud, Y. C. & Dalcher, A. (1986), A simple biosphere model (SiB) for use within general circulation models, *J. Atmos. Sci.* 43(6):505–531, doi:10.1175/1520-0469(1986)043<0505:ASBMFU>2.0.CO;2: the optics of snow on the canopy, as CLM5 takes them (Lawrence et al. 2018, §2.3.1).
- Lawrence, P. J. & Chase, T. N. (2007), Representing a new MODIS consistent land surface in the Community Land Model (CLM 3.0), *J. Geophys. Res.* 112, G01023: the soil colour classes.
