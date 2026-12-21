# Soil and plant water: one network

Each `dt_fast`, one patch's water is solved as a single network: the ponded surface water, the litter on the soil, every soil layer, and each cohort's wood and leaves are **stores**, joined by **paths** along which water flows down its potential gradient. This page says how the stores and paths are joined and solved, and what the solve conserves. The stores' curves (how much water a store holds at a given potential) and the paths' flow laws are in [soil_biophysics](soil_biophysics.md) (retention curves and the soil's boundary processes) and [plant_hydraulics](plant_hydraulics.md) (tissue pressure–volume curves, xylem vulnerability and root geometry).

Potentials are in **MPa** and water in **kg m⁻² of ground**. A soil layer's potential is its matric potential; its total head adds $`\rho g z`$ ($`\rho g`$ = `grav_head`, $z<0$ below the surface).

## 1. The network

| Store | Holds | Joined to |
|---|---|---|
| pond (core node 1) | the water layer's free water, $`W = \rho\,S(h)`$ | its inflow; the litter, or soil layer 1 |
| the litter, a porous layer (core node 2) | $`\rho\,d\,\theta`$ | the pond above and soil layer 1 below; its own evaporation |
| soil layer $k$ (core node $1+n_p+k$) | $`\rho\,\Delta z_k\,\theta_k`$ | layers $k\pm1$; every cohort rooting in it; evaporation (layer 1); drainage (bottom layer) |
| a cohort's wood | sapwood + fine-root water of all its plants | its rooted layers; its leaves |
| a cohort's leaves | leaf water of all its plants | its wood; transpiration |

The pond, the porous layers and the soil layers are the **core**. Each cohort is a **group** of two stores that touch only each other and the core, and the core only through the wood. The linear solve exploits that structure (§3). The pond is the free water of the ground's water layer, and the porous layer is its litter ([ground_surface_layers](ground_surface_layers.md)), a node where it holds matter; $`n_p`$ is 0 or 1, set each step, and without a porous layer the network is the pond and the soil. The network moves water only: the heat it carries is the energy solves' (§5).

The paths:

- **Faces of the chain** — between the pond, the litter and the soil layers, each side of a face is a
  half-cell of its own node's material, from the node to the face, whose steady flow is exact in that
  material's Kirchhoff potential ([soil_biophysics](soil_biophysics.md) eq. (3), "The faces"). Between
  two materials the face's head is where the halves carry one flow, and the face takes the flow of the
  half that limits it. The pond's face is the top node's half-cell from the pond's head; below zero head
  it follows its zero-head line, so an empty pond's head is the ground's spare capacity (eq. (4)). Every
  face is two-way: a node pushed past saturation exfiltrates to the pond. The roots take nothing from the
  litter.
- **Root uptake** — from layer $k$ into a cohort's wood, $`u_k = g_k\,K_k\,r\!\left(\psi_k + \rho g z_k -
  \psi_W\right)`$, with $`g_k`$ the cohort's Gardner single-root geometry in the layer
  ([plant_hydraulics](plant_hydraulics.md) §4) and $r$ the ramp below. **No hydraulic
  redistribution:** a layer drier than the wood gives nothing and takes nothing.
- **Xylem** — sapflow from wood to leaves, $`s = K_{eff}\,(\psi_W - \psi_L - \rho g H)`$, with the
  Kirchhoff mean conductance $`K_{eff} = k_{cond}\,[\Phi(\psi_W)-\Phi(\psi_L)]/(\psi_W-\psi_L)`$ (its
  midpoint expansion as the two potentials meet), plus a $10^{-12}$ share of $`k_{cond}`$ so a fully
  embolised cohort's leaves stay joined to its wood. It is the exact steady flux without gravity; with
  it, it overstates that flux where the xylem is embolised and the head is a large share of the drop, by a few percent at most on realistic ranges
  ([plant_hydraulics](plant_hydraulics.md) §3).
- **Boundaries** — the free water the water layer passes on, into the pond; evaporation from layer 1 and from every porous layer, each by the soil's
  law (Philip's pore humidity, implicit in the store's potential, with its supply limit at residual)
  through its own path, its dried top (the Swenson–Lawrence dry-surface-layer resistance) and the open
  pores of the porous layers above it, up to a ground-surface node, one for each column of the ground under
  a surface's exposed share, that passes their sum to the canopy air through the ground's one aerodynamic
  leg (`ground_vapour`; [soil_biophysics](soil_biophysics.md), "The
  soil water column"), each store's flux implicit in every evaporating store's unknown; drainage out of the bottom layer
  (`[soil].water_bottom_bc`: drainage at a factor of free drainage, 1 to 0 for bedrock, or a head-driven
  two-way aquifer); and each cohort's transpiration out of its leaves.

Every flow is written with its derivatives in each store's unknown, so Newton's Jacobian is exact. Every switch in a flow is smoothed (C¹), so the flows put no corner in Newton's way. Five corners remain, all in the curves: the pressure–volume curve's slope at the turgor-loss point, Campbell's air-entry switch, van Genuchten's conductivity slope at the two ends of its wet-end line (for $n<2$ a slope that would otherwise have no bound, [soil_biophysics](soil_biophysics.md) eq. (2)), the water a frozen layer holds once the liquid fills the pores the ice leaves, and a frozen layer's start, below which its ice supplies the water (the melt plateau; there only the potential's slope breaks, as the plateau stores at the liquid's slope, [soil_biophysics](soil_biophysics.md) "Frozen soil"). The ramp (`smooth_max0`, a cubic that matches value and slope at both ends) is:

```math
r(x) = \begin{cases} 0 & x \le 0\\ x\,t\,(2-t),\ t = x/w & 0 < x < w\\ x & x \ge w \end{cases}
\qquad w = 10^{-2}\ \text{MPa (uptake)},\ \tfrac{1}{10}\ \text{of the gravity term's path (a face's gravity term)} \qquad(1)
```

The uptake corner's width is a numerical choice. At night the wood comes into equilibrium with its wettest layers, which then sit inside the corner, where the slope $r'$ is small. The narrower the corner, the more Newton linearises those layers as almost unresponsive, so at dawn or in changing rain it moves the wood's potential too far and backtracks. At $`10^{-2}`$ MPa the corner is still 10–100 times smaller than the 0.1–1 MPa a root works across, and it changes uptake only where the driving force is below 0.01 MPa, mainly the last approach to the night's equilibrium. The gravity term's path is the one its Kirchhoff potential spans (`half_gravity`): the top node's half-cell at the pond's face, each half-cell on the two sides of a face between two materials, and the whole path between the two nodes where both are of one material ([soil_biophysics](soil_biophysics.md) eqs. (3)-(4)).

## 2. The stores and their unknowns

Each store is solved in the unknown in which its curve is best behaved:

- A **soil layer** uses its effective saturation $S_e$ on the dry side and its potential on the wet
  side, joined at the curve's point of largest capacity: $`S_e = (1+m)^{-m}`$ for van Genuchten (the join is C¹) and the air-entry point for Campbell (the water's slope jumps there). Above saturation the layer stores water through a specific storage $`S_s = 10^{-4}`$ m⁻¹ (`SOIL_SPECIFIC_STORAGE`), so a layer pushed past saturation raises its potential and sends the excess up to the pond and down to the next layer: there is no saturation clip. Dry, $S_e > 0$ always, and the potential falls without bound towards $`\theta_{res}`$, so no flow can empty a layer and ground evaporation stops by itself. A frozen layer's ice is held over the step: the unknown measures the liquid, which takes the curve's potential at its own content; the ice adds its water and impedes the conductivity; and once the liquid fills the pores the ice leaves, the layer holds no more water while its head rises to zero. Water drawn below the liquid the layer starts with melts its ice instead: on this melt plateau the unknown measures the ice, the potential and conductivity stay the start's, and only once the ice is gone does the liquid fall, on its curve stretched over the unknown's last half ([soil_biophysics](soil_biophysics.md), "Frozen soil").
- A **tissue** uses its symplastic relative water content $R$, on which the pressure–volume curve is
  linear in water and has a finite slope $d\psi/dR$ everywhere. A store that can hold no water, a
  leafless cohort's leaves or a moss's wood, holds none; its $R$ is the one at which it rests at the
  other store's potential across the crown's gravity head, so it stays defined
  ([plant_hydraulics](plant_hydraulics.md) §2, "An empty store").
- **Between slow steps** an operator that only re-derives a tissue's biomass (a rising specific leaf area, a fusion or split) leaves its water **mass** as it is, and the potential is read again on the new capacity. Growth, birth and loss move water:
  - **Growth takes its water from the soil** (`fill_growth_water`). After the commit, each surviving plant's wood store (its sapwood and fine roots) is refilled to the potential it held before the step, and its new leaves are filled to that potential less the crown's gravity head ([plant_hydraulics](plant_hydraulics.md) eq. (2)).
    - The water comes from the soil layers the cohort's fine roots reach ([plant_hydraulics](plant_hydraulics.md) eq. (13)), each in proportion to its spare liquid, the liquid above its air-dry content (`PSI_AIR_DRY`; `draw_root_zone_water`). A layer asked for more than it spares gives what it spares.
    - It leaves each layer as liquid at the layer's temperature and carries that enthalpy into the wood. The wood passes the new leaves theirs at its own temperature, and the tissues' and the layers' temperatures are read again from their energies. The site's water and energy are unchanged: the slow ledger checks the transfer in a phase of its own ([conservation](conservation.md) §3), and the output books it as `mean_growth_water_py` ([diagnostics](diagnostics.md) §4).
    - So a wood store starts the next fast step at the potential it ended the last one, near equilibrium with the soil it is wired to. A store diluted by its own growth would instead start drier than its soil, and a store that relaxes in microseconds, such as a sedge's fine roots over wet soil, would refill in one stiff burst the water solver resolves only with very short steps.
    - What the soil cannot give (frozen or dry layers, or a cohort without fine roots) the store does not get, and the new leaves take their water from the wood, which ends drier. A moss has no wood store and no roots, so its new leaves come with no water: its cells' water spreads over them, and the water on its shoots refills them at the next fast step.
  - **Birth.** A cohort is born in its patch's state (`patch_physical_state`): at the canopy-air temperature, holding the water its tissues hold at the potential of the patch's top soil layer, the one the stomatal predawn potential is seeded with. Cohorts made at setup are born in the patches' seeded stores and settled again once the stand is final (`init_fast_state`). A recruit's water comes from the soil layers its fine roots reach, as growth's does, at the enthalpy it leaves them with; what they cannot give is drawn from outside the model, like its tissues' heat, and the slow ledger declares it.
  - **Loss.** Tissue lost to turnover takes its water with it, in proportion to the carbon lost (`shed_turnover_water`): shed leaves take that share of the leaf store, and shed fine roots that share of their own part of the wood store, the fraction $`B_{root}/(B_{sap}+B_{root})`$ of it, so the store keeps its water per unit of carbon. A plant that dies takes all of its own (`shed_mortality_water`). An operator that shrinks a store without touching its water (a rising specific leaf area resorbing leaf carbon, a fusion or split re-deriving the sapwood ring) can leave more than the store can hold; before the fast loop, the water above its saturated content is shed as well (`shed_excess_tissue_water`).

  All shed water reaches the ground as `shed_water_rate`, with the enthalpy it left its tissues with (`shed_water_enth`, at the temperature of each tissue it was in or on), and the slow ledger books every amount.
- A **porous layer** is a soil layer to the solver: its unknown and water relations are a soil layer's, on its material's retention curve at its depth $`d = M/\rho_b`$, rebuilt each step (`surface_layer_curve`). Its energy freezes its water on that curve, as a soil layer's does, so its ice is held over the step as a soil layer's is: its liquid lies on its freezing curve at its temperature (`soil_liquid_capacity`), the rest ice. A layer holding less than its residual, a porous layer (litter just arrived, dry) or a soil layer (a state the slow step or a restart leaves), carries the water it lacks as an offset over the step, one rule held with its ice (`soil_ice_state`): its unknown starts at its curve's dry end, its water is the curve's less the lack, so its mass is exact and its potential the dry end's.
- The **pond** uses its head $h$, with a depression store of depth $\delta$ = 1 mm (`POND_DEPRESSION_DEPTH`): $S(h) = 0$ for $h\le0$, $h^2/2\delta$ for $0<h<\delta$, $h-\delta/2$ above. An empty pond holds nothing and its head follows the node below. It starts each step empty, its inflow the free water the water layer passes on over the step, so a trace pond over dry ground empties within the step; what it holds at the step's end is the water layer's free water again.

The read-offs that report a store's potential from its water, for output and at setup, floor a soil layer's $S_e$ at 10⁻⁹ and a tissue's $R$ at 10⁻⁴, so a reported potential stays finite. The solver's curves have no floor; it keeps every $S_e$ and $R$ above zero itself.

## 3. The solve

Over one `dt_fast`, the network is advanced by **implicit Euler on sub-steps**. A sub-step of length $h$ solves the water balance of every store at its end,

```math
\frac{W_i(\tau) - W_i^{start}}{h} - F_i(\tau) = 0 \qquad(2)
```

with $F_i$ the net inflow, by **Newton** in the unknowns $\tau$:

- The Newton matrix $`J = \partial W/\partial\tau\,/h - \partial F/\partial\tau`$ is solved by eliminating each cohort onto the core (`ed_linear_algebra`, a block arrowhead system): each cohort's 2×2 block is inverted in closed form, its rank-one Schur update is folded into the core, and the core (pond, litter and soil layers) is LU-factored. The cost grows as cohorts × layers, not as (cohorts + layers)³.
- Each cohort is eliminated nonlinearly too: Newton moves the core, and every evaluation of its trial steps solves each cohort's own two balances at the core's trial state ("Cohorts", below), so the matrix above, taken at the balanced cohorts, is the Jacobian of the core's balances with the cohorts solved (the implicit-function theorem). The answer is the whole network's implicit Euler balance, each cohort's storage in it.
- A Newton step takes no soil layer or tissue more than 90 % of the way to empty, keeps every soil layer's unknown above $`10^{-12}`$ (far below any frozen layer's melt plateau, far above the denormals whose powers the conductivity's slope cannot take), and moves no dry layer's $S_e$ or tissue's $R$ by more than 0.2; an Armijo line search on the sum of squared, scaled imbalances then backtracks it if needed.
- Newton has converged when every store's imbalance over the sub-step is below 1 % of the step's absolute water tolerance.

What drives the network is held over the step: the rain, each cohort's transpiration demand, each layer's ice and its roots' contact with it (none once it freezes, [plant_hydraulics](plant_hydraulics.md) §4, "Frozen layers"), and the ground evaporation's boundary (each evaporating store's temperature and the canopy air over the ground). The evaporation terms that depend only on that boundary and the top layer's curve are set once per step (`ground_evaporation_setup`): $`R_vT`$, the saturation humidity over liquid at the store's temperature (the top soil node's for the soil, which has no skin of its own; at the air's pressure), and the dry surface layer's water-content span and vapour diffusivity. An evaluation computes only what moves with the top layer's water.

**Error and sub-steps.** A sub-step's error is implicit Euler's local error, half the change in the inflows across it, filtered twice through $J^{-1}$. The first back-substitution uses the sub-step's first Newton factorisation, at its start, and the second the last one, one step behind the solution, each with its own state's storage slopes: the filter needs the stiff exchanges' scale, not the exact matrix, and no factorisation is added. Filtering at both ends catches an exchange that is stiff at only one of them. A tissue refilling through its roots is such a case: its one-way uptake shuts as the tissue catches up with the soil, so at the end the matrix no longer sees the exchange that just settled, and filtered through that matrix alone the refill would read as error at every sub-step length. The filter leaves slow modes alone and divides a stiff, already-settled exchange's error by its stiffness squared, which is what step doubling would measure, at a third of the cost. It damps and never amplifies: each store's error is the smaller of its filtered and its unfiltered estimate. The Newton matrix it divides by damps where a store's flows drain it as it fills; where they feed it, the matrix nears singular and the filter would amplify instead (a layer crossing saturation, "Hard cases" below). A sub-step whose start already balances takes no Newton iteration and has no error. Each store's error is weighed against $`\text{atol}\cdot\text{scale} + \text{rtol}\cdot|W|`$, with `[fast].water_atol` and `[fast].rtol` read as water content for soil layers and the pond and as relative water content for tissues; a porous layer's scale is its own depth's water, but no less than the top layer's, and a cohort's is the water its whole plant holds at full turgor, shared by its wood and its leaves. A sub-step that fails Newton is cut to a quarter; one over tolerance is cut by the usual order-one controller, which also grows the next one. Every step starts with one sub-step of `dt_fast`; most need no more.

**Node classes.** A core node (the pond, a porous layer, a soil layer) can be far quicker than the sub-step, or out of the solve's sight. At each sub-step's start, from its evaluation, each core node's storage $`S = |\partial W/\partial\tau|`$ is set against the flow part of its Jacobian column, $`L = \sum_j |\partial F_j/\partial\tau|`$: $`S/L`$ is the time it takes to relax to its neighbours, whatever the unknown's scale. A link is *seen* when a whole unit of either end's unknown moves either end's balance by the convergence tolerance, each balance weighed as the residual is weighed. A node keeps the class it had at the last accepted sub-step until the measure that put it there has moved `CLASS_HYSTERESIS` (2) times past the threshold, so a node sitting at a threshold does not change class at round-off; the classes change how a balance is solved, not what solves it.

- **Normal** nodes are Newton's, as above.
- **Fast** nodes, with $`S/L`$ below `FAST_SHARE` (= `NEWTON_TOL`) of the sub-step and a seen link, are eliminated. Every evaluation first solves the node's own backward-Euler balance, its storage included, for its unknown with its neighbours held (`node_balance`, `solve_node`: Newton inside a bracket found by stepping out from the current unknown, so of several roots the nearest is taken, solved to 10⁻³ of the Newton tolerance). The pond's own balance is first solved by Newton alone: below zero head an empty pond holds no water and its face follows its line, so its balance is a line in its head, and from a point there Newton's step is its root where that lies below zero too, with no further evaluation; a filling pond's balance is smooth, rising and convex, and Newton kept in a bracket converges on it. The bracket search takes over only if that has not converged in 20 steps. Newton keeps the node's row with a zero residual, so the factorised matrix gives the other unknowns exactly the step of the Schur-eliminated system, the series flow between the neighbours with its Jacobian by the implicit-function theorem; after the step the node's unknown is solved again rather than taken from the linear step. Adjacent fast nodes that relax at once -- they hold no water where they start, as an empty pond does, or start on a corner of their curve, as a frozen layer whose pores ice and liquid fill does -- are eliminated together as a block (`fast_blocks`, `solve_block`): Newton on the block's tridiagonal balances, with each node's own solve swept down and up the block where Newton stalls. Of other adjacent fast nodes only the quicker is eliminated. An empty pond on top of a run that relaxes at once passes its water through: the run below is classed as if the pond were not there, and the pond stays eliminated, in one block with the node under it if that node is eliminated too. Such a block is one bracketed search on the node under the pond (`solve_node`):
  - Every evaluation solves the pond's balance, and the block's nodes below as a block of their own, with that node held.
  - The search runs on the sum of the pond's balance and the node's, whose slope is the node's with the pond's and the next node's folded in (the Schur complement).
  - The sum rises with the node's unknown, so the root stays bracketed whatever the curves do.

  A Newton on the pair cannot hold it. The pond's face onto a thin node is far stiffer than the node's storage, and the pond's potential is linear in its unknown where the node's is not. So the two locked heads part by the curvature of the node's curve at every step, and the line search finds no step that lowers the merit. The storage being kept, the answer does not depend on `FAST_SHARE`. A trace or empty pond is a fast node (its storage is nil or nearly so), and so is a saturated soil layer, which stores water only through the specific storage.
- **Inert** groups: a run of the chain joined by seen faces, none of whose members holds storage the solve can see, with no seen link out of it (to another node or to a cohort's roots), is detached for the iteration: an empty pond on sealed frozen ground, a frozen layer whose pores are full. Every face it touches carries nothing, so no water leaks between it and the solved network; each member solves its own balance with its own sources (a detached pond steps to hold the rain it receives) and is left out of the convergence test, its water being its sources'. The test is repeated at every iteration, so a group rejoins as soon as a link or its storage returns. Their matrix would otherwise be singular, or so close to it that a step sends their unknowns off by kilometres.
- **Kinks.** A Newton step that would carry a node across Campbell's air entry, the kink in its curve's storage, lands on the kink, that node's step alone (Appleyard's chopping; Wang & Tchelepi 2013); from the kink the next step may cross. A chopped step is not Newton's, and cannot give the decrease Armijo's test expects of Newton's (landing a saturated litter on its air entry 2·10⁻⁶ away moves the merit by a hair), so the line search takes it if the merit does not grow; a node held to Armijo's test would creep towards the kink and never cross it. The other kinks are not chopped, since nodes sit on them: a saturated layer on the join at zero head, where storage turns to the specific storage, and a frozen layer on its melt plateau's top, where it starts every step, or where its liquid fills the pores the ice leaves. Chopped there, Newton would stall.
- **Cohorts** are all eliminated, whatever their time scale (`solve_cohort`). At every trial of Newton's line search, once the core's trial unknowns are set and its own solves done, each cohort's wood and leaf balances, eq. (2) with their storage, are solved together with the core held: Newton on the cohort's 2×2 block, kept inside its curves by the step rules above and backtracked on its own merit, to 10⁻³ of the Newton tolerance. It starts from Newton's own step for the cohort, the linear response of its stores to the core's step (kept inside their curves), so it often needs no step or one. A cohort its own solve leaves unbalanced (in 20 steps, or where no step lowers its merit) keeps its best point, and Newton, which keeps every cohort's rows, takes up the rest. The sub-step's start, its re-evaluation when a class changes, and an iterate's return to its slot are evaluated as they stand, the start being the error estimate's. A leafless cohort's leaves and a moss's wood hold no water to store: their balance is their flows' alone, solved as any other. With every cohort balanced at each trial, Newton's line search answers to the core's balances alone: no wood's balance turns it back. A cohort's stores stay in the error estimate, as a normal node's do: they are solved apart for the cost, not because they are quicker than the sub-step.

Fast and detached nodes are left out of the error estimate: a fast node's error is its neighbours', a detached node's is nil by construction.

**A sub-step that fails.** A sub-step that fails Newton at the shortest length is not taken: the core node whose balance was worst is **held out** for the rest of the step, as a detached node is (its faces carry nothing; it takes only its own sources, the pond the water reaching it, a porous or soil layer its evaporation), and the sub-step is retaken from its start at the rest of the step; the rest of the network, the plants' supply from the soil among it, goes on. A held-out node joins no group of the inert test: its faces carry nothing and its storage makes no group active, so a node whose only link was to it, an empty pond over a litter held out, is a group of its own and is detached when it holds nothing; kept, it would be a row of zeros in the Newton matrix. Only when the worst store is a cohort's, or a node already held out, is an unconverged Newton iterate committed, and only if it is a state of the network (`substep_in_bounds`): every store finite and at or above empty, and within the error tolerance of what its curve holds at the iterate's unknown. Otherwise the network holds still for the rest of the step, every store as it began the sub-step but the pond, which takes the water reaching it. Either way each unknown is then read again from its committed water. A sub-step that fails only the error filter at the shortest length is a converged solution, so it is taken and the next sub-step starts from it, its unknowns its water's; read again, an eliminated node's unknown would lose the balance its own solve gave it, and the next sub-step's error would see that balance's flow return at every length. The step report counts each forced sub-step by its reason (Newton, the error filter) and its worst store's class, and the nodes held out, in the run's `forced[water]` line.

**Conservation.** Each store's water is advanced by the flows themselves, $`W \mathrel{+}= h\,F`$, so every kilogram that leaves one store arrives in another or crosses a boundary, whatever Newton's residual. A store whose own balance is solved apart -- an eliminated core node, a cohort's leaves on their one path -- takes its water from its own curve instead, and the face to its strongest neighbour (a neighbour that is not detached, and not a pond holding less than it would take; the wood, for the leaves) carries the flow that closes its balance; the neighbour absorbs the slack, which is small against what it holds. Leaves hold no water to absorb a slack where their wood is their plant's only other store and holds none, a moss's: its wood is closed the same way instead, keeping its curve's water, nil, while its sapflow carries what its flows left it to its leaves. The pond gives no more than it holds: Newton, converged to its tolerance, can leave a draining pond a hair past empty, and the face it drained through then carries that much less, so the water leaves the pond as it arrives below. After each sub-step, water above `[ground_surface_layer.water].pond_capacity` spills as runoff at the free water's temperature.

**Hard cases.** The faces are exact where ED2's mean was not ([soil_biophysics](soil_biophysics.md), "Why half-cells"), so they do not hide the cases that a mean smooths over: an empty pond's face must not take the litter's saturated conductivity, or the solve never sees the litter, and a thin litter's stiffness must show before its faces drain it. Without the feature beside it, each case below costs the solve tens of times its usual work, or forces its sub-steps through. Each feature is a rule for every node, not a test for its case.

| Case | What goes wrong | What handles it |
|---|---|---|
| An empty pond over dry ground: dew or drizzle on a dry litter | Read on the top node's curve, the pond's head is a suction at which its face's slope is the dry node's conductivity, about 10⁻²⁰. The solve loses sight of the litter and the pond holds the drizzle; at the next start the face pours tens of kg m⁻² s⁻¹ into the litter, and the error filter rejects sub-steps down to a second | The pond's slack ([soil_biophysics](soil_biophysics.md) eq. (4)): below zero head its face follows its zero-head line, so an empty pond's head is the ground's spare capacity and its balance is linear; it starts each step there |
| A saturated thin litter under rain | Above its air entry a Campbell litter stores nothing. It is a pass-through between the pond and the soil, whose faces are far stiffer than its storage | The node classes: it relaxes at once and is eliminated, with the empty pond above it, as one bracketed search on the litter ("Fast" above) |
| Frozen layers whose pores ice and liquid fill, under rain | Between the head their pores fill at and zero head they hold no more water, and an empty pond's depression starts with zero slope. Along "all heads rise together" the block's only slope is the frozen face's, so its Newton steps are metres long for an answer of a millimetre or two | A frozen half-cell conducts as its node does ([soil_biophysics](soil_biophysics.md), "Frozen soil"), so no face lets in more than the node below it conducts; and a block the pond tops is one bracketed search, its other nodes solved inside each evaluation |
| A frozen half-cell against a thawed one | Their conductivities are 10¹⁶ apart. Even at a face head found to round-off, the conducting half's flow is off by more than the whole flow, and the halves' mean conducts more than the frozen half can | The face takes the limiting half's flow ([soil_biophysics](soil_biophysics.md) eq. (3)) |
| Van Genuchten $n<2$ within micrometres of saturation: a clay of $n$ = 1.23 under a shower at its $`K_{sat}`$ | $`dK/dh`$ grows as $`\lvert h\rvert^{n-2}`$, so the faces' table and every node's root uptake give Newton slopes wrong by orders of magnitude. Newton takes hundreds of tries to advance a shower's first 10 s and then spills the rain, and it stalls on a root refilling its wood | The wet-end line, in the table and in each node's own relations ([soil_biophysics](soil_biophysics.md) eq. (2)) |
| A layer on a van Genuchten curve of $n<2$ crossing saturation under a storm: BCI's clay, $n$ = 1.23 | Above zero head the layer stores only through its specific storage, and below it its conductivity falls steeply, 23 % within 0.05 mm of suction. Drying, it cuts its inflow from the drier layer above faster than its outflow, so its flows all but cancel its storage in the Newton matrix. The error filter, dividing by that matrix, read the 2·10⁻⁵ kg m⁻² a 9 ms sub-step moved as 1.3 kg m⁻², ten times the tolerance, at every sub-step length, and forced the sub-step at the shortest | The filter only damps: each store's error is the smaller of its filtered and its unfiltered estimate |
| A column near hydrostatic equilibrium | Gravity taken at the upper end's conductivity carries a flow up at equilibrium, holding up to 13 cm of head too much water near the surface | The gravity term's mean over the heads, where the lower end is wetter |
| Water entering a dry layer | A gravity term taken as the mean over the whole drop grows as the dry node wets: a wetter lower node draws more water down, a fold in Newton's way | The gravity term at the upper end's conductivity, where the lower end is drier: every face's flow rises with its upper head and falls with its lower one |

## 4. Transpiration and the energy step

Each cohort's transpiration is its stomata's demand, a loss limited by what its leaves hold (`supply_limited_transpiration`):

```math
E = \max(E_{demand},\ 0)\,\frac{\min(R_L,\ R_{close})}{R_{close}} + \min(E_{demand},\ 0) \qquad(3)
```

with the corner rounded over 0.02 in $R$ (`TRANSP_CLOSE_WIDTH`, a numerical choice with no source). $`R_{close}`$ is the leaf's symplastic water content at the PFT's fast-limb closing potential (`pft_wstress_psi_close`; `[pft].wstress_psi_close`, twice the turgor-loss point by default). Above it the stomatal controls act unchanged; below it a leaf with its stomata shut loses its last water in proportion to what it has left, so every step has a solution. The limit acts on a loss only: an uptake (a demand below zero, below) draws nothing from the leaf's water, so it passes whole however dry the leaf, and its slope in $`R_L`$ is zero.

$`E_{demand}`$ comes from the start-of-step surface solve, the one that also sets the leaf energy balance's coefficients. The leaf there pays the full vapour enthalpy of what it transpires and is credited the liquid enthalpy of the sapflow that replaces it. The credit is estimated from a first solve, as if the sapflow matched the transpiration, and the solve is repeated. Without the credit the leaf in that solve would be charged about 4.4×10⁵ J kg⁻¹ too much (the liquid datum) and run cooler.

A demand below zero is an uptake, and eq. (3) passes it unchanged. Where the leaf's surface stays below saturation it is the series flux of a leaf drier than the air, $`\rho g_{tr}(h_L q_{sat}-q_{cas})`$, which stops where $`h_L`$ reaches the air's relative humidity ([leaf_gas_exchange](leaf_gas_exchange.md) §4.4). Under dew it is the stomata's flux from a saturated leaf surface to the evaporating sites, $`\rho g_s q_{sat}(h_L-1)`$, which is zero at $`\psi_L=0`$ and so fills the symplast toward that potential and no further ([leaf_gas_exchange](leaf_gas_exchange.md) §3.5); the dew the boundary layer carries beyond it wets the leaf's surface and does not reach the network.

The evaporation of the leaves' and wood's surface water is held to what the surface holds by the energy stages' own limit on the wet pathway ([vegetation_energy_dynamics](vegetation_energy_dynamics.md), The canopy's surface water), so it needs no cap between the two solves.

The energy stages then **hold each cohort's transpiration at the network's** for the whole step, as they hold ground evaporation. The leaf's dry latent pathway takes slope 0 and reference flux $`h_{evap}E/(1-f_{wet})`$ (`transp_held`; $`h_{evap}`$ is the vapour enthalpy and $`f_{wet}`$ the leaf's wet fraction). The canopy air's vapour credit is then the leaf's water debit by construction. Within a step, transpiration does not follow the canopy air's changing humidity; the next step's surface solve restores the response.

## 5. Enthalpy

The network moves water; the soil-energy solve and the tissue stores carry its enthalpy:

- Water crossing a soil face or the base carries the liquid enthalpy of the node it leaves; water
  rising from an aquifer enters at the bottom layer's temperature. Above the soil the ground's surface
  stack carries it ([ground_surface_layers](ground_surface_layers.md) §3): the free water leaves the
  water layer at its stage temperature, each porous layer's water leaves at that layer's temperature
  and arrives at the next at the giver's, and the top layer's top face takes what the stack passes
  down at the temperature it leaves at, or gives what rises at its own.
- Root uptake leaves each layer at that layer's own temperature (`root_heat`, per layer).
- A tissue's energy is its state ([vegetation_energy_dynamics](vegetation_energy_dynamics.md) eq. (9)): the water it gains or loses carries its liquid enthalpy at the tissue's start-of-step temperature (eq. (5) below), and arriving water heats it only by its temperature difference. The wood's capacity counts the whole wood store's water, fine roots included ([vegetation_energy_dynamics](vegetation_energy_dynamics.md) eq. (8)), at the wood's temperature, which is the temperature eq. (4) moves all of the store's water at.
- The pond is the water layer's free water, whose energy is that layer's. Its runoff leaves at the
  free water's stage temperature. Each porous layer's balance in the march holds the water the network
  leaves it and the network's evaporation rate; the update takes its evaporation with the march's
  energy.

**The plant water's heat.** With sapflow $s$, total root uptake $U=\sum_k U_k$ and transpiration $E$
(all per ground area per second), $u(T)$ the liquid internal energy (`internal_energy_liquid`),
$`T_{up}=T_W`$ when $s\ge 0$ and $T_L$ otherwise, and $`Q_{loss}=\sum_k U_k\,u(T_k)`$ the enthalpy the
roots draw from the layers, the leaf and the wood receive

```math
q_{wl} = s\,u(T_{up}) - (s-E)\,u(T_L), \qquad
q_{w} = Q_{loss} - U\,u(T_W) - s\,\big[u(T_{up}) - u(T_W)\big] \qquad(4)
```

and the change in their water carries, into their energies, its enthalpy at the start-of-step
temperatures:

```math
H_{store} = (U-s)\,u(T_W) + (s-E)\,u(T_L) \qquad(5)
```

($`q_{wl}`$ and $`q_{w}`$ are `qwflux_wl` and `q_wood_net`, and $`H_{store}`$ the per-cohort `leaf_water_enth` and `wood_water_enth`, in `record_water_flows`.) The upwind temperatures are frozen at the start of the step, which keeps the energy ledger exact; a stage's own temperatures cannot be used, since the energy stages compute them from these terms. Water that arrives at a tissue's own temperature changes its energy and not its temperature. Counting the arriving water's whole enthalpy (about 4.4×10⁵ J kg⁻¹ from the liquid datum) as heat, into the temperature at the held capacity, would instead warm the wood whenever it refills, and a refilling wood after a storm would run far above the canopy air.

**The ground inflow.** The throughfall, the rain and snow the canopy does not hold back as surface water, and the water the tissues shed join the ground's water layer at the step's start. The precipitation comes at the air temperature above the canopy (the forcing moved to the canopy-air top, [forcing](forcing.md) §8; `precip_enthalpy`), snow as ice and rain as liquid; what the crowns let go comes at their tissues' temperatures, their ice as snow and their liquid as rain; the shed water comes with its own enthalpy ([ground_surface_layers](ground_surface_layers.md) §2). Valuing the snow as liquid would create $L_f$ per kilogram at the boundary, and valuing the rain at the canopy air's temperature would hand the canopy and the ground heat the rain did not bring, since at a cold front the canopy air is still warm. What the water layer does not hold, its free water, is the pond's inflow over the step. Across the column's boundary the inflow brings all of its enthalpy into the water layer, inside the column.

The canopy's surface water exchanges water with the throughfall at its temperature: what it captures brings the rain's liquid enthalpy into its tissues, whose energy holds the surface water ([vegetation_energy_dynamics](vegetation_energy_dynamics.md), "The canopy's surface water").

## 6. Work counters

The network counts its work and its failure paths per fast step (`WORK_WATER_*` in `ed_numerics_diagnostics`). Seven of the counts are output variables, each a mean per fast step over the record's period ([diagnostics](diagnostics.md) §4, "The numerics counters").

| Output | Counts |
|---|---|
| `mean_work_water_nsub_py` | accepted sub-steps |
| `mean_work_water_newton_py` | Newton iterations |
| `mean_work_water_reject_py` | sub-steps rejected and retried shorter |
| `mean_work_water_nfail_py` | sub-steps taken at the shortest length although unconverged or over tolerance |
| `mean_work_water_forced_newton_py` | of them, those whose Newton had not converged (the rest failed the error filter) |
| `mean_work_water_forced_held_py` | of them, those over which the network held still |
| `mean_work_water_held_out_py` | core nodes held out of the network for the rest of a step |

The run's end-of-run report adds the rest, when any failure path was taken: the class of the worst store of each forced sub-step (an eliminated node, a detached node or a cohort's store), the eliminated or detached nodes whose own balance was left unsolved, the Newton iterations a failed line search stopped, and the blocks of eliminated nodes solved by Gauss-Seidel sweeps. The core nodes by class over the accepted sub-steps (eliminated and detached, for the pond, the porous layers and the soil layers) are counted for the tests.

## Parameters

| Key | Default | Meaning |
|---|---|---|
| `[fast].water_atol` | 1×10⁻⁴ | absolute tolerance of the network's error control: water content for soil layers and the pond, relative water content for tissues |
| `[fast].rtol` | 2×10⁻³ | relative tolerance of every error-controlled store, the network's included |
| `[ground_surface_layer.water].pond_capacity` | 5 kg m⁻² | pond capacity above which water runs off |
| `[pft].wstress_psi_close` | twice the turgor-loss potential | leaf potential at which transpiration is limited by the leaf's water (§4), as $R_{close}$ |

Fixed in the code: the uptake ramp's width (10⁻² MPa), the transpiration corner (0.02 in $R$), the pond's depression depth (1 mm), the soil's specific storage (10⁻⁴ m⁻¹) and the Newton and sub-step controller constants of §3.

## Code map

| Concept | Routine |
|---|---|
| the records: drive, evaluation, state, flows, workspace | `ed_fast_integ_water_types`: `water_drive_t` (the porous layers: `water_porous_t`), `water_tend_t`, `water_state_t`, `water_flows_t`, `water_work_t`, `ensure_water_capacity` |
| the state from the model's, and the flows, inflows and Jacobian at one state | `ed_fast_integ_water_derivs`: `set_water_state`, `water_derivs` (the core's, `core_derivs`; a cohort's, `cohort_derivs`; its uptake out of the core, `cohort_into_core`) |
| the step: sub-steps, Newton, the Newton matrix, the held-out nodes, commit | `ed_fast_integ_water`: `water_step` (and its sub-step routines), `substep_in_bounds`, `water_commit_substep` |
| the node classes: fast nodes and blocks (the pond's searches among them), inert groups, a node's own solve, kinks; an empty pond's start; each cohort's own solve | `ed_fast_integ_water`: `classify_fast`, `fast_blocks`, `solve_block`, `inert_groups`, `seen_links`, `solve_node`, `chop_at_kinks`, `solve_cohort`, `cohort_step_limit`, and `water_step`; `ed_fast_integ_water_derivs`: `node_balance`, `pond_slack_head` |
| each store's error scale | `ed_fast_integ_control`: `water_scales` |
| the cohorts' paths (xylem, rhizosphere, crown head), once per slow step | `ed_fast_state`: `derive_cohort_terms` |
| the soil layers' curves and Kirchhoff tables, once per site; the porous materials' tables, at load | `ed_soil_derive`: `build_profile_hydraulics_layers`; `ed_config` (`build_kirchhoff_curve`) |
| the linear solve (block arrowhead, Schur complement) | `ed_linear_algebra`: `arrowhead_allocate`, `arrowhead_factor`, `arrowhead_solve` |
| the stores' water relations in their unknowns | `ed_soil_hydr_lib`: `soil_water_relations`, `pond_water_relations` and their inverses, `VG_PORE_CONNECTIVITY`; `ed_plant_hydr_lib`: `tissue_water_relations` and its inverses |
| the leaf energy balance at held transpiration | `ed_plant_energy`: `transp_held` and `transp_net` of `plant_energy_env_t` |
| plant flows | `ed_plant_hydraulics`: `root_water_uptake`, `root_water_uptake_profile`, `xylem_sapflow` (through the Kirchhoff mean, the PFT's table from `ed_pft_derive`) and the leaves' supply limit `supply_limited_transpiration`; their conductances `rhizosphere_conductance` and `xylem_max_conductance` (`ed_plant_hydr_lib`); the flows' rounded corner `smooth_max0` (`ed_numerics`) |
| soil flows | `ed_fast_integ_water_derivs`: `kirchhoff_face`, `half_gravity`, `half_cells`, `same_material`, `node_kirchhoff` (the faces); `ed_soil_hydr_lib`: `kirchhoff_state` (the tables); `ed_soil_water`: `ground_vapour` and `store_vapour_path` (the soil's per-step terms from `ground_evaporation_setup`), `bottom_flux` (the aquifer face through `soil_water_flux`) |
| one patch's step | `ed_fast_integ_frozen`: `ground_stage` (the pond's inflow, the water layer's free water), `ground_inflow` (the ground's evaporation boundary) and `porous_network_drive` (the porous layers), then `fast_step` calls `water_step` and `record_water_flows`, which hands the ground's stack its flows (`porous_nodes`) |
| a porous layer's curve, and its evaporation's boundary | `ed_patch_state_vars`: `surface_layer_curve`; `ed_soil_water`: `slot_evaporation_setup` |
| plant water over the step | `ed_fast_integ_stage`: `advance_plant_water` (ESDIRK2; constant rates, RK45 integrates the same rates in its stages) |

## References

- Brenner & Cancès (2017), *Adv. Water Resour.* — variable switching for Richards' equation.
- Wang, X. & Tchelepi, H. A. (2013), *J. Comput. Phys.* 255:321 — trust-region Newton steps bounded at a flux's kinks.
- Celia, Bouloutas & Zarba (1990), *Water Resour. Res.* 26:1483 — the mixed form.
- Gardner (1960), *Soil Sci.* 89:63 — single-root rhizosphere conductance.
- Hairer & Wanner (1996), *Solving ODEs II* — implicit Euler, Newton and error estimates for stiff systems.
- Xu, Medvigy, Powers, Becknell & Guan (2016), *New Phytol.* 212:80 — plant hydraulics in ED2.
