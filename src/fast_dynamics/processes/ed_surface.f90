! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_surface -- the ground's surface: the water layer (snow, ice and ponded water, a pack of
! one or more layers), the porous layers and the bare soil, each exposed over its share of the
! ground (the pack's its top layer's), together giving
! the soil-top boundary and the canopy-air fluxes (docs/science/ground_surface_layers.md):
!   * ground_surface_exchange -- the surfaces at one canopy-air and soil-top state;
!   * ground_surface_fluxes -- the bare ground's sensible and latent fluxes;
!   * the water layer's stage before a step and its commit after are ed_water_layer's;
!   * the exposed shares of the surfaces and the ground's optics are ed_ground_optics';
!   * surface_stack_balance -- the stack's nodes, the pack's layers and the litter,
!     relaxed over the step together, with the heat the water the water network moves through
!     them carries; surface_node_balance -- one node's, its neighbours held.
!---~---
module ed_surface
   use ed_kinds,                only : wp, ik
   use ed_constants,            only : t_3ple, tiny_num, cp_air, cp_ice, cp_liq, cp_vap, &
                                       latent_heat_fusion, tsupercool_liq, rho_h2o
   use ed_therm_lib,            only : internal_energy_to_temp, sat_specific_humidity_and_slope,              &
                                       enthalpy_vapor,                                             &
                                       internal_energy_liquid, water_specific_energy
   use ed_patch_state_vars,     only : ground_store_t, surface_layer_t, water_layer_ice
   use ed_ground_surface_params, only : water_material_t, N_POROUS, WATER_LAYER, N_WATER_MAX, N_SURFACE, &
                                        N_SURFACE_LAYER_MAX
   use ed_linear_algebra,       only : thomas_solve
   use ed_numerics,             only : root_bracket_t, regula_falsi_point, illinois_narrow, supply_limit
   use ed_soil_hydr_lib,        only : soil_layer_curve_t
   use ed_ground_surface_lib,   only : surface_layer_total_depth, water_layer_resistance, &
                                       porous_energy_state, snow_matrix_conductivity
   use ed_water_layer,           only : water_layer_exposed
   use ed_ground_optics,         only : ground_exposed_shares, surface_net_radiation
   implicit none
   private

   public :: ground_surface_exchange, ground_surface_fluxes, build_surface_stack, surface_stack_exchange
   public :: water_layer_ice
   public :: surface_env_t, porous_node_env_t, surface_node_t, node_flux_t, store_exchange_t, surface_stack_t
   public :: N_SURFACE_STORE
   public :: surface_node_balance, surface_stack_balance, conductance_in_series
   public :: STACK_NODES_MAX

   !---~---
   !   The stack's solve (surface_stack_balance): the most nodes it holds, the pack's layers and
   ! the porous layers; Newton's most iterations before the Gauss-Seidel sweeps, and their most sweeps;
   ! and the temperature [K] within which a node's balance is met, the soil heat solve's. Numerical
   ! choices: Newton on a few smooth nodes converges in a handful of iterations, so twelve that do
   ! not mark a corner it cannot cross, which the sweeps, each node solved in closed form or in a
   ! bracket, cross at the cost of more sweeps; 500 bound that cost.
   !---~---
   integer(ik), parameter :: STACK_NODES_MAX  = N_WATER_MAX + N_POROUS
   integer(ik), parameter :: STACK_NEWTON_MAX = 12_ik
   integer(ik), parameter :: STACK_SWEEP_MAX  = 500_ik
   real(wp),    parameter :: STACK_TEMP_TOL   = 1.0e-8_wp
   !---~---
   !   The most steps of a porous node's own root on its freezing curve (curve_node_root): a
   ! bracketed Newton, which closes any bracket of the stack's to its tolerance well within them.
   !---~---
   integer(ik), parameter :: STACK_ROOT_MAX   = 60_ik

   !---~---
   !   The ground surface's stores apart from the soil, one per surface layer, by its slot
   ! (ed_ground_surface_params): the porous layers and the pack's layers. Each one's exchange is
   ! one entry of a store_exchange_t, which every record of the march carries: the energy the
   ! store gains and the vapour it gives the canopy air, as rates in an evaluation and as amounts
   ! once the march has summed them. The update commits each store's amounts to it.
   !---~---
   integer(ik), parameter :: N_SURFACE_STORE = N_SURFACE_LAYER_MAX
   type :: store_exchange_t
      real(wp) :: energy_in(N_SURFACE_STORE)  = 0.0_wp   ! [W/m2] or [J/m2]       energy into the store
      real(wp) :: vapour_out(N_SURFACE_STORE) = 0.0_wp   ! [kg/m2/s] or [kg/m2]   vapour from it to the canopy air
      real(wp) :: buried_heat = 0.0_wp                   ! [W/m2] or [J/m2]       from the pack into the buried tissue
   end type store_exchange_t

   !---~---
   !   One porous layer as the stack's balance reads it over a step: its dry heat capacity (none
   ! where there is no layer), its depth and its freezing curve (its retention curve at its
   ! depth), on which its energy holds its water's phase; the water it keeps over the step, the
   ! water network's end water, its own evaporation gone; its energy, temperature and liquid
   ! fraction at the step's start; its thermal resistance top to bottom; its evaporation, the
   ! water network's, held over the step per unit ground area; and the water network's net flow
   ! over the step out of its bottom, into the next layer below or the soil (< 0: up into it).
   !---~---
   type :: porous_node_env_t
      real(wp) :: dry_cap    = 0.0_wp                   ! [J/m2/K]
      real(wp) :: depth      = 0.0_wp                   ! [m]
      type(soil_layer_curve_t) :: curve
      real(wp) :: water      = 0.0_wp                   ! [kg/m2]
      real(wp) :: energy     = 0.0_wp                   ! [J/m2]
      real(wp) :: temp       = t_3ple                   ! [K]
      real(wp) :: fliq       = 1.0_wp                   ! [-]
      real(wp) :: resistance = 0.0_wp                   ! [m2 K/W]
      real(wp) :: vapour     = 0.0_wp                   ! [kg/m2/s]
      real(wp) :: down       = 0.0_wp                   ! [kg/m2/s]
      real(wp) :: emiss      = 1.0_wp                   ! [-] its material's thermal emissivity
   end type porous_node_env_t

   !---~---
   !   The ground surface's surroundings, read by the stack's balance and the bare soil alike:
   ! the radiation each surface absorbs per unit of its exposed share and its conductance to the
   ! canopy air, the canopy air's and the soil top's state, the thermal resistance below the
   ! surface stores, the bare soil's evaporation, the pack it exchanges with, the layers' covers
   ! (the ground's stage sets them) and the pack's parameters, and the step its balance relaxes
   ! over.
   !---~---
   type :: surface_env_t
      real(wp) :: rnet_soil = 0.0_wp                    ! [W/m2] the bare soil's net all-wave radiation per unit of its share
      !--- [W/m2] the shortwave each surface absorbs per unit of its exposed share (surface_shortwave)
      real(wp) :: sw_surface(N_SURFACE) = 0.0_wp
      real(wp) :: lw_down   = 0.0_wp                    ! [W/m2] the longwave reaching the ground
      real(wp) :: can_temp = 273.16_wp, can_shv = 0.0_wp ! [K],[kg/kg] the canopy air's temperature and specific humidity
      real(wp) :: ggnet    = 0.0_wp                     ! [m/s] ground to canopy-air conductance, heat and vapour alike
      real(wp) :: rho_air  = 1.2_wp, press = 101325.0_wp ! [kg/m3],[Pa] the canopy air's density and pressure
      real(wp) :: cp_cas   = cp_air                     ! [J/kg/K] its specific heat per kg of moist air; dry until set
      real(wp) :: t_soil_top = 273.16_wp                ! [K] top soil node's temperature
      !---~---
      !   The thermal resistance from the ground's surface down to the top soil node, its depth
      ! over the top layer's conductivity, set with the step's record (build_frozen).
      !---~---
      real(wp) :: r_soil_top = 0.0_wp                   ! [m2 K/W]
      real(wp) :: soil_evap  = 0.0_wp                   ! [kg/m2/s] the soil's evaporation, already area-weighted
      !---~---
      !   The porous layers above the soil, each a node of the stack, and each one's cover of what
      ! lies beneath it, one less its gap fraction (porous_layer_cover), a whole sheet unless the
      ! ground's stage sets it.
      !---~---
      type(porous_node_env_t) :: porous(N_POROUS)
      real(wp) :: porous_cover(N_POROUS) = 1.0_wp       ! [-]
      !---~---
      !   The water layer's free water over the step: the water network's net flow from it into
      ! the ground below (< 0: up into it), its runoff, its temperature at the stage, and what it
      ! held there and holds at the step's end. Where the water layer is a layer it is part of the
      ! layer's node, which exchanges; where the store is a film, the free water does not exchange
      ! and the water that leaves it leaves at its stage temperature. The runoff, the free water
      ! the pond's capacity spills, leaves at that temperature either way.
      !---~---
      real(wp) :: free_down = 0.0_wp                    ! [kg/m2/s]
      real(wp) :: runoff    = 0.0_wp                    ! [kg/m2/s]
      real(wp) :: free_temp = t_3ple                    ! [K]
      !---~---
      !   The plant tissue a snow pack buries, which the pack's bottom node holds at its own
      ! temperature (docs/science/vegetation_energy_dynamics.md, "Buried tissue"): its heat
      ! capacity and its heat at the step's start, from zero kelvin.
      !---~---
      real(wp) :: buried_cap    = 0.0_wp                ! [J/m2/K]
      real(wp) :: buried_energy = 0.0_wp                ! [J/m2]
      type(ground_store_t) :: free_start                ! [kg/m2], [J/m2]
      real(wp) :: free_end  = 0.0_wp                    ! [kg/m2]
      !---~---
      !   The pack over the step, its n_snow layers top down, the bottom one's free water apart;
      ! its top layer as it lies exposed at the stage, with that free water where it is also the
      ! bottom one (water_layer_exposed), whose optics the radiation reads; and the pack's cover.
      !---~---
      integer(ik) :: n_snow = 1_ik
      type(surface_layer_t) :: pack(N_WATER_MAX)
      type(surface_layer_t) :: exposed
      real(wp) :: water_cover = 0.0_wp                 ! [-] in [0, 1]: a tanh of the depth (water_layer_cover_of; 0 for a film)
      type(water_material_t) :: params                  ! the water layer's material
      real(wp) :: dt         = 0.0_wp                   ! [s] the step
   end type surface_env_t

   !---~---
   !   One node of the ground's surface, the water layer or the litter, as its balance
   ! over a step reads it: its water over the step (a porous layer's what it keeps, its held
   ! vapour apart: node_linearization) and its energy at the step's start, with its
   ! temperature and liquid fraction there, the point its exchange is linearized about, and the law
   ! its energy holds its water's phase by: pure water's for the water layer, the soil's freezing
   ! curve for a porous layer (docs/science/soil_biophysics.md eqs. (14)-(15)); the share
   ! of the ground it exchanges with the canopy air over, the net radiation it absorbs per unit of
   ! that share at its temperature, its vapour, either the canopy air's (live, from its own
   ! saturation) or the water network's rate held over the step, per unit ground area; its
   ! conductances to the node above and the node below, per unit ground area, with their
   ! temperatures; and the water the water network moves through it over the step, as steady
   ! rates: what arrives from the node above and from the node below, each at its giver's
   ! temperature, the heat the water from a store of held temperature (the free water above, the
   ! soil below) brings it, and what leaves it, at its own temperature.
   !---~---
   type :: surface_node_t
      real(wp) :: dry_cap     = 0.0_wp      ! [J/m2/K] heat capacity of its dry matter (none for water)
      logical  :: on_curve    = .false.     ! its phase on a freezing curve (a porous layer), else pure water's
      real(wp) :: depth       = 0.0_wp      ! [m]      a porous layer's, with its curve
      type(soil_layer_curve_t) :: curve
      real(wp) :: water       = 0.0_wp      ! [kg/m2]  liquid and ice
      real(wp) :: energy      = 0.0_wp      ! [J/m2]   internal energy
      real(wp) :: temp        = t_3ple      ! [K]
      real(wp) :: fliq        = 0.0_wp      ! [-]
      real(wp) :: area        = 0.0_wp      ! [-]      the share of the ground it exchanges over
      real(wp) :: rad         = 0.0_wp      ! [W/m2]   net all-wave radiation per unit of that share
      real(wp) :: emiss       = 1.0_wp      ! [-]      its emissivity
      logical  :: vapour_held = .false.     ! its vapour is the water network's
      real(wp) :: vapour_rate = 0.0_wp      ! [kg/m2/s] that rate (the network gives a porous layer no dew)
      real(wp) :: g_above     = 0.0_wp      ! [W/m2/K] to the node above
      real(wp) :: t_above     = t_3ple      ! [K]      the node above's temperature
      real(wp) :: g_below     = 0.0_wp      ! [W/m2/K] to the node below
      real(wp) :: t_below     = t_3ple      ! [K]      the node below's temperature
      real(wp) :: m_above     = 0.0_wp      ! [kg/m2/s] water from the node above
      real(wp) :: m_below     = 0.0_wp      ! [kg/m2/s] water from the node below
      real(wp) :: q_in        = 0.0_wp      ! [W/m2]   the heat water from a store of held temperature brings
      real(wp) :: m_out       = 0.0_wp      ! [kg/m2/s] water leaving it
   end type surface_node_t

   !---~---
   !   The ground surface's stack over one step (build_surface_stack): its n nodes top down, the
   ! pack's n_snow layers and the porous layers from top_porous, each node's store, the bare soil's
   ! exposed share, and the water rising from the soil into the bottom node. A march evaluates it
   ! at each canopy-air and soil-top state (surface_stack_exchange).
   !---~---
   type :: surface_stack_t
      integer(ik) :: n = 0_ik, n_snow = 0_ik, top_porous = 1_ik
      integer(ik) :: store(STACK_NODES_MAX) = 0_ik
      type(surface_node_t) :: node(STACK_NODES_MAX)
      real(wp)    :: share_soil = 0.0_wp                ! [-]
      real(wp)    :: soil_rise  = 0.0_wp                ! [kg/m2/s]
   end type surface_stack_t

   !---~---
   !   What a node's balance returns, per unit ground area, positive away from the node: its net
   ! radiation, its sensible and latent heat and vapour to the canopy air, its conduction to the
   ! node below, and its net gain; and the temperature it ends at.
   !---~---
   type :: node_flux_t
      real(wp) :: t_surf    = t_3ple                    ! [K]
      real(wp) :: rad       = 0.0_wp                    ! [W/m2]
      real(wp) :: h         = 0.0_wp                    ! [W/m2]
      real(wp) :: le        = 0.0_wp                    ! [W/m2]
      real(wp) :: w_flux    = 0.0_wp                    ! [kg/m2/s]
      real(wp) :: g_below   = 0.0_wp                    ! [W/m2]
      real(wp) :: energy_in = 0.0_wp                    ! [W/m2]
   end type node_flux_t

   !---~---
   !   A node's exchange with the canopy air, linearized about its temperature at the step's
   ! start: the sensible heat and its slope, its vapour live (and its slope) or held, the vapour's
   ! latent heat less the water's own energy, and the energy a kilogram of its held vapour takes
   ! from its balance and that energy's slope. Its net radiation is held over the step, the
   ! longwave at its start temperature as the two-stream took it (surface_node_t's rad).
   !---~---
   type :: node_lin_t
      real(wp) :: h_n = 0.0_wp, dh_dt = 0.0_wp           ! [W/m2], [W/m2/K]
      real(wp) :: w_n = 0.0_wp, dw_dt = 0.0_wp           ! [kg/m2/s], [kg/m2/s/K] per unit of the node's share
      real(wp) :: vh  = 0.0_wp                           ! [kg/m2/s] held, per unit ground area
      real(wp) :: l_vap = 0.0_wp                         ! [J/kg]
      real(wp) :: l_held = 0.0_wp, dl_held = 0.0_wp      ! [J/kg], [J/kg/K]
   end type node_lin_t

contains

   !--- Ground / surface skin

   !---~---
   !   ground_surface_exchange -- the ground surface at one canopy-air and soil-top state
   ! (docs/science/ground_surface_layers.md §3): its layers top down, the pack's layers and the
   ! litter, each a thermal node over the whole patch, relaxed over the step together
   ! (surface_stack_balance) over the soil top, and the bare soil. Each surface, the pack's top
   ! layer, a porous layer or the bare soil, takes its radiation and exchanges with the canopy air
   ! over its exposed share of the ground (ground_exposed_shares), the share no layer above it
   ! covers; the pack's lower layers lie under its top and exchange with nothing but their
   ! neighbours. Heat passes from node to node down the stack. A node's temperature is its top
   ! face's, the one it emits and exchanges at, so the heat it passes down crosses its whole depth
   ! to the next node's top face, and the bottom node's the top soil node's upper part
   ! (r_soil_top) too; the pack's layers pass it over the pack's cover only. Each surface forms
   ! its longwave at its own temperature. The water the water network moved
   ! through the stack over the step carries its heat at its giver's temperature, a node's at its
   ! own over the step: from the free water, which keeps its stage temperature, down through the
   ! porous layers into the soil, or up from the soil at its top's temperature (advect_through).
   ! The fluxes are zero for a layer that is absent, so with no layer this is exactly bare
   ! ground. soil_evap already carries its share of the ground (ground_evap_env_t%snow_free_frac),
   ! so le_soil is added whole; the soil top pays for it. The stack's nodes are the step's
   ! (build_surface_stack), so a march builds them once and evaluates them at each state
   ! (surface_stack_exchange); this builds and evaluates at once.
   !---~---
   pure subroutine ground_surface_exchange(env, h_ground, le_ground, g_top, ground_rad, stores, iterations, fallback,   &
                                          sweeps_capped, sweeps)
      type(surface_env_t),    intent(in)  :: env          !        the ground surface's surroundings
      real(wp),               intent(out) :: h_ground     ! [W/m2] sensible heat to the canopy air
      real(wp),               intent(out) :: le_ground    ! [W/m2] latent heat to the canopy air
      real(wp),               intent(out) :: g_top        ! [W/m2] net energy into the soil top, its water's heat included
      real(wp),               intent(out) :: ground_rad   ! [W/m2] net radiation, the layers' and the bare soil's
      type(store_exchange_t), intent(out) :: stores       !        each surface store's exchange (0 without it)
      integer(ik),            intent(out) :: iterations   !        the stack's Newton iterations
      integer(ik),            intent(out) :: fallback     !        1 if the stack fell back to Gauss-Seidel sweeps
      integer(ik), optional,  intent(out) :: sweeps_capped   !     1 if those sweeps reached their cap
      integer(ik), optional,  intent(out) :: sweeps          !     the Gauss-Seidel sweeps taken (the work counts)
      type(surface_stack_t) :: stack
      call build_surface_stack(env, stack)
      call surface_stack_exchange(stack, env, h_ground, le_ground, g_top, ground_rad, stores, iterations, fallback,   &
                                  sweeps_capped=sweeps_capped, sweeps=sweeps)
   end subroutine ground_surface_exchange

   !---~---
   !   The stack's nodes over a step, from the ground surface's surroundings: the pack's layers
   ! top down, each what it holds over the step at its start energy and temperature, the top one
   ! taking the pack's radiation and exchanging with the canopy air, then the porous layers; each
   ! one's exposed share, its net radiation at its start temperature, its conductances to its
   ! neighbours and the water the water network moves through it (advect_through). None of it
   ! moves with the canopy air or the soil top, which each evaluation sets
   ! (surface_stack_exchange): the bottom node's temperature below, and the heat of the water
   ! rising into it from the soil, which arrives at the soil top's temperature.
   !---~---
   pure subroutine build_surface_stack(env, stack)
      type(surface_env_t),   intent(in)  :: env     ! the ground surface's surroundings over the step
      type(surface_stack_t), intent(out) :: stack
      real(wp)    :: resistance(STACK_NODES_MAX), contact(STACK_NODES_MAX), cover
      real(wp)    :: share(N_SURFACE)   ! [-] each surface's exposed share
      integer(ik) :: n, i, j, k
      type(surface_layer_t) :: exposed
      cover  = env%water_cover
      call ground_exposed_shares(cover, env%porous%dry_cap > 0.0_wp, env%porous_cover, share, stack%share_soil)
      n = 0_ik
      associate (node => stack%node, store => stack%store)
      if (pack_water_of(env) + env%free_start%water > 0.0_wp .and. cover > 0.0_wp) then
         !---~---
         !   The pack's nodes, its layers top down, each what it holds over the step at its start
         ! energy and temperature; the top one takes the pack's radiation and exchanges with the
         ! canopy air. The bottom one holds the free water too (water_layer_exposed), and at the
         ! step's end what the water network leaves of it, and the plant tissue the pack buries
         ! at its temperature (vegetation_energy_dynamics.md); the water it gives the ground
         ! leaves at its temperature (advect_through).
         !---~---
         do j = 1_ik, env%n_snow
            n = n + 1_ik
            store(n)        = WATER_LAYER + env%n_snow - j
            exposed         = env%pack(j)
            node(n)%water   = env%pack(j)%water
            if (j == env%n_snow) then
               exposed         = water_layer_exposed(env%pack(j), env%free_start)
               node(n)%water   = env%pack(j)%water + env%free_end
               node(n)%dry_cap = env%buried_cap
            end if
            node(n)%energy  = exposed%energy
            if (j == env%n_snow) node(n)%energy = exposed%energy + env%buried_energy
            node(n)%temp    = exposed%temp
            node(n)%fliq    = exposed%fliq
            if (j == 1_ik) then
               node(n)%area = share(WATER_LAYER)
               node(n)%rad  = env%sw_surface(WATER_LAYER)
            end if
            node(n)%emiss   = env%params%emissivity
            resistance(n)   = water_layer_resistance(surface_layer_total_depth(exposed%depth, water_layer_ice(exposed), &
                                                     exposed%fliq * exposed%water), exposed%depth,                  &
                                                     matrix_conductivity(exposed, env%params))
            contact(n)      = cover
         end do
         stack%n_snow = n
      end if
      stack%top_porous = n + 1_ik
      do k = N_POROUS, 1_ik, -1_ik
         if (.not. (env%porous(k)%dry_cap > 0.0_wp)) cycle
         n = n + 1_ik
         store(n)            = k
         node(n)%dry_cap     = env%porous(k)%dry_cap
         node(n)%on_curve    = .true.
         node(n)%depth       = env%porous(k)%depth
         node(n)%curve       = env%porous(k)%curve
         node(n)%water       = env%porous(k)%water
         node(n)%energy      = env%porous(k)%energy
         node(n)%temp        = env%porous(k)%temp
         node(n)%fliq        = env%porous(k)%fliq
         node(n)%area        = share(k)
         node(n)%emiss       = env%porous(k)%emiss
         node(n)%rad         = env%sw_surface(k)
         node(n)%vapour_held = .true.
         node(n)%vapour_rate = env%porous(k)%vapour
         resistance(n)       = env%porous(k)%resistance
         contact(n)          = 1.0_wp
      end do
      stack%n = n
      do i = 1_ik, n
         node(i)%rad = surface_net_radiation(node(i)%rad, node(i)%emiss, env%lw_down, node(i)%temp)
         if (i < n) then
            node(i)%g_below = contact(i) / max(resistance(i), tiny_num)
         else
            node(i)%g_below = contact(i) * conductance_in_series(resistance(i), env%r_soil_top)
         end if
         if (i > 1_ik) node(i)%g_above = node(i - 1_ik)%g_below
      end do
      end associate
      call advect_through(env, stack%n_snow, stack%top_porous, n, stack%node, stack%soil_rise)
   end subroutine build_surface_stack

   !---~---
   !   surface_stack_exchange -- the ground surface at one canopy-air and soil-top state, on the
   ! step's stack (build_surface_stack), as ground_surface_exchange says: the stack's nodes
   ! relaxed over the step with the bottom one over the soil top at its temperature, the water
   ! rising from the soil bringing its heat at that temperature, and the bare soil.
   !---~---
   pure subroutine surface_stack_exchange(stack, env, h_ground, le_ground, g_top, ground_rad, stores, iterations,     &
                                          fallback, sweeps_capped, sweeps)
      type(surface_stack_t),  intent(in)  :: stack        !        the step's nodes
      type(surface_env_t),    intent(in)  :: env          !        the ground surface's surroundings at this state
      real(wp),               intent(out) :: h_ground, le_ground, g_top, ground_rad   ! [W/m2] as ground_surface_exchange's
      type(store_exchange_t), intent(out) :: stores
      integer(ik),            intent(out) :: iterations, fallback
      integer(ik), optional,  intent(out) :: sweeps_capped, sweeps
      type(surface_node_t) :: node(STACK_NODES_MAX)
      type(node_flux_t)    :: flux(STACK_NODES_MAX)
      real(wp)    :: h_bare, le_soil
      integer(ik) :: n, i
      stores = store_exchange_t()
      if (present(sweeps)) sweeps = 0_ik
      n = stack%n
      node(1:n) = stack%node(1:n)
      if (n > 0_ik) then
         node(n)%t_below = env%t_soil_top
         node(n)%q_in    = node(n)%q_in + stack%soil_rise * internal_energy_liquid(env%t_soil_top)
      end if
      call surface_stack_balance(node, n, env, flux, iterations, fallback, sweeps_capped=sweeps_capped, sweeps=sweeps)
      call ground_surface_fluxes(env%t_soil_top, env%can_temp, env%ggnet, env%rho_air, env%cp_cas, env%soil_evap,    &
                                 h_bare, le_soil)
      h_ground   = 0.0_wp
      le_ground  = le_soil
      ground_rad = 0.0_wp
      g_top      = -le_soil
      do i = 1_ik, n
         h_ground   = h_ground   + flux(i)%h
         le_ground  = le_ground  + flux(i)%le
         ground_rad = ground_rad + flux(i)%rad
         stores%energy_in(stack%store(i))  = flux(i)%energy_in
         stores%vapour_out(stack%store(i)) = flux(i)%w_flux
      end do
      if (n > 0_ik) g_top = g_top + flux(n)%g_below
      !--- The bare soil, over its exposed share, at the top soil node: its net radiation less its sensible heat goes into the soil.
      h_ground   = h_ground   + stack%share_soil * h_bare
      ground_rad = ground_rad + stack%share_soil * env%rnet_soil
      g_top      = g_top      + stack%share_soil * (env%rnet_soil - h_bare)
      call advected_heat(env, stack%n_snow, stack%top_porous, n, flux, g_top, stores%energy_in(WATER_LAYER))
      !--- The buried tissue's share of the pack's bottom node's heat, a matched pair with that layer.
      if (stack%n_snow > 0_ik .and. env%buried_cap > 0.0_wp) then
         stores%buried_heat = (env%buried_cap * flux(stack%n_snow)%t_surf - env%buried_energy) / env%dt
         stores%energy_in(WATER_LAYER) = stores%energy_in(WATER_LAYER) - stores%buried_heat
      end if
   end subroutine surface_stack_exchange

   !---~---
   !   The water the water network moved through the stack over the step, as the nodes read it
   ! (surface_node_t): down a chain from the free water through the porous layers (nodes
   ! top_porous .. n) into the soil, each face's net flow. Water a face carries from a node leaves
   ! it at its own temperature (m_out) and reaches the node across at that temperature (m_above,
   ! m_below); water from a store of held temperature brings the node a fixed heat (q_in). Where
   ! the pack's layers are the stack's top nodes (n_snow of them), the free water is part of
   ! the bottom one: what it gives the ground leaves it at its temperature, and what rises into it
   ! arrives at its giver's; its runoff leaves at the free water's stage temperature, a fixed
   ! heat. Where they are not, the free water keeps its stage temperature, and the water it gives
   ! the top porous layer brings that layer a fixed heat. The water rising from the soil into the
   ! bottom node (soil_rise) arrives at the soil top's temperature, which each evaluation sets
   ! (surface_stack_exchange).
   !---~---
   pure subroutine advect_through(env, n_snow, top_porous, n, node, soil_rise)
      type(surface_env_t),  intent(in)    :: env
      integer(ik),          intent(in)    :: n_snow          ! nodes 1 .. n_snow are the pack's layers
      integer(ik),          intent(in)    :: top_porous, n   ! the porous layers are nodes top_porous .. n
      type(surface_node_t), intent(inout) :: node(:)
      real(wp),             intent(out)   :: soil_rise       ! [kg/m2/s] up from the soil into node n
      real(wp)    :: q
      integer(ik) :: i, k
      q = env%free_down                       ! down the face above the top porous layer
      soil_rise = 0.0_wp
      if (n_snow > 0_ik) then
         node(n_snow)%m_out = max(q, 0.0_wp)
         node(n_snow)%q_in  = -env%runoff * internal_energy_liquid(env%free_temp)
         if (n < top_porous) soil_rise = max(-q, 0.0_wp)
      end if
      i = top_porous - 1_ik
      do k = N_POROUS, 1_ik, -1_ik
         if (.not. (env%porous(k)%dry_cap > 0.0_wp)) cycle
         i = i + 1_ik
         if (i == top_porous .and. n_snow == 0_ik) then
            node(i)%q_in  = node(i)%q_in + max(q, 0.0_wp) * internal_energy_liquid(env%free_temp)
            node(i)%m_out = node(i)%m_out + max(-q, 0.0_wp)
         else
            node(i)%m_above      = max(q, 0.0_wp)
            node(i - 1_ik)%m_below = max(-q, 0.0_wp)
            node(i)%m_out        = node(i)%m_out + max(-q, 0.0_wp)
            if (i > top_porous) node(i - 1_ik)%m_out = node(i - 1_ik)%m_out + max(q, 0.0_wp)
         end if
         q = env%porous(k)%down
      end do
      !--- The bottom porous layer's face into the soil: water up from the soil.
      if (n >= top_porous) then
         node(n)%m_out = node(n)%m_out + max(q, 0.0_wp)
         soil_rise     = max(-q, 0.0_wp)
      end if
   end subroutine advect_through

   !---~---
   !   The heat the water the water network moved carried at the stack's solution (advect_through's
   ! chain): into the soil top, the bottom porous layer's down at its temperature, or the free
   ! water's, at the water layer's node's or its stage temperature, where no porous layer lies,
   ! less what rose from the soil at its top's; and, where the pack is no node, the free water's
   ! own change, the water and its runoff leaving it at its stage temperature and the water
   ! rising into it at its giver's, which the pack's bottom store takes (a node's own balance
   ! holds them).
   !---~---
   pure subroutine advected_heat(env, n_snow, top_porous, n, flux, g_top, free_heat)
      type(surface_env_t), intent(in)    :: env
      integer(ik),         intent(in)    :: n_snow      ! the pack's nodes, the stack's top ones
      integer(ik),         intent(in)    :: top_porous, n
      type(node_flux_t),   intent(in)    :: flux(:)
      real(wp),            intent(inout) :: g_top       ! [W/m2] into the soil top
      real(wp),            intent(inout) :: free_heat   ! [W/m2] into the pack's bottom store
      real(wp)    :: q_soil, t_giver, t_first
      integer(ik) :: k
      q_soil  = env%free_down
      t_giver = env%free_temp
      if (n_snow > 0_ik) t_giver = flux(n_snow)%t_surf
      do k = N_POROUS, 1_ik, -1_ik
         if (env%porous(k)%dry_cap > 0.0_wp) q_soil = env%porous(k)%down
      end do
      t_first = env%t_soil_top
      if (n >= top_porous) then
         t_giver = flux(n)%t_surf
         t_first = flux(top_porous)%t_surf
      end if
      g_top = g_top + max(q_soil, 0.0_wp) * internal_energy_liquid(t_giver)                                     &
                    - max(-q_soil, 0.0_wp) * internal_energy_liquid(env%t_soil_top)
      if (n_snow > 0_ik) return
      free_heat = free_heat - (max(env%free_down, 0.0_wp) + env%runoff) * internal_energy_liquid(env%free_temp)     &
                            + max(-env%free_down, 0.0_wp) * internal_energy_liquid(t_first)
   end subroutine advected_heat

   !---~---
   !   Bare-ground fluxes to the canopy air, instantaneous: sensible through ggnet at the
   ! canopy air's density and specific heat, latent from the soil evaporation (already
   ! area-weighted) at the vapour enthalpy the canopy air receives. ground_surface_exchange
   ! assembles G_top and the snow blend.
   !---~---
   elemental pure subroutine ground_surface_fluxes(t_ground, t_cas, ggnet, rho, cp_cas, soil_evap, h_bare, le_soil)
      real(wp), intent(in)  :: t_ground, t_cas, ggnet       ! [K], [K], [m/s]
      real(wp), intent(in)  :: rho, cp_cas, soil_evap       ! [kg/m3], [J/kg/K], [kg/m2/s]
      real(wp), intent(out) :: h_bare, le_soil              ! [W/m2], [W/m2]
      h_bare  = sensible_heat_slope(ggnet, rho, cp_cas) * (t_ground - t_cas)
      le_soil = soil_evap * enthalpy_vapor(t_ground)
   end subroutine ground_surface_fluxes

   !---~---
   !   The sensible heat a ground surface store gives the canopy air per kelvin it is warmer
   ! [W/m2/K]: its conductance to the canopy air times the air's heat capacity per volume. The
   ! bare soil, the water layer and the porous layers all exchange through it.
   !---~---
   elemental real(wp) function sensible_heat_slope(ggnet, rho, cp_cas) result(slope)
      real(wp), intent(in) :: ggnet, rho, cp_cas   ! [m/s], [kg/m3], [J/kg/K]
      slope = ggnet * rho * cp_cas
   end function sensible_heat_slope

   !--- [W/m2/K] The conductance of two thermal resistances [m2 K/W] in series.
   elemental real(wp) function conductance_in_series(r_upper, r_lower) result(g)
      real(wp), intent(in) :: r_upper, r_lower
      g = 1.0_wp / max(r_upper + r_lower, tiny_num)
   end function conductance_in_series

   !---~---
   !   [W/m/K] The water layer's ice matrix's conductivity at the matrix's density, its ice over its
   ! depth (snow_matrix_conductivity); the law's at no density where it has no matrix, whose
   ! depth, nil, then carries no resistance.
   !---~---
   pure real(wp) function matrix_conductivity(layer, params) result(k)
      type(surface_layer_t),     intent(in) :: layer
      type(water_material_t),    intent(in) :: params
      real(wp) :: rho
      rho = 0.0_wp
      if (layer%depth > 0.0_wp) rho = water_layer_ice(layer) / layer%depth
      k = snow_matrix_conductivity(rho, params%conductivity_coeffs)
   end function matrix_conductivity

   !---~---
   !   surface_node_balance -- one node's exchange over dt, per unit ground area, its neighbours held,
   ! from a linearized backward-Euler balance of its energy that is not committed
   ! (docs/science/ground_surface_layers.md §3): the balance's one root T, in closed form on the
   ! plateau at the triple point or else on the ice or liquid line, with its dry heat capacity on
   ! each, and the fluxes at T (node_fluxes). Over its share of the ground it takes its net radiation
   ! and gives sensible heat and vapour, a kilogram of which carries enthalpy_vapor less the water's
   ! own energy; it takes heat from the node above and gives it to the node below, implicit in its
   ! own temperature, so a node of little heat capacity relaxes without overshooting; and the water
   ! that passes through it brings its giver's heat and leaves with its own, so the water leaving
   ! over the step is part of what the balance warms or cools (node_storage). Its live vapour is the
   ! saturating flux of the water it holds, a curve (node_vapour_curve): the balance runs on the curve's
   ! tangent at the start temperature, then again on its tangent at the temperature the node ended at,
   ! until the tangent lies on the curve there to STACK_TEMP_TOL (Newton's iteration), so a node that
   ! loses all its water to the air ends with none of its energy and never gives more than it holds. The
   ! stack's Gauss-Seidel sweeps solve each node by it.
   !---~---
   pure subroutine surface_node_balance(node, env, flux)
      type(surface_node_t), intent(in)  :: node
      type(surface_env_t),  intent(in)  :: env      ! the canopy air, the conductance to it and the step
      type(node_flux_t),    intent(out) :: flux
      type(node_lin_t) :: lin
      real(wp) :: a, dt, w, cd, e0, r0, drdt, u_freeze, u_melt, e_bal, t_new, fl_new
      real(wp) :: w_curve, dw_curve, gap   ! the vapour curve where the node ended, and its tangent's gap there
      integer(ik) :: pass
      a  = node%area
      dt = env%dt
      w  = node%water
      call node_storage(node, dt, cd, e0)
      call node_linearization(node, env, node%temp, lin)
      !---~---
      !   Solve e(T) = E^n + dt (r0 + drdt (T - T^n)): a porous node on its freezing curve by its own
      ! root (curve_node_root); the water layer on the plateau first, else on the ice or the liquid
      ! line, in closed form.
      !---~---
      do pass = 1_ik, STACK_NEWTON_MAX + 1_ik
         r0   = node_exchange(node, lin, node%temp) + link_heat(node, node%temp, node%t_above, node%t_below)
         drdt = node_slope(node, lin)                                                                           ! < 0
         if (node%on_curve) then
            call curve_node_root(node, cd, e0, r0, drdt, dt, t_new, fl_new)
         else
            u_freeze = (cd + w * cp_ice) * t_3ple
            u_melt   = u_freeze + w * latent_heat_fusion
            t_new    = t_3ple
            e_bal    = e0 + dt * (r0 + drdt * (t_3ple - node%temp))
            fl_new   = min(1.0_wp, max(0.0_wp, (e_bal - u_freeze) / max(w * latent_heat_fusion, tiny_num)))
            if (e_bal < u_freeze) then
               t_new  = (e0 + dt * (r0 - drdt * node%temp)) / (cd + w * cp_ice - dt * drdt)
               fl_new = 0.0_wp
            else if (e_bal > u_melt) then
               t_new  = (e0 + w * cp_liq * tsupercool_liq + dt * (r0 - drdt * node%temp))                      &
                        / (cd + w * cp_liq - dt * drdt)
               fl_new = 1.0_wp
            end if
         end if
         if (node%vapour_held) exit                              ! the water network's vapour is a rate, not a curve
         !---~---
         !   The curve where the node ended: how far the tangent solved on lies from it, and the
         ! tangent there, solved on again or, once on the curve, the one the fluxes take.
         !---~---
         call node_vapour_curve(node, env, t_new, w_curve, dw_curve)
         gap = tangent_gap(node, env, lin, t_new, w_curve)
         call set_vapour_tangent(node, t_new, w_curve, dw_curve, lin)
         if (gap <= STACK_TEMP_TOL * (cd + w * cp_ice + dt * abs(drdt)) .or. pass > STACK_NEWTON_MAX) exit
      end do
      call node_fluxes(node, lin, t_new, fl_new, flux)
   end subroutine surface_node_balance

   !---~---
   !   surface_stack_balance -- the stack's nodes, top down, relaxed over the step together: each
   ! node's linearized backward-Euler balance (surface_node_balance's) with the heat it takes
   ! from the node above and gives the node below, by conduction and with the water passing
   ! between them, implicit in both their temperatures, the bottom node's to the soil top at its
   ! temperature held. Newton on the nodes' energies, each node's temperature read off its energy
   ! on its own phase law (the ice line, the plateau at the triple point, the liquid line), so a node crossing a
   ! kink takes the next step from where it landed; the tridiagonal system's columns are
   ! diagonally dominant (the water a node gives is part of its own heat capacity), so it is never
   ! singular. A node's live vapour is the saturating flux of the water it holds, a curve
   ! (node_vapour_curve), solved on its tangent: where Newton ends, the tangent is compared with the curve at
   ! that temperature, and where it is off the tangent is retaken there and Newton run again, until the
   ! tangents lie on their curves (as a tissue's held latent pathway does, tissue_energy_balance). The
   ! fluxes are then the curves', so the vapour never passes the water the node holds, and a stack that
   ! sublimates a node whole leaves with all its energy. Newton not converged within
   ! STACK_NEWTON_MAX, or the tangents not on their curves within as many retakes, the nodes are swept
   ! top down, each its own balance with its neighbours held
   ! (surface_node_balance), until none moves by STACK_TEMP_TOL: nonlinear Gauss-Seidel, which
   ! converges here because each node's energy rises with its own temperature and falls with its
   ! neighbours'. The fluxes are formed once, at the solution's temperatures, so what one node
   ! gives the next takes. Returns the Newton iterations, whether it fell back (fallback = 1) and, if asked,
   ! whether the sweeps reached their cap with a node still moving (sweeps_capped = 1).
   !---~---
   pure subroutine surface_stack_balance(node, n, env, flux, iterations, fallback, newton_max, sweeps_capped, sweeps)
      type(surface_node_t), intent(inout) :: node(:)       ! the neighbours' temperatures are set
      integer(ik),          intent(in)    :: n
      type(surface_env_t),  intent(in)    :: env
      type(node_flux_t),    intent(out)   :: flux(:)
      integer(ik),          intent(out)   :: iterations
      integer(ik),          intent(out)   :: fallback
      integer(ik), optional, intent(in)   :: newton_max    ! Newton's most iterations (STACK_NEWTON_MAX)
      integer(ik), optional, intent(out)  :: sweeps_capped ! 1 if the sweeps reached STACK_SWEEP_MAX unsettled
      integer(ik), optional, intent(out)  :: sweeps        ! the Gauss-Seidel sweeps taken
      type(node_lin_t)  :: lin(n)
      type(node_flux_t) :: one
      real(wp)    :: e(n), e0(n), cd(n), t(n), fl(n), dtde(n), res(n), cap(n), slope(n)
      real(wp)    :: lower(n), diag(n), upper(n), de(n)
      real(wp)    :: moved, w_curve, dw_curve
      integer(ik) :: i, it, sweep, it_max, pass
      logical     :: converged, singular, off_curve
      iterations = 0_ik
      fallback   = 0_ik
      if (present(sweeps_capped)) sweeps_capped = 0_ik
      if (present(sweeps)) sweeps = 0_ik
      if (n == 0_ik) return
      it_max = STACK_NEWTON_MAX
      if (present(newton_max)) it_max = newton_max
      do i = 1_ik, n
         call node_storage(node(i), env%dt, cd(i), e0(i))
         call node_linearization(node(i), env, node(i)%temp, lin(i))
      end do
      !---~---
      !   Newton starts each node at its start temperature: a porous node's energy at the step's
      ! start holds the water its vapour takes, so it starts less that water's own energy.
      !---~---
      e = e0
      do i = 1_ik, n
         if (node(i)%on_curve .and. node(i)%vapour_held) e(i) = e0(i) - env%dt * node(i)%vapour_rate          &
                                                                * water_specific_energy(node(i)%temp, node(i)%fliq)
      end do
      !---~---
      !   Newton on the nodes' energies, on the vapour's tangent as it stands (the tangent at each live node's start
      ! temperature at first); then each live node's tangent is compared with its curve at the temperature
      ! Newton ended at, and where one is off by more than the solve's tolerance every such tangent is retaken
      ! there and Newton run again from where it stopped, until the tangents lie on the curves. Newton
      ! that does not converge, or tangents not on their curves within STACK_NEWTON_MAX retakes, leave the sweeps.
      !---~---
      converged = .false.
      do pass = 1_ik, STACK_NEWTON_MAX + 1_ik
         do i = 1_ik, n
            slope(i) = node_slope(node(i), lin(i))
         end do
         newton: do it = 1_ik, it_max + 1_ik
            call stack_residual(node, lin, n, env%dt, e0, cd, e, t, fl, dtde, res, cap)
            if (all(abs(res) <= STACK_TEMP_TOL * (cap + env%dt * abs(slope)))) then
               converged = .true.
               exit newton
            end if
            if (it > it_max) exit newton
            iterations = iterations + 1_ik
            do i = 1_ik, n
               diag(i)  = 1.0_wp - env%dt * slope(i) * dtde(i)
               lower(i) = 0.0_wp
               upper(i) = 0.0_wp
               if (i > 1_ik) lower(i) = -env%dt * (node(i)%g_above + cp_liq * node(i)%m_above) * dtde(i - 1_ik)
               if (i < n)    upper(i) = -env%dt * (node(i)%g_below + cp_liq * node(i)%m_below) * dtde(i + 1_ik)
            end do
            call thomas_solve(lower, diag, upper, -res, de, n, singular)
            if (singular) exit newton      ! no Newton step to take: the sweeps below solve it
            e = e + de
         end do newton
         if (.not. converged) exit
         !---~---
         !   Newton met the balance on these tangents: are they on their curves where it ended? Each
         ! live node's tangent is then retaken there: Newton runs again on it, or, all on their
         ! curves, it is the one the node's vapour takes at the solution.
         !---~---
         off_curve = .false.
         do i = 1_ik, n
            if (node(i)%vapour_held) cycle
            call node_vapour_curve(node(i), env, t(i), w_curve, dw_curve)
            if (tangent_gap(node(i), env, lin(i), t(i), w_curve) > STACK_TEMP_TOL * (cap(i) + env%dt * abs(slope(i))))  &
               off_curve = .true.
            call set_vapour_tangent(node(i), t(i), w_curve, dw_curve, lin(i))
         end do
         if (.not. off_curve) exit
         converged = .false.
         if (pass > STACK_NEWTON_MAX) exit
      end do
      if (.not. converged) then
         fallback = 1_ik
         do sweep = 1_ik, STACK_SWEEP_MAX
            moved = 0.0_wp
            do i = 1_ik, n
               if (i > 1_ik) node(i)%t_above = t(i - 1_ik)
               if (i < n)    node(i)%t_below = t(i + 1_ik)
               call surface_node_balance(node(i), env, one)
               moved = max(moved, abs(one%t_surf - t(i)))
               t(i)  = one%t_surf
               if (.not. node(i)%vapour_held) call node_vapour_tangent(node(i), env, t(i), lin(i))
               e(i)  = e0(i) + env%dt * (node_exchange(node(i), lin(i), t(i))                                &
                                         + link_heat(node(i), t(i), neighbour_temp(i - 1_ik), neighbour_temp(i + 1_ik)))
            end do
            if (moved <= STACK_TEMP_TOL) exit
         end do
         if (present(sweeps_capped) .and. moved > STACK_TEMP_TOL) sweeps_capped = 1_ik
         if (present(sweeps)) sweeps = min(sweep, STACK_SWEEP_MAX)
         call stack_residual(node, lin, n, env%dt, e0, cd, e, t, fl, dtde, res, cap)
         !--- The vapour each node gives is its curve's at the solution's temperature: the tangent there.
         do i = 1_ik, n
            if (.not. node(i)%vapour_held) call node_vapour_tangent(node(i), env, t(i), lin(i))
         end do
      end if
      !--- The fluxes at the solution, each link's once.
      do i = 1_ik, n
         if (i > 1_ik) node(i)%t_above = t(i - 1_ik)
         if (i < n)    node(i)%t_below = t(i + 1_ik)
         call node_fluxes(node(i), lin(i), t(i), fl(i), flux(i))
      end do
   contains
      !--- [K] Node j's temperature in the sweep, its neighbour's held one beyond the stack's ends.
      pure real(wp) function neighbour_temp(j) result(tj)
         integer(ik), intent(in) :: j
         if (j < 1_ik) then
            tj = node(1)%t_above
         else if (j > n) then
            tj = node(n)%t_below
         else
            tj = t(j)
         end if
      end function neighbour_temp
   end subroutine surface_stack_balance

   !---~---
   !   The stack's residuals at the nodes' energies e: each node's temperature, liquid fraction and
   ! dT/dE on its phase law, its heat capacity there (node_phase, with the water it gives as part
   ! of its heat capacity, node_storage), and R = e - E^n - dt Phi, Phi its exchange
   ! (node_exchange) plus its links at those temperatures (link_heat), the top node's above and
   ! the bottom node's below at the held ones.
   !---~---
   pure subroutine stack_residual(node, lin, n, dt, e0, cd, e, t, fl, dtde, res, cap)
      type(surface_node_t), intent(in)  :: node(:)
      type(node_lin_t),     intent(in)  :: lin(:)
      integer(ik),          intent(in)  :: n
      real(wp),             intent(in)  :: dt, e0(:), cd(:), e(:)
      real(wp),             intent(out) :: t(:), fl(:), dtde(:), res(:), cap(:)
      real(wp)    :: t_up, t_down
      integer(ik) :: i
      do i = 1_ik, n
         call node_phase(node(i), e(i), cd(i), t(i), fl(i), dtde(i), cap(i))
      end do
      do i = 1_ik, n
         t_up   = node(i)%t_above
         t_down = node(i)%t_below
         if (i > 1_ik) t_up   = t(i - 1_ik)
         if (i < n)    t_down = t(i + 1_ik)
         res(i) = e(i) - e0(i) - dt * (node_exchange(node(i), lin(i), t(i)) + link_heat(node(i), t(i), t_up, t_down))
      end do
   end subroutine stack_residual

   !---~---
   !   A node's storage over the step [J/m2/K], [J/m2]: the water leaving it over the step goes at
   ! its own temperature, as liquid, so its heat over the step is part of the node's, a heat
   ! capacity m_out dt cp_liq beside its dry matter's (cd), and its energy at the step's start
   ! (e0) counts that water's energy from the liquid line's datum. The phase law then gives the
   ! node's temperature from e0 and what it takes over the step.
   !---~---
   pure subroutine node_storage(node, dt, cd, e0)
      type(surface_node_t), intent(in)  :: node
      real(wp),             intent(in)  :: dt
      real(wp),             intent(out) :: cd, e0
      real(wp) :: c_out
      c_out = node%m_out * dt * cp_liq
      cd    = node%dry_cap + c_out
      e0    = node%energy + c_out * tsupercool_liq
   end subroutine node_storage

   !---~---
   !   [W/m2] The heat a node takes over its links at temperature t, its neighbours at t_up and
   ! t_down: conduction from the node above and to the node below, and the water arriving from
   ! each at its giver's temperature and from the stores of held temperature (q_in).
   !---~---
   pure real(wp) function link_heat(node, t, t_up, t_down) result(q)
      type(surface_node_t), intent(in) :: node
      real(wp),             intent(in) :: t, t_up, t_down
      q = node%g_above * (t_up - t) - node%g_below * (t - t_down)                                               &
          + node%m_above * internal_energy_liquid(t_up) + node%m_below * internal_energy_liquid(t_down) + node%q_in
   end function link_heat

   !---~---
   !   [W/m2] A node's exchange with the canopy air and its radiation at temperature t, per unit
   ! ground area, on its linearization: over its share of the ground its net radiation less its
   ! sensible heat and its vapour's latent heat, and a held vapour's latent heat.
   !---~---
   pure real(wp) function node_exchange(node, lin, t) result(phi)
      type(surface_node_t), intent(in) :: node
      type(node_lin_t),     intent(in) :: lin
      real(wp),             intent(in) :: t
      real(wp) :: dtemp
      dtemp = t - node%temp
      phi = node%area * (node%rad - lin%h_n - lin%dh_dt * dtemp                                                 &
                         - lin%l_vap * (lin%w_n + lin%dw_dt * dtemp))                                           &
            - (lin%l_held + lin%dl_held * dtemp) * lin%vh
   end function node_exchange

   !---~---
   !   A node's live vapour at temperature t [kg/m2/s per unit of its share] and its slope in t: the
   ! saturating flux of the water the node holds over the step (supply_limit), S (1 - exp(-d/S)), of
   ! the demand d the canopy air's humidity and the node's own saturation set. It goes smoothly to
   ! zero as the node empties and never passes what the node holds. A node with no share has no limit.
   !---~---
   pure subroutine node_vapour_curve(node, env, t, w, dw)
      type(surface_node_t), intent(in)  :: node
      type(surface_env_t),  intent(in)  :: env
      real(wp),             intent(in)  :: t    ! [K]
      real(wp),             intent(out) :: w    ! [kg/m2/s]
      real(wp),             intent(out) :: dw   ! [kg/m2/s/K]
      real(wp) :: ratio, dratio, qs, dqs
      call sat_specific_humidity_and_slope(t, env%press, qs, dqs, node%fliq)
      w  = env%ggnet * env%rho_air * (qs - env%can_shv)
      dw = env%ggnet * env%rho_air * dqs
      if (node%area > 0.0_wp) then
         call supply_limit(w, node%water / (env%dt * node%area), ratio, dratio)
         w  = ratio * w
         dw = dratio * dw
      end if
   end subroutine node_vapour_curve

   !---~---
   !   The line tangent to a node's live vapour curve at t_tan (lin%w_n, lin%dw_dt): its value at the node's
   ! start temperature, the point node_exchange measures from, and its slope. At the start temperature it
   ! is the curve's value and slope there; at the temperature the solve reached it is the line the next
   ! Newton iteration solves on.
   !---~---
   pure subroutine node_vapour_tangent(node, env, t_tan, lin)
      type(surface_node_t), intent(in)    :: node
      type(surface_env_t),  intent(in)    :: env
      real(wp),             intent(in)    :: t_tan   ! [K] the tangent point
      type(node_lin_t),     intent(inout) :: lin
      real(wp) :: w, dw
      call node_vapour_curve(node, env, t_tan, w, dw)
      call set_vapour_tangent(node, t_tan, w, dw, lin)
   end subroutine node_vapour_tangent

   !--- The tangent from the curve's value w [kg/m2/s] and slope dw [kg/m2/s/K] at t_tan [K] (node_vapour_curve's).
   pure subroutine set_vapour_tangent(node, t_tan, w, dw, lin)
      type(surface_node_t), intent(in)    :: node
      real(wp),             intent(in)    :: t_tan, w, dw
      type(node_lin_t),     intent(inout) :: lin
      lin%w_n   = w + dw * (node%temp - t_tan)
      lin%dw_dt = dw
   end subroutine set_vapour_tangent

   !---~---
   !   [J/m2] How far a node's vapour tangent lies from its curve at temperature t, whose value
   ! there is w (node_vapour_curve's), as the heat the difference carries over the step.
   !---~---
   pure real(wp) function tangent_gap(node, env, lin, t, w) result(gap)
      type(surface_node_t), intent(in) :: node
      type(surface_env_t),  intent(in) :: env
      type(node_lin_t),     intent(in) :: lin
      real(wp),             intent(in) :: t   ! [K]
      real(wp),             intent(in) :: w   ! [kg/m2/s]
      gap = node%area * abs(lin%l_vap) * env%dt * abs(w - (lin%w_n + lin%dw_dt * (t - node%temp)))
   end function tangent_gap

   !--- [W/m2/K] How a node's balance changes with its own temperature, on its linearization (< 0).
   pure real(wp) function node_slope(node, lin) result(slope)
      type(surface_node_t), intent(in) :: node
      type(node_lin_t),     intent(in) :: lin
      slope = -(node%area * (lin%dh_dt + lin%l_vap * lin%dw_dt)                                                 &
                + lin%dl_held * lin%vh + node%g_above + node%g_below)
   end function node_slope

   !---~---
   !   A node's linearization about its temperature at the step's start (node_lin_t), the vapour's
   ! tangent taken at t_tan: its sensible heat through the canopy air's conductance, its vapour live (the
   ! tangent of node_vapour_curve) or held, the vapour's latent heat less the water's own energy (from the
   ! datum, so a trace of water stays exact). The water layer holds the water
   ! of its vapour over the step: the balance takes the vapour's latent heat and the water leaves with its own
   ! energy at the node's end state (water_specific_energy), held vapour too. A porous layer's held vapour is the water
   ! network's, its water apart from what the layer keeps over the step (node%water): the vapour
   ! takes its whole enthalpy at the layer's temperature from the layer's energy, and the layer's
   ! phase law reads what is left. So the vapour reaches the canopy air with its own enthalpy, and
   ! the layer's balance does not depend on which phase gave it, which on the freezing curve
   ! would jump by the latent heat of fusion at the curve's onset, where a stage's canopy-air
   ! balance, its ground's sources jumping, could have no root.
   !---~---
   pure subroutine node_linearization(node, env, t_tan, lin)
      type(surface_node_t), intent(in)  :: node
      type(surface_env_t),  intent(in)  :: env
      real(wp),             intent(in)  :: t_tan   ! [K] where the live vapour's tangent is taken
      type(node_lin_t),     intent(out) :: lin
      lin%dh_dt = sensible_heat_slope(env%ggnet, env%rho_air, env%cp_cas)
      lin%h_n   = lin%dh_dt * (node%temp - env%can_temp)
      if (node%vapour_held) then
         lin%vh = node%vapour_rate
      else
         call node_vapour_tangent(node, env, t_tan, lin)
      end if
      lin%l_vap    = enthalpy_vapor(node%temp) - water_specific_energy(node%temp, node%fliq)
      lin%l_held   = lin%l_vap
      lin%dl_held  = 0.0_wp
      if (node%on_curve) then
         lin%l_held  = enthalpy_vapor(node%temp)
         lin%dl_held = cp_vap
      end if
   end subroutine node_linearization

   !---~---
   !   A node's fluxes at its temperature t and liquid fraction fl, the node above at t_above and
   ! the one below at t_below, per unit ground area, positive away from the node: its net
   ! radiation, sensible heat, vapour and its latent heat with the leaving water's own energy, its
   ! conduction to the node below, and its net gain, the water passing through it included.
   !---~---
   pure subroutine node_fluxes(node, lin, t, fl, flux)
      type(surface_node_t), intent(in)  :: node
      type(node_lin_t),     intent(in)  :: lin
      real(wp),             intent(in)  :: t, fl
      type(node_flux_t),    intent(out) :: flux
      real(wp) :: dtemp
      dtemp = t - node%temp
      flux%t_surf    = t
      flux%rad       = node%area * node%rad
      flux%h         = node%area * (lin%h_n + lin%dh_dt * dtemp)
      flux%w_flux    = node%area * (lin%w_n + lin%dw_dt * dtemp) + lin%vh
      flux%le        = flux%w_flux * (lin%l_vap + water_specific_energy(t, fl))
      if (node%on_curve) flux%le = (flux%w_flux - lin%vh) * (lin%l_vap + water_specific_energy(t, fl))           &
                                   + lin%vh * (lin%l_held + lin%dl_held * dtemp)
      flux%g_below   = node%g_below * (t - node%t_below)
      flux%energy_in = flux%rad - flux%h - flux%le + link_heat(node, t, node%t_above, node%t_below)               &
                       - node%m_out * internal_energy_liquid(t)
   end subroutine node_fluxes

   !---~---
   !   A node's temperature, liquid fraction, dT/dE and heat capacity [J/m2/K] at an energy e
   ! [J/m2] with dry heat capacity cd [J/m2/K]: the water layer's on pure water's law
   ! (water_phase), a porous layer's on its freezing curve (porous_energy_state, per volume of its
   ! depth), its temperature fixed at t_3ple while water it stores beyond saturation melts.
   !---~---
   pure subroutine node_phase(node, e, cd, t, fl, dtde, cap)
      type(surface_node_t), intent(in)  :: node
      real(wp),             intent(in)  :: e, cd
      real(wp),             intent(out) :: t, fl, dtde, cap
      real(wp) :: de
      if (.not. node%on_curve) then
         call water_phase(e, node%water, cd, t, fl, dtde, cap)
         return
      end if
      call porous_energy_state(e / node%depth, node%water / (rho_h2o * node%depth), cd / node%depth, node%curve,  &
                               t, fl, de, first_temp=node%temp)
      cap  = de * node%depth
      dtde = 1.0_wp / max(cap, tiny_num)
      if (t == t_3ple .and. fl < 1.0_wp) dtde = 0.0_wp
   end subroutine node_phase

   !---~---
   !   A porous node's balance over the step, its neighbours held, on its freezing curve: the root e
   ! of g(e) = e - e0 - dt (r0 + drdt (T(e) - T^n)), and its temperature and liquid fraction there.
   ! g rises with e at slope 1 or more (drdt < 0, and T rises with e), so a bracket lies one
   ! residual from e0; Newton's step is taken where it falls inside the bracket, the Illinois
   ! method's point where it does not.
   !---~---
   pure subroutine curve_node_root(node, cd, e0, r0, drdt, dt, t, fl)
      type(surface_node_t), intent(in)  :: node
      real(wp),             intent(in)  :: cd, e0, r0, drdt, dt   ! [J/m2/K], [J/m2], [W/m2], [W/m2/K], [s]
      real(wp),             intent(out) :: t, fl                  ! [K], [-]
      type(root_bracket_t) :: br
      real(wp)    :: e, g, dtde, cap, e_new, t_end, fl_end, d_end, c_end
      integer(ik) :: it
      e = e0
      call node_balance_on_curve(node, cd, e0, r0, drdt, dt, e, g, t, fl, dtde, cap)
      if (abs(g) <= STACK_TEMP_TOL * (cap + dt * abs(drdt))) return
      br%a = min(e0, e0 - g)
      br%b = max(e0, e0 - g)
      call node_balance_on_curve(node, cd, e0, r0, drdt, dt, br%a, br%fa, t_end, fl_end, d_end, c_end)
      call node_balance_on_curve(node, cd, e0, r0, drdt, dt, br%b, br%fb, t_end, fl_end, d_end, c_end)
      do it = 1_ik, STACK_ROOT_MAX
         e_new = e - g / (1.0_wp - dt * drdt * dtde)
         if (.not. (e_new > br%a .and. e_new < br%b)) e_new = regula_falsi_point(br)
         e = e_new
         call node_balance_on_curve(node, cd, e0, r0, drdt, dt, e, g, t, fl, dtde, cap)
         if (abs(g) <= STACK_TEMP_TOL * (cap + dt * abs(drdt))) exit
         call illinois_narrow(br, e, g)
      end do
   end subroutine curve_node_root

   !--- curve_node_root's residual g at energy e, with the node's temperature, liquid fraction, dT/dE and heat capacity there.
   pure subroutine node_balance_on_curve(node, cd, e0, r0, drdt, dt, e, g, t, fl, dtde, cap)
      type(surface_node_t), intent(in)  :: node
      real(wp),             intent(in)  :: cd, e0, r0, drdt, dt, e
      real(wp),             intent(out) :: g, t, fl, dtde, cap
      call node_phase(node, e, cd, t, fl, dtde, cap)
      g = e - e0 - dt * (r0 + drdt * (t - node%temp))
   end subroutine node_balance_on_curve

   !---~---
   !   Water with dry heat (internal_energy_to_temp) at an energy: its temperature, liquid
   ! fraction, dT/dE (0 on the plateau at the triple point) and the heat capacity of its line, the ice line's on
   ! the plateau [J/m2/K].
   !---~---
   elemental pure subroutine water_phase(e, w, cd, t, fl, dtde, cap)
      real(wp), intent(in)  :: e, w, cd   ! [J/m2], [kg/m2], [J/m2/K]
      real(wp), intent(out) :: t, fl, dtde, cap
      call internal_energy_to_temp(e, w, cd, t, fl)
      cap  = cd + w * cp_ice
      dtde = 0.0_wp
      if (e < (cd + w * cp_ice) * t_3ple) then
         dtde = 1.0_wp / max(cap, tiny_num)
      else if (fl >= 1.0_wp) then
         cap  = cd + w * cp_liq
         dtde = 1.0_wp / max(cap, tiny_num)
      end if
   end subroutine water_phase

   !--- The pack: its stage before a step, its cover, and its commit after.


   !--- [kg/m2] What the pack's layers hold over the step, its free water apart.
   pure real(wp) function pack_water_of(env) result(w)
      type(surface_env_t), intent(in) :: env
      integer(ik) :: j
      w = 0.0_wp
      do j = 1_ik, env%n_snow
         w = w + env%pack(j)%water
      end do
   end function pack_water_of

end module ed_surface
