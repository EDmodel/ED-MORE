! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_surface -- the ground's surface: the water layer (snow, ice and ponded water, a pack of
! one or more layers), the porous layers and the bare soil, each exposed over its share of the
! ground (the pack's its top layer's), together giving
! the soil-top boundary and the canopy-air fluxes (docs/science/ground_surface_layers.md):
!   * ground_surface_exchange -- the surfaces at one canopy-air and soil-top state;
!   * ground_surface_fluxes -- the bare ground's sensible and latent fluxes;
!   * water_layer_stage -- the water layer before a step: the water that reaches it, its
!     free water out to the water network, and a film's temperature; water_layer_cover;
!   * water_layer_commit -- the water layer after a step: its exchange, its free water back
!     and the condensate, and its ice matrix;
!   * ground_exposed_shares -- each surface's exposed share, from the layers' covers;
!   * ground_optics_mix / surface_shortwave -- the ground's optics, its surfaces' mixed by their
!     exposed shares, and the shortwave each surface absorbs at its own;
!   * surface_stack_balance -- the stack's nodes, the pack's layers and the litter,
!     relaxed over the step together, with the heat the water the water network moves through
!     them carries; surface_node_balance -- one node's, its neighbours held.
!---~---
module ed_surface
   use ed_kinds,                only : wp, ik
   use ed_constants,            only : t_3ple, tiny_num, cp_air, cp_ice, cp_liq, cp_vap, stefan_boltzmann, &
                                       latent_heat_fusion, tsupercool_liq, rho_h2o
   use ed_therm_lib,            only : internal_energy_to_temp, sat_specific_humidity,                        &
                                       sat_specific_humidity_temp_deriv, enthalpy_vapor,           &
                                       internal_energy_liquid
   use ed_patch_state_vars,     only : ground_store_t, surface_layer_t, ground_surface_state_t, ground_store_present, &
                                       store_move, set_water_layer_temp, water_layer_ice, surface_layer_of,         &
                                       put_surface_layer
   use ed_ground_surface_params, only : water_material_t, snow_tables_t, N_POROUS, WATER_LAYER, N_WATER_MAX,     &
                                        N_SURFACE, N_SURFACE_LAYER_MAX, BAND_VIS, BAND_NIR
   use ed_linear_algebra,       only : thomas_solve
   use ed_snow_physics,         only : fresh_snow_density, pack_compact, pack_grain_growth, snow_albedo
   use ed_numerics,             only : root_bracket_t, regula_falsi_point, illinois_narrow, within_roundoff, supply_limit
   use ed_soil_hydr_lib,        only : soil_layer_curve_t
   use ed_ground_surface_lib,   only : water_layer_cover, water_layer_albedo, surface_layer_total_depth,      &
                                       water_layer_free_water, water_layer_resistance, water_layer_bulk_density, &
                                       matrix_depth_update, porous_energy_state, film_on_porous_layer,          &
                                       water_layer_optics_shares, snow_matrix_conductivity, exposed_shares,  &
                                       new_snow_radius, grain_radius_mix, refrozen_grain_radius
   implicit none
   private

   public :: ground_surface_exchange, ground_surface_fluxes
   public :: water_layer_stage, water_layer_commit, commit_surface_layer_exchange, water_layer_cover_of
   public :: pack_of, put_pack
   public :: water_layer_ice, water_layer_exposed
   public :: ground_exposed_shares, ground_optics_mix, surface_shortwave, snow_albedos
   public :: surface_env_t, porous_node_env_t, water_stage_out_t, surface_node_t, node_flux_t, store_exchange_t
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
      real(wp) :: cp_cas   = cp_air                     ! [J/kg/K] its specific heat (cas_heat_capacity); dry until set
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
      real(wp) :: snowfac    = 0.0_wp                   ! [-] (water_layer_cover_of; 0 for a film)
      type(water_material_t) :: params                  ! the water layer's material
      real(wp) :: dt         = 0.0_wp                   ! [s] the step
   end type surface_env_t

   !---~---
   !   What the pack's stage returns, per unit ground area: whether what it holds over the step is
   ! a layer (from min_depth deep), which exchanges, or a film or a skim, which does not; its
   ! free water and that water's energy, which the water network moves over the step, and its
   ! temperature; the enthalpy the throughfall and the shed water brought across the column's
   ! boundary; the heat a film took from the node it lies on; and the pack's ice at the stage's
   ! start, the snow it took, and the ice each layer holds over the step, top down, which the
   ! update's matrix law and the ice-melt export read.
   !---~---
   type :: water_stage_out_t
      logical  :: is_layer    = .false.
      type(ground_store_t) :: free                      ! [kg/m2], [J/m2]
      real(wp) :: free_temp   = t_3ple                  ! [K]
      real(wp) :: inflow_enth = 0.0_wp                  ! [J/m2]
      real(wp) :: film_heat   = 0.0_wp                  ! [J/m2] from the node it lies on, into the film
      real(wp) :: ice_start   = 0.0_wp                  ! [kg/m2]
      real(wp) :: snowfall    = 0.0_wp                  ! [kg/m2]
      real(wp) :: ice_held(N_WATER_MAX) = 0.0_wp        ! [kg/m2]
   end type water_stage_out_t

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
   !   A node's exchange with the canopy air and its emission, linearized about its temperature at
   ! the step's start: the sensible heat and its slope, its vapour live (and its slope) or held,
   ! the vapour's latent heat less the water's own energy, the energy a kilogram of its held vapour
   ! takes from its balance and that energy's slope, and its emission's slope.
   !---~---
   type :: node_lin_t
      real(wp) :: h_n = 0.0_wp, dh_dt = 0.0_wp           ! [W/m2], [W/m2/K]
      real(wp) :: w_n = 0.0_wp, dw_dt = 0.0_wp           ! [kg/m2/s], [kg/m2/s/K] per unit of the node's share
      real(wp) :: vh  = 0.0_wp                           ! [kg/m2/s] held, per unit ground area
      real(wp) :: l_vap = 0.0_wp                         ! [J/kg]
      real(wp) :: l_held = 0.0_wp, dl_held = 0.0_wp      ! [J/kg], [J/kg/K]
      real(wp) :: demit_dt = 0.0_wp                      ! [W/m2/K]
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
   ! so le_soil is added whole; the soil top pays for it.
   !---~---
   pure subroutine ground_surface_exchange(env, h_ground, le_ground, g_top, ground_rad, stores, iterations, fallback,   &
                                          sweeps_capped, vapour_held)
      type(surface_env_t),    intent(in)  :: env          !        the ground surface's surroundings
      real(wp),               intent(out) :: h_ground     ! [W/m2] sensible heat to the canopy air
      real(wp),               intent(out) :: le_ground    ! [W/m2] latent heat to the canopy air
      real(wp),               intent(out) :: g_top        ! [W/m2] net energy into the soil top, its water's heat included
      real(wp),               intent(out) :: ground_rad   ! [W/m2] net radiation, the layers' and the bare soil's
      type(store_exchange_t), intent(out) :: stores       !        each surface store's exchange (0 without it)
      integer(ik),            intent(out) :: iterations   !        the stack's Newton iterations
      integer(ik),            intent(out) :: fallback     !        1 if the stack fell back to Gauss-Seidel sweeps
      integer(ik), optional,  intent(out) :: sweeps_capped   !     1 if those sweeps reached their cap
      integer(ik), optional,  intent(out) :: vapour_held     !     1 if the stack held a node's vapour at the water it holds
      type(surface_node_t) :: node(STACK_NODES_MAX)
      type(node_flux_t)    :: flux(STACK_NODES_MAX)
      real(wp)    :: resistance(STACK_NODES_MAX), contact(STACK_NODES_MAX), cover, h_bare, le_soil
      real(wp)    :: share(N_SURFACE), share_soil   ! [-] each surface's exposed share, the bare soil's
      integer(ik) :: store(STACK_NODES_MAX), n, i, j, k, top_porous
      integer(ik) :: n_snow   ! the pack's nodes, the stack's top ones
      type(surface_layer_t) :: exposed
      stores = store_exchange_t()
      cover  = max(0.0_wp, min(1.0_wp, env%snowfac))
      call ground_exposed_shares(cover, env%porous%dry_cap > 0.0_wp, env%porous_cover, share, share_soil)
      n = 0_ik
      n_snow = 0_ik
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
         n_snow = n
      end if
      top_porous = n + 1_ik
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
      do i = 1_ik, n
         node(i)%rad = node(i)%rad + node(i)%emiss * (env%lw_down - stefan_boltzmann * node(i)%temp ** 4)
         if (i < n) then
            node(i)%g_below = contact(i) / max(resistance(i), tiny_num)
         else
            node(i)%g_below = contact(i) * conductance_in_series(resistance(i), env%r_soil_top)
            node(i)%t_below = env%t_soil_top
         end if
         if (i > 1_ik) node(i)%g_above = node(i - 1_ik)%g_below
      end do
      call advect_through(env, n_snow, top_porous, n, node)
      call surface_stack_balance(node, n, env, flux, iterations, fallback, sweeps_capped=sweeps_capped, vapour_held=vapour_held)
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
         stores%energy_in(store(i))  = flux(i)%energy_in
         stores%vapour_out(store(i)) = flux(i)%w_flux
      end do
      if (n > 0_ik) g_top = g_top + flux(n)%g_below
      !--- The bare soil, over its exposed share, at the top soil node: its net radiation less its sensible heat goes into the soil.
      h_ground   = h_ground   + share_soil * h_bare
      ground_rad = ground_rad + share_soil * env%rnet_soil
      g_top      = g_top      + share_soil * (env%rnet_soil - h_bare)
      call advected_heat(env, n_snow, top_porous, n, flux, g_top, stores%energy_in(WATER_LAYER))
      !--- The buried tissue's share of the pack's bottom node's heat, a matched pair with that layer.
      if (n_snow > 0_ik .and. env%buried_cap > 0.0_wp) then
         stores%buried_heat = (env%buried_cap * flux(n_snow)%t_surf - env%buried_energy) / env%dt
         stores%energy_in(WATER_LAYER) = stores%energy_in(WATER_LAYER) - stores%buried_heat
      end if
   end subroutine ground_surface_exchange

   !---~---
   !   The water the water network moved through the stack over the step, as the nodes read it
   ! (surface_node_t): down a chain from the free water through the porous layers (nodes
   ! top_porous .. n) into the soil, each face's net flow. Water a face carries from a node leaves
   ! it at its own temperature (m_out) and reaches the node across at that temperature (m_above,
   ! m_below); water from the soil, whose temperature is held, brings the node a fixed heat (q_in).
   ! Where the pack's layers are the stack's top nodes (n_snow of them), the free water is part of
   ! the bottom one: what it gives the ground leaves it at its temperature, and what rises into it
   ! arrives at its giver's; its runoff leaves at the free water's stage temperature, a fixed
   ! heat. Where they are not, the free water keeps its stage temperature, and the water it gives
   ! the top porous layer brings that layer a fixed heat.
   !---~---
   pure subroutine advect_through(env, n_snow, top_porous, n, node)
      type(surface_env_t),  intent(in)    :: env
      integer(ik),          intent(in)    :: n_snow          ! nodes 1 .. n_snow are the pack's layers
      integer(ik),          intent(in)    :: top_porous, n   ! the porous layers are nodes top_porous .. n
      type(surface_node_t), intent(inout) :: node(:)
      real(wp)    :: q
      integer(ik) :: i, k
      q = env%free_down                       ! down the face above the top porous layer
      if (n_snow > 0_ik) then
         node(n_snow)%m_out = max(q, 0.0_wp)
         node(n_snow)%q_in  = -env%runoff * internal_energy_liquid(env%free_temp)
         if (n < top_porous) node(n_snow)%q_in = node(n_snow)%q_in                                              &
                                                 + max(-q, 0.0_wp) * internal_energy_liquid(env%t_soil_top)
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
      !--- The bottom porous layer's face into the soil: water up from the soil at its top's temperature.
      if (n >= top_porous) then
         node(n)%m_out = node(n)%m_out + max(q, 0.0_wp)
         node(n)%q_in  = node(n)%q_in + max(-q, 0.0_wp) * internal_energy_liquid(env%t_soil_top)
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

   !--- [W/m2/K] How a surface's thermal emission grows with its temperature: d(eps sigma T^4)/dT.
   elemental real(wp) function emission_slope(emiss, temp) result(slope)
      real(wp), intent(in) :: emiss, temp   ! [-], [K]
      slope = 4.0_wp * emiss * stefan_boltzmann * temp ** 3
   end function emission_slope

   !--- [W/m2/K] The conductance of two thermal resistances [m2 K/W] in series.
   elemental real(wp) function conductance_in_series(r_upper, r_lower) result(g)
      real(wp), intent(in) :: r_upper, r_lower
      g = 1.0_wp / max(r_upper + r_lower, tiny_num)
   end function conductance_in_series

   !---~---
   !   ground_exposed_shares -- each surface's exposed share of the ground [-] (exposed_shares),
   ! its surfaces top down: the pack, of cover water_cover, over the porous layers present,
   ! each of its own cover (one less its gap fraction), and the bare soil the gaps leave. A layer
   ! not present has no cover and no share.
   !---~---
   pure subroutine ground_exposed_shares(water_cover, present, porous_cover, share, share_soil)
      real(wp), intent(in)  :: water_cover                  ! [-] the water layer's cover (water_layer_cover_of)
      logical,  intent(in)  :: present(N_POROUS)            ! each porous layer holds matter
      real(wp), intent(in)  :: porous_cover(N_POROUS)       ! [-] each one's cover where present
      real(wp), intent(out) :: share(N_SURFACE)             ! [-] each surface's, the pack's at WATER_LAYER
      real(wp), intent(out) :: share_soil                   ! [-] the bare soil's
      real(wp)    :: cover(N_SURFACE), top_down(N_SURFACE)
      integer(ik) :: k
      cover(1) = water_cover
      do k = N_POROUS, 1_ik, -1_ik
         cover(2_ik + N_POROUS - k) = merge(porous_cover(k), 0.0_wp, present(k))
      end do
      call exposed_shares(N_SURFACE, cover, top_down, share_soil)
      share(WATER_LAYER) = top_down(1)
      do k = N_POROUS, 1_ik, -1_ik
         share(k) = top_down(2_ik + N_POROUS - k)
      end do
   end subroutine ground_exposed_shares

   !---~---
   !   ground_optics_mix -- the ground's optics as the two-stream's lower boundary sees them, from
   ! its n surfaces' (docs/science/ground_surface_layers.md, "The ground's radiation"). The ground's
   ! layers lie on one another with no space between, so the light a lower surface reflects in a
   ! layer's gap leaves through that same gap: the ground's albedo in a band is its surfaces'
   ! albedos weighted by their exposed shares, with no light passing back and forth between them
   ! (the canopy's layers, which stand apart, take the two-stream's adding instead). Its emissivity
   ! is the same mean, and it emits at the temperature at which that emissivity emits what the
   ! surfaces emit at their own, eq. (10). A surface with no exposed share takes no part, and a
   ! single exposed surface is the ground's optics exactly.
   !---~---
   pure subroutine ground_optics_mix(n, share, albedo_vis, albedo_nir, emiss, temp, mix_vis, mix_nir, mix_emiss, mix_temp)
      integer(ik), intent(in)  :: n
      real(wp),    intent(in)  :: share(n)                              ! [-] each surface's exposed share
      real(wp),    intent(in)  :: albedo_vis(n), albedo_nir(n), emiss(n)   ! [-] each one's own
      real(wp),    intent(in)  :: temp(n)                               ! [K] each one's emission temperature
      real(wp),    intent(out) :: mix_vis, mix_nir, mix_emiss           ! [-]
      real(wp),    intent(out) :: mix_temp                              ! [K]
      real(wp)    :: emit                                               ! [K4] emission over sigma
      integer(ik) :: k
      if (count(share > 0.0_wp) == 1_ik) then
         k = findloc(share > 0.0_wp, .true., dim=1)
         mix_vis   = albedo_vis(k)
         mix_nir   = albedo_nir(k)
         mix_emiss = emiss(k)
         mix_temp  = temp(k)
         return
      end if
      mix_vis   = 0.0_wp
      mix_nir   = 0.0_wp
      mix_emiss = 0.0_wp
      emit      = 0.0_wp
      do k = 1_ik, n
         if (.not. (share(k) > 0.0_wp)) cycle
         mix_vis   = mix_vis   + share(k) * albedo_vis(k)
         mix_nir   = mix_nir   + share(k) * albedo_nir(k)
         mix_emiss = mix_emiss + share(k) * emiss(k)
         emit      = emit      + share(k) * (emiss(k) * temp(k) ** 4)
      end do
      mix_temp = (emit / max(mix_emiss, tiny_num)) ** 0.25_wp
   end subroutine ground_optics_mix

   !---~---
   !   snow_albedos -- the water layer's own shortwave albedos (water_layer_albedo), from its top
   ! layer: the water standing above its ice matrix at standing water's, the matrix at snow's, by
   ! its grains' radius in the sky's light, beam_share of each band a direct beam at the sun's
   ! cosine cosz (snow_albedo), as far as its density lies from solid ice's, else at ice's
   ! (water_layer_optics_shares). A layer not yet there covers nothing and is snow of its grains.
   !---~---
   pure subroutine snow_albedos(snow, params, tables, beam_share, cosz, albedo_vis, albedo_nir)
      type(surface_layer_t),  intent(in)  :: snow
      type(water_material_t), intent(in)  :: params
      type(snow_tables_t),    intent(in)  :: tables
      real(wp),               intent(in)  :: beam_share(2)            ! [-] each band's (BAND_VIS, BAND_NIR)
      real(wp),               intent(in)  :: cosz                     ! [-]
      real(wp),               intent(out) :: albedo_vis, albedo_nir   ! [-]
      real(wp) :: standing, porous_share, albedo_snow(2)
      standing     = 0.0_wp
      porous_share = 1.0_wp
      if (ground_store_present(snow)) then
         call water_layer_optics_shares(snow%depth, water_layer_ice(snow), snow%fliq * snow%water,            &
                                        params%firn_density, params%ice_closeoff_density, standing, porous_share)
      end if
      albedo_snow = snow_albedo(tables, params%grain_shape_ratio, snow%grain, beam_share, cosz)
      albedo_vis = water_layer_albedo(standing, porous_share, albedo_snow(BAND_VIS), params%albedo_vis_ice,      &
                                      params%albedo_vis_liquid)
      albedo_nir = water_layer_albedo(standing, porous_share, albedo_snow(BAND_NIR), params%albedo_nir_ice,      &
                                      params%albedo_nir_liquid)
   end subroutine snow_albedos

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
   !   surface_shortwave -- [W/m2] the shortwave a surface absorbs per unit of its exposed share,
   ! from what reaches the ground in each band, at its own albedo. What reaches the ground is
   ! shared by albedo, not only by area: on half-covered ground the snow's half absorbs far less
   ! than the uncovered half. Weighted by their shares, the surfaces absorb what the two-stream
   ! gives the ground at the mixed albedo (ground_optics_mix).
   !---~---
   elemental real(wp) function surface_shortwave(dn_vis, dn_nir, albedo_vis, albedo_nir) result(sw)
      real(wp), intent(in) :: dn_vis, dn_nir           ! [W/m2] each band reaching the ground
      real(wp), intent(in) :: albedo_vis, albedo_nir   ! [-] the surface's own
      sw = dn_vis * (1.0_wp - albedo_vis) + dn_nir * (1.0_wp - albedo_nir)
   end function surface_shortwave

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
   ! over the step is part of what the balance warms or cools (node_storage). Its own vapour, once
   ! the linearization takes it past the water it holds, is held there and the balance solved again,
   ! so a node that loses all its water to the air ends with none of its energy. The stack's
   ! Gauss-Seidel sweeps solve each node by it.
   !---~---
   pure subroutine surface_node_balance(node, env, flux)
      type(surface_node_t), intent(in)  :: node
      type(surface_env_t),  intent(in)  :: env      ! the canopy air, the conductance to it and the step
      type(node_flux_t),    intent(out) :: flux
      type(node_lin_t) :: lin
      real(wp) :: a, dt, w, cd, e0, r0, drdt, u_freeze, u_melt, e_bal, t_new, fl_new, w_cap
      integer  :: pass
      a  = node%area
      dt = env%dt
      w  = node%water
      call node_storage(node, dt, cd, e0)
      call node_linearization(node, env, lin)
      w_cap = huge(1.0_wp)
      if (a > 0.0_wp .and. .not. node%vapour_held) w_cap = w / (dt * a)   ! the vapour that empties it over dt
      !---~---
      !   Solve e(T) = E^n + dt (r0 + drdt (T - T^n)): a porous node on its freezing curve by its own
      ! root (curve_node_root); the water layer on the plateau first, else on the ice or the liquid
      ! line, in closed form.
      !---~---
      do pass = 1, 2
         r0   = node_exchange(node, lin, node%temp) + link_heat(node, node%temp, node%t_above, node%t_below)
         drdt = -(a * (lin%demit_dt + lin%dh_dt + lin%l_vap * lin%dw_dt) + lin%dl_held * lin%vh             &
                  + node%g_above + node%g_below)                                                                ! < 0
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
         if (.not. past_water(lin%w_n + lin%dw_dt * (t_new - node%temp), w_cap)) exit
         lin%w_n   = w_cap                                      ! held, and solved again
         lin%dw_dt = 0.0_wp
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
   ! singular. A node whose live vapour would take more than it holds has that vapour held at
   ! what empties it, and the stack is solved again. Newton not converged within
   ! STACK_NEWTON_MAX, the nodes are swept top down, each its own balance with its neighbours held
   ! (surface_node_balance), until none moves by STACK_TEMP_TOL: nonlinear Gauss-Seidel, which
   ! converges here because each node's energy rises with its own temperature and falls with its
   ! neighbours'. The fluxes are formed once, at the solution's temperatures, so what one node
   ! gives the next takes. Returns the Newton iterations, whether it fell back (fallback = 1) and, if asked,
   ! whether the sweeps reached their cap with a node still moving (sweeps_capped = 1).
   !---~---
   pure subroutine surface_stack_balance(node, n, env, flux, iterations, fallback, newton_max, sweeps_capped, vapour_held)
      type(surface_node_t), intent(inout) :: node(:)       ! held vapour may be set
      integer(ik),          intent(in)    :: n
      type(surface_env_t),  intent(in)    :: env
      type(node_flux_t),    intent(out)   :: flux(:)
      integer(ik),          intent(out)   :: iterations
      integer(ik),          intent(out)   :: fallback
      integer(ik), optional, intent(in)   :: newton_max    ! Newton's most iterations (STACK_NEWTON_MAX)
      integer(ik), optional, intent(out)  :: sweeps_capped ! 1 if the sweeps reached STACK_SWEEP_MAX unsettled
      integer(ik), optional, intent(out)  :: vapour_held   ! 1 if a node's live vapour was held at the water it holds
      type(node_lin_t)  :: lin(n)
      type(node_flux_t) :: one
      real(wp)    :: e(n), e0(n), cd(n), t(n), fl(n), dtde(n), res(n), cap(n), slope(n)
      real(wp)    :: lower(n), diag(n), upper(n), de(n)
      real(wp)    :: moved
      integer(ik) :: i, it, sweep, it_max
      integer     :: pass
      logical     :: converged, capped, singular
      iterations = 0_ik
      fallback   = 0_ik
      if (present(sweeps_capped)) sweeps_capped = 0_ik
      if (present(vapour_held))   vapour_held   = 0_ik
      if (n == 0_ik) return
      it_max = STACK_NEWTON_MAX
      if (present(newton_max)) it_max = newton_max
      do i = 1_ik, n
         call node_storage(node(i), env%dt, cd(i), e0(i))
      end do
      do pass = 1, 2
         do i = 1_ik, n
            call node_linearization(node(i), env, lin(i))
            slope(i) = -(node(i)%area * (lin(i)%demit_dt + lin(i)%dh_dt + lin(i)%l_vap * lin(i)%dw_dt)         &
                         + lin(i)%dl_held * lin(i)%vh + node(i)%g_above + node(i)%g_below)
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
         converged = .false.
         do it = 1_ik, it_max + 1_ik
            call stack_residual(node, lin, n, env%dt, e0, cd, e, t, fl, dtde, res, cap)
            if (all(abs(res) <= STACK_TEMP_TOL * (cap + env%dt * abs(slope)))) then
               converged = .true.
               exit
            end if
            if (it > it_max) exit
            iterations = iterations + 1_ik
            do i = 1_ik, n
               diag(i)  = 1.0_wp - env%dt * slope(i) * dtde(i)
               lower(i) = 0.0_wp
               upper(i) = 0.0_wp
               if (i > 1_ik) lower(i) = -env%dt * (node(i)%g_above + cp_liq * node(i)%m_above) * dtde(i - 1_ik)
               if (i < n)    upper(i) = -env%dt * (node(i)%g_below + cp_liq * node(i)%m_below) * dtde(i + 1_ik)
            end do
            call thomas_solve(lower, diag, upper, -res, de, n, singular)
            if (singular) exit      ! no Newton step to take: the sweeps below solve it
            e = e + de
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
                  e(i)  = e0(i) + env%dt * (node_exchange(node(i), lin(i), t(i))                                &
                                            + link_heat(node(i), t(i), neighbour_temp(i - 1_ik), neighbour_temp(i + 1_ik)))
               end do
               if (moved <= STACK_TEMP_TOL) exit
            end do
            if (present(sweeps_capped) .and. moved > STACK_TEMP_TOL) sweeps_capped = 1_ik
            call stack_residual(node, lin, n, env%dt, e0, cd, e, t, fl, dtde, res, cap)
         end if
         !--- A live vapour past what its node holds is held at what empties it, and the stack solved again.
         capped = .false.
         do i = 1_ik, n
            if (node(i)%vapour_held .or. .not. (node(i)%area > 0.0_wp)) cycle
            if (past_water(lin(i)%w_n + lin(i)%dw_dt * (t(i) - node(i)%temp), node(i)%water / (env%dt * node(i)%area))) then
               node(i)%vapour_held = .true.
               node(i)%vapour_rate = node(i)%water / env%dt
               capped = .true.
               if (present(vapour_held)) vapour_held = 1_ik
            end if
         end do
         if (.not. capped) exit
      end do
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
      phi = node%area * (node%rad - lin%demit_dt * dtemp - lin%h_n - lin%dh_dt * dtemp                          &
                         - lin%l_vap * (lin%w_n + lin%dw_dt * dtemp))                                           &
            - (lin%l_held + lin%dl_held * dtemp) * lin%vh
   end function node_exchange

   !---~---
   !   Whether a vapour flux is past the water its node holds (cap, the flux that empties it over the
   ! step), by more than round-off: the supply-limited flux ends at the cap to the last digits.
   !---~---
   elemental logical function past_water(flux, cap) result(past)
      real(wp), intent(in) :: flux, cap   ! [kg/m2/s]
      past = flux > cap .and. .not. within_roundoff(flux - cap, cap)
   end function past_water

   !---~---
   !   A node's linearization about its temperature at the step's start (node_lin_t): its
   ! sensible heat through the canopy air's conductance, its vapour live from its own saturation
   ! or held, the vapour's latent heat less the water's own energy (from the datum, so a trace of
   ! water stays exact), and its emission's slope. The water layer holds the water of its vapour
   ! over the step: the balance takes the vapour's latent heat and the water leaves with its own
   ! energy at the node's end state (water_specific_energy), held vapour too. A live vapour is the
   ! saturating flux of the water the node holds over the step (supply_limit), so it goes smoothly to
   ! zero as the node empties; what the tangent of that flux still carries past the water is held at
   ! what empties the node, and counted. A porous layer's held vapour is the water
   ! network's, its water apart from what the layer keeps over the step (node%water): the vapour
   ! takes its whole enthalpy at the layer's temperature from the layer's energy, and the layer's
   ! phase law reads what is left. So the vapour reaches the canopy air with its own enthalpy, and
   ! the layer's balance does not depend on which phase gave it, which on the freezing curve
   ! would jump by the latent heat of fusion at the curve's onset, where a stage's canopy-air
   ! balance, its ground's sources jumping, could have no root.
   !---~---
   pure subroutine node_linearization(node, env, lin)
      type(surface_node_t), intent(in)  :: node
      type(surface_env_t),  intent(in)  :: env
      type(node_lin_t),     intent(out) :: lin
      real(wp) :: ratio, dratio
      lin%dh_dt = sensible_heat_slope(env%ggnet, env%rho_air, env%cp_cas)
      lin%h_n   = lin%dh_dt * (node%temp - env%can_temp)
      if (node%vapour_held) then
         lin%vh = node%vapour_rate
      else
         lin%w_n   = env%ggnet * env%rho_air * (sat_specific_humidity(node%temp, env%press, node%fliq) - env%can_shv)
         lin%dw_dt = env%ggnet * env%rho_air * sat_specific_humidity_temp_deriv(node%temp, env%press, node%fliq)
         !--- The live vapour a node gives passes as the saturating flux of the water it holds (supply_limit).
         if (node%area > 0.0_wp) then
            call supply_limit(lin%w_n, node%water / (env%dt * node%area), ratio, dratio)
            lin%w_n   = ratio * lin%w_n
            lin%dw_dt = dratio * lin%dw_dt
         end if
      end if
      lin%demit_dt = emission_slope(node%emiss, node%temp)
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
      flux%rad       = node%area * (node%rad - lin%demit_dt * dtemp)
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
                               t, fl, de)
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

   !--- [J/kg] Water's specific internal energy at a temperature and liquid fraction (the inverter's datum).
   elemental function water_specific_energy(temp, fliq) result(u)
      real(wp), intent(in) :: temp, fliq   ! [K], [-]
      real(wp) :: u
      u = fliq * internal_energy_liquid(temp) + (1.0_wp - fliq) * cp_ice * temp
   end function water_specific_energy

   !--- The pack: its stage before a step, its cover, and its commit after.

   !---~---
   !   The pack as the fast step works on it: its layers top down, n of them, the slots from the
   ! bottom up to the highest that holds anything (ground_store_present), at least one, which may
   ! hold nothing (the slot a pack starts in); a slot below that holds nothing is a layer the
   ! stage's settling fuses away.
   !---~---
   pure subroutine pack_of(gs, pack, n)
      type(ground_surface_state_t), intent(in)  :: gs
      type(surface_layer_t),        intent(out) :: pack(N_WATER_MAX)
      integer(ik),                  intent(out) :: n
      integer(ik) :: j
      n = 1_ik
      do j = 1_ik, N_WATER_MAX
         if (ground_store_present(surface_layer_of(gs, WATER_LAYER + j - 1_ik))) n = j
      end do
      do j = 1_ik, n
         pack(j) = surface_layer_of(gs, WATER_LAYER + n - j)
      end do
   end subroutine pack_of

   !--- The pack's n layers, top down, back into their slots, the slots above its top emptied.
   pure subroutine put_pack(gs, pack, n)
      type(ground_surface_state_t), intent(inout) :: gs
      type(surface_layer_t),        intent(in)    :: pack(N_WATER_MAX)
      integer(ik),                  intent(in)    :: n
      integer(ik) :: j
      do j = 1_ik, n
         call put_surface_layer(gs, WATER_LAYER + n - j, pack(j))
      end do
      do j = WATER_LAYER + n, N_SURFACE_LAYER_MAX
         call put_surface_layer(gs, j, surface_layer_t(temp=t_3ple, fliq=0.0_wp))
      end do
   end subroutine put_pack


   !---~---
   !   water_layer_stage -- the pack before a step (docs/science/ground_surface_layers.md §2), its
   ! n layers top down. Its layers settle (pack_compact) and their grains grow (pack_grain_growth)
   ! over the step, at their state as it starts. The step's snowfall is a new top layer, its
   ! grains new snow's (new_snow_radius) and its depth at new snow's density (fresh_snow_density),
   ! its energy the snow's as the canopy let it through (rain_h, snow_h: the precipitation's, and
   ! what the crowns' surface water let go); the throughfall's rain and the water the tissues shed
   ! join the top layer with their enthalpy, and its matrix and grains follow the ice it then holds (follow_ice: rain that
   ! freezes in cold snow fills its pores, as refrozen grains). The layers
   ! settle into their layering (pack_settle), and each one's liquid beyond what its ice holds
   ! passes down to the layer below (pack_percolate). From min_depth deep the pack is a layer, its
   ! free water the liquid beyond what its bottom layer's ice holds; thinner it is one film, whose
   ! liquid is all free and which comes to the temperature of the node it lies on by a matched
   ! heat move (film_heat, from that node): the top porous layer (below, with its dry heat
   ! capacity, depth and freezing curve) and the film reach one temperature together
   ! (film_on_porous_layer), since a thin litter holds too little heat to melt a dusting alone;
   ! the top soil layer, whose heat capacity a film is far below, gives it its temperature and
   ! phase (t_below, fliq_below). The free water is set apart with its energy at the bottom
   ! layer's temperature (free, free_temp): it is what the water network moves over the step. The
   ! rest is held. A bottom layer all liquid sets all it holds apart, as does one the water
   ! network left a round-off short of empty. A layer (is_layer), the two together, a pond's
   ! water as a snowpack's, exchange with the canopy air over the pack's cover
   ! (ground_surface_exchange); a film does not.
   !---~---
   pure subroutine water_layer_stage(rainfall, snowfall, rain_h, snow_h, t_air, wind, shed, shed_enth, dt,       &
                                     params, tables, min_depth, t_below, fliq_below, below_depth, pack, n, st, &
                                     below, below_dry_cap, below_curve)
      real(wp),                  intent(in)    :: rainfall, snowfall   ! [kg/m2/s] the throughfall's rain and snow
      real(wp),                  intent(in)    :: rain_h, snow_h       ! [J/kg] their specific enthalpies
      real(wp),                  intent(in)    :: t_air                ! [K] the air temperature new snow forms at
      real(wp),                  intent(in)    :: wind                 ! [m/s] the wind at the canopy-air top
      real(wp),                  intent(in)    :: shed, shed_enth      ! [kg/m2/s], [W/m2] water the tissues shed
      real(wp),                  intent(in)    :: dt                   ! [s]
      type(water_material_t),    intent(in)    :: params
      type(snow_tables_t),       intent(in)    :: tables
      real(wp),                  intent(in)    :: min_depth            ! [m] the depth from which it is a layer
      real(wp),                  intent(in)    :: t_below, fliq_below  ! [K], [-] the node it lies on,
      real(wp),                  intent(in)    :: below_depth          ! [m] the litter or the top soil layer
      type(surface_layer_t),     intent(inout) :: pack(N_WATER_MAX)    ! its layers top down in; what they hold out
      integer(ik),               intent(inout) :: n                    ! how many (at least one)
      type(water_stage_out_t),   intent(out)   :: st
      type(ground_store_t), optional, intent(in) :: below              ! a porous layer it lies on: its water and energy
      real(wp),             optional, intent(in) :: below_dry_cap      ! [J/m2/K] that layer's dry heat capacity
      type(soil_layer_curve_t), optional, intent(in) :: below_curve    ! its freezing curve
      type(surface_layer_t) :: work(N_WATER_MAX + 2_ik)   ! the pack, room for a new layer and a split before its cap
      real(wp)    :: ice, ice_top, fl, t_film, e_film, holding, free, depth, snow_enth, rain_enth
      integer(ik) :: j
      st = water_stage_out_t()
      work(1:n) = pack(1:n)
      call set_water_layer_temp(work(1:n))
      do j = 1_ik, n
         st%ice_start = st%ice_start + water_layer_ice(work(j))
      end do
      call pack_compact(work, n, params, wind, dt)
      call pack_grain_growth(work, n, params, tables, t_below, below_depth, dt)
      st%snowfall    = max(0.0_wp, snowfall) * dt
      snow_enth      = max(0.0_wp, snowfall) * snow_h * dt
      rain_enth      = (max(0.0_wp, rainfall) * rain_h + shed_enth) * dt
      st%inflow_enth = snow_enth + rain_enth
      !--- The snowfall: a new top layer.
      if (st%snowfall > 0.0_wp) then
         work(2:n + 1_ik) = work(1:n)
         n = n + 1_ik
         work(1) = surface_layer_t(water=st%snowfall, energy=snow_enth,                                         &
                                   depth=st%snowfall / fresh_snow_density(t_air, wind, params),               &
                                   grain=new_snow_radius(t_air, params%new_snow_radius_cold,                    &
                                                         params%new_snow_radius_warm, params%new_snow_radius_temp_cold))
         call set_water_layer_temp(work(1))
      end if
      !--- The rain and the shed water: into the top layer.
      ice_top        = water_layer_ice(work(1))
      work(1)%water  = work(1)%water + (max(0.0_wp, rainfall) + shed) * dt
      work(1)%energy = work(1)%energy + rain_enth
      call set_water_layer_temp(work(1))
      call follow_ice(work(1), ice_top, params)
      call pack_settle(work, n, params, min_depth)
      call pack_percolate(work, n, params, min_depth)
      depth = 0.0_wp
      do j = 1_ik, n
         depth = depth + surface_layer_total_depth(work(j)%depth, water_layer_ice(work(j)), work(j)%fliq * work(j)%water)
      end do
      st%is_layer = depth >= min_depth
      holding = params%liquid_holding_frac
      if (.not. st%is_layer) then
         do while (n > 1_ik)
            call pack_fuse_pair(work, n, 1_ik, params)
         end do
         ice = water_layer_ice(work(1))
         if (present(below)) then
            !--- A film on a porous layer: the two at one temperature, the layer on its freezing curve.
            call film_on_porous_layer(below%energy + work(1)%energy, work(1)%water, below%water, below_dry_cap,     &
                                      below_depth, below_curve, t_film, fl, e_film)
         else
            !--- A film on the soil: its temperature, and its phase there; at the triple point, its share of liquid.
            t_film = t_below
            fl = merge(1.0_wp, 0.0_wp, t_below > t_3ple)
            if (t_below == t_3ple) fl = fliq_below
         end if
         if (.not. present(below)) e_film = work(1)%water * water_specific_energy(t_film, fl)
         st%film_heat   = e_film - work(1)%energy
         work(1)%energy = e_film
         call set_water_layer_temp(work(1))
         call follow_ice(work(1), ice, params)
         holding = 0.0_wp
      end if
      associate (bottom => work(n))
         st%free_temp = bottom%temp
         if (bottom%fliq >= 1.0_wp .or. bottom%water <= 0.0_wp) then
            call store_move(bottom, st%free, bottom%water, bottom%energy)
         else
            free = water_layer_free_water(bottom%water, bottom%fliq, holding)
            if (free > 0.0_wp) call store_move(bottom, st%free, free, free * internal_energy_liquid(bottom%temp))
         end if
      end associate
      !--- What each layer holds over the step: read off it once the free water has left.
      call set_water_layer_temp(work(1:n))
      st%ice_held(1:n) = water_layer_ice(work(1:n))
      pack(1:n) = work(1:n)
      pack(n + 1_ik:) = surface_layer_t(temp=t_3ple, fliq=0.0_wp)
   end subroutine water_layer_stage

   !---~---
   !   pack_settle -- the pack's n layers, top down, settle into their layering
   ! (docs/science/ground_surface_layers.md §2): each layer k but the deepest has a target
   ! thickness, the difference between its bottom in layer_bottoms and the one above (the top
   ! layer's its bottom), and the pack holds at most one layer more than layer_bottoms lists. Each
   ! round applies three rules in turn:
   !   1. the top layer thicker than split_ratio times its target splits in place: it keeps its
   !      target, and the rest, alike in all but amount, becomes a layer below it;
   !   2. a pack of more layers than it may hold fuses the adjacent pair whose grains are nearest
   !      in radius (the topmost of equals), among the pairs whose sum is within the upper one's
   !      split point: the deepest pair always is, the deepest layer bounded by none;
   !   3. where neither of those applied, the top layer thinner than its least fuses with its
   !      neighbour of nearer grain radius (the one above of equals): the top layer's least is
   !      min_depth, a lower one's merge_ratio times the target of the layer above.
   ! Snow that falls as a layer of its own thus stays the pack's top, its own grains, until it is
   ! too thin or the pack too full, and a step's snowfall on a storm's joins it, their grains
   ! alike. The rounds end when no rule applies: in a few (no more than 6 in 300 simulated
   ! winters), SETTLE_ROUNDS_MAX bounding a cycle the rules are not known to have.
   !---~---
   pure subroutine pack_settle(pack, n, params, min_depth)
      type(surface_layer_t),  intent(inout) :: pack(:)     ! at least one more than the layers it may hold
      integer(ik),            intent(inout) :: n
      type(water_material_t), intent(in)    :: params
      real(wp),               intent(in)    :: min_depth   ! [m]
      integer(ik), parameter :: SETTLE_ROUNDS_MAX = 4_ik * N_WATER_MAX
      real(wp)    :: thick(size(pack)), best
      integer(ik) :: round, j, k, n_max
      logical     :: changed
      n_max = params%n_layer_bottoms + 1_ik
      do round = 1_ik, SETTLE_ROUNDS_MAX
         changed = .false.
         thick(1:n) = layer_thickness(pack(1:n))
         !--- 1. The top layer over its split point splits in place.
         do j = 1_ik, min(n, params%n_layer_bottoms)
            if (thick(j) > params%split_ratio * target_thickness(params, j)) then
               call pack_split(pack, n, j, target_thickness(params, j) / thick(j))
               changed = .true.
               exit
            end if
         end do
         !--- 2. Too many layers: the pair nearest in grain radius that fits fuses.
         do while (n > n_max)
            thick(1:n) = layer_thickness(pack(1:n))
            k = 0_ik
            best = huge(1.0_wp)
            do j = 1_ik, n - 1_ik
               if (j <= params%n_layer_bottoms) then
                  if (thick(j) + thick(j + 1_ik) > params%split_ratio * target_thickness(params, j)) cycle
               end if
               if (abs(pack(j)%grain - pack(j + 1_ik)%grain) < best) then
                  best = abs(pack(j)%grain - pack(j + 1_ik)%grain)
                  k = j
               end if
            end do
            call pack_fuse_pair(pack, n, k, params)
            changed = .true.
         end do
         !--- 3. Else the top layer thinner than its least fuses with its nearer neighbour.
         if (.not. changed) then
            thick(1:n) = layer_thickness(pack(1:n))
            do j = 1_ik, n
               if (n == 1_ik) exit
               if (.not. (thick(j) < least_thickness(params, j, min_depth))) cycle
               k = j - 1_ik
               if (j == 1_ik) then
                  k = 1_ik
               else if (j < n) then
                  if (abs(pack(j + 1_ik)%grain - pack(j)%grain) < abs(pack(j - 1_ik)%grain - pack(j)%grain)) k = j
               end if
               call pack_fuse_pair(pack, n, k, params)
               changed = .true.
               exit
            end do
         end if
         if (.not. changed) exit
      end do
   end subroutine pack_settle

   !--- [m] A water layer's thickness: its matrix's, or its water's volume where that is more (surface_layer_total_depth).
   elemental real(wp) function layer_thickness(layer) result(thick)
      type(surface_layer_t), intent(in) :: layer
      thick = surface_layer_total_depth(layer%depth, water_layer_ice(layer), layer%fliq * layer%water)
   end function layer_thickness

   !--- [m] Layer j's target thickness from the top (pack_settle): its bottom less the one above.
   pure real(wp) function target_thickness(params, j) result(t)
      type(water_material_t), intent(in) :: params
      integer(ik),            intent(in) :: j   ! at most n_layer_bottoms
      t = params%layer_bottoms(j)
      if (j > 1_ik) t = t - params%layer_bottoms(j - 1_ik)
   end function target_thickness

   !--- [m] The least thickness of layer j from the top (pack_settle): min_depth for the top, else merge_ratio of the target above.
   pure real(wp) function least_thickness(params, j, min_depth) result(t)
      type(water_material_t), intent(in) :: params
      integer(ik),            intent(in) :: j
      real(wp),               intent(in) :: min_depth
      t = min_depth
      if (j > 1_ik) t = params%merge_ratio * target_thickness(params, min(j - 1_ik, params%n_layer_bottoms))
   end function least_thickness

   !---~---
   !   Layer j of the pack's n splits in place: it keeps the share keep of each amount it holds,
   ! its water, energy and matrix depth, and the rest, at its temperature, phase and grains,
   ! becomes a layer just below it.
   !---~---
   pure subroutine pack_split(pack, n, j, keep)
      type(surface_layer_t), intent(inout) :: pack(:)
      integer(ik),           intent(inout) :: n
      integer(ik),           intent(in)    :: j
      real(wp),              intent(in)    :: keep   ! [-] in (0, 1)
      type(surface_layer_t) :: rest
      rest        = pack(j)
      rest%water  = (1.0_wp - keep) * pack(j)%water
      rest%energy = (1.0_wp - keep) * pack(j)%energy
      rest%depth  = (1.0_wp - keep) * pack(j)%depth
      pack(j)%water  = pack(j)%water  - rest%water
      pack(j)%energy = pack(j)%energy - rest%energy
      pack(j)%depth  = pack(j)%depth  - rest%depth
      pack(j + 2_ik:n + 1_ik) = pack(j + 1_ik:n)
      pack(j + 1_ik) = rest
      n = n + 1_ik
   end subroutine pack_split

   !---~---
   !   Layers k and k + 1 of the pack's n fuse into layer k (store_move): their water and energy
   ! together, their matrix depths added and their grains mixed by their ice (grain_radius_mix);
   ! where the mix melts or freezes some of their ice, its matrix and grains follow (follow_ice).
   !---~---
   pure subroutine pack_fuse_pair(pack, n, k, params)
      type(surface_layer_t),  intent(inout) :: pack(:)
      integer(ik),            intent(inout) :: n
      integer(ik),            intent(in)    :: k
      type(water_material_t), intent(in)    :: params
      real(wp) :: ice_upper, ice_lower
      ice_upper = water_layer_ice(pack(k))
      ice_lower = water_layer_ice(pack(k + 1_ik))
      pack(k)%grain = grain_radius_mix(ice_upper, pack(k)%grain, ice_lower, pack(k + 1_ik)%grain)
      call store_move(pack(k + 1_ik), pack(k), pack(k + 1_ik)%water, pack(k + 1_ik)%energy)
      pack(k)%depth = pack(k)%depth + pack(k + 1_ik)%depth
      pack(k + 1_ik:n - 1_ik) = pack(k + 2_ik:n)
      pack(n) = surface_layer_t(temp=t_3ple, fliq=0.0_wp)
      n = n - 1_ik
      call set_water_layer_temp(pack(k))
      call follow_ice(pack(k), ice_upper + ice_lower, params)
   end subroutine pack_fuse_pair

   !---~---
   !   A water layer whose ice went from ice_old [kg/m2] to the ice it now holds: its matrix
   ! follows it (matrix_depth_update), and the ice that formed in it has refrozen grains
   ! (refrozen_grain_radius), as wherever a water layer's water freezes.
   !---~---
   elemental subroutine follow_ice(layer, ice_old, params)
      type(surface_layer_t),  intent(inout) :: layer
      real(wp),               intent(in)    :: ice_old   ! [kg/m2]
      type(water_material_t), intent(in)    :: params
      real(wp) :: ice
      ice = water_layer_ice(layer)
      layer%grain = refrozen_grain_radius(layer%grain, ice_old, ice, params%refrozen_radius)
      layer%depth = matrix_depth_update(layer%depth, ice_old, ice)
   end subroutine follow_ice

   !---~---
   !   Each of the pack's layers, top down, passes the liquid beyond what its ice holds
   ! (liquid_holding_frac) to the layer below, at its own temperature (store_move): in a colder
   ! layer it freezes, warming it, and that layer's matrix takes the ice it gains, as refrozen
   ! grains (follow_ice). A layer its liquid leaves thinner than its least (pack_settle; a top
   ! of rain or melt, all or nearly all liquid) is no longer a layer: what is left of it joins the
   ! layer its liquid went to (pack_fuse_pair). The bottom layer's liquid beyond what its ice
   ! holds is the free water (water_layer_stage).
   !---~---
   pure subroutine pack_percolate(pack, n, params, min_depth)
      type(surface_layer_t),  intent(inout) :: pack(:)
      integer(ik),            intent(inout) :: n
      type(water_material_t), intent(in)    :: params
      real(wp),               intent(in)    :: min_depth   ! [m]
      real(wp)    :: free, ice_below
      integer(ik) :: j
      j = 1_ik
      do while (j < n)
         free = water_layer_free_water(pack(j)%water, pack(j)%fliq, params%liquid_holding_frac)
         if (free > 0.0_wp) then
            ice_below = water_layer_ice(pack(j + 1_ik))
            call store_move(pack(j), pack(j + 1_ik), free, free * internal_energy_liquid(pack(j)%temp))
            call set_water_layer_temp(pack(j))
            call set_water_layer_temp(pack(j + 1_ik))
            call follow_ice(pack(j + 1_ik), ice_below, params)
            if (layer_thickness(pack(j)) < least_thickness(params, j, min_depth)) then
               call pack_fuse_pair(pack, n, j, params)   ! layer j is now the one below, which passes its own on
               cycle
            end if
         end if
         j = j + 1_ik
      end do
   end subroutine pack_percolate

   !---~---
   !   The water layer as it lies exposed at the stage: what it holds over the step and its free
   ! water together, at their energy, its temperature and liquid fraction read off it, over its
   ! ice matrix: the store whose cover, optics and conductance the ground's radiation and its
   ! stack read.
   !---~---
   pure function water_layer_exposed(held, free) result(layer)
      type(surface_layer_t),     intent(in) :: held
      type(ground_store_t),      intent(in) :: free
      type(surface_layer_t) :: layer
      layer        = held
      layer%water  = held%water + free%water
      layer%energy = held%energy + free%energy
      call set_water_layer_temp(layer)
   end function water_layer_exposed

   !---~---
   !   [-] The pack's cover over a step: Niu & Yang (2007)'s, over the depth and the bulk density
   ! of what its n layers, top down, and its free water hold over the step (water_layer_cover),
   ! each layer as it lies exposed (water_layer_exposed); none for a film, which does not exchange.
   !---~---
   pure real(wp) function water_layer_cover_of(pack, n, free, is_layer, params, ground_rough) result(cover)
      type(surface_layer_t),     intent(in) :: pack(N_WATER_MAX)
      integer(ik),               intent(in) :: n
      type(ground_store_t),      intent(in) :: free
      logical,                   intent(in) :: is_layer
      type(water_material_t),    intent(in) :: params
      real(wp),                  intent(in) :: ground_rough   ! [m] the ground's roughness ([aerodynamics].soil_rough)
      type(surface_layer_t) :: layer
      real(wp)    :: depth, water
      integer(ik) :: j
      cover = 0.0_wp
      depth = 0.0_wp
      water = 0.0_wp
      do j = 1_ik, n
         layer = pack(j)
         if (j == n) layer = water_layer_exposed(pack(j), free)
         depth = depth + surface_layer_total_depth(layer%depth, water_layer_ice(layer), layer%fliq * layer%water)
         water = water + layer%water
      end do
      if (.not. (is_layer .and. depth > 0.0_wp)) return
      cover = water_layer_cover(depth, water_layer_bulk_density(water, depth), params%cover_scale_factor,          &
                                params%cover_density_exponent, params%cover_density_ref, ground_rough)
   end function water_layer_cover_of

   !--- [kg/m2] What the pack's layers hold over the step, its free water apart.
   pure real(wp) function pack_water_of(env) result(w)
      type(surface_env_t), intent(in) :: env
      integer(ik) :: j
      w = 0.0_wp
      do j = 1_ik, env%n_snow
         w = w + env%pack(j)%water
      end do
   end function pack_water_of

   !---~---
   !   water_layer_commit -- the water layer after a step: what it held over the step and its free
   ! water back take its exchange with the canopy air (the energy in, the vapour out, and the heat
   ! the free water's flows carried, all in energy_in) and lose the water the network's flows took
   ! from the free water, with the heat energy_in already holds; then the condensate joins with
   ! the enthalpy the canopy air gave up for it, its matrix and grains follow its ice (follow_ice
   ! from ice_held, the ice it held over the step: ice that melted or sublimated takes its share of
   ! the matrix, ice that formed fills its pores as refrozen grains), and its temperature and
   ! liquid fraction are read off its energy.
   !---~---
   pure subroutine water_layer_commit(layer, energy_in, vapour_out, free, free_end, condensate, ice_held, params)
      type(surface_layer_t),     intent(inout) :: layer
      real(wp),                  intent(in)    :: energy_in, vapour_out   ! [J/m2] in, [kg/m2] out
      type(ground_store_t),      intent(in)    :: free                    ! the free water set apart at the stage
      real(wp),                  intent(in)    :: free_end                ! [kg/m2] the free water at the step's end
      type(ground_store_t),      intent(in)    :: condensate              ! dew and fog, and their enthalpy
      real(wp),                  intent(in)    :: ice_held                ! [kg/m2]
      type(water_material_t),    intent(in)    :: params
      type(ground_store_t) :: giver
      giver = free
      call store_move(giver, layer, giver%water, giver%energy)
      !---~---
      !   The vapour and the water the network took from the free water leave the layer together. The
      ! network can leave an empty pond a round-off past empty, which is no water.
      !---~---
      call commit_surface_layer_exchange(layer, energy_in,                                                   &
                                         vapour_out + (free%water - max(free_end, 0.0_wp)))   ! clamp-ok: round-off
      giver = condensate
      call store_move(giver, layer, giver%water, giver%energy)
      call set_water_layer_temp(layer)
      call follow_ice(layer, ice_held, params)
   end subroutine water_layer_commit

   !---~---
   !   A surface layer takes its exchange over a fast step, as a tissue takes its energy
   ! (commit_tissue_energy): the energy it gained [J/m2], the heat of the water that passed
   ! through it included, and the vapour it gave the canopy air [kg/m2] (deposition, negative,
   ! adds to it). A layer that gave more vapour than it held beyond round-off stops the run;
   ! within round-off it is left with none.
   !---~---
   pure subroutine commit_surface_layer_exchange(layer, energy_in, vapour_out)
      type(surface_layer_t), intent(inout) :: layer
      real(wp),              intent(in)    :: energy_in, vapour_out
      if (.not. (layer%water - vapour_out >= 0.0_wp                                                            &
                 .or. within_roundoff(layer%water - vapour_out, layer%water + abs(vapour_out))))                &
         error stop 'commit_surface_layer_exchange: a layer gave the canopy air more vapour than it held'
      layer%energy = layer%energy + energy_in
      layer%water  = max(0.0_wp, layer%water - vapour_out)   ! clamp-ok: round-off (asserted)
   end subroutine commit_surface_layer_exchange

end module ed_surface
