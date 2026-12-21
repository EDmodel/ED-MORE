! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_plant_energy -- a cohort's leaf and wood energy
! (docs/science/vegetation_energy_dynamics.md): one tissue's balance relaxed exactly over
! the step (tissue_energy_balance), with its linearization coefficients and latent
! pathways; each dry tissue's step response as a line in the canopy-air temperature
! (set_tissue_lines); every cohort's wood and leaf at one canopy-air state (canopy_tissue_energy);
! and each tissue's end-of-step energy and temperature (commit_tissue_energy). The wetted
! fraction its surface-water pathway takes is the canopy surface water's (ed_canopy_water).
!---~---
module ed_plant_energy
   use ed_kinds,              only : wp, ik
   use ed_numerics_diagnostics, only : solver_counts_t, tally, SC_TISSUE_SWEEP, SC_TISSUE_COHORT, SC_TISSUE_LINE, &
                                       SC_TISSUE_WET, SC_TISSUE_PLATEAU, SC_TISSUE_DEW, SC_TISSUE_UNHELD,           &
                                       SC_FILM_PASS, SC_DEW_PASS
   use ed_constants,          only : tiny_num, latent_heat_vap_3ple, cp_liq, cp_vap, t_3ple, lnexp_max
   use ed_therm_lib,          only : enthalpy_vapor, tissue_surface_state, internal_energy_ice
   use ed_canopy_water,       only : canopy_water_out_t
   use ed_numerics,           only : supply_limit
   implicit none
   private

   public :: plant_energy_env_t, latent_pathway_t, dew_pathway_t, tissue_line_t, reset_plant_energy_env
   public :: tissue_energy_balance, set_tissue_lines, canopy_tissue_energy, commit_tissue_energy
   public :: sensible_heat_coeff, leaf_transp_coeff, leaf_surface_evap_coeff
   public :: tissue_hcap_per_dt
   public :: EFFAREA_HEAT, EFFAREA_EVAP

   !---~---
   !   The leaves' sidedness (docs/science/vegetation_energy_dynamics.md eq. (1)): a flat leaf
   ! exchanges heat from both sides, and its surface water evaporates from one (ED2's effarea_heat of 2
   ! and effarea_evap of 1, in rk4_coms: "only one side of the leaf is usually covered by water"). The sides that
   ! carry stomata are the PFT's trait (`[pft].leaf_stomata_sides`): the gases cross that many boundary
   ! layers in parallel (leaf_transp_coeff, and the leaf solve's boundary-layer conductance).
   !---~---
   real(wp), parameter :: EFFAREA_HEAT   = 2.0_wp   ! [-] sensible heat
   real(wp), parameter :: EFFAREA_EVAP   = 1.0_wp   ! [-] surface-water evaporation

   !---~---
   !   A tissue's step response where it is a line in the canopy-air temperature T
   ! (set_tissue_lines): its end-of-step temperature, end_ref + end_slope (T - t_ref), and its mean
   ! offset from the canopy air over the step, mean_ref + mean_slope (T - t_ref), t_ref being the
   ! temperature the lines are taken about (plant_energy_env_t). on says the tissue is on its line
   ! over the step.
   !---~---
   type :: tissue_line_t
      logical  :: on = .false.
      real(wp) :: end_ref  = 0.0_wp, end_slope  = 0.0_wp   ! [K], [-]
      real(wp) :: mean_ref = 0.0_wp, mean_slope = 0.0_wp   ! [K], [-]
   end type tissue_line_t

   !---~---
   !   Each cohort's leaf and wood energy-balance inputs, held fixed over the step, all per m2
   ! of ground: the coefficients, the radiation, the heat capacities and the start-of-step
   ! temperatures. A tissue relaxes exactly from t_leaf0 or t_wood0 at its heat capacity over
   ! the step, hcap_per_dt = cap/dt (docs/science/vegetation_energy_dynamics.md, "One
   ! formulation: the tissue relaxes exactly").
   !---~---
   type :: plant_energy_env_t
      real(wp), allocatable :: h_coeff_leaf(:)   ! [W/m2/K]  leaf sensible-heat coefficient (sensible_heat_coeff)
      real(wp), allocatable :: g_transp_leaf(:)      ! [m/s]     leaf transpiration conductance (leaf_transp_coeff)
      !--- The two conductances in series behind g_transp_leaf, each with the leaf area index: the boundary layers of the
      ! stomatal sides and the stomata. A column that does not allocate them has no dew on its dry leaf (dew_pathway_t).
      real(wp), allocatable :: g_bl_leaf(:), g_st_leaf(:)   ! [m/s]
      real(wp), allocatable :: abs_sw(:)      ! [W/m2]    the leaves' absorbed shortwave
      real(wp), allocatable :: abs_lw(:)      ! [W/m2]    the leaves' net longwave, the two-stream's for the step
      real(wp), allocatable :: h_coeff_w(:)   ! [W/m2/K]  wood sensible-heat coefficient (pi*wai*wood_gbh*rho*cp)
      real(wp), allocatable :: abs_sw_wood(:), abs_lw_wood(:) ! [W/m2] the wood's absorbed SW and net LW
      real(wp), allocatable :: leaf_hcap_per_dt(:), wood_hcap_per_dt(:)   ! [W/m2/K] cap/dt (tissue_hcap_per_dt)
      real(wp), allocatable :: t_leaf0(:), t_wood0(:) ! [K]      start-of-step tissue temperatures
      !---~---
      !   Each tissue's surface water at the step's start (vegetation_energy_dynamics.md, "Surface
      ! water of either phase"): its liquid share, the internal energy a kilogram of it holds there
      ! (surface_water_energy), which its capture, its evaporation and its change of mass are valued
      ! at, and the heat per second of the step that melts all the ice it holds over the step and
      ! that freezes all its liquid, the room its plateau gives the balance.
      !---~---
      real(wp), allocatable :: leaf_surf_fliq0(:), wood_surf_fliq0(:)      ! [-]
      real(wp), allocatable :: leaf_surf_u0(:), wood_surf_u0(:)            ! [J/kg]
      real(wp), allocatable :: leaf_melt_room(:), leaf_freeze_room(:)     ! [W/m2]
      real(wp), allocatable :: wood_melt_room(:), wood_freeze_room(:)     ! [W/m2]
      !---~---
      !   Heat the moving plant water brings each tissue, and the enthalpy each tissue's own
      ! water gains as its mass changes, both at start-of-step temperatures
      ! (docs/science/soil_plant_water.md eqs. (4)-(5)).
      !---~---
      real(wp), allocatable :: qwflux_wl(:)   ! [W/m2 ground] into the leaf, from sapflow (wood->leaf), q_wl
      real(wp), allocatable :: q_wood_net(:)  ! [W/m2 ground] into the wood, from root uptake less sapflow, q_w
      real(wp), allocatable :: leaf_water_enth(:)  ! [W/m2 ground] the leaf's water, eq. (5)
      real(wp), allocatable :: wood_water_enth(:)  ! [W/m2 ground] the wood's water, eq. (5)
      !---~---
      !   Each cohort's transpiration as the water network allows it
      ! (docs/science/soil_plant_water.md §4). With transp_held the leaf's dry share carries
      ! it as a fixed latent term, so the canopy air gains exactly the water the leaves lose;
      ! without it, transpiration follows the stomatal conductance and the canopy air's
      ! humidity.
      !---~---
      logical :: transp_held = .false.                ! hold transpiration at transp_net
      real(wp), allocatable :: transp_net(:)          ! [kg/m2 ground/s]
      !---~---
      !   The heat-capacity inputs behind leaf_hcap_per_dt and wood_hcap_per_dt = (dry hcap +
      ! water mass*cp_liq)/dt (docs/science/vegetation_energy_dynamics.md eq. (8)). The water
      ! is the tissue's own: the surface water it holds joins at the commit.
      !---~---
      real(wp), allocatable :: wood_dry_hcap(:)   ! [J/m2/K]  dry wood heat capacity
      real(wp), allocatable :: wood_wmass(:)      ! [kg/m2]   the wood store's water (sapwood, fine roots)
      real(wp), allocatable :: leaf_dry_hcap(:)   ! [J/m2/K]  dry leaf heat capacity
      real(wp), allocatable :: leaf_wmass(:)      ! [kg/m2]   internal (symplast) leaf water
      !---~---
      !   The share of each cohort's crown a snow pack buries (1 - its exposed share): its balance
      ! runs on the rest of its heat capacity, and the buried share's heat is the water layer's
      ! node's (docs/science/vegetation_energy_dynamics.md, "Buried tissue").
      !---~---
      real(wp), allocatable :: buried(:)          ! [-]
      !---~---
      !   The air's humidity at each leaf's evaporating sites, a share of saturation: Kelvin's,
      ! exp(g psi_leaf / (R_v T_leaf)) (kelvin_humidity), so a drying leaf stops drying at the air's
      ! humidity (docs/science/leaf_gas_exchange.md §3.4). Water on the leaf's surface is free water and
      ! evaporates at saturation.
      !---~---
      real(wp), allocatable :: leaf_humidity(:)   ! [-]
      !---~---
      !   Each cohort's leaf and wood step response as a line in the canopy-air temperature, about
      ! t_ref, where it is one (set_tissue_lines, once the step's transpiration is held; sized by
      ! reset_plant_energy_env); lines_set says they are set for this step.
      !---~---
      logical  :: lines_set = .false.
      real(wp) :: t_ref = 0.0_wp                  ! [K]
      type(tissue_line_t), allocatable :: leaf_line(:), wood_line(:)
   end type plant_energy_env_t

   !---~---
   !   One latent pathway of a tissue's balance (docs/science/vegetation_energy_dynamics.md eq.
   ! (2)): the latent flux ref + slope*(T - T_cas), linearized about the canopy-air
   ! temperature, and h_vap, the energy per kg evaporated it was built with, which turns it
   ! back into mass. The default is no pathway. A pathway held to a supply (limit_film_pathway)
   ! keeps the line it was held from (free_ref, free_slope) and the supply: slope and ref are then
   ! the held flux's tangent at the canopy-air temperature, which the tissue's relaxation uses, and
   ! the flux the tissue pays over the step is the held function of the line's value at the step's
   ! mean temperature (tissue_energy_balance).
   !---~---
   !--- A held pathway's tangent is retaken at the step's mean temperature at most this often, until it is on the curve to this [K].
   integer(ik), parameter :: HELD_PASSES = 8_ik
   real(wp),    parameter :: HELD_TOL    = 1.0e-10_wp
   !--- A leaf's dry share, where its surface may be saturated, retakes its tangent at the mean temperature at most this often.
   integer(ik), parameter :: DEW_PASSES = 8_ik
   !--- The edge of the dew branch is rounded over this share of the flux the leaf's boundary layers carry for a humidity
   ! step of a whole saturation humidity. A numerical choice with no source (docs/science/leaf_gas_exchange.md,
   ! "Dew on the dry leaf").
   real(wp),    parameter :: DEW_EDGE_WIDTH = 1.0e-2_wp

   !---~---
   !   The dry share of a leaf where its surface is saturated (docs/science/leaf_gas_exchange.md, "Dew on the
   ! dry leaf"). The stomata and the boundary layer in series cannot hold the surface's vapour above its
   ! saturation at the leaf's temperature: where they would, the surface sits at saturation, the boundary layer
   ! carries air_ref + air_slope * dT out (negative: dew, the vapour the air gives up), the stomata carry
   ! stom_ref + stom_slope * dT from the surface to the leaf's evaporating sites, and the rest of the dew stays
   ! on the surface as water. Both are mass fluxes [kg/m2 ground/s] of the dry share and dT is the tissue's
   ! offset from the canopy-air temperature; h_surf is the energy a kilogram of the surface's dew pays, the
   ! vapour's less the energy the surface water holds. The edge where the series' flux reaches the boundary layer's
   ! is rounded over the flux width (dew_curve), so the leaf's balance, and the canopy air's Newton solve that
   ! differentiates it, meet no corner. The default is no dew pathway.
   !---~---
   type :: dew_pathway_t
      logical  :: on        = .false.
      real(wp) :: air_ref   = 0.0_wp    ! [kg/m2/s]   the boundary layer's flux at saturation, at the canopy-air temperature
      real(wp) :: air_slope = 0.0_wp    ! [kg/m2/s/K] and its slope
      real(wp) :: stom_ref  = 0.0_wp    ! [kg/m2/s]   the stomata's flux from the saturated surface (leaf-ward < 0)
      real(wp) :: stom_slope = 0.0_wp   ! [kg/m2/s/K]
      real(wp) :: h_surf    = 0.0_wp    ! [J/kg]
      real(wp) :: width     = 0.0_wp    ! [kg/m2/s]   the flux over which the edge is rounded
   end type dew_pathway_t

   type :: latent_pathway_t
      real(wp) :: slope = 0.0_wp            ! [W/m2/K] the flux's change per kelvin of tissue warming
      real(wp) :: ref   = 0.0_wp            ! [W/m2]   at the canopy-air temperature
      real(wp) :: h_vap = latent_heat_vap_3ple   ! [J/kg]   energy per kg evaporated
      logical  :: held  = .false.           ! the flux is held to a supply
      real(wp) :: supply     = 0.0_wp       ! [kg/m2 ground/s] the supply it is held to
      real(wp) :: free_ref   = 0.0_wp       ! [W/m2]   the unheld line at the canopy-air temperature
      real(wp) :: free_slope = 0.0_wp       ! [W/m2/K] and its slope
   end type latent_pathway_t

contains

   !---~---
   !   The record for n cohorts as a step starts: each array kept when it already holds n, for the
   ! step's coefficients to fill, and the transpiration not held until the water network holds it.
   !---~---
   pure subroutine reset_plant_energy_env(env, n)
      type(plant_energy_env_t), intent(inout) :: env
      integer(ik),              intent(in)    :: n
      call ensure_length(env%h_coeff_leaf)
      call ensure_length(env%g_transp_leaf)
      call ensure_length(env%g_bl_leaf)
      call ensure_length(env%g_st_leaf)
      call ensure_length(env%abs_sw)
      call ensure_length(env%abs_lw)
      call ensure_length(env%h_coeff_w)
      call ensure_length(env%abs_sw_wood)
      call ensure_length(env%abs_lw_wood)
      call ensure_length(env%leaf_hcap_per_dt)
      call ensure_length(env%wood_hcap_per_dt)
      call ensure_length(env%t_leaf0)
      call ensure_length(env%t_wood0)
      call ensure_length(env%leaf_surf_fliq0)
      call ensure_length(env%wood_surf_fliq0)
      call ensure_length(env%leaf_surf_u0)
      call ensure_length(env%wood_surf_u0)
      call ensure_length(env%leaf_melt_room)
      call ensure_length(env%leaf_freeze_room)
      call ensure_length(env%wood_melt_room)
      call ensure_length(env%wood_freeze_room)
      call ensure_length(env%qwflux_wl)
      call ensure_length(env%q_wood_net)
      call ensure_length(env%leaf_water_enth)
      call ensure_length(env%wood_water_enth)
      call ensure_length(env%transp_net)
      call ensure_length(env%wood_dry_hcap)
      call ensure_length(env%wood_wmass)
      call ensure_length(env%leaf_dry_hcap)
      call ensure_length(env%leaf_wmass)
      call ensure_length(env%buried)
      call ensure_length(env%leaf_humidity)
      call ensure_lines(env%leaf_line)
      call ensure_lines(env%wood_line)
      env%transp_held = .false.
      env%lines_set   = .false.
   contains
      pure subroutine ensure_length(a)
         real(wp), allocatable, intent(inout) :: a(:)
         if (allocated(a)) then
            if (size(a, kind=ik) == n) return
            deallocate(a)
         end if
         allocate(a(n))
      end subroutine ensure_length
      pure subroutine ensure_lines(a)
         type(tissue_line_t), allocatable, intent(inout) :: a(:)
         if (allocated(a)) then
            if (size(a, kind=ik) == n) return
            deallocate(a)
         end if
         allocate(a(n))
      end subroutine ensure_lines
   end subroutine reset_plant_energy_env

   !---~---
   !   Leaf or wood energy balance (docs/science/vegetation_energy_dynamics.md eqs.
   ! (1)-(7)): fluxes linearized about the canopy-air temperature, the tissue relaxed
   ! exactly over the step from t_store0 at heat capacity store_hcap_per_dt = cap/dt; with
   ! no heat capacity it takes the steady balance at once. The latent flux takes two
   ! pathways: the dry share 1 - f_wet through the stomata (dry; none for wood), and the
   ! wetted share f_wet evaporating the surface water (wet). A tissue with no area takes t_parent:
   ! its wood's temperature for a leaf, the canopy air's for wood.
   !---~---
   elemental pure subroutine tissue_energy_balance(abs_sw, abs_lw, q_extra, h_coeff, dry, wet, f_wet,          &
                                                   t_cas, t_parent, store_hcap_per_dt, t_store0, melt_room,  &
                                                   freeze_room, dt_temp, t_store, transp, surface_evap, dh,  &
                                                   latent, dew, film_cut, n_dew_retake, n_film_retake, plateau,  &
                                                   dew_edge)
      real(wp), intent(in)  :: abs_sw     ! [W/m2]   absorbed shortwave
      real(wp), intent(in)  :: abs_lw     ! [W/m2]   net longwave, the two-stream's at the start-of-step temperatures
      !---~---
      !   The sapflow's advected enthalpy, Q_adv of eq. (1): it shifts the balance like abs_sw
      ! but is no radiation, being an internal soil-to-plant transfer (eq. (6)).
      !---~---
      real(wp), intent(in)  :: q_extra    ! [W/m2]
      real(wp), intent(in)  :: h_coeff    ! [W/m2/K] sensible-heat coefficient (sensible_heat_coeff)
      type(latent_pathway_t), intent(in) :: dry   ! the stomatal pathway (transpiration)
      type(latent_pathway_t), intent(in) :: wet   ! the surface water's pathway, through the boundary layer only
      real(wp), intent(in)  :: f_wet      ! [-]      wetted fraction
      real(wp), intent(in)  :: t_cas      ! [K]      canopy-air temperature, the linearization base
      real(wp), intent(in)  :: t_parent   ! [K]      the temperature a tissue with no area takes
      real(wp), intent(in)  :: store_hcap_per_dt   ! [W/m2/K] heat capacity over the step, cap/dt
      real(wp), intent(in)  :: t_store0   ! [K]      start-of-step temperature
      !---~---
      !   The heat that melts all the surface water's ice, and that freezes all its liquid, per
      ! second of the step [W/m2], as store_hcap_per_dt is cap/dt: how long the tissue can sit on
      ! its surface water's plateau.
      !---~---
      real(wp), intent(in)  :: melt_room, freeze_room
      real(wp), intent(out) :: dt_temp    ! [K]      end-of-step offset from the canopy-air temperature
      real(wp), intent(out) :: t_store    ! [K]      end-of-step tissue temperature, t_cas + dt_temp
      real(wp), intent(out) :: transp     ! [kg/m2/s] transpiration over the step (0 for wood)
      real(wp), intent(out) :: surface_evap  ! [kg/m2/s] surface-water evaporation over the step (dew if negative)
      real(wp), intent(out) :: dh         ! [W/m2]   sensible heat into the canopy air over the step
      real(wp), intent(out) :: latent     ! [W/m2]   the heat its store gains beyond its temperature: what melted its surface water
                                          !          (froze it if < 0), and what a held latent flux left in it
      type(dew_pathway_t), intent(in), optional :: dew   ! the dry share's pathway where its surface is saturated
      !---~---
      !   What the balance did, for the numerics report (ed_numerics_diagnostics): the surface
      ! water's evaporation its supply cut [kg/m2/s], the relaxations retaken on the dew
      ! curve and the held pathway, whether the tissue reached its surface water's plateau, and
      ! whether the leaf's dry share went past its dew edge.
      !---~---
      real(wp),    intent(out), optional :: film_cut
      integer(ik), intent(out), optional :: n_dew_retake, n_film_retake
      logical,     intent(out), optional :: plateau, dew_edge
      real(wp) :: les_dry, ler_dry, les_wet, ler_wet, denom
      real(wp) :: numer, dt_avg, demand, ratio, dratio
      real(wp) :: les_free, ler_free, curve, dcurve, m_stom, m_surf
      logical  :: on_plateau, dew_on, dew_taken
      integer(ik) :: pass, dew_retakes, film_retakes
      les_wet = f_wet * wet%slope
      ler_wet = f_wet * wet%ref
      les_dry = (1.0_wp - f_wet) * dry%slope
      ler_dry = (1.0_wp - f_wet) * dry%ref
      les_free = les_dry
      ler_free = ler_dry
      dew_on = .false.
      if (present(dew)) dew_on = dew%on .and. f_wet < 1.0_wp
      dew_taken = .false.
      dew_retakes  = 0_ik
      film_retakes = 0_ik
      if (present(film_cut)) film_cut = 0.0_wp
      if (present(dew_edge)) dew_edge = .false.

      !---~---
      !   Coupling conductance (denom, without the tissue's own inertia) and forcing (numer) of
      ! eq. (1). Both scale with the tissue's area, so splitting a cohort changes no
      ! temperature.
      !---~---
      denom   = h_coeff + les_dry + les_wet
      numer   = abs_sw + abs_lw + q_extra - (ler_dry + ler_wet)
      call relax_tissue(numer, denom, store_hcap_per_dt, t_store0, t_cas, t_parent, melt_room, freeze_room,  &
                        dt_temp, dt_avg, latent, on_plateau)
      !---~---
      !   The dry share where its surface may be saturated is a curve, not a line (dew_curve): the
      ! stomatal line until the surface reaches saturation, then the boundary layer's dew with the
      ! stomata's share. Its tangent at the canopy-air temperature is retaken at the step's mean
      ! temperature until the two agree, as a held pathway's is below, so a balance on the stomatal
      ! line's side of the edge is the stomatal line's, as it was, and the rest is the curve's.
      !---~---
      if (dew_on) then
         do pass = 0_ik, DEW_PASSES
            call dew_curve(dew, dry, f_wet, dt_avg, curve, dcurve, m_stom, m_surf)
            if (abs(curve - (ler_dry + les_dry * dt_avg)) <= HELD_TOL * (1.0_wp + abs(dt_avg)) * max(denom, tiny_num)   &
                .or. pass == DEW_PASSES) exit
            les_dry = dcurve
            ler_dry = curve - dcurve * dt_avg
            dew_taken = .true.
            denom   = h_coeff + les_dry + les_wet
            numer   = abs_sw + abs_lw + q_extra - (ler_dry + ler_wet)
            call relax_tissue(numer, denom, store_hcap_per_dt, t_store0, t_cas, t_parent, melt_room, freeze_room,  &
                              dt_temp, dt_avg, latent, on_plateau)
            dew_retakes = dew_retakes + 1_ik
         end do
      end if
      !---~---
      !   A pathway held to a supply (limit_film_pathway) is a curve, not a line: its latent heat is
      ! the held function of the unheld line's value at the step's mean temperature. The relaxation
      ! above ran on the curve's tangent at the canopy-air temperature, which leaves the supply by
      ! the curve's curvature once the demand outgrows it. The curve at the mean temperature the
      ! relaxation found is compared with the tangent there: where the two agree to HELD_TOL
      ! (their difference, over the balance's coupling, in kelvin) the tangent is on the curve, as it
      ! is for a dry surface, one with no water to give, and one whose demand is small or below zero
      ! (dew). Where they do not, the balance takes the tangent where the curve is at that mean
      ! temperature and relaxes again, until they agree: Newton's iteration on the balance, which
      ! converges in a few passes, each a relaxation. The flux is then the curve's at the mean
      ! temperature, below the supply whatever the tissue's warming; what the last tangent still
      ! differs from it by stays in the tissue as stored heat (latent), so the tissue, the canopy
      ! air and the water close exactly.
      !---~---
      surface_evap = (ler_wet + les_wet * dt_avg) / wet%h_vap
      if (wet%held .and. f_wet > 0.0_wp) then
         do pass = 0_ik, HELD_PASSES
            demand = f_wet * (wet%free_ref + wet%free_slope * dt_avg) / wet%h_vap
            call supply_limit(demand, wet%supply, ratio, dratio)
            surface_evap = ratio * demand
            if (abs(surface_evap - (ler_wet + les_wet * dt_avg) / wet%h_vap) * wet%h_vap                        &
                <= HELD_TOL * (1.0_wp + abs(dt_avg)) * max(denom, tiny_num) .or. pass == HELD_PASSES) exit
            les_wet = f_wet * dratio * wet%free_slope
            ler_wet = surface_evap * wet%h_vap - les_wet * dt_avg
            denom   = h_coeff + les_dry + les_wet
            numer   = abs_sw + abs_lw + q_extra - (ler_dry + ler_wet)
            call relax_tissue(numer, denom, store_hcap_per_dt, t_store0, t_cas, t_parent, melt_room, freeze_room, &
                              dt_temp, dt_avg, latent, on_plateau)
            film_retakes = film_retakes + 1_ik
         end do
         if (present(plateau)) plateau = latent /= 0.0_wp
         latent = latent + (ler_wet + les_wet * dt_avg) - surface_evap * wet%h_vap
         if (present(film_cut)) film_cut = demand - surface_evap
      else
         if (present(plateau)) plateau = latent /= 0.0_wp
      end if
      if (present(n_dew_retake))  n_dew_retake  = dew_retakes
      if (present(n_film_retake)) n_film_retake = film_retakes
      t_store   = t_cas + dt_temp
      if (on_plateau) t_store = t_3ple     ! the step ends on the plateau, exactly
      transp    = (ler_free + les_free * dt_avg) / dry%h_vap
      if (dew_on) then
         !---~---
         !   The curve at the mean temperature the balance ended on gives the flux: the stomata carry
         ! their share to the evaporating sites and the rest of the dew wets the surface (a negative
         ! surface-water evaporation), the leaf paying the vapour's enthalpy for the first and the surface
         ! water's for the second. What the last tangent paid beyond the curve stays in the tissue as
         ! stored heat, so the tissue, the surface water and the canopy air close.
         !---~---
         call dew_curve(dew, dry, f_wet, dt_avg, curve, dcurve, m_stom, m_surf)
         if (dew_taken .or. m_surf /= 0.0_wp) then
            if (present(dew_edge)) dew_edge = .true.
            transp = (1.0_wp - f_wet) * m_stom
            surface_evap = surface_evap + (1.0_wp - f_wet) * m_surf
            latent = latent + (ler_dry + les_dry * dt_avg) - curve
         end if
      end if
      dh        = h_coeff * dt_avg
   end subroutine tissue_energy_balance

   !---~---
   !   A leaf's dry share where its surface may be saturated, at offset dT from the canopy-air
   ! temperature (docs/science/leaf_gas_exchange.md, "Dew on the dry leaf"). The stomata and the
   ! boundary layer in series carry the mass flux mu out of the leaf (the dry line's); the boundary
   ! layer can carry ma out with its surface at saturation (the dew pathway's). Where mu > ma the
   ! series would put the surface above saturation: the flux into the air is ma, the stomata carry
   ! mt from the saturated surface to the leaf's sites, and the rest of the dew, ma - mt, wets the
   ! surface. The edge, u = mu - ma = 0, is rounded over the flux width w: with e(u, w) the cubic
   ! rounding of max(u, 0), the flux into the air is mu - e, the stomata's share mu - e'(mu - mt)
   ! and the surface's the difference, so below the edge (u <= 0) the leaf is the stomatal line
   ! exactly, above it (u >= w) the saturated surface exactly, and between them one smooth curve.
   ! Returns the energy the dry share pays, m_s and m_x as the mass fluxes of its two destinations
   ! (the symplast's, the surface water's; negative into the leaf), and the energy's slope in dT.
   !---~---
   elemental pure subroutine dew_curve(dew, dry, f_wet, dtemp, energy, denergy, m_stom, m_surf)
      type(dew_pathway_t),    intent(in)  :: dew
      type(latent_pathway_t), intent(in)  :: dry
      real(wp),               intent(in)  :: f_wet, dtemp
      real(wp),               intent(out) :: energy, denergy   ! [W/m2], [W/m2/K] the dry share's, with its area share
      real(wp),               intent(out) :: m_stom, m_surf    ! [kg/m2/s] per dry area: into the symplast, onto the surface
      real(wp) :: mu, su, ma, sa, mt, st, u, du, ex, dex, ddex, d_stom, d_surf, m_air, d_air
      mu = (dry%ref + dry%slope * dtemp) / dry%h_vap
      su = dry%slope / dry%h_vap
      ma = dew%air_ref + dew%air_slope * dtemp
      sa = dew%air_slope
      mt = dew%stom_ref + dew%stom_slope * dtemp
      st = dew%stom_slope
      u  = mu - ma
      du = su - sa
      call rounded_excess(u, dew%width, ex, dex, ddex)
      m_air  = mu - ex
      d_air  = su - dex * du
      m_stom = mu - dex * (mu - mt)
      d_stom = su - dex * (su - st) - ddex * du * (mu - mt)
      m_surf = m_air - m_stom
      d_surf = d_air - d_stom
      energy  = (1.0_wp - f_wet) * (dry%h_vap * m_stom + dew%h_surf * m_surf)
      denergy = (1.0_wp - f_wet) * (dry%h_vap * d_stom + dew%h_surf * d_surf)
   end subroutine dew_curve

   !---~---
   !   max(x, 0) with its corner rounded over [0, width] (smooth_max0's cubic), with its slope and
   ! the slope's own slope, for a tangent that follows a smooth step.
   !---~---
   elemental pure subroutine rounded_excess(x, width, f, df, ddf)
      real(wp), intent(in)  :: x, width
      real(wp), intent(out) :: f, df, ddf
      real(wp) :: t
      if (x <= 0.0_wp) then
         f = 0.0_wp
         df = 0.0_wp
         ddf = 0.0_wp
      else if (x < width) then
         t   = x / width
         f   = x * t * (2.0_wp - t)
         df  = t * (4.0_wp - 3.0_wp * t)
         ddf = (4.0_wp - 6.0_wp * t) / width
      else
         f = x
         df = 1.0_wp
         ddf = 0.0_wp
      end if
   end subroutine rounded_excess

   !---~---
   !   The tissue's relaxation over the step on one line of its balance, numer - denom * offset
   ! (eqs. (3)-(7)): its end-of-step offset dt_temp from the canopy-air temperature, the step's mean
   ! offset dt_avg, the heat melted (froze if < 0) on the surface water's plateau at t_3ple, and
   ! whether the step ends on it. The plateau splits the step (vegetation_energy_dynamics.md,
   ! "Surface water of either phase"): a tissue heading across t_3ple that holds the phase the
   ! crossing turns -- ice to warm past it, liquid to cool past it -- relaxes along its line until
   ! it reaches t_3ple, then holds there while the net heat at t_3ple, flux3, melts or freezes its
   ! surface water, and relaxes along the other line once that phase is gone. Each piece is exact,
   ! so the step's average offset (every reported flux) and its endpoint close eq. (7) with the
   ! latent heat. The share of the step to the crossing, f_line, inverts the line's exponential (its
   ! series at small argument); with no coupling it is the linear rise, and with no heat capacity
   ! none. A tissue with no area takes t_parent.
   !---~---
   elemental pure subroutine relax_tissue(numer, denom, store_hcap_per_dt, t_store0, t_cas, t_parent, melt_room,  &
                                          freeze_room, dt_temp, dt_avg, latent, on_plateau)
      real(wp), intent(in)  :: numer, denom   ! [W/m2], [W/m2/K] the balance's forcing and coupling
      real(wp), intent(in)  :: store_hcap_per_dt, t_store0, t_cas, t_parent, melt_room, freeze_room
      real(wp), intent(out) :: dt_temp, dt_avg, latent
      logical,  intent(out) :: on_plateau
      real(wp) :: dt_prev, d3, flux3, room, f_line, f_flat, f_rest, y, a_end, a_mean
      dt_prev = t_store0 - t_cas
      latent  = 0.0_wp
      d3      = t_3ple - t_cas
      flux3   = numer - denom * d3
      room    = 0.0_wp
      if (t_store0 <= t_3ple .and. flux3 > 0.0_wp) room = melt_room
      if (t_store0 >= t_3ple .and. flux3 < 0.0_wp) room = freeze_room
      on_plateau = .false.
      if (store_hcap_per_dt <= tiny_num .and. denom <= tiny_num) then
         dt_temp = t_parent - t_cas       ! no area: no coupling and no heat capacity
         dt_avg  = dt_temp
      else if (room <= 0.0_wp) then
         call relax_segment(numer, denom, store_hcap_per_dt, dt_prev, 1.0_wp, dt_temp, dt_avg)
      else
         !--- The share of the step to t_3ple along the line, then on the plateau.
         if (store_hcap_per_dt <= tiny_num) then
            f_line = 0.0_wp
         else if (denom <= tiny_num) then
            f_line = store_hcap_per_dt * (t_3ple - t_store0) / flux3
         else
            y = denom * (t_3ple - t_store0) / flux3
            if (y < 1.0e-4_wp) then
               f_line = store_hcap_per_dt / denom * y * (1.0_wp - y * (0.5_wp - y / 3.0_wp))
            else
               f_line = store_hcap_per_dt / denom * log(1.0_wp + y)
            end if
         end if
         if (f_line >= 1.0_wp) then
            call relax_segment(numer, denom, store_hcap_per_dt, dt_prev, 1.0_wp, dt_temp, dt_avg)
         else
            call relax_segment(numer, denom, store_hcap_per_dt, dt_prev, f_line, a_end, a_mean)
            f_flat  = min(1.0_wp - f_line, room / abs(flux3))
            latent  = flux3 * f_flat
            dt_avg  = f_line * a_mean + f_flat * d3
            dt_temp = d3
            on_plateau = .true.
            f_rest  = 1.0_wp - f_line - f_flat
            if (f_rest > 0.0_wp) then
               call relax_segment(numer, denom, store_hcap_per_dt, d3, f_rest, dt_temp, a_mean)
               dt_avg = dt_avg + f_rest * a_mean
               on_plateau = .false.
            end if
         end if
      end if
   end subroutine relax_tissue

   !---~---
   !   One piece of the exact relaxation, eqs. (3)-(7): from the offset a [K] over the share frac of
   ! the step, at heat capacity hcap_per_dt = cap/dt; the piece's endpoint and its mean offset.
   ! x = frac*dt/tau = frac*denom/hcap_per_dt, and the pair is written on the imbalance at a (the
   ! form after eq. (5), with no division by denom): the endpoint moves by
   ! w_avg*imbalance/hcap_per_dt*frac and the mean by w_flux*imbalance/hcap_per_dt*frac.
   ! w_avg = (1-exp(-x))/x is eq. (4)'s weight of the old state in the average; on the imbalance it
   ! is the endpoint's factor, and w_flux = (1-w_avg)/x the mean's. With no heat capacity the piece
   ! takes the steady balance at once.
   !---~---
   elemental pure subroutine relax_segment(numer, denom, hcap_per_dt, a, frac, a_end, a_mean)
      real(wp), intent(in)  :: numer, denom   ! [W/m2], [W/m2/K] the balance's forcing and coupling
      real(wp), intent(in)  :: hcap_per_dt    ! [W/m2/K]
      real(wp), intent(in)  :: a              ! [K] the start offset from the canopy-air temperature
      real(wp), intent(in)  :: frac           ! [-] the piece's share of the step
      real(wp), intent(out) :: a_end, a_mean  ! [K]
      real(wp) :: w_avg, w_flux, imbalance
      if (hcap_per_dt > tiny_num) then
         call relax_weights(denom / hcap_per_dt * frac, w_avg, w_flux)
         imbalance = numer - denom * a
         a_end  = a + w_avg  * imbalance / hcap_per_dt * frac   ! endpoint: the end-of-step state
         a_mean = a + w_flux * imbalance / hcap_per_dt * frac   ! mean: every reported flux
      else
         a_end  = numer / denom          ! zero heat capacity: the steady balance, at once
         a_mean = a_end
      end if
   end subroutine relax_segment

   !---~---
   !   relax_segment's two weights at x = denom/hcap_per_dt over the segment: w_avg = (1 - exp(-x))/x
   ! and w_flux = (1 - w_avg)/x, both without cancellation: their series at small x (Fortran has no
   ! expm1; a big cohort lives there), the 1/x tails at large x, where exp(-x) is negligible.
   !---~---
   elemental pure subroutine relax_weights(x, w_avg, w_flux)
      real(wp), intent(in)  :: x               ! [-]
      real(wp), intent(out) :: w_avg, w_flux   ! [-]
      if (x < 1.0e-4_wp) then
         w_avg  = 1.0_wp - 0.5_wp*x*(1.0_wp - x/3.0_wp*(1.0_wp - 0.25_wp*x))
         w_flux = 0.5_wp*(1.0_wp - x/3.0_wp*(1.0_wp - 0.25_wp*x*(1.0_wp - 0.2_wp*x)))
      else if (x > lnexp_max) then   ! exp(-x) is below round-off of one
         w_avg  = 1.0_wp / x
         w_flux = (1.0_wp - w_avg) / x
      else
         w_avg  = (1.0_wp - exp(-x)) / x
         w_flux = (1.0_wp - w_avg) / x
      end if
   end subroutine relax_weights

   !---~---
   !   set_tissue_lines -- each tissue's step response as a line in the canopy-air temperature T,
   ! where it is one (docs/science/vegetation_energy_dynamics.md, "A dry tissue's step response is a
   ! line"), once the step's transpiration is held: wood with no wetted share and no surface water
   ! to melt or freeze, and a leaf the same. Its balance is then tissue_energy_balance's single
   ! relaxation, whose coupling and heat capacity are fixed over the step and whose forcing is
   ! linear in T, the held transpiration paying enthalpy_vapor(T); so the relaxation's endpoint and
   ! mean are lines in T, taken here at t_ref by relax_segment itself, with their slopes. A leaf is
   ! on its line where it is below its dew edge too, which depends on the canopy air's humidity
   ! and is checked at each state (line_cohort). A tissue with no area takes its parent's
   ! temperature: wood the canopy air's, a leaf its wood's, on a line only where its wood is.
   !---~---
   pure subroutine set_tissue_lines(env, veg_surface, n, t_ref)
      type(plant_energy_env_t), intent(inout) :: env
      type(canopy_water_out_t), intent(in)    :: veg_surface
      integer(ik),              intent(in)    :: n
      real(wp),                 intent(in)    :: t_ref   ! [K] the canopy-air temperature the lines are taken about
      real(wp)    :: q_leaf, q_wood, exposed
      integer(ik) :: i
      logical     :: dry
      env%t_ref = t_ref
      do i = 1_ik, n
         call tissue_water_heat(env, veg_surface, i, q_leaf, q_wood)
         exposed = 1.0_wp - env%buried(i)
         dry = veg_surface%f_wet_c(i) == 0.0_wp
         associate (wl => env%wood_line(i), ll => env%leaf_line(i))
            wl = tissue_line_t(on=dry .and. env%wood_melt_room(i) == 0.0_wp .and. env%wood_freeze_room(i) == 0.0_wp)
            if (wl%on) then
               if (env%wood_hcap_per_dt(i) <= tiny_num .and. env%h_coeff_w(i) <= tiny_num) then
                  wl%end_ref   = t_ref                          ! no area: the canopy air's temperature
                  wl%end_slope = 1.0_wp
               else
                  call relax_line(env%abs_sw_wood(i) + env%abs_lw_wood(i) + exposed * q_wood, 0.0_wp,               &
                                  env%h_coeff_w(i), env%wood_hcap_per_dt(i), env%t_wood0(i), t_ref, wl)
               end if
            end if
            ll = tissue_line_t(on=env%transp_held .and. dry .and. env%leaf_melt_room(i) == 0.0_wp                &
                                  .and. env%leaf_freeze_room(i) == 0.0_wp)
            if (ll%on) then
               if (env%leaf_hcap_per_dt(i) <= tiny_num .and. env%h_coeff_leaf(i) <= tiny_num) then
                  !--- No area: its wood's end temperature, its mean offset that less the canopy air's.
                  ll = tissue_line_t(on=wl%on, end_ref=wl%end_ref, end_slope=wl%end_slope,                      &
                                     mean_ref=wl%end_ref - t_ref, mean_slope=wl%end_slope - 1.0_wp)
               else
                  call relax_line(env%abs_sw(i) + env%abs_lw(i) + exposed * q_leaf                                &
                                  - enthalpy_vapor(t_ref) * env%transp_net(i), -cp_vap * env%transp_net(i),       &
                                  env%h_coeff_leaf(i), env%leaf_hcap_per_dt(i), env%t_leaf0(i), t_ref, ll)
               end if
            end if
         end associate
      end do
      env%lines_set = .true.
   contains
      !---~---
      !   One tissue's lines: relax_segment over the whole step from t0, at canopy-air temperature
      ! t_ref, of the forcing numer there, which rises by dnumer per kelvin of canopy air, at the
      ! coupling denom and the heat capacity hcap. With a = t0 - T the start offset, the endpoint's
      ! offset a + w_avg (numer - denom a)/hcap and the mean's, w_flux in place of w_avg, rise by
      ! -1 + w (dnumer + denom)/hcap per kelvin of T; with no heat capacity both are numer/denom.
      !---~---
      pure subroutine relax_line(numer, dnumer, denom, hcap, t0, t_ref, line)
         real(wp),            intent(in)    :: numer, dnumer, denom, hcap, t0, t_ref
         type(tissue_line_t), intent(inout) :: line
         real(wp) :: a_end, a_mean, w_avg, w_flux
         call relax_segment(numer, denom, hcap, t0 - t_ref, 1.0_wp, a_end, a_mean)
         line%end_ref  = t_ref + a_end
         line%mean_ref = a_mean
         if (hcap > tiny_num) then
            call relax_weights(denom / hcap, w_avg, w_flux)
            line%end_slope  = w_avg * (dnumer + denom) / hcap
            line%mean_slope = -1.0_wp + w_flux * (dnumer + denom) / hcap
         else
            line%end_slope  = 1.0_wp + dnumer / denom
            line%mean_slope = dnumer / denom
         end if
      end subroutine relax_line
   end subroutine set_tissue_lines

   !---~---
   !   A cohort's wood and leaf at one canopy-air state from their lines (set_tissue_lines), where
   ! both are on them and the leaf is below its dew edge at this state: the stomata's held flux mu
   ! no more than the boundary layer could carry off a saturated surface, ma (dew_curve's
   ! u = mu - ma <= 0), so that tissue_energy_balance's dry share is the stomatal line exactly. on
   ! says the cohort is taken here; then its end-of-step temperatures [K] and its mean offsets from
   ! the canopy air [K].
   !---~---
   pure subroutine line_cohort(env, i, t_cas, q_cas, qsat_cas, dqsat_dt, qsat_ice, dqsat_ice_dt, rho, on,          &
                               leaf_temp, wood_temp, dtl, dtw)
      type(plant_energy_env_t), intent(in)  :: env
      integer(ik),              intent(in)  :: i
      real(wp),                 intent(in)  :: t_cas, q_cas, qsat_cas, dqsat_dt   ! as canopy_tissue_energy's
      real(wp),                 intent(in)  :: qsat_ice, dqsat_ice_dt, rho
      logical,                  intent(out) :: on
      real(wp),                 intent(out) :: leaf_temp, wood_temp, dtl, dtw
      real(wp) :: q_def_s, slope_s   ! [kg/kg], [kg/kg/K] the leaf surface's saturation deficit and its slope
      leaf_temp = 0.0_wp
      wood_temp = 0.0_wp
      dtw = 0.0_wp
      dtl = 0.0_wp
      on = env%wood_line(i)%on .and. env%leaf_line(i)%on
      if (.not. on) return
      dtl = env%leaf_line(i)%mean_ref + env%leaf_line(i)%mean_slope * (t_cas - env%t_ref)
      if (allocated(env%g_bl_leaf)) then
         if (env%g_bl_leaf(i) > tiny_num) then
            call frozen_share_saturation(env%leaf_surf_fliq0(i), qsat_cas, dqsat_dt, qsat_ice, dqsat_ice_dt, q_cas,     &
                                         qsat_cas - q_cas, q_def_s, slope_s)
            on = env%transp_net(i) <= rho * env%g_bl_leaf(i) * (q_def_s + slope_s * dtl)
         end if
      end if
      if (.not. on) return
      dtw       = env%wood_line(i)%mean_ref + env%wood_line(i)%mean_slope * (t_cas - env%t_ref)
      wood_temp = env%wood_line(i)%end_ref + env%wood_line(i)%end_slope * (t_cas - env%t_ref)
      leaf_temp = env%leaf_line(i)%end_ref + env%leaf_line(i)%end_slope * (t_cas - env%t_ref)
   end subroutine line_cohort

   !---~---
   !   canopy_tissue_energy -- every cohort's wood and leaf balance at one canopy-air state,
   ! and what the canopy as a whole gives the canopy air
   ! (docs/science/vegetation_energy_dynamics.md eq. (2)). Wood comes first, because a
   ! leaf with no area takes its wood's temperature. A tissue pays the full specific
   ! enthalpy of the vapour it sheds, enthalpy_vapor at t_cas (the linearization base),
   ! and the canopy air receives the same number. Its surface water is part of it, at its
   ! temperature and phase: the surface water's pathway pays that enthalpy less the energy the
   ! tissue's energy holds for the water (surface_water_energy at its start-of-step temperature
   ! and phase, as the commit values the surface water's change), and the surface water's catch
   ! brings in the precipitation's enthalpy less that, so surface water, tissue and canopy air
   ! close with no slack. The latent terms take the saturation deficit and its slope at this
   ! canopy-air state, the surface water's over its phase, liquid and ice mixed by its liquid
   ! share (frozen_share_saturation); the conductances are env's and veg_surface's.
   !---~---
   pure subroutine canopy_tissue_energy(env, veg_surface, t_cas, q_cas, qsat_cas, dqsat_dt, qsat_ice, dqsat_ice_dt,  &
                                        rho, n, leaf_temp, wood_temp, leaf_latent, wood_latent, transp,              &
                                        leaf_surface_evap, wood_surface_evap, h_canopy, qw_canopy, transp_canopy,    &
                                        veg_surface_evap, rnet_canopy, film_cut, counts, leaf_only)
      type(plant_energy_env_t), intent(in)    :: env    ! the cohorts' energy-balance inputs
      type(canopy_water_out_t), intent(in)    :: veg_surface   ! the surface water's wetted fractions, conductances, capture
      real(wp),                 intent(in)    :: t_cas      ! [K]       canopy-air temperature
      real(wp),                 intent(in)    :: q_cas      ! [kg/kg]   canopy-air specific humidity
      real(wp),                 intent(in)    :: qsat_cas   ! [kg/kg]   saturation specific humidity at t_cas
      real(wp),                 intent(in)    :: dqsat_dt   ! [kg/kg/K] its temperature derivative
      real(wp),                 intent(in)    :: qsat_ice, dqsat_ice_dt   ! [kg/kg], [kg/kg/K] the same over ice
      real(wp),                 intent(in)    :: rho        ! [kg/m3]   canopy-air density
      integer(ik),              intent(in)    :: n          ! [-]       number of cohorts
      real(wp),                 intent(inout) :: leaf_temp(:), wood_temp(:)          ! [K] each cohort's, at the step's end
      real(wp),                 intent(inout) :: leaf_latent(:), wood_latent(:)      ! [W/m2] each tissue's melt (freeze < 0)
      real(wp),                 intent(inout) :: transp(:)                           ! [kg/m2 ground/s] each cohort's
      real(wp),                 intent(inout) :: leaf_surface_evap(:), wood_surface_evap(:)   ! [kg/m2 ground/s] each cohort's
      real(wp),                 intent(out)   :: h_canopy           ! [W/m2]     sensible heat into the canopy air
      real(wp),                 intent(out)   :: qw_canopy          ! [W/m2]     the vapour's enthalpy into it
      real(wp),                 intent(out)   :: transp_canopy      ! [kg/m2/s]  transpiration into it
      real(wp),                 intent(out)   :: veg_surface_evap   ! [kg/m2/s]  surface-water evaporation into it
      real(wp),                 intent(out)   :: rnet_canopy        ! [W/m2]     net radiation the canopy absorbs
      !---~---
      !   For the reports: the surface water's evaporation its supply cut [kg/m2/s], and the
      ! sweep's cohort evaluations by regime (ed_numerics_diagnostics).
      !---~---
      real(wp),             optional, intent(out)   :: film_cut
      type(solver_counts_t), optional, intent(inout) :: counts
      !---~---
      !   The leaves alone: each wood keeps its start-of-step temperature and exchanges nothing.
      ! For a caller that reads only the leaves' results (the start-of-step transpiration demand):
      ! a leaf's balance reads its wood's only where the leaf has no area, and then transpires
      ! nothing.
      !---~---
      logical,               optional, intent(in)    :: leaf_only
      type(latent_pathway_t) :: leaf_dry, leaf_wet, wood_dry, wood_wet
      type(dew_pathway_t)    :: leaf_dew
      real(wp)    :: q_def, h_evap, q_leaf, q_wood, exposed, q_def_s, slope_s
      real(wp)    :: dtl, transp_i, dh, dtw, transp_w, dh_w
      real(wp)    :: cut_w, cut_l             ! [kg/m2/s] the wood's and the leaf's surface water cut to its supply
      integer(ik) :: i, dew_w, dew_l, film_w, film_l   ! the relaxations each balance retook
      logical     :: plateau_w, plateau_l, edge_w, edge_l, wet, with_wood
      logical     :: lines, on_line   ! the step's lines are set, and this cohort takes them here
      real(wp)    :: line_leaf_temp, line_wood_temp   ! [K] its temperatures there
      with_wood = .true.
      if (present(leaf_only)) with_wood = .not. leaf_only
      lines = env%lines_set .and. with_wood
      q_def  = qsat_cas - q_cas
      if (present(film_cut)) film_cut = 0.0_wp
      call tally(counts, SC_TISSUE_SWEEP)
      h_evap = enthalpy_vapor(t_cas)
      h_canopy         = 0.0_wp
      qw_canopy        = 0.0_wp
      transp_canopy    = 0.0_wp
      rnet_canopy      = 0.0_wp
      veg_surface_evap = 0.0_wp
      do i = 1_ik, n
         !---~---
         !   A cohort whose wood and leaf are on their lines at this canopy-air state (line_cohort)
         ! takes them, which is the balance below exactly; any other, the balance.
         !---~---
         on_line = .false.
         if (lines) call line_cohort(env, i, t_cas, q_cas, qsat_cas, dqsat_dt, qsat_ice, dqsat_ice_dt, rho, on_line,     &
                                     line_leaf_temp, line_wood_temp, dtl, dtw)
         if (on_line) then
            leaf_temp(i)         = line_leaf_temp
            wood_temp(i)         = line_wood_temp
            transp_i             = env%transp_net(i)
            leaf_latent(i)       = 0.0_wp
            wood_latent(i)       = 0.0_wp
            leaf_surface_evap(i) = 0.0_wp
            wood_surface_evap(i) = 0.0_wp
            dh   = env%h_coeff_leaf(i) * dtl
            dh_w = env%h_coeff_w(i) * dtw
            call tally(counts, SC_TISSUE_COHORT)
            call tally(counts, SC_TISSUE_LINE)
         else
            if (env%transp_held) then
               !---~---
               !   Transpiration held at the network's: a fixed latent term on the leaf's dry
               ! share, so the transpiration it reports is the water the leaves lost
               ! (soil_plant_water.md §4).
               !---~---
               leaf_dry = latent_pathway_t(slope=0.0_wp, ref=h_evap * env%transp_net(i)                    &
                                                             / max(1.0_wp - veg_surface%f_wet_c(i), tiny_num), h_vap=h_evap)
            else
               leaf_dry = latent_pathway(h_evap, rho, env%g_transp_leaf(i), env%leaf_humidity(i) * dqsat_dt,     &
                                         env%leaf_humidity(i) * qsat_cas - q_cas)
            end if
            !---~---
            !   Each tissue's surface water at the tissue's start-of-step temperature and phase: it
            ! evaporates (sublimes, as ice) at the vapour's enthalpy less the energy its tissue holds
            ! for it, and what it catches brings the precipitation's enthalpy less that
            ! (tissue_water_heat). Water one tissue's surface passes to the other within the cohort
            ! leaves the giver at its own energy, charging it nothing, and reaches the receiver at the
            ! giver's: a falling leaf's surface water, passed to its wood, cannot charge the vanishing
            ! leaf for the rain's valuation.
            !---~---
            call tissue_water_heat(env, veg_surface, i, q_leaf, q_wood)
            exposed = 1.0_wp - env%buried(i)
            call frozen_share_saturation(env%leaf_surf_fliq0(i), qsat_cas, dqsat_dt, qsat_ice, dqsat_ice_dt, q_cas,     &
                                         q_def, q_def_s, slope_s)
            leaf_wet = latent_pathway(h_evap - env%leaf_surf_u0(i), rho, veg_surface%g_surf_leaf(i), slope_s, q_def_s)
            leaf_dew = dew_pathway_t()
            if (allocated(env%g_bl_leaf)) then
               if (env%g_bl_leaf(i) > tiny_num) then
                  leaf_dew%on        = .true.
                  leaf_dew%h_surf    = h_evap - env%leaf_surf_u0(i)
                  leaf_dew%air_ref   = rho * env%g_bl_leaf(i) * q_def_s
                  leaf_dew%air_slope = rho * env%g_bl_leaf(i) * slope_s
                  leaf_dew%width     = DEW_EDGE_WIDTH * rho * env%g_bl_leaf(i) * qsat_cas
                  if (env%transp_held) then
                     leaf_dew%stom_ref = leaf_dry%ref / h_evap   ! the network's stomatal flux, held
                  else
                     leaf_dew%stom_ref   = rho * env%g_st_leaf(i) * (env%leaf_humidity(i) * qsat_cas - q_cas - q_def_s)
                     leaf_dew%stom_slope = rho * env%g_st_leaf(i) * (env%leaf_humidity(i) * dqsat_dt - slope_s)
                  end if
               end if
            end if
            call limit_film_pathway(leaf_wet, veg_surface%f_wet_c(i), veg_surface%supply_leaf(i))
            if (with_wood) then
               wood_dry = latent_pathway_t(h_vap=h_evap)                ! wood does not transpire
               call frozen_share_saturation(env%wood_surf_fliq0(i), qsat_cas, dqsat_dt, qsat_ice, dqsat_ice_dt, q_cas,  &
                                            q_def, q_def_s, slope_s)
               wood_wet = latent_pathway(h_evap - env%wood_surf_u0(i), rho, veg_surface%g_surf_wood(i), slope_s, q_def_s)
               call limit_film_pathway(wood_wet, veg_surface%f_wet_c(i), veg_surface%supply_wood(i))
               !---~---
               !   Each tissue's net longwave is the two-stream's for the whole step, every emitter at
               ! its start-of-step temperature (vegetation_energy_dynamics.md, "The longwave is held
               ! over the step"). Wood: q_wood_net enters as q_extra, as qwflux_wl does for the leaf.
               !---~---
               call tissue_energy_balance(env%abs_sw_wood(i), env%abs_lw_wood(i), exposed * q_wood,               &
                                          env%h_coeff_w(i), wood_dry, wood_wet, veg_surface%f_wet_c(i), t_cas, t_cas, &
                                          env%wood_hcap_per_dt(i), env%t_wood0(i), env%wood_melt_room(i),          &
                                          env%wood_freeze_room(i), dtw, wood_temp(i), transp_w, wood_surface_evap(i), &
                                          dh_w, wood_latent(i), film_cut=cut_w, n_dew_retake=dew_w,                 &
                                          n_film_retake=film_w, plateau=plateau_w, dew_edge=edge_w)
            else
               wood_temp(i)         = env%t_wood0(i)
               wood_latent(i)       = 0.0_wp
               wood_surface_evap(i) = 0.0_wp
               dh_w      = 0.0_wp
               cut_w     = 0.0_wp
               dew_w     = 0_ik
               film_w    = 0_ik
               plateau_w = .false.
               edge_w    = .false.
            end if
            call tissue_energy_balance(env%abs_sw(i), env%abs_lw(i), exposed * q_leaf,                            &
                                       env%h_coeff_leaf(i), leaf_dry, leaf_wet, veg_surface%f_wet_c(i), t_cas,     &
                                       wood_temp(i),                                                                &
                                       env%leaf_hcap_per_dt(i), env%t_leaf0(i), env%leaf_melt_room(i),             &
                                       env%leaf_freeze_room(i), dtl, leaf_temp(i), transp_i, leaf_surface_evap(i), &
                                       dh, leaf_latent(i), leaf_dew, film_cut=cut_l, n_dew_retake=dew_l,            &
                                       n_film_retake=film_l, plateau=plateau_l, dew_edge=edge_l)
            if (present(film_cut)) film_cut = film_cut + cut_w + cut_l
            !---~---
            !   The cohort's evaluation by regime: a wetted share, a tissue on its surface water's
            ! plateau, the leaf past its dew edge, transpiration by the leaf's own law rather than the
            ! network's held rate; on the line when none of these; and the relaxations retaken.
            !---~---
            if (present(counts)) then
               wet = veg_surface%f_wet_c(i) > 0.0_wp
               call tally(counts, SC_TISSUE_COHORT)
               if (wet) call tally(counts, SC_TISSUE_WET)
               if (plateau_w .or. plateau_l) call tally(counts, SC_TISSUE_PLATEAU)
               if (edge_l) call tally(counts, SC_TISSUE_DEW)
               if (.not. env%transp_held) call tally(counts, SC_TISSUE_UNHELD)
               if (.not. (wet .or. plateau_w .or. plateau_l .or. edge_l) .and. env%transp_held)                    &
                  call tally(counts, SC_TISSUE_LINE)
               call tally(counts, SC_DEW_PASS, dew_w + dew_l)
               call tally(counts, SC_FILM_PASS, film_w + film_l)
            end if
         end if
         transp(i) = transp_i
         h_canopy         = h_canopy         + dh
         qw_canopy        = qw_canopy        + (transp_i + leaf_surface_evap(i)) * h_evap   ! what the leaf paid
         transp_canopy    = transp_canopy    + transp_i
         veg_surface_evap = veg_surface_evap + leaf_surface_evap(i)
         rnet_canopy      = rnet_canopy      + env%abs_sw(i) + env%abs_lw(i)
         !--- The wood's sensible heat, surface-water evaporation and net longwave join the leaf's.
         h_canopy         = h_canopy         + dh_w
         qw_canopy        = qw_canopy        + wood_surface_evap(i) * h_evap   ! what the wood paid
         veg_surface_evap = veg_surface_evap + wood_surface_evap(i)
         rnet_canopy      = rnet_canopy      + env%abs_sw_wood(i) + env%abs_lw_wood(i)
      end do
   end subroutine canopy_tissue_energy

   !---~---
   !   A surface-water pathway held to what its water can give (docs/science/
   ! vegetation_energy_dynamics.md, "The canopy's surface water"): the pathway's evaporation over
   ! the wetted share is the demand, and it passes as supply_limit's saturating flux of the water
   ! the surface holds after the step's catch, so it goes smoothly to zero as the surface dries and
   ! never takes more than there is. The pathway's reference flux takes the share that passes and its
   ! slope in the tissue's temperature the limited flux's slope, so the balance relaxes with the
   ! latent term it will pay and the Newton solve of the canopy air differentiates the same
   ! function. Dew (a demand below zero) is not limited: what a full surface cannot hold drips
   ! from the next step's capture.
   !---~---
   pure subroutine limit_film_pathway(wet, f_wet, supply)
      type(latent_pathway_t), intent(inout) :: wet
      real(wp),               intent(in)    :: f_wet    ! [-] the wetted fraction
      real(wp),               intent(in)    :: supply   ! [kg/m2 ground/s] the water the surface holds, as a rate
      real(wp) :: ratio, dratio
      call supply_limit(f_wet * wet%ref / wet%h_vap, supply, ratio, dratio)
      wet%held       = .true.
      wet%supply     = supply
      wet%free_ref   = wet%ref
      wet%free_slope = wet%slope
      wet%ref        = ratio * wet%ref
      wet%slope      = dratio * wet%slope
   end subroutine limit_film_pathway

   !---~---
   !   The saturation deficit and its slope over surface water of liquid share fliq, at the
   ! canopy-air state: liquid water's (q_def, dqsat_dt) when it is all liquid, and otherwise
   ! the liquid and ice saturations mixed by the liquid share.
   !---~---
   pure subroutine frozen_share_saturation(fliq, qsat_liq, dqsat_liq, qsat_ice, dqsat_ice, q_cas, q_def, q_def_s,  &
                                           slope_s)
      real(wp), intent(in)  :: fliq                   ! [-] the surface water's liquid share
      real(wp), intent(in)  :: qsat_liq, dqsat_liq    ! [kg/kg], [kg/kg/K] saturation over liquid and its slope
      real(wp), intent(in)  :: qsat_ice, dqsat_ice    ! [kg/kg], [kg/kg/K] over ice
      real(wp), intent(in)  :: q_cas, q_def           ! [kg/kg] the canopy air's humidity, its deficit over liquid
      real(wp), intent(out) :: q_def_s, slope_s       ! [kg/kg], [kg/kg/K] over the surface water
      q_def_s = q_def
      slope_s = dqsat_liq
      if (fliq < 1.0_wp) then
         q_def_s = fliq * qsat_liq + (1.0_wp - fliq) * qsat_ice - q_cas
         slope_s = fliq * dqsat_liq + (1.0_wp - fliq) * dqsat_ice
      end if
   end subroutine frozen_share_saturation

   !---~---
   !   commit_tissue_energy -- each tissue's end-of-step energy and temperature, and the
   ! tissue store before and after, for the column's energy budget
   ! (docs/science/vegetation_energy_dynamics.md eqs. (9)-(10)). The energy gains the heat
   ! cap*(t_avg - t0) at the capacity the step's balance ran on, the tissue's own without
   ! its surface water, t_avg being the step's time-average of where the tissue relaxed to,
   ! and the latent heat its surface water's plateau took (melt, > 0 for melting); the
   ! enthalpy its water gained (docs/science/soil_plant_water.md eq. (5)); and its surface
   ! water's change at the energy that water held at the step's start (leaf_surf_u0). The
   ! temperature and the surface water's liquid share are read back with the end-of-step
   ! internal and surface water (tissue_surface_state), so the surface water's share of the
   ! heat is a step behind, and it lies between the start-of-step temperature and t_avg even
   ! where surface water far heavier than its tissue evaporated within the step. A tissue
   ! with no heat capacity keeps a temperature: wood its own, a leaf its wood's.
   ! The share of a tissue a snow pack buries ends at t_buried, the water layer's node's
   ! temperature over the step, its heat the node's: a matched pair with the water layer.
   !---~---
   pure subroutine commit_tissue_energy(env, veg_surface, nplant, dt, t_leaf_avg, t_wood_avg, leaf_melt, wood_melt, &
                                        n, leaf_water_mass, wood_water_mass, leaf_surf_water0, wood_surf_water0,   &
                                        leaf_surf_water1, wood_surf_water1, t_buried, leaf_energy, wood_energy,    &
                                        leaf_temp, wood_temp, leaf_surf_fliq, wood_surf_fliq, store0, store1)
      type(plant_energy_env_t), intent(in)    :: env                                ! the cohorts' inputs for the step
      type(canopy_water_out_t), intent(in)    :: veg_surface                        ! the surface water's capture
      real(wp),                 intent(in)    :: nplant(:)                          ! [plant/m2]
      real(wp),                 intent(in)    :: dt                                 ! [s]
      real(wp),                 intent(in)    :: t_leaf_avg(:), t_wood_avg(:)       ! [K] each tissue's step average
      real(wp),                 intent(in)    :: leaf_melt(:), wood_melt(:)         ! [J/m2 ground] the step's latent heat
      integer(ik),              intent(in)    :: n                                  ! [-] number of cohorts
      real(wp),                 intent(in)    :: leaf_water_mass(:), wood_water_mass(:)   ! [kg/plant] end of step
      real(wp),                 intent(in)    :: leaf_surf_water0(:), wood_surf_water0(:)   ! [kg/m2 ground] start of step
      real(wp),                 intent(in)    :: leaf_surf_water1(:), wood_surf_water1(:)   ! [kg/m2 ground] end of step
      real(wp),                 intent(in)    :: t_buried                           ! [K] the buried shares' end temperature
      real(wp),                 intent(inout) :: leaf_energy(:), wood_energy(:)     ! [J/m2 ground]
      real(wp),                 intent(inout) :: leaf_temp(:), wood_temp(:)         ! [K]
      real(wp),                 intent(inout) :: leaf_surf_fliq(:), wood_surf_fliq(:)   ! [-]
      real(wp),                 intent(out)   :: store0, store1                     ! [J/m2 ground] the tissue store
      real(wp)    :: heat_leaf, heat_wood, enth_leaf, enth_wood, w_leaf, w_wood, q_leaf, q_wood
      integer(ik) :: i
      store0 = 0.0_wp
      store1 = 0.0_wp
      do i = 1_ik, n
         heat_leaf = env%leaf_hcap_per_dt(i) * dt * (t_leaf_avg(i) - env%t_leaf0(i)) + leaf_melt(i)
         heat_wood = env%wood_hcap_per_dt(i) * dt * (t_wood_avg(i) - env%t_wood0(i)) + wood_melt(i)
         if (env%buried(i) > 0.0_wp) then
            call tissue_water_heat(env, veg_surface, i, q_leaf, q_wood)
            heat_leaf = heat_leaf + env%buried(i) * (tissue_hcap_per_dt(env%leaf_dry_hcap(i), env%leaf_wmass(i), dt) &
                                                     * dt * (t_buried - env%t_leaf0(i)) + q_leaf * dt)
            heat_wood = heat_wood + env%buried(i) * (tissue_hcap_per_dt(env%wood_dry_hcap(i), env%wood_wmass(i), dt) &
                                                     * dt * (t_buried - env%t_wood0(i)) + q_wood * dt)
         end if
         enth_leaf = env%leaf_water_enth(i) * dt + (leaf_surf_water1(i) - leaf_surf_water0(i)) * env%leaf_surf_u0(i)
         enth_wood = env%wood_water_enth(i) * dt + (wood_surf_water1(i) - wood_surf_water0(i)) * env%wood_surf_u0(i)
         store0 = store0 + leaf_energy(i) + wood_energy(i)
         leaf_energy(i) = leaf_energy(i) + heat_leaf + enth_leaf
         wood_energy(i) = wood_energy(i) + heat_wood + enth_wood
         store1 = store1 + leaf_energy(i) + wood_energy(i)
         w_leaf = max(leaf_water_mass(i), 0.0_wp) * nplant(i)
         w_wood = max(wood_water_mass(i), 0.0_wp) * nplant(i)
         if (env%wood_dry_hcap(i) + (w_wood + wood_surf_water1(i)) * cp_liq > 0.0_wp)                       &
            call tissue_surface_state(wood_energy(i), w_wood, wood_surf_water1(i), env%wood_dry_hcap(i),       &
                                      wood_temp(i), wood_surf_fliq(i))
         leaf_temp(i) = wood_temp(i)
         if (env%leaf_dry_hcap(i) + (w_leaf + leaf_surf_water1(i)) * cp_liq > 0.0_wp)                       &
            call tissue_surface_state(leaf_energy(i), w_leaf, leaf_surf_water1(i), env%leaf_dry_hcap(i),       &
                                      leaf_temp(i), leaf_surf_fliq(i))
      end do
   end subroutine commit_tissue_energy

   !---~---
   !   The heat the water reaching a cohort's leaf and wood brings them beyond their own [W/m2 ground]
   ! (the q_extra of tissue_energy_balance), the whole tissue's: the leaf's sapflow (qwflux_wl) and
   ! the wood's net inflow (q_wood_net); what each tissue's surface water catches, at the catch's
   ! enthalpy less what its tissue holds for the water (its surface water's energy at the step's
   ! start, leaf_surf_u0); the ice the wind takes off it, at the ice's energy at the tissue's
   ! temperature, the tissue keeping the difference; and the surface water one tissue passes the
   ! other, at the giver's. What drips off leaves at the energy the tissue holds for it, so it
   ! brings no heat.
   !---~---
   pure subroutine tissue_water_heat(env, veg_surface, i, q_leaf, q_wood)
      type(plant_energy_env_t), intent(in)  :: env
      type(canopy_water_out_t), intent(in)  :: veg_surface
      integer(ik),              intent(in)  :: i
      real(wp),                 intent(out) :: q_leaf, q_wood   ! [W/m2]
      real(wp) :: u_leaf0, u_wood0, q_surf_leaf, q_surf_wood
      u_leaf0     = env%leaf_surf_u0(i)
      u_wood0     = env%wood_surf_u0(i)
      q_surf_leaf = veg_surface%capture_leaf(i) * (veg_surface%capture_h(i) - u_leaf0)                             &
                    + max(-veg_surface%transfer_lw(i), 0.0_wp) * (u_wood0 - u_leaf0)
      q_surf_wood = veg_surface%capture_wood(i) * (veg_surface%capture_h(i) - u_wood0)                             &
                    + max(veg_surface%transfer_lw(i), 0.0_wp) * (u_leaf0 - u_wood0)
      if (veg_surface%unload_leaf(i) > 0.0_wp)                                                                     &
         q_surf_leaf = q_surf_leaf + veg_surface%unload_leaf(i) * (u_leaf0 - internal_energy_ice(env%t_leaf0(i)))
      if (veg_surface%unload_wood(i) > 0.0_wp)                                                                     &
         q_surf_wood = q_surf_wood + veg_surface%unload_wood(i) * (u_wood0 - internal_energy_ice(env%t_wood0(i)))
      q_leaf      = env%qwflux_wl(i) + q_surf_leaf
      q_wood      = env%q_wood_net(i) + q_surf_wood
   end subroutine tissue_water_heat

   !---~---
   !   The coefficients of tissue_energy_balance's linearization, for leaf or wood, all per
   ! m2 of ground (docs/science/vegetation_energy_dynamics.md eqs. (1)-(2)). First the
   ! sensible-heat coefficient h = area*gbh*rho*cp.
   !---~---
   pure function sensible_heat_coeff(area_basis, gbh, rho, cp) result(h_coeff)
      real(wp), intent(in) :: area_basis   ! effarea_heat*LAI (leaf) or pi*WAI (wood) [m2/m2]
      real(wp), intent(in) :: gbh, rho, cp ! [m/s], [kg/m3], [J/kg/K] heat conductance, air density, cp
      real(wp) :: h_coeff                  ! [W/m2/K]
      h_coeff = area_basis * gbh * rho * cp
   end function sensible_heat_coeff

   !---~---
   !   The leaves' transpiration conductance: the stomata in series with the boundary layers of the
   ! sides that carry them; 0 when both conductances are. The stomatal conductance is the whole
   ! leaf's, per leaf area, so stomata on both sides share it, each side behind its own boundary
   ! layer: the two layers act in parallel, n_s g_bw (leaf_boundary_conductance).
   !---~---
   pure function leaf_transp_coeff(leaf_stomata_sides, lai, gbw, gsw) result(g_tr)
      real(wp), intent(in) :: leaf_stomata_sides, lai, gbw, gsw   ! [-], [m2/m2], [m/s] one side's, [m/s]
      real(wp) :: g_tr                                       ! [m/s]
      real(wp) :: gbw_leaf                                   ! [m/s] the boundary layers of the stomatal sides
      g_tr = 0.0_wp
      gbw_leaf = leaf_stomata_sides * gbw
      if (gbw_leaf + gsw > tiny_num) g_tr = lai * gbw_leaf * gsw / (gbw_leaf + gsw)
   end function leaf_transp_coeff

   !---~---
   !   Surface-water evaporation conductance: the wet share's latent pathway, through the boundary layer
   ! only; same sidedness convention as leaf_transp_coeff, so leaf and wood share it.
   !---~---
   pure function leaf_surface_evap_coeff(effarea_evap, area_index, gbw) result(g_ev)
      real(wp), intent(in) :: effarea_evap, area_index, gbw   ! [-], [m2/m2] (LAI or WAI), [m/s]
      real(wp) :: g_ev                                         ! [m/s]
      g_ev = effarea_evap * area_index * gbw
   end function leaf_surface_evap_coeff

   !---~---
   !   A latent pathway through conductance g (eq. (2)): h_vap*rho*g times the saturation
   ! deficit q_def at the canopy-air temperature (ref) and times its slope dqsat_dt
   ! (slope).
   !---~---
   pure function latent_pathway(h_vap, rho, g, dqsat_dt, q_def) result(path)
      real(wp), intent(in) :: h_vap      ! [J/kg]    energy per kg evaporated
      real(wp), intent(in) :: rho        ! [kg/m3]   canopy-air density
      real(wp), intent(in) :: g          ! [m/s]     the pathway's conductance
      real(wp), intent(in) :: dqsat_dt   ! [kg/kg/K] the saturation humidity's slope at T_cas
      real(wp), intent(in) :: q_def      ! [kg/kg]   qsat(T_cas) - q_cas
      type(latent_pathway_t) :: path     ! slope [W/m2/K], ref [W/m2], h_vap [J/kg]
      path%slope = h_vap * rho * g * dqsat_dt
      path%ref   = h_vap * rho * g * q_def
      path%h_vap = h_vap
   end function latent_pathway

   !---~---
   !   A tissue's heat capacity over the step, (dry heat capacity + water mass * c_liq)/dt,
   ! eq. (8).
   !---~---
   elemental pure function tissue_hcap_per_dt(dry_hcap, water_mass, dt) result(hcap_per_dt)
      real(wp), intent(in) :: dry_hcap     ! [J/m2/K]
      real(wp), intent(in) :: water_mass   ! [kg/m2]
      real(wp), intent(in) :: dt           ! [s]
      real(wp) :: hcap_per_dt              ! [W/m2/K]
      hcap_per_dt = (dry_hcap + water_mass * cp_liq) / dt
   end function tissue_hcap_per_dt

end module ed_plant_energy
