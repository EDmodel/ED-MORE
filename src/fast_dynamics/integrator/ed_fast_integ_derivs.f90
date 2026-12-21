! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_fast_integ_derivs -- the right-hand sides the fast loop's schemes evaluate, free of
! side effects: no flux hidden in a backward-Euler denominator and no store mutated, so
! any tableau can combine the evaluations (docs/science/numerical_scheme.md §3).
!   * surface_derivs -- leaf and wood energy balance, the ground's surface exchange, the
!     three canopy-air twins;
!   * march_derivs -- surface_derivs plus the soil-heat column and the soil and plant
!     water, which move at the water network's frozen rates (§2);
!   * cas_conductances -- the canopy-air <-> atmosphere conductances at a live canopy-air
!     state.
! The soil-plant water network's flows and Jacobian are ed_fast_integ_water_derivs'.
!---~---
module ed_fast_integ_derivs
   use ed_kinds, only : wp, ik
   use ed_constants,   only : tiny_num
   use ed_therm_lib,   only : cas_enthalpy_to_temp, sat_specific_humidity_and_slope,                          &
                              mixing_ratio_to_specific_humidity, specific_humidity_to_mixing_ratio
   use ed_soil_heat,   only : soil_heat_env_t, soil_energy_time_deriv, set_soil_heat_env
   use ed_ground_surface_lib, only : porous_layer_temp
   use ed_surface, only : surface_env_t, surface_stack_t, surface_stack_exchange, N_SURFACE_STORE
   use ed_patch_state_vars,   only : soil_state_t
   use ed_canopy_air_space, only : cas_env_t, cas_box_time_deriv, cas_condensation, cas_atm_export
   use ed_canopy_aerodynamics, only : canopy_air_conductances
   use ed_plant_energy,   only : plant_energy_env_t, canopy_tissue_energy
   use ed_canopy_water,   only : canopy_water_out_t
   use ed_fast_integ_types, only : frozen_t
   use ed_fast_integ_march, only : surface_state_t, surface_tend_t, cas_boundary_t, march_state_t, &
                                   march_tend_t, stage_bflux_t
   use ed_site_state_vars, only : site_surface_t
   use ed_numerics_diagnostics, only : solver_counts_t, tally, SC_STACK_SOLVE, SC_STACK_NEWTON, SC_STACK_FALLBACK,  &
                                       SC_STACK_SWEEP, SC_STACK_SWEEP_CAP, SC_MO_SOLVE, SC_MO_SWEEP, SC_MO_CAP
   implicit none
   private

   public :: surface_derivs, canopy_demand, march_derivs, cas_conductances, canopy_air_bflux, canopy_air_tendency

contains

   !---~---
   !   refresh_cas_conductances -- re-solve only the bulk Monin-Obukhov surface layer at a live canopy-
   ! air state for the three CAS <-> atmosphere conductances (docs/science/canopy_aerodynamics.md
   ! eq. (6)). The per-cohort boundary layers stay frozen (docs/science/numerical_scheme.md §2), as do
   ! the geometry, the reference-level state and the canopy air's dry-air density: only the
   ! stability's (T_cas, q_cas) is live. Vapour and CO2 reuse the heat transfer factor (z0q = z0h).
   !---~---
   pure subroutine refresh_cas_conductances(cas, cas_enthalpy, cas_mixr, g_atm_heat, g_atm_vapour, g_atm_co2, counts)
      type(cas_boundary_t),   intent(in)  :: cas
      real(wp),               intent(in)  :: cas_enthalpy, cas_mixr   ! [J/kg], [kg/kg] of dry air
      real(wp),               intent(out) :: g_atm_heat, g_atm_vapour, g_atm_co2
      type(solver_counts_t), optional, intent(inout) :: counts  ! the surface layer's solves and sweeps
      real(wp) :: tcas
      integer(ik) :: n_sweep
      logical     :: capped
      tcas = cas_enthalpy_to_temp(cas_enthalpy, cas_mixr)
      !--- The pre-pass solved at tcas too, so only the state differs from its solve.
      call canopy_air_conductances(cas%aero_cfg, cas%env, cas%displace, cas%rough, cas%rho_dry, tcas,      &
                                   mixing_ratio_to_specific_humidity(cas_mixr), g_atm_heat, g_atm_vapour, g_atm_co2, &
                                   n_sweep=n_sweep, capped=capped)
      if (present(counts)) then
         call tally(counts, SC_MO_SOLVE)
         call tally(counts, SC_MO_SWEEP, n_sweep)
         if (capped) call tally(counts, SC_MO_CAP)
      end if
   end subroutine refresh_cas_conductances

   !---~---
   !   cas_conductances -- the one place that decides whether to re-solve the surface layer: a fresh
   ! solve when the bundle carries live MO inputs, else the bundle's own values. One rule keeps a
   ! tendency and the boundary flux charged against it in agreement (explicit_stage_bflux, RK45).
   !---~---
   pure subroutine cas_conductances(cas, cas_enthalpy, cas_mixr, g_atm_heat, g_atm_vapour, g_atm_co2, counts)
      type(cas_boundary_t),   intent(in)  :: cas
      real(wp),               intent(in)  :: cas_enthalpy, cas_mixr   ! [J/kg], [kg/kg] of dry air
      real(wp),               intent(out) :: g_atm_heat, g_atm_vapour, g_atm_co2
      type(solver_counts_t), optional, intent(inout) :: counts  ! the surface layer's solves and sweeps
      if (cas%mo_live) then
         call refresh_cas_conductances(cas, cas_enthalpy, cas_mixr, g_atm_heat, g_atm_vapour, g_atm_co2, counts)
      else
         g_atm_heat = cas%box%atm_conductance_enthalpy
         g_atm_vapour = cas%box%atm_conductance_vapor
         g_atm_co2 = cas%box%atm_conductance_co2
      end if
   end subroutine cas_conductances

   !---~---
   !   surface_derivs -- the CAS surface-block RHS (leaf/wood energy balance + the ground's surface
   ! exchange + the sources of the three CAS twins), side-effect-free. Every tissue's turbulent flux
   ! is linearized about the current tcas, and its net longwave is held over the step
   ! (docs/science/vegetation_energy_dynamics.md eqs. (1)-(2)); the twins' tendencies from these
   ! sources (docs/science/canopy_air_space_biophysics.md eq. (1)) are canopy_air_tendency's.
   !---~---
   pure subroutine surface_derivs(y, cas, tissue, veg_surface, ground, stack, t_ground, n, f, counts)
      type(surface_state_t),        intent(in)  :: y
      type(cas_boundary_t),         intent(in)  :: cas      ! CAS <-> atmosphere boundary (a stage may pass its own conductances)
      type(plant_energy_env_t),     intent(in)  :: tissue   ! per-cohort leaf/wood energy coefficients
      type(canopy_water_out_t),     intent(in)  :: veg_surface     ! the canopy's surface water
      type(surface_env_t),          intent(in)  :: ground   ! what the ground surface reads, the snow pack among it
      type(surface_stack_t),        intent(in)  :: stack    ! the ground surface's stack over the step (build_surface_stack)
      real(wp),               intent(in)  :: t_ground   ! [K] soil-top temperature at this evaluation (live, not frozen)
      integer(ik),            intent(in)  :: n
      !---~---
      !   Filled in place; the per-cohort arrays are allocated only when missing or resized, so a
      ! Newton solve that evaluates this many times on one record allocates them once.
      !---~---
      type(surface_tend_t),   intent(inout) :: f
      type(solver_counts_t), optional, intent(inout) :: counts  ! the solves' work (ed_numerics_diagnostics)

      real(wp)    :: tcas, qcas, qsat_c
      real(wp)    :: coh_h, coh_qw, coh_transp, coh_rnet, coh_surface_evap   ! the canopy's, into the canopy air
      type(surface_env_t) :: senv      ! the ground surface's surroundings at this evaluation
      integer(ik) :: k, n_sweep

      call canopy_tissue_part(y, cas, tissue, veg_surface, n, f, tcas, qcas, qsat_c, coh_h, coh_qw, coh_transp,       &
                              coh_surface_evap, coh_rnet, counts)

      !---~---
      !   The ground surface at this evaluation's canopy air and soil top, as the tissues' is at
      ! theirs: the step's stack and the bare soil (ed_surface).
      !---~---
      senv            = ground
      senv%can_temp   = tcas
      senv%can_shv    = qcas
      senv%rho_air    = cas%rho
      senv%cp_cas     = cas%cp
      senv%press      = cas%press
      senv%t_soil_top = t_ground
      call surface_stack_exchange(stack, senv, f%h_ground, f%le_ground, f%g_top, f%ground_rad, f%stores,            &
                                  f%stack_newton, f%stack_fallback, f%stack_sweep_cap, n_sweep)
      if (present(counts)) then
         call tally(counts, SC_STACK_SOLVE)
         call tally(counts, SC_STACK_NEWTON, f%stack_newton)
         call tally(counts, SC_STACK_FALLBACK, f%stack_fallback)
         call tally(counts, SC_STACK_SWEEP, n_sweep)
         call tally(counts, SC_STACK_SWEEP_CAP, f%stack_sweep_cap)
      end if

      f%src_enth   = coh_h + coh_qw + f%h_ground + f%le_ground
      f%src_vap    = coh_transp + coh_surface_evap + ground%soil_evap
      do k = N_SURFACE_STORE, 1_ik, -1_ik   ! the surface layers top down, the pack's then the porous layers'
         f%src_vap = f%src_vap + f%stores%vapour_out(k)
      end do
      f%coh_rnet   = coh_rnet
      f%h_canopy   = coh_h

      !---~---
      !   The condensation sink (dew, fog; ed_canopy_air_space), taken from the canopy air's vapour
      ! and, as the condensate's liquid enthalpy, from its enthalpy: on the mixing ratio's excess
      ! over saturation, the saturation the tissues saw as a mixing ratio.
      !---~---
      call cas_condensation(cas%box%dry_air_mass, y%cas_mixr, specific_humidity_to_mixing_ratio(qsat_c), tcas,   &
                            f%cond, f%cond_enth)
      f%src_vap  = f%src_vap  - f%cond
      f%src_enth = f%src_enth - f%cond_enth
   end subroutine surface_derivs

   !---~---
   !   The canopy air's box tendencies at one state, from a surface evaluation's sources there
   ! (surface_derivs'; the condensation is folded into them, so the box math is scheme-agnostic),
   ! by the shared box kernel, and the conductances to the atmosphere it used, which follow the
   ! live canopy-air state (cas_conductances). The explicit march's: ESDIRK2's stage commits its
   ! box from the Newton's solution instead (cas_box_commit).
   !---~---
   pure subroutine canopy_air_tendency(y, cas, surf_tend, d_enthalpy, d_mixr, d_co2, g_atm_heat, g_atm_vapour,    &
                                       g_atm_co2, counts)
      type(surface_state_t), intent(in)  :: y
      type(cas_boundary_t),  intent(in)  :: cas
      type(surface_tend_t),  intent(in)  :: surf_tend
      real(wp),              intent(out) :: d_enthalpy, d_mixr, d_co2   ! [J/kg/s], [kg/kg/s] per kg of dry air, [umol/mol/s]
      real(wp),              intent(out) :: g_atm_heat, g_atm_vapour, g_atm_co2   ! the conductances used
      type(solver_counts_t), optional, intent(inout) :: counts  ! the surface layer's re-solve (ed_numerics_diagnostics)
      type(cas_env_t) :: cas_env
      cas_env = cas%box
      cas_env%surface_enthalpy_source = surf_tend%src_enth
      cas_env%surface_vapor_source    = surf_tend%src_vap
      cas_env%biotic_co2_source       = cas%nee_biotic
      call cas_conductances(cas, y%cas_enthalpy, y%cas_mixr, g_atm_heat, g_atm_vapour, g_atm_co2, counts)
      cas_env%atm_conductance_enthalpy = g_atm_heat
      cas_env%atm_conductance_vapor    = g_atm_vapour
      cas_env%atm_conductance_co2      = g_atm_co2
      call cas_box_time_deriv(y%cas_enthalpy, y%cas_mixr, y%cas_co2, cas_env, d_enthalpy, d_mixr, d_co2)
   end subroutine canopy_air_tendency

   !---~---
   !   The canopy's demand at one canopy-air state: each cohort's leaf energy balance, its
   ! transpiration and its surface water's evaporation, without the wood and the ground, which a
   ! leaf's balance does not read (surface_derivs is the leaves, the wood, the ground and the
   ! canopy air). Of the record it fills, the leaves' members are the result; each wood is left at
   ! its start-of-step temperature, exchanging nothing.
   !---~---
   pure subroutine canopy_demand(y, cas, tissue, veg_surface, n, f, counts)
      type(surface_state_t),    intent(in)    :: y
      type(cas_boundary_t),     intent(in)    :: cas
      type(plant_energy_env_t), intent(in)    :: tissue
      type(canopy_water_out_t), intent(in)    :: veg_surface
      integer(ik),              intent(in)    :: n
      type(surface_tend_t),     intent(inout) :: f
      type(solver_counts_t), optional, intent(inout) :: counts  ! the tissue sweep's work (ed_numerics_diagnostics)
      real(wp) :: tcas, qcas, qsat_c, coh_h, coh_qw, coh_transp, coh_surface_evap, coh_rnet
      call canopy_tissue_part(y, cas, tissue, veg_surface, n, f, tcas, qcas, qsat_c, coh_h, coh_qw, coh_transp,       &
                              coh_surface_evap, coh_rnet, counts, leaf_only=.true.)
   end subroutine canopy_demand

   !---~---
   !   Every cohort's wood and leaf at this canopy air (docs/science/vegetation_energy_dynamics.md);
   ! with canopy_water_on off, f_wet_c = 0 and the surface water's pathway vanishes. The surfaces
   ! read the canopy air's specific humidity, converted here from its mixing ratio at every
   ! evaluation. Returns the canopy air's temperature, specific humidity and saturation the
   ! tissues saw, and the canopy's sums.
   !---~---
   pure subroutine canopy_tissue_part(y, cas, tissue, veg_surface, n, f, tcas, qcas, qsat_c, coh_h, coh_qw,       &
                                      coh_transp, coh_surface_evap, coh_rnet, counts, leaf_only)
      type(surface_state_t),    intent(in)    :: y
      type(cas_boundary_t),     intent(in)    :: cas
      type(plant_energy_env_t), intent(in)    :: tissue
      type(canopy_water_out_t), intent(in)    :: veg_surface
      integer(ik),              intent(in)    :: n
      type(surface_tend_t),     intent(inout) :: f
      real(wp),                 intent(out)   :: tcas, qcas, qsat_c                    ! [K], [kg/kg], [kg/kg]
      real(wp),                 intent(out)   :: coh_h, coh_qw, coh_transp, coh_surface_evap, coh_rnet
      type(solver_counts_t), optional, intent(inout) :: counts
      logical,               optional, intent(in)    :: leaf_only   ! the leaves alone (canopy_tissue_energy)
      real(wp) :: dqdt, qsat_i, dqdt_i
      call ensure_surface_tend(f, n)
      tcas   = cas_enthalpy_to_temp(y%cas_enthalpy, y%cas_mixr)
      qcas   = mixing_ratio_to_specific_humidity(y%cas_mixr)
      call sat_specific_humidity_and_slope(tcas, cas%press, qsat_c, dqdt)
      !--- Over ice too, where some tissue's surface water is frozen.
      qsat_i = qsat_c
      dqdt_i = dqdt
      if (any(tissue%leaf_surf_fliq0(1:n) < 1.0_wp) .or. any(tissue%wood_surf_fliq0(1:n) < 1.0_wp)) then
         call sat_specific_humidity_and_slope(tcas, cas%press, qsat_i, dqdt_i, 0.0_wp)
      end if
      call canopy_tissue_energy(tissue, veg_surface, tcas, qcas, qsat_c, dqdt, qsat_i, dqdt_i, cas%rho, n,            &
                                f%leaf_temp, f%wood_temp, f%leaf_latent, f%wood_latent, f%transp_c,                  &
                                f%leaf_surface_evap, f%wood_surface_evap, coh_h, coh_qw, coh_transp, coh_surface_evap, &
                                coh_rnet, film_cut=f%film_cut, counts=counts, leaf_only=leaf_only)
   end subroutine canopy_tissue_part

   !---~---
   !   Allocate a surface-tendency record's per-cohort arrays for n cohorts, unless they are already
   ! allocated at that size: a Newton solve that evaluates many times on one record allocates once.
   !---~---
   pure subroutine ensure_surface_tend(f, n)
      type(surface_tend_t), intent(inout) :: f
      integer(ik),          intent(in)    :: n
      if (allocated(f%leaf_temp) .and. allocated(f%wood_temp) .and. allocated(f%transp_c) .and.   &
          allocated(f%leaf_surface_evap) .and. allocated(f%wood_surface_evap) .and.                &
          allocated(f%leaf_latent) .and. allocated(f%wood_latent)) then
         if (size(f%leaf_temp) == n .and. size(f%wood_temp) == n .and. size(f%transp_c) == n .and. &
             size(f%leaf_surface_evap) == n .and. size(f%wood_surface_evap) == n .and.             &
             size(f%leaf_latent) == n .and. size(f%wood_latent) == n) return
      end if
      if (allocated(f%leaf_latent))    deallocate(f%leaf_latent)
      if (allocated(f%wood_latent))    deallocate(f%wood_latent)
      if (allocated(f%leaf_temp))      deallocate(f%leaf_temp)
      if (allocated(f%wood_temp))      deallocate(f%wood_temp)
      if (allocated(f%transp_c))       deallocate(f%transp_c)
      if (allocated(f%leaf_surface_evap)) deallocate(f%leaf_surface_evap)
      if (allocated(f%wood_surface_evap)) deallocate(f%wood_surface_evap)
      allocate(f%leaf_temp(n), f%wood_temp(n), f%transp_c(n), f%leaf_surface_evap(n), f%wood_surface_evap(n))
      allocate(f%leaf_latent(n), f%wood_latent(n))
   end subroutine ensure_surface_tend

   !---~---
   !   canopy_air_bflux -- the boundary-flux rates of one stage that belong to the canopy air and the
   ! surface block: the canopy air's three boxes (the surface's source and the exchange with the
   ! atmosphere at the stage's conductances and the canopy air state it charges, cas_enthalpy,
   ! cas_mixr and cas_co2), the condensate, the surface stores' work and exchange, the surface
   ! water's evaporation and dew, the sensible heat, the reported H and LE, the enthalpy the
   ! exported vapour carries, and the net radiation.
   ! The two schemes' stages share it (backward_euler_stage and explicit_stage_bflux) and each adds
   ! its own soil-heat terms, the bottom face and the drainage. whole_enth_out is the exchange with
   ! the atmosphere only; a stage adds the drainage's enthalpy. Soil water is the network's, booked
   ! once per step by close_ledgers, so the per-stage soil-water amounts and the whole-column
   ! water in are zero.
   !---~---
   pure subroutine canopy_air_bflux(frozen, surf_tend, n, g_atm_heat, g_atm_vapour, g_atm_co2, cas_enthalpy, cas_mixr,    &
                                    cas_co2, bf)
      type(frozen_t),        intent(in)    :: frozen
      type(surface_tend_t),  intent(in)    :: surf_tend      ! the stage's surface tendencies
      integer(ik),           intent(in)    :: n              ! number of cohorts
      real(wp),              intent(in)    :: g_atm_heat, g_atm_vapour, g_atm_co2   ! the conductances the stage used
      real(wp),              intent(in)    :: cas_enthalpy, cas_mixr, cas_co2        ! the canopy air the exchange is charged at
      type(stage_bflux_t),   intent(inout) :: bf
      type(cas_env_t) :: box   ! the canopy air's box at the stage's conductances
      bf%cas_enth_in   = surf_tend%src_enth + g_atm_heat*frozen%cas%box%atm_enthalpy
      bf%cas_enth_out  = g_atm_heat*cas_enthalpy
      bf%cas_vap_in    = surf_tend%src_vap  + g_atm_vapour*frozen%cas%box%atm_mixing_ratio
      bf%cas_vap_out   = g_atm_vapour*cas_mixr
      bf%cas_co2_in    = frozen%cas%nee_biotic + g_atm_co2*frozen%cas%box%atm_co2
      bf%cas_co2_out   = g_atm_co2*cas_co2
      bf%soil_wat_in   = 0.0_wp
      bf%soil_wat_out  = 0.0_wp
      bf%whole_enth_out = g_atm_heat*(cas_enthalpy - frozen%cas%box%atm_enthalpy)
      bf%whole_wat_in  = 0.0_wp
      bf%whole_cond    = surf_tend%cond                  ! put in the water layer, not lost
      bf%whole_cond_enth = surf_tend%cond_enth           ! exactly what surface_derivs debited from the CAS
      bf%stores        = surf_tend%stores
      bf%stack_newton   = surf_tend%stack_newton
      bf%stack_fallback = surf_tend%stack_fallback
      bf%stack_sweep_cap = surf_tend%stack_sweep_cap
      bf%veg_surface_evap = sum(surf_tend%leaf_surface_evap(1:n)) + sum(surf_tend%wood_surface_evap(1:n))
      bf%leaf_dew      = -sum(min(surf_tend%leaf_surface_evap(1:n), 0.0_wp))
      bf%film_cut      = surf_tend%film_cut
      bf%h_canopy      = surf_tend%h_canopy
      bf%h_ground      = surf_tend%h_ground
      !---~---
      !   The reported H against theta_atm (T at zref), the ledger's basis, the net vapour export and
      ! the enthalpy it carries (cas_atm_export; docs/science/canopy_air_space_biophysics.md eq. (1a)).
      !---~---
      box = frozen%cas%box
      box%atm_conductance_enthalpy = g_atm_heat
      box%atm_conductance_vapor    = g_atm_vapour
      call cas_atm_export(box, cas_enthalpy_to_temp(cas_enthalpy, cas_mixr), cas_mixr, frozen%cas%env%theta_atm,   &
                          bf%atm_heat_out, bf%atm_vap_out, bf%atm_vap_enth_out)
      bf%rad_net       = surf_tend%coh_rnet + surf_tend%ground_rad
   end subroutine canopy_air_bflux

   !---~---
   !   march_derivs -- the whole-column RHS an RK45 stage evaluates; commits nothing. Diagnoses the
   ! soil-top temperature from the state, runs the surface block, and assembles the soil-heat, soil-
   ! water and plant-water-mass tendencies. Water moves at the soil-plant water network's time-mean
   ! rates and the leaves transpire what the network gave them, so every stage sees the same water
   ! (docs/science/soil_plant_water.md §4, docs/science/numerical_scheme.md §5b).
   !---~---
   pure subroutine march_derivs(y, frozen, site, n, nsl, f, sf_out, counts)
      type(march_state_t),  intent(in)  :: y
      type(frozen_t), intent(in)  :: frozen
      type(site_surface_t),  intent(in)  :: site
      integer(ik),           intent(in)  :: n      ! number of cohorts
      integer(ik),           intent(in)  :: nsl    ! number of active soil layers
      type(march_tend_t),   intent(out) :: f
      !---~---
      !   This stage's own surface tendencies, for RK45's whole-column boundary-flux ledger (as
      ! backward_euler_stage's surf_tend serves ESDIRK2's).
      !---~---
      type(surface_tend_t),  intent(out), optional :: sf_out
      type(solver_counts_t), intent(inout), optional :: counts   ! the solves' work (ed_numerics_diagnostics)

      type(surface_state_t)      :: y_stage
      type(surface_tend_t)       :: surf_tend
      type(soil_state_t)        :: soil
      type(soil_heat_env_t)     :: eforc
      real(wp)                   :: t_ground, fliq1, transp_i, e_drain, water_heat(nsl)
      integer(ik)                :: i

      allocate(f%d_leaf_water_mass(n), f%d_wood_water_mass(n), f%leaf_temp(n))
      allocate(f%d_leaf_surf_water(n), f%d_wood_surf_water(n))

      !--- The soil-top temperature from the current state, for the ground's surface exchange.
      call porous_layer_temp(y%soil_energy(1), y%theta(1), site%soil_profile%dry_heat_capacity(1),                &
                           site%soil_profile%layer_curve(1), t_ground, fliq1, first_temp=frozen%hydrology%soil_temp0(1))

      !--- 1. Surface block (leaf + ground + CAS twins).
      y_stage%cas_enthalpy = y%cas_enthalpy
      y_stage%cas_mixr = y%cas_mixr
      y_stage%cas_co2 = y%cas_co2
      call surface_derivs(y_stage, frozen%cas, frozen%tissue, frozen%veg_surface, frozen%ground, frozen%stack,   &
                          t_ground, n, surf_tend, counts)
      call canopy_air_tendency(y_stage, frozen%cas, surf_tend, f%d_cas_enthalpy, f%d_cas_mixr, f%d_cas_co2,        &
                               f%g_atm_heat, f%g_atm_vapour, f%g_atm_co2, counts)
      f%g_top = surf_tend%g_top
      f%leaf_temp(1:n) = surf_tend%leaf_temp(1:n)

      !---~---
      !   2. Soil water at the network's steady rate, which any consistent tableau integrates
      ! exactly, so RK45's theta ends where the network's does; so does drainage.
      !---~---
      f%dtheta_dt(1:nsl) = frozen%hydrology%theta_rate(1:nsl)
      f%drainage_rate    = frozen%hydrology%drainage

      !---~---
      !   3. Soil heat: g_top from the surface, the heat of the water crossing the soil's top
      ! included, and the enthalpy of the network's flows below it, the numbers the ESDIRK2 stage
      ! uses (docs/science/numerical_scheme.md §5b, soil_plant_water.md §5). The leaf pays its
      ! transpiration's full vapour enthalpy in surface_derivs.
      !---~---
      soil%energy(1:nsl) = y%soil_energy(1:nsl)
      soil%temp(1:nsl)   = frozen%hydrology%soil_temp0(1:nsl)   ! where its phase inversions start
      call set_soil_heat_env(nsl, surf_tend%g_top, y%theta, frozen%roots%root_heat,                              &
                             frozen%hydrology%w_flux_frozen, f%drainage_rate, frozen%hydrology%soil_temp0(nsl), eforc,      &
                             water_heat, e_drain)
      call soil_energy_time_deriv(soil, eforc, site%soil_profile, site%soil,   &
                                  f%dedt, bottom_face=f%g_bottom)

      !---~---
      !   4. Plant water mass per plant: the network's sapflow and uptake in, and out the
      ! transpiration this stage charged the canopy air, the network's own when the stages hold it.
      !---~---
      do i = 1_ik, n
         transp_i = surf_tend%transp_c(i) / max(frozen%plant%nplant(i), tiny_num)
         f%d_leaf_water_mass(i) = frozen%plant%sapflow_frozen(i) - transp_i
         f%d_wood_water_mass(i) = frozen%plant%uptake_frozen(i)  - frozen%plant%sapflow_frozen(i)
      end do

      !---~---
      !   5. Canopy surface water: frozen interception in, per-stage surface-water evaporation
      ! out, both per m2 of ground. Zero with canopy_water_on off.
      !---~---
      f%d_leaf_surf_water(1:n) = frozen%veg_surface%intercept_leaf(1:n) - surf_tend%leaf_surface_evap(1:n)
      f%d_wood_surf_water(1:n) = frozen%veg_surface%intercept_wood(1:n) - surf_tend%wood_surface_evap(1:n)
      if (present(sf_out)) sf_out = surf_tend
   end subroutine march_derivs

   !---~---
   !   The soil-plant water network (docs/science/soil_plant_water.md §1-§2): the pond, the
   ! soil layers, and each cohort's wood and leaves. The stores' curves and the paths'
   ! flows are the process libraries'; these join them.
   !---~---

end module ed_fast_integ_derivs
