! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_fast_integ_esdirk2 -- the default fast-loop scheme, an L-stable two-stage ESDIRK2
! with the ARS(2,2,2) tableau (config name "esdirk2"; its explicit part is empty, so it is
! not an IMEX scheme): esdirk2_step is one step with its embedded error and its b-weighted
! boundary-flux amounts. The stepper marches it (docs/science/numerical_scheme.md §3
! `esdirk2`, eqs. (1)-(2), §5b).
!---~---
module ed_fast_integ_esdirk2
   use ed_kinds, only : wp, ik
   use ed_numerics_diagnostics, only : solver_counts_t
   use ed_site_state_vars, only : site_surface_t
   use ed_fast_integ_types, only : frozen_t
   use ed_fast_integ_march, only : march_state_t, stage_bflux_t, boundary_flux_t, error_control_t, &
                                   esdirk2_stages_t, state_init, state_extrap, state_err_diff, &
                                   bflux_bweight, cas_extrapolate
   use ed_fast_integ_stage,          only : backward_euler_stage, advance_plant_water, &
                                            advance_surf_water_full
   implicit none
   private

   public :: esdirk2_step

contains

   !---~---
   !   esdirk2_step -- one ESDIRK2 step, docs/science/numerical_scheme.md eqs. (1)-(2): the
   ! ARS(2,2,2) tableau (Ascher, Ruuth & Spiteri 1997), two backward-Euler stages over gamma*dt
   ! (backward_euler_stage), stiffly accurate, so Y3 is the step. Soil water moves at the
   ! network's rate in the stages; plant water and the surface water are advanced once over dt on
   ! the stages' b-weighted fluxes, so neither adds to the embedded error y_err. Both stages' Newton
   ! solves reuse the source slopes the stage storage carries (stages%slopes).
   !---~---
   subroutine esdirk2_step(y, frozen, site, ec, n, nsl, dt, y_out, y_err, stages, bf, clamp_n, counts)
      type(march_state_t),  intent(in)  :: y
      type(frozen_t), intent(in)  :: frozen
      type(site_surface_t),  intent(in)  :: site
      type(error_control_t), intent(in)  :: ec     ! its budget stop (backward_euler_stage)
      integer(ik),           intent(in)  :: n, nsl
      real(wp),              intent(in)  :: dt
      type(march_state_t),  intent(inout) :: y_out, y_err   ! filled in place
      type(esdirk2_stages_t),    intent(inout) :: stages    ! this thread's stage storage and source slopes
      type(boundary_flux_t), optional, intent(out) :: bf   ! b-weighted boundary-flux AMOUNTS over dt (ledger)
      !--- Stage-clamp count (the report's WORK_CLAMP_STAGE): the stage-3 evaluations with no extrapolation to form.
      integer(ik), optional, intent(inout) :: clamp_n
      type(solver_counts_t), optional, intent(inout) :: counts  ! the stages' solves (ed_numerics_diagnostics)
      real(wp), parameter :: GAMMA = 0.2928932188134524_wp   ! 1 - 1/sqrt(2)
      real(wp), parameter :: BETA  = 2.4142135623730951_wp   ! (1-gamma)/gamma = 1 + sqrt(2)
      type(stage_bflux_t)   :: bf2, bf3
      real(wp)              :: enth_e, mixr_e   ! [J/kg], [kg/kg] of dry air: the canopy air stage 3 is evaluated from
      real(wp)              :: transp_bw(n)
      real(wp)              :: leaf_surface_evap_bw(n), wood_surface_evap_bw(n)
      associate (Y2 => stages%y2, base3 => stages%base3, Y3 => stages%y3, sf2 => stages%sf2, sf3 => stages%sf3)
         !--- Stage 2: a gamma*dt backward-Euler stage from y_n.
         call backward_euler_stage(y, frozen, site, ec, n, nsl, GAMMA*dt, stages%slopes, Y2, sf2, bf=bf2,           &
                                   counts=counts)
         !---~---
         !   Stage 3 from the extrapolated base. Extrapolating by BETA in a straight line can carry the
         ! canopy-air enthalpy to a temperature where qsat overflows, and a stiff sink (frost on a thin,
         ! cold snow layer) its mixing ratio below dry, so the stage is evaluated at the canopy air
         ! extrapolated in the logarithm of mixing ratio and temperature (cas_extrapolate), which stays
         ! positive. Its stores still start from the base itself, which is no state the march passes
         ! through, so the stage's fluxes account for the whole step's change and the ledgers close.
         ! Soil water needs no such care: it moves at a steady rate, so the base stays between its ends.
         !---~---
         call state_extrap(y, BETA, Y2, n, nsl, base3)
         call cas_extrapolate(y, Y2, BETA, enth_e, mixr_e, nfall=clamp_n)
         call backward_euler_stage(base3, frozen, site, ec, n, nsl, GAMMA*dt, stages%slopes, Y3, sf3, bf=bf3,     &
                                   eval_enthalpy=enth_e, eval_mixr=mixr_e, counts=counts)
         call state_init(Y3, n, nsl, y_out)
         !---~---
         !   Plant water over the full dt at the network's rates, debited the same b-weighted
         ! transpiration the canopy air's vapour balance was credited.
         !---~---
         transp_bw(1:n) = (1.0_wp - GAMMA)*sf2%transp_c(1:n) + GAMMA*sf3%transp_c(1:n)
         call advance_plant_water(y, frozen, n, dt, transp_bw, y_out)
         !--- The surface water the same way (a no-op with canopy_water_on off).
         leaf_surface_evap_bw(1:n) = (1.0_wp - GAMMA)*sf2%leaf_surface_evap(1:n) + GAMMA*sf3%leaf_surface_evap(1:n)
         wood_surface_evap_bw(1:n) = (1.0_wp - GAMMA)*sf2%wood_surface_evap(1:n) + GAMMA*sf3%wood_surface_evap(1:n)
         call advance_surf_water_full(y, frozen, n, dt, leaf_surface_evap_bw, wood_surface_evap_bw, y_out)
         !--- Embedded first-order error, eq. (2).
         call state_err_diff(Y3, base3, Y2, y, n, nsl, y_err)
         !--- b-weighted boundary-flux amounts, b = (0, 1-gamma, gamma), which telescope exactly.
         if (present(bf)) then
            call bflux_bweight(bf, bf2, bf3, dt, GAMMA)
            !--- ...the tissue-temperature time integrals the tissues' energy is committed from.
            allocate(bf%tissue_leaf_int(n), bf%tissue_wood_int(n))
            bf%tissue_leaf_int(1:n) = dt * ((1.0_wp - GAMMA)*sf2%leaf_temp(1:n) + GAMMA*sf3%leaf_temp(1:n))
            bf%tissue_wood_int(1:n) = dt * ((1.0_wp - GAMMA)*sf2%wood_temp(1:n) + GAMMA*sf3%wood_temp(1:n))
            allocate(bf%tissue_leaf_latent(n), bf%tissue_wood_latent(n))
            bf%tissue_leaf_latent(1:n) = dt * ((1.0_wp - GAMMA)*sf2%leaf_latent(1:n) + GAMMA*sf3%leaf_latent(1:n))
            bf%tissue_wood_latent(1:n) = dt * ((1.0_wp - GAMMA)*sf2%wood_latent(1:n) + GAMMA*sf3%wood_latent(1:n))
            !--- ...and each cohort's transpiration, the transp_bw the leaf water was debited.
            allocate(bf%transp_coh(n))
            bf%transp_coh(1:n) = dt * transp_bw(1:n)
         end if
      end associate
   end subroutine esdirk2_step

end module ed_fast_integ_esdirk2
