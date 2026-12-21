! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_fast_integ_stage -- one ESDIRK2 stage of the fast loop (docs/science/numerical_scheme.md §3
! `esdirk2`, eq. (1)): the canopy air solved against the leaf, wood and ground temperatures by a
! small Newton whose Jacobian is the box's own terms less the surface's source slopes, taken by
! forward differences and reused over a patch's day. backward_euler_stage is the stage,
! newton_surface_solve its inner solve, surface_source_slopes and surface_jacobian the Jacobian's
! two parts, cas_box_commit the box commit; advance_plant_water and advance_surf_water_full move
! plant and surface water once per step. The soil-plant water network's step is
! ed_fast_integ_water's.
!---~---
module ed_fast_integ_stage
   use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
   use ed_kinds,                 only : wp, ik
   use ed_numerics_diagnostics,  only : solver_counts_t, tally, SC_CAS_SOLVE, SC_CAS_NEWTON, SC_CAS_EVAL,         &
                                        SC_CAS_UNCONVERGED, SC_SOIL_HEAT_SOLVE, SC_SOIL_HEAT_NEWTON,             &
                                        SC_SOIL_HEAT_EVAL, SC_SOIL_HEAT_UNCONVERGED, SC_PHASE_INVERSION
   use ed_constants,             only : tiny_num, cp_vap, tsupercool_vap
   use ed_soil_heat,             only : soil_heat_env_t, soil_heat_out_t, soil_energy_step_implicit, &
                                        set_soil_heat_env
   use ed_ground_surface_lib,    only : porous_layer_temp
   use ed_patch_state_vars,      only : soil_state_t
   use ed_fast_integ_derivs,     only : surface_derivs, cas_conductances, canopy_air_bflux
   use ed_canopy_air_space,      only : cas_box_step_implicit, cas_env_t
   use ed_fast_integ_types,      only : frozen_t
   use ed_fast_integ_march,      only : march_state_t, surface_state_t, cas_boundary_t, surface_tend_t, &
                                        stage_bflux_t, error_control_t, state_init, surface_source_slopes_t, &
                                        tol_set_t, GRP_ENTH, GRP_MIXR
   use ed_site_state_vars,       only : site_surface_t
   use ed_therm_lib,             only : cas_heat_capacity
   use ed_numerics,              only : sufficient_decrease, fraction_to_boundary
   implicit none
   private

   public :: backward_euler_stage, advance_plant_water, advance_surf_water_full, newton_surface_solve
   public :: surface_source_slopes, surface_jacobian, surface_residual_scaled, surface_residual_merit
   public :: surface_tolerances
   public :: SURFACE_NEWTON_MAX

   !---~---
   !   The canopy-air Newton (newton_surface_solve). A stage's balance counts as solved when its
   ! enthalpy and vapour residuals, as changes of the canopy air's enthalpy and mixing ratio over
   ! the stage, are within SURFACE_TOL_SHARE of the march's error tolerance for each, atol + rtol |y|
   ! (docs/science/numerical_scheme.md eq. (3)): the error the solve leaves is then a tenth of the
   ! error the step is allowed, the share implicit integrators commonly hold their Newton to, and
   ! tightening the march tightens the solve. The box commit closes the budgets whatever the
   ! residual. A solve takes fresh source slopes at most
   ! SURFACE_NEWTON_MAX times, once more when its last step was on held ones; it halves a step at
   ! most SURFACE_LS_MAX times and stops at SURFACE_FEVAL_MAX evaluations of the surface, which also
   ! bounds its steps on held slopes.
   !---~---
   real(wp),    parameter :: SURFACE_TOL_SHARE = 0.1_wp
   integer(ik), parameter :: SURFACE_NEWTON_MAX = 4_ik
   integer(ik), parameter :: SURFACE_LS_MAX     = 6_ik
   integer(ik), parameter :: SURFACE_FEVAL_MAX  = 24_ik
   !---~---
   !   [-] The most of its way to zero a canopy-air Newton step may take the canopy air's mixing ratio
   ! or its absolute temperature (fraction to the boundary, as STEP_MAX_SHARE in the water
   ! network's Newton), so every trial the line search evaluates is a state the canopy air can
   ! hold.
   !---~---
   real(wp),    parameter :: SURFACE_STEP_MAX_SHARE = 0.9_wp
   !---~---
   !   Held source slopes are taken afresh after a step on them that converges poorly: one whose
   ! line search had to shorten it, or one that cut the scaled residual by less than
   ! SLOPES_MIN_FALL. Slopes taken at the iterate cut it by far more than that near the solution,
   ! so a smaller fall says the held ones no longer describe the surface.
   !---~---
   real(wp),    parameter :: SLOPES_MIN_FALL = 4.0_wp

contains

   !---~---
   !   backward_euler_stage -- one backward-Euler stage Y = base + dt*f(Y) of the stiff
   ! block (each ESDIRK2 stage, dt = gamma*h, is one call): the CAS twins, implicit in the
   ! atmospheric exchange through the coupled 2x2 Newton, and soil heat (implicit,
   ! Thomas). Soil water moves at the water network's steady rate; plant water is passed
   ! through and advanced once (advance_plant_water). The base y is where the stage's stores
   ! start; ESDIRK2's extrapolated base is evaluated at the canopy air eval_enthalpy, eval_mixr
   ! instead (cas_extrapolate): the conductances to the
   ! atmosphere and the Newton's first iterate, while the stores still start from y, so the
   ! stage's fluxes account for all of its change.
   !---~---
   subroutine backward_euler_stage(y, frozen, site, ec, n, nsl, dt, slopes, y_out, surf_tend, bf,             &
                                   eval_enthalpy, eval_mixr, counts)
      type(march_state_t),  intent(in)  :: y
      type(frozen_t), intent(in)  :: frozen
      type(site_surface_t),  intent(in)  :: site
      type(error_control_t), intent(in)  :: ec     ! its budget stop ([fast].debug_error)
      integer(ik),           intent(in)  :: n, nsl
      real(wp),              intent(in)  :: dt
      type(surface_source_slopes_t), intent(inout) :: slopes   ! the Newton's source slopes, reused and refreshed
      !---~---
      !   The stage's state and its own surface tendencies, the ones its CAS source and bf used; the
      ! caller b-weights transp_c into the plant water, so the leaves' water debit and the canopy
      ! air's vapour credit agree (docs/science/numerical_scheme.md §5a). Both filled in place.
      !---~---
      type(march_state_t),  intent(inout) :: y_out
      type(surface_tend_t),  intent(inout) :: surf_tend
      type(stage_bflux_t), optional, intent(out) :: bf  ! per-stage boundary-flux rates for the ESDIRK2 ledger
      real(wp),            optional, intent(in)  :: eval_enthalpy, eval_mixr   ! [J/kg], [kg/kg] of dry air (default y's)
      type(solver_counts_t), optional, intent(inout) :: counts  ! the stage's solves (ed_numerics_diagnostics)

      type(cas_boundary_t)       :: cas_stage   ! the CAS boundary with this stage's conductances
      type(soil_state_t) :: se
      type(soil_heat_env_t)     :: eforc
      type(soil_heat_out_t)        :: eflux
      real(wp)    :: t_ground, fliq1, dry_air_mass, g_atm_heat, g_atm_vapour, g_atm_co2
      real(wp)    :: enth1, mixr1, e_drain, water_heat(nsl)
      real(wp)    :: co21, enth_newton, mixr_newton
      real(wp)    :: enth_e, mixr_e   ! [J/kg], [kg/kg] of dry air: the canopy air the stage is evaluated from
      integer(ik) :: newton_steps
      integer(ik) :: singular_steps
      integer(ik) :: n_feval, n_eval, n_inversion   ! the work counts' surface and soil column evaluations
      logical     :: converged, soil_heat_open

      call state_init(y, n, nsl, y_out)
      enth_e = y%cas_enthalpy
      mixr_e  = y%cas_mixr
      if (present(eval_enthalpy)) enth_e = eval_enthalpy
      if (present(eval_mixr))      mixr_e  = eval_mixr

      !--- diagnose the soil-top temperature so the ground's surface exchange sees the current state.
      call porous_layer_temp(y%soil_energy(1), y%theta(1), site%soil_profile%dry_heat_capacity(1),                &
                           site%soil_profile%layer_curve(1), t_ground, fliq1, first_temp=frozen%hydrology%soil_temp0(1))

      dry_air_mass = frozen%cas%box%dry_air_mass
      cas_stage = frozen%cas              ! plain scalars: a cheap copy, overridden with this stage's conductances below

      !---~---
      !   Re-solve the surface layer at this stage's canopy-air state, so the stage pays for the
      ! ventilation its own temperature earns (docs/science/numerical_scheme.md §2); the box commit,
      ! the Newton and the ledger all read these values. cas_stage carries them with mo_live cleared,
      ! so surface_derivs does not re-solve on each Newton residual evaluation.
      !---~---
      call cas_conductances(frozen%cas, enth_e, mixr_e, g_atm_heat, g_atm_vapour, g_atm_co2, counts)
      cas_stage%box%atm_conductance_enthalpy = g_atm_heat
      cas_stage%box%atm_conductance_vapor = g_atm_vapour
      cas_stage%box%atm_conductance_co2 = g_atm_co2
      cas_stage%mo_live = .false.

      !---~---
      !   The coupled 2x2 Newton for the leaves and the canopy air; its final surf_tend drives the box
      ! commit and the soil sinks, one flux per interface. Its solution and step count are the
      ! tests'; the box commit reads surf_tend.
      !---~---
      call newton_surface_solve(y, cas_stage, frozen, t_ground, n, dt, dry_air_mass, g_atm_heat, g_atm_vapour, &
                                ec%tols, slopes, surf_tend, enth_newton, mixr_newton, newton_steps, converged, &
                                first_enthalpy=enth_e, first_mixr=mixr_e, singular_steps=singular_steps,       &
                                n_feval=n_feval, counts=counts)
      call tally(counts, SC_CAS_SOLVE)
      call tally(counts, SC_CAS_NEWTON, newton_steps)
      call tally(counts, SC_CAS_EVAL, n_feval)
      if (.not. converged) call tally(counts, SC_CAS_UNCONVERGED)
      !---~---
      !   One box commit for all three twins, in flux form, so the budgets close for any surf_tend:
      ! CO2 rides the same box as enthalpy and vapour.
      !---~---
      call cas_box_commit(y%cas_enthalpy, y%cas_mixr, y%cas_co2, surf_tend, cas_stage, dt, enth1, mixr1, co21)
      y_out%cas_enthalpy = enth1
      y_out%cas_mixr      = mixr1
      y_out%cas_co2      = co21

      !--- Soil heat: implicit backward Euler, Thomas solve.
      se%energy(1:nsl) = y%soil_energy(1:nsl)
      se%temp(1:nsl)   = frozen%hydrology%soil_temp0(1:nsl)   ! where its phase inversions start
      !---~---
      !   The enthalpy of the water the network moved: across the soil's top in g_top, the ground
      ! surface's stack having valued it at its giver's temperature; across the faces below at its
      ! time-mean flows; out with root uptake at each layer's start-of-step temperature (what the
      ! wood was credited), and out with drainage (docs/science/soil_plant_water.md §5). The leaf
      ! pays its transpiration's full vapour enthalpy in surface_derivs.
      !---~---
      call set_soil_heat_env(nsl, surf_tend%g_top, y%theta, frozen%roots%root_heat,                              &
                             frozen%hydrology%w_flux_frozen, frozen%hydrology%drainage, frozen%hydrology%soil_temp0(nsl),    &
                             eforc, water_heat, e_drain)
      call soil_energy_step_implicit(se, eforc, site%soil_profile, site%soil, dt, eflux, n_eval, n_inversion)
      soil_heat_open = .not. eflux%converged
      call tally(counts, SC_SOIL_HEAT_SOLVE)
      call tally(counts, SC_SOIL_HEAT_NEWTON, eflux%iterations)
      call tally(counts, SC_SOIL_HEAT_EVAL, n_eval)
      call tally(counts, SC_PHASE_INVERSION, n_inversion)
      if (soil_heat_open) call tally(counts, SC_SOIL_HEAT_UNCONVERGED)
      !---~---
      !   [fast].debug_error stops the run when the soil heat's own budget misses by more than
      ! soil_energy_budget_atol [K] of the column's heat capacity.
      !---~---
      if (ec%debug_error) then
         if (.not. ieee_is_finite(eflux%energy_resid)) error stop 'soil heat step: energy budget residual is not a number'
         if (abs(eflux%energy_resid) > ec%soil_energy_budget_atol * eflux%heat_capacity)                       &
            error stop 'soil heat step: energy budget did not close'
      end if
      y_out%soil_energy(1:nsl) = se%energy(1:nsl)

      !---~---
      !   Soil water is the network's, its end-of-step theta committed once by update_dynamic_state
      ! (docs/science/numerical_scheme.md §5b). The stages move theta at its steady rate, so each
      ! layer holds the water whose enthalpy the faces brought in; a steady rate is integrated exactly
      ! and adds nothing to the error estimate.
      !---~---
      y_out%theta(1:nsl) = y%theta(1:nsl) + dt * frozen%hydrology%theta_rate(1:nsl)

      !--- Plant water mass is passed through (advance_plant_water advances it).
      y_out%leaf_water_mass(1:n) = y%leaf_water_mass(1:n)
      y_out%wood_water_mass(1:n) = y%wood_water_mass(1:n)

      !---~---
      !   This stage's boundary-flux rates for the ledger, all at the committed state, so the amounts
      ! esdirk2_step and adaptive_march b-weight and accumulate telescope to closure.
      !---~---
      if (present(bf)) then
         call canopy_air_bflux(frozen, surf_tend, n, g_atm_heat, g_atm_vapour, g_atm_co2, enth1, mixr1, y_out%cas_co2, bf)
         !---~---
         !   The bottom face the soil solve committed (zero on the adiabatic base, the conduction
         ! to deep_temp under the Dirichlet anchor), + into the column, crosses both the soil's and
         ! the column's book, and is reported as it is.
         !---~---
         bf%heat_bottom  = -eflux%bottom_heat
         bf%soil_enth_in = surf_tend%g_top + bf%heat_bottom
         bf%soil_enth_out= sum(water_heat(1:nsl)) + e_drain
         !---~---
         !   ground_rad is the tiles' radiation, cover-weighted (rnet_soil when bare). The water the
         ! network moves and the uptake carry enthalpy between tracked stores and cancel; rain and
         ! runoff are added once at the outer level (docs/science/numerical_scheme.md §5b). So the
         ! column takes in the net radiation and the bottom face's heat, and nothing else, which
         ! close_ledgers checks.
         !---~---
         bf%whole_enth_in = bf%rad_net + bf%heat_bottom
         bf%drain_enth_out = e_drain
         bf%whole_enth_out = bf%whole_enth_out + e_drain
         bf%stage_unconverged = 0_ik
         if (.not. converged) bf%stage_unconverged = 1_ik
         bf%stage_singular = 0_ik
         if (singular_steps > 0_ik) bf%stage_singular = 1_ik
         bf%soil_heat_unconverged = 0_ik
         if (soil_heat_open) bf%soil_heat_unconverged = 1_ik
      end if
   end subroutine backward_euler_stage

   !---~---
   !   newton_surface_solve -- a direct 2x2 Newton solve of the coupled backward-Euler canopy-air block
   ! {R_H, R_W} = 0 in (cas_enthalpy, cas_mixr), whose surface sources depend on both through tcas,
   ! qcas and qsat; robust near saturation, where a leaf <-> CAS Picard iteration is not. The
   ! Jacobian (surface_jacobian) is the box's own terms, exact at every stage, less the surface's
   ! source slopes (surface_source_slopes), which capture the strong VPD self-limiting d src_vap/dr.
   ! The slopes change slowly over a patch's day, so a solve steps on the set it is handed and takes
   ! one afresh at the iterate only when none is held or a step on the held set converges poorly
   ! (docs/science/numerical_scheme.md §3, "The stage Newton"). A singular-Jacobian fallback, a
   ! line search and an evaluation cap; it never stops the run. Returns surf_tend at the solution,
   ! from which backward_euler_stage commits the box, the solution itself, the steps taken and
   ! whether it converged. The balance's stores start from y; its first iterate is y's canopy air,
   ! or first_enthalpy, first_mixr when given (the extrapolated base's, in the logarithm).
   !---~---
   subroutine newton_surface_solve(y, cas, frozen, t_ground, n, dt, dry_air_mass, g_atm_heat, g_atm_vapour, tols, &
                                   slopes, surf_tend, cas_enthalpy, cas_mixr, steps, ok, first_enthalpy, first_mixr,   &
                                   singular_steps, n_feval, counts)
      type(march_state_t),   intent(in)    :: y
      type(cas_boundary_t),   intent(in)    :: cas      ! the stage's CAS boundary (its own conductances)
      type(frozen_t),  intent(in)    :: frozen   ! tissue / veg_surface / ground / snow for surface_derivs
      real(wp),               intent(in)    :: t_ground
      integer(ik),            intent(in)    :: n
      real(wp),               intent(in)    :: dt, dry_air_mass, g_atm_heat, g_atm_vapour
      type(tol_set_t),        intent(in)    :: tols     ! the march's error tolerances, of which the solve takes a share
      type(surface_source_slopes_t), intent(inout) :: slopes   ! reused when held, taken afresh here when not
      type(surface_tend_t),   intent(inout) :: surf_tend   ! the evaluation at the solution, on return
      real(wp),               intent(out)   :: cas_enthalpy, cas_mixr   ! [J/kg], [kg/kg] of dry air: the solution
      integer(ik),            intent(out)   :: steps      ! the Newton steps taken
      logical,                intent(out)   :: ok         ! the balance is solved
      real(wp),     optional, intent(in)    :: first_enthalpy, first_mixr   ! [J/kg], [kg/kg] of dry air: the first iterate
      integer(ik),  optional, intent(out)   :: singular_steps   ! the steps that took the damped-diagonal fallback
      integer(ik),  optional, intent(out)   :: n_feval          ! the surface evaluations, the slopes' probes included
      type(solver_counts_t), optional, intent(inout) :: counts  ! the evaluations' own work (ed_numerics_diagnostics)

      type(surface_state_t) :: y_stage
      real(wp)    :: H0, r0, Hk, rk, R_H, R_W, J11, J12, J21, J22, detJ, delH, delr
      real(wp)    :: lam, rn0, Ht, rt, RHt, RWt, scaled, scaled_new
      integer(ik) :: ls, nfeval, fresh
      logical     :: reused
      real(wp),    parameter :: DETEPS = 1.0e-30_wp

      H0 = y%cas_enthalpy
      r0 = y%cas_mixr
      Hk = H0
      rk = r0
      if (present(first_enthalpy)) Hk = first_enthalpy
      if (present(first_mixr))      rk = first_mixr
      steps = 0_ik
      if (present(singular_steps)) singular_steps = 0_ik
      fresh = 0_ik
      ok = .false.
      reused = .false.
      y_stage%cas_co2 = y%cas_co2
      y_stage%cas_enthalpy = Hk
      y_stage%cas_mixr = rk
      call surface_derivs(y_stage, cas, frozen%tissue, frozen%veg_surface, frozen%ground, frozen%stack,               &
         t_ground, n, surf_tend, counts)
      nfeval = 1_ik
      call surface_residual(Hk, rk, R_H, R_W)
      scaled = surface_residual_scaled(R_H, R_W, Hk, rk, dt, dry_air_mass, tols)

      do
         if (scaled <= 1.0_wp) then
            ok = .true.
            exit
         end if
         if (nfeval >= SURFACE_FEVAL_MAX) exit
         if (.not. slopes%valid) then
            !--- Fresh slopes at most SURFACE_NEWTON_MAX times, and once more after a step on held ones.
            if (fresh > SURFACE_NEWTON_MAX .or. (fresh == SURFACE_NEWTON_MAX .and. .not. reused)) exit
            call surface_source_slopes(Hk, rk, y%cas_co2, cas, frozen, t_ground, surf_tend, n, slopes, counts)
            nfeval = nfeval + 2_ik
            fresh = fresh + 1_ik
            reused = .false.
         else
            reused = .true.
         end if
         steps = steps + 1_ik
         call surface_jacobian(slopes, dry_air_mass/dt, g_atm_heat, g_atm_vapour, J11, J12, J21, J22)
         detJ = J11*J22 - J12*J21
         if (detJ <= DETEPS*abs(J11*J22) .or. detJ <= 0.0_wp) then       ! singular / sign-flipped guard
            delH = -R_H / max(J11, tiny_num)                             ! damped-diagonal (Picard-like) fallback
            delr = -R_W / max(J22, tiny_num)
            if (present(singular_steps)) singular_steps = singular_steps + 1_ik
         else
            delH = (-R_H*J22 + R_W*J12)/detJ
            delr = (-R_W*J11 + R_H*J21)/detJ
         end if
         lam = surface_domain_step(Hk, rk, delH, delr)
         rn0 = surface_residual_merit(R_H, R_W, Hk, rk, dt, dry_air_mass, tols)
         Ht = Hk
         rt = rk
         RHt = R_H
         RWt = R_W
         do ls = 1_ik, SURFACE_LS_MAX
            Ht = Hk + lam*delH
            rt = rk + lam*delr
            !---~---
            !   No supersaturation clamp on the state: a jump there inflates the embedded error near
            ! RH = 1. Transient supersaturation is relaxed by surface_derivs' condensation sink.
            !---~---
            y_stage%cas_enthalpy = Ht
            y_stage%cas_mixr = rt
            call surface_derivs(y_stage, cas, frozen%tissue, frozen%veg_surface, frozen%ground, frozen%stack,         &
               t_ground, n, surf_tend, counts)
            nfeval = nfeval + 1_ik
            call surface_residual(Ht, rt, RHt, RWt)
            if (sufficient_decrease(surface_residual_merit(RHt, RWt, Ht, rt, dt, dry_air_mass, tols), rn0, lam)) exit
            lam = 0.5_wp*lam
         end do
         Hk = Ht
         rk = rt
         R_H = RHt
         R_W = RWt
         scaled_new = surface_residual_scaled(R_H, R_W, Hk, rk, dt, dry_air_mass, tols)
         !---~---
         !   A step on held slopes that converged poorly -- shortened by the line search, or a fall
         ! of the residual below SLOPES_MIN_FALL while still unsolved -- has them taken afresh.
         !---~---
         if (reused .and. scaled_new > 1.0_wp .and. (ls > 1_ik .or. SLOPES_MIN_FALL*scaled_new > scaled))          &
            slopes%valid = .false.
         scaled = scaled_new
      end do
      cas_enthalpy = Hk
      cas_mixr = rk
      if (present(n_feval)) n_feval = nfeval
      !---~---
      !   surf_tend holds the last evaluation, which is at (Hk, rk): the start when the first test
      ! passes, else the accepted line-search trial. The caller commits the box from it.
      !---~---
   contains
      !---~---
      !   The canopy-air balance's residuals [W/m2], [kg/m2/s] at the canopy air (h, r), from the
      ! surface evaluation there (surf_tend): the box's change over the stage less the surfaces'
      ! sources and the exchange with the air above.
      !---~---
      pure subroutine surface_residual(h, r, res_h, res_w)
         real(wp), intent(in)  :: h, r           ! [J/kg], [kg/kg] of dry air
         real(wp), intent(out) :: res_h, res_w
         res_h = dry_air_mass*(h - H0)/dt - surf_tend%src_enth - g_atm_heat*(cas%box%atm_enthalpy - h)
         res_w = dry_air_mass*(r - r0)/dt - surf_tend%src_vap  - g_atm_vapour*(cas%box%atm_mixing_ratio  - r)
      end subroutine surface_residual
   end subroutine newton_surface_solve

   !---~---
   !   [-] The share of a canopy-air Newton step (dh, dr from the state h, r) the line search starts
   ! from: the whole step, or less where it would take the canopy air's mixing ratio or its absolute
   ! temperature more than SURFACE_STEP_MAX_SHARE of its way to zero. The temperature along the
   ! step, T = (h + r c_v T_v) / (c_d + r c_v) (cas_enthalpy_to_temp), is a ratio of two functions
   ! linear in the share, so the share at which it reaches its floor is in closed form.
   !---~---
   pure real(wp) function surface_domain_step(h, r, dh, dr) result(lam)
      real(wp), intent(in) :: h, r, dh, dr   ! [J/kg], [kg/kg] of dry air: the state and the step
      real(wp) :: num0, dnum, den0, dden, t_floor
      lam = min(1.0_wp, fraction_to_boundary(r, dr, SURFACE_STEP_MAX_SHARE))
      num0 = h + r * cp_vap * tsupercool_vap
      dnum = dh + dr * cp_vap * tsupercool_vap
      den0 = cas_heat_capacity(r)
      dden = dr * cp_vap
      t_floor = (1.0_wp - SURFACE_STEP_MAX_SHARE) * num0 / den0
      if (dnum - t_floor * dden < 0.0_wp) lam = min(lam, (t_floor * den0 - num0) / (dnum - t_floor * dden))
   end function surface_domain_step

   !---~---
   !   The canopy-air balance's residuals as changes of the canopy air over the stage, each over its
   ! tolerance (surface_tolerances); the larger of the two. At or below one the balance is solved.
   !---~---
   pure real(wp) function surface_residual_scaled(res_h, res_w, h, r, dt, dry_air_mass, tols) result(scaled)
      real(wp),        intent(in) :: res_h, res_w           ! [W/m2], [kg/m2/s] the residuals
      real(wp),        intent(in) :: h, r                   ! [J/kg], [kg/kg] of dry air: the canopy air's state
      real(wp),        intent(in) :: dt, dry_air_mass       ! [s], [kg dry air/m2]
      type(tol_set_t), intent(in) :: tols
      real(wp) :: tol_h, tol_r
      call surface_tolerances(tols, h, r, tol_h, tol_r)
      scaled = max(abs(res_h)*dt/dry_air_mass / tol_h, abs(res_w)*dt/dry_air_mass / tol_r)
   end function surface_residual_scaled

   !---~---
   !   [J/kg], [kg/kg] of dry air: the tolerances the canopy-air Newton solves the enthalpy and the
   ! mixing ratio to at the state (h, r), SURFACE_TOL_SHARE of the march's for each.
   !---~---
   pure subroutine surface_tolerances(tols, h, r, tol_h, tol_r)
      type(tol_set_t), intent(in)  :: tols
      real(wp),        intent(in)  :: h, r
      real(wp),        intent(out) :: tol_h, tol_r
      tol_h = SURFACE_TOL_SHARE * (tols%atol(GRP_ENTH) + tols%rtol(GRP_ENTH) * abs(h))
      tol_r = SURFACE_TOL_SHARE * (tols%atol(GRP_MIXR) + tols%rtol(GRP_MIXR) * abs(r))
   end subroutine surface_tolerances

   !---~---
   !   The line search's merit: the sum of the squares of the two residuals, each over its tolerance
   ! as surface_residual_scaled has it, so the vapour counts as much as the enthalpy. In their
   ! own units the enthalpy residual (W/m2) outweighs the vapour's (kg/m2/s) by some six orders,
   ! and a step that moves the vapour toward its balance is refused for the enthalpy's
   ! round-off, however far the vapour is from it.
   !---~---
   pure real(wp) function surface_residual_merit(res_h, res_w, h, r, dt, dry_air_mass, tols) result(merit)
      real(wp),        intent(in) :: res_h, res_w           ! [W/m2], [kg/m2/s] the residuals
      real(wp),        intent(in) :: h, r                   ! [J/kg], [kg/kg] of dry air: the canopy air's state
      real(wp),        intent(in) :: dt, dry_air_mass       ! [s], [kg dry air/m2]
      type(tol_set_t), intent(in) :: tols
      real(wp) :: tol_h, tol_r
      call surface_tolerances(tols, h, r, tol_h, tol_r)
      merit = (res_h * dt / dry_air_mass / tol_h) ** 2 + (res_w * dt / dry_air_mass / tol_r) ** 2
   end function surface_residual_merit

   !---~---
   !   The backward-Euler canopy-air box commit, through the shared box kernel
   ! cas_box_step_implicit (ed_canopy_air_space; docs/science/canopy_air_space_biophysics.md
   ! eq. (2)): one implementation of the box, not a copy of its formulas here.
   !---~---
   pure subroutine cas_box_commit(h0, r0, c0, surf_tend, cas, dt, h1, q1, c1)
      real(wp),               intent(in)  :: h0, r0, c0, dt
      type(surface_tend_t),   intent(in)  :: surf_tend
      type(cas_boundary_t),   intent(in)  :: cas        ! the stage's boundary: its box carries the stage's conductances
      real(wp),               intent(out) :: h1, q1, c1
      type(cas_env_t) :: env
      env = cas%box
      env%surface_enthalpy_source = surf_tend%src_enth
      env%surface_vapor_source    = surf_tend%src_vap
      env%biotic_co2_source       = cas%nee_biotic
      call cas_box_step_implicit(h0, r0, c0, env, dt, h1, q1, c1)
   end subroutine cas_box_commit

   !---~---
   !   The surface's source slopes at (Hk, rk), by forward differences of surface_derivs from its
   ! evaluation there (surf_tend): how src_enth and src_vap respond to the canopy air's enthalpy
   ! and mixing ratio. Two evaluations of the surface; the set is marked held.
   !---~---
   subroutine surface_source_slopes(Hk, rk, co2, cas, frozen, t_ground, surf_tend, n, slopes, counts)
      real(wp),               intent(in)    :: Hk, rk, co2
      type(cas_boundary_t),   intent(in)    :: cas
      type(frozen_t),         intent(in)    :: frozen
      real(wp),               intent(in)    :: t_ground
      type(surface_tend_t),   intent(in)    :: surf_tend         ! the evaluation at (Hk, rk)
      integer(ik),            intent(in)    :: n
      type(surface_source_slopes_t), intent(inout) :: slopes
      type(solver_counts_t), optional, intent(inout) :: counts  ! the probes' work (ed_numerics_diagnostics)
      type(surface_state_t) :: y_stage
      type(surface_tend_t)  :: sfp
      real(wp) :: dH, dr
      !--- The difference steps: the square root of the machine epsilon of each variable's scale.
      real(wp), parameter :: SQEPS = 1.4901161e-8_wp, HSCALE = 1.0e4_wp, RSCALE = 1.0e-3_wp
      dH = SQEPS * max(abs(Hk), HSCALE)
      dr = SQEPS * max(abs(rk), RSCALE)
      y_stage%cas_co2 = co2
      y_stage%cas_enthalpy = Hk + dH
      y_stage%cas_mixr = rk
      call surface_derivs(y_stage, cas, frozen%tissue, frozen%veg_surface, frozen%ground, frozen%stack,               &
         t_ground, n, sfp, counts)
      slopes%dsrc_enth_dh = (sfp%src_enth - surf_tend%src_enth)/dH
      slopes%dsrc_vap_dh  = (sfp%src_vap - surf_tend%src_vap)/dH
      y_stage%cas_enthalpy = Hk
      y_stage%cas_mixr = rk + dr
      call surface_derivs(y_stage, cas, frozen%tissue, frozen%veg_surface, frozen%ground, frozen%stack,               &
         t_ground, n, sfp, counts)
      slopes%dsrc_enth_dr = (sfp%src_enth - surf_tend%src_enth)/dr
      slopes%dsrc_vap_dr  = (sfp%src_vap - surf_tend%src_vap)/dr
      slopes%valid = .true.
   end subroutine surface_source_slopes

   !---~---
   !   The 2x2 Jacobian of (R_H, R_W) in (H, r): the box's own terms, its capacity over the stage
   ! (capacity_rate, dry_air_mass/dt) and its conductances to the atmosphere, both exact at
   ! every stage, less the surface's source slopes.
   !---~---
   pure subroutine surface_jacobian(slopes, capacity_rate, g_atm_heat, g_atm_vapour, J11, J12, J21, J22)
      type(surface_source_slopes_t), intent(in) :: slopes
      real(wp),               intent(in)  :: capacity_rate, g_atm_heat, g_atm_vapour   ! [kg dry air/m2/s]
      real(wp),               intent(out) :: J11, J12, J21, J22
      J11 = capacity_rate + g_atm_heat - slopes%dsrc_enth_dh
      J12 =                            - slopes%dsrc_enth_dr
      J21 =                            - slopes%dsrc_vap_dh
      J22 = capacity_rate + g_atm_vapour - slopes%dsrc_vap_dr
   end subroutine surface_jacobian

   !---~---
   !   advance_plant_water -- each cohort's leaf and wood water over an ESDIRK2 step at the network's
   ! time-mean rates: sapflow and uptake in; sapflow and the b-weighted transpiration the stages
   ! charged the canopy air out. The stages hold transpiration at the network's, so a dt_fast step
   ! ends where the network did. Nothing is floored: the network keeps every store inside its curve.
   !---~---
   pure subroutine advance_plant_water(y, frozen, n, dt, transp_c_bw, y_out)
      type(march_state_t),  intent(in)    :: y
      type(frozen_t), intent(in)    :: frozen
      integer(ik),           intent(in)    :: n
      real(wp),              intent(in)    :: dt
      real(wp),              intent(in)    :: transp_c_bw(n)  ! [kg/m2 ground/s] per cohort, b-weighted over the step
      type(march_state_t),  intent(inout) :: y_out
      integer(ik) :: i
      do i = 1_ik, n
         y_out%leaf_water_mass(i) = y%leaf_water_mass(i)                                                  &
              + dt * (frozen%plant%sapflow_frozen(i) - transp_c_bw(i) / max(frozen%plant%nplant(i), tiny_num))
         y_out%wood_water_mass(i) = y%wood_water_mass(i)                                                  &
              + dt * (frozen%plant%uptake_frozen(i) - frozen%plant%sapflow_frozen(i))
      end do
   end subroutine advance_plant_water

   !---~---
   !   advance_surf_water_full -- the canopy's surface water over the full dt, the surface-water
   ! analogue of advance_plant_water: frozen interception in, b-weighted surface-water evaporation
   ! out (the number the CAS was credited). The evaporation is held to what the surface holds, so
   ! the water ends non-negative up to round-off; update_dynamic_state's check sets that round-off
   ! to zero. Water above a capacity stays and drips at the next capture.
   !---~---
   pure subroutine advance_surf_water_full(y, frozen, n, dt, leaf_surface_evap_bw, wood_surface_evap_bw, y_out)
      type(march_state_t),  intent(in)    :: y
      type(frozen_t), intent(in)    :: frozen
      integer(ik),            intent(in)    :: n
      real(wp),               intent(in)    :: dt
      real(wp),               intent(in)    :: leaf_surface_evap_bw(n), wood_surface_evap_bw(n)
      type(march_state_t),  intent(inout) :: y_out
      integer(ik) :: i
      !---~---
      !   Not floored here: check_surface_water, in update_dynamic_state, stops the run on a deficit
      ! beyond round-off and sets the round-off to zero, recording it as a post-hoc adjustment.
      !---~---
      do i = 1_ik, n
         y_out%leaf_surf_water(i) = y%leaf_surf_water(i) + dt*(frozen%veg_surface%intercept_leaf(i) - leaf_surface_evap_bw(i))
         y_out%wood_surf_water(i) = y%wood_surf_water(i) + dt*(frozen%veg_surface%intercept_wood(i) - wood_surface_evap_bw(i))
      end do
   end subroutine advance_surf_water_full

end module ed_fast_integ_stage
