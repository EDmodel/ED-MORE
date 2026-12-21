! SPDX-License-Identifier: Apache-2.0
!---~---
!   test_fast_integ_kernels -- the integrator's building blocks, below the schemes
! (src/fast_dynamics/integrator; docs/science/numerical_scheme.md §2-§3, eqs. (3)-(4)).
!   1. THE SURFACE RIGHT-HAND SIDE (surface_derivs): the diagnosed leaf temperature zeroes
!      the linearized leaf balance it was solved from; a hand-computable leaf with no
!      latent and no longwave forcing; a falling leaf that passes its surface water to its wood is
!      charged nothing for it.
!   2. THE ASSEMBLER (march_derivs): every tendency is finite; its canopy-air part is
!      surface_derivs at the state's soil-top temperature; the canopy hands the canopy air
!      what it absorbs; its soil-heat part is soil_energy_time_deriv on the water network's
!      flows, every term live.
!   3. DOMAIN SAFETY (march_derivs): off [theta_res, theta_sat] the tendencies stay finite,
!      the water tendency is the network's rate to the bit, and the soil-energy tendency
!      responds to the extra water only through its temperature.
!   4. THE BACKWARD-EULER STAGE (backward_euler_stage, advance_plant_water): stable and
!      physical at 900 s; close to the explicit RK45 reference at 4 s; its surface Newton
!      keeps the canopy air physical and below saturation under a harsh noon and from a
!      99 %-saturated start; its reported H is g_ah c_p,cas (T_cas - theta_atm) at its committed
!      canopy air, with the canopy air's own specific heat; from a base below dry, evaluated at
!      the clamped canopy air, its vapour still balances from the base itself, and an evaluation
!      point at the base's own canopy air changes nothing.
!   5. THE STATE VECTOR (state_init, state_sub, state_zero, state_err_diff, state_accum,
!      state_extrap, unpack_column_state, state_to_array, state_entry_rules): every field,
!      every layer and every cohort, through every operation; what each leaves out on
!      purpose is asserted left out.
!   6. THE ERROR CONTROL (build_tol_set, build_error_control, state_wrms_grouped,
!      step_control_factor): the config's dials reach every tolerance group; the grouped
!      norm reads 1 at one tolerance unit in every entry it counts, leaves out what the
!      march does not integrate, and is not diluted by the cohorts; the step factor takes
!      the order and the limits from the error control.
!   7. THE WATER NETWORK'S STORES (set_water_state, water_derivs): on a column of a PFT 1
!      and a PFT 2 tree, each cohort's wood and leaves sit at the potential their water
!      has on its own PFT's curves, and hold that water.
!   8. THE STAGE NEWTON ON REUSED SOURCE SLOPES (newton_surface_solve): handed the slopes of
!      another state, it converges, within a bound on its steps, to the solution it reaches on
!      slopes it takes itself, on canopy air from dry to supersaturated, with transpiration
!      held and not, with wet leaves and wood, and over a snow pack on each branch of its balance.
! The scheme-level properties (observed orders, the adaptive march) are
! test_fast_integ_schemes'; whole steps are test_fast_integ_step's.
!---~---
program test_fast_integ_kernels
   use ed_kinds,               only : wp, ik
   use ed_constants,           only : stefan_boltzmann, cp_air, tiny_num, rho_h2o, h2o_dry_ratio, n_soil_layer_max, &
                                      t_3ple
   use ed_config,              only : ed_config_t
   use ed_therm_lib,           only : cas_temp_to_enthalpy, cas_enthalpy_to_temp, sat_specific_humidity,           &
                                      sat_vapor_pressure, sat_vapor_pressure_temp_deriv, enthalpy_vapor,          &
                                      temp_to_internal_energy, internal_energy_liquid, cas_heat_capacity,                 &
                                      mixing_ratio_to_specific_humidity, sat_mixing_ratio
   use ed_soil_heat,           only : soil_heat_env_t, soil_energy_time_deriv
   use ed_ground_surface_lib,  only : porous_layer_temp
   use ed_ground_surface_params, only : WATER_LAYER
   use ed_patch_state_vars,    only : soil_state_t, surface_layer_t, ground_store_t, water_layer_ice
   use ed_site_state_vars,     only : site_surface_t
   use ed_fast_integ_types,    only : frozen_t, fast_dynamic_state_t, ensure_output_capacity, &
                                      ensure_forcing_capacity
   use ed_fast_integ_march,    only : surface_state_t, surface_tend_t, march_state_t, march_tend_t, &
                                      error_control_t, tol_set_t, GRP_ENTH, GRP_MIXR, GRP_CO2, GRP_SE, &
                                      GRP_THETA, state_init, state_sub, state_err_diff, state_zero, &
                                      state_accum, state_extrap, state_to_array, state_entry_rules, &
                                      surface_source_slopes_t, stage_bflux_t, clamp_cas_point, &
                                      cas_extrapolate
   use ed_fast_integ_water_types, only : WOOD, LEAF
   use ed_fast_integ_derivs,   only : surface_derivs, march_derivs, canopy_air_tendency
   use ed_fast_integ_water_derivs, only : set_water_state, water_derivs
   use ed_fast_integ_stage,          only : backward_euler_stage, advance_plant_water, &
                                            newton_surface_solve, surface_source_slopes, surface_jacobian, &
                                            surface_residual_scaled, surface_residual_merit, &
                                            surface_tolerances, SURFACE_NEWTON_MAX
   use ed_surface,             only : surface_env_t, ground_surface_exchange, store_exchange_t, build_surface_stack
   use ed_water_layer,         only : water_layer_commit
   use ed_fast_integ_rk45,   only : rk45_step, RK45_P_ORDER
   use ed_fast_integ_control, only : build_tol_set, build_error_control, state_wrms_grouped, step_control_factor
   use ed_fast_integ_update,   only : unpack_column_state
   use ed_plant_hydr_lib,      only : tissue_psi_to_water, tissue_water_to_psi
   use ed_fast_state,          only : static_state_fixture
   use ed_test_fast_fixture,   only : fast_column_t, make_fast_column, kernel_record, reset_column, set_noon_forcing, &
                                      frozen_record, kernel_lai
   use ed_test_assert,         only : check, check_true, test_report
   implicit none

   type(fast_column_t)   :: col          ! the fixture column: its config and its site's soil
   type(error_control_t) :: ec_default   ! the type's defaults: no budget stop
   integer(ik), parameter :: SNOW_FIRST = 8_ik   ! section 8's first stage problem with a snow pack

   call make_fast_column(col)

   call test_leaf_closure()
   call test_leaf_analytic()
   call test_falling_leaf_surface_water()
   call test_assembler()
   call test_domain_safety()
   call test_be_stable_and_accurate()
   call test_be_coupled()
   call test_be_near_saturation()
   call test_be_reported_h()
   call test_be_base_below_dry()
   call test_cas_extrapolation()
   call test_surface_merit()
   call test_state_vector()
   call test_tolerance_set()
   call test_error_norm()
   call test_step_factor()
   call test_water_curves_per_pft()
   call test_stage_newton_stale_slopes()

   call test_report('test_fast_integ_kernels')

contains

   !---~---
   !   1. THE SURFACE RIGHT-HAND SIDE (surface_derivs) on the kernel record, its tissues with
   !    no heat capacity, transpiring at the canopy air's humidity (not held).
   !---~---

   !---~---
   !   The diagnosed leaf temperature zeroes the linearized leaf balance it was solved from, for
   ! each of three cohorts: shortwave and longwave in, sensible heat, the full vapour
   ! enthalpy of the transpiration (docs/science/vegetation_energy_dynamics.md eq. (2)) out.
   !---~---
   subroutine test_leaf_closure()
      integer(ik), parameter :: N = 3_ik
      type(march_state_t)   :: y
      type(frozen_t)        :: frozen
      type(surface_state_t) :: ys
      type(surface_tend_t)  :: f
      real(wp)    :: tcas, qcas, qsat_c, dqdt, esat, dtl, le_slope, le_ref, resid, worst
      integer(ik) :: i
      print '(a)', 'test_leaf_closure:'
      call kernel_record(col%site, col%cfg%pft%hydraulics, N, y, frozen)
      frozen%tissue%transp_held = .false.
      ys%cas_enthalpy = cas_temp_to_enthalpy(298.0_wp, 0.012_wp)
      ys%cas_mixr     = 0.012_wp
      ys%cas_co2      = 410.0_wp
      call surface_derivs(ys, frozen%cas, frozen%tissue, frozen%veg_surface, frozen%ground, frozen%stack, 297.0_wp, N, f)
      tcas   = cas_enthalpy_to_temp(ys%cas_enthalpy, ys%cas_mixr)
      qcas   = mixing_ratio_to_specific_humidity(ys%cas_mixr)
      qsat_c = sat_specific_humidity(tcas, frozen%cas%press)
      esat   = sat_vapor_pressure(tcas)
      dqdt   = h2o_dry_ratio * frozen%cas%press / max((frozen%cas%press - (1.0_wp - h2o_dry_ratio) * esat) ** 2,  &
                                                      tiny_num) * sat_vapor_pressure_temp_deriv(tcas)
      worst = 0.0_wp
      do i = 1_ik, N
         dtl      = f%leaf_temp(i) - tcas
         le_slope = enthalpy_vapor(tcas) * frozen%cas%rho * frozen%tissue%g_transp_leaf(i) * dqdt
         le_ref   = enthalpy_vapor(tcas) * frozen%cas%rho * frozen%tissue%g_transp_leaf(i) * (qsat_c - qcas)
         resid = frozen%tissue%abs_sw(i) + frozen%tissue%abs_lw(i) - frozen%tissue%h_coeff_leaf(i) * dtl          &
                 - (le_ref + le_slope * dtl)
         worst = max(worst, abs(resid))
      end do
      call check_true('surface_derivs: the diagnosed leaf temperature zeroes the linearized balance',              &
                      worst < 1.0e-9_wp, worst)
      call check_true('surface_derivs: leaf temperatures physical (270-330 K)',                                    &
                      minval(f%leaf_temp) > 270.0_wp .and. maxval(f%leaf_temp) < 330.0_wp, f%leaf_temp(1))
   end subroutine test_leaf_closure

   !---~---
   !   No latent (g_transp_leaf = 0) and no net longwave (abs_lw = 0): the leaf balances its
   ! shortwave against sensible heat alone, dtl = abs_sw / h.
   !---~---
   subroutine test_leaf_analytic()
      type(march_state_t)   :: y
      type(frozen_t)        :: frozen
      type(surface_state_t) :: ys
      type(surface_tend_t)  :: f
      real(wp) :: tcas, expect
      print '(a)', 'test_leaf_analytic:'
      call kernel_record(col%site, col%cfg%pft%hydraulics, 1_ik, y, frozen)
      frozen%tissue%transp_held = .false.
      frozen%tissue%g_transp_leaf(1) = 0.0_wp
      frozen%tissue%abs_lw(1) = 0.0_wp
      frozen%tissue%abs_sw(1) = 200.0_wp
      frozen%tissue%h_coeff_leaf(1) = 2.0_wp * 1.5_wp * 0.03_wp * 1.2_wp * cp_air   ! a leaf area index of 1.5
      ys%cas_enthalpy = cas_temp_to_enthalpy(299.0_wp, 0.010_wp)
      ys%cas_mixr     = 0.010_wp
      call surface_derivs(ys, frozen%cas, frozen%tissue, frozen%veg_surface, frozen%ground, frozen%stack, 297.0_wp, 1_ik, f)
      tcas     = cas_enthalpy_to_temp(ys%cas_enthalpy, ys%cas_mixr)
      expect   = tcas + frozen%tissue%abs_sw(1) / frozen%tissue%h_coeff_leaf(1)
      call check('surface_derivs: leaf T = tcas + abs_sw/h', f%leaf_temp(1), expect, 1.0e-10_wp)
   end subroutine test_leaf_analytic

   !---~---
   !   A falling leaf's surface water passed to its wood (Palo Verde's dry season): the leaf,
   ! nearly gone, hands all its surface water to the wood as the cohort's surface water is
   ! re-shared by capacity. The giver is charged nothing for the water it passes, so the leaf,
   ! with no radiation, sits at the canopy air's temperature; charged the rain's valuation, it
   ! sat 4e10 K off.
   !---~---
   subroutine test_falling_leaf_surface_water()
      type(march_state_t)   :: y
      type(frozen_t)        :: frozen
      type(surface_state_t) :: ys
      type(surface_tend_t)  :: f
      real(wp) :: tcas
      real(wp), parameter :: LAI_FALLING = 1.0e-20_wp   ! [m2/m2] the leaf nearly gone
      print '(a)', 'test_falling_leaf_surface_water:'
      call kernel_record(col%site, col%cfg%pft%hydraulics, 1_ik, y, frozen)
      frozen%tissue%transp_held = .false.
      frozen%tissue%abs_sw(1) = 0.0_wp
      frozen%tissue%abs_lw(1) = 0.0_wp
      frozen%tissue%h_coeff_leaf(1)  = 2.0_wp * LAI_FALLING * 0.03_wp * 1.2_wp * cp_air
      frozen%tissue%g_transp_leaf(1) = 0.004_wp * LAI_FALLING
      frozen%tissue%h_coeff_w(1) = 10.0_wp
      frozen%tissue%wood_hcap_per_dt(1) = 1.0e4_wp / 900.0_wp
      frozen%tissue%t_leaf0(1) = 303.9_wp
      frozen%tissue%t_wood0(1) = 304.5_wp
      frozen%veg_surface%f_wet_c(1) = 1.0_wp
      frozen%veg_surface%intercept_leaf(1) = -1.07e-12_wp            ! all the leaf's surface water, passed on
      frozen%veg_surface%transfer_lw(1)    =  1.07e-12_wp
      frozen%veg_surface%intercept_wood(1) =  1.07e-12_wp
      frozen%veg_surface%capture_h(1)      = internal_energy_liquid(297.0_wp)   ! it catches nothing
      ys%cas_enthalpy = cas_temp_to_enthalpy(299.0_wp, 0.010_wp)
      ys%cas_mixr     = 0.010_wp
      call surface_derivs(ys, frozen%cas, frozen%tissue, frozen%veg_surface, frozen%ground, frozen%stack, 297.0_wp, 1_ik, f)
      tcas     = cas_enthalpy_to_temp(ys%cas_enthalpy, ys%cas_mixr)
      call check_true('surface_derivs: a falling leaf passing its surface water to its wood is charged nothing for it',      &
                      abs(f%leaf_temp(1) - tcas) < 1.0e-8_wp, f%leaf_temp(1) - tcas)
   end subroutine test_falling_leaf_surface_water

   !---~---
   !   2. THE ASSEMBLER (march_derivs): two cohorts on the kernel record, the water network's
   !    flows set nonzero so that every term of the wiring check is live: a downward drift
   !    through every face, drainage, infiltration, the uptake's enthalpy leaving each layer,
   !    and water pushed up into the pond from the top layer. A check that omits a term is
   !    only green while that term is zero.
   !---~---
   subroutine test_assembler()
      integer(ik), parameter :: N = 2_ik
      type(march_state_t)       :: y
      type(frozen_t)            :: frozen
      type(march_tend_t)        :: f
      type(surface_state_t)     :: y_stage
      type(surface_tend_t)      :: surf_tend
      type(soil_heat_env_t)     :: eforc
      type(soil_state_t) :: se
      real(wp)    :: dedt(n_soil_layer_max), canopy_to_cas, tcas, t_ground, fliq
      real(wp)    :: d_enth, d_mixr, d_co2, g_heat, g_vap, g_co2
      integer(ik) :: k, nsl
      logical     :: finite
      print '(a)', 'test_assembler:'
      nsl = col%site%soil_profile%n_active
      call kernel_record(col%site, col%cfg%pft%hydraulics, N, y, frozen)
      frozen%hydrology%w_flux_frozen(1:nsl) = 2.0e-8_wp
      frozen%hydrology%w_flux_frozen(nsl)   = 0.0_wp
      frozen%hydrology%drainage     = 2.0e-8_wp * rho_h2o
      do k = 1_ik, nsl
         frozen%roots%root_heat(k) = frozen%roots%uptake * frozen%roots%root_share(k) * internal_energy_liquid(295.0_wp)
      end do
      call march_derivs(y, frozen, col%site, N, nsl, f)

      finite = ieee_ok(f%d_cas_enthalpy) .and. ieee_ok(f%d_cas_mixr) .and. ieee_ok(f%d_cas_co2)
      do k = 1_ik, nsl
         finite = finite .and. ieee_ok(f%dedt(k)) .and. ieee_ok(f%dtheta_dt(k))
      end do
      finite = finite .and. all(ieee_ok(f%d_leaf_water_mass(1:N))) .and. all(ieee_ok(f%d_wood_water_mass(1:N)))
      call check_true('march_derivs: every tendency finite', finite)

      !--- The canopy-air part is surface_derivs at the state's diagnosed soil-top temperature.
      call porous_layer_temp(y%soil_energy(1), y%theta(1), col%site%soil_profile%dry_heat_capacity(1),             &
                           col%site%soil_profile%layer_curve(1), t_ground, fliq)
      y_stage%cas_enthalpy = y%cas_enthalpy
      y_stage%cas_mixr     = y%cas_mixr
      y_stage%cas_co2      = y%cas_co2
      call surface_derivs(y_stage, frozen%cas, frozen%tissue, frozen%veg_surface, frozen%ground, frozen%stack,        &
                          t_ground, N, surf_tend)
      call canopy_air_tendency(y_stage, frozen%cas, surf_tend, d_enth, d_mixr, d_co2, g_heat, g_vap, g_co2)
      call check('march_derivs: its canopy-air enthalpy tendency is surface_derivs'' sources''', f%d_cas_enthalpy,  &
                 d_enth, 1.0e-12_wp)

      !---~---
      !   The canopy is energy-neutral. With no advected enthalpy and no heat store in this record,
      ! what the canopy absorbs (coh_rnet) must equal what it hands the canopy air: sensible heat
      ! plus the full enthalpy of the vapour it sheds. Handing the canopy air transp*h_vapour
      ! while the leaf pays only a constant latent heat, and charging the difference to the soil, breaks
      ! this by the proxy (~30 W/m2 at 3 mm/day) and makes the soil pay the transpired water's
      ! liquid enthalpy twice.
      !---~---
      tcas = cas_enthalpy_to_temp(y_stage%cas_enthalpy, y_stage%cas_mixr)
      canopy_to_cas = surf_tend%src_enth - surf_tend%h_ground - surf_tend%le_ground                              &
                      + surf_tend%cond * internal_energy_liquid(tcas)
      call check_true('march_derivs: the canopy transpires in this record (the next check is live)',               &
                      sum(surf_tend%transp_c(1:N)) > 1.0e-7_wp, sum(surf_tend%transp_c(1:N)))
      call check('march_derivs: the canopy hands the canopy air what it absorbs (no soil proxy)', canopy_to_cas,   &
                 surf_tend%coh_rnet, 1.0e-9_wp * max(abs(surf_tend%coh_rnet), 1.0_wp))

      !---~---
      !   The soil-heat part is soil_energy_time_deriv on the same surface coupling (g_top, the
      ! water crossing the top included) and the water network's flows: the enthalpy leaving each
      ! layer with the uptake, the time-mean faces and the drainage at the bottom's.
      !---~---
      se%energy(1:nsl) = y%soil_energy(1:nsl)
      eforc%g_top = surf_tend%g_top
      do k = 1_ik, nsl
         eforc%soil_water(k)     = y%theta(k)
         eforc%water_heat_out(k) = frozen%roots%root_heat(k)
         eforc%w_flux(k)         = -frozen%hydrology%w_flux_frozen(k)
      end do
      eforc%water_heat_out(nsl) = eforc%water_heat_out(nsl)                                                      &
                                  + frozen%hydrology%drainage * internal_energy_liquid(frozen%hydrology%soil_temp0(nsl))
      call soil_energy_time_deriv(se, eforc, col%site%soil_profile, col%site%soil, dedt)
      call check('march_derivs: its soil-heat tendency is soil_energy_time_deriv on the network''s flows',        &
                 maxval(abs(f%dedt(1:nsl) - dedt(1:nsl))), 0.0_wp, 1.0e-9_wp)
   end subroutine test_assembler

   !---~---
   !   3. DOMAIN SAFETY (march_derivs). An explicit stage's theta can sit above theta_sat:
   ! theta is never clamped (theta_ood_max reports the excursion). Soil psi and K evaluated
   ! there must not steer the trajectory, and they cannot: a stage's water tendency is the
   ! water network's steady rate over the step, which does not read the stage's theta. So
   ! the water tendency at theta_sat + 0.05, far beyond any excursion the suite produces,
   ! equals the one at theta_sat to the bit. The soil-energy tendency is a flux divergence
   ! over internal energy, which theta reaches only through the temperature it diagnoses
   ! and the self-clamped Kersten number: it should respond to the extra water, whose heat
   ! capacity is real, so it is asserted finite and responsive.
   !---~---
   subroutine test_domain_safety()
      integer(ik), parameter :: N = 2_ik
      real(wp),    parameter :: EPS_OOD = 0.05_wp
      type(march_state_t) :: y, y_hi, y_lo, y_sat, y_res
      type(frozen_t)      :: frozen
      type(march_tend_t)  :: f_sat, f_hi, f_res, f_lo
      integer(ik) :: k, nsl
      logical     :: finite
      print '(a)', 'test_domain_safety:'
      nsl = col%site%soil_profile%n_active
      call kernel_record(col%site, col%cfg%pft%hydraulics, N, y, frozen)
      call state_init(y, N, nsl, y_sat)
      call state_init(y, N, nsl, y_hi)
      call state_init(y, N, nsl, y_res)
      call state_init(y, N, nsl, y_lo)
      do k = 1_ik, nsl
         y_sat%theta(k) = col%site%soil_profile%theta_sat(k)
         y_hi%theta(k)  = col%site%soil_profile%theta_sat(k) + EPS_OOD
         y_res%theta(k) = col%site%soil_profile%theta_res(k)
         y_lo%theta(k)  = max(col%site%soil_profile%theta_res(k) - EPS_OOD, 0.0_wp)
      end do
      call march_derivs(y_sat, frozen, col%site, N, nsl, f_sat)
      call march_derivs(y_hi,  frozen, col%site, N, nsl, f_hi)
      call march_derivs(y_res, frozen, col%site, N, nsl, f_res)
      call march_derivs(y_lo,  frozen, col%site, N, nsl, f_lo)
      finite = all(ieee_ok(f_hi%dtheta_dt(1:nsl))) .and. all(ieee_ok(f_hi%dedt(1:nsl)))                          &
               .and. all(ieee_ok(f_lo%dtheta_dt(1:nsl))) .and. all(ieee_ok(f_lo%dedt(1:nsl)))
      call check_true('march_derivs: finite for theta far outside [theta_res, theta_sat]', finite)
      call check('march_derivs: the water tendency above saturation is the saturated one, to the bit',             &
                 maxval(abs(f_hi%dtheta_dt(1:nsl) - f_sat%dtheta_dt(1:nsl))), 0.0_wp, 0.0_wp)
      call check('march_derivs: the water tendency below residual is the residual one, to the bit',                &
                 maxval(abs(f_lo%dtheta_dt(1:nsl) - f_res%dtheta_dt(1:nsl))), 0.0_wp, 0.0_wp)

      !---~---
      !   Two all-liquid states at 290 K's internal energy, one saturated and one 0.05 above: the
      ! soil-energy tendency's response is asserted where the temperature depends on the water,
      ! not on a phase plateau, where it would be the same to the bit for the wrong reason.
      !---~---
      call state_init(y, N, nsl, y_sat)
      call state_init(y, N, nsl, y_hi)
      do k = 1_ik, nsl
         y_sat%theta(k) = col%site%soil_profile%theta_sat(k)
         y_hi%theta(k)  = col%site%soil_profile%theta_sat(k) + EPS_OOD
         y_sat%soil_energy(k) = temp_to_internal_energy(col%site%soil_profile%dry_heat_capacity(k),                &
                                                        y_sat%theta(k) * rho_h2o, 290.0_wp, 1.0_wp)
         y_hi%soil_energy(k)  = y_sat%soil_energy(k)
      end do
      call march_derivs(y_sat, frozen, col%site, N, nsl, f_sat)
      call march_derivs(y_hi,  frozen, col%site, N, nsl, f_hi)
      call check_true('march_derivs: the soil-energy tendency above saturation is finite and responds through T', &
                      maxval(abs(f_hi%dedt(1:nsl) - f_sat%dedt(1:nsl))) > 0.0_wp                                  &
                      .and. maxval(abs(f_hi%dedt(1:nsl) - f_sat%dedt(1:nsl))) < 1.0e6_wp,                          &
                      maxval(abs(f_hi%dedt(1:nsl) - f_sat%dedt(1:nsl))))
      call check('march_derivs: the water tendency is the network''s on an all-liquid state too',                  &
                 maxval(abs(f_hi%dtheta_dt(1:nsl) - f_sat%dtheta_dt(1:nsl))), 0.0_wp, 0.0_wp)
   end subroutine test_domain_safety

   !---~---
   !   4. THE BACKWARD-EULER STAGE. be_euler_step is the gamma = 1 degraded form of ESDIRK2,
   ! built from the two kernels esdirk2_step composes: one backward_euler_stage, then the
   ! closed-form plant-water split over the whole step on that stage's own transpiration
   ! (weight 1, the one stage). It is a probe, not an oracle: it shares backward_euler_stage
   ! with the scheme it degrades, so it is independent in the tableau only, and it belongs
   ! in the test that degrades it, not in the shipped source.
   !---~---

   !---~---
   !   Stable and physical at 900 s, where an explicit step blows up, over 6 h; and close to the
   ! explicit RK45 reference at 4 s over 4 min, which shares only the right-hand side with the
   ! stage, so agreement checks the implicit machinery against it. The canopy is ventilated
   ! four times as strongly as the kernel record's, so the source held over the full 900 s
   ! does not out-run the venting into supersaturation (test_be_coupled is the harsh case).
   !---~---
   subroutine test_be_stable_and_accurate()
      integer(ik), parameter :: N = 2_ik
      type(march_state_t) :: y, yi, yr, ytmp
      type(frozen_t)      :: frozen
      real(wp)    :: tcas, dcas, dmass
      integer(ik) :: step, nsl
      logical     :: physical
      print '(a)', 'test_be_stable_and_accurate:'
      nsl = col%site%soil_profile%n_active
      call kernel_record(col%site, col%cfg%pft%hydraulics, N, y, frozen)
      call ventilate(frozen, 4.0_wp)
      call state_init(y, N, nsl, yi)
      physical = .true.
      do step = 1_ik, 24_ik                    ! 24 * 900 s = 6 h
         call be_euler_step(yi, frozen, N, nsl, 900.0_wp, ytmp)
         call state_init(ytmp, N, nsl, yi)
         tcas = cas_enthalpy_to_temp(yi%cas_enthalpy, yi%cas_mixr)
         physical = physical .and. tcas > 270.0_wp .and. tcas < 325.0_wp .and. yi%cas_mixr > 0.0_wp
         physical = physical .and. all(yi%theta(1:nsl) > 0.0_wp) .and. all(yi%theta(1:nsl) < 0.6_wp)
         physical = physical .and. all(yi%leaf_water_mass(1:N) > 0.0_wp)
      end do
      call check_true('backward_euler_stage: stable and physical at dt = 900 s (6 h)', physical, tcas)

      call state_init(y, N, nsl, yi)
      do step = 1_ik, 60_ik                    ! 60 * 4 s = 4 min
         call be_euler_step(yi, frozen, N, nsl, 4.0_wp, ytmp)
         call state_init(ytmp, N, nsl, yi)
      end do
      call march_rk45(y, frozen, N, nsl, 4.0_wp, 60_ik, yr)
      dcas  = abs(cas_enthalpy_to_temp(yi%cas_enthalpy, yi%cas_mixr) - cas_enthalpy_to_temp(yr%cas_enthalpy, yr%cas_mixr))
      dmass = max(maxval(abs(yi%leaf_water_mass(1:N) - yr%leaf_water_mass(1:N))),                                 &
                  maxval(abs(yi%wood_water_mass(1:N) - yr%wood_water_mass(1:N))))
      call check_true('backward_euler_stage ~ RK45 at dt = 4 s: canopy-air temperature within 5e-2 K', dcas < 5.0e-2_wp, &
                      dcas)
      call check_true('backward_euler_stage ~ RK45 at dt = 4 s: plant water within 1e-4 kg/plant', dmass < 1.0e-4_wp, &
                      dmass)
   end subroutine test_be_stable_and_accurate

   !---~---
   !   The leaf <-> canopy-air Newton keeps the canopy air physical and below saturation under a
   ! harsh constant noon at 900 s with modest venting, where an uncoupled pass over-humidifies.
   ! The leaves transpire at the canopy air's humidity, as the stages do whenever transpiration
   ! is not held at the network's: that leaf-vapour feedback is the coupling the Newton solves.
   !---~---
   subroutine test_be_coupled()
      integer(ik), parameter :: N = 2_ik
      type(march_state_t) :: y, yc, ytmp
      type(frozen_t)      :: frozen
      real(wp)    :: tcas, qsat
      integer(ik) :: step, nsl
      print '(a)', 'test_be_coupled:'
      nsl = col%site%soil_profile%n_active
      call kernel_record(col%site, col%cfg%pft%hydraulics, N, y, frozen)
      frozen%tissue%transp_held = .false.
      call state_init(y, N, nsl, yc)
      do step = 1_ik, 12_ik                    ! 12 * 900 s = 3 h of constant noon
         call be_euler_step(yc, frozen, N, nsl, 900.0_wp, ytmp)
         call state_init(ytmp, N, nsl, yc)
      end do
      tcas = cas_enthalpy_to_temp(yc%cas_enthalpy, yc%cas_mixr)
      qsat = sat_mixing_ratio(tcas, frozen%cas%press)
      call check_true('backward_euler_stage: the coupled canopy air stays physical (270-325 K) at 900 s',          &
                      tcas > 270.0_wp .and. tcas < 325.0_wp, tcas)
      call check_true('backward_euler_stage: the coupled canopy air stays below saturation',                        &
                      yc%cas_mixr <= qsat + 1.0e-4_wp, yc%cas_mixr - qsat)
   end subroutine test_be_coupled

   !---~---
   !   The stage's surface Newton is robust near saturation (its line search): from canopy air at
   ! 99 % of saturation under the harsh noon it stays physical and below saturation at 900 s;
   ! and at 4 s it converges to the coupled solution the RK45 reference reaches.
   !---~---
   subroutine test_be_near_saturation()
      integer(ik), parameter :: N = 2_ik
      type(march_state_t) :: y, yi, yr, ytmp
      type(frozen_t)      :: frozen
      real(wp)    :: tcas, qsat, dcas, worst_super
      integer(ik) :: step, nsl
      logical     :: physical
      print '(a)', 'test_be_near_saturation:'
      nsl = col%site%soil_profile%n_active
      call kernel_record(col%site, col%cfg%pft%hydraulics, N, y, frozen)
      tcas = 297.0_wp
      qsat = sat_mixing_ratio(tcas, frozen%cas%press)
      y%cas_enthalpy = cas_temp_to_enthalpy(tcas, 0.99_wp * qsat)
      y%cas_mixr     = 0.99_wp * qsat
      call state_init(y, N, nsl, yi)
      physical = .true.
      worst_super = -1.0_wp
      do step = 1_ik, 12_ik
         call be_euler_step(yi, frozen, N, nsl, 900.0_wp, ytmp)
         call state_init(ytmp, N, nsl, yi)
         tcas = cas_enthalpy_to_temp(yi%cas_enthalpy, yi%cas_mixr)
         qsat = sat_mixing_ratio(tcas, frozen%cas%press)
         worst_super = max(worst_super, yi%cas_mixr - qsat)
         physical = physical .and. tcas > 270.0_wp .and. tcas < 325.0_wp
      end do
      call check_true('backward_euler_stage: below saturation from a 99 %-saturated start (900 s)',                &
                      worst_super <= 1.0e-4_wp, worst_super)
      call check_true('backward_euler_stage: physical (270-325 K) near saturation', physical, tcas)

      call kernel_record(col%site, col%cfg%pft%hydraulics, N, y, frozen)
      call state_init(y, N, nsl, yi)
      do step = 1_ik, 60_ik                    ! 60 * 4 s = 4 min
         call be_euler_step(yi, frozen, N, nsl, 4.0_wp, ytmp)
         call state_init(ytmp, N, nsl, yi)
      end do
      call march_rk45(y, frozen, N, nsl, 4.0_wp, 60_ik, yr)
      dcas = abs(cas_enthalpy_to_temp(yi%cas_enthalpy, yi%cas_mixr) - cas_enthalpy_to_temp(yr%cas_enthalpy, yr%cas_mixr))
      call check_true('backward_euler_stage''s Newton ~ RK45 at dt = 4 s: canopy-air temperature within 5e-2 K',   &
                      dcas < 5.0e-2_wp, dcas)
   end subroutine test_be_near_saturation

   !---~---
   !   The stage's reported H (docs/science/numerical_scheme.md §5b) is the sensible flux
   ! g_ah c_p (T_cas - theta_atm) at its committed canopy air, c_p the heat capacity per kg of dry
   ! air at the mixing ratio of the air above (the kernel record's 11 g/kg, 2.0 % above the dry
   ! air's), under air at 290 K. Under the air the record's enthalpy was built at, 300 K, that
   ! flux and the exported vapour's enthalpy are all of the enthalpy the stage exports
   ! (docs/science/canopy_air_space_biophysics.md eq. (1a)), as the net radiation and the heat
   ! through the soil's bottom are all it takes in; and the reported H is the surfaces'
   ! sensible heat less what the canopy air stored, with none of the enthalpy E c_pd T_cas of
   ! air the vapour would displace from a box of fixed moist mass.
   !---~---
   subroutine test_be_reported_h()
      integer(ik), parameter :: N = 2_ik
      real(wp),    parameter :: DT = 900.0_wp
      type(march_state_t)  :: y, y_out
      type(frozen_t)       :: frozen
      type(surface_tend_t) :: surf_tend
      type(surface_source_slopes_t) :: slopes   ! none held: the stage takes its own
      type(stage_bflux_t)  :: bf
      real(wp)    :: t_cas1, h_expect, stored, excess, displaced
      integer(ik) :: nsl
      print '(a)', 'test_be_reported_h:'
      nsl = col%site%soil_profile%n_active
      call kernel_record(col%site, col%cfg%pft%hydraulics, N, y, frozen)
      frozen%cas%env%theta_atm = 290.0_wp                 ! [K] the air above, well below the canopy air
      call state_init(y, N, nsl, y_out)
      call backward_euler_stage(y, frozen, col%site, ec_default, N, nsl, DT, slopes, y_out, surf_tend, bf)
      t_cas1   = cas_enthalpy_to_temp(y_out%cas_enthalpy, y_out%cas_mixr)
      h_expect = frozen%cas%box%atm_conductance_enthalpy * cas_heat_capacity(frozen%cas%box%atm_mixing_ratio)    &
                 * (t_cas1 - frozen%cas%env%theta_atm)
      call check('backward_euler_stage: the reported H is g_ah c_p(r_atm) (T_cas - theta_atm)', bf%atm_heat_out,   &
                 h_expect, 1.0e-12_wp * abs(h_expect))
      call check_true('backward_euler_stage: a sensible flux to report', abs(h_expect) > 1.0_wp, h_expect)
      !--- Under the air the record's atmospheric enthalpy was built at.
      frozen%cas%env%theta_atm = 300.0_wp
      slopes%valid = .false.
      call backward_euler_stage(y, frozen, col%site, ec_default, N, nsl, DT, slopes, y_out, surf_tend, bf)
      t_cas1 = cas_enthalpy_to_temp(y_out%cas_enthalpy, y_out%cas_mixr)
      call check('backward_euler_stage: the enthalpy outflow is the reported H, the vapour''s enthalpy and the drainage''s', &
                 bf%whole_enth_out, bf%atm_heat_out + bf%atm_vap_enth_out + bf%drain_enth_out,                    &
                 1.0e-12_wp * (abs(bf%atm_heat_out) + abs(bf%atm_vap_enth_out) + abs(bf%drain_enth_out)))
      call check('backward_euler_stage: the vapour''s enthalpy is the net vapour export''s at the canopy air''s temperature', &
                 bf%atm_vap_enth_out, bf%atm_vap_out * enthalpy_vapor(t_cas1), 1.0e-12_wp * abs(bf%atm_vap_enth_out))
      call check('backward_euler_stage: the enthalpy inflow is the net radiation and the heat through the soil''s bottom', &
                 bf%whole_enth_in, bf%rad_net + bf%heat_bottom, 1.0e-12_wp * (abs(bf%rad_net) + abs(bf%heat_bottom)))
      !---~---
      !   The sensible heat the canopy air stored over the stage: its enthalpy change less its added
      ! vapour's enthalpy, on its dry-air mass.
      !---~---
      stored = frozen%cas%box%dry_air_mass * ((y_out%cas_enthalpy - y%cas_enthalpy)                              &
                                              - (y_out%cas_mixr - y%cas_mixr) * enthalpy_vapor(t_cas1)) / DT
      excess    = bf%atm_heat_out + stored - (bf%h_canopy + bf%h_ground)
      displaced = surf_tend%src_vap * cp_air * t_cas1
      call check_true('backward_euler_stage: the surfaces emit vapour (the next check is live)',                   &
                      displaced > 10.0_wp, displaced)
      call check_true('backward_euler_stage: the reported H and the stored heat are the surfaces'' sensible heat, ' // &
                      'within the vapour''s own warming', abs(excess) < 0.1_wp * displaced, excess)
   end subroutine test_be_reported_h

   !---~---
   !   ESDIRK2's second stage starts from an extrapolated base, which a stiff sink can carry below
   ! dry (docs/science/numerical_scheme.md §3). The stage is then evaluated at the base's canopy
   ! air clamped (clamp_cas_point), and its stores start from the base itself: the canopy air's
   ! vapour change from the base is the stage's own fluxes, as the ledgers book them. Handed the
   ! base's own canopy air as its evaluation point, the stage is the one without it, bit for bit.
   !---~---
   subroutine test_be_base_below_dry()
      integer(ik), parameter :: N = 2_ik
      real(wp),    parameter :: DT = 900.0_wp
      type(march_state_t)  :: y, base, y_out, y_ref
      type(frozen_t)       :: frozen
      type(surface_tend_t) :: surf_tend
      type(surface_source_slopes_t) :: slopes, slopes_ref, slopes_e   ! none held: each stage takes its own
      type(stage_bflux_t)  :: bf
      real(wp)    :: enth_e, mixr_e, m, change, booked
      integer(ik) :: nsl, nfire
      print '(a)', 'test_be_base_below_dry:'
      nsl = col%site%soil_profile%n_active
      call kernel_record(col%site, col%cfg%pft%hydraulics, N, y, frozen)
      m = frozen%cas%box%dry_air_mass
      !--- A base 2 g/kg below dry, at the record's canopy-air enthalpy.
      call state_init(y, N, nsl, base)
      base%cas_mixr = -0.002_wp
      enth_e = base%cas_enthalpy
      mixr_e  = base%cas_mixr
      nfire  = 0_ik
      call clamp_cas_point(enth_e, mixr_e, nfire=nfire)
      call check_true('clamp_cas_point: a canopy air below dry is moved into range', nfire == 1_ik .and.         &
                      mixr_e > 0.0_wp, mixr_e)
      call state_init(base, N, nsl, y_out)
      call backward_euler_stage(base, frozen, col%site, ec_default, N, nsl, DT, slopes, y_out, surf_tend, bf,    &
                                eval_enthalpy=enth_e, eval_mixr=mixr_e)
      change = m * (y_out%cas_mixr - base%cas_mixr)
      booked = (bf%cas_vap_in - bf%cas_vap_out) * DT
      print '(a,2es13.5)', '   vapour change from the base, and the stage''s fluxes [kg/m2]:', change, booked
      call check('backward_euler_stage: from a base below dry, the vapour change is the stage''s fluxes',          &
                 change, booked, 1.0e-10_wp * (abs(change) + abs(booked)))
      call check_true('backward_euler_stage: from a base below dry, the canopy air ends finite',                  &
                      y_out%cas_mixr == y_out%cas_mixr .and. y_out%cas_enthalpy == y_out%cas_enthalpy, y_out%cas_mixr)
      !--- In range, the evaluation point at the base's own canopy air is no change.
      call state_init(y, N, nsl, y_ref)
      call backward_euler_stage(y, frozen, col%site, ec_default, N, nsl, DT, slopes_ref, y_ref, surf_tend)
      call state_init(y, N, nsl, y_out)
      call backward_euler_stage(y, frozen, col%site, ec_default, N, nsl, DT, slopes_e, y_out, surf_tend,          &
                                eval_enthalpy=y%cas_enthalpy, eval_mixr=y%cas_mixr)
      call check_true('backward_euler_stage: evaluated at the base''s own canopy air, the same stage, bit for bit', &
                      y_out%cas_enthalpy == y_ref%cas_enthalpy .and. y_out%cas_mixr == y_ref%cas_mixr              &
                      .and. all(y_out%soil_energy(1:nsl) == y_ref%soil_energy(1:nsl)),                            &
                      y_out%cas_mixr - y_ref%cas_mixr)
   end subroutine test_be_base_below_dry

   !---~---
   !   The canopy-air Newton's merit weighs the two residuals each over its tolerance: a residual of
   ! one tolerance in either counts one, and a humidity residual ten tolerances off outweighs an
   ! enthalpy one at the tolerance, which a merit in the residuals' own units does not. The
   ! tolerances are a share of the march's, so tightening the march tightens them in proportion.
   !---~---
   subroutine test_surface_merit()
      real(wp), parameter :: DT = 900.0_wp, CAP = 15.0_wp, H = 3.0e5_wp, Q = 0.015_wp
      type(tol_set_t) :: tols, tight
      real(wp) :: one_h, one_q, tol_h, tol_q, tight_h, tight_q
      print '(a)', 'test_surface_merit:'
      call surface_tolerances(tols, H, Q, tol_h, tol_q)
      one_h = tol_h * CAP / DT        ! [W/m2] an enthalpy residual of one tolerance
      one_q = tol_q * CAP / DT        ! [kg/m2/s] a humidity residual of one tolerance
      call check('one tolerance of enthalpy counts one', surface_residual_merit(one_h, 0.0_wp, H, Q, DT, CAP, tols),  &
                 1.0_wp, 1.0e-12_wp)
      call check('one tolerance of humidity counts one', surface_residual_merit(0.0_wp, one_q, H, Q, DT, CAP, tols),  &
                 1.0_wp, 1.0e-12_wp)
      call check_true('a humidity residual ten tolerances off outweighs an enthalpy one at the tolerance',            &
                      surface_residual_merit(one_h, 0.0_wp, H, Q, DT, CAP, tols) < surface_residual_merit(0.0_wp,   &
                      10.0_wp * one_q, H, Q, DT, CAP, tols), one_q)
      tight%rtol = 0.1_wp * tols%rtol
      tight%atol = 0.1_wp * tols%atol
      call surface_tolerances(tight, H, Q, tight_h, tight_q)
      call check('a march ten times tighter holds the enthalpy ten times tighter', tight_h, 0.1_wp * tol_h,          &
                 1.0e-12_wp * tol_h)
      call check('and the humidity', tight_q, 0.1_wp * tol_q, 1.0e-12_wp * tol_q)
   end subroutine test_surface_merit

   !---~---
   !   The canopy air ESDIRK2's third stage is evaluated at (cas_extrapolate): the humidity and the
   ! temperature extrapolated in their logarithm. A stage-2 state that fell to a fifth of the
   ! start's humidity, extrapolated by 1 + sqrt(2) in a straight line, is below dry; in the logarithm
   ! it is 0.2^b of it, positive. For a small relative change the two agree to second order; with
   ! b = 1 it is the stage-2 state; a state that is not positive has no logarithm, and the stage
   ! is evaluated at stage 2's own and counted.
   !---~---
   subroutine test_cas_extrapolation()
      integer(ik), parameter :: N = 2_ik
      real(wp), parameter :: B = 2.4142135623730951_wp
      type(march_state_t) :: y, y2, y0
      type(frozen_t)      :: frozen
      real(wp)    :: h, q, t_e, small, lin
      integer(ik) :: nfall, nsl
      print '(a)', 'test_cas_extrapolation:'
      nsl = col%site%soil_profile%n_active
      call kernel_record(col%site, col%cfg%pft%hydraulics, N, y0, frozen)
      call state_init(y0, N, nsl, y)
      call state_init(y0, N, nsl, y2)
      y%cas_mixr  = 0.010_wp
      y%cas_enthalpy  = cas_temp_to_enthalpy(300.0_wp, y%cas_mixr)
      y2%cas_mixr = 0.002_wp
      y2%cas_enthalpy = cas_temp_to_enthalpy(290.0_wp, y2%cas_mixr)
      nfall = 0_ik
      call cas_extrapolate(y, y2, B, h, q, nfall)
      t_e = cas_enthalpy_to_temp(h, q)
      call check('cas_extrapolate: humidity falls by the ratio to the power b', q, 0.010_wp * 0.2_wp ** B, 1.0e-12_wp)
      call check('cas_extrapolate: temperature falls by the ratio to the power b', t_e, 300.0_wp * (290.0_wp / 300.0_wp) ** B, &
                 1.0e-9_wp)
      call check_true('cas_extrapolate: positive where the straight line is below dry',                         &
                      q > 0.0_wp .and. 0.010_wp + B * (0.002_wp - 0.010_wp) < 0.0_wp .and. nfall == 0_ik, q)
      call cas_extrapolate(y, y2, 1.0_wp, h, q, nfall)
      call check('cas_extrapolate: b = 1 is the second state''s humidity', q, y2%cas_mixr, 1.0e-15_wp)
      call check('cas_extrapolate: b = 1 is the second state''s temperature', cas_enthalpy_to_temp(h, q), 290.0_wp, 1.0e-9_wp)
      !--- A small relative change: the straight line's value to second order.
      y2%cas_mixr = 0.0101_wp
      y2%cas_enthalpy = cas_temp_to_enthalpy(300.3_wp, y2%cas_mixr)
      call cas_extrapolate(y, y2, B, h, q, nfall)
      small = 0.0101_wp / 0.010_wp - 1.0_wp
      lin = 0.010_wp + B * (0.0101_wp - 0.010_wp)
      call check('cas_extrapolate: close to the straight line for a small change', q, lin,                      &
                 B * (B - 1.0_wp) * small ** 2 * 0.010_wp)
      !--- No logarithm of a state that is not positive: stage 2's own, counted.
      y2%cas_mixr = -0.001_wp
      call cas_extrapolate(y, y2, B, h, q, nfall)
      call check_true('cas_extrapolate: a humidity below dry has no logarithm: stage 2''s own, counted',          &
                      nfall == 1_ik .and. q == y2%cas_mixr .and. h == y2%cas_enthalpy, q)
   end subroutine test_cas_extrapolation

   !--- One first-order backward-Euler column step (see section 4's header).
   subroutine be_euler_step(y, frozen, n, nsl, dt, y_out)
      type(march_state_t), intent(in)    :: y
      type(frozen_t),      intent(in)    :: frozen
      integer(ik),         intent(in)    :: n, nsl
      real(wp),            intent(in)    :: dt
      type(march_state_t), intent(inout) :: y_out
      type(surface_tend_t) :: surf_tend
      type(surface_source_slopes_t) :: slopes   ! none held: the stage takes its own
      call backward_euler_stage(y, frozen, col%site, ec_default, n, nsl, dt, slopes, y_out, surf_tend)
      call advance_plant_water(y, frozen, n, dt, surf_tend%transp_c(1:n), y_out)
   end subroutine be_euler_step

   !--- The explicit reference: nstep fixed Cash-Karp steps of dt, the 5th-order solution kept.
   subroutine march_rk45(y0, frozen, n, nsl, dt, nstep, y_out)
      type(march_state_t), intent(in)    :: y0
      type(frozen_t),      intent(in)    :: frozen
      integer(ik),         intent(in)    :: n, nsl, nstep
      real(wp),            intent(in)    :: dt
      type(march_state_t), intent(inout) :: y_out
      type(march_state_t) :: y, ytmp, yerr
      integer(ik) :: s
      call state_init(y0, n, nsl, y)
      do s = 1_ik, nstep
         call rk45_step(y, frozen, col%site, n, nsl, dt, ytmp, yerr)
         call state_init(ytmp, n, nsl, y)
      end do
      call state_init(y, n, nsl, y_out)
   end subroutine march_rk45

   !--- Scale the canopy air's three conductances to the atmosphere.
   subroutine ventilate(frozen, factor)
      type(frozen_t), intent(inout) :: frozen
      real(wp),       intent(in)    :: factor
      frozen%cas%box%atm_conductance_enthalpy = factor * frozen%cas%box%atm_conductance_enthalpy
      frozen%cas%box%atm_conductance_vapor    = factor * frozen%cas%box%atm_conductance_vapor
      frozen%cas%box%atm_conductance_co2      = factor * frozen%cas%box%atm_conductance_co2
   end subroutine ventilate

   !---~---
   !   5. THE STATE VECTOR. Its fields are enumerated in four routines (state_to_array,
   ! array_to_state, tend_to_array, state_entry_rules) and the combinators work on the flat
   ! array, so an omitted field is invisible three ways over: the compiler is silent, the
   ! ledgers still close (a field left at its default is a consistent zero), and the step
   ! controller reads a smaller error and takes a longer step. Fortran cannot enumerate a
   ! type's components, so each field, at every layer and every cohort, gets a distinct
   ! value and each operation's contract is asserted field by field. A new state field means
   ! new rows in same_state, fill_state and fill_tend.
   !---~---
   subroutine test_state_vector()
      integer(ik), parameter :: N = 2_ik, NL = 3_ik
      integer(ik), parameter :: NV = 3_ik + 2_ik*NL + 4_ik*N   ! the flat layout's length
      real(wp),    parameter :: BB = 0.25_wp
      type(march_state_t) :: a, b, out, expect
      type(march_tend_t)  :: k
      type(fast_dynamic_state_t) :: dyn
      real(wp)    :: v(NV)
      integer(ik) :: j, grp, n_norm, n_err
      logical     :: counted
      print '(a)', 'test_state_vector:'
      call fill_state(a, 1.0_wp)
      call fill_state(b, 0.25_wp)

      !--- state_init copies every field.
      call state_init(a, N, NL, out)
      call same_state('state_init', out, a)
      !--- ... into an output already sized, keeping its arrays.
      call state_init(b, N, NL, out)
      call same_state('state_init into a reused output', out, b)

      !--- state_sub differences every field: a - b = fill(1 - 0.25).
      call state_sub(a, b, N, NL, out)
      call fill_state(expect, 0.75_wp)
      call same_state('state_sub', out, expect)

      !---~---
      !   state_zero allocates and zeroes every field: surface water left unallocated is a field the norm
      ! cannot read, so the allocation is asserted, not just the values.
      !---~---
      call state_zero(N, NL, out)
      call check_true('state_zero: the tissue-water and surface-water fields allocated',                                    &
                      allocated(out%leaf_water_mass) .and. allocated(out%wood_water_mass)                          &
                      .and. allocated(out%leaf_surf_water) .and. allocated(out%wood_surf_water))
      call fill_state(expect, 0.0_wp)
      call same_state('state_zero', out, expect)

      !---~---
      !   state_err_diff: (a - b) - (b - a) = 2 (a - b) in the canopy air and the soil heat, which
      ! the march integrates; zero in the soil water, the tissue water, the surface water and the
      ! pond, which move by the water network's or the surface water's maps and are left out on
      ! purpose.
      !---~---
      call state_err_diff(a, b, b, a, N, NL, out)
      call fill_state(expect, 1.5_wp)
      expect%theta = 0.0_wp
      expect%leaf_water_mass = 0.0_wp
      expect%wood_water_mass = 0.0_wp
      expect%leaf_surf_water = 0.0_wp
      expect%wood_surf_water = 0.0_wp
      call same_state('state_err_diff', out, expect)

      !---~---
      !   state_accum adds a*k to every field.
      !---~---
      call fill_state(out, 1.0_wp)
      call fill_tend(k)
      call state_accum(out, 2.0_wp, k, N, NL)
      call fill_state(expect, 1.0_wp)
      expect%cas_enthalpy = expect%cas_enthalpy + 2.0_wp * k%d_cas_enthalpy
      expect%cas_mixr     = expect%cas_mixr      + 2.0_wp * k%d_cas_mixr
      expect%cas_co2      = expect%cas_co2      + 2.0_wp * k%d_cas_co2
      expect%soil_energy(1:NL) = expect%soil_energy(1:NL) + 2.0_wp * k%dedt(1:NL)
      expect%theta(1:NL)       = expect%theta(1:NL)       + 2.0_wp * k%dtheta_dt(1:NL)
      expect%leaf_water_mass = expect%leaf_water_mass + 2.0_wp * k%d_leaf_water_mass
      expect%wood_water_mass = expect%wood_water_mass + 2.0_wp * k%d_wood_water_mass
      expect%leaf_surf_water = expect%leaf_surf_water + 2.0_wp * k%d_leaf_surf_water
      expect%wood_surf_water = expect%wood_surf_water + 2.0_wp * k%d_wood_surf_water
      call same_state('state_accum', out, expect)

      !--- state_extrap blends every field: (1 - b) a + b b = fill(0.8125).
      call state_extrap(a, BB, b, N, NL, out)
      call fill_state(expect, (1.0_wp - BB) * 1.0_wp + BB * 0.25_wp)
      call same_state('state_extrap', out, expect)

      !---~---
      !   unpack_column_state, the commit: a field it omits never reaches the patch state at all.
      ! It writes 9 of the 11 fields, and leaves the pond, which each scheme commits from the
      ! water network, as it found it. can_temp is re-diagnosed from the committed enthalpy and
      ! humidity, whatever that is: the synthetic fill is not physical.
      !---~---
      allocate(dyn%leaf_water_mass(N), dyn%wood_water_mass(N), dyn%leaf_surf_water(N), dyn%wood_surf_water(N))
      dyn%leaf_water_mass = 0.0_wp
      dyn%wood_water_mass = 0.0_wp
      dyn%leaf_surf_water = 0.0_wp
      dyn%wood_surf_water = 0.0_wp
      call unpack_column_state(a, N, NL, dyn)
      call check('unpack: cas_enthalpy committed', dyn%cas%can_enthalpy, a%cas_enthalpy, 0.0_wp)
      call check('unpack: cas_mixr committed', dyn%cas%can_mixr, a%cas_mixr, 0.0_wp)
      call check('unpack: cas_co2 committed', dyn%cas%can_co2, a%cas_co2, 0.0_wp)
      call check('unpack: soil_energy committed, every layer',                                                    &
                 maxval(abs(dyn%soil%energy(1:NL) - a%soil_energy(1:NL))), 0.0_wp, 0.0_wp)
      call check('unpack: theta committed, every layer', maxval(abs(dyn%soil%theta(1:NL) - a%theta(1:NL))),  &
                 0.0_wp, 0.0_wp)
      call check('unpack: leaf_water_mass committed, every cohort',                                                &
                 maxval(abs(dyn%leaf_water_mass - a%leaf_water_mass)), 0.0_wp, 0.0_wp)
      call check('unpack: wood_water_mass committed, every cohort',                                                &
                 maxval(abs(dyn%wood_water_mass - a%wood_water_mass)), 0.0_wp, 0.0_wp)
      call check('unpack: leaf_surf_water committed, every cohort',                                                &
                 maxval(abs(dyn%leaf_surf_water - a%leaf_surf_water)), 0.0_wp, 0.0_wp)
      call check('unpack: wood_surf_water committed, every cohort',                                                &
                 maxval(abs(dyn%wood_surf_water - a%wood_surf_water)), 0.0_wp, 0.0_wp)
      call check('unpack: can_temp re-diagnosed from the committed enthalpy', dyn%cas%can_temp,                   &
                 cas_enthalpy_to_temp(a%cas_enthalpy, a%cas_mixr), 1.0e-12_wp)

      !---~---
      !   The layout: state_to_array places each field where state_entry_rules reads it, and the
      ! rules count the canopy air, the soil and the plant water in the step-size norm's groups
      ! (3 + 2*NL + 2*N entries) and the canopy air and the soil heat in the embedded error.
      !---~---
      call state_to_array(a, N, NL, v)
      call check('state_to_array: the canopy air first',                                                          &
                 maxval(abs(v(1:3) - [a%cas_enthalpy, a%cas_mixr, a%cas_co2])), 0.0_wp, 0.0_wp)
      call check('state_to_array: then the soil heat and water, layer by layer',                                  &
                 maxval(abs(v(4:3+2*NL) - [a%soil_energy(1:NL), a%theta(1:NL)])), 0.0_wp, 0.0_wp)
      call check('state_to_array: then the tissue water and the surface water, cohort by cohort',                 &
                 maxval(abs(v(4+2*NL:3+2*NL+4*N) - [(a%leaf_water_mass(j), a%wood_water_mass(j), j = 1_ik, N),     &
                                                     (a%leaf_surf_water(j), a%wood_surf_water(j), j = 1_ik, N)])),  &
                 0.0_wp, 0.0_wp)
      n_norm = 0_ik
      n_err = 0_ik
      do j = 1_ik, NV
         call state_entry_rules(j, N, NL, grp, counted)
         if (grp /= 0_ik) n_norm = n_norm + 1_ik
         if (counted)     n_err  = n_err  + 1_ik
      end do
      call check('state_entry_rules: the norm groups the canopy air, the soil and the plant water', real(n_norm, wp), &
                 real(3_ik + 2_ik*NL + 2_ik*N, wp), 0.0_wp)
      call check('state_entry_rules: the embedded error counts the canopy air and the soil heat', real(n_err, wp),  &
                 real(3_ik + NL, wp), 0.0_wp)
   end subroutine test_state_vector

   !---~---
   !   Every field, at every layer and every cohort, a distinct non-zero multiple of s, so an
   ! operation that copies the wrong field, or leaves one at its default, cannot pass by
   ! coincidence. The values are quarters, so the combinations above are exact.
   !---~---
   subroutine fill_state(y, s)
      type(march_state_t), intent(out) :: y
      real(wp),            intent(in)  :: s
      integer(ik), parameter :: N = 2_ik, NL = 3_ik
      integer(ik) :: j
      y%cas_enthalpy     = 11.0_wp * s
      y%cas_mixr         = 12.0_wp * s
      y%cas_co2          = 13.0_wp * s
      y%soil_energy = 0.0_wp
      y%theta = 0.0_wp
      do j = 1_ik, NL
         y%soil_energy(j) = (20.0_wp + real(j, wp)) * s
         y%theta(j)       = (30.0_wp + real(j, wp)) * s
      end do
      allocate(y%leaf_water_mass(N), y%wood_water_mass(N), y%leaf_surf_water(N), y%wood_surf_water(N))
      do j = 1_ik, N
         y%leaf_water_mass(j) = (40.0_wp + real(j, wp)) * s
         y%wood_water_mass(j) = (50.0_wp + real(j, wp)) * s
         y%leaf_surf_water(j) = (60.0_wp + real(j, wp)) * s
         y%wood_surf_water(j) = (70.0_wp + real(j, wp)) * s
      end do
   end subroutine fill_state

   subroutine fill_tend(t)
      type(march_tend_t), intent(out) :: t
      integer(ik), parameter :: N = 2_ik, NL = 3_ik
      integer(ik) :: j
      t%d_cas_enthalpy = 1.5_wp
      t%d_cas_mixr = 2.5_wp
      t%d_cas_co2 = 3.5_wp
      t%dedt = 0.0_wp
      t%dtheta_dt = 0.0_wp
      do j = 1_ik, NL
         t%dedt(j) = 4.0_wp + real(j, wp)
         t%dtheta_dt(j) = 5.0_wp + real(j, wp)
      end do
      allocate(t%d_leaf_water_mass(N), t%d_wood_water_mass(N), t%d_leaf_surf_water(N), t%d_wood_surf_water(N))
      do j = 1_ik, N
         t%d_leaf_water_mass(j) = 6.0_wp + real(j, wp)
         t%d_wood_water_mass(j) = 7.0_wp + real(j, wp)
         t%d_leaf_surf_water(j) = 8.0_wp + real(j, wp)
         t%d_wood_surf_water(j) = 9.0_wp + real(j, wp)
      end do
   end subroutine fill_tend

   !---~---
   !   x equals y in every field, every layer and every cohort (to round-off on the fill's
   ! magnitudes). Layers past the state's own are zero in both.
   !---~---
   subroutine same_state(tag, x, y)
      character(len=*),    intent(in) :: tag
      type(march_state_t), intent(in) :: x, y
      real(wp), parameter :: TOL = 1.0e-12_wp
      call check(tag//': cas_enthalpy', x%cas_enthalpy, y%cas_enthalpy, TOL)
      call check(tag//': cas_mixr', x%cas_mixr, y%cas_mixr, TOL)
      call check(tag//': cas_co2', x%cas_co2, y%cas_co2, TOL)
      call check(tag//': soil_energy, every layer', maxval(abs(x%soil_energy - y%soil_energy)), 0.0_wp, TOL)
      call check(tag//': theta, every layer', maxval(abs(x%theta - y%theta)), 0.0_wp, TOL)
      call check(tag//': leaf_water_mass, every cohort', maxval(abs(x%leaf_water_mass - y%leaf_water_mass)),       &
                 0.0_wp, TOL)
      call check(tag//': wood_water_mass, every cohort', maxval(abs(x%wood_water_mass - y%wood_water_mass)),       &
                 0.0_wp, TOL)
      call check(tag//': leaf_surf_water, every cohort', maxval(abs(x%leaf_surf_water - y%leaf_surf_water)),       &
                 0.0_wp, TOL)
      call check(tag//': wood_surf_water, every cohort', maxval(abs(x%wood_surf_water - y%wood_surf_water)),       &
                 0.0_wp, TOL)
   end subroutine same_state

   !--- 6. THE ERROR CONTROL (ed_fast_integ_control).

   !---~---
   !   One tolerance set for every adaptive error estimate in the fast loop: build_tol_set is the
   ! single authority, the schemes take their error control from it (build_error_control) and
   ! the water network its GRP_THETA pair. A whole-model comparison cannot see this wiring (a
   ! tolerance change that flips no sub-step decision is byte-identical), so it is asserted
   ! directly, the atol_scale dial included: rtol alone saturates once atol dominates the
   ! atol + rtol|y| denominator.
   !---~---
   subroutine test_tolerance_set()
      type(ed_config_t)     :: c
      type(tol_set_t)       :: t, t1
      type(error_control_t) :: ec
      print '(a)', 'test_tolerance_set:'
      c = col%cfg
      t1 = build_tol_set(c)
      call check_true('build_tol_set: every group takes [fast].rtol', all(t1%rtol == c%rtol), maxval(abs(t1%rtol - c%rtol)))
      call check_true('build_tol_set: the theta group takes [fast].water_atol', t1%atol(GRP_THETA) == c%water_atol,  &
                      t1%atol(GRP_THETA))
      c%rtol       = 1.0e-7_wp
      c%atol_scale = 1.0e-2_wp
      t = build_tol_set(c)
      call check_true('build_tol_set: rtol sets every group', all(t%rtol == 1.0e-7_wp), maxval(abs(t%rtol - 1.0e-7_wp)))
      call check_true('build_tol_set: atol_scale multiplies every group''s atol', all(t%atol == 1.0e-2_wp * t1%atol), &
                      maxval(abs(t%atol - 1.0e-2_wp * t1%atol)))
      !---~---
      !   The soil heat has no integrator tolerance: its solve is one backward-Euler step and its
      ! accuracy is GRP_SE's. What the dial must still reach is the soil heat's budget stop, a
      ! closure threshold outside the groups, which atol_scale scales directly.
      !---~---
      ec = build_error_control(c)
      call check_true('build_error_control: atol_scale reaches the soil heat''s budget stop',                      &
                      ec%soil_energy_budget_atol == c%soil_energy_budget_atol * 1.0e-2_wp, ec%soil_energy_budget_atol)
   end subroutine test_tolerance_set

   !---~---
   !   The grouped error norm (state_wrms_grouped, docs/science/numerical_scheme.md eq. (3)): the
   ! RMS over the entries the march integrates, the canopy air and the soil heat, of each
   ! entry's difference in units of its group's tolerance, atol + rtol*|y_ref|. On the kernel
   ! record's state, whose magnitudes are physical, so a one-atol difference is well resolved.
   !---~---
   subroutine test_error_norm()
      integer(ik), parameter :: N = 2_ik, N_MANY = 6_ik
      type(march_state_t) :: y, a, y_neg, y_zero, y_many, a_many
      type(frozen_t)      :: frozen
      type(tol_set_t)     :: t_abs, t_rel
      real(wp)            :: e1
      integer(ik)         :: j, nsl
      print '(a)', 'test_error_norm:'
      nsl = col%site%soil_profile%n_active
      call kernel_record(col%site, col%cfg%pft%hydraulics, N, y, frozen)
      y%leaf_surf_water = 0.1_wp
      y%wood_surf_water = 0.2_wp
      t_abs%rtol = 0.0_wp
      t_rel%atol = 0.0_wp
      t_rel%rtol = 1.0e-3_wp

      call check('state_wrms_grouped: no difference, no error', state_wrms_grouped(y, y, y, N, nsl, t_abs), 0.0_wp, &
                 0.0_wp)
      !---~---
      !   What the march does not integrate is left out: the soil water and the plant water move at
      ! the water network's rate, the surface water by its map.
      !---~---
      call state_init(y, N, nsl, a)
      a%theta = 0.5_wp * a%theta
      a%leaf_water_mass = 0.5_wp * a%leaf_water_mass
      a%wood_water_mass = 0.5_wp * a%wood_water_mass
      a%leaf_surf_water = 0.5_wp * a%leaf_surf_water
      a%wood_surf_water = 0.5_wp * a%wood_surf_water
      call check('state_wrms_grouped: the soil and plant water and the surface water are left out',                &
                 state_wrms_grouped(a, y, y, N, nsl, t_abs), 0.0_wp, 0.0_wp)
      !---~---
      !   One tolerance unit in every counted entry is an error of 1, with each group's own unit: the
      ! groups' atols span nine orders of magnitude, so a group read with another's is far off.
      !---~---
      call state_init(y, N, nsl, a)
      a%cas_enthalpy = y%cas_enthalpy + t_abs%atol(GRP_ENTH)
      a%cas_mixr     = y%cas_mixr      - t_abs%atol(GRP_MIXR)
      a%cas_co2      = y%cas_co2      + t_abs%atol(GRP_CO2)
      a%soil_energy(1:nsl) = y%soil_energy(1:nsl) - t_abs%atol(GRP_SE)
      call check('state_wrms_grouped: one atol in every counted entry is 1', state_wrms_grouped(a, y, y, N, nsl, t_abs), &
                 1.0_wp, 1.0e-9_wp)
      call state_init(y, N, nsl, a)
      a%cas_enthalpy = y%cas_enthalpy * (1.0_wp + t_rel%rtol(GRP_ENTH))
      a%cas_mixr     = y%cas_mixr      * (1.0_wp + t_rel%rtol(GRP_MIXR))
      a%cas_co2      = y%cas_co2      * (1.0_wp + t_rel%rtol(GRP_CO2))
      a%soil_energy(1:nsl) = y%soil_energy(1:nsl) * (1.0_wp + t_rel%rtol(GRP_SE))
      e1 = state_wrms_grouped(a, y, y, N, nsl, t_rel)
      call check('state_wrms_grouped: one rtol of |y_ref| in every counted entry is 1', e1, 1.0_wp, 1.0e-9_wp)
      !--- The relative part scales with y_ref's magnitude, whatever its sign.
      call state_zero(N, nsl, y_zero)
      call state_sub(y_zero, y, N, nsl, y_neg)
      call check('state_wrms_grouped: the relative scale is |y_ref|', state_wrms_grouped(a, y, y_neg, N, nsl, t_rel), &
                 e1, 1.0e-12_wp)
      !---~---
      !   Six cohorts do not dilute the same canopy-air and soil-heat error: their entries are not
      ! counted.
      !---~---
      call kernel_record(col%site, col%cfg%pft%hydraulics, N_MANY, y_many, frozen)
      call state_init(y_many, N_MANY, nsl, a_many)
      a_many%cas_enthalpy = a%cas_enthalpy
      a_many%cas_mixr     = a%cas_mixr
      a_many%cas_co2      = a%cas_co2
      a_many%soil_energy  = a%soil_energy
      call check('state_wrms_grouped: six cohorts do not dilute the error',                                        &
                 state_wrms_grouped(a_many, y_many, y_many, N_MANY, nsl, t_rel), e1, 1.0e-12_wp)
      !--- Twice the difference, twice the error.
      call state_init(y, N, nsl, a)
      do j = 1_ik, nsl
         a%soil_energy(j) = y%soil_energy(j) + 2.0_wp * real(j, wp) * t_abs%atol(GRP_SE)
      end do
      e1 = state_wrms_grouped(a, y, y, N, nsl, t_abs)
      do j = 1_ik, nsl
         a%soil_energy(j) = y%soil_energy(j) + 4.0_wp * real(j, wp) * t_abs%atol(GRP_SE)
      end do
      call check('state_wrms_grouped: twice the difference, twice the error',                                      &
                 state_wrms_grouped(a, y, y, N, nsl, t_abs), 2.0_wp * e1, 1.0e-9_wp * e1)
   end subroutine test_error_norm

   !---~---
   !   The step factor (step_control_factor, docs/science/numerical_scheme.md eq. (4)) takes the
   ! embedded estimate's order and the growth limits from the error control: a step whose
   ! local error, of order p + 1 in the step, is 2^(p+1) tolerances is halved (times the
   ! safety factor), for ESDIRK2's first-order estimate and RK45's fourth-order one; an exact
   ! step grows by the control's fmax and a wild one shrinks by its fmin; and a larger error
   ! never gives a larger step. The I controller's own law is test_numerics'.
   !---~---
   subroutine test_step_factor()
      type(error_control_t) :: ec
      real(wp)    :: fac(40), err
      integer(ik) :: j
      print '(a)', 'test_step_factor:'
      ec%p_order = 1_ik
      call check('step_control_factor: a first-order estimate 4 tolerances off halves the step',                  &
                 step_control_factor(4.0_wp, ec), 0.5_wp * ec%safety, 1.0e-12_wp)
      ec%p_order = RK45_P_ORDER
      call check('step_control_factor: RK45''s fourth-order estimate 32 tolerances off halves the step',          &
                 step_control_factor(2.0_wp ** (RK45_P_ORDER + 1_ik), ec), 0.5_wp * ec%safety, 1.0e-12_wp)
      ec%fmin = 0.1_wp
      ec%fmax = 10.0_wp
      call check_true('step_control_factor: the control''s own limits bound it (an exact step, a wild one)',      &
                      step_control_factor(0.0_wp, ec) == ec%fmax                                          &
                      .and. step_control_factor(1.0e30_wp, ec) == ec%fmin,                                &
                      step_control_factor(0.0_wp, ec))
      do j = 1_ik, size(fac, kind=ik)
         err = 10.0_wp ** (-6.0_wp + 0.3_wp * real(j - 1_ik, wp))
         fac(j) = step_control_factor(err, ec)
      end do
      call check_true('step_control_factor: a larger error never gives a larger step', all(fac(2:) <= fac(:39)),   &
                      maxval(fac(2:) - fac(:39)))
   end subroutine test_step_factor

   !--- 7. THE WATER NETWORK'S STORES (ed_fast_integ_derivs: set_water_state, water_derivs)

   !---~---
   !   Each cohort's wood and leaves are read on its own PFT's pressure-volume curves (docs/
   ! science/soil_plant_water.md §1). The fixture's 20 cm tree, once of PFT 1 and once of PFT 2,
   ! in one column, each holding the water of PSI_WOOD in its wood and of PSI_LEAF in its leaves
   ! on its own curves: the network's state made from that water and evaluated there puts every
   ! store at its potential, holding its water. The fixture's PFTs differ in every curve
   ! parameter, so PFT 2's wood water read on PFT 1's curve sits at another potential. The step's
   ! drive (the soil's ice, the ground, the stomata's demand) is the frozen build's.
   !---~---
   subroutine test_water_curves_per_pft()
      integer(ik), parameter :: N = 2_ik
      integer(ik), parameter :: PFTS(N) = [1_ik, 2_ik]
      real(wp),    parameter :: PSI_WOOD = -0.6_wp, PSI_LEAF = -1.2_wp   ! [MPa]
      type(fast_column_t) :: two
      type(frozen_t)      :: fz
      type(march_state_t) :: ys
      real(wp)            :: leaf_w(N), wood_w(N), psi_off
      character(len=5)    :: tag
      integer(ik)         :: i, nsl
      print '(a)', 'test_water_curves_per_pft:'
      two = col
      call static_state_fixture(two%static, two%cfg%pft, PFTS, [20.0_wp, 20.0_wp], [0.0224_wp, 0.0224_wp],          &
                                two%site%soil_profile)
      two%static%geom              = col%static%geom
      two%static%wind_ratio        = col%static%wind_ratio(1)
      two%static%z_top             = col%static%z_top
      call ensure_output_capacity(two%out, N, .false.)
      call ensure_forcing_capacity(two%forcing, N)
      two%forcing%abs_sw_wood = 0.0_wp
      two%forcing%abs_lw_wood = 0.0_wp
      call reset_column(two)
      call set_noon_forcing(two)
      call frozen_record(two, fz, ys)
      nsl = two%site%soil_profile%n_active
      associate (s => two%static, hyd => two%cfg%pft%hydraulics, water => two%ws%water)
         do i = 1_ik, N
            wood_w(i) = tissue_psi_to_water(PSI_WOOD, hyd%pft(PFTS(i))%wood_curve, s%bwood_water(i))
            leaf_w(i) = tissue_psi_to_water(PSI_LEAF, hyd%pft(PFTS(i))%leaf_curve, s%bleaf(i))
         end do
         call set_water_state(s, two%site%soil_profile, hyd, two%dynamic%soil%theta(1:nsl),                    &
                              fz%water_drive%ice(1:nsl), 0.0_wp, leaf_w, wood_w, water)
         call water_derivs(s, two%site%soil_profile, two%site%soil, hyd, fz%water_drive, water%state%tau_soil,       &
                           water%state%tau_coh, water%ev(1), water%sys, .false.)
         do i = 1_ik, N
            write(tag, '(a,i0)') 'PFT ', s%pft(i)
            call check('water_derivs: '//tag//'''s wood at its water''s potential on its own curve',                &
                       water%ev(1)%psi_coh(WOOD, i), PSI_WOOD, 1.0e-9_wp)
            call check('water_derivs: '//tag//'''s wood holds its water', water%ev(1)%water_coh(WOOD, i),             &
                       wood_w(i) * s%nplant(i), 1.0e-12_wp * wood_w(i) * s%nplant(i))
            call check('water_derivs: '//tag//'''s leaves at their water''s potential on their own curve',           &
                       water%ev(1)%psi_coh(LEAF, i), PSI_LEAF, 1.0e-9_wp)
            call check('water_derivs: '//tag//'''s leaves hold their water', water%ev(1)%water_coh(LEAF, i),          &
                       leaf_w(i) * s%nplant(i), 1.0e-12_wp * leaf_w(i) * s%nplant(i))
         end do
         psi_off = tissue_water_to_psi(wood_w(2), hyd%pft(PFTS(1))%wood_curve, s%bwood_water(2)) - PSI_WOOD
         call check_true('water_derivs: PFT 2''s wood water read on PFT 1''s curve sits at another potential',        &
                         abs(psi_off) > 0.01_wp, psi_off)
      end associate
   end subroutine test_water_curves_per_pft

   !--- 8. THE STAGE NEWTON ON REUSED SOURCE SLOPES (newton_surface_solve, surface_source_slopes)

   !---~---
   !   A patch's day hands each stage's Newton the source slopes an earlier stage took. Handed the
   ! slopes of another state, the Newton converges to the solution it reaches on slopes it takes
   ! itself, and within SURFACE_NEWTON_MAX + 2 steps: a full Newton's, the step the stale slopes
   ! are tried on, and the one more a solve may take after a step on held slopes. Eleven stage
   ! problems (stage_problem): canopy air dry, humid, near and across saturation; transpiration
   ! held and not; wet leaves and wood; and a snow pack on each branch of its balance. Each is
   ! solved on its own slopes and on the slopes of each other problem's start, at an ESDIRK2
   ! stage's step and at a whole fast step. Two solutions are within the Newton's tolerance of
   ! each other when the residual their difference makes, through the Jacobian at one of them, is
   ! within two of the tolerances the Newton holds each solution's residual to. Measured as states
   ! instead, the humidity may differ by about two of its tolerances when the enthalpy differs by
   ! a fraction of its own, since the enthalpy's tolerance is the looser.
   !---~---
   subroutine test_stage_newton_stale_slopes()
      integer(ik), parameter :: N = 2_ik, NPROB = 11_ik
      real(wp),    parameter :: DTS(2) = [0.2928932188134524_wp * 900.0_wp, 900.0_wp]   ! [s] a stage, a fast step
      type(march_state_t)           :: y(NPROB)
      type(frozen_t)                :: frozen(NPROB)
      real(wp)                      :: t_ground(NPROB)
      type(surface_source_slopes_t) :: start_slopes(NPROB), slopes, at_ref
      type(tol_set_t)               :: tols   ! the default march's, whose share the Newton is held to
      type(surface_state_t)         :: ys
      type(surface_tend_t)          :: f
      real(wp)    :: dt, h_ref, q_ref, h, q, worst_dev, j11, j12, j21, j22, dist
      integer(ik) :: i, j, k, steps, worst_steps
      logical     :: ok, own_ok, stale_ok, branch_ok
      print '(a)', 'test_stage_newton_stale_slopes:'
      do i = 1_ik, NPROB
         call stage_problem(i, N, y(i), frozen(i), t_ground(i))
         ys%cas_enthalpy = y(i)%cas_enthalpy
         ys%cas_mixr     = y(i)%cas_mixr
         ys%cas_co2      = y(i)%cas_co2
         call surface_derivs(ys, frozen(i)%cas, frozen(i)%tissue, frozen(i)%veg_surface, frozen(i)%ground, frozen(i)%stack, &
                             t_ground(i), N, f)
         call surface_source_slopes(ys%cas_enthalpy, ys%cas_mixr, ys%cas_co2, frozen(i)%cas, frozen(i), t_ground(i), &
                                    f, N, start_slopes(i))
      end do
      own_ok      = .true.
      stale_ok    = .true.
      branch_ok   = .true.
      worst_dev   = 0.0_wp
      worst_steps = 0_ik
      do k = 1_ik, size(DTS, kind=ik)
         dt = DTS(k)
         do i = 1_ik, NPROB
            associate (fz => frozen(i), box => frozen(i)%cas%box)
               slopes = surface_source_slopes_t()
               call newton_surface_solve(y(i), fz%cas, fz, t_ground(i), N, dt, box%dry_air_mass,                &
                                         box%atm_conductance_enthalpy, box%atm_conductance_vapor, tols, slopes, f,   &
                                         h_ref, q_ref, steps, ok)
               own_ok = own_ok .and. ok
               !--- The Jacobian at this solution, through which another solution's distance from it is measured.
               ys%cas_enthalpy = h_ref
               ys%cas_mixr     = q_ref
               ys%cas_co2      = y(i)%cas_co2
               call surface_derivs(ys, fz%cas, fz%tissue, fz%veg_surface, fz%ground, fz%stack, t_ground(i), N, f)
               call surface_source_slopes(h_ref, q_ref, ys%cas_co2, fz%cas, fz, t_ground(i), f, N, at_ref)
               call surface_jacobian(at_ref, box%dry_air_mass / dt, box%atm_conductance_enthalpy,              &
                                     box%atm_conductance_vapor, j11, j12, j21, j22)
               if (i >= SNOW_FIRST) branch_ok = branch_ok .and. pack_on_branch(i, fz, h_ref, q_ref, t_ground(i))
               do j = 1_ik, NPROB
                  if (j == i) cycle
                  slopes = start_slopes(j)
                  call newton_surface_solve(y(i), fz%cas, fz, t_ground(i), N, dt, box%dry_air_mass,             &
                                            box%atm_conductance_enthalpy, box%atm_conductance_vapor, tols, slopes,   &
                                            f, h, q, steps, ok)
                  stale_ok    = stale_ok .and. ok
                  worst_steps = max(worst_steps, steps)
                  dist = surface_residual_scaled(j11 * (h - h_ref) + j12 * (q - q_ref),                           &
                                                 j21 * (h - h_ref) + j22 * (q - q_ref), h_ref, q_ref, dt,         &
                                                 box%dry_air_mass, tols)
                  worst_dev   = max(worst_dev, dist)
               end do
            end associate
         end do
      end do
      call check_true('newton_surface_solve: converges on slopes it takes itself, every problem', own_ok)
      call check_true('stage problems: each snow pack ends the step on the branch it was set on', branch_ok)
      call check_true('newton_surface_solve: converges on every other problem''s slopes', stale_ok)
      call check_true('newton_surface_solve: on stale slopes within SURFACE_NEWTON_MAX + 2 steps',                   &
                      worst_steps <= SURFACE_NEWTON_MAX + 2_ik, real(worst_steps, wp))
      call check_true('newton_surface_solve: stale slopes reach its own solution within 2 tolerances',               &
                      worst_dev <= 2.0_wp, worst_dev)
   end subroutine test_stage_newton_stale_slopes

   !---~---
   !   Stage problem k of test_stage_newton_stale_slopes, on the kernel record: its canopy air, its
   ! surfaces, the atmosphere it vents to and the soil-top temperature its ground sees. 1 is the
   ! kernel record, transpiration held; from 2 on, transpiration follows the canopy air: 2 as the
   ! kernel record; 3 dry, hot air; 4 humid air; 5 and 6 a night at 99.5 % and 103 % of
   ! saturation; 7 wet leaves and wood; SNOW_FIRST on, a snow pack (snow_problem).
   !---~---
   subroutine stage_problem(k, n, y, frozen, t_ground)
      integer(ik),         intent(in)  :: k, n
      type(march_state_t), intent(out) :: y
      type(frozen_t),      intent(out) :: frozen
      real(wp),            intent(out) :: t_ground   ! [K]
      real(wp) :: qsat
      call kernel_record(col%site, col%cfg%pft%hydraulics, n, y, frozen)
      t_ground = 296.0_wp
      frozen%tissue%transp_held = (k == 1_ik)
      select case (k)
      case (3_ik)
         call set_canopy_air(y, 305.0_wp, 0.004_wp)
         call set_atmosphere(frozen, 307.0_wp, 0.0035_wp)
         frozen%tissue%t_leaf0 = 306.0_wp
         t_ground = 302.0_wp
      case (4_ik)
         call set_canopy_air(y, 297.0_wp, 0.92_wp * sat_mixing_ratio(297.0_wp, frozen%cas%press))
      case (5_ik, 6_ik)
         frozen%tissue%abs_sw    = 0.0_wp
         frozen%tissue%abs_lw    = -50.0_wp
         frozen%tissue%t_leaf0   = 294.0_wp
         frozen%ground%rnet_soil = -40.0_wp
         call set_atmosphere(frozen, 294.0_wp, 0.99_wp * sat_mixing_ratio(294.0_wp, frozen%cas%press))
         qsat = sat_mixing_ratio(295.0_wp, frozen%cas%press)
         call set_canopy_air(y, 295.0_wp, merge(0.995_wp, 1.03_wp, k == 5_ik) * qsat)
         t_ground = 295.5_wp
      case (7_ik)
         frozen%veg_surface%f_wet_c     = 0.6_wp
         frozen%veg_surface%g_surf_leaf = 0.01_wp * kernel_lai(size(frozen%tissue%abs_sw, kind=ik))
         frozen%veg_surface%g_surf_wood = 0.005_wp
         frozen%tissue%h_coeff_w        = 10.0_wp
         frozen%tissue%abs_sw_wood      = 30.0_wp
         frozen%tissue%wood_hcap_per_dt = 1.0e4_wp / 900.0_wp
      case (SNOW_FIRST:)
         call snow_problem(k, y, frozen, t_ground)
      end select
      call build_surface_stack(frozen%ground, frozen%stack)   ! the ground's stack from the problem's ground
   end subroutine stage_problem

   !---~---
   !   The snow problems of stage_problem: a pack over 60 % of the ground under cold canopy air,
   ! leaves and atmosphere, set on one branch of its balance -- SNOW_FIRST ice well below freezing,
   ! then a pack melting with 40 % of it liquid, then all liquid above freezing, then a trace
   ! under dry, well-ventilated air that sublimates away within the step.
   !---~---
   subroutine snow_problem(k, y, frozen, t_ground)
      integer(ik),         intent(in)    :: k
      type(march_state_t), intent(inout) :: y
      type(frozen_t),      intent(inout) :: frozen
      real(wp),            intent(out)   :: t_ground   ! [K]
      real(wp), parameter :: T_AIR(0:3)  = [265.0_wp, 276.0_wp, 279.0_wp, 270.0_wp]     ! [K] the canopy air's
      real(wp), parameter :: RH(0:3)     = [0.8_wp, 0.85_wp, 0.85_wp, 0.3_wp]           ! [-] its relative humidity
      real(wp), parameter :: SWE(0:3)    = [30.0_wp, 30.0_wp, 30.0_wp, 2.0e-4_wp]       ! [kg/m2]
      real(wp), parameter :: T_PACK(0:3) = [263.0_wp, t_3ple, 274.0_wp, 268.0_wp]       ! [K]
      real(wp), parameter :: FLIQ(0:3)   = [0.0_wp, 0.4_wp, 1.0_wp, 0.0_wp]             ! [-] its liquid share
      real(wp), parameter :: T_SOIL(0:3) = [270.0_wp, t_3ple, 274.0_wp, 270.0_wp]       ! [K]
      integer(ik) :: b
      b = k - SNOW_FIRST
      call set_canopy_air(y, T_AIR(b), RH(b) * sat_mixing_ratio(T_AIR(b), frozen%cas%press))
      call set_atmosphere(frozen, T_AIR(b) - 1.0_wp, 0.9_wp * y%cas_mixr)
      frozen%tissue%abs_sw  = 0.2_wp * frozen%tissue%abs_sw
      frozen%tissue%t_leaf0 = T_AIR(b)
      frozen%tissue%t_wood0 = T_AIR(b)
      associate (g => frozen%ground)
         g%rnet_soil   = 10.0_wp
         g%soil_evap   = 0.0_wp
         g%sw_surface(WATER_LAYER) = 30.0_wp
         g%lw_down     = stefan_boltzmann * (T_AIR(b) - 8.0_wp) ** 4
         g%r_soil_top  = 0.05_wp / 1.5_wp
         g%water_cover     = 0.6_wp
         g%dt          = 900.0_wp
         if (b == 3_ik) g%ggnet = 0.05_wp
         g%pack(1)%water        = SWE(b)
         g%pack(1)%energy       = temp_to_internal_energy(0.0_wp, SWE(b), T_PACK(b), FLIQ(b))
         g%pack(1)%depth        = SWE(b) / 250.0_wp   ! [kg/m3] a settled pack's density
         g%pack(1)%temp         = T_PACK(b)
         g%pack(1)%fliq         = FLIQ(b)
      end associate
      t_ground = T_SOIL(b)
   end subroutine snow_problem

   !---~---
   !   Snow problem k's pack once it takes the step's exchange with canopy air at (h, q): on the
   ! branch snow_problem set it on. A pack that sublimates away is left with what its supply curve
   ! leaves of it, exp(-demand / supply) of its water, so it is gone when that is below a billionth.
   !---~---
   logical function pack_on_branch(k, frozen, h, q, t_ground) result(on)
      integer(ik),    intent(in) :: k
      type(frozen_t), intent(in) :: frozen
      real(wp),       intent(in) :: h, q, t_ground   ! [J/kg], [kg/kg] of dry air, [K]
      type(surface_env_t) :: env
      type(surface_layer_t) :: pack
      real(wp) :: h_ground, le_ground, g_top, ground_rad
      type(store_exchange_t) :: stores
      integer(ik) :: it_stack, fb_stack
      real(wp) :: water0
      env            = frozen%ground
      env%can_temp   = cas_enthalpy_to_temp(h, q)
      env%can_shv    = mixing_ratio_to_specific_humidity(q)
      env%rho_air    = frozen%cas%rho
      env%cp_cas     = frozen%cas%cp
      env%press      = frozen%cas%press
      env%t_soil_top = t_ground
      call ground_surface_exchange(env, h_ground, le_ground, g_top, ground_rad, stores, it_stack, fb_stack)
      pack = env%pack(1)
      water0 = pack%water
      call water_layer_commit(pack, env%dt * stores%energy_in(WATER_LAYER), env%dt * stores%vapour_out(WATER_LAYER), &
                              ground_store_t(), 0.0_wp, ground_store_t(), water_layer_ice(pack), env%params)
      select case (k - SNOW_FIRST)
      case (0_ik)
         on = pack%temp < t_3ple                                     ! the ice line
      case (1_ik)
         on = pack%fliq > 0.0_wp .and. pack%fliq < 1.0_wp    ! the plateau at the triple point
      case (2_ik)
         on = pack%temp > t_3ple                                     ! the liquid line
      case default
         on = pack%water <= 1.0e-9_wp * water0                       ! sublimated away
      end select
   end function pack_on_branch

   !--- Canopy air at temperature t [K] and mixing ratio q [kg/kg dry air].
   subroutine set_canopy_air(y, t, q)
      type(march_state_t), intent(inout) :: y
      real(wp),            intent(in)    :: t, q
      y%cas_enthalpy = cas_temp_to_enthalpy(t, q)
      y%cas_mixr     = q
   end subroutine set_canopy_air

   !--- The atmosphere the canopy air vents to, at temperature t [K] and mixing ratio q [kg/kg dry air].
   subroutine set_atmosphere(frozen, t, q)
      type(frozen_t), intent(inout) :: frozen
      real(wp),       intent(in)    :: t, q
      frozen%cas%box%atm_enthalpy          = cas_temp_to_enthalpy(t, q)
      frozen%cas%box%atm_mixing_ratio = q
   end subroutine set_atmosphere

   elemental logical function ieee_ok(x)
      real(wp), intent(in) :: x
      ieee_ok = (x == x) .and. (abs(x) < huge(1.0_wp))
   end function ieee_ok

end program test_fast_integ_kernels
