! SPDX-License-Identifier: Apache-2.0
!---~---
!   test_fast_integ_guards -- what a fast step's answer must not depend on, so that the work that
! makes the step cheaper can be checked bit for bit (ed_fast_integ_stepper: fast_step; the step's
! workspace, fast_workspace_t; docs/science/numerical_scheme.md §6b).
!   1. A REUSED WORKSPACE GIVES A FRESH ONE'S STEP: a workspace that stepped another state of the
!      column (a cold snap), its stage slopes cleared as the driver clears them when each patch's
!      day starts, steps the column bit for bit as a workspace that never stepped; the frozen
!      record it rebuilds from the last step's included.
!   2. A WARM WORKSPACE RESIZES: one warmed on two cohorts steps one, and one warmed on one steps
!      two, bit for bit as a fresh workspace does; and one warmed on a deep soil steps a shallow
!      one, and one warmed on a shallow soil a deep one, as a thread's workspace passes from one
!      polygon to another over a run (ed_fast_dynamics, fast_threads_t).
!   3. THE REPORT CHANGES NOTHING: the step with the numerics report on (its phase timers, solve
!      counts and register) is bit for bit the step with it off; off, nothing is timed, counted or
!      booked, and on, the records count what the steps did.
!   4. THE EXACT SKIPS CHANGE NOTHING: the hours from night through dawn, a shower falling on dry
!      crowns in the middle, step bit for bit with the step's exact skips on and off (the patch's
!      day, fast_day_t: exact_skips): the leaves in the dark, the dry crowns with nothing falling.
!   5. THE DAY IS THE DAY'S: the patch's day built once and kept over those hours steps bit for bit
!      as one rebuilt before every step.
!   same_column, the bit-for-bit comparison of two columns' states and reported fluxes, is the
! scaffold an exact skip's test uses: the step with the skip against the step without it.
!---~---
program test_fast_integ_guards
   use ed_kinds,                only : wp, ik, lk
   use ed_fast_state,           only : static_state_fixture
   use ed_fast_integ_types,     only : ensure_output_capacity, ensure_forcing_capacity
   use ed_fast_integ_march,     only : surface_source_slopes_t
   use ed_phase_timers,         only : PH_STEP_FROZEN, PH_STEP_WATER, PH_STEP_MARCH, PH_STEP_COMMIT
   use ed_solve_counts,         only : SC_FAST_STEP, SC_COHORT_STEP, SC_TISSUE_COHORT, SC_TISSUE_SWEEP, &
                                       SC_MARCH_TRIAL, SC_CAS_SOLVE
   use ed_correction_register,  only : FIX_HELD_LATENT
   use ed_test_fast_fixture,    only : fast_column_t, make_fast_column, gather_column, reset_column, step_column,  &
                                       set_diurnal_forcing, set_noon_forcing, set_coldsnap_forcing, DT_FAST,        &
                                       STEPS_PER_HOUR
   use ed_test_assert,          only : check_true, check_int, test_report
   use ed_test_soil_grid,       only : geometric_layer_bottoms
   use ed_site_state_vars,      only : make_site_surface
   use ed_soil_params,          only : soil_params_t
   implicit none

   integer(ik), parameter :: N_STEP = 2_ik * STEPS_PER_HOUR   ! the steps each comparison takes
   integer(ik), parameter :: NSL_SHALLOW = 4_ik                ! the shallow soil's layers

   call test_reuse_equals_fresh()
   call test_warm_resize()
   call test_report_changes_nothing()
   call test_exact_skips()
   call test_day_kept()
   call test_report('test_fast_integ_guards')

contains

   !---~---
   !   1. Column a steps a cold snap first, then its state is reset and its stage slopes cleared, as
   ! the driver clears them for each patch's day; column b's workspace has never stepped. Both step
   ! the same noon from the same state.
   !---~---
   subroutine test_reuse_equals_fresh()
      type(fast_column_t) :: a, b
      integer(ik) :: k
      print '(a)', 'test_reuse_equals_fresh:'
      call make_fast_column(a)
      do k = 1_ik, STEPS_PER_HOUR
         call set_coldsnap_forcing(a, 43200.0_wp + real(k, wp) * DT_FAST)
         call step_column(a, DT_FAST)
      end do
      call restart_column(a)
      call make_fast_column(b)
      call step_both(a, b, 'a reused workspace steps as a fresh one')
   end subroutine test_reuse_equals_fresh

   !---~---
   !   2. A workspace warmed on two cohorts steps one, and one warmed on one steps two, each against
   ! a fresh workspace on the same column.
   !---~---
   subroutine test_warm_resize()
      type(fast_column_t) :: a, b
      type(soil_params_t) :: deep   ! the column's own soil
      print '(a)', 'test_warm_resize:'
      !--- Shrink: two cohorts, then one.
      call make_fast_column(a)
      call two_cohorts(a)
      call warm(a)
      call gather_column(a)
      call restart_column(a)
      call make_fast_column(b)
      call step_both(a, b, 'a workspace warmed on two cohorts steps one as a fresh one')
      !--- Grow: one cohort, then two.
      call make_fast_column(a)
      call warm(a)
      call two_cohorts(a)
      call restart_column(a)
      call make_fast_column(b)
      call two_cohorts(b)
      call step_both(a, b, 'a workspace warmed on one cohort steps two as a fresh one')
      !--- Fewer soil layers: a deep soil, then a shallow one.
      call make_fast_column(a)
      call warm(a)
      call shallow_soil(a)
      call restart_column(a)
      call make_fast_column(b)
      call shallow_soil(b)
      call step_both(a, b, 'a workspace warmed on a deep soil steps a shallow one as a fresh one')
      !--- More: a shallow soil, then the deep one.
      call make_fast_column(a)
      deep = a%cfg%soil
      call shallow_soil(a)
      call warm(a)
      a%cfg%soil = deep
      call make_site_surface(a%site, a%cfg)
      call gather_column(a)
      call restart_column(a)
      call make_fast_column(b)
      call step_both(a, b, 'a workspace warmed on a shallow soil steps a deep one as a fresh one')
   end subroutine test_warm_resize

   !---~---
   !   3. The same diurnal hours with the numerics report on (column a) and off (column b).
   !---~---
   subroutine test_report_changes_nothing()
      type(fast_column_t) :: a, b
      integer(ik) :: k
      print '(a)', 'test_report_changes_nothing:'
      call make_fast_column(a)
      call make_fast_column(b)
      a%ws%times%on = .true.
      do k = 1_ik, N_STEP
         call set_diurnal_forcing(a, 36000.0_wp + real(k, wp) * DT_FAST)
         call set_diurnal_forcing(b, 36000.0_wp + real(k, wp) * DT_FAST)
         call step_column(a, DT_FAST)
         call step_column(b, DT_FAST)
      end do
      call check_true('the report changes no state or flux', same_column(a, b))
      call check_true('the timers time each step''s four parts, and only when on',                            &
                      all(a%ws%times%calls([PH_STEP_FROZEN, PH_STEP_WATER, PH_STEP_MARCH, PH_STEP_COMMIT])     &
                          == int(N_STEP, lk)) .and. all(b%ws%times%calls == 0_lk))
      call check_true('off, nothing is counted or booked',                                                    &
                      .not. allocated(b%ws%counts) .and. all(b%out%report%register%n == 0_lk))
      call check_true('on, the counts are kept', allocated(a%ws%counts))
      if (.not. allocated(a%ws%counts)) return
      call check_int('the counts count the fast steps', int(a%ws%counts%n(SC_FAST_STEP), ik), N_STEP)
      call check_int('... and the cohort steps', int(a%ws%counts%n(SC_COHORT_STEP), ik), N_STEP * a%static%n)
      call check_true('a march trial at least once a step', a%ws%counts%n(SC_MARCH_TRIAL) >= int(N_STEP, lk))
      call check_true('a canopy-air solve in every ESDIRK2 trial', a%ws%counts%n(SC_CAS_SOLVE) >= int(N_STEP, lk))
      call check_true('every tissue sweep evaluates each cohort once',                                        &
                      a%ws%counts%n(SC_TISSUE_COHORT) == a%static%n * a%ws%counts%n(SC_TISSUE_SWEEP))
      call check_int('the register counts the held latent fluxes once a step',                                &
                     int(a%out%report%register%n(FIX_HELD_LATENT), ik), N_STEP)
   end subroutine test_report_changes_nothing

   !---~---
   !   4. Column a steps with the exact skips, column b without, from 03:00 to 07:00 of the diurnal
   ! day, a shower in its middle hour.
   !---~---
   subroutine test_exact_skips()
      type(fast_column_t) :: a, b
      print '(a)', 'test_exact_skips:'
      call make_fast_column(a)
      call make_fast_column(b)
      call two_cohorts(a)
      call two_cohorts(b)
      b%ws%day%exact_skips = .false.
      call check_true('the exact skips change no state or flux', dawn_shower(a, b, .false.))
   end subroutine test_exact_skips

   !--- 5. Column a keeps the day built before its first step; column b rebuilds it before each.
   subroutine test_day_kept()
      type(fast_column_t) :: a, b
      print '(a)', 'test_day_kept:'
      call make_fast_column(a)
      call make_fast_column(b)
      call two_cohorts(a)
      call two_cohorts(b)
      call check_true('the day kept over the hours steps as one rebuilt each step', dawn_shower(a, b, .true.))
   end subroutine test_day_kept

   !---~---
   !   Four hours from 03:00 of the diurnal day on both columns, 0.5 mm/h of rain in the second, and
   ! whether they stay bit for bit; with keep_a, column a keeps the day built for its first step.
   !---~---
   logical function dawn_shower(a, b, keep_a) result(same)
      type(fast_column_t), intent(inout) :: a, b
      logical,             intent(in)    :: keep_a
      real(wp), parameter :: RAIN = 0.5_wp / 3600.0_wp   ! [kg/m2/s]
      real(wp) :: t
      integer(ik) :: k
      same = .true.
      do k = 1_ik, 4_ik * STEPS_PER_HOUR
         t = 10800.0_wp + real(k, wp) * DT_FAST
         call set_diurnal_forcing(a, t)
         call set_diurnal_forcing(b, t)
         if (k > STEPS_PER_HOUR .and. k <= 2_ik * STEPS_PER_HOUR) then
            a%forcing%rainfall = RAIN
            b%forcing%rainfall = RAIN
         end if
         call step_column(a, DT_FAST, keep_day=keep_a .and. k > 1_ik)
         call step_column(b, DT_FAST)
         same = same .and. same_column(a, b)
      end do
   end function dawn_shower

   !--- The column's two cohorts: a canopy tree and an understory one, gathered as a run gathers them.
   subroutine two_cohorts(col)
      type(fast_column_t), intent(inout) :: col
      call static_state_fixture(col%static, col%cfg%pft, [1_ik, 1_ik], [20.0_wp, 6.0_wp], [0.0224_wp, 0.08_wp],    &
                                col%site%soil_profile)
      col%static%z_top = 30.0_wp
      call ensure_output_capacity(col%out, col%static%n, .false.)
      call ensure_forcing_capacity(col%forcing, col%static%n)
      col%forcing%abs_sw_wood = 0.0_wp
      col%forcing%abs_lw_wood = 0.0_wp
      call reset_column(col)
   end subroutine two_cohorts

   !--- The column on a shallower soil, of NSL_SHALLOW layers, gathered afresh.
   subroutine shallow_soil(col)
      type(fast_column_t), intent(inout) :: col
      col%cfg%soil%depth = 0.5_wp
      col%cfg%soil%n_layer_bottoms = NSL_SHALLOW
      col%cfg%soil%layer_bottoms = 0.0_wp
      call geometric_layer_bottoms(col%cfg%soil%depth, NSL_SHALLOW, 3.0_wp, col%cfg%soil%layer_bottoms)
      call make_site_surface(col%site, col%cfg)
      call gather_column(col)
      call reset_column(col)
   end subroutine shallow_soil

   !--- An hour of a cold snap from the column's start: the workspace's arrays sized and filled.
   subroutine warm(col)
      type(fast_column_t), intent(inout) :: col
      integer(ik) :: k
      call reset_column(col)
      do k = 1_ik, STEPS_PER_HOUR
         call set_coldsnap_forcing(col, 43200.0_wp + real(k, wp) * DT_FAST)
         call step_column(col, DT_FAST)
      end do
   end subroutine warm

   !--- The column back at its start state, its stage slopes cleared as fast_dynamics clears them.
   subroutine restart_column(col)
      type(fast_column_t), intent(inout) :: col
      call reset_column(col)
      col%ws%stages%slopes = surface_source_slopes_t()
   end subroutine restart_column

   !--- N_STEP steps of a constant noon on both columns, then their comparison.
   subroutine step_both(a, b, name)
      type(fast_column_t), intent(inout) :: a, b
      character(len=*),    intent(in)    :: name
      integer(ik) :: k
      logical     :: same
      same = .true.
      do k = 1_ik, N_STEP
         call set_noon_forcing(a)
         call set_noon_forcing(b)
         call step_column(a, DT_FAST)
         call step_column(b, DT_FAST)
         same = same .and. same_column(a, b)
      end do
      call check_true(name, same)
   end subroutine step_both

   !---~---
   !   Two columns bit for bit: the canopy air, the soil, the ground's surface layers, every cohort's
   ! tissue energy, water and surface water, the warm start, and the step's reported fluxes.
   !---~---
   logical function same_column(a, b) result(same)
      type(fast_column_t), intent(in) :: a, b
      integer(ik) :: n
      n = a%static%n
      same = n == b%static%n
      if (.not. same) return
      associate (x => a%dynamic, y => b%dynamic)
         same = x%cas%can_enthalpy == y%cas%can_enthalpy .and. x%cas%can_mixr == y%cas%can_mixr               &
                .and. x%cas%can_co2 == y%cas%can_co2                                                           &
                .and. all(x%soil%theta == y%soil%theta) .and. all(x%soil%energy == y%soil%energy)              &
                .and. all(x%ground_surface%water == y%ground_surface%water)                                   &
                .and. all(x%ground_surface%energy == y%ground_surface%energy)                                 &
                .and. all(x%leaf_energy(1:n) == y%leaf_energy(1:n))                                           &
                .and. all(x%wood_energy(1:n) == y%wood_energy(1:n))                                           &
                .and. all(x%leaf_water_mass(1:n) == y%leaf_water_mass(1:n))                                   &
                .and. all(x%wood_water_mass(1:n) == y%wood_water_mass(1:n))                                   &
                .and. all(x%leaf_surf_water(1:n) == y%leaf_surf_water(1:n))                                   &
                .and. all(x%wood_surf_water(1:n) == y%wood_surf_water(1:n))                                   &
                .and. x%adapt_dt_last == y%adapt_dt_last
      end associate
      same = same .and. a%out%le_flux == b%out%le_flux .and. a%out%h_flux == b%out%h_flux                     &
                  .and. a%out%rnet == b%out%rnet
   end function same_column

end program test_fast_integ_guards
