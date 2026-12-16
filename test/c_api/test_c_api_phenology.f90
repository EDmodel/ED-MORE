! SPDX-License-Identifier: Apache-2.0
!---~---
!   test_c_api_phenology -- COVERAGE FOR THE PHENOLOGY C-API SHIM (ed_c_api_phenology).
!
!   Only the optional Python library compiles the shim, so a field inserted into pheno_args_c or
! a renamed component could leave the C API unable to compile while the suite stays green; it is
! compiled into this ctest target, so an interface mismatch fails the build (docs/building.md,
! Running the tests). The checks cover what a compile cannot: that the bind(c) mirrors carry
! values to the kernel and back rather than reading the wrong member -- the cue sums and the
! leaf-turnover terms of docs/science/plant_phenology.md eqs. (3)-(5) and (9) -- and that the
! batch run gives what the one-day calls give. The bind(c) procedures are called directly as
! Fortran, with no .so and no Python.
!---~---
program test_c_api_phenology
   use ed_test_assert,       only : check, check_close, banner, test_report
   use, intrinsic :: iso_c_binding, only : c_double, c_int
   use ed_c_api_phenology,   only : pheno_env_c, pheno_args_c, pheno_state_c, pheno_out_c,        &
                                    ed_phenology_step, ed_phenology_run, ed_leaf_turnover_step, ed_daylength
   use ed_kinds,             only : wp, ik
   use ed_constants,         only : yr_day
   use ed_pft_params,        only : CUE_NONE, CUE_TEMP, CUE_LIGHT, CUE_WATER
   implicit none

   real(wp), parameter :: TWOPI = 6.283185307179586_wp
   real(wp), parameter :: LAT   = 42.5_wp                 ! Harvard Forest

   call test_c_api_shim()

   call test_report('test_c_api_phenology')

contains

   !--- Annual air temperature (northern hemisphere; warmest ~ doy 201).
   pure real(wp) function annual_temp(doy) result(t)
      integer(ik), intent(in) :: doy
      t = 283.15_wp + 12.0_wp * cos(TWOPI * real(doy - 201_ik, wp) / 365.0_wp)
   end function annual_temp

   !---~---
   !   The C-API shim (ed_c_api_phenology). Only the optional Python library compiles
   ! it, so a field inserted into pheno_args_c or a renamed component could leave the C
   ! API unable to compile while the suite stays green; it is compiled here, so an
   ! interface mismatch fails the build (docs/building.md, Running the tests). The checks
   ! cover what a compile cannot: that the bind(c) mirrors carry values to the kernel and
   ! back rather than reading the wrong member -- the cue sums and the leaf-turnover terms
   ! of docs/science/plant_phenology.md eqs. (3)-(5) and (9). It calls the bind(c)
   ! procedures directly as Fortran, with no .so and no Python.
   !---~---
   subroutine test_c_api_shim()
      type(pheno_env_c)    :: env
      type(pheno_args_c)   :: p
      type(pheno_state_c)  :: st
      type(pheno_out_c)    :: out
      real(c_double), parameter :: DT = 1.0_c_double
      real(c_double) :: sen, bg, cap

      call banner('phenology C-API shim')

      !---~---
      !   1. A no-cue canopy flushes at flush_rate_max and does not senesce.
      ! This pins the plainest path through the shim: the masks and the rate maxima reach
      ! the kernel and the two potentials come back through pheno_out_c.
      !---~---
      env = warm_day()
      p   = base_params(CUE_NONE, CUE_NONE)
      st  = birth_state()
      call ed_phenology_step(env, p, DT, st, out)
      call check_close(out%leaf_flush_potential, p%flush_rate_max, 1.0e-12_wp,                         &
                       'no-cue canopy flushes at flush_rate_max (reaches pheno_out_c)')
      call check_close(out%leaf_shed_potential, 0.0_wp, 1.0e-12_wp, 'no-cue canopy does not senesce')

      !---~---
      !   2. The STATE struct is in/out: the warmth sum must come back changed by exactly
      ! (temp_day - flush_base_temp), so BOTH fields mapped. A shim that passed the state
      ! by value, or unpacked it into the wrong member, would look fine on a single call.
      !---~---
      p  = base_params(CUE_TEMP, CUE_TEMP)
      st = birth_state()
      call ed_phenology_step(env, p, DT, st, out)
      call check_close(st%growing_degree_days, env%temp_day - p%flush_base_temp, 1.0e-9_wp,            &
                       'the warmth sum grows by (temp_day - flush_base_temp)')

      !---~---
      !   3. A COLD day must not add warmth -- the value reaches the kernel, not just the
      ! struct. A mirror that read a neighbouring member would still "work" in test 2.
      !---~---
      env%temp_day = p%flush_base_temp - 5.0_c_double
      st = birth_state()
      call ed_phenology_step(env, p, DT, st, out)
      call check_close(st%growing_degree_days, 0.0_wp, 1.0e-12_wp, 'a sub-base day adds no warmth')

      !--- 4. The water fields: the dry sum grows by (leaf_psi_tlp - predawn_leaf_psi).
      env = warm_day()
      env%predawn_leaf_psi = -3.5_c_double
      p   = base_params(CUE_WATER, CUE_WATER)
      st  = birth_state()
      call ed_phenology_step(env, p, DT, st, out)
      call check_close(st%dry_psi_sum, p%leaf_psi_tlp - env%predawn_leaf_psi, 1.0e-12_wp,               &
                       'the dry sum grows by (leaf_psi_tlp - predawn_leaf_psi)')
      call check_close(st%wet_psi_sum, 0.0_wp, 0.0_wp, 'a dry day adds no wet credit')

      !---~---
      !   4b. The light field and its window: from 0, one step moves the running mean by
      ! par_hours / light_window; with no memory yet (< 0), the first day sets it.
      !---~---
      env = warm_day()
      p   = base_params(CUE_NONE, CUE_LIGHT)
      st  = birth_state()
      call ed_phenology_step(env, p, DT, st, out)
      call check_close(st%light_hours_mean, env%par_hours / p%light_window, 1.0e-12_wp,                &
                       'the light running mean moves by par_hours / light_window in one day')
      st  = birth_state()
      st%light_hours_mean = -1.0_c_double
      call ed_phenology_step(env, p, DT, st, out)
      call check_close(st%light_hours_mean, env%par_hours, 0.0_wp,                                     &
                       'with no light memory, the first day sets it to par_hours')

      !---~---
      !   5. ed_leaf_turnover_step carries every argument through (background turnover,
      ! senescence, the flush cap), each a distinct product of its inputs. Background
      ! turnover acts only while no leaves drop, so it is checked with no shed tendency.
      !---~---
      call ed_leaf_turnover_step(0.5_c_double, 1.0_c_double, 0.5_c_double, 1.0_c_double,              &
                                 0.06_c_double, 0.1_c_double, 0.5_c_double, 0.0_c_double,                &
                                 0.02_c_double, 1.0_c_double, sen, bg, cap)
      call check_close(sen, 0.05_wp, 1.0e-15_wp, 'leaf turnover: senescence = shed_rate_max*tendency*leaf*dt')
      call check_close(bg, 0.0_wp, 0.0_wp, 'leaf turnover: no background while leaves drop')
      call check_close(cap, 0.03_wp, 1.0e-15_wp, 'leaf turnover: flush cap = flush_rate_max*tendency*full*dt')
      call ed_leaf_turnover_step(0.5_c_double, 1.0_c_double, 0.5_c_double, 0.0_c_double,              &
                                 0.06_c_double, 0.1_c_double, 0.5_c_double, 0.0_c_double,                &
                                 0.02_c_double, 1.0_c_double, sen, bg, cap)
      call check_close(bg, 0.5_wp / yr_day * 0.5_wp * 0.5_wp, 1.0e-15_wp,                              &
                       'leaf turnover: background = rate/yr * flush tendency * leaf * dt')

      !---~---
      !   6. ed_daylength passes latitude and day of year through: 12 h at the equator,
      ! a long day at 60 N in June, polar night at 80 N in December.
      !---~---
      call check_close(ed_daylength(0.0_c_double, 172_c_int), 12.0_wp, 0.5_wp, 'daylength: equator ~12 h')
      call check(ed_daylength(60.0_c_double, 172_c_int) > 18.0_wp, 'daylength: 60 N in June > 18 h')
      call check(ed_daylength(80.0_c_double, 355_c_int) < 0.5_wp, 'daylength: 80 N in December ~0 h')

      !---~---
      !   7. ed_phenology_run, the batch an offline fit calls: two columns, one 3 K cooler, over
      ! 400 days must give what the one-day calls give, day by day (the kernel, then the leaf
      ! rule); a run split in two, carrying the state and the cover, the same as one call; and
      ! after the first half each column's warmth sum is its own temperatures' (from midwinter,
      ! day 1) -- each column keeps its own memory.
      !---~---
      block
         integer(c_int), parameter :: ND = 400_c_int, NC = 2_c_int, NH = 200_c_int
         real(c_double), parameter :: TURN = 0.1_c_double, FLOOR = 0.0_c_double, BARE = 0.02_c_double
         integer(c_int)      :: doy(ND)
         real(c_double)      :: temp(ND, NC), hours(ND, NC), psi(ND, NC), rate(ND, NC)
         real(c_double)      :: cover(NC), cover_out(ND, NC), loss_out(ND, NC)
         real(c_double)      :: cover2(NC), cover_a(ND, NC), loss_a(ND, NC)
         type(pheno_state_c) :: st_run(NC), st_two(NC), st_one
         real(c_double)      :: c, post, worst, worst_split, gdd_own
         integer             :: id, ic

         p = base_params(CUE_TEMP + CUE_LIGHT, CUE_TEMP + CUE_LIGHT)
         do id = 1, ND
            doy(id)      = int(mod(id - 1, 365) + 1, c_int)
            hours(id, :) = ed_daylength(real(LAT, c_double), doy(id))
            temp(id, 1)  = annual_temp(int(doy(id), ik))
            temp(id, 2)  = temp(id, 1) - 3.0_c_double
         end do
         psi    = -0.1_c_double
         rate(:, 1) = TURN
         rate(:, 2) = 2.0_c_double * TURN                     ! a shaded cohort turns its leaves over faster
         st_run = birth_state()
         cover  = 1.0_c_double
         call ed_phenology_run(NC, ND, p, FLOOR, BARE, DT, 1_c_int, doy, temp, hours, psi, rate, st_run, cover,  &
                               cover_out, loss_out)
         worst = 0.0_c_double
         do ic = 1, NC
            st_one = birth_state()
            c      = 1.0_c_double
            do id = 1, ND
               env%temp_day         = temp(id, ic)
               env%par_hours        = hours(id, ic)
               env%predawn_leaf_psi = psi(id, ic)
               env%doy              = doy(id)
               env%hemis_north      = 1_c_int
               call ed_phenology_step(env, p, DT, st_one, out)
               call ed_leaf_turnover_step(c, 1.0_c_double, st_one%leaf_flush_tendency, st_one%leaf_shed_tendency,  &
                                          p%flush_rate_max, p%shed_rate_max, rate(id, ic), FLOOR, BARE, DT,      &
                                          sen, bg, cap)
               post  = c - sen - bg
               c     = post + min(max(0.0_c_double, 1.0_c_double - post), cap)
               worst = max(worst, abs(cover_out(id, ic) - c), abs(loss_out(id, ic) - (sen + bg)))
            end do
            worst = max(worst, abs(cover(ic) - c),                                                             &
                        abs(st_run(ic)%cold_degree_days - st_one%cold_degree_days),                            &
                        abs(st_run(ic)%leaf_shed_tendency - st_one%leaf_shed_tendency),                        &
                        abs(st_run(ic)%light_hours_mean - st_one%light_hours_mean))
         end do
         call check(worst <= 1.0e-12_wp, 'batch run: every day and column as the one-day calls give')

         st_two = birth_state()
         cover2 = 1.0_c_double
         call ed_phenology_run(NC, NH, p, FLOOR, BARE, DT, 1_c_int, doy(1:NH), temp(1:NH, :), hours(1:NH, :),       &
                               psi(1:NH, :), rate(1:NH, :), st_two, cover2, cover_a(1:NH, :), loss_a(1:NH, :))
         do ic = 1, NC
            gdd_own = sum(max(0.0_c_double, temp(1:NH, ic) - p%flush_base_temp))
            call check_close(st_two(ic)%growing_degree_days, gdd_own, 1.0e-9_wp,                              &
                             'batch run: each column sums its own warmth (columns keep their own memory)')
         end do
         call ed_phenology_run(NC, ND - NH, p, FLOOR, BARE, DT, 1_c_int, doy(NH+1:), temp(NH+1:, :),                &
                               hours(NH+1:, :), psi(NH+1:, :), rate(NH+1:, :), st_two, cover2, cover_a(NH+1:, :),   &
                               loss_a(NH+1:, :))
         worst_split = max(maxval(abs(cover_a - cover_out)), maxval(abs(loss_a - loss_out)),                       &
                           maxval(abs(cover2 - cover)))
         call check(worst_split <= 1.0e-12_wp, 'batch run: two calls carrying state and cover == one call')
      end block
   end subroutine test_c_api_shim

   type(pheno_env_c) function warm_day() result(e)
      e%temp_day         = 293.15_c_double
      e%par_hours        = 14.0_c_double
      e%predawn_leaf_psi = -0.2_c_double
      e%doy              = 150_c_int
      e%hemis_north      = 1_c_int
   end function warm_day

   !--- Parameters with the two cue masks under test and everything else benign.
   type(pheno_args_c)   function base_params(flush_mask, shed_mask) result(q)
      integer(ik), intent(in) :: flush_mask, shed_mask
      q%flush_cue_mask        = int(flush_mask, c_int)
      q%shed_cue_mask         = int(shed_mask,  c_int)
      q%flush_cue_timescale   = 5.0_c_double
      q%shed_cue_timescale    = 5.0_c_double
      q%flush_rate_max        = 0.05_c_double
      q%shed_rate_max         = 0.04_c_double
      q%flush_base_temp       = 278.15_c_double
      q%flush_degree_days     = 100.0_c_double
      q%flush_temp_sharpness  = 0.04_c_double
      q%shed_base_temp        = 290.15_c_double
      q%shed_degree_days      = 50.0_c_double
      q%shed_temp_sharpness   = 0.1_c_double
      q%par_min               = 5.0_c_double
      q%flush_light_hours     = 12.0_c_double
      q%flush_light_sharpness = 1.0_c_double
      q%shed_light_hours      = 11.0_c_double
      q%shed_light_sharpness  = -1.0_c_double
      q%light_window          = 10.0_c_double
      q%leaf_psi_tlp          = -2.0_c_double
      q%flush_water_sum       = 10.0_c_double
      q%flush_water_sharpness = 0.5_c_double
      q%shed_water_sum        = 10.0_c_double
      q%shed_water_sharpness  = 0.5_c_double
   end function base_params

   type(pheno_state_c) function birth_state() result(s)
      s%leaf_flush_tendency = 1.0_c_double
      s%leaf_shed_tendency = 0.0_c_double
      s%growing_degree_days = 0.0_c_double
      s%cold_degree_days   = 0.0_c_double
      s%wet_psi_sum         = 0.0_c_double
      s%dry_psi_sum        = 0.0_c_double
      s%light_hours_mean    = 0.0_c_double
   end function birth_state

end program test_c_api_phenology
