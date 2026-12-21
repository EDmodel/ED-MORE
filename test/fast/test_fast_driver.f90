! SPDX-License-Identifier: Apache-2.0
!---~---
!   test_fast_driver -- the polygon's fast loop over one slow step (ed_fast_dynamics:
! fast_dynamics; docs/science/order_of_processes.md §3) and the stepper that runs it
! (ed_stepper: advance_one_step). Every block runs on one day of hourly weather at
! Ithaca (write_diurnal_forcing), read through ed_met as a run reads it: one source for
! the test, and a fresh cursor for each block.
!   1. CONSERVATION AND ACTIVITY (fast_dynamics): over a day window, every whole-column
!      budget closes on a vegetated and on a bare patch, and the canopy air moves.
!   2. A COHORT'S START AND ITS ROUND TRIP: a cohort starts at its patch's canopy-air
!      temperature and top-soil potential (init_fast_state); its leaf water is read,
!      evolved and written back window after window (gather_patch, scatter_patch); its
!      gross GPP reaches the slow step (accumulate_fast_to_slow).
!   3. THE GATE (advance_one_step): the fast loop runs only when fast_biophysics_on, and
!      the slow step sets the canopy-air depth to the tallest cohort plus a freeboard
!      (refresh_canopy_depth).
!   4. THE FAST->SLOW HANDOFF (advance_one_step): with no stub GPP, a step with the fast
!      loop on ends with more carbon than one with it off, and the window's maintenance
!      respiration is positive (accumulate_fast_to_slow).
!   5. THE FORCING THROUGH THE WINDOW (sample_window, record_substep, fold_window): a
!      night window makes no GPP and counts no light, a day window makes both; the FAST
!      tier stages each sub-step's sample, each patch's row and the active soil layers;
!      the polygon block holds the step-mean forcing; net longwave cools the night canopy
!      air. Then the patch loop (docs/science/numerical_scheme.md §6a): identical patches
!      see one met stream and no loop-carried warm start, and 4 threads reproduce 1
!      exactly.
!   6. CANOPY ORDER (canopy_ground_radiation; canopy_aerodynamics): an overstory
!      cohort makes more GPP per leaf area than the understory it shades.
!   7. UNEQUAL PATCHES (ensure_step_data): the step data take the largest patch, so a
!      later patch with more cohorts runs, and so does a bare one.
!   8. THE SEAM (settle_tissue_water, then fast_dynamics): the water above a collapsed
!      leaf's new saturation goes to the ground before the fast loop, whose budgets then
!      close; a leafless cohort keeps its wood water.
!   9. SPLIT INVARIANCE AND THE LEAFLESS LEAF (fast_dynamics, end to end): one cohort and
!      two at half density reach the same temperatures and GPP per plant; a leafless leaf
!      takes its wood's temperature, and the budgets close.
!  10. BURIAL (gather_patch, then fast_dynamics): a pack three quarters of a 2 m sapling's height
!      deep leaves half its crown and half its leaf area above it, and buries the canopy by its
!      depth over the canopy's height; a pack above its top buries the crown whole. Over a night
!      and a noon window under either, every budget closes.
!  11. LEAVES AT ROUND-OFF (the two-stream's thin layers, then fast_dynamics): a woodless seedling
!      cohort whose leaves have decayed to 5.3e-23 kgC per plant, an area index of ~1e-18, under a
!      tree through the late morning and noon: its leaves stay at a physical temperature and every
!      budget closes.
!  12. A MOSS CARPET (fast_dynamics, end to end): a 4 cm moss of 5000 shoots per m2 under a tree,
!      no stem, no roots and so no wood store, and no stomata, its outside water the surface water
!      on its leaves, which its cells take up: starting with its cells short of water under wet
!      leaves, through a day from the late morning its cells refill, its wood holds no water, and
!      it loses water to the air and takes none from the soil; through two days it assimilates,
!      holds water and keeps a physical temperature, and every budget closes.
!  13. OWED RATES (fast_dynamics, advance_one_step): a window delivers each patch's owed rates and
!      clears them, so the next window delivers none; a run with the stand frozen (slow_on off)
!      delivers none at all; with both tiers on, a window delivers what the slow step before it owed.
!  15. THE CALENDAR DAY: the window that ends at midnight completes the day (plan_day_closes, the
!      fast loop's close); one inside the day leaves it open; the clock is the same for any step length.
!  14. THERMAL ACCLIMATION THROUGH THE STEPPER (advance_one_step): after the step's fast loop each
!      site's growth temperature is the loop's own daily-mean air temperature and its leaf table is the
!      PFT's acclimated to it; with acclimation off the mean stays unset and the table the PFT's own.
!---~---
program test_fast_driver
   use ed_kinds,                 only : wp, ik
   use ed_ground_surface_params, only : WATER_LAYER
   use ed_config,                only : ed_config_t, derive_parameters
   use ed_soil_derive,           only : build_profile_hydraulics, build_profile_thermal, top_soil_psi,       &
                                        build_soil_profile
   use ed_soil_params,           only : soil_profile_t
   use ed_cohort_state_vars,     only : set_cohort_size_from_carbon, hold_cohort_tissue_temps
   use ed_polygon_state_vars,    only : polygon_t, open_step
   use ed_init_bare_ground, only : init_bare_ground, add_cohort, finalize_init
   use ed_test_soil_grid, only : geometric_layer_bottoms
   use ed_soil_hydr_lib,     only : SOIL_RETENTION_VG
   use ed_plant_hydr_lib,    only : tissue_psi_to_water
   use ed_slow_dynamics, only : settle_tissue_water
   use ed_fast_dynamics,         only : fast_dynamics, fast_threads_t
   use ed_fast_forcing,          only : site_mean_displacement
   use ed_init,                  only : init_fast_state
   use ed_fast_state,            only : gather_patch
   use ed_fast_integ_types,      only : fast_static_state_t, fast_dynamic_state_t, ensure_static_capacity,       &
                                        ensure_dynamic_capacity
   use ed_allometry_lib,         only : crown_exposed_fraction, height_to_diameter, GROWTH_MOSS
   use ed_therm_lib,             only : temp_to_internal_energy
   use ed_stepper,               only : advance_one_step, run_ledgers_t
   use ed_test_support, only : banner, build_test_config, check, check_close
   use ed_calendar,              only : ed_time_t, time_advance_seconds
   use ed_forcing_params,        only : MET_BACKEND_DEFAULT, METAVG_END, HEIGHT_ABOVE_GROUND, HEIGHT_ABOVE_ZERO_PLANE, &
                                        WIND_EXPOSURE_LOCAL
   use ed_radiation_lib,         only : SWPART_CLEARIDX
   use ed_met_types,       only : met_source_t, met_cursor_t, met_forcing_t
   use ed_met,          only : met_open, met_cursor_init, met_close, met_advance, met_instant
   use ed_output_types,          only : output_buffers_t
   use ed_patch_state_vars,      only : add_owed_rates
   use ed_pft_params,            only : leaf_photo_table_t
   use ed_fast_state,            only : plan_day_closes, close_cohort_day
   use ed_plant_traits,          only : acclimate_leaf_photo_table
   use ed_state_defaults,        only : is_unset_positive
   use ed_diag_vars,             only : alloc_patch_diag, reset_diag_block, patch_diag_value, PA_SHED_WATER, PA_NEE,  &
                                        PA_USTAR, PA_DISPLACE,  &
                                        PY_TAIR, PY_QAIR, PY_PAR_BEAM, PY_COSZ, PY_SW_IN, PY_LWDOWN, PY_PAR_DIFFUSE, PY_RHO_AIR, &
                                        PY_WIND, PA_CAS_TEMP, PA_SKIN_TEMP, PA_LW_UP
   use ed_constants,             only : stefan_boltzmann, n_soil_layer_max, day_sec
   use ed_test_forcing,          only : write_forcing_one_grid
   use ed_slow_ledger,  only : slow_ledger_t
   implicit none
   character(len=*), parameter :: FORCING_FILE = 'test_fast_driver_forcing.nc'
   !---~---
   !   The windows, on the forcing file's one day: a night (02-04 UTC, no sun), the late
   ! morning (15-17 UTC), solar noon (17-19 UTC) and the afternoon (19-21 UTC).
   !---~---
   type(ed_time_t),   parameter :: NIGHT     = ed_time_t(2020_ik,   7_ik, 1_ik, 2_ik)
   type(ed_time_t),   parameter :: DAY       = ed_time_t(2020_ik,   7_ik, 1_ik, 15_ik)
   type(ed_time_t),   parameter :: NOON      = ed_time_t(2020_ik,   7_ik, 1_ik, 17_ik)
   type(ed_time_t),   parameter :: AFTERNOON = ed_time_t(2020_ik,   7_ik, 1_ik, 19_ik)
   type(ed_time_t),   parameter :: LATE      = ed_time_t(2020_ik,   7_ik, 1_ik, 22_ik)   ! the window ends at midnight
   type(slow_ledger_t) :: no_ledger    ! inactive: a test step books nothing
   type(run_ledgers_t) :: ledgers      ! never activated: the coupled steps book nothing
   type(met_source_t)  :: src          ! the forcing file, opened once, as a run opens it
   type(met_cursor_t)  :: cur          ! a block's cursor on it, as a run gives each polygon one
   real(wp) :: test_bottoms(n_soil_layer_max)   ! the geometric layers these checks were written on

   integer(ik), parameter :: NSL = 10_ik
   type(ed_config_t)    :: cfg
   type(polygon_t)      :: poly
   type(fast_threads_t) :: threads        ! the fast loop's step data, kept over the windows as a run keeps it
   type(soil_profile_t) :: test_profile   ! the site's soil column (use_test_column)
   real(wp)    :: we, ww, t_cas0, t_cas1, theta0_1, mass0_leaf, mass1_leaf, mass2_leaf
   real(wp)    :: t_leaf0, t_wood0
   real(wp)    :: cbal0, cbal1
   integer(ik) :: n_budget_fail

   call banner('the fast-loop driver and the stepper, on a forcing file')

   cfg = build_test_config()
   cfg%fast_biophysics_on = .true.
   cfg%dt_fast            = 150.0_wp
   cfg%n_fast_per_slow    = 48_ik           ! 48 x 150 s = 2 h of fast integration per slow step

   !---~---
   !   The forcing: an ED-MORE forcing file at Ithaca, its CO2 from the config, not the file
   ! (docs/science/forcing.md §12).
   !---~---
   call write_diurnal_forcing(FORCING_FILE)
   cfg%forcing%forcing_on     = .true.
   cfg%forcing%format         = MET_BACKEND_DEFAULT
   cfg%forcing%path           = FORCING_FILE
   cfg%forcing%grid_index     = 1_ik
   cfg%forcing%timestep       = 3600.0_wp
   cfg%forcing%avg_convention = METAVG_END
   cfg%forcing%sw_partition   = SWPART_CLEARIDX
   cfg%forcing%latitude       = 42.44_wp
   cfg%forcing%longitude      = -76.50_wp
   cfg%forcing%recycle        = .false.
   cfg%forcing%co2_const      = 415.0_wp
   call met_open(src, cfg%forcing)

   !--- The test's soil column.
   call geometric_layer_bottoms(2.0_wp, NSL, 3.0_wp, test_bottoms)
   call build_profile_hydraulics(NSL, SOIL_RETENTION_VG, test_bottoms, 0.43_wp, 0.078_wp,          &
                          2.89e-6_wp, 3.6_wp, 1.56_wp, -3.37_wp, test_profile)
   call build_profile_thermal(NSL, 3.0_wp, 0.15_wp, 2.0e6_wp, test_profile)
   cfg%init%soil_temp = 288.0_wp

   !--- Two patches: patch 1 vegetated, patch 2 BARE (zero cohorts).
   call init_bare_ground(poly, cfg, 2_ik)
   call use_test_column(poly)
   call add_cohort(poly, cfg, 1_ik, 1_ik, 0.3_wp, 16.0_wp)     ! patch 1: one tree cohort
   call finalize_init(poly)
   call init_fast_state(poly, cfg)

   t_cas0    = poly%patch%cas(1)%can_temp
   theta0_1  = poly%patch%soil(1)%theta(1)
   !---~---
   !   init_fast_state starts the cohort in its patch's state: holding the water its tissues
   ! hold at the top soil layer's potential, so the fast loop's first touch reads a real store,
   ! not a sentinel to seed.
   !---~---
   mass0_leaf = poly%cohort%leaf_water_mass(1)
   t_leaf0    = poly%cohort%leaf_temp(1)
   t_wood0    = poly%cohort%wood_temp(1)

   !--- 1. CONSERVATION AND ACTIVITY: the fast loop over the day window.
   call site_cursor(cur)
   call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur, step_start=DAY, worst_energy=we, worst_water=ww,  &
                      n_budget_fail=n_budget_fail)
   t_cas1     = poly%patch%cas(1)%can_temp
   mass1_leaf = poly%cohort%leaf_water_mass(1)       ! the birth water, evolved over one window

   call check(n_budget_fail == 0_ik, 'whole-column budgets closed on every patch (n_fail == 0)')
   call check(we < 1.0e-3_wp, 'whole-column energy residual tiny')
   call check(ww < 1.0e-8_wp, 'whole-column water residual tiny')
   call check(abs(t_cas1 - t_cas0) > 0.05_wp, 'CAS temperature evolved under the fast loop')
   call check(poly%patch%cas(2)%can_temp > 200.0_wp, 'bare (zero-cohort) patch fast step stayed physical')

   !--- 2. A COHORT'S START AND ITS ROUND TRIP.
   call check_close(mass0_leaf, tissue_psi_to_water(top_soil_psi(test_profile, theta0_1),                           &
                    cfg%pft%hydraulics%pft(1)%leaf_curve, poly%cohort%leaf_carbon(1)),                  &
                    1.0e-12_wp, 'a cohort starts with its leaf water at its patch''s top-soil potential')
   !--- To round-off: the temperatures are what the energies the cohort was born with give.
   call check(abs(t_leaf0 - t_cas0) < 1.0e-9_wp .and. abs(t_wood0 - t_cas0) < 1.0e-9_wp,            &
              'a cohort starts at its patch''s canopy-air temperature')
   call check(mass1_leaf > 0.0_wp .and. mass1_leaf /= mass0_leaf,                                 &
              'the fast loop evolved the birth water and wrote it back')
   !---~---
   !   The NEXT window starts from mass1_leaf, so its own evolution is a clean round-trip proof:
   ! the fast loop READ leaf_water_mass from the cohort block, evolved it, and WROTE it back
   ! (persist) onto the SoA, not just a local/scratch copy.
   !---~---
   call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur, step_start=NOON, worst_energy=we, worst_water=ww, &
                      n_budget_fail=n_budget_fail)
   mass2_leaf = poly%cohort%leaf_water_mass(1)
   call check(abs(mass2_leaf - mass1_leaf) > 1.0e-9_wp,                                           &
              'per-cohort leaf water mass evolved + persisted on the cohort block (2nd fast_dynamics call)')
   !--- Fast->slow carbon bridge: the vegetated cohort accumulated positive GROSS GPP.
   call check(poly%cohort%gpp_accum(1) > 0.0_wp, 'fast loop accumulated positive gross GPP (fast->slow bridge)')

   !---~---
   !   3. Stepper wiring + gate. The gate is cfg%fast_biophysics_on; the forcing is there
   ! either way.
   !---~---
   block
      real(wp) :: t_before
      !--- Gate OFF (fast_biophysics_on = .false.): the fast loop must NOT run.
      cfg%fast_biophysics_on = .false.
      call init_fast_state(poly, cfg)
      t_before = poly%patch%cas(1)%can_temp
      call site_cursor(cur)
      call advance_one_step(poly, cfg, ledgers, threads, met_src=src, met_cur=cur, step_start=DAY)   ! gate off -> fast loop skipped
      call check_close(poly%patch%cas(1)%can_temp, t_before, 1.0e-12_wp, &
                       'fast loop must NOT run when fast_biophysics_on is off')
      !--- Gate ON (fast_biophysics_on = .true.): the hook fires, reservoirs change.
      cfg%fast_biophysics_on = .true.
      call init_fast_state(poly, cfg)
      t_before = poly%patch%cas(1)%can_temp
      call site_cursor(cur)
      call advance_one_step(poly, cfg, ledgers, threads, met_src=src, met_cur=cur, step_start=DAY)
      call check(abs(poly%patch%cas(1)%can_temp - t_before) > 0.05_wp, &
                 'advance_one_step ran the fast loop when gated on')

      !---~---
      !   CAS DEPTH tracks the stand: refresh_canopy_depth sets it to the tallest cohort plus a
      ! freeboard (docs/science/canopy_air_space_biophysics.md, the first section).
      ! cas_mass_capacity IS the canopy air's heat capacity, so a fixed depth would give a 1 m
      ! gap and a 35 m canopy the same response time. Asserted end-to-end through the stepper,
      ! because the slow loop owns it.
      !---~---
      block
         real(wp)    :: h_top, expect
         integer(ik) :: i
         h_top = 0.0_wp
         do i = 1_ik, poly%patch%cohort_count(1)
            h_top = max(h_top, poly%cohort%height(poly%patch%cohort_offset(1) + i - 1_ik))
         end do
         expect = max(cfg%aero%min_canopy_depth, h_top + cfg%aero%canopy_freeboard)
         call check_close(poly%patch%cas(1)%can_depth, expect, 1.0e-12_wp,                        &
                          'CAS depth = tallest cohort + freeboard')
         call check(abs(poly%patch%cas(1)%can_depth - 20.0_wp) > 1.0e-6_wp,                       &
                    'CAS depth is not pinned at a fixed 20 m')
      end block
   end block

   !---~---
   !   4. END-TO-END fast->slow handoff via the stepper. The SAME site is advanced over the
   ! same day window with the fast loop OFF then ON, with gpp_ref = 0 so the stub adds
   ! nothing. Turnover is identical between the two, so more carbon under fast-ON is EXACTLY
   ! the fast GPP flowing through gpp_accum into carbon growth -- the fast->slow bridge,
   ! isolated from turnover.
   !---~---
   cfg%gpp_ref       = 0.0_wp

   cfg%fast_biophysics_on = .false.                    ! stub GPP = 0; carbon change is pure turnover
   call init_bare_ground(poly, cfg, 1_ik)
   call use_test_column(poly)
   call add_cohort(poly, cfg, 1_ik, 1_ik, 0.3_wp, 16.0_wp)
   call finalize_init(poly)
   call site_cursor(cur)
   call advance_one_step(poly, cfg, ledgers, threads, met_src=src, met_cur=cur, step_start=DAY)
   cbal0 = poly%cohort%leaf_carbon(1) + poly%cohort%fineroot_carbon(1)                          &
         + poly%cohort%wood_carbon(1) + poly%cohort%nonstructural_carbon(1)

   cfg%fast_biophysics_on = .true.                     ! fast loop -> gpp_accum -> carbon growth
   call init_bare_ground(poly, cfg, 1_ik)
   call use_test_column(poly)
   call add_cohort(poly, cfg, 1_ik, 1_ik, 0.3_wp, 16.0_wp)
   call finalize_init(poly)
   call init_fast_state(poly, cfg)
   call site_cursor(cur)
   call advance_one_step(poly, cfg, ledgers, threads, met_src=src, met_cur=cur, step_start=DAY)
   cbal1 = poly%cohort%leaf_carbon(1) + poly%cohort%fineroot_carbon(1)                          &
         + poly%cohort%wood_carbon(1) + poly%cohort%nonstructural_carbon(1)

   call check(cbal1 > cbal0, 'fast GPP raised carbon vs fast-off (gpp_ref=0): the fast->slow bridge is live')
   !---~---
   !   The fast loop accumulates POSITIVE maintenance respiration (leaf Rd + stem + root),
   ! which compute_carbon_allocation nets out of GPP
   ! (docs/science/plant_carbon_allocation.md eq. (1)).
   !---~---
   call check(poly%cohort%leaf_resp_accum(1) > 0.0_wp .and. poly%cohort%stem_resp_accum(1) > 0.0_wp &
              .and. poly%cohort%root_resp_accum(1) > 0.0_wp,                                        &
              'fast loop accumulated positive leaf/stem/root maintenance respiration')

   !---~---
   !   5. The diurnal cycle, end to end (SW peaks ~17 UTC at Ithaca). A 2 h NIGHT window
   ! (02-04 UTC, SW=0) must accumulate ~0 GPP; a 2 h DAY window (15-17 UTC, high SW) must
   ! accumulate clearly more -- i.e. the forcing's diurnal shortwave really propagates through
   ! met_instant -> the fast loop.
   !---~---
   block
      real(wp)           :: gpp_night, gpp_day, tcas_n, light_night, light_day, temp_night
      real(wp)           :: g1_ref, g2_ref, g3_ref   ! 1-thread multi-patch GPP, for the thread-invariance check
      cfg%gpp_ref = 0.0_wp     ! isolate the FORCING-driven GPP
      call build_soil_profile(cfg%soil, test_profile)            ! the site's column from [soil] from here on

      call init_bare_ground(poly, cfg, 1_ik)

      call use_test_column(poly)
      call add_cohort(poly, cfg, 1_ik, 1_ik, 0.3_wp, 16.0_wp)
      call finalize_init(poly)
      call site_cursor(cur)

      call init_fast_state(poly, cfg)
      call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur, step_start=NIGHT)    ! 02-04 UTC (night)
      gpp_night = poly%cohort%gpp_accum(1)
      light_night = poly%cohort%light_hours_accum(1)
      temp_night  = poly%cohort%pheno_temp_accum(1)
      tcas_n    = poly%patch%cas(1)%can_temp      ! night canopy-air temp after the SW=0 window

      call init_fast_state(poly, cfg)
      call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur, step_start=DAY)      ! 15-17 UTC (day)
      gpp_day = poly%cohort%gpp_accum(1)
      light_day = poly%cohort%light_hours_accum(1)

      !---~---
      !   The FORCING ECHO (docs/science/forcing.md §8): with the polygon diagnostics and the
      ! fast tier on, a step must record exactly the forcing the reader hands the fast loop
      ! the dt-weighted mean of the sub-step samples in the polygon block (poly%diag, once per
      ! polygon), and each sample itself in the fast staging. A second cursor on the same source
      ! replays the reader's samples.
      !---~---
      block
         type(output_buffers_t) :: ob
         type(met_cursor_t)     :: cur2
         type(met_forcing_t)    :: m
         type(ed_time_t)        :: ts
         real(wp)    :: sum_t, sum_q, sum_pb, sum_cz, sum_sw, w
         integer(ik) :: isub
         logical     :: exact
         poly%diag%active = .true.
         ob%fast_on = .true.
         call init_fast_state(poly, cfg)
         call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur, step_start=DAY, out_bufs=ob)
         call site_cursor(cur2)
         sum_t = 0.0_wp
         sum_q = 0.0_wp
         sum_pb = 0.0_wp
         sum_cz = 0.0_wp
         sum_sw = 0.0_wp
         exact = .true.
         do isub = 1_ik, cfg%n_fast_per_slow
            ts = time_advance_seconds(DAY, (real(isub, wp) - 1.0_wp + cfg%forcing_sample_frac) * cfg%dt_fast)
            call met_advance(src, cur2, ts)
            m = met_instant(src, cur2, ts)
            sum_t = sum_t + m%air_temp * cfg%dt_fast
            sum_q = sum_q + m%air_shv * cfg%dt_fast
            sum_pb = sum_pb + m%par_beam * cfg%dt_fast
            sum_cz = sum_cz + m%cosz * cfg%dt_fast
            sum_sw = sum_sw + m%sw_down() * cfg%dt_fast
            associate (f => ob%fast_forcing(:, isub))
               exact = exact .and. f(PY_QAIR) == m%air_shv .and. f(PY_LWDOWN) == m%lw_down               &
                       .and. f(PY_PAR_DIFFUSE) == m%par_diffuse .and. f(PY_COSZ) == m%cosz           &
                       .and. f(PY_RHO_AIR) == m%air_density .and. f(PY_WIND) == m%wind                   &
                       .and. f(PY_TAIR) == m%air_temp .and. f(PY_SW_IN) == m%sw_down()
            end associate
         end do
         w = poly%diag%w
         call check(ob%n_fast_sub == cfg%n_fast_per_slow .and. exact,                              &
                    'the fast tier stages each sub-step''s forcing sample exactly')
         !---~---
         !   The soil slabs fold the ACTIVE layers only, so the inactive tail reads back as the
         ! fill value, as on the coarse tiers. The fixture needs such a tail.
         !---~---
         call check(test_profile%n_active < n_soil_layer_max,                                 &
                    'fixture has an inactive soil tail to be worth anything')
         call check(ob%fast_n_site == 1_ik .and. count(ob%fast_soil_live(1:n_soil_layer_max))       &
                    == test_profile%n_active, 'the fast tier folds only the active soil layers')
         !---~---
         !   The patch axis: each patch's staged row is its own, unweighted -- the last
         ! sub-step's is the state the step wrote back -- and the site mean is their area-
         ! weighted sum, in patch order (docs/science/diagnostics.md §4, The FAST tier by
         ! patch).
         !---~---
         block
            integer(ik) :: ip, nsub, na, kb
            real(wp)    :: site_cas
            logical     :: own, folded, skin
            nsub = cfg%n_fast_per_slow
            na = test_profile%n_active
            own = ob%fast_n_patch == poly%patch%n
            site_cas = 0.0_wp
            skin = .true.
            do ip = 1_ik, poly%patch%n
               kb = (ip - 1_ik) * n_soil_layer_max
               own = own .and. ob%fast_patch(PA_CAS_TEMP, ip, nsub) == poly%patch%cas(ip)%can_temp     &
                         .and. all(ob%fast_soil_temp_patch(kb+1_ik:kb+na, nsub)                        &
                                   == poly%patch%soil(ip)%temp(1:na))
               site_cas = site_cas + poly%patch%area(ip) * ob%fast_patch(PA_CAS_TEMP, ip, nsub)
               !---~---
               !   The skin temperature is the black-body temperature of the longwave up
               ! (docs/science/diagnostics.md §4, The skin temperature).
               !---~---
               skin = skin .and. abs(stefan_boltzmann * ob%fast_patch(PA_SKIN_TEMP, ip, nsub)**4        &
                                     - ob%fast_patch(PA_LW_UP, ip, nsub)) <= 1.0e-9_wp * ob%fast_patch(PA_LW_UP, ip, nsub)
            end do
            call check(skin, 'the skin temperature radiates the patch''s longwave up as a black body')
            folded = ob%fast_site(PA_CAS_TEMP, nsub) == site_cas
            call check(own, 'the fast tier stages each patch''s own sample and soil column')
            call check(folded, 'the fast tier''s site mean is the area-weighted sum of the patch rows')
         end block
         call check_close(w, cfg%n_fast_per_slow * cfg%dt_fast, 1.0e-9_wp,                         &
                          'the polygon block weighs each sub-step once (not once per patch)')
         call check_close(poly%diag%v(PY_TAIR) / w, sum_t / w, 1.0e-12_wp,                         &
                          'the polygon block holds the step-mean air temperature the loop used')
         call check_close(poly%diag%v(PY_QAIR) / w, sum_q / w, 1.0e-15_wp,                         &
                          'the polygon block holds the step-mean humidity')
         call check_close(poly%diag%v(PY_PAR_BEAM) / w, sum_pb / w, 1.0e-10_wp,                    &
                          'the polygon block holds the step-mean direct-beam PAR')
         call check_close(poly%diag%v(PY_SW_IN) / w, sum_sw / w, 1.0e-10_wp,                       &
                          'the polygon block holds the step-mean total shortwave')
         call check(poly%diag%v(PY_COSZ) / w > 0.5_wp,                                             &
                    'a 15-17 UTC summer window at Ithaca has the sun high (mean cos zenith > 0.5)')
         poly%diag%active = .false.
      end block

      call check(gpp_night < 1.0e-9_wp, 'night forcing window -> ~zero GPP (SW=0 propagated through met_instant)')
      call check(gpp_day > 1.0e-7_wp,   'day forcing window -> positive GPP')
      call check(gpp_day > 10.0_wp * max(gpp_night, 1.0e-30_wp), 'GPP tracks the diurnal shortwave (day >> night)')
      !---~---
      !   The phenology light count: no step of the night window has PAR above par_min, every
      ! step of the day window does, so the cohort counts 0 h and the window's hours.
      !---~---
      call check(light_night == 0.0_wp, 'night window -> no hours of light counted')
      call check(abs(light_day - cfg%n_fast_per_slow * cfg%dt_fast / 3600.0_wp) < 1.0e-9_wp, &
                 'day window -> every fast step counted as light (the window''s hours)')
      !---~---
      !   The phenology temperature: the cohort integrates its patch's canopy air [K h], so over
      ! the night window's hours it averages to within a few K of where the canopy air ended.
      !---~---
      call check(abs(temp_night / (cfg%n_fast_per_slow * cfg%dt_fast / 3600.0_wp) - tcas_n) < 3.0_wp, &
                 'night window -> the canopy-air integral averages to the canopy-air temperature')

      !---~---
      !   MULTI-PATCH x FORCING.
      ! The forced block above runs ONE patch, so it cannot see the patch loop's interaction with the
      ! met reader at all: met_advance/met_instant are called once per sub-step, outside the patch
      ! loop, and a single-patch fixture is order-identical whether or not they are, so it proves
      ! nothing about it. This runs the SAME window over THREE patches carrying identical cohorts and
      ! asserts they get identical GPP: the met stream is site-uniform, so any per-patch divergence
      ! means the reader's state leaked across the patch loop.
      !---~---
      block
         type(met_cursor_t) :: cur3
         real(wp) :: g1, g2, g3
         call init_bare_ground(poly, cfg, 3_ik)
         call use_test_column(poly)
         call add_cohort(poly, cfg, 1_ik, 1_ik, 0.3_wp, 16.0_wp)
         call add_cohort(poly, cfg, 2_ik, 1_ik, 0.3_wp, 16.0_wp)
         call add_cohort(poly, cfg, 3_ik, 1_ik, 0.3_wp, 16.0_wp)
         call finalize_init(poly)
         call site_cursor(cur3)
         call init_fast_state(poly, cfg)
         call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur3, step_start=DAY)
         g1 = poly%cohort%gpp_accum(poly%patch%cohort_offset(1))
         g2 = poly%cohort%gpp_accum(poly%patch%cohort_offset(2))
         g3 = poly%cohort%gpp_accum(poly%patch%cohort_offset(3))
         call check(g1 > 1.0e-7_wp, 'multi-patch forced run produces GPP at all')
         !---~---
         !   The reader-hoist assertion: patches 2 and 3 are BOTH downstream of patch 1 in the loop,
         ! so if the met reader were advanced per patch they would see different
         ! streams. They must agree EXACTLY.
         !---~---
         call check(abs(g3 - g2) <= 1.0e-14_wp * max(abs(g2), 1.0e-30_wp),                   &
                    'patches 2 and 3 see the SAME met stream (reader not advanced per patch)')
         !---~---
         !   adapt_dt_last (the adaptive controller's warm start) has per-patch storage and rides the
         ! patch lockstep, so identical patches must agree EXACTLY. Held on scratch shared across
         ! the patch loop it would be loop-carried -- patch 1 cold-starts and patches 2..N inherit
         ! their predecessor's step, ~1e-8 relative apart on IDENTICAL cohorts and forcing -- and
         ! the answer would depend on patch ORDER serially and on THREAD SCHEDULING in parallel
         ! (docs/science/numerical_scheme.md §6a).
         !---~---
         call check(abs(g1 - g2) <= 1.0e-14_wp * max(abs(g2), 1.0e-30_wp),                   &
                    'patch 1 == patch 2 exactly: no loop-carried controller warm start')
         g1_ref = g1
         g2_ref = g2
         g3_ref = g3                                 ! the 1-thread reference for the thread-invariance check below
      end block

      !---~---
      !   THREAD INVARIANCE (docs/science/numerical_scheme.md §6a).
      ! Re-run the identical multi-patch forced window at [run].n_threads = 4 and require the answer
      ! to be BYTE-identical to the 1-thread run above. In a build without OpenMP flags the directives
      ! are comments and this passes trivially -- but it is the assertion that fails the moment the
      ! reductions stop being folded in patch order, or a per-thread buffer starts being shared, and
      ! those are exactly the two failure modes that produce plausible wrong numbers rather than a
      ! crash. (The two traps behind them: ifx builds `private`/`firstprivate` copies of a derived
      ! type through a STATIC mold that every thread writes, and the kernel libraries' local arrays
      ! sit in static storage without -auto; see docs/building.md.)
      !---~---
      block
         type(met_cursor_t)  :: cur4
         real(wp) :: h1, h2, h3
         call init_bare_ground(poly, cfg, 3_ik)
         call use_test_column(poly)
         call add_cohort(poly, cfg, 1_ik, 1_ik, 0.3_wp, 16.0_wp)
         call add_cohort(poly, cfg, 2_ik, 1_ik, 0.3_wp, 16.0_wp)
         call add_cohort(poly, cfg, 3_ik, 1_ik, 0.3_wp, 16.0_wp)
         call finalize_init(poly)
         call site_cursor(cur4)
         call init_fast_state(poly, cfg)
         call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur4, step_start=DAY, patch_threads=4_ik)
         h1 = poly%cohort%gpp_accum(poly%patch%cohort_offset(1))
         h2 = poly%cohort%gpp_accum(poly%patch%cohort_offset(2))
         h3 = poly%cohort%gpp_accum(poly%patch%cohort_offset(3))
         call check(h1 == g1_ref .and. h2 == g2_ref .and. h3 == g3_ref,                      &
                    'n_threads = 4 reproduces n_threads = 1 EXACTLY')
      end block
      !---~---
      !   Net-longwave wiring: at night (SW=0) the sky (LWdown=340) is far colder than the surface
      ! (~sigma*T^4 ~ 385 W/m2), so the two-stream NET longwave (leaf + ground) is a radiative
      ! LOSS that drives the canopy air below its ~288 K start and the 288.5-291.5 K atmosphere.
      !---~---
      !---~---
      !   The threshold, measured 2x2 (2 h night window; LW off = abs_lw/abs_lw_ground at 0;
      ! store off = the leaf and wood heat capacities at 0):
      !                   LW on     LW off    LW signal
      !     store off     285.95    288.39    2.44 K
      !     store on      286.80    288.41    1.60 K
      ! The tissue heat store warms the night canopy air by 0.85 K, which is REAL: leaf and wood
      ! carry a heat capacity comparable to the canopy air's, so tissue shedding its excess
      ! lifts the air. It also eats part of the LW signal, so the threshold has to sit between
      ! the store-on pair, not the store-off pair. 288.0 K discriminates in BOTH configurations
      ! (margins 1.20/0.41 K with the store on, 2.05/0.39 K with it off). Re-measure both
      ! controls if either is touched.
      !---~---
      call check(tcas_n < 288.0_wp, 'net longwave wired: canopy air radiatively cools (net-LW loss to the cold sky)')
      write(*,'(a,es10.3,a,es10.3,a)') '   (forcing GPP: night=', gpp_night, '  day=', gpp_day, ' kgC/plant)'
      write(*,'(a,f7.3,a)') '   (night CAS temp=', tcas_n, ' K, radiatively cooled below the ~288 K start)'
   end block

   !---~---
   !   6. FORCING + canopy-RT cohort ORDER. Two same-PFT cohorts -- a TALL overstory and
   ! a SHORT understory -- share one patch, with EQUAL per-cohort LAI (so per-leaf PAR is a clean
   ! overstory-vs-understory discriminator, not diluted by differing leaf area). The two-stream
   ! canopy RT + the wind cascade must hand the TOP cohort more absorbed PAR AND more in-canopy
   ! wind (=> higher boundary-layer gb) than the shaded understory below it, so with the leaf's
   ! hydraulic water-stress NEUTRALIZED (below) its GPP per leaf area is higher. A cohort order
   ! fed to the RT or the aerodynamics the wrong way round (top<->bottom inverted) flips this, so
   ! it guards BOTH the canopy_ground_radiation reversal AND canopy_aerodynamics' reordering.
   ! (Left hydraulically limited, the taller cohort's more negative psi_leaf would legitimately
   ! close its stomata and INVERT the GPP ranking -- correct physics, but it masks the wiring.)
   !---~---
   block
      integer(ik)        :: itall, ishort, ii
      real(wp)           :: gpp_la_top, gpp_la_under
      real(wp), parameter :: LAI_EACH = 2.0_wp
      cfg%pft%wstress_psi_open  = -50.0_wp                        ! neutralize hydraulic stress (beta==1),
      cfg%pft%wstress_psi_close = -100.0_wp                       !   so the LIGHT/gb ordering drives GPP
      call derive_parameters(cfg)                                ! the leaf table takes them
      call build_soil_profile(cfg%soil, test_profile)            ! the site's column from [soil] from here on
      call init_bare_ground(poly, cfg, 1_ik)
      call use_test_column(poly)
      call add_cohort(poly, cfg, 1_ik, 1_ik, 1.0_wp, 45.0_wp)     ! tall overstory  (big diameter -> tall)
      call add_cohort(poly, cfg, 1_ik, 1_ik, 1.0_wp,  6.0_wp)     ! short understory (shaded below it)
      call finalize_init(poly)
      !---~---
      !   equalize per-cohort LAI (leaf_area is per-plant, set from diameter, independent of nplant),
      ! so the RT's vertical light gradient is the ONLY thing separating the two per-leaf PARs.
      !---~---
      do ii = 1_ik, poly%cohort%n
         poly%cohort%nplant(ii) = LAI_EACH / max(poly%cohort%leaf_area(ii), 1.0e-9_wp)
      end do
      call site_cursor(cur)

      call init_fast_state(poly, cfg)
      call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur, step_start=DAY)      ! 15-17 UTC (day)

      itall = 1_ik
      ishort = 1_ik                                              ! locate the tallest / shortest cohort
      do ii = 2_ik, poly%cohort%n
         if (poly%cohort%height(ii) > poly%cohort%height(itall))  itall  = ii
         if (poly%cohort%height(ii) < poly%cohort%height(ishort)) ishort = ii
      end do
      gpp_la_top   = poly%cohort%gpp_accum(itall)  / max(poly%cohort%leaf_area(itall),  1.0e-9_wp)
      gpp_la_under = poly%cohort%gpp_accum(ishort) / max(poly%cohort%leaf_area(ishort), 1.0e-9_wp)

      call check(itall /= ishort, 'two cohorts of distinct height were seeded (overstory + understory)')
      call check(gpp_la_top > gpp_la_under,                                                        &
                 'canopy-RT shading: top cohort gets more PAR/leaf -> higher GPP/leaf than understory')
      write(*,'(a,es10.3,a,es10.3,a)') '   (day GPP per leaf area: overstory=', gpp_la_top,        &
                                       '  understory=', gpp_la_under, ' kgC/m2)'
   end block

   !---~---
   !   7. MULTI-PATCH forcing: the per-patch forcing buffers must RESIZE to each patch's cohort
   ! count. A site whose FIRST-processed patch has FEWER cohorts than a later one (patch1=1,
   ! patch2=3; finalize_init keeps patch insertion order) would, with an allocate-once buffer,
   ! write patch 2's cohorts out of bounds. Under the Debug (-check all / -Mbounds) build this
   ! traps; here we assert every cohort gets a finite positive day GPP. The trailing BARE patch
   ! (patch3, 0 cohorts) also exercises canopy_ground_radiation's empty-canopy path under forcing.
   !---~---
   block
      integer(ik)        :: ii, ncoh_all
      real(wp)           :: gpp_min
      call build_soil_profile(cfg%soil, test_profile)            ! the site's column from [soil] from here on
      call init_bare_ground(poly, cfg, 3_ik)                     ! THREE patches (patch3 stays bare)
      call use_test_column(poly)
      call add_cohort(poly, cfg, 1_ik, 1_ik, 0.20_wp, 20.0_wp)   ! patch 1: 1 cohort (processed first)
      call add_cohort(poly, cfg, 2_ik, 1_ik, 0.20_wp, 25.0_wp)   ! patch 2: 3 cohorts (larger -> would overflow)
      call add_cohort(poly, cfg, 2_ik, 1_ik, 0.20_wp, 12.0_wp)
      call add_cohort(poly, cfg, 2_ik, 1_ik, 0.20_wp,  5.0_wp)
      call finalize_init(poly)                                   ! patch 3 keeps 0 cohorts (bare)
      call site_cursor(cur)
      call init_fast_state(poly, cfg)
      call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur, step_start=DAY)      ! 15-17 UTC (day)
      ncoh_all = poly%cohort%n
      gpp_min  = huge(1.0_wp)
      do ii = 1_ik, ncoh_all
         gpp_min = min(gpp_min, poly%cohort%gpp_accum(ii))
      end do
      call check(ncoh_all == 4_ik, 'multi-patch: all 4 cohorts (1 in patch1 + 3 in patch2) present')
      call check(gpp_min > 0.0_wp, 'multi-patch: every cohort got positive day GPP (forcing buffers resized)')
      write(*,'(a,i0,a,es10.3,a)') '   (multi-patch cohorts=', ncoh_all, '  min day GPP=', gpp_min, ' kgC/plant)'
   end block

   !---~---
   !   8. SEAM CONTINUITY: a forced leaf-carbon collapse between two fast_dynamics windows (an
   ! operator that drops leaf carbon without its water) must not reach the fast loop as a
   ! supersaturated store: settle_tissue_water, which the stepper runs before the fast loop, sheds
   ! the water above the new ceiling to the ground, and the fast loop then closes its budgets.
   !---~---
   block
      real(wp) :: mass_before, leaf_carbon_before

      call init_bare_ground(poly, cfg, 1_ik)
      call use_test_column(poly)
      call add_cohort(poly, cfg, 1_ik, 1_ik, 0.3_wp, 16.0_wp)
      call finalize_init(poly)
      call init_fast_state(poly, cfg)
      call site_cursor(cur)

      !--- One normal window evolves the birth water (the round trip block 2 exercises).
      call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur, step_start=DAY, worst_energy=we, worst_water=ww, &
                         n_budget_fail=n_budget_fail)
      mass_before        = poly%cohort%leaf_water_mass(1)
      leaf_carbon_before = poly%cohort%leaf_carbon(1)
      call check(mass_before > 0.0_wp, 'seam test: the leaves hold water before the forced collapse')

      !---~---
      !   Force a snap-to-bare-sized leaf-carbon collapse directly on the cohort: bleaf drops to
      ! 1% of its former value, so the OLD mass is now ~100x above the new ceiling
      ! water_sat*bleaf -- exactly the state a real dormant-canopy snap would leave behind.
      !---~---
      poly%cohort%leaf_carbon(1) = leaf_carbon_before * 0.01_wp
      call hold_cohort_tissue_temps(poly%cohort, 1_ik)   ! at the leaf's temperature, as an operator would

      call settle_tissue_water(poly, cfg, no_ledger)
      call check_close(poly%cohort%leaf_water_mass(1),                                              &
                       cfg%pft%hydraulics%pft(1)%leaf_curve%water_sat                               &
                       * poly%cohort%leaf_carbon(1), 1.0e-12_wp,                                    &
                       'seam test: the settle capped the leaf water at its new saturation')
      call check(poly%patch%owed(1)%water_rate > 0.0_wp, 'seam test: the excess went to the ground')
      call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur, step_start=NOON, worst_energy=we, worst_water=ww, &
                         n_budget_fail=n_budget_fail)
      call check(n_budget_fail == 0_ik, 'seam test: whole-column budgets still close after the forced collapse')
      call check(poly%cohort%leaf_water_mass(1) < 0.5_wp*mass_before,                               &
                 'seam test: leaf water mass dropped sharply (the excess was shed), not left at the old value')
      write(*,'(a,es10.3,a,es10.3,a)') '   (seam clamp: leaf water mass ', mass_before, ' -> ',      &
                                       poly%cohort%leaf_water_mass(1), ' kg/plant after a 100x bleaf collapse)'

      !---~---
      !   A BARE cohort (leaf_carbon = 0 -> leaf_water_mass = 0, its physical state) keeps its
      ! wood water: nothing re-seeds a store. Set the wood store 2% above the value a seed would
      ! give: with no leaves nothing draws on it and the roots take up no water from soil drier
      ! than the wood, so it barely moves, while a re-seed would pull it back by 2%.
      !---~---
      block
         real(wp)    :: wood_set, wood_after, dt_fast_save
         integer(ik) :: nsub_save
         poly%cohort%leaf_carbon(1)     = 0.0_wp
         poly%cohort%leaf_water_mass(1) = 0.0_wp
         wood_set = 1.02_wp * poly%cohort%wood_water_mass(1)  ! a 2% surplus a seed cannot produce
         poly%cohort%wood_water_mass(1) = wood_set
         call hold_cohort_tissue_temps(poly%cohort, 1_ik)
         !---~---
         !   ONE short sub-step: a re-seed from the soil puts the store back to 100% -- a 2% drop
         ! this check sees.
         !---~---
         dt_fast_save = cfg%dt_fast
         nsub_save    = cfg%n_fast_per_slow
         cfg%dt_fast         = 60.0_wp
         cfg%n_fast_per_slow = 1_ik
         call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur, step_start=AFTERNOON, worst_energy=we,  &
                            worst_water=ww, n_budget_fail=n_budget_fail)
         cfg%dt_fast         = dt_fast_save
         cfg%n_fast_per_slow = nsub_save
         wood_after = poly%cohort%wood_water_mass(1)
         write(*,'(a,es10.3,a,es10.3,a)') '   (dormant seam: wood water set ', wood_set, ' -> ', wood_after, &
               ' kg/plant after one 60 s step)'
         call check(abs(wood_after - wood_set) < 0.005_wp * wood_set,                                &
                    'dormant seam: bare cohort keeps its integrated wood water (not re-seeded)')
         call check(abs(poly%cohort%leaf_water_mass(1)) < 1.0e-12_wp,                                &
                    'dormant seam: a bare cohort holds no leaf water')
      end block
   end block

   !---~---
   !   9. SPLIT INVARIANCE and the LEAFLESS LEAF (docs/science/vegetation_energy_dynamics.md, "A
   ! thin tissue is a small tissue" and "A tissue with no area"). A thin stand -- 20 stems per
   ! hectare of a 20 cm tree, wood area index ~0.01 -- as one cohort and as two cohorts at half the
   ! density, through the whole fast loop (two-stream, aerodynamics, water network, ESDIRK2) over a
   ! forced day window: the tissue temperatures, the canopy air and the per-plant GPP must agree.
   ! A floor in ground units on a tissue's coupling or heat capacity, which only the half-density
   ! pair would cross, fails this. The step controller is held off (rtol and atol_scale large)
   ! so both stands take the same steps: its error norm (docs/science/numerical_scheme.md eq. (3))
   ! counts the pair's states twice, each against the same atol, so under a stiff ground coupling
   ! the two sub-step differently, by ~1e-3 K -- the integrator's error, not the physics'. The water
   ! network's own sub-step control (water_atol) counts them twice the same way, and is held off too:
   ! left on, the pair's wood water, and so its temperature, can differ by ~1e-5 K. Then the
   ! same tree without leaves: its leaf temperature is its wood's (a bud sits on its twig), and the
   ! budgets close.
   !---~---
   block
      integer(ik)        :: icase, nfail(3)
      real(wp)           :: t_leaf(3), t_wood(3), t_cas(3), gpp(3), d_split
      real(wp), parameter :: NPLANT_THIN = 0.002_wp, DBH_THIN = 20.0_wp
      real(wp), parameter :: HOLD_OFF = 1.0e6_wp     ! tolerances no step error reaches
      real(wp)           :: rtol0, atol_scale0, water_atol0
      rtol0 = cfg%rtol
      atol_scale0 = cfg%atol_scale
      water_atol0 = cfg%water_atol
      cfg%rtol = HOLD_OFF
      cfg%atol_scale = HOLD_OFF
      cfg%water_atol = HOLD_OFF
      call build_soil_profile(cfg%soil, test_profile)            ! the site's column from [soil] from here on
      do icase = 1_ik, 3_ik
         call init_bare_ground(poly, cfg, 1_ik)
         call use_test_column(poly)
         if (icase == 2_ik) then
            call add_cohort(poly, cfg, 1_ik, 1_ik, 0.5_wp*NPLANT_THIN, DBH_THIN)
            call add_cohort(poly, cfg, 1_ik, 1_ik, 0.5_wp*NPLANT_THIN, DBH_THIN)
         else
            call add_cohort(poly, cfg, 1_ik, 1_ik, NPLANT_THIN, DBH_THIN)
         end if
         call finalize_init(poly)
         if (icase == 3_ik) then                     ! leafless: no leaf carbon, so no leaf area
            poly%cohort%leaf_carbon(1) = 0.0_wp
            poly%cohort%leaf_water_mass(1) = 0.0_wp
            call set_cohort_size_from_carbon(poly%cohort, 1_ik)
            call hold_cohort_tissue_temps(poly%cohort, 1_ik)
         end if
         call site_cursor(cur)
         call init_fast_state(poly, cfg)
         call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur, step_start=DAY, n_budget_fail=nfail(icase))
         t_leaf(icase) = poly%cohort%leaf_temp(poly%cohort%n)
         t_wood(icase) = poly%cohort%wood_temp(poly%cohort%n)
         t_cas(icase)  = poly%patch%cas(1)%can_temp
         gpp(icase)    = poly%cohort%gpp_accum(poly%cohort%n)
         if (icase == 2_ik) call check(poly%cohort%leaf_temp(1) == poly%cohort%leaf_temp(2) .and.              &
                                       poly%cohort%wood_temp(1) == poly%cohort%wood_temp(2),                   &
                                       'split: the two half-density cohorts are identical')
      end do
      d_split = max(abs(t_leaf(2) - t_leaf(1)), abs(t_wood(2) - t_wood(1)), abs(t_cas(2) - t_cas(1)))
      write(*,'(a,es10.3,a,es10.3,a,f8.3,a,f8.3,a)') '   (split: worst temperature difference ', d_split,         &
            ' K, per-plant GPP ', abs(gpp(2) - gpp(1)) / gpp(1), ' relative; wood ', t_wood(1), ' K, canopy air ', &
            t_cas(1), ' K)'
      call check(d_split < 1.0e-6_wp, 'split: one cohort and two at half density reach the same temperatures')
      call check(abs(gpp(2) - gpp(1)) <= 1.0e-6_wp * gpp(1), 'split: the same GPP per plant')
      call check(all(nfail(1:3) == 0_ik), 'split and leafless: the whole-column budgets close')
      call check(poly%cohort%leaf_area(1) == 0.0_wp, 'leafless: the cohort has no leaf area')
      call check(t_leaf(3) == t_wood(3), 'leafless: the leaf takes its wood''s temperature')
      call check(abs(t_wood(3) - t_cas(3)) > 1.0e-3_wp, 'leafless: the wood is not at the canopy air''s temperature')
      cfg%rtol = rtol0
      cfg%atol_scale = atol_scale0
      cfg%water_atol = water_atol0
   end block

   !---~---
   !   10. BURIAL (docs/science/canopy_aerodynamics.md, "Snow on the canopy"). A sapling 2 m tall,
   ! its crown from half its height (crown_base_fraction), under a pack at 268 K and the fresh
   ! density, 1.5 m and then 2.5 m deep: the window's start leaves the share of its crown above the
   ! pack in the canopy, half and then none, its leaf area with it, and the canopy buried by the
   ! pack's depth over the canopy's height. A night and a noon window under each close every budget.
   !---~---
   block
      real(wp),        parameter :: DEPTHS(2) = [1.5_wp, 2.5_wp]       ! [m] the pack's depths
      real(wp),        parameter :: EXPOSED(2) = [0.5_wp, 0.0_wp]      ! [-] the crown's share above each
      real(wp),        parameter :: T_PACK = 268.0_wp                  ! [K]
      type(ed_time_t), parameter :: WINDOWS(2) = [NIGHT, NOON]
      type(fast_static_state_t)  :: static
      type(fast_dynamic_state_t) :: dynamic
      real(wp)    :: lai_open, expect
      integer(ik) :: icase, iwin, nfail
      character(len=40) :: tag
      do icase = 1_ik, 2_ik
         write(tag, '(a,f3.1,a)') 'burial under ', DEPTHS(icase), ' m of snow:'
         call init_bare_ground(poly, cfg, 1_ik)
         call use_test_column(poly)
         call add_cohort(poly, cfg, 1_ik, 1_ik, 0.5_wp, height_to_diameter(cfg%pft%allom(1), 2.0_wp))
         call finalize_init(poly)
         call init_fast_state(poly, cfg)
         call ensure_static_capacity(static, 1_ik)
         call ensure_dynamic_capacity(dynamic, 1_ik)
         call gather_patch(poly, cfg, 1_ik, static, dynamic)
         lai_open = static%lai(1)
         associate (gs => poly%patch%ground_surface(1))
            gs%water(WATER_LAYER)  = 250.0_wp * DEPTHS(icase)   ! [kg/m2] at a settled pack's density
            gs%energy(WATER_LAYER) = temp_to_internal_energy(0.0_wp, gs%water(WATER_LAYER), T_PACK, 0.0_wp)
            gs%depth(WATER_LAYER)  = DEPTHS(icase)
            gs%temp(WATER_LAYER)   = T_PACK
            gs%fliq(WATER_LAYER)   = 0.0_wp
         end associate
         call gather_patch(poly, cfg, 1_ik, static, dynamic)
         associate (allom => cfg%pft%allom(1))
            expect = crown_exposed_fraction(static%height(1), DEPTHS(icase), allom%crown_base_fraction,           &
                                            allom%snow_bending)
         end associate
         call check(abs(static%height(1) - 2.0_wp) < 1.0e-9_wp .and. lai_open > 0.0_wp,                            &
                    trim(tag)//' the sapling is 2 m tall, in leaf')
         call check(static%exposed(1) == expect .and. abs(expect - EXPOSED(icase)) < 1.0e-9_wp,                      &
                    trim(tag)//' the crown''s share above the pack')
         call check_close(static%lai(1), expect * lai_open, 1.0e-12_wp, trim(tag)//' its leaf area with it')
         call check_close(static%geom%bed_height, DEPTHS(icase), 1.0e-12_wp, trim(tag)//' the canopy stands on the pack')
         call check(static%geom%displace >= DEPTHS(icase) - 1.0e-12_wp,                                            &
                    trim(tag)//' its displacement is above the pack''s top')
         do iwin = 1_ik, size(WINDOWS, kind=ik)
            call site_cursor(cur)
            call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur, step_start=WINDOWS(iwin), worst_energy=we,    &
                               worst_water=ww, n_budget_fail=nfail)
            write(*,'(3a,i0,2(a,es10.3),a)') '   (', trim(tag), ' window ', iwin, ': worst energy ', we, ' J/m2, water ', &
                  ww, ' kg/m2)'
            call check(nfail == 0_ik .and. we < 1.0e-3_wp .and. ww < 1.0e-8_wp,                                   &
                       trim(tag)//' a window closes every budget')
         end do
      end do
   end block

   !---~---
   !   11. LEAVES AT ROUND-OFF (docs/science/canopy_radiation_transfer.md eq. (13);
   ! docs/science/vegetation_energy_dynamics.md, "A thin tissue is a small tissue"). A cohort of
   ! a woodless PFT, as a grass is, 1000 seedlings per m2 under a tree, through the whole fast
   ! loop over the late morning and noon, with leaves of 5.3e-23 kgC each, decayed to round-off
   ! (an area index of ~1e-18, a layer of the two-stream of its own), and of 5.3e-15. Every term
   ! of a leaf's balance scales with its area, so the two reach the same leaf temperature, and
   ! every budget closes. Taken as the difference of the column's fluxes, the thinner layer's
   ! absorption was that difference's round-off, ~1e-13 W/m2 whatever its area: here it put the
   ! leaves 0.1 K off, and at a savanna's grass a thousand times its coupling, below absolute zero.
   !---~---
   block
      real(wp),        parameter :: LEAF_C(2) = [5.3e-23_wp, 5.3e-15_wp]    ! [kgC/plant]
      type(ed_time_t), parameter :: WINDOWS(2) = [DAY, NOON]
      real(wp)    :: wai_b1_3, c0, lai_thin(2), t_leaf(2,2), t_wood(2,2)
      integer(ik) :: i, ithin, icase, iwin, nfail
      wai_b1_3 = cfg%pft%allom(3)%wai_b1
      cfg%pft%allom(3)%wai_b1 = 0.0_wp                                 ! PFT 3 has no wood area
      do icase = 1_ik, 2_ik
         call init_bare_ground(poly, cfg, 1_ik)
         call use_test_column(poly)
         call add_cohort(poly, cfg, 1_ik, 1_ik, 0.3_wp, 16.0_wp)                                    ! the tree
         call add_cohort(poly, cfg, 1_ik, 3_ik, 1000.0_wp, height_to_diameter(cfg%pft%allom(3), 1.0_wp))  ! the seedlings
         call finalize_init(poly)
         ithin = 0_ik
         do i = 1_ik, poly%cohort%n
            if (poly%cohort%pft(i) == 3_ik) ithin = i
         end do
         c0 = poly%cohort%leaf_carbon(ithin)
         poly%cohort%leaf_water_mass(ithin) = poly%cohort%leaf_water_mass(ithin) * LEAF_C(icase) / c0
         poly%cohort%leaf_carbon(ithin) = LEAF_C(icase)
         call set_cohort_size_from_carbon(poly%cohort, ithin)
         call hold_cohort_tissue_temps(poly%cohort, ithin)
         call init_fast_state(poly, cfg)
         lai_thin(icase) = poly%cohort%nplant(ithin) * poly%cohort%leaf_area(ithin)
         do iwin = 1_ik, size(WINDOWS, kind=ik)
            call site_cursor(cur)
            call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur, step_start=WINDOWS(iwin), worst_energy=we,    &
                               worst_water=ww, n_budget_fail=nfail)
            t_leaf(icase,iwin) = poly%cohort%leaf_temp(ithin)
            t_wood(icase,iwin) = poly%cohort%wood_temp(ithin)
            write(*,'(a,es10.3,a,i0,3(a,f9.4),a)') '   (seedling leaf area index ', lai_thin(icase), ', window ', iwin, &
                  ': leaf ', t_leaf(icase,iwin), ' K, wood ', t_wood(icase,iwin), ' K, canopy air ',              &
                  poly%patch%cas(1)%can_temp, ' K)'
            call check(nfail == 0_ik .and. we < 1.0e-3_wp .and. ww < 1.0e-8_wp,                               &
                       'leaves at round-off: a window closes every budget')
         end do
      end do
      call check(poly%cohort%wood_area(ithin) == 0.0_wp .and. lai_thin(1) < 1.0e-15_wp,                        &
                 'leaves at round-off: a woodless cohort with an area index below 1e-15')
      call check(all(t_leaf(1,:) > 250.0_wp .and. t_leaf(1,:) < 340.0_wp),                                    &
                 'leaves at round-off: its leaves stay at a physical temperature')
      write(*,'(a,2es10.3,a)') '   (leaves at round-off against 1e8 times their area: leaf, wood ',            &
            maxval(abs(t_leaf(1,:) - t_leaf(2,:))), maxval(abs(t_wood(1,:) - t_wood(2,:))), ' K apart)'
      call check(maxval(abs(t_leaf(1,:) - t_leaf(2,:))) < 1.0e-6_wp .and. maxval(abs(t_wood(1,:) - t_wood(2,:))) < 1.0e-6_wp, &
                 'leaves at round-off: they reach the temperature of leaves 1e8 times their area')
      cfg%pft%allom(3)%wai_b1 = wai_b1_3
   end block

   !---~---
   !   12. A moss carpet under a tree: PFT 3 made a moss, 4 cm tall with leaf area 2.5e-4 m2 per
   ! shoot (LAI 1.25 at 5000 shoots per m2), a floor conductance of 0.05 mol/m2/s, and leaves that
   ! hold up to 2 kg of surface water per m2 of leaf, with the canopy's surface water on: its cells
   ! start with 60 % of their water and its leaves hold 2 kg/m2 of ground.
   !---~---
   block
      type(ed_config_t) :: cfg_tree
      type(ed_time_t), parameter :: WINDOWS(2) = [DAY, NOON]
      integer(ik) :: i, imoss, iwin, nfail
      real(wp)    :: cells0, surface0, total0
      cfg_tree = cfg
      cfg%canopy_water_on                = .true.
      cfg%pft%allom(3)%growth_form       = GROWTH_MOSS
      cfg%pft%allom(3)%hgt_max           = 0.04_wp
      cfg%pft%allom(3)%lai_b1            = 2.5e-4_wp / 0.04_wp
      cfg%pft%allom(3)%lai_b2            = 1.0_wp
      cfg%pft%allom(3)%crown_base_fraction = 0.0_wp
      cfg%pft%root_to_leaf_ratio(3)      = 0.0_wp
      cfg%pft%stomatal_g0(3)             = 0.05_wp
      cfg%pft%leaf_surf_water_max(3)     = 2.0_wp
      call derive_parameters(cfg)                                ! the leaf and water tables take them
      call init_bare_ground(poly, cfg, 1_ik)
      call use_test_column(poly)
      call add_cohort(poly, cfg, 1_ik, 1_ik, 0.3_wp, 16.0_wp)        ! the tree
      call add_cohort(poly, cfg, 1_ik, 3_ik, 5000.0_wp, 0.0_wp)      ! the moss
      call finalize_init(poly)
      imoss = 0_ik
      do i = 1_ik, poly%cohort%n
         if (poly%cohort%pft(i) == 3_ik) imoss = i
      end do
      call init_fast_state(poly, cfg)
      call check(poly%cohort%fineroot_carbon(imoss) == 0.0_wp .and. poly%cohort%wood_water_mass(imoss) == 0.0_wp, &
                 'moss carpet: no roots, so no wood store')
      !--- Its cells at 60 % of their water and its leaves wet with 2 kg/m2 (a cohort holds its water per plant).
      poly%cohort%leaf_water_mass(imoss) = 0.6_wp * poly%cohort%leaf_water_mass(imoss)
      poly%cohort%leaf_surf_water(imoss) = 2.0_wp / poly%cohort%nplant(imoss)
      call hold_cohort_tissue_temps(poly%cohort, imoss)
      cells0   = poly%cohort%leaf_water_mass(imoss) * poly%cohort%nplant(imoss)
      surface0 = poly%cohort%leaf_surf_water(imoss) * poly%cohort%nplant(imoss)
      total0   = cells0 + surface0
      do iwin = 1_ik, size(WINDOWS, kind=ik)
         call site_cursor(cur)
         call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur, step_start=WINDOWS(iwin), worst_energy=we,       &
                            worst_water=ww, n_budget_fail=nfail)
         write(*,'(a,i0,4(a,f9.4),a,es10.3,a)') '   (moss carpet, window ', iwin, ': leaf ',                    &
               poly%cohort%leaf_temp(imoss), ' K, canopy air ', poly%patch%cas(1)%can_temp, ' K, cells ',      &
               poly%cohort%leaf_water_mass(imoss) * poly%cohort%nplant(imoss), ' kg/m2, on its leaves ',       &
               poly%cohort%leaf_surf_water(imoss) * poly%cohort%nplant(imoss), ' kg/m2, GPP ',                 &
               poly%cohort%gpp_accum(imoss), ' kgC/plant)'
         call check(nfail == 0_ik .and. we < 1.0e-3_wp .and. ww < 1.0e-8_wp, 'moss carpet: a window closes every budget')
         !--- A 4 cm carpet is coupled to the canopy air through its own thin boundary layer: it ends each window within 2 K of it.
         call check(abs(poly%cohort%leaf_temp(imoss) - poly%patch%cas(1)%can_temp) < 2.0_wp,                       &
                    'moss carpet: its leaves stay within 2 K of the canopy air')
         if (iwin == 1_ik) then
            call check(poly%cohort%leaf_water_mass(imoss) * poly%cohort%nplant(imoss) > cells0,                     &
                       'moss carpet: its cells refilled from the water on its leaves')
            call check(poly%cohort%wood_water_mass(imoss) == 0.0_wp, 'moss carpet: its wood holds no water')
            call check((poly%cohort%leaf_water_mass(imoss) + poly%cohort%leaf_surf_water(imoss))                       &
                       * poly%cohort%nplant(imoss) < total0,                                                           &
                       'moss carpet: it lost water to the air, and gained none from the soil')
         end if
      end do
      call check(poly%cohort%gpp_accum(imoss) > 0.0_wp, 'moss carpet: it assimilates')
      call check(poly%cohort%leaf_water_mass(imoss) > 0.0_wp .and. poly%cohort%wood_water_mass(imoss) == 0.0_wp, &
                 'moss carpet: its cells hold water, its wood none')
      call check(poly%cohort%leaf_temp(imoss) > 250.0_wp .and. poly%cohort%leaf_temp(imoss) < 340.0_wp,          &
                 'moss carpet: its leaves stay at a physical temperature')
      cfg = cfg_tree
   end block

   !---~---
   !   13. OWED RATES. Patch 2 is bare, so what it is owed is all it can show: the shed water
   ! reaches the ground (PA_SHED_WATER) and the growth respiration the canopy air (PA_NEE, with
   ! no soil carbon and no leaves to add to it).
   !---~---
   block
      real(wp)    :: owed_w(2), owed_h(2), owed_c(2), x(2), nee_none, nee_owed, shed_none
      integer(ik) :: np, ip
      type(ed_config_t) :: cfg_keep
      cfg_keep = cfg
      owed_w = [2.0e-6_wp, 5.0e-7_wp]
      owed_h = owed_w * 1.0e5_wp
      owed_c = [3.0_wp, 4.0_wp]

      !--- A window delivers the owed rates and clears them; the next window delivers none.
      call fresh_two_patches()
      do ip = 1_ik, 2_ik
         call add_owed_rates(poly%patch, ip, owed_w(ip), owed_h(ip), owed_c(ip))
      end do
      call site_cursor(cur)
      call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur, step_start=DAY)
      call patch_diag_value(poly%patch%diag, PA_SHED_WATER, x, np, 0.0_wp)
      call check_close(x(2), owed_w(2), 1.0e-9_wp * owed_w(2), 'owed rates: a window delivers the owed shed water')
      call check(all(poly%patch%owed(1:2)%water_rate == 0.0_wp) .and. all(poly%patch%owed(1:2)%enthalpy_rate == 0.0_wp) &
                 .and. all(poly%patch%owed(1:2)%co2_rate == 0.0_wp), 'owed rates: the window cleared every channel')
      call patch_diag_value(poly%patch%diag, PA_NEE, x, np, 0.0_wp)
      nee_owed = x(2)
      call reset_diag_block(poly%patch%diag)
      call site_cursor(cur)
      call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur, step_start=NOON)
      call patch_diag_value(poly%patch%diag, PA_SHED_WATER, x, np, 0.0_wp)
      call check(x(1) == 0.0_wp .and. x(2) == 0.0_wp, 'owed rates: the next window delivers no shed water')
      call fresh_two_patches()
      call site_cursor(cur)
      call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur, step_start=DAY)
      call patch_diag_value(poly%patch%diag, PA_NEE, x, np, 0.0_wp)
      nee_none = x(2)
      call check_close(nee_owed - nee_none, owed_c(2), 1.0e-9_wp, 'owed rates: a window delivers the owed CO2 to the canopy air')

      !--- With the stand frozen (slow_on off) a state file's owed amounts are dropped: no window delivers them.
      cfg%slow_on = .false.
      call fresh_two_patches()
      call site_cursor(cur)
      call advance_one_step(poly, cfg, ledgers, threads, met_src=src, met_cur=cur, step_start=DAY)
      call patch_diag_value(poly%patch%diag, PA_SHED_WATER, x, np, 0.0_wp)
      shed_none = x(1)
      call patch_diag_value(poly%patch%diag, PA_NEE, x, np, 0.0_wp)
      nee_none = x(2)
      call fresh_two_patches()
      do ip = 1_ik, 2_ik
         call add_owed_rates(poly%patch, ip, owed_w(ip), owed_h(ip), owed_c(ip))
      end do
      call site_cursor(cur)
      call advance_one_step(poly, cfg, ledgers, threads, met_src=src, met_cur=cur, step_start=DAY)
      call patch_diag_value(poly%patch%diag, PA_SHED_WATER, x, np, 0.0_wp)
      call check(x(1) == shed_none .and. x(2) == 0.0_wp, 'slow_on off: no window delivers a state file''s owed shed water')
      call patch_diag_value(poly%patch%diag, PA_NEE, x, np, 0.0_wp)
      call check(x(2) == nee_none, 'slow_on off: no window delivers a state file''s owed CO2')
      call check(all(poly%patch%owed(1:2)%co2_rate == 0.0_wp), 'slow_on off: the owed channels are empty after the step')
      cfg = cfg_keep

      !--- Both tiers on: a window delivers what the slow step before it owed, per patch.
      call fresh_two_patches()
      call site_cursor(cur)
      call advance_one_step(poly, cfg, ledgers, threads, met_src=src, met_cur=cur, step_start=NIGHT)
      do ip = 1_ik, 2_ik
         call add_owed_rates(poly%patch, ip, owed_w(ip), owed_h(ip), owed_c(ip))
      end do
      owed_w = poly%patch%owed(1:2)%water_rate
      call reset_diag_block(poly%patch%diag)      ! the step's own window is not the one measured
      call site_cursor(cur)
      call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur, step_start=DAY)
      call patch_diag_value(poly%patch%diag, PA_SHED_WATER, x, np, 0.0_wp)
      call check_close(x(1), owed_w(1), 1.0e-9_wp * owed_w(1), 'both tiers on: a window delivers the patch 1 owed water')
      call check_close(x(2), owed_w(2), 1.0e-9_wp * owed_w(2), 'both tiers on: a window delivers the patch 2 owed water')
      cfg = cfg_keep
   end block

   !--- 14. THERMAL ACCLIMATION: the step's own fast loop gives the day the mean and the table follow.
   block
      type(leaf_photo_table_t) :: expect
      type(ed_config_t)        :: cfg_keep
      cfg_keep = cfg
      cfg%n_fast_per_slow = 48_ik        ! a 2 h window, so one can end at midnight and another not reach it
      cfg%leaf_physiology%thermal_acclimation = .false.
      call fresh_two_patches()
      call site_cursor(cur)
      call advance_one_step(poly, cfg, ledgers, threads, met_src=src, met_cur=cur, step_start=DAY)
      call check(is_unset_positive(poly%site%t_growth_avg(1)), 'acclimation off: the growth temperature stays unset')
      call check(all(poly%site%leaf_photo(1)%pft%ds_vcmax == cfg%pft%leaf_photo%pft%ds_vcmax),              &
                 'acclimation off: the site''s leaf table is the PFT''s own')
      !--- A window that does not reach midnight completes no day: nothing to average.
      cfg%leaf_physiology%thermal_acclimation = .true.
      call fresh_two_patches()
      call site_cursor(cur)
      call advance_one_step(poly, cfg, ledgers, threads, met_src=src, met_cur=cur, step_start=DAY)
      call check(is_unset_positive(poly%site%t_growth_avg(1)), 'acclimation on, no day completed: the mean stays unset')
      !--- The window that ends at midnight completes the day, and the step's mean follows it.
      call fresh_two_patches()
      call site_cursor(cur)
      call advance_one_step(poly, cfg, ledgers, threads, met_src=src, met_cur=cur, step_start=LATE)
      call check_close(poly%site%t_growth_avg(1), poly%site%tair_closed(1),  &
                       1.0e-12_wp, 'acclimation on: the step seeds the growth temperature with its own day''s mean')
      call check(.not. is_unset_positive(poly%site%t_growth_avg(1)), 'acclimation on: the mean is set by the completed day')
      expect = cfg%pft%leaf_photo
      call acclimate_leaf_photo_table(poly%site%t_growth_avg(1), cfg%leaf_physiology%acclim_ds_vcmax_a,       &
                                      cfg%leaf_physiology%acclim_ds_vcmax_b, cfg%leaf_physiology%acclim_ds_jmax_a, &
                                      cfg%leaf_physiology%acclim_ds_jmax_b, cfg%leaf_physiology%acclim_jv_a,  &
                                      cfg%leaf_physiology%acclim_jv_b, expect)
      call check(all(poly%site%leaf_photo(1)%pft%ds_vcmax == expect%pft%ds_vcmax)                            &
                 .and. any(expect%pft%ds_vcmax /= cfg%pft%leaf_photo%pft%ds_vcmax),                          &
                 'acclimation on: the site''s leaf table is the PFT''s acclimated to that growth temperature')
      cfg = cfg_keep
   end block

   !---~---
   !   15. THE CALENDAR DAY (docs/science/plant_phenology.md §1): a window that ends at midnight
   ! completes the day and the loop folds the day's sums into its last completed values; one that
   ! does not leaves the day open. The clock does not depend on the step length (plan_day_closes).
   !---~---
   block
      real(wp)          :: closed(48), open_sec, closed2(96)
      type(ed_config_t) :: cfg_keep
      cfg_keep = cfg
      cfg%n_fast_per_slow = 48_ik        ! a 2 h window
      !--- The clock: a 12 h window completes no day, and the next one that reaches midnight does.
      open_sec = 0.0_wp
      call plan_day_closes(0.0_wp, open_sec, 12_ik, 3600.0_wp, closed(1:12))
      call check(all(closed(1:12) == 0.0_wp) .and. open_sec == 12.0_wp * 3600.0_wp, '12 h step from midnight: no day completes')
      call plan_day_closes(12.0_wp * 3600.0_wp, open_sec, 12_ik, 3600.0_wp, closed(1:12))
      call check(closed(12) == day_sec .and. all(closed(1:11) == 0.0_wp) .and. open_sec == 0.0_wp,                 &
                 '12 h step to midnight: the day completes at its last sub-step, with 24 h covered')
      !--- A window that starts after a gap covers only the part of the day it saw.
      open_sec = 0.0_wp
      call plan_day_closes(18.0_wp * 3600.0_wp, open_sec, 12_ik, 3600.0_wp, closed(1:12))
      call check(closed(6) == 6.0_wp * 3600.0_wp .and. open_sec == 6.0_wp * 3600.0_wp,                            &
                 'a window from 18 h: the day it closes covers 6 h, 6 h of the next are left open')
      !--- Two days in one window complete two.
      open_sec = 0.0_wp
      call plan_day_closes(0.0_wp, open_sec, 96_ik, 1800.0_wp, closed2)
      call check(count(closed2 > 0.0_wp) == 2 .and. closed2(48) == day_sec .and. closed2(96) == day_sec           &
                 .and. open_sec == 0.0_wp, 'a 2-day window completes two days of 24 h')
      !--- The window and the state: DAY (15-17 UTC) leaves the day open ...
      call fresh_two_patches()
      call site_cursor(cur)
      call open_step(poly)
      call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur, step_start=DAY)
      call check(poly%days_closed == 0_ik .and. poly%day_open_seconds == 7200.0_wp,                              &
                 'a window inside the day completes none and leaves 2 h open')
      call check(is_unset_positive(poly%cohort%pheno_temp_day(1)), 'no completed day: the phenology has none to read')
      call check(poly%cohort%light_hours_accum(1) > 0.0_wp .and. poly%site%tair_day_n(1) == 96_ik,               &
                 'the open day holds the window''s hours of light and samples')
      !--- ... and the next, to midnight, completes it.
      call site_cursor(cur)
      call fast_dynamics(poly, cfg, threads, met_src=src, met_cur=cur, step_start=LATE)
      call check(poly%days_closed == 1_ik .and. poly%day_open_seconds == 0.0_wp, 'the window to midnight completes the day')
      call check(poly%cohort%light_hours_day(1) > 0.0_wp .and. poly%cohort%light_hours_accum(1) == 0.0_wp,         &
                 'the completed day holds the hours of light and the open day starts again')
      call check(poly%cohort%pheno_temp_day(1) > 250.0_wp .and. poly%cohort%pheno_temp_day(1) < 330.0_wp,         &
                 'the completed day holds the canopy-air temperature of its 4 h')
      call check(poly%cohort%predawn_psi_leaf(1) <= 0.0_wp .and. poly%cohort%predawn_psi_leaf(1) > -50.0_wp,      &
                 'the completed day holds its maximum leaf potential')
      call check(poly%site%tair_day_n(1) == 0_ik .and. .not. is_unset_positive(poly%site%tair_closed(1)),        &
                 'the site''s open air-temperature day is empty and the completed day has a mean')
      !--- The next step opens: the stomata's predawn value is the day's, the day closed is forgotten.
      call open_step(poly)
      call check(poly%cohort%dmax_psi_leaf(1) == poly%cohort%predawn_psi_leaf(1) .and. poly%days_closed == 0_ik,  &
                 'the next step rolls the completed day into the stomata''s predawn value')
      !--- A step of two days reads the mean of its two days' temperature and light, and the second's predawn.
      call open_step(poly)
      poly%cohort%pheno_temp_accum(1)    = 288.0_wp * 24.0_wp
      poly%cohort%light_hours_accum(1)   = 10.0_wp
      poly%cohort%dmax_psi_leaf_accum(1) = -0.5_wp
      call close_cohort_day(poly, 1_ik, day_sec)
      poly%cohort%pheno_temp_accum(1)    = 292.0_wp * 24.0_wp
      poly%cohort%light_hours_accum(1)   = 14.0_wp
      poly%cohort%dmax_psi_leaf_accum(1) = -0.2_wp
      call close_cohort_day(poly, 1_ik, day_sec)
      call check_close(poly%cohort%pheno_temp_day(1), 290.0_wp, 1.0e-12_wp, 'a 2-day step: mean temperature')
      call check_close(poly%cohort%light_hours_day(1), 12.0_wp, 1.0e-12_wp, 'a 2-day step: mean hours of light')
      call check_close(poly%cohort%predawn_psi_leaf(1), -0.2_wp, 1.0e-12_wp, 'a 2-day step: the second day''s predawn')
      !--- A cohort that saw only the second day averages that one day.
      call open_step(poly)
      poly%cohort%pheno_temp_accum(1)    = 288.0_wp * 24.0_wp
      poly%cohort%light_hours_accum(1)   = 10.0_wp
      call close_cohort_day(poly, 1_ik, day_sec)
      poly%cohort%days_seen(1) = 0_ik            ! as a cohort born after the first day
      poly%cohort%pheno_temp_accum(1)    = 292.0_wp * 24.0_wp
      poly%cohort%light_hours_accum(1)   = 14.0_wp
      call close_cohort_day(poly, 1_ik, day_sec)
      call check_close(poly%cohort%pheno_temp_day(1), 292.0_wp, 1.0e-12_wp, 'a cohort born mid-step uses the days it saw')
      cfg = cfg_keep
   end block

   !---~---
   !   A TOWER OVER PATCHES OF DIFFERENT HEIGHTS (docs/science/forcing.md §8, "The reference
   ! heights"): the sensor is a fixed height above the site's mean zero plane, so every patch's
   ! surface layer starts that offset above its own zero plane, as a reanalysis's heights do. The
   ! same stand under a sensor declared above the ground (height H) and under one declared above
   ! the zero plane at H less the site's mean displacement gives each patch the same friction
   ! velocity.
   !---~---
   block
      type(polygon_t)   :: tall_short
      type(ed_config_t) :: cfg_saved
      real(wp)    :: d(8), u_ground(8), u_plane(8), d_site
      integer(ik) :: np, ip
      real(wp), parameter :: SENSOR = 60.0_wp
      cfg_saved = cfg
      cfg%forcing%wind_exposure = WIND_EXPOSURE_LOCAL
      cfg%forcing%wind_height  = SENSOR
      cfg%forcing%tq_height    = SENSOR
      cfg%forcing%height_above = HEIGHT_ABOVE_GROUND
      call fresh_tall_short(tall_short)
      call site_cursor(cur)
      call fast_dynamics(tall_short, cfg, threads, met_src=src, met_cur=cur, step_start=NOON)
      call patch_diag_value(tall_short%patch%diag, PA_DISPLACE, d, np, 0.0_wp)
      call patch_diag_value(tall_short%patch%diag, PA_USTAR, u_ground, np, 0.0_wp)
      call check(d(1) > 5.0_wp .and. d(2) > 0.0_wp .and. abs(d(1) - d(2)) > 2.0_wp,                          &
                 'a tower over two patches: the patches differ in displacement')
      d_site = (tall_short%patch%area(1) * d(1) + tall_short%patch%area(2) * d(2))                          &
               / (tall_short%patch%area(1) + tall_short%patch%area(2))
      cfg%forcing%wind_height  = SENSOR - d_site
      cfg%forcing%tq_height    = SENSOR - d_site
      cfg%forcing%height_above = HEIGHT_ABOVE_ZERO_PLANE
      call fresh_tall_short(tall_short)
      call site_cursor(cur)
      call fast_dynamics(tall_short, cfg, threads, met_src=src, met_cur=cur, step_start=NOON)
      call patch_diag_value(tall_short%patch%diag, PA_USTAR, u_plane, np, 0.0_wp)
      do ip = 1_ik, 2_ik
         call check_close(u_ground(ip), u_plane(ip), 2.0e-3_wp * u_plane(ip),                                &
                          'a tower''s sensor is the site''s mean offset above each patch''s own zero plane')
      end do
      call check(all(u_ground(1:2) > 0.0_wp), 'the patches'' friction velocities are positive')
      !--- The site's mean is the patches' by their areas, in patch order, and 0 for a site with no patch.
      tall_short%patch%area(1:2) = [0.25_wp, 0.75_wp]
      call site_mean_displacement(tall_short, [10.0_wp, 30.0_wp], d(1:1))
      call check_close(d(1), 25.0_wp, 1.0e-12_wp, 'the site''s mean displacement is its patches'' by area')
      cfg = cfg_saved
   end block

   call met_close(src)
   write(*,'(a)')          '   PASS'
   write(*,'(a,f7.2,a,f7.2,a)') '   (patch-1 CAS temp ', t_cas0, ' -> ', t_cas1, ' K)'
   write(*,'(a,es10.3,a,es10.3,a)') '   (worst whole-column resid: energy=', we, ' J/m2  water=', ww, ' kg/m2)'

contains

   !--- Two patches, a tall tree in patch 1 and a short one in patch 2, with the patch diagnostics on.
   subroutine fresh_tall_short(p)
      type(polygon_t), intent(inout) :: p
      call init_bare_ground(p, cfg, 2_ik)
      call use_test_column(p)
      call add_cohort(p, cfg, 1_ik, 1_ik, 0.3_wp, 40.0_wp)
      call add_cohort(p, cfg, 2_ik, 1_ik, 0.3_wp, 5.0_wp)
      call finalize_init(p)
      call init_fast_state(p, cfg)
      call alloc_patch_diag(p%patch%diag, max(p%patch%cap, 1_ik), .true.)
   end subroutine fresh_tall_short

   !--- Two patches, patch 1 with a tree and patch 2 bare, with the patch diagnostics on.
   subroutine fresh_two_patches()
      call init_bare_ground(poly, cfg, 2_ik)
      call use_test_column(poly)
      call add_cohort(poly, cfg, 1_ik, 1_ik, 0.3_wp, 16.0_wp)
      call finalize_init(poly)
      call init_fast_state(poly, cfg)
      call alloc_patch_diag(poly%patch%diag, max(poly%patch%cap, 1_ik), .true.)
   end subroutine fresh_two_patches

   !---~---
   !   The test's hand-built soil column is the site's, which the fast loop runs on, starting
   ! at 0.30 in every layer.
   !---~---
   subroutine use_test_column(p)
      type(polygon_t), intent(inout) :: p
      p%site%surface(1)%soil_profile = test_profile
      p%site%surface(1)%theta_start  = 0.30_wp
   end subroutine use_test_column

   !--- A fresh cursor on the forcing file at the site, as a run gives each polygon one.
   subroutine site_cursor(c)
      type(met_cursor_t), intent(out) :: c
      call met_cursor_init(src, c, 1_ik, cfg%forcing%latitude, cfg%forcing%longitude, cfg%forcing%elevation)
   end subroutine site_cursor

   !---~---
   !   Write a 1-day hourly (time=25, grid=1) ED-MORE forcing NetCDF with a diurnal shortwave
   ! (peaks ~17 UTC at Ithaca) so the fast loop sees a real day/night cycle.
   !---~---
   subroutine write_diurnal_forcing(path)
      character(len=*), intent(in) :: path
      integer, parameter :: NT = 25
      real(wp) :: values(NT, 7), hh, sw
      integer :: it
      do it = 1, NT
         hh = real(it - 1, wp)
         sw = max(0.0_wp, 850.0_wp * sin(3.14159265_wp * (hh - 11.0_wp) / 12.0_wp))
         if (hh < 11.0_wp .or. hh > 23.0_wp) sw = 0.0_wp
         values(it, 1) = 290.0_wp + 6.0_wp * sin(2.0_wp * 3.14159265_wp * (hh - 15.0_wp) / 24.0_wp)   ! Tair
         values(it, 2) = 0.010_wp                                                                      ! Qair
         values(it, 3) = 97500.0_wp                                                                    ! PSurf
         values(it, 4) = 2.5_wp                                                                        ! Wind
         values(it, 5) = 0.0_wp                                                                        ! Rainf
         values(it, 6) = sw                                                                            ! SWdown
         values(it, 7) = 340.0_wp                                                                      ! LWdown
      end do
      call write_forcing_one_grid(path, NT, 3600.0_wp, 'seconds since 2020-07-01 00:00:00', values)
   end subroutine write_diurnal_forcing

end program test_fast_driver
