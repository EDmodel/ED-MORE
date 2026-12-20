! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_fast_dynamics -- the polygon's fast loop over one slow step, the window
! (docs/science/order_of_processes.md §3). fast_dynamics samples the forcing, then for
! each patch gathers its state (ed_fast_state), runs n_fast_per_slow sub-steps of
! fast_step on its forcing (ed_fast_forcing), records each sub-step for the output
! (ed_fast_diag) and for the slow step, and writes the state back. The polygon's sums
! are folded in patch order after the loop.
!---~---
module ed_fast_dynamics
   use ed_kinds,                only : wp, ik, lk
   use ed_float_mode,           only : use_abrupt_underflow
   use ed_numerics,             only : ascending_order
   use ed_config,               only : ed_config_t
   use ed_budget_check,         only : budget_t, budget_merge
   use ed_phase_timers,         only : phase_times_t, timer_tick, timer_since, timer_merge, PH_FAST_SETUP,       &
                                       PH_STAGING, PH_PATCH_LOOP, PH_FOLD, PH_GATHER, PH_PATCH_FORCING,         &
                                       PH_FAST_STEP, PH_RECORD, PH_SCATTER
   use ed_solve_counts,         only : solve_counts_t, solve_counts_merge
   use ed_correction_register,  only : correction_register_t, register_merge
   use ed_time,                 only : ed_time_t, seconds_into_day
   use ed_output_types,         only : output_buffers_t
   use ed_met_types,            only : met_source_t, met_cursor_t, met_forcing_t
   use ed_met,                  only : met_co2
   use ed_forcing_params,       only : CO2_SOURCE_FILE, HEIGHT_ABOVE_GROUND
   use ed_polygon_state_vars,   only : polygon_t, patch_polygon_area
   use ed_patch_state_vars,     only : surface_layer_top_temp, clear_owed_rates
   use ed_fast_integ_types,         only : fast_static_state_t, fast_dynamic_state_t, fast_forcing_t, &
                                           fast_output_t, fast_workspace_t, step_report_t, &
                                           ensure_static_capacity, ensure_dynamic_capacity, &
                                           ensure_forcing_capacity, ensure_output_capacity, N_WORK, &
                                           WORK_INTEG_STEPS, WORK_INTEG_REJECT, WORK_WATER_NSUB, &
                                           WORK_WATER_NEWTON, WORK_WATER_REJECT, WORK_WATER_NFAIL, &
                                           WORK_RK45_RESCUE, WORK_CLAMP_STAGE, WORK_STAGE_UNCONVERGED, &
                                           WORK_STAGE_SINGULAR, WORK_MARCH_FLOOR_ERROR, &
                                           WORK_MARCH_NONFINITE, WORK_MARCH_TRIAL_CAP, &
                                           WORK_SOIL_HEAT_UNCONVERGED, WORK_STACK_FALLBACK, &
                                           WORK_STACK_SWEEP_CAP, WORK_WATER_FORCED_NEWTON, &
                                           WORK_WATER_FORCED_HELD, WORK_WATER_HELD_OUT, &
                                           WORK_AERO_USTAR_FLOOR, WORK_AERO_ZETA_HELD, &
                                           WORK_AERO_WIND_FLOOR, WORK_AERO_GROUND_STAB_CAP, &
                                           WORK_AERO_COHORT_WIND_FLOOR, WORK_AERO_GBH_FLOOR, &
                                           WORK_LEAF_AT_G0, WORK_LEAF_VPD_FLOOR, &
                                           WORK_LEAF_UNCONVERGED, &
                                           WORK_WATER_NEG_READ, WORK_TISSUE_OVERFULL, WORK_AERO_REF_HEIGHT_FLOOR
   use ed_fast_integ_march,         only : surface_source_slopes_t
   use ed_fast_integ_stepper,          only : fast_step
   use ed_fast_state,           only : gather_patch, scatter_patch, accumulate_fast_to_slow,  &
                                       seed_start_canopy_air, plan_day_closes, close_cohort_day
   use ed_fast_forcing,         only : sample_window, site_forcing, patch_forcing, site_mean_displacement
   use ed_fast_diag,            only : size_staging, record_substep, fold_window
   !$ use omp_lib,               only : omp_get_thread_num
   implicit none
   private

   public :: fast_dynamics, fast_threads_t

   !---~---
   !   Slots of the reduction staging: each (patch, sub-step) writes its own cells, folded in patch
   ! order after the loop, so the sums do not move with the thread count
   ! (docs/science/numerical_scheme.md §6a).
   !---~---
   integer(ik), parameter :: RED_TAIR_DAY  = 1_ik   ! daily-mean air-temperature accumulator [K]
   !--- The step report's work counters, area-weighted: slot RED_WORK + WORK_*.
   integer(ik), parameter :: RED_WORK        = 1_ik
   !--- Rain and snow as split at each patch's canopy-air top, area-weighted (docs/science/forcing.md §7).
   integer(ik), parameter :: RED_RAINF       = RED_WORK + N_WORK + 1_ik   ! rain [kg/m2/s]
   integer(ik), parameter :: RED_SNOWFALL    = RED_WORK + N_WORK + 2_ik   ! snow [kg/m2/s]
   integer(ik), parameter :: N_RED           = RED_SNOWFALL

   !---~---
   !   Everything one fast step reads and writes besides cfg and the site, one per thread: the
   ! patch's static and dynamic state, its forcing, the step's output and its workspace.
   ! Each is sized to the largest patch its thread has met, and every reader loops to the
   ! active count, never to size().
   !---~---
   type :: fast_step_data_t
      type(fast_static_state_t)  :: static
      type(fast_dynamic_state_t) :: dynamic
      type(fast_forcing_t)       :: forcing
      type(fast_output_t)        :: out
      !---~---
      !   Allocated by ensure_step_data: as a plain component, the record's default
      ! initialization grows large enough that gfortran 11 warns, falsely, that the array's
      ! allocation reads uninitialized descriptors.
      !---~---
      type(fast_workspace_t), allocatable :: work
   end type fast_step_data_t

   !---~---
   !   The patch loop's step data, one slot per thread, kept over the run: its own thread sizes
   ! a slot and writes it first (ensure_step_data, in the loop), so its memory is that thread's
   ! and a window allocates nothing the last one had. A step reads nothing a patch leaves in
   ! them: every record the step reads it sets first (docs/science/numerical_scheme.md §6a).
   ! A region keeps one per thread of its polygon loop (polygon_step); a test keeps its own.
   !---~---
   type :: fast_threads_t
      type(fast_step_data_t), allocatable :: slot(:)
   end type fast_threads_t

contains

   !---~---
   !   The sites' air temperature by calendar day. tsum and tn hold each site's samples by the day
   ! segment they fall in (segment 0 continues the day open at the window's start, segment j
   ! starts after the j-th midnight). The open day takes segment 0, each midnight closes it into
   ! the step's mean temperature of completed days (the first replaces it, later ones keep a
   ! running mean), and the last segment is the day left open. A site with no sample in a day
   ! (no patch) has no mean to close.
   !---~---
   subroutine fold_site_air_days(poly, tsum, tn, nclose)
      type(polygon_t), intent(inout) :: poly
      real(wp),        intent(in)    :: tsum(:,0:)
      integer(ik),     intent(in)    :: tn(:,0:)
      integer(ik),     intent(in)    :: nclose
      integer(ik) :: is, j, k
      real(wp)    :: t_day
      do is = 1_ik, poly%site%n
         poly%site%tair_day_sum(is) = poly%site%tair_day_sum(is) + tsum(is, 0)
         poly%site%tair_day_n(is)   = poly%site%tair_day_n(is)   + tn(is, 0)
         do j = 1_ik, nclose
            if (poly%site%tair_day_n(is) > 0_ik) then
               t_day = poly%site%tair_day_sum(is) / real(poly%site%tair_day_n(is), wp)
               k = poly%days_closed + j
               if (k <= 1_ik) then
                  poly%site%tair_closed(is) = t_day
               else
                  poly%site%tair_closed(is) = poly%site%tair_closed(is) + (t_day - poly%site%tair_closed(is)) / real(k, wp)
               end if
            end if
            poly%site%tair_day_sum(is) = tsum(is, j)
            poly%site%tair_day_n(is)   = tn(is, j)
         end do
      end do
   end subroutine fold_site_air_days

   !---~---
   !   Advance every patch of the polygon by one slow step of fast biophysics:
   ! n_fast_per_slow sub-steps on the forcing source's samples, or on one fixed record
   ! without one. The optional outputs report the worst whole-column budget residuals and
   ! the failure count, for a caller that asserts conservation. A start's first window
   ! (poly%deferred%seed_canopy_air) puts the canopy air at the window's first sample and clears
   ! the flag.
   !---~---
   subroutine fast_dynamics(poly, cfg, threads, met_src, met_cur, step_start, worst_energy, worst_water,  &
                            n_budget_fail, out_bufs, run_energy_budget, run_water_budget,      &
                            run_face_budget, patch_threads, run_work, run_outflow_fail, run_times,     &
                            run_counts, run_register)
      type(polygon_t),      intent(inout) :: poly
      type(ed_config_t),  intent(in)      :: cfg
      type(fast_threads_t), intent(inout) :: threads              ! the patch loop's step data, kept over the run
      type(met_source_t), optional, intent(in)    :: met_src       ! the run's forcing source (read-only here)
      type(met_cursor_t), optional, intent(inout) :: met_cur       ! this polygon's cursor (per-sub-step met)
      type(ed_time_t),    optional, intent(in)    :: step_start    ! calendar time at the start of this slow step
      real(wp),    optional, intent(out)  :: worst_energy, worst_water
      integer(ik), optional, intent(out)  :: n_budget_fail
      type(output_buffers_t), optional, intent(inout) :: out_bufs  ! this polygon's FAST-tier staging (when on)
      !---~---
      !   Run-level whole-column ledgers, which take the step's area-weighted ledgers: their signed
      ! cumulative residual shows a one-signed bias below the per-step tolerance.
      !---~---
      type(budget_t), optional, intent(inout) :: run_energy_budget, run_water_budget
      !--- The per-layer face-closure ledger, folded the same way: it sees a vertical misplacement.
      type(budget_t), optional, intent(inout) :: run_face_budget
      !--- Threads for the patch loop: [run].n_threads in a one-polygon run, else 1 (the default).
      integer(ik),         optional, intent(in) :: patch_threads
      !--- Run-level work counts (WORK_*), every patch's steps summed, unweighted.
      integer(ik),         optional, intent(inout) :: run_work(:)
      !--- Run-level count of the whole-column outflow splits that breached tolerance.
      integer(ik),         optional, intent(inout) :: run_outflow_fail
      !---~---
      !   The numerics report's records (docs/science/numerical_scheme.md §5c, §6b): the polygon's
      ! phase times (the patches' summed over the threads), the solve counts, and the
      ! post-hoc corrections, folded in patch order with each patch's area.
      !---~---
      type(phase_times_t),         optional, intent(inout) :: run_times
      type(solve_counts_t),        optional, intent(inout) :: run_counts
      type(correction_register_t), optional, intent(inout) :: run_register

      !---~---
      !   The window's samples, each site's after its terrain, and their times: the same for every
      ! patch, made before the patch loop. Without forcing, every one is the fixed record.
      !---~---
      type(met_forcing_t), allocatable :: met_sample(:)     ! (sub-step)
      type(met_forcing_t), allocatable :: met_site(:,:)     ! (sub-step, site)
      type(ed_time_t),     allocatable :: t_sample(:)       ! (sub-step)
      type(met_forcing_t) :: met_ref                        ! the air every sub-step reads without forcing
      !---~---
      !   Reduction staging: one cell per (slot, sub-step, patch), assigned once in the patch loop
      ! (so never zeroed) and folded into the polygon in patch order after it.
      !---~---
      real(wp),       allocatable :: red_site(:,:,:)                           ! (N_RED, sub-step, patch)
      real(wp),       allocatable :: red_worst_energy(:), red_worst_water(:)   ! (patch); max-folded
      type(budget_t), allocatable :: red_budget_energy(:), red_budget_water(:) ! (patch); area-merged
      type(budget_t), allocatable :: red_budget_face(:)                        ! (patch); area-merged
      integer(ik),    allocatable :: red_nfail(:)                              ! (patch) budget-failure counts
      integer(ik),    allocatable :: red_nfail_outflow(:)                      ! (patch) outflow-split failures
      type(correction_register_t), allocatable :: red_register(:)              ! (patch); area-merged
      integer(ik),    allocatable :: patch_work(:,:)                             ! (N_WORK, patch) work over the steps
      real(wp),       allocatable :: rain_sub(:), snow_sub(:)                  ! (sub-step) the patches' split
      type(budget_t) :: site_energy_budget, site_water_budget, site_face_budget
      real(wp)    :: area
      real(wp)    :: t_buried   ! [K] the ground's surface, where a buried crown sits
      integer(ik) :: ip, isub, npatch, ncoh_max, nsub, n_thread, ith, is_p, k, iv
      integer(ik), allocatable :: visit(:)          ! the patch loop's order, costliest first
      real(wp),    allocatable :: neg_cost(:)
      real(wp),    allocatable :: patch_displace(:)   ! (patch) [m] each patch's zero-plane displacement
      real(wp),    allocatable :: site_displace(:)    ! (site)  [m] the area-weighted mean of its patches'
      integer(lk) :: tick0, tick1, tick_rate
      logical     :: do_forcing, do_fast
      !--- The calendar-day clock of the window (plan_day_closes) and the sites' air temperature by day.
      real(wp),    allocatable :: closed_sec(:)        ! (sub-step) [s] covered by the day the sub-step completes; 0: none
      integer(ik), allocatable :: day_seg(:)           ! (sub-step) days completed before it: the day it belongs to
      real(wp),    allocatable :: tsum(:,:)            ! (site, day segment) [K] sum of the samples
      integer(ik), allocatable :: tn(:,:)              ! (site, day segment) samples
      real(wp)    :: open_sec
      integer(ik) :: nclose
      type(phase_times_t) :: times    ! the polygon-level phases of this window
      integer(lk) :: lap, sub_lap     ! [clock ticks] the timers' laps (0 with the report off)

      times%on = .false.
      if (present(run_times)) times%on = run_times%on
      lap = timer_tick(times)

      !---~---
      !   Live forcing drives the sub-steps when it is on and a source, cursor and step time are
      ! given; otherwise every sub-step reads met_forcing_t's defaults, the reference climate,
      ! at the run's CO2 (docs/science/forcing.md §2, §12).
      !---~---
      do_forcing = cfg%forcing%forcing_on .and. present(met_src) .and. present(met_cur)          &
                   .and. present(step_start)
      met_ref = met_forcing_t()
      met_ref%co2 = cfg%forcing%co2_const
      if (cfg%forcing%co2_source == CO2_SOURCE_FILE .and. present(met_src) .and. present(step_start))    &
         met_ref%co2 = met_co2(met_src, step_start)
      npatch   = poly%patch%n
      nsub     = cfg%n_fast_per_slow
      n_thread = 1_ik
      if (present(patch_threads)) n_thread = max(1_ik, patch_threads)

      poly%fast_seconds = real(nsub, wp) * cfg%dt_fast   ! the window the slow step reads
      !---~---
      !   The calendar days the window completes: its sub-steps are placed in the UTC day by the
      ! step's start (midnight when the window has no clock), whatever dt_slow is.
      !---~---
      allocate(closed_sec(nsub), day_seg(nsub))
      open_sec = poly%day_open_seconds
      if (present(step_start)) then
         call plan_day_closes(seconds_into_day(step_start), open_sec, nsub, cfg%dt_fast, closed_sec)
      else
         call plan_day_closes(0.0_wp, open_sec, nsub, cfg%dt_fast, closed_sec)
      end if
      nclose = 0_ik
      do isub = 1_ik, nsub
         day_seg(isub) = nclose
         if (closed_sec(isub) > 0.0_wp) nclose = nclose + 1_ik
      end do
      allocate(tsum(max(poly%site%n, 1_ik), 0_ik:nclose), tn(max(poly%site%n, 1_ik), 0_ik:nclose))
      tsum = 0.0_wp
      tn   = 0_ik
      !--- FAST-tier staging, filled when the F tier or a snapshot of a fast-loop value reads it.
      do_fast = present(out_bufs)
      if (do_fast) do_fast = out_bufs%fast_on
      sub_lap = timer_tick(times)
      call size_staging(poly, nsub, cfg%dt_fast, do_fast, step_start, out_bufs)
      call timer_since(times, PH_STAGING, sub_lap)

      !--- The window's forcing.
      allocate(met_sample(nsub), t_sample(nsub), met_site(nsub, poly%site%n))
      if (do_forcing) then
         call sample_window(met_src, met_cur, poly, cfg, step_start, met_sample, t_sample)
         call site_forcing(poly, cfg, met_cur, met_sample, t_sample, met_site)
      else
         met_sample = met_ref
         met_site   = met_ref
      end if
      !---~---
      !   A start's canopy air is the air of the window's first sample (docs/science/
      ! canopy_air_space_biophysics.md, the start).
      !---~---
      if (poly%deferred%seed_canopy_air) then
         call seed_start_canopy_air(poly, met_site(1, :))
         poly%deferred%seed_canopy_air = .false.
      end if

      !--- The per-(sub-step, patch) reduction staging; every cell is assigned, so none is zeroed.
      allocate(red_site(N_RED, nsub, max(npatch,1_ik)))
      allocate(red_budget_energy(max(npatch,1_ik)), red_budget_water(max(npatch,1_ik)))
      allocate(red_budget_face(max(npatch,1_ik)))
      allocate(red_worst_energy(max(npatch,1_ik)), red_worst_water(max(npatch,1_ik)),               &
               red_nfail(max(npatch,1_ik)), patch_work(N_WORK, max(npatch,1_ik)))
      allocate(red_nfail_outflow(max(npatch,1_ik)), red_register(max(npatch,1_ik)))

      !---~---
      !   The step data: a slot per thread, indexed by thread number and aliased with `associate`
      ! in the loop, which its thread sizes to the largest patch. An array, not OpenMP private
      ! copies or BLOCK locals, which ifx builds through shared compiler-made storage
      ! (docs/building.md, "Compilers").
      !---~---
      ncoh_max = 0_ik
      do ip = 1_ik, npatch
         ncoh_max = max(ncoh_max, poly%patch%cohort_count(ip))
      end do
      if (allocated(threads%slot)) then
         if (size(threads%slot) < n_thread) deallocate(threads%slot)
      end if
      if (.not. allocated(threads%slot)) allocate(threads%slot(n_thread))

      !---~---
      !   A tower's sensor stands a fixed height above the site's mean zero plane, so each patch's
      ! forcing needs the site's mean displacement (docs/science/forcing.md §8, "The reference
      ! heights"). Each patch's is the window's geometry, gathered in parallel, and the mean is
      ! folded in patch order after the loop. A reanalysis's heights are above each patch's own zero
      ! plane and need none.
      !---~---
      allocate(site_displace(max(poly%site%n, 1_ik)))
      site_displace = 0.0_wp
      if (do_forcing .and. cfg%forcing%height_above == HEIGHT_ABOVE_GROUND) then
         allocate(patch_displace(npatch))
         !$omp parallel do default(shared) schedule(static) num_threads(n_thread) private(iv, ith)
         do iv = 1_ik, npatch
            ith = 1_ik
            !$ ith = int(omp_get_thread_num(), ik) + 1_ik
            call ensure_step_data(threads%slot(ith), ncoh_max, poly%cohort%diag%active, times%on)
            call gather_patch(poly, cfg, iv, threads%slot(ith)%static, threads%slot(ith)%dynamic)
            patch_displace(iv) = threads%slot(ith)%static%displace
         end do
         call site_mean_displacement(poly, patch_displace, site_displace)
      end if

      !---~---
      !   The costliest patches first, by each one's wall time in the last window, so the last
      ! patches the threads pick up are short ones. The order decides only which thread runs a
      ! patch and when, so every result is the same. Before any measurement (a start or a
      ! restart) the order is the patches' own.
      !---~---
      allocate(visit(npatch), neg_cost(npatch))
      visit = [(iv, iv = 1_ik, npatch)]
      if (npatch > 1_ik) then
         if (maxval(poly%patch%fast_cost(1:npatch)) > 0.0_wp) then
            neg_cost = -poly%patch%fast_cost(1:npatch)
            call ascending_order(neg_cost, npatch, visit)
         end if
      end if
      call timer_since(times, PH_FAST_SETUP, lap)

      !---~---
      !   The parallel patch loop (docs/science/numerical_scheme.md §6a): patches are
      ! independent within a dt_fast. schedule(monotonic: dynamic, 1): one patch at a time,
      ! because the adaptive march makes their costs very unequal, and in the order given, so
      ! the costliest start first. Without OpenMP the directives are comments and there is one
      ! step data.
      !---~---
      !$omp parallel do default(shared) schedule(monotonic: dynamic, 1) num_threads(n_thread)       &
      !$omp    private(iv, ip, ith, isub, is_p, area, k, tick0, tick1, tick_rate, t_buried, sub_lap)
      do iv = 1_ik, npatch
         ip = visit(iv)
         call use_abrupt_underflow()   ! the mode belongs to the thread (ed_float_mode)
         call system_clock(tick0, tick_rate)
         !--- This thread's step data; without OpenMP the `!$` line is a comment: slot 1.
         ith = 1_ik
         !$ ith = int(omp_get_thread_num(), ik) + 1_ik
         call ensure_step_data(threads%slot(ith), ncoh_max, poly%cohort%diag%active, times%on)
         associate (sd => threads%slot(ith))
         is_p = poly%patch%owner_site(ip)
         area = patch_polygon_area(poly, ip)
         sub_lap = timer_tick(sd%work%times)
         call gather_patch(poly, cfg, ip, sd%static, sd%dynamic)
         sd%out%report = step_report_t()
         !---~---
         !   The stages' Newton reuses its source slopes over this patch's day and starts it with
         ! none, so no patch reads another's and the answer does not depend on which thread ran
         ! which patch before (docs/science/numerical_scheme.md §3, "The stage Newton").
         !---~---
         sd%work%stages%slopes = surface_source_slopes_t()
         patch_work(:, ip) = 0_ik
         call timer_since(sd%work%times, PH_GATHER, sub_lap)
         do isub = 1_ik, nsub
            !--- The patch's forcing, the site's air temperature (thermal acclimation) and the precipitation split.
            call patch_forcing(cfg, sd%static, met_site(isub, is_p), do_forcing, site_displace(is_p), sd%forcing)
            red_site(RED_TAIR_DAY, isub, ip) = met_site(isub, is_p)%air_temp
            red_site(RED_RAINF,      isub, ip) = area * sd%forcing%rainfall
            red_site(RED_SNOWFALL,   isub, ip) = area * sd%forcing%snowfall
            call timer_since(sd%work%times, PH_PATCH_FORCING, sub_lap)

            call fast_step(cfg%dt_fast, cfg, poly%site%surface(is_p), sd%static, sd%forcing, sd%dynamic,  &
                           sd%out, sd%work)
            call timer_since(sd%work%times, PH_FAST_STEP, sub_lap)

            !--- The step's work, area-weighted.
            do k = 1_ik, N_WORK
               red_site(RED_WORK + k, isub, ip) = area * real(sd%out%report%work(k), wp)
            end do
            patch_work(:, ip) = patch_work(:, ip) + sd%out%report%work
            call record_substep(poly, ip, isub, cfg%dt_fast, sd%static, sd%dynamic, sd%forcing, sd%out,  &
                                do_fast, out_bufs)
            t_buried = surface_layer_top_temp(sd%dynamic%ground_surface, sd%dynamic%soil%temp(1),                &
                                              sd%out%report%exports%porous_layer_cover)
            call accumulate_fast_to_slow(poly, cfg, ip, sd%forcing, sd%out, sd%dynamic%cas%can_temp,           &
                                         sd%static%exposed(1:sd%static%n), t_buried)
            !--- A sub-step that ends at midnight completes the calendar day.
            if (closed_sec(isub) > 0.0_wp) call close_cohort_day(poly, ip, closed_sec(isub))
            call timer_since(sd%work%times, PH_RECORD, sub_lap)
         end do
         call scatter_patch(sd%dynamic, poly, ip)
         !--- The window has delivered the patch's owed rates; the next slow step fills them again.
         call clear_owed_rates(poly%patch, ip)

         associate (ledgers => sd%out%report%ledgers)
            red_worst_energy(ip)  = ledgers%whole_energy%worst
            red_worst_water(ip)   = ledgers%whole_water%worst
            red_budget_energy(ip) = ledgers%whole_energy
            red_budget_water(ip)  = ledgers%whole_water
            red_budget_face(ip)   = ledgers%soil_face_mass
            red_nfail(ip)         = ledgers%whole_energy%n_fail + ledgers%whole_water%n_fail                &
                                    + ledgers%outflow_split%n_fail
            red_nfail_outflow(ip) = ledgers%outflow_split%n_fail
         end associate
         red_register(ip) = sd%out%report%register
         call timer_since(sd%work%times, PH_SCATTER, sub_lap)
         end associate
         call system_clock(tick1)
         poly%patch%fast_cost(ip) = real(tick1 - tick0, wp) / real(max(tick_rate, 1_lk), wp)
      end do
      !$omp end parallel do
      call timer_since(times, PH_PATCH_LOOP, lap)

      !---~---
      !   Fold the staged cells into the polygon in patch order, patch outer and sub-step inner,
      ! as a serial loop sums them, so the totals do not move with the thread count
      ! (docs/science/numerical_scheme.md §6a). A site's patches share its air temperature,
      ! so the mean over (patch, sub-step) samples is the daily mean.
      !---~---
      poly%work_integ_steps    = 0.0_wp
      poly%work_integ_rej      = 0.0_wp
      poly%work_water_nsub     = 0.0_wp
      poly%work_water_newton   = 0.0_wp
      poly%work_water_nfail    = 0.0_wp
      poly%work_water_reject   = 0.0_wp
      poly%work_rk45_rescue    = 0.0_wp
      poly%work_clamp_stage    = 0.0_wp
      poly%work_stage_unconverged    = 0.0_wp
      poly%work_stage_singular       = 0.0_wp
      poly%work_march_floor_error    = 0.0_wp
      poly%work_march_nonfinite      = 0.0_wp
      poly%work_march_trial_cap      = 0.0_wp
      poly%work_soil_heat_unconverged= 0.0_wp
      poly%work_stack_fallback       = 0.0_wp
      poly%work_stack_sweep_cap      = 0.0_wp
      poly%work_water_forced_newton  = 0.0_wp
      poly%work_water_forced_held    = 0.0_wp
      poly%work_water_held_out       = 0.0_wp
      poly%work_aero_ustar_floor = 0.0_wp
      poly%work_aero_zeta_held = 0.0_wp
      poly%work_aero_wind_floor = 0.0_wp
      poly%work_aero_stab_cap = 0.0_wp
      poly%work_aero_coh_wind_floor = 0.0_wp
      poly%work_aero_gbh_floor = 0.0_wp
      poly%work_leaf_at_g0 = 0.0_wp
      poly%work_leaf_vpd_floor = 0.0_wp
      poly%work_water_neg_read = 0.0_wp
      poly%work_leaf_unconverged = 0.0_wp
      poly%work_tissue_overfull = 0.0_wp
      poly%work_aero_ref_height_floor = 0.0_wp
      do ip = 1_ik, npatch
         do isub = 1_ik, nsub
            associate (is_s => poly%patch%owner_site(ip))
               tsum(is_s, day_seg(isub)) = tsum(is_s, day_seg(isub)) + red_site(RED_TAIR_DAY, isub, ip)
               tn(is_s, day_seg(isub))   = tn(is_s, day_seg(isub)) + 1_ik
            end associate
            associate (w => red_site(RED_WORK + 1_ik:RED_WORK + N_WORK, isub, ip))
               poly%work_integ_steps  = poly%work_integ_steps  + w(WORK_INTEG_STEPS)
               poly%work_integ_rej    = poly%work_integ_rej    + w(WORK_INTEG_REJECT)
               poly%work_water_nsub   = poly%work_water_nsub   + w(WORK_WATER_NSUB)
               poly%work_water_newton = poly%work_water_newton + w(WORK_WATER_NEWTON)
               poly%work_water_reject = poly%work_water_reject + w(WORK_WATER_REJECT)
               poly%work_water_nfail  = poly%work_water_nfail  + w(WORK_WATER_NFAIL)
               poly%work_rk45_rescue  = poly%work_rk45_rescue  + w(WORK_RK45_RESCUE)
               poly%work_clamp_stage  = poly%work_clamp_stage  + w(WORK_CLAMP_STAGE)
               poly%work_stage_unconverged    = poly%work_stage_unconverged + w(WORK_STAGE_UNCONVERGED)
               poly%work_stage_singular       = poly%work_stage_singular + w(WORK_STAGE_SINGULAR)
               poly%work_march_floor_error    = poly%work_march_floor_error + w(WORK_MARCH_FLOOR_ERROR)
               poly%work_march_nonfinite      = poly%work_march_nonfinite + w(WORK_MARCH_NONFINITE)
               poly%work_march_trial_cap      = poly%work_march_trial_cap + w(WORK_MARCH_TRIAL_CAP)
               poly%work_soil_heat_unconverged= poly%work_soil_heat_unconverged + w(WORK_SOIL_HEAT_UNCONVERGED)
               poly%work_stack_fallback       = poly%work_stack_fallback + w(WORK_STACK_FALLBACK)
               poly%work_stack_sweep_cap      = poly%work_stack_sweep_cap + w(WORK_STACK_SWEEP_CAP)
               poly%work_water_forced_newton  = poly%work_water_forced_newton + w(WORK_WATER_FORCED_NEWTON)
               poly%work_water_forced_held    = poly%work_water_forced_held + w(WORK_WATER_FORCED_HELD)
               poly%work_water_held_out       = poly%work_water_held_out + w(WORK_WATER_HELD_OUT)
               poly%work_aero_ustar_floor = poly%work_aero_ustar_floor + w(WORK_AERO_USTAR_FLOOR)
               poly%work_aero_zeta_held = poly%work_aero_zeta_held + w(WORK_AERO_ZETA_HELD)
               poly%work_aero_wind_floor = poly%work_aero_wind_floor + w(WORK_AERO_WIND_FLOOR)
               poly%work_aero_stab_cap = poly%work_aero_stab_cap + w(WORK_AERO_GROUND_STAB_CAP)
               poly%work_aero_coh_wind_floor = poly%work_aero_coh_wind_floor + w(WORK_AERO_COHORT_WIND_FLOOR)
               poly%work_aero_gbh_floor = poly%work_aero_gbh_floor + w(WORK_AERO_GBH_FLOOR)
               poly%work_leaf_at_g0 = poly%work_leaf_at_g0 + w(WORK_LEAF_AT_G0)
               poly%work_leaf_vpd_floor = poly%work_leaf_vpd_floor + w(WORK_LEAF_VPD_FLOOR)
               poly%work_water_neg_read = poly%work_water_neg_read + w(WORK_WATER_NEG_READ)
               poly%work_leaf_unconverged = poly%work_leaf_unconverged + w(WORK_LEAF_UNCONVERGED)
               poly%work_tissue_overfull = poly%work_tissue_overfull + w(WORK_TISSUE_OVERFULL)
               poly%work_aero_ref_height_floor = poly%work_aero_ref_height_floor + w(WORK_AERO_REF_HEIGHT_FLOOR)
            end associate
         end do
      end do
      call fold_site_air_days(poly, tsum, tn, nclose)
      poly%days_closed      = poly%days_closed + nclose
      poly%day_open_seconds = open_sec
      !--- The precipitation split each sub-step's patches received, for the forcing echo.
      allocate(rain_sub(nsub), snow_sub(nsub))
      do isub = 1_ik, nsub
         rain_sub(isub) = 0.0_wp
         snow_sub(isub) = 0.0_wp
         do ip = 1_ik, npatch
            rain_sub(isub) = rain_sub(isub) + red_site(RED_RAINF,    isub, ip)
            snow_sub(isub) = snow_sub(isub) + red_site(RED_SNOWFALL, isub, ip)
         end do
      end do
      call fold_window(poly, cfg%dt_fast, met_sample, met_site, rain_sub, snow_sub, do_fast, out_bufs)

      if (present(worst_energy)) then
         worst_energy = 0.0_wp
         do ip = 1_ik, npatch
            worst_energy = max(worst_energy, red_worst_energy(ip))
         end do
      end if
      if (present(worst_water)) then
         worst_water = 0.0_wp
         do ip = 1_ik, npatch
            worst_water = max(worst_water, red_worst_water(ip))
         end do
      end if
      if (present(n_budget_fail)) n_budget_fail = sum(red_nfail(1:npatch))
      if (present(run_work)) then
         do ip = 1_ik, npatch
            run_work = run_work + patch_work(:, ip)
         end do
      end if
      if (present(run_energy_budget) .or. present(run_water_budget) .or. present(run_face_budget)) then
         site_energy_budget = budget_t()
         site_water_budget = budget_t()
         site_face_budget = budget_t()
         do ip = 1_ik, npatch
            call budget_merge(site_energy_budget, red_budget_energy(ip), patch_polygon_area(poly, ip))
            call budget_merge(site_water_budget,  red_budget_water(ip),  patch_polygon_area(poly, ip))
            call budget_merge(site_face_budget,   red_budget_face(ip),   patch_polygon_area(poly, ip))
         end do
         if (present(run_energy_budget)) call budget_merge(run_energy_budget, site_energy_budget, 1.0_wp)
         if (present(run_water_budget))  call budget_merge(run_water_budget,  site_water_budget,  1.0_wp)
         if (present(run_face_budget))   call budget_merge(run_face_budget,   site_face_budget,   1.0_wp)
      end if
      if (present(run_outflow_fail)) run_outflow_fail = run_outflow_fail + sum(red_nfail_outflow(1:npatch))
      !--- The numerics report: the corrections in patch order, the counts and times over the threads.
      if (present(run_register) .and. times%on) then
         do ip = 1_ik, npatch
            call register_merge(run_register, red_register(ip), patch_polygon_area(poly, ip))
         end do
      end if
      do ith = 1_ik, n_thread
         if (.not. allocated(threads%slot(ith)%work)) cycle   ! a thread that ran no patch
         associate (work => threads%slot(ith)%work)
            if (allocated(work%counts)) then
               if (present(run_counts)) call solve_counts_merge(run_counts, work%counts)
               work%counts = solve_counts_t()
            end if
            if (present(run_times)) call timer_merge(run_times, work%times)
            work%times = phase_times_t()   ! the thread's records start the next window empty
         end associate
      end do
      call timer_since(times, PH_FOLD, lap)
      if (present(run_times)) call timer_merge(run_times, times)
   end subroutine fast_dynamics

   !---~---
   !   Size one thread's step data for patches of up to n cohorts, keeping what already holds
   ! them; capture turns the per-cohort diagnostic capture on, timed the phase timers.
   !---~---
   subroutine ensure_step_data(sd, n, capture, timed)
      type(fast_step_data_t), intent(inout) :: sd
      integer(ik),            intent(in)    :: n
      logical,                intent(in)    :: capture, timed
      call ensure_static_capacity(sd%static, n)
      call ensure_dynamic_capacity(sd%dynamic, n)
      call ensure_forcing_capacity(sd%forcing, n)
      call ensure_output_capacity(sd%out, n, capture)
      if (.not. allocated(sd%work)) allocate(sd%work)
      sd%work%times%on = timed
   end subroutine ensure_step_data

end module ed_fast_dynamics
