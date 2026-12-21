! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_fast_dynamics -- the polygon's fast loop over one slow step, the window
! (docs/science/order_of_processes.md §3). fast_dynamics samples the forcing, then hands each
! patch to a task (patch_window) that gathers its state (ed_fast_state), runs n_fast_per_slow
! sub-steps of fast_step on its forcing (ed_fast_forcing), records each sub-step for the output
! (ed_fast_diag) and for the slow step, and writes the state back. The polygon's sums are
! folded in patch order after the tasks.
!---~---
module ed_fast_dynamics
   use ed_kinds,                only : wp, ik, lk
   use ed_float_mode,           only : use_abrupt_underflow
   use ed_numerics,             only : ascending_order
   use ed_config,               only : ed_config_t
   use ed_budget_check,         only : budget_t, budget_merge
   use ed_timer,                only : timer_t, clock_now, add_time_since, timer_merge, TM_FAST_SETUP,           &
                                       TM_STAGING, TM_PATCH_LOOP, TM_FOLD, TM_GATHER, TM_PATCH_FORCING,         &
                                       TM_FAST_STEP, TM_RECORD, TM_SCATTER
   use ed_numerics_diagnostics, only : solver_counts_t, solver_counts_merge, adjustments_t, adjustments_merge
   use ed_calendar,             only : ed_time_t, seconds_into_day
   use ed_output_types,         only : output_buffers_t
   use ed_met_types,            only : met_source_t, met_cursor_t, met_forcing_t
   use ed_met,                  only : met_co2, forcing_heights_t, forcing_heights
   use ed_forcing_params,       only : CO2_SOURCE_FILE, HEIGHT_ABOVE_GROUND
   use ed_polygon_state_vars,   only : polygon_t, patch_polygon_area
   use ed_patch_state_vars,     only : surface_layer_top_temp, clear_owed_rates
   use ed_fast_integ_types,         only : fast_static_state_t, fast_dynamic_state_t, fast_forcing_t, &
                                           fast_output_t, fast_workspace_t, step_report_t, &
                                           ensure_static_capacity, ensure_dynamic_capacity, &
                                           ensure_forcing_capacity, ensure_output_capacity, N_WORK, split_fails
   use ed_fast_integ_march,         only : surface_source_slopes_t
   use ed_fast_integ_stepper,          only : fast_step
   use ed_fast_integ_frozen,           only : build_day_structure
   use ed_fast_state,           only : gather_patch, gather_patch_canopy, scatter_patch, accumulate_fast_to_slow, &
                                       seed_start_canopy_air, plan_day_closes, close_cohort_day
   use ed_fast_forcing,         only : sample_window, site_forcing, patch_forcing, site_mean_displacement
   use ed_fast_diag,            only : size_staging, record_substep, fold_window
   !$ use omp_lib,               only : omp_get_thread_num, omp_get_num_threads, omp_in_parallel
   implicit none
   private

   public :: fast_dynamics, fast_threads_t, fast_threads_open, fast_threads_busy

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
      type(forcing_heights_t)    :: heights   ! what the forcing's heights make of the patch, for its day
      !---~---
      !   Allocated by ensure_step_data: as a plain component, the record's default
      ! initialization grows large enough that gfortran 11 warns, falsely, that the array's
      ! allocation reads uninitialized descriptors.
      !---~---
      type(fast_workspace_t), allocatable :: work
      real(wp) :: task_seconds = 0.0_wp   ! [s] the wall time of the patch windows this thread ran (fast_threads_busy)
   end type fast_step_data_t

   !---~---
   !   What one patch's window leaves for its polygon, which folds it in patch order after the
   ! tasks: its whole-column energy and water ledgers and its face closure, the budget checks
   ! that breached (the split checks' among them, and apart), its work over the window's steps,
   ! and the numerics report's records: its post-hoc adjustments, solver counts and section times.
   !---~---
   type :: patch_result_t
      type(budget_t)        :: energy, water, face
      integer(ik)           :: n_fail = 0_ik, n_fail_split = 0_ik
      integer(ik)           :: work(N_WORK) = 0_ik
      type(adjustments_t)   :: adjustments
      type(solver_counts_t) :: counts
      type(timer_t)         :: times
   end type patch_result_t

   !---~---
   !   A window's staging, of the thread that runs the polygon's step, which each patch's task
   ! writes in its own cells, whichever thread runs it: the per-(sub-step, patch) reduction cells
   ! (N_RED, sub-step, patch), each patch's zero-plane displacement and each patch's results.
   ! Grown to the largest window and kept: every cell a window reads it assigns first.
   !---~---
   type :: window_stage_t
      real(wp),             allocatable :: red_site(:,:,:)
      real(wp),             allocatable :: displace(:)   ! (patch) [m]
      type(patch_result_t), allocatable :: patch(:)
   end type window_stage_t

   !---~---
   !   The run's fast-loop records, one of each per thread, kept over the run
   ! (docs/science/numerical_scheme.md §6a): slot(k), the step data of thread k, which runs
   ! patches of any polygon and sizes and writes its slot first itself (ensure_step_data), so
   ! the memory is that thread's; stage(k), the window staging of the polygon thread k steps.
   ! A patch reads nothing another patch leaves in a slot: every record the step reads it sets
   ! first. A run opens them for its threads before its parallel region (fast_threads_open), so
   ! no thread reallocates the arrays while another uses them; a test keeps its own.
   !---~---
   type :: fast_threads_t
      type(fast_step_data_t), allocatable :: slot(:)
      type(window_stage_t),   allocatable :: stage(:)
   end type fast_threads_t

   !---~---
   !   What every patch task of a window reads besides the polygon and the configuration: the
   ! sub-steps and the switches, the forcing at each site, each site's mean displacement and the
   ! calendar days the sub-steps complete.
   !---~---
   type :: window_t
      integer(ik) :: nsub = 0_ik
      integer(ik) :: ncoh_max = 0_ik                     ! the largest patch's cohorts (the step data's size)
      logical     :: do_forcing = .false.                ! live forcing drives the sub-steps
      logical     :: do_fast = .false.                   ! the FAST-tier staging is filled
      logical     :: timed = .false.                     ! the numerics report's clocks run
      type(met_forcing_t), allocatable :: met_site(:,:)  ! (sub-step, site) each site's sample
      real(wp),    allocatable :: site_displace(:)       ! (site) [m] the area-weighted mean of its patches'
      real(wp),    allocatable :: closed_sec(:)          ! (sub-step) [s] covered by the day it completes; 0: none
   end type window_t

contains


   !---~---
   !   Open the run's fast-loop records for n threads (fast_threads_t): the arrays of slots, whose
   ! contents each thread sizes when it first needs them. Kept when they hold n already.
   !---~---
   subroutine fast_threads_open(threads, n)
      type(fast_threads_t), intent(inout) :: threads
      integer(ik),          intent(in)    :: n
      if (allocated(threads%slot)) then
         if (size(threads%slot, kind=ik) >= n) return
         deallocate(threads%slot, threads%stage)
      end if
      allocate(threads%slot(max(n, 1_ik)), threads%stage(max(n, 1_ik)))
   end subroutine fast_threads_open

   !---~---
   !   [s] The wall time each thread spent in patch windows since the last call, whichever
   ! polygon's (the numerics report's busy threads), and the records emptied. A caller outside
   ! the parallel region calls it, while no thread runs a patch.
   !---~---
   subroutine fast_threads_busy(threads, busy)
      type(fast_threads_t), intent(inout) :: threads
      real(wp),             intent(out)   :: busy(:)   ! (thread)
      integer(ik) :: k
      busy = 0.0_wp
      if (.not. allocated(threads%slot)) return
      do k = 1_ik, min(size(busy, kind=ik), size(threads%slot, kind=ik))
         busy(k) = threads%slot(k)%task_seconds
         threads%slot(k)%task_seconds = 0.0_wp
      end do
   end subroutine fast_threads_busy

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
   !   Each patch's window is a task (docs/science/numerical_scheme.md §6a). Called inside a
   ! parallel region, a run's, the tasks are its team's: the calling thread runs them while it
   ! waits for them, and a thread with no polygon left takes them too. Called outside one, a
   ! region of patch_threads threads of this call's own runs them.
   !---~---
   subroutine fast_dynamics(poly, cfg, threads, met_src, met_cur, step_start, worst_energy, worst_water,  &
                            n_budget_fail, out_bufs, run_energy_budget, run_water_budget,      &
                            run_face_budget, patch_threads, run_work, run_split_fail, run_times,       &
                            run_counts, run_adjustments)
      type(polygon_t),      intent(inout) :: poly
      type(ed_config_t),  intent(in)      :: cfg
      type(fast_threads_t), intent(inout) :: threads              ! the fast loop's records, kept over the run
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
      !--- Threads for the patches when called outside a parallel region (default 1); inside one, its team's.
      integer(ik),         optional, intent(in) :: patch_threads
      !--- Run-level work counts (WORK_*), every patch's steps summed, unweighted.
      integer(ik),         optional, intent(inout) :: run_work(:)
      !---~---
      !   Run-level count of the checks of a diagnostic summed from its parts against its remainder
      ! (the enthalpy outflow and inflow, the precipitation, NEE) that breached tolerance.
      !---~---
      integer(ik),         optional, intent(inout) :: run_split_fail
      !---~---
      !   The numerics report's records (docs/science/numerical_scheme.md §5c, §6b): the polygon's
      ! times (its patches' summed over the threads that ran them), the solver counts, and the
      ! post-hoc adjustments, folded in patch order with each patch's area.
      !---~---
      type(timer_t),               optional, intent(inout) :: run_times
      type(solver_counts_t),       optional, intent(inout) :: run_counts
      type(adjustments_t),         optional, intent(inout) :: run_adjustments

      !---~---
      !   The window's samples and their times: the same for every patch, made before the tasks.
      ! Without forcing, every one is the fixed record. Each site's are the window's (win).
      !---~---
      type(met_forcing_t), allocatable :: met_sample(:)     ! (sub-step)
      type(ed_time_t),     allocatable :: t_sample(:)       ! (sub-step)
      type(met_forcing_t) :: met_ref                        ! the air every sub-step reads without forcing
      type(window_t)      :: win
      real(wp),       allocatable :: rain_sub(:), snow_sub(:)                  ! (sub-step) the patches' split
      type(budget_t) :: site_energy_budget, site_water_budget, site_face_budget
      integer(ik) :: ip, isub, npatch, nsub, n_thread, ith, iv
      integer(ik), allocatable :: visit(:)          ! the tasks' order, costliest first
      real(wp),    allocatable :: neg_cost(:)
      logical     :: in_team    ! called inside a parallel region: the tasks are its team's
      !--- The calendar-day clock of the window (plan_day_closes) and the sites' air temperature by day.
      integer(ik), allocatable :: day_seg(:)           ! (sub-step) days completed before it: the day it belongs to
      real(wp),    allocatable :: tsum(:,:)            ! (site, day segment) [K] sum of the samples
      integer(ik), allocatable :: tn(:,:)              ! (site, day segment) samples
      real(wp)    :: open_sec
      integer(ik) :: nclose
      type(timer_t) :: times          ! the polygon-level sections of this window
      integer(lk) :: lap, sub_lap     ! [clock ticks] the timers' laps (0 with the report off)

      times%on = .false.
      if (present(run_times)) times%on = run_times%on
      lap = clock_now(times)

      !---~---
      !   The threads that run the tasks: a calling team's, whose records the run opened for it,
      ! or a region of this call's own. The window's staging is the calling thread's, ith.
      !---~---
      n_thread = 1_ik
      if (present(patch_threads)) n_thread = max(1_ik, patch_threads)
      in_team = .false.
      !$ in_team = omp_in_parallel()
      !$ if (in_team) n_thread = int(omp_get_num_threads(), ik)
      if (in_team) then
         if (.not. allocated(threads%slot)) error stop 'fast_dynamics: the run opens the threads'' records first'
         if (size(threads%slot, kind=ik) < n_thread) error stop 'fast_dynamics: fewer records than threads'
      else
         call fast_threads_open(threads, n_thread)
      end if
      ith = 1_ik
      !$ ith = int(omp_get_thread_num(), ik) + 1_ik

      !---~---
      !   Live forcing drives the sub-steps when it is on and a source, cursor and step time are
      ! given; otherwise every sub-step reads met_forcing_t's defaults, the reference climate,
      ! at the run's CO2 (docs/science/forcing.md §2, §12).
      !---~---
      win%do_forcing = cfg%forcing%forcing_on .and. present(met_src) .and. present(met_cur)      &
                       .and. present(step_start)
      win%timed = times%on
      met_ref = met_forcing_t()
      met_ref%co2 = cfg%forcing%co2_const
      if (cfg%forcing%co2_source == CO2_SOURCE_FILE .and. present(met_src) .and. present(step_start))    &
         met_ref%co2 = met_co2(met_src, step_start)
      npatch   = poly%patch%n
      nsub     = cfg%n_fast_per_slow
      win%nsub = nsub

      poly%fast_seconds = real(nsub, wp) * cfg%dt_fast   ! the window the slow step reads
      !---~---
      !   The calendar days the window completes: its sub-steps are placed in the UTC day by the
      ! step's start (midnight when the window has no clock), whatever dt_slow is.
      !---~---
      allocate(win%closed_sec(nsub), day_seg(nsub))
      open_sec = poly%day_open_seconds
      if (present(step_start)) then
         call plan_day_closes(seconds_into_day(step_start), open_sec, nsub, cfg%dt_fast, win%closed_sec)
      else
         call plan_day_closes(0.0_wp, open_sec, nsub, cfg%dt_fast, win%closed_sec)
      end if
      nclose = 0_ik
      do isub = 1_ik, nsub
         day_seg(isub) = nclose
         if (win%closed_sec(isub) > 0.0_wp) nclose = nclose + 1_ik
      end do
      allocate(tsum(max(poly%site%n, 1_ik), 0_ik:nclose), tn(max(poly%site%n, 1_ik), 0_ik:nclose))
      tsum = 0.0_wp
      tn   = 0_ik
      !--- FAST-tier staging, filled when the F tier or a snapshot of a fast-loop value reads it.
      win%do_fast = present(out_bufs)
      if (win%do_fast) win%do_fast = out_bufs%fast_on
      sub_lap = clock_now(times)
      call size_staging(poly, nsub, cfg%dt_fast, win%do_fast, step_start, out_bufs)
      call add_time_since(times, TM_STAGING, sub_lap)

      !--- The window's forcing.
      allocate(met_sample(nsub), t_sample(nsub), win%met_site(nsub, poly%site%n))
      if (win%do_forcing) then
         call sample_window(met_src, met_cur, poly, cfg, step_start, met_sample, t_sample)
         call site_forcing(poly, cfg, met_cur, met_sample, t_sample, win%met_site)
      else
         met_sample   = met_ref
         win%met_site = met_ref
      end if
      !---~---
      !   A start's canopy air is the air of the window's first sample (docs/science/
      ! canopy_air_space_biophysics.md, the start).
      !---~---
      if (poly%deferred%seed_canopy_air) then
         call seed_start_canopy_air(poly, win%met_site(1, :))
         poly%deferred%seed_canopy_air = .false.
      end if

      !--- The window's staging; every cell is assigned, so none is zeroed. The step data's size.
      call ensure_stage(threads%stage(ith), nsub, npatch)
      win%ncoh_max = 0_ik
      do ip = 1_ik, npatch
         win%ncoh_max = max(win%ncoh_max, poly%patch%cohort_count(ip))
      end do

      !---~---
      !   The costliest patches first, by each one's wall time in the last window, so the last
      ! patches the threads pick up are short ones; before any measurement (a start or a
      ! restart), the patches with the most cohorts first. The order decides only which thread
      ! runs a patch and when, so every result is the same.
      !---~---
      allocate(visit(npatch), neg_cost(npatch))
      visit = [(iv, iv = 1_ik, npatch)]
      if (npatch > 1_ik) then
         if (maxval(poly%patch%fast_cost(1:npatch)) > 0.0_wp) then
            neg_cost = -poly%patch%fast_cost(1:npatch)
         else
            neg_cost = -real(poly%patch%cohort_count(1:npatch), wp)
         end if
         call ascending_order(neg_cost, npatch, visit)
      end if

      !---~---
      !   A tower's sensor stands a fixed height above the site's mean zero plane, so each patch's
      ! forcing needs the site's mean displacement (docs/science/forcing.md §8, "The reference
      ! heights"). Each patch's is the window's canopy geometry, gathered by a task of its own
      ! without the rest of the patch (gather_patch_canopy), and the mean is folded in patch order
      ! after them. A reanalysis's heights are above each patch's own zero plane and need none.
      !---~---
      allocate(win%site_displace(max(poly%site%n, 1_ik)))
      win%site_displace = 0.0_wp
      if (win%do_forcing .and. cfg%forcing%height_above == HEIGHT_ABOVE_GROUND) then
         call run_patch_tasks(poly, cfg, win, threads, ith, visit, .true., in_team, n_thread, out_bufs)
         call site_mean_displacement(poly, threads%stage(ith)%displace(1:npatch), win%site_displace)
      end if
      call add_time_since(times, TM_FAST_SETUP, lap)

      !--- The patches' windows.
      call run_patch_tasks(poly, cfg, win, threads, ith, visit, .false., in_team, n_thread, out_bufs)
      call add_time_since(times, TM_PATCH_LOOP, lap)

      !---~---
      !   Fold the staged cells into the polygon in patch order, patch outer and sub-step inner,
      ! as a serial loop sums them, so the totals do not move with the thread count
      ! (docs/science/numerical_scheme.md §6a). A site's patches share its air temperature,
      ! so the mean over (patch, sub-step) samples is the daily mean.
      !---~---
      associate (red_site => threads%stage(ith)%red_site, res => threads%stage(ith)%patch)
      poly%work = 0.0_wp
      do ip = 1_ik, npatch
         do isub = 1_ik, nsub
            associate (is_s => poly%patch%owner_site(ip))
               tsum(is_s, day_seg(isub)) = tsum(is_s, day_seg(isub)) + red_site(RED_TAIR_DAY, isub, ip)
               tn(is_s, day_seg(isub))   = tn(is_s, day_seg(isub)) + 1_ik
            end associate
            poly%work = poly%work + red_site(RED_WORK + 1_ik:RED_WORK + N_WORK, isub, ip)
         end do
      end do
      call fold_site_air_days(poly, tsum, tn, nclose)
      poly%days_closed      = poly%days_closed + nclose
      poly%day_open_seconds = open_sec
      !--- The precipitation split each sub-step's patches received, for the forcing echo.
      allocate(rain_sub(nsub), snow_sub(nsub))
      rain_sub = 0.0_wp
      snow_sub = 0.0_wp
      do ip = 1_ik, npatch
         rain_sub = rain_sub + red_site(RED_RAINF,    1:nsub, ip)
         snow_sub = snow_sub + red_site(RED_SNOWFALL, 1:nsub, ip)
      end do
      call fold_window(poly, cfg%dt_fast, met_sample, win%met_site, rain_sub, snow_sub, win%do_fast, out_bufs)

      if (present(worst_energy)) then
         worst_energy = 0.0_wp
         do ip = 1_ik, npatch
            worst_energy = max(worst_energy, res(ip)%energy%worst)
         end do
      end if
      if (present(worst_water)) then
         worst_water = 0.0_wp
         do ip = 1_ik, npatch
            worst_water = max(worst_water, res(ip)%water%worst)
         end do
      end if
      if (present(n_budget_fail)) then
         n_budget_fail = 0_ik
         do ip = 1_ik, npatch
            n_budget_fail = n_budget_fail + res(ip)%n_fail
         end do
      end if
      if (present(run_work)) then
         do ip = 1_ik, npatch
            run_work = run_work + res(ip)%work
         end do
      end if
      if (present(run_energy_budget) .or. present(run_water_budget) .or. present(run_face_budget)) then
         site_energy_budget = budget_t()
         site_water_budget = budget_t()
         site_face_budget = budget_t()
         do ip = 1_ik, npatch
            call budget_merge(site_energy_budget, res(ip)%energy, patch_polygon_area(poly, ip))
            call budget_merge(site_water_budget,  res(ip)%water,  patch_polygon_area(poly, ip))
            call budget_merge(site_face_budget,   res(ip)%face,   patch_polygon_area(poly, ip))
         end do
         if (present(run_energy_budget)) call budget_merge(run_energy_budget, site_energy_budget, 1.0_wp)
         if (present(run_water_budget))  call budget_merge(run_water_budget,  site_water_budget,  1.0_wp)
         if (present(run_face_budget))   call budget_merge(run_face_budget,   site_face_budget,   1.0_wp)
      end if
      if (present(run_split_fail)) then
         do ip = 1_ik, npatch
            run_split_fail = run_split_fail + res(ip)%n_fail_split
         end do
      end if
      !--- The numerics report: the adjustments, the counts and the patches' times, in patch order.
      if (times%on) then
         do ip = 1_ik, npatch
            if (present(run_adjustments)) call adjustments_merge(run_adjustments, res(ip)%adjustments,          &
                                                                 patch_polygon_area(poly, ip))
            if (present(run_counts)) call solver_counts_merge(run_counts, res(ip)%counts)
            if (present(run_times))  call timer_merge(run_times, res(ip)%times)
         end do
      end if
      end associate
      call add_time_since(times, TM_FOLD, lap)
      if (present(run_times)) call timer_merge(run_times, times)
   end subroutine fast_dynamics

   !---~---
   !   One task per patch, in the order `visit` gives: the canopy pass (canopy: the displacement
   ! each patch's forcing needs, patch_canopy) or the patch's window (patch_window). In a team
   ! (in_team) the tasks are the team's; else a region of n_thread threads of this call's own
   ! runs them. Every task is done when this returns. Without OpenMP the directives are
   ! comments and the patches run in turn.
   !---~---
   subroutine run_patch_tasks(poly, cfg, win, threads, ith, visit, canopy, in_team, n_thread, out_bufs)
      type(polygon_t),        intent(inout) :: poly
      type(ed_config_t),      intent(in)    :: cfg
      type(window_t),         intent(in)    :: win
      type(fast_threads_t),   intent(inout) :: threads
      integer(ik),            intent(in)    :: ith        ! the calling thread, whose stage the window fills
      integer(ik),            intent(in)    :: visit(:)
      logical,                intent(in)    :: canopy, in_team
      integer(ik),            intent(in)    :: n_thread
      type(output_buffers_t), intent(inout), optional :: out_bufs
      if (in_team .or. n_thread <= 1_ik) then
         call spawn_patch_tasks(poly, cfg, win, threads, ith, visit, canopy, out_bufs)
      else
         !$omp parallel num_threads(n_thread) default(shared)
         !$omp single
         call spawn_patch_tasks(poly, cfg, win, threads, ith, visit, canopy, out_bufs)
         !$omp end single
         !$omp end parallel
      end if
   end subroutine run_patch_tasks

   !---~---
   !   run_patch_tasks' tasks and the wait for them. A task runs on the step data of the thread
   ! that runs it. A thread waiting here runs only these tasks (OpenMP's rule for tied tasks), so
   ! no other polygon's patch interleaves with its own, and a patch's window has no point where
   ! its thread could switch to another task.
   !---~---
   subroutine spawn_patch_tasks(poly, cfg, win, threads, ith, visit, canopy, out_bufs)
      type(polygon_t),        intent(inout) :: poly
      type(ed_config_t),      intent(in)    :: cfg
      type(window_t),         intent(in)    :: win
      type(fast_threads_t),   intent(inout) :: threads
      integer(ik),            intent(in)    :: ith
      integer(ik),            intent(in)    :: visit(:)
      logical,                intent(in)    :: canopy
      type(output_buffers_t), intent(inout), optional :: out_bufs
      integer(ik) :: iv, k
      do iv = 1_ik, size(visit, kind=ik)
         !$omp task default(shared) firstprivate(iv) private(k)
         !--- This thread's step data; without OpenMP the `!$` line is a comment: slot 1.
         k = 1_ik
         !$ k = int(omp_get_thread_num(), ik) + 1_ik
         if (canopy) then
            call patch_canopy(poly, cfg, win, visit(iv), threads%slot(k), threads%stage(ith))
         else
            call patch_window(poly, cfg, win, visit(iv), threads%slot(k), threads%stage(ith), out_bufs)
         end if
         !$omp end task
      end do
      !$omp taskwait
   end subroutine spawn_patch_tasks

   !---~---
   !   Patch ip's canopy for the window (gather_patch_canopy): its zero-plane displacement, staged
   ! for the site's mean.
   !---~---
   subroutine patch_canopy(poly, cfg, win, ip, sd, stage)
      type(polygon_t),        intent(in)    :: poly
      type(ed_config_t),      intent(in)    :: cfg
      type(window_t),         intent(in)    :: win
      integer(ik),            intent(in)    :: ip
      type(fast_step_data_t), intent(inout) :: sd
      type(window_stage_t),   intent(inout) :: stage
      call use_abrupt_underflow()   ! the mode belongs to the thread (ed_float_mode)
      call ensure_step_data(sd, win%ncoh_max, poly%cohort%diag%active, win%timed)
      call gather_patch_canopy(poly, cfg, ip, sd%static)
      stage%displace(ip) = sd%static%displace
   end subroutine patch_canopy

   !---~---
   !   Patch ip's window, on one thread's step data sd: gather the patch, run its sub-steps,
   ! record each, write the patch back, and leave in its cells of the window's staging what the
   ! fold reads. It writes only the patch's own state and slots, so the tasks need no reduction,
   ! and it sets every record of sd it reads first, so no patch reads another's.
   !---~---
   subroutine patch_window(poly, cfg, win, ip, sd, stage, out_bufs)
      type(polygon_t),        intent(inout) :: poly
      type(ed_config_t),      intent(in)    :: cfg
      type(window_t),         intent(in)    :: win
      integer(ik),            intent(in)    :: ip
      type(fast_step_data_t), intent(inout) :: sd
      type(window_stage_t),   intent(inout) :: stage
      type(output_buffers_t), intent(inout), optional :: out_bufs   ! present when win%do_fast
      real(wp)    :: area
      real(wp)    :: t_buried   ! [K] the ground's surface, where a buried crown sits
      integer(ik) :: isub, is_p, k
      integer(lk) :: tick0, tick1, tick_rate, sub_lap
      call use_abrupt_underflow()   ! the mode belongs to the thread (ed_float_mode)
      call system_clock(tick0, tick_rate)
      call ensure_step_data(sd, win%ncoh_max, poly%cohort%diag%active, win%timed)
      is_p = poly%patch%owner_site(ip)
      area = patch_polygon_area(poly, ip)
      sub_lap = clock_now(sd%work%times)
      call gather_patch(poly, cfg, ip, sd%static, sd%dynamic)
      call build_day_structure(cfg, sd%static, sd%work%day)   ! what the patch's steps read that the day fixes
      if (win%do_forcing) sd%heights = forcing_heights(cfg%forcing, sd%static%z_top, sd%static%displace,     &
                                                       sd%static%rough, win%site_displace(is_p))
      sd%out%report = step_report_t()
      !---~---
      !   The stages' Newton reuses its source slopes over this patch's day and starts it with
      ! none, so no patch reads another's and the answer does not depend on which thread ran
      ! which patch before (docs/science/numerical_scheme.md §3, "The stage Newton").
      !---~---
      sd%work%stages%slopes = surface_source_slopes_t()
      associate (res => stage%patch(ip))
      res%work = 0_ik
      call add_time_since(sd%work%times, TM_GATHER, sub_lap)
      do isub = 1_ik, win%nsub
         !--- The patch's forcing, the site's air temperature (thermal acclimation) and the precipitation split.
         call patch_forcing(cfg, sd%static, win%met_site(isub, is_p), win%do_forcing, win%site_displace(is_p),   &
                            sd%forcing, sd%heights)
         stage%red_site(RED_TAIR_DAY, isub, ip) = win%met_site(isub, is_p)%air_temp
         stage%red_site(RED_RAINF,    isub, ip) = area * sd%forcing%rainfall
         stage%red_site(RED_SNOWFALL, isub, ip) = area * sd%forcing%snowfall
         call add_time_since(sd%work%times, TM_PATCH_FORCING, sub_lap)

         call fast_step(cfg%dt_fast, cfg, poly%site%surface(is_p), sd%static, sd%forcing, sd%dynamic,  &
                        sd%out, sd%work)
         call add_time_since(sd%work%times, TM_FAST_STEP, sub_lap)

         !--- The step's work, area-weighted.
         do k = 1_ik, N_WORK
            stage%red_site(RED_WORK + k, isub, ip) = area * real(sd%out%report%work(k), wp)
         end do
         res%work = res%work + sd%out%report%work
         call record_substep(poly, ip, isub, cfg%dt_fast, sd%static, sd%dynamic, sd%forcing, sd%out,  &
                             win%do_fast, out_bufs)
         t_buried = surface_layer_top_temp(sd%dynamic%ground_surface, sd%dynamic%soil%temp(1),                &
                                           sd%out%report%exports%porous_layer_cover)
         call accumulate_fast_to_slow(poly, cfg, ip, sd%forcing, sd%out, sd%dynamic%cas%can_temp,           &
                                      sd%static%exposed(1:sd%static%n), t_buried)
         !--- A sub-step that ends at midnight completes the calendar day.
         if (win%closed_sec(isub) > 0.0_wp) call close_cohort_day(poly, ip, win%closed_sec(isub))
         call add_time_since(sd%work%times, TM_RECORD, sub_lap)
      end do
      call scatter_patch(sd%dynamic, poly, ip)
      !--- The window has delivered the patch's owed rates; the next slow step fills them again.
      call clear_owed_rates(poly%patch, ip)

      associate (ledgers => sd%out%report%ledgers)
         res%energy         = ledgers%whole_energy
         res%water          = ledgers%whole_water
         res%face           = ledgers%soil_face_mass
         res%n_fail         = ledgers%whole_energy%n_fail + ledgers%whole_water%n_fail                 &
                              + split_fails(ledgers)
         res%n_fail_split   = split_fails(ledgers)
      end associate
      res%adjustments = sd%out%report%adjustments
      call add_time_since(sd%work%times, TM_SCATTER, sub_lap)
      !--- The numerics report's records of this patch, and the thread's emptied for its next.
      if (win%timed) then
         res%times = sd%work%times
         sd%work%times%ticks = 0_lk
         sd%work%times%calls = 0_lk
         res%counts = solver_counts_t()
         if (allocated(sd%work%counts)) then
            res%counts = sd%work%counts
            sd%work%counts = solver_counts_t()
         end if
      end if
      end associate
      call system_clock(tick1)
      poly%patch%fast_cost(ip) = real(tick1 - tick0, wp) / real(max(tick_rate, 1_lk), wp)
      sd%task_seconds = sd%task_seconds + poly%patch%fast_cost(ip)
   end subroutine patch_window

   !---~---
   !   Size one thread's step data for patches of up to n cohorts, keeping what already holds
   ! them; capture turns the per-cohort diagnostic capture on, timed the timers.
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

   !--- Size a window's staging for nsub sub-steps and npatch patches, keeping what already holds them.
   subroutine ensure_stage(stage, nsub, npatch)
      type(window_stage_t), intent(inout) :: stage
      integer(ik),          intent(in)    :: nsub, npatch
      if (allocated(stage%red_site)) then
         if (size(stage%red_site, 2, kind=ik) < nsub .or. size(stage%red_site, 3, kind=ik) < max(npatch, 1_ik)) &
            deallocate(stage%red_site, stage%displace, stage%patch)
      end if
      if (.not. allocated(stage%red_site))                                                                 &
         allocate(stage%red_site(N_RED, nsub, max(npatch, 1_ik)), stage%displace(max(npatch, 1_ik)),       &
                  stage%patch(max(npatch, 1_ik)))
   end subroutine ensure_stage

end module ed_fast_dynamics
