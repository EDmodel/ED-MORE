! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_stepper -- one coupled slow step of one polygon, in the order of processes
! (docs/science/order_of_processes.md §2): the restructuring the last step's boundary
! owes, the fast loop, the thermal acclimation, the slow dynamics. A library of its own,
! so the tests drive the same step the run does.
!---~---
module ed_stepper
   use ed_kinds,                only : wp, ik, lk
   use ed_config,               only : ed_config_t
   use ed_calendar,             only : ed_time_t
   use ed_budget_check,         only : budget_t
   use ed_timer,                only : timer_t, clock_now, add_time_since, TM_BOUNDARY, TM_SETTLE, TM_SLOW
   use ed_numerics_diagnostics, only : solver_counts_t, adjustments_t
   use ed_polygon_state_vars,   only : polygon_t, drop_undelivered, open_step
   use ed_state_coupling,       only : restructure_due, restructure_in_year, clear_restructure
   use ed_slow_dynamics,        only : advance_slow_dynamics, advance_boundary_dynamics, settle_tissue_water
   use ed_slow_state,           only : acclimate_site_leaf_tables
   use ed_slow_ledger,          only : slow_ledger_t
   use ed_fast_dynamics,        only : fast_dynamics, fast_threads_t
   use ed_fast_integ_types,     only : N_WORK
   use ed_met_types,            only : met_source_t, met_cursor_t
   use ed_output_types,         only : output_buffers_t
   implicit none
   private

   public :: run_ledgers_t, advance_one_step

   !---~---
   !   A polygon's conservation ledgers over the run: the fast loop's whole-column energy and
   ! water budgets and each soil layer face's water (did the heat move with it), and the slow
   ! step's ledger of the site's stores, which also keeps the soil-carbon seam's worst
   ! values. One never activated records nothing, so a test can pass a fresh one. With them, the
   ! records of the numerics report ([run].numerics_report; docs/science/numerical_scheme.md
   ! §5c, §6b): where the polygon's time went, the solves' work and the post-hoc adjustments.
   !---~---
   type :: run_ledgers_t
      type(budget_t)      :: energy, water, face
      type(slow_ledger_t) :: slow
      integer(ik)         :: work(N_WORK) = 0_ik   ! the fast steps' work counts (WORK_*), summed over the run
      integer(ik)         :: split_fail = 0_ik     ! the checks of the fast step's splits that breached tolerance
      type(timer_t)               :: times         ! the polygon's and its patches' times
      type(solver_counts_t)       :: counts        ! every solve's work, rejected trials included
      type(adjustments_t)         :: adjustments   ! [per m2 of the polygon] the post-hoc adjustments
   end type run_ledgers_t

contains

   !---~---
   !   Advance one slow step of one polygon. The fast loop takes the forcing when forcing_on
   ! and the source, cursor and step_start are all given, and otherwise the reference
   ! climate; leaf phenology advances when step_start is given. A test passes what it
   ! needs; the run passes all. threads is the fast loop's records, which the caller keeps
   ! from step to step. Inside a parallel region the patches run on its team; outside one, on
   ! patch_threads threads.
   !---~---
   subroutine advance_one_step(poly, cfg, ledgers, threads, met_src, met_cur, step_start, out_bufs, patch_threads)
      type(polygon_t),        intent(inout) :: poly
      type(ed_config_t),    intent(in)      :: cfg
      type(run_ledgers_t),    intent(inout) :: ledgers
      type(fast_threads_t),   intent(inout) :: threads        ! the fast loop's records, kept over the run
      type(met_source_t),     intent(in),    optional :: met_src        ! the run's forcing source
      type(met_cursor_t),     intent(inout), optional :: met_cur        ! this polygon's forcing cursor
      type(ed_time_t),      intent(in),      optional :: step_start     ! the step's start date
      type(output_buffers_t), intent(inout), optional :: out_bufs       ! this polygon's FAST-tier staging
      integer(ik),            intent(in),    optional :: patch_threads  ! outside a parallel region (default 1)
      integer(lk) :: tick   ! [clock ticks] the timers' lap (0 with the report off)

      !--- Every accumulator the fast loop fills and the slow step reads starts the step empty.
      call open_step(poly)
      tick = clock_now(ledgers%times)

      !---~---
      !   The restructuring the last step's boundary owes (docs/science/order_of_processes.md
      ! §5), before this step's fast loop sees the stand, unless the master slow_on freeze
      ! holds the stand.
      !---~---
      if (restructure_due(poly%deferred)) then
         if (cfg%slow_on) call advance_boundary_dynamics(poly, cfg, .true., restructure_in_year(poly%deferred),   &
                                                         ledgers%slow)
         call clear_restructure(poly%deferred)
         call add_time_since(ledgers%times, TM_BOUNDARY, tick)
      end if

      !---~---
      !   What the slow step owes the ground and the canopy air reaches them only through a
      ! window of a run with both tiers on (docs/science/order_of_processes.md §2). Without
      ! the fast loop nothing delivers it, and with the stand frozen the slow step that made
      ! it, a state file's last, is not part of this run: it is dropped, and the slow ledger
      ! has already declared it out.
      !---~---
      if (.not. (cfg%fast_biophysics_on .and. cfg%slow_on)) call drop_undelivered(poly)

      !---~---
      !   The fast loop. The tissue water above what each cohort's biomass now holds is shed
      ! first, and the slow ledger books it (docs/science/order_of_processes.md §2); it is
      ! produced and delivered in this step, so a frozen stand's window still delivers it.
      !---~---
      if (cfg%fast_biophysics_on) then
         call settle_tissue_water(poly, cfg, ledgers%slow)
         call add_time_since(ledgers%times, TM_SETTLE, tick)
         call fast_dynamics(poly, cfg, threads, met_src=met_src, met_cur=met_cur, step_start=step_start,          &
                            out_bufs=out_bufs, run_energy_budget=ledgers%energy,                       &
                            run_water_budget=ledgers%water, run_face_budget=ledgers%face,               &
                            patch_threads=patch_threads, run_work=ledgers%work,                        &
                            run_split_fail=ledgers%split_fail, run_times=ledgers%times,                 &
                            run_counts=ledgers%counts, run_adjustments=ledgers%adjustments)
         tick = clock_now(ledgers%times)
      end if

      !---~---
      !   Thermal acclimation (docs/science/leaf_gas_exchange.md §2): each site's
      ! growth-temperature mean takes the daily mean of the calendar days this step's fast loop
      ! completed, and its leaf table follows; a step that completed none changes
      ! nothing. The next window reads the table, so the table a
      ! window uses is built from the step before it, and a state file written after the step
      ! holds the mean that table came from. Acclimation belongs to the fast tier (its input is
      ! the fast loop's air temperature, its consumer the leaf), so it runs with slow_on off.
      !---~---
      if (cfg%leaf_physiology%thermal_acclimation .and. poly%days_closed > 0_ik)                    &
         call acclimate_site_leaf_tables(poly, cfg%leaf_physiology)

      !---~---
      !   The slow dynamics, unless slow_on freezes the stand while the fast loop runs: leaf
      ! phenology, the vegetation dynamics and the soil carbon.
      !---~---
      if (cfg%slow_on) call advance_slow_dynamics(poly, cfg, ledgers%slow, step_start)
      call add_time_since(ledgers%times, TM_SLOW, tick)
   end subroutine advance_one_step

end module ed_stepper
