! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_timer -- where a run's time goes: the wall-clock seconds spent in each timed section of the
! code, at three levels: the run (start-up, forcing, the parallel region, the files), the
! polygon's slow step (the fast loop's set-up, patch loop and fold, the slow step, the checks)
! and the patch (gather, forcing, the fast step by part, record, scatter)
! (docs/science/numerical_scheme.md §6b). Each owner keeps one record: the run, each polygon,
! each thread's workspace; the patch-level records are summed after the patch loop, so each
! thread times only its own. With [run].numerics_report off a record is never switched on and
! every call returns at once, reading no clock.
!---~---
module ed_timer
   use ed_kinds,     only : wp, ik, lk
   use ed_constants, only : tiny_num
   implicit none
   private

   public :: timer_t, clock_now, add_time_since, timer_merge, timer_seconds, timer_report
   public :: N_TIMER, TIMER_NAME
   public :: TM_CONFIG, TM_PLACES, TM_OPEN_FORCING, TM_START_POLYGONS, TM_OPEN_FILES, TM_FORCING_WAIT,     &
             TM_READ_AHEAD, TM_COMPUTE, TM_OUTPUT_WRITE, TM_STATE_WRITE
   public :: TM_POLY_STEP, TM_BOUNDARY, TM_SETTLE, TM_FAST_SETUP, TM_STAGING, TM_PATCH_LOOP, TM_FOLD,     &
             TM_SLOW, TM_LEDGER, TM_OUTPUT_TICK, TM_STATE_CHECK
   public :: TM_GATHER, TM_PATCH_FORCING, TM_FAST_STEP, TM_STEP_FROZEN, TM_STEP_WATER, TM_STEP_MARCH,     &
             TM_STEP_COMMIT, TM_RECORD, TM_SCATTER
   public :: TM_RUN_FIRST, TM_RUN_LAST, TM_POLY_FIRST, TM_POLY_LAST, TM_PATCH_FIRST, TM_PATCH_LAST

   !--- The run: its start-up pieces, then each month's forcing, compute phase and files.
   integer(ik), parameter :: TM_CONFIG         = 1_ik    ! the configuration read and checked
   integer(ik), parameter :: TM_PLACES         = 2_ik    ! the polygons chosen, a restart's rows found
   integer(ik), parameter :: TM_OPEN_FORCING   = 3_ik    ! the forcing opened
   integer(ik), parameter :: TM_START_POLYGONS = 4_ik    ! each polygon started (init_polygon) and prepared
   integer(ik), parameter :: TM_OPEN_FILES     = 5_ik    ! the output files opened
   integer(ik), parameter :: TM_FORCING_WAIT   = 6_ik    ! the polygons waiting for their month (met_prefetch)
   integer(ik), parameter :: TM_READ_AHEAD     = 7_ik    ! one thread reading the next month (inside the compute phase)
   integer(ik), parameter :: TM_COMPUTE        = 8_ik    ! the parallel region over the polygons
   integer(ik), parameter :: TM_OUTPUT_WRITE   = 9_ik    ! the output's I/O phase
   integer(ik), parameter :: TM_STATE_WRITE    = 10_ik   ! the state files
   !--- A polygon's slow step, on the thread that runs it.
   integer(ik), parameter :: TM_POLY_STEP      = 11_ik   ! the whole step (polygon_step)
   integer(ik), parameter :: TM_BOUNDARY       = 12_ik   ! the restructuring a boundary owes
   integer(ik), parameter :: TM_SETTLE         = 13_ik   ! the tissue water settled before the fast loop
   integer(ik), parameter :: TM_FAST_SETUP     = 14_ik   ! the fast loop's forcing window, staging and step data
   integer(ik), parameter :: TM_STAGING        = 15_ik   ! the output staging sized (inside the above)
   integer(ik), parameter :: TM_PATCH_LOOP     = 16_ik   ! the patch loop (wall time)
   integer(ik), parameter :: TM_FOLD           = 17_ik   ! the fold of the staged sums in patch order
   integer(ik), parameter :: TM_SLOW           = 18_ik   ! thermal acclimation and the slow dynamics
   integer(ik), parameter :: TM_LEDGER         = 19_ik   ! the slow ledger's passes over the stores (inside others)
   integer(ik), parameter :: TM_OUTPUT_TICK    = 20_ik   ! the output's replay of the step
   integer(ik), parameter :: TM_STATE_CHECK    = 21_ik   ! the polygon state check
   !--- A patch's window, on its thread: thread-seconds, summed over the threads.
   integer(ik), parameter :: TM_GATHER         = 22_ik   ! the patch's state gathered
   integer(ik), parameter :: TM_PATCH_FORCING  = 23_ik   ! each sub-step's forcing
   integer(ik), parameter :: TM_FAST_STEP      = 24_ik   ! the fast step, whole
   integer(ik), parameter :: TM_STEP_FROZEN    = 25_ik   ! its frozen record (with the moss uptake and psi_leaf)
   integer(ik), parameter :: TM_STEP_WATER     = 26_ik   ! its water network and the flows recorded
   integer(ik), parameter :: TM_STEP_MARCH     = 27_ik   ! its march (RK45 and the rescue included)
   integer(ik), parameter :: TM_STEP_COMMIT    = 28_ik   ! its update and ledgers
   integer(ik), parameter :: TM_RECORD         = 29_ik   ! each sub-step recorded for the output and the slow step
   integer(ik), parameter :: TM_SCATTER        = 30_ik   ! the patch's state scattered and its ledgers staged
   integer(ik), parameter :: N_TIMER           = 30_ik

   integer(ik), parameter :: TM_RUN_FIRST = TM_CONFIG, TM_RUN_LAST = TM_STATE_WRITE
   integer(ik), parameter :: TM_POLY_FIRST = TM_POLY_STEP, TM_POLY_LAST = TM_STATE_CHECK
   integer(ik), parameter :: TM_PATCH_FIRST = TM_GATHER, TM_PATCH_LAST = TM_SCATTER

   character(len=36), parameter :: TIMER_NAME(N_TIMER) = [character(len=36) ::                            &
      'start-up: configuration', 'start-up: polygons chosen', 'start-up: forcing opened',                    &
      'start-up: polygons started', 'start-up: files opened', 'forcing: waiting for the month',             &
      'forcing: reading ahead', 'compute phase (parallel region)', 'output write', 'state write',            &
      'polygon step, whole', 'boundary restructuring', 'tissue water settled', 'fast loop: set-up',          &
      '  output staging sized', 'fast loop: patch loop', 'fast loop: fold', 'slow step',                   &
      'slow ledger passes (inside others)',                                                                  &
      'output replay', 'state check',                                                                        &
      'gather', 'patch forcing', 'fast step, whole', '  frozen record', '  water network', '  march',         &
      '  update and ledgers', 'record', 'scatter']

   !---~---
   !   One owner's timers: clock ticks and calls per section. on is set once by the owner from
   ! [run].numerics_report; a record left off reads no clock.
   !---~---
   type :: timer_t
      logical     :: on = .false.
      integer(lk) :: ticks(N_TIMER) = 0_lk   ! [clock ticks]
      integer(lk) :: calls(N_TIMER) = 0_lk   ! [-] times the section was timed
   end type timer_t

contains

   !--- The clock now [ticks], 0 when the record is off.
   integer(lk) function clock_now(t) result(tick)
      type(timer_t), intent(in) :: t
      tick = 0_lk
      if (t%on) call system_clock(tick)
   end function clock_now

   !---~---
   !   Add the time since tick to a section and move tick to now, so successive calls time
   ! successive sections; a caller nests sections with ticks of its own.
   !---~---
   subroutine add_time_since(t, section, tick)
      type(timer_t), intent(inout) :: t
      integer(ik),   intent(in)    :: section
      integer(lk),   intent(inout) :: tick   ! [clock ticks] the section's start in, now out
      integer(lk) :: now
      if (.not. t%on) return
      call system_clock(now)
      t%ticks(section) = t%ticks(section) + (now - tick)
      t%calls(section) = t%calls(section) + 1_lk
      tick = now
   end subroutine add_time_since

   !--- Add b's times into a's (a thread's into its polygon's, a polygon's into the run's).
   pure subroutine timer_merge(a, b)
      type(timer_t), intent(inout) :: a
      type(timer_t), intent(in)    :: b
      a%ticks = a%ticks + b%ticks
      a%calls = a%calls + b%calls
   end subroutine timer_merge

   !--- [s] A section's time.
   real(wp) function timer_seconds(t, section) result(s)
      type(timer_t), intent(in) :: t
      integer(ik),   intent(in) :: section
      integer(lk) :: rate
      call system_clock(count_rate=rate)
      s = real(t%ticks(section), wp) / real(max(rate, 1_lk), wp)
   end function timer_seconds

   !---~---
   !   One line per section from first to last that was timed: its seconds, its calls and its
   ! share of ref [s] (the level's whole), under a title.
   !---~---
   subroutine timer_report(t, title, first, last, ref)
      type(timer_t),    intent(in) :: t
      character(len=*), intent(in) :: title
      integer(ik),      intent(in) :: first, last
      real(wp),         intent(in) :: ref   ! [s]
      integer(ik) :: p
      real(wp)    :: s
      write(*,'(2a)') ' ', trim(title)
      do p = first, last
         if (t%calls(p) == 0_lk) cycle
         s = timer_seconds(t, p)
         write(*,'(3x,a36,f12.3,a,i12,a,f7.2,a)') TIMER_NAME(p), s, ' s', t%calls(p), ' calls',                &
               100.0_wp * s / max(ref, tiny_num), ' %'
      end do
   end subroutine timer_report

end module ed_timer
