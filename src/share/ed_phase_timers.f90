! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_phase_timers -- where a run's time goes: wall-clock seconds by phase at three levels, the
! run (start-up, forcing, the parallel region, the files), the polygon's slow step (the fast
! loop's set-up, patch loop and fold, the slow step, the checks) and the patch (gather, forcing,
! the fast step by stage, record, scatter) (docs/science/numerical_scheme.md §6b). Each owner
! keeps one record: the run, each polygon, each thread's workspace; the patch-level records are
! summed after the patch loop, so each thread times only its own. With [run].numerics_report
! off a record is never switched on and every call returns at once, reading no clock.
!---~---
module ed_phase_timers
   use ed_kinds,     only : wp, ik, lk
   use ed_constants, only : tiny_num
   implicit none
   private

   public :: phase_times_t, timer_tick, timer_since, timer_merge, timer_seconds, timer_report
   public :: N_PHASE, PHASE_NAME
   public :: PH_CONFIG, PH_PLACES, PH_OPEN_FORCING, PH_START_POLYGONS, PH_OPEN_FILES, PH_FORCING_WAIT,     &
             PH_READ_AHEAD, PH_COMPUTE, PH_OUTPUT_WRITE, PH_STATE_WRITE
   public :: PH_POLY_STEP, PH_BOUNDARY, PH_SETTLE, PH_FAST_SETUP, PH_STAGING, PH_PATCH_LOOP, PH_FOLD,     &
             PH_SLOW, PH_LEDGER, PH_OUTPUT_TICK, PH_STATE_CHECK
   public :: PH_GATHER, PH_PATCH_FORCING, PH_FAST_STEP, PH_STEP_FROZEN, PH_STEP_WATER, PH_STEP_MARCH,     &
             PH_STEP_COMMIT, PH_RECORD, PH_SCATTER
   public :: PH_RUN_FIRST, PH_RUN_LAST, PH_POLY_FIRST, PH_POLY_LAST, PH_PATCH_FIRST, PH_PATCH_LAST

   !--- The run: its start-up pieces, then each month's forcing, compute phase and files.
   integer(ik), parameter :: PH_CONFIG         = 1_ik    ! the configuration read and checked
   integer(ik), parameter :: PH_PLACES         = 2_ik    ! the polygons chosen, a restart's rows found
   integer(ik), parameter :: PH_OPEN_FORCING   = 3_ik    ! the forcing opened
   integer(ik), parameter :: PH_START_POLYGONS = 4_ik    ! each polygon started (init_polygon) and prepared
   integer(ik), parameter :: PH_OPEN_FILES     = 5_ik    ! the output files opened
   integer(ik), parameter :: PH_FORCING_WAIT   = 6_ik    ! the polygons waiting for their month (met_prefetch)
   integer(ik), parameter :: PH_READ_AHEAD     = 7_ik    ! one thread reading the next month (inside the compute phase)
   integer(ik), parameter :: PH_COMPUTE        = 8_ik    ! the parallel region over the polygons
   integer(ik), parameter :: PH_OUTPUT_WRITE   = 9_ik    ! the output's I/O phase
   integer(ik), parameter :: PH_STATE_WRITE    = 10_ik   ! the state files
   !--- A polygon's slow step, on the thread that runs it.
   integer(ik), parameter :: PH_POLY_STEP      = 11_ik   ! the whole step (polygon_step)
   integer(ik), parameter :: PH_BOUNDARY       = 12_ik   ! the restructuring a boundary owes
   integer(ik), parameter :: PH_SETTLE         = 13_ik   ! the tissue water settled before the fast loop
   integer(ik), parameter :: PH_FAST_SETUP     = 14_ik   ! the fast loop's forcing window, staging and step data
   integer(ik), parameter :: PH_STAGING        = 15_ik   ! the output staging sized (inside the above)
   integer(ik), parameter :: PH_PATCH_LOOP     = 16_ik   ! the patch loop (wall time)
   integer(ik), parameter :: PH_FOLD           = 17_ik   ! the fold of the staged sums in patch order
   integer(ik), parameter :: PH_SLOW           = 18_ik   ! thermal acclimation and the slow dynamics
   integer(ik), parameter :: PH_LEDGER         = 19_ik   ! the slow ledger's passes over the stores (inside others)
   integer(ik), parameter :: PH_OUTPUT_TICK    = 20_ik   ! the output's replay of the step
   integer(ik), parameter :: PH_STATE_CHECK    = 21_ik   ! the polygon state check
   !--- A patch's window, on its thread: thread-seconds, summed over the threads.
   integer(ik), parameter :: PH_GATHER         = 22_ik   ! the patch's state gathered
   integer(ik), parameter :: PH_PATCH_FORCING  = 23_ik   ! each sub-step's forcing
   integer(ik), parameter :: PH_FAST_STEP      = 24_ik   ! the fast step, whole
   integer(ik), parameter :: PH_STEP_FROZEN    = 25_ik   ! its frozen record (with the moss uptake and psi_leaf)
   integer(ik), parameter :: PH_STEP_WATER     = 26_ik   ! its water network and the flows recorded
   integer(ik), parameter :: PH_STEP_MARCH     = 27_ik   ! its march (RK45 and the rescue included)
   integer(ik), parameter :: PH_STEP_COMMIT    = 28_ik   ! its update and ledgers
   integer(ik), parameter :: PH_RECORD         = 29_ik   ! each sub-step recorded for the output and the slow step
   integer(ik), parameter :: PH_SCATTER        = 30_ik   ! the patch's state scattered and its ledgers staged
   integer(ik), parameter :: N_PHASE           = 30_ik

   integer(ik), parameter :: PH_RUN_FIRST = PH_CONFIG, PH_RUN_LAST = PH_STATE_WRITE
   integer(ik), parameter :: PH_POLY_FIRST = PH_POLY_STEP, PH_POLY_LAST = PH_STATE_CHECK
   integer(ik), parameter :: PH_PATCH_FIRST = PH_GATHER, PH_PATCH_LAST = PH_SCATTER

   character(len=36), parameter :: PHASE_NAME(N_PHASE) = [character(len=36) ::                            &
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
   !   One owner's phase times: clock ticks and calls per phase. on is set once by the owner from
   ! [run].numerics_report; a record left off reads no clock.
   !---~---
   type :: phase_times_t
      logical     :: on = .false.
      integer(lk) :: ticks(N_PHASE) = 0_lk   ! [clock ticks]
      integer(lk) :: calls(N_PHASE) = 0_lk   ! [-] times the phase was booked
   end type phase_times_t

contains

   !--- The clock now [ticks], 0 when the record is off.
   integer(lk) function timer_tick(t) result(tick)
      type(phase_times_t), intent(in) :: t
      tick = 0_lk
      if (t%on) call system_clock(tick)
   end function timer_tick

   !---~---
   !   Book the time since tick to a phase and move tick to now, so successive calls time
   ! successive phases; a caller nests phases with ticks of its own.
   !---~---
   subroutine timer_since(t, phase, tick)
      type(phase_times_t), intent(inout) :: t
      integer(ik),         intent(in)    :: phase
      integer(lk),         intent(inout) :: tick   ! [clock ticks] the phase's start in, now out
      integer(lk) :: now
      if (.not. t%on) return
      call system_clock(now)
      t%ticks(phase) = t%ticks(phase) + (now - tick)
      t%calls(phase) = t%calls(phase) + 1_lk
      tick = now
   end subroutine timer_since

   !--- Add b's times into a's (a thread's into its polygon's, a polygon's into the run's).
   pure subroutine timer_merge(a, b)
      type(phase_times_t), intent(inout) :: a
      type(phase_times_t), intent(in)    :: b
      a%ticks = a%ticks + b%ticks
      a%calls = a%calls + b%calls
   end subroutine timer_merge

   !--- [s] A phase's booked time.
   real(wp) function timer_seconds(t, phase) result(s)
      type(phase_times_t), intent(in) :: t
      integer(ik),         intent(in) :: phase
      integer(lk) :: rate
      call system_clock(count_rate=rate)
      s = real(t%ticks(phase), wp) / real(max(rate, 1_lk), wp)
   end function timer_seconds

   !---~---
   !   One line per phase from first to last that was booked: its seconds, its calls and its
   ! share of ref [s] (the level's whole), under a title.
   !---~---
   subroutine timer_report(t, title, first, last, ref)
      type(phase_times_t), intent(in) :: t
      character(len=*),    intent(in) :: title
      integer(ik),         intent(in) :: first, last
      real(wp),            intent(in) :: ref   ! [s]
      integer(ik) :: p
      real(wp)    :: s
      write(*,'(2a)') ' ', trim(title)
      do p = first, last
         if (t%calls(p) == 0_lk) cycle
         s = timer_seconds(t, p)
         write(*,'(3x,a36,f12.3,a,i12,a,f7.2,a)') PHASE_NAME(p), s, ' s', t%calls(p), ' calls',                &
               100.0_wp * s / max(ref, tiny_num), ' %'
      end do
   end subroutine timer_report

end module ed_phase_timers
