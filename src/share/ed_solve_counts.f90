! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_solve_counts -- how much work the fast step's solves do: every evaluation, iteration,
! retake, rejection and skip, the rejected sub-steps and the difference probes included
! (docs/science/numerical_scheme.md §6b). It is its own record, carried by the solves that count
! into it, apart from the physics records and from the step report's work counters (WORK_*),
! which count the accepted sub-steps the outputs report. Each thread keeps one in its workspace
! and the driver sums them after the patch loop, so the totals do not depend on the thread
! count. Counting adds integers only and never changes a result; the counts are printed at the
! end of a run with [run].numerics_report.
!---~---
module ed_solve_counts
   use ed_kinds, only : wp, ik, lk
   implicit none
   private

   public :: solve_counts_t, tally, solve_counts_merge, solve_counts_report, N_SOLVE, SOLVE_NAME
   !--- The steps the counts are read against.
   public :: SC_FAST_STEP, SC_COHORT_STEP
   !--- The tissue energy sweep: its cohort evaluations by regime, and the retakes of its curves.
   public :: SC_TISSUE_SWEEP, SC_TISSUE_COHORT, SC_TISSUE_LINE, SC_TISSUE_WET, SC_TISSUE_PLATEAU,      &
             SC_TISSUE_DEW, SC_TISSUE_UNHELD, SC_FILM_PASS, SC_DEW_PASS
   !--- The canopy-air Newton, the ground stack, the soil heat and its layers' freezing curves.
   public :: SC_CAS_SOLVE, SC_CAS_NEWTON, SC_CAS_EVAL, SC_CAS_UNCONVERGED
   public :: SC_STACK_SOLVE, SC_STACK_NEWTON, SC_STACK_FALLBACK, SC_STACK_SWEEP, SC_STACK_SWEEP_CAP
   public :: SC_SOIL_HEAT_SOLVE, SC_SOIL_HEAT_NEWTON, SC_SOIL_HEAT_EVAL, SC_SOIL_HEAT_UNCONVERGED
   public :: SC_PHASE_INVERSION
   !--- The surface layer, the leaves' Ci, the two-material faces.
   public :: SC_MO_SOLVE, SC_MO_SWEEP, SC_MO_CAP
   public :: SC_LEAF_SOLVE, SC_LEAF_CI_RESIDUAL, SC_LEAF_CLOSED_SKIP
   public :: SC_FACE_TWO_MATERIAL
   !--- The water network: its evaluations by reason, its rejections by cause, the store behind each backtrack.
   public :: SC_WATER_EVAL_START, SC_WATER_EVAL_CLASS, SC_WATER_EVAL_NEWTON, SC_WATER_EVAL_BACKTRACK,      &
             SC_WATER_EVAL_REREAD, SC_WATER_NODE_SOLVE, SC_WATER_BLOCK_SOLVE
   public :: SC_WATER_REJECT_NEWTON, SC_WATER_REJECT_HELD_OUT, SC_WATER_REJECT_ERROR
   public :: SC_WATER_STEP_LIMITED, SC_WATER_BACKTRACK, SC_BACKTRACK_POND, SC_BACKTRACK_POROUS,             &
             SC_BACKTRACK_SOIL, SC_BACKTRACK_WOOD, SC_BACKTRACK_LEAF
   !--- The march, and the exact skips.
   public :: SC_MARCH_TRIAL, SC_MARCH_REJECT_ERROR, SC_MARCH_REJECT_NONFINITE, SC_RADIATION_SKIP
   !--- The water network's cohorts, each balanced inside an evaluation.
   public :: SC_COHORT_SOLVE, SC_COHORT_NEWTON, SC_COHORT_EVAL, SC_COHORT_UNSOLVED

   integer(ik), parameter :: SC_FAST_STEP              = 1_ik    ! patch fast steps
   integer(ik), parameter :: SC_COHORT_STEP            = 2_ik    ! cohorts times fast steps
   integer(ik), parameter :: SC_TISSUE_SWEEP           = 3_ik    ! sweeps of every cohort's tissue balances
   integer(ik), parameter :: SC_TISSUE_COHORT          = 4_ik    ! a cohort's wood and leaf in one sweep
   integer(ik), parameter :: SC_TISSUE_LINE            = 5_ik    ! ... on the line: none of the four below
   integer(ik), parameter :: SC_TISSUE_WET             = 6_ik    ! ... with a wetted share
   integer(ik), parameter :: SC_TISSUE_PLATEAU         = 7_ik    ! ... a tissue on its surface water's freezing plateau
   integer(ik), parameter :: SC_TISSUE_DEW             = 8_ik    ! ... the leaf at or past its dew edge
   integer(ik), parameter :: SC_TISSUE_UNHELD          = 9_ik    ! ... transpiration by the leaf's own law
   integer(ik), parameter :: SC_FILM_PASS              = 10_ik   ! retakes of a held surface-water pathway
   integer(ik), parameter :: SC_DEW_PASS               = 11_ik   ! retakes of the dew curve
   integer(ik), parameter :: SC_CAS_SOLVE              = 12_ik   ! canopy-air Newton solves (one per stage)
   integer(ik), parameter :: SC_CAS_NEWTON             = 13_ik   ! their Newton steps
   integer(ik), parameter :: SC_CAS_EVAL               = 14_ik   ! their surface evaluations, probes included
   integer(ik), parameter :: SC_CAS_UNCONVERGED        = 15_ik   ! solves that stopped unconverged
   integer(ik), parameter :: SC_STACK_SOLVE            = 16_ik   ! ground-stack balances
   integer(ik), parameter :: SC_STACK_NEWTON           = 17_ik   ! their Newton iterations
   integer(ik), parameter :: SC_STACK_FALLBACK         = 18_ik   ! balances that fell back to sweeps
   integer(ik), parameter :: SC_STACK_SWEEP            = 19_ik   ! their Gauss-Seidel sweeps
   integer(ik), parameter :: SC_STACK_SWEEP_CAP        = 20_ik   ! fallbacks whose sweeps reached the cap
   integer(ik), parameter :: SC_SOIL_HEAT_SOLVE        = 21_ik   ! soil-heat solves (one per stage)
   integer(ik), parameter :: SC_SOIL_HEAT_NEWTON       = 22_ik   ! their Newton steps
   integer(ik), parameter :: SC_SOIL_HEAT_EVAL         = 23_ik   ! their column evaluations, halvings included
   integer(ik), parameter :: SC_SOIL_HEAT_UNCONVERGED  = 24_ik   ! solves that stopped unconverged
   integer(ik), parameter :: SC_PHASE_INVERSION        = 25_ik   ! their layers' energy -> temperature inversions
   integer(ik), parameter :: SC_MO_SOLVE               = 26_ik   ! surface-layer (Monin-Obukhov) solves
   integer(ik), parameter :: SC_MO_SWEEP               = 27_ik   ! their sweeps
   integer(ik), parameter :: SC_MO_CAP                 = 28_ik   ! solves that reached the sweep cap
   integer(ik), parameter :: SC_LEAF_SOLVE             = 29_ik   ! leaf gas exchanges, the skipped among them
   integer(ik), parameter :: SC_LEAF_CI_RESIDUAL       = 30_ik   ! their Ci residual evaluations
   integer(ik), parameter :: SC_LEAF_CLOSED_SKIP       = 31_ik   ! leaves skipped: no net assimilation at Ci = Ca
   integer(ik), parameter :: SC_FACE_TWO_MATERIAL      = 32_ik   ! faces between two materials, one per evaluation
   integer(ik), parameter :: SC_WATER_EVAL_START       = 33_ik   ! network evaluations at a sub-step's start
   integer(ik), parameter :: SC_WATER_EVAL_CLASS       = 34_ik   ! ... after the classes or the detached set changed
   integer(ik), parameter :: SC_WATER_EVAL_NEWTON      = 35_ik   ! ... at a Newton step's full length
   integer(ik), parameter :: SC_WATER_EVAL_BACKTRACK   = 36_ik   ! ... at a shortened one (backtracks)
   integer(ik), parameter :: SC_WATER_EVAL_REREAD      = 37_ik   ! ... after an unconverged sub-step's water is read again
   integer(ik), parameter :: SC_WATER_NODE_SOLVE       = 38_ik   ! detached nodes' own solves
   integer(ik), parameter :: SC_WATER_BLOCK_SOLVE      = 39_ik   ! eliminated blocks' solves
   integer(ik), parameter :: SC_WATER_REJECT_NEWTON    = 40_ik   ! sub-steps rejected: Newton failed
   integer(ik), parameter :: SC_WATER_REJECT_HELD_OUT  = 41_ik   ! ... retaken with a node held out
   integer(ik), parameter :: SC_WATER_REJECT_ERROR     = 42_ik   ! ... error above tolerance
   integer(ik), parameter :: SC_WATER_STEP_LIMITED     = 43_ik   ! Newton steps a store's bound shortened
   integer(ik), parameter :: SC_WATER_BACKTRACK        = 44_ik   ! Newton steps whose full length failed the line search
   integer(ik), parameter :: SC_BACKTRACK_POND         = 45_ik   ! ... the store behind it: the pond
   integer(ik), parameter :: SC_BACKTRACK_POROUS       = 46_ik   ! ... a porous layer
   integer(ik), parameter :: SC_BACKTRACK_SOIL         = 47_ik   ! ... a soil layer
   integer(ik), parameter :: SC_BACKTRACK_WOOD         = 48_ik   ! ... a cohort's wood
   integer(ik), parameter :: SC_BACKTRACK_LEAF         = 49_ik   ! ... a cohort's leaves
   integer(ik), parameter :: SC_MARCH_TRIAL            = 50_ik   ! march sub-steps tried
   integer(ik), parameter :: SC_MARCH_REJECT_ERROR     = 51_ik   ! ... rejected: error above tolerance
   integer(ik), parameter :: SC_MARCH_REJECT_NONFINITE = 52_ik   ! ... rejected: error not a number
   integer(ik), parameter :: SC_RADIATION_SKIP         = 53_ik   ! radiation bands skipped: no light and no emission
   integer(ik), parameter :: SC_COHORT_SOLVE           = 54_ik   ! cohorts balanced inside a water evaluation
   integer(ik), parameter :: SC_COHORT_NEWTON          = 55_ik   ! ... their Newton steps
   integer(ik), parameter :: SC_COHORT_EVAL            = 56_ik   ! ... their evaluations, the first and backtracks included
   integer(ik), parameter :: SC_COHORT_UNSOLVED        = 57_ik   ! ... left unbalanced, for the network's Newton
   integer(ik), parameter :: N_SOLVE                   = 57_ik

   character(len=40), parameter :: SOLVE_NAME(N_SOLVE) = [character(len=40) ::                            &
      'fast steps', 'cohort steps',                                                                          &
      'tissue sweeps', 'tissue cohort evaluations', '  on the line', '  wet film', '  freezing plateau',     &
      '  dew edge', '  transpiration not held', 'film retakes', 'dew retakes',                               &
      'canopy-air solves', '  Newton steps', '  surface evaluations', '  unconverged',                       &
      'ground-stack solves', '  Newton iterations', '  fallbacks', '  Gauss-Seidel sweeps', '  sweep caps',   &
      'soil-heat solves', '  Newton steps', '  column evaluations', '  unconverged',                          &
      '  layer phase inversions',                                                                            &
      'surface-layer solves', '  sweeps', '  sweep caps',                                                    &
      'leaf gas exchanges', '  Ci residuals', '  skipped: no net uptake at Ci = Ca',                         &
      'two-material faces evaluated',                                                                        &
      'water evaluations: sub-step start', '  classes changed', '  Newton step', '  backtrack',              &
      '  re-read', 'water node solves', 'water block solves',                                                &
      'water rejections: Newton failed', '  node held out', '  error',                                       &
      'water steps shortened by a store bound', 'water steps backtracked', '  behind it: pond',              &
      '  behind it: porous layer', '  behind it: soil layer', '  behind it: wood', '  behind it: leaves',     &
      'march sub-steps tried', '  rejected: error', '  rejected: not finite', 'radiation bands skipped (dark)',  &
      'water cohort balances', '  Newton steps', '  evaluations', '  left unbalanced']

   type :: solve_counts_t
      integer(lk) :: n(N_SOLVE) = 0_lk
   end type solve_counts_t

contains

   !--- Add k (default 1) to count i, when a record is carried.
   pure subroutine tally(counts, i, k)
      type(solve_counts_t), optional, intent(inout) :: counts
      integer(ik),                    intent(in)    :: i
      integer(ik),          optional, intent(in)    :: k
      if (.not. present(counts)) return
      if (present(k)) then
         counts%n(i) = counts%n(i) + int(k, lk)
      else
         counts%n(i) = counts%n(i) + 1_lk
      end if
   end subroutine tally

   !--- Add b's counts into a's.
   pure subroutine solve_counts_merge(a, b)
      type(solve_counts_t), intent(inout) :: a
      type(solve_counts_t), intent(in)    :: b
      a%n = a%n + b%n
   end subroutine solve_counts_merge

   !--- One line per count: the total and its mean per fast step.
   subroutine solve_counts_report(c)
      type(solve_counts_t), intent(in) :: c
      integer(ik) :: i
      real(wp)    :: steps
      steps = real(max(c%n(SC_FAST_STEP), 1_lk), wp)
      write(*,'(a)') ' solve counts (every trial included)            total    per fast step'
      do i = 1_ik, N_SOLVE
         write(*,'(3x,a40,i16,f14.3)') SOLVE_NAME(i), c%n(i), real(c%n(i), wp) / steps
      end do
   end subroutine solve_counts_report

end module ed_solve_counts
