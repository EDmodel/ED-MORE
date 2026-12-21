! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_numerics_diagnostics -- what the fast step's numerics did (docs/science/numerical_scheme.md
! §3, §5c, §6b). It keeps three records apart, because they count different things and add up
! differently:
!   - the work counters (WORK_*): the indices of the step report's work array
!     (step_report_t%work), which the fast driver sums over the patches and sub-steps into the
!     polygon's (polygon_t%work), and which the output reads one by one (register_numerics). They
!     count the accepted sub-steps the outputs report: the cost axis of a numerics comparison.
!   - the solver counts: how much work the fast step's solves do, every evaluation, iteration,
!     retake, rejection and skip, the rejected sub-steps and the difference probes included. They
!     are carried by the solves that count into them, apart from the physics records. Each thread
!     keeps one record in its workspace and the driver sums them after the patch loop; the counts
!     are integers, so the totals do not depend on the thread count.
!   - the post-hoc adjustments: every place where the scheme, not a process's own law, moves mass
!     or energy, cuts a flux, holds one at another value, delivers an amount owed, or commits a
!     solve it could not finish (numerical_scheme.md §5c has one row per entry; a lint keeps the
!     two the same). Each entry counts how often it acted and, where the step forms it, how much it
!     moved or cut [kg/m2, J/m2 or umol/m2 of ground]. The adjustments themselves stay in their
!     process files; only the reporting is here. A patch's window records into its step report,
!     and the driver folds the patches in patch order, weighted by area, so the amounts, real
!     numbers, do not move with the thread count.
! The solver counts and the adjustments are kept only for the numerics report printed at the end
! of a run with [run].numerics_report. Counting and recording read numbers the step has already
! made and change none.
!---~---
module ed_numerics_diagnostics
   use ed_kinds, only : wp, ik, lk
   implicit none
   private

   !--- The work counters, the indices of the step report's work array.
   public :: N_WORK, WORK_INTEG_STEPS, WORK_INTEG_REJECT, WORK_WATER_NSUB, WORK_WATER_NEWTON,                &
             WORK_WATER_REJECT, WORK_WATER_NFAIL, WORK_RK45_RESCUE, WORK_CLAMP_STAGE,                        &
             WORK_WATER_FORCED_NEWTON, WORK_WATER_FORCED_FAST, WORK_WATER_FORCED_CUT,                        &
             WORK_WATER_FORCED_COHORT, WORK_WATER_NODE_UNSOLVED, WORK_WATER_FAST_POND, WORK_WATER_FAST_SLOT, &
             WORK_WATER_FAST_LAYER, WORK_WATER_CUT_POND, WORK_WATER_CUT_SLOT, WORK_WATER_CUT_LAYER,          &
             WORK_STACK_NEWTON, WORK_STACK_FALLBACK, WORK_WATER_FORCED_HELD, WORK_WATER_LINE_SEARCH,         &
             WORK_WATER_BLOCK_SWEEP, WORK_WATER_HELD_OUT, WORK_STAGE_UNCONVERGED, WORK_STAGE_SINGULAR,       &
             WORK_MARCH_FLOOR_ERROR, WORK_MARCH_NONFINITE, WORK_MARCH_TRIAL_CAP, WORK_SOIL_HEAT_UNCONVERGED, &
             WORK_STACK_SWEEP_CAP, WORK_AERO_USTAR_FLOOR, WORK_AERO_ZETA_HELD, WORK_AERO_WIND_FLOOR,         &
             WORK_AERO_GROUND_STAB_CAP, WORK_AERO_COHORT_WIND_FLOOR, WORK_AERO_GBH_FLOOR, WORK_LEAF_AT_G0,   &
             WORK_LEAF_VPD_FLOOR, WORK_WATER_NEG_READ, WORK_LEAF_UNCONVERGED, WORK_TISSUE_OVERFULL,          &
             WORK_AERO_REF_HEIGHT_FLOOR

   !--- The solver counts.
   public :: solver_counts_t, tally, solver_counts_merge, solver_counts_report, N_SC, SC_NAME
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

   !--- The post-hoc adjustments.
   public :: adjustments_t, record_adjustment, count_adjustment, adjustments_merge, adjustments_clear,    &
             adjustments_report
   public :: N_ADJ, ADJ_NAME, ADJ_UNIT
   public :: ADJ_HELD_LATENT, ADJ_PLANT_WATER, ADJ_SOIL_WATER, ADJ_OWED_CO2, ADJ_OWED_SHED,               &
             ADJ_CONDENSATION, ADJ_DRIP, ADJ_UNLOAD, ADJ_LITTER_SPILL, ADJ_POND_SPILL, ADJ_NODE_SNAP,      &
             ADJ_LEAF_SNAP, ADJ_THIN_SNOW, ADJ_POND_DRAIN, ADJ_FILM_SUPPLY,                              &
             ADJ_TRANSP_SUPPLY, ADJ_AERO_FLOOR, ADJ_STOMATAL_FLOOR, ADJ_NEG_WATER_READ,               &
             ADJ_SURFACE_CLAMP, ADJ_WATER_HOLD, ADJ_WATER_HELD_OUT, ADJ_CAS_UNCONVERGED,               &
             ADJ_STACK_FALLBACK, ADJ_SOIL_HEAT_UNCONVERGED, ADJ_RK45_RESCUE, ADJ_STAGE_CLAMP

   !---~---
   !   The work counters of one fast step, each an index of the step report's work array.
   !---~---
   !---~---
   !   The basic counters: the integrator's sub-steps and the water network's work.
   !---~---
   integer(ik), parameter :: WORK_INTEG_STEPS  = 1_ik   ! accepted integrator sub-steps
   integer(ik), parameter :: WORK_INTEG_REJECT = 2_ik   ! rejected integrator steps
   integer(ik), parameter :: WORK_WATER_NSUB   = 3_ik   ! the water network's accepted sub-steps
   integer(ik), parameter :: WORK_WATER_NEWTON = 4_ik   ! its Newton iterations
   integer(ik), parameter :: WORK_WATER_REJECT = 5_ik   ! its rejected sub-steps (too large an error, or Newton failed)
   integer(ik), parameter :: WORK_WATER_NFAIL  = 6_ik   ! its sub-steps taken at the shortest length although unconverged
   !---~---
   !   dt_fast steps whose RK45 step bailed or committed a railed state and were redone on
   ! ESDIRK2 (docs/science/numerical_scheme.md §3, `rk45`); a persistently high count flags a
   ! stiff regime.
   !---~---
   integer(ik), parameter :: WORK_RK45_RESCUE  = 7_ik
   !---~---
   !   Stage-clamp activations: how often clamp_cas bounded a throwaway stage input's canopy air
   ! so the right-hand side stays evaluable. A rising count means the trial step is too big;
   ! neither scheme clamps the committed state.
   !---~---
   integer(ik), parameter :: WORK_CLAMP_STAGE  = 8_ik
   !---~---
   !   Why the water network's sub-steps were taken although unconverged (WORK_WATER_NFAIL):
   ! those whose Newton had not converged, the rest having failed the error filter; and the class
   ! of the store whose imbalance (or error) was worst, an eliminated or a detached core node or a
   ! cohort's store, the rest a core node in the solve. Then the evaluations of an eliminated or
   ! detached node whose own balance solve_node left unsolved (solved to its tolerance it was not).
   !---~---
   integer(ik), parameter :: WORK_WATER_FORCED_NEWTON = 9_ik
   integer(ik), parameter :: WORK_WATER_FORCED_FAST   = 10_ik
   integer(ik), parameter :: WORK_WATER_FORCED_CUT    = 11_ik
   integer(ik), parameter :: WORK_WATER_FORCED_COHORT = 12_ik
   integer(ik), parameter :: WORK_WATER_NODE_UNSOLVED = 13_ik
   !---~---
   !   The water network's core nodes by class over its accepted sub-steps
   ! (docs/science/soil_plant_water.md §3, "Node classes"): eliminated (fast) and detached (cut),
   ! for the pond, the porous layers and the soil layers.
   !---~---
   integer(ik), parameter :: WORK_WATER_FAST_POND  = 14_ik
   integer(ik), parameter :: WORK_WATER_FAST_SLOT  = 15_ik
   integer(ik), parameter :: WORK_WATER_FAST_LAYER = 16_ik
   integer(ik), parameter :: WORK_WATER_CUT_POND   = 17_ik
   integer(ik), parameter :: WORK_WATER_CUT_SLOT   = 18_ik
   integer(ik), parameter :: WORK_WATER_CUT_LAYER  = 19_ik
   !---~---
   !   The ground surface's stack (surface_stack_balance) over the evaluations the march committed:
   ! its Newton iterations, and the evaluations that fell back to Gauss-Seidel sweeps.
   !---~---
   integer(ik), parameter :: WORK_STACK_NEWTON     = 20_ik
   integer(ik), parameter :: WORK_STACK_FALLBACK   = 21_ik
   !---~---
   !   The water network's failure paths: the core nodes held out of the network for the rest of
   ! a step because its Newton failed at the shortest sub-step with that node's balance the worst
   ! (WORK_WATER_HELD_OUT); the sub-steps forced at the shortest length with no node left to hold
   ! out, whose unconverged Newton iterate would have committed a store out of its bounds, from
   ! which the network held still for the rest of the step instead (WORK_WATER_FORCED_HELD); the
   ! Newton iterations stopped because no backtracked step lowered the merit
   ! (WORK_WATER_LINE_SEARCH); and the solves of a block of eliminated nodes whose Newton fell back
   ! to Gauss-Seidel sweeps (WORK_WATER_BLOCK_SWEEP).
   !---~---
   integer(ik), parameter :: WORK_WATER_FORCED_HELD = 22_ik
   integer(ik), parameter :: WORK_WATER_LINE_SEARCH = 23_ik
   integer(ik), parameter :: WORK_WATER_BLOCK_SWEEP = 24_ik
   integer(ik), parameter :: WORK_WATER_HELD_OUT    = 25_ik
   !---~---
   !   Where the fast step's numerics gave up on an exact answer, each over the committed march. The
   ! stage Newton (newton_surface_solve) of the canopy air left unconverged, and the stages that
   ! took its singular-Jacobian damped-diagonal step; the sub-steps accepted at the floor length
   ! although their error was above tolerance, the non-finite sub-steps committed at the floor, and
   ! the marches that stopped at the trial cap before the end of the interval; the soil heat's
   ! Newton left unconverged (soil_energy_step_implicit); and the ground surface stack's
   ! evaluations whose Gauss-Seidel sweeps reached their cap. The stage counts are of the ESDIRK2
   ! stages of the accepted sub-steps.
   !---~---
   integer(ik), parameter :: WORK_STAGE_UNCONVERGED    = 26_ik
   integer(ik), parameter :: WORK_STAGE_SINGULAR       = 27_ik
   integer(ik), parameter :: WORK_MARCH_FLOOR_ERROR    = 28_ik
   integer(ik), parameter :: WORK_MARCH_NONFINITE      = 29_ik
   integer(ik), parameter :: WORK_MARCH_TRIAL_CAP      = 30_ik
   integer(ik), parameter :: WORK_SOIL_HEAT_UNCONVERGED = 31_ik
   integer(ik), parameter :: WORK_STACK_SWEEP_CAP      = 32_ik
   !---~---
   !   Where a floor or a cap bound the step's surface-layer and leaf-solve results, counted at the
   ! step's start evaluation, the one every stage's conductances come from: the surface layer's
   ! friction velocity at its floor, a stability sweep held at a bound, the reference wind at its
   ! floor, the ground's stability at its cap; the cohorts whose in-canopy wind or boundary-layer
   ! conductance sat at its floor; and the leaves whose stomata sat at the cuticular conductance, whose
   ! vapour deficit was raised to its floor, or whose Ci solve left its tolerance unmet.
   !---~---
   integer(ik), parameter :: WORK_AERO_USTAR_FLOOR = 33_ik   ! surface-layer solves whose friction velocity sat at its floor
   integer(ik), parameter :: WORK_AERO_ZETA_HELD = 34_ik   ! surface-layer solves in which a sweep held the stability at a bound
   integer(ik), parameter :: WORK_AERO_WIND_FLOOR = 35_ik   ! solves whose reference wind was raised to its floor
   integer(ik), parameter :: WORK_AERO_GROUND_STAB_CAP = 36_ik   ! solves whose ground stability sat at its cap
   integer(ik), parameter :: WORK_AERO_COHORT_WIND_FLOOR = 37_ik   ! cohorts whose in-canopy wind was raised to its floor
   integer(ik), parameter :: WORK_AERO_GBH_FLOOR = 38_ik   ! leaf and wood boundary-layer conductances at their floor
   integer(ik), parameter :: WORK_LEAF_AT_G0 = 39_ik   ! leaf solves whose stomata sat at the cuticular conductance
   integer(ik), parameter :: WORK_LEAF_VPD_FLOOR = 40_ik   ! leaf solves whose vapour deficit was raised to its floor
   integer(ik), parameter :: WORK_WATER_NEG_READ = 41_ik   ! cohorts whose tissue or surface water read negative
   integer(ik), parameter :: WORK_LEAF_UNCONVERGED = 42_ik   ! leaf solves whose Ci solve did not meet its tolerance
   !---~---
   !   The cohorts that ended the step with a leaf or wood store above its saturated water by more
   ! than the water network's tolerance. No path of the network fills a store past saturation, so
   ! a count above zero is a path that does.
   !---~---
   integer(ik), parameter :: WORK_TISSUE_OVERFULL = 43_ik
   !---~---
   !   The surface-layer solves whose reference height above the zero plane, the wind's or the
   ! scalars', was raised to its floor of 2 z0: the sensor is within two roughness lengths of the
   ! patch's zero plane, or below it.
   !---~---
   integer(ik), parameter :: WORK_AERO_REF_HEIGHT_FLOOR = 44_ik
   integer(ik), parameter :: N_WORK                 = 44_ik

   !---~---
   !   The solver counts, one per kind of work.
   !---~---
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
   integer(ik), parameter :: N_SC                      = 57_ik

   character(len=40), parameter :: SC_NAME(N_SC) = [character(len=40) ::                                  &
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

   type :: solver_counts_t
      integer(lk) :: n(N_SC) = 0_lk
   end type solver_counts_t

   !---~---
   !   The post-hoc adjustments, by kind: held fluxes, amounts owed and delivered later, water or
   ! heat moved, fluxes bound, and fallbacks.
   !---~---
   !--- Held fluxes.
   integer(ik), parameter :: ADJ_HELD_LATENT    = 1_ik    ! transpiration and ground evaporation held at the network's
   integer(ik), parameter :: ADJ_PLANT_WATER    = 2_ik    ! plant water re-integrated from the held sapflow and uptake
   integer(ik), parameter :: ADJ_SOIL_WATER     = 3_ik    ! soil water set to the network's end value
   !--- Owed, delivered later.
   integer(ik), parameter :: ADJ_OWED_CO2       = 4_ik    ! growth respiration released over the window
   integer(ik), parameter :: ADJ_OWED_SHED      = 5_ik    ! shed water reaching the ground over the window
   !--- Moved.
   integer(ik), parameter :: ADJ_CONDENSATION   = 6_ik    ! canopy air above saturation, to the water layer
   integer(ik), parameter :: ADJ_DRIP           = 7_ik    ! canopy water above capacity, dripped
   integer(ik), parameter :: ADJ_UNLOAD         = 8_ik    ! canopy snow unloaded by the wind
   integer(ik), parameter :: ADJ_LITTER_SPILL   = 9_ik    ! porous-layer water above saturation, to the water layer
   integer(ik), parameter :: ADJ_POND_SPILL     = 10_ik   ! pond water above capacity, to runoff
   integer(ik), parameter :: ADJ_NODE_SNAP      = 11_ik   ! fast core nodes set to their curves, the slack to a neighbour
   integer(ik), parameter :: ADJ_LEAF_SNAP      = 12_ik   ! leaves set to their curve, the slack to their wood
   integer(ik), parameter :: ADJ_THIN_SNOW      = 13_ik   ! a thin pack made a film at the temperature it lies on
   integer(ik), parameter :: ADJ_POND_DRAIN     = 14_ik   ! the pond's face cut to what the pond holds
   !--- Bound.
   integer(ik), parameter :: ADJ_FILM_SUPPLY    = 15_ik   ! leaf and wood surface-water evaporation cut to its supply
   integer(ik), parameter :: ADJ_TRANSP_SUPPLY  = 16_ik   ! transpiration cut to the leaves' water
   integer(ik), parameter :: ADJ_AERO_FLOOR     = 17_ik   ! aerodynamic floors and caps
   integer(ik), parameter :: ADJ_STOMATAL_FLOOR = 18_ik   ! minimum conductance and the VPD floor
   integer(ik), parameter :: ADJ_NEG_WATER_READ = 19_ik   ! negative tissue or surface water read as zero
   integer(ik), parameter :: ADJ_SURFACE_CLAMP  = 20_ik   ! surface water below zero by round-off set to zero
   !--- Fallbacks.
   integer(ik), parameter :: ADJ_WATER_HOLD     = 21_ik   ! the water network held still for the rest of a step
   integer(ik), parameter :: ADJ_WATER_HELD_OUT = 22_ik   ! a core node held out of the network for the rest of a step
   integer(ik), parameter :: ADJ_CAS_UNCONVERGED = 23_ik  ! a canopy-air stage committed unconverged
   integer(ik), parameter :: ADJ_STACK_FALLBACK = 24_ik   ! the ground stack fell back to sweeps
   integer(ik), parameter :: ADJ_SOIL_HEAT_UNCONVERGED = 25_ik   ! a soil-heat stage committed unconverged
   integer(ik), parameter :: ADJ_RK45_RESCUE    = 26_ik   ! an RK45 step marched again with ESDIRK2
   integer(ik), parameter :: ADJ_STAGE_CLAMP    = 27_ik   ! a stage's trial canopy air clamped into range
   integer(ik), parameter :: N_ADJ              = 27_ik

   character(len=40), parameter :: ADJ_NAME(N_ADJ) = [character(len=40) ::                                &
      'held latent fluxes', 'plant water re-integrated', 'soil water set to the network''s',               &
      'owed growth respiration', 'owed shed water', 'canopy-air condensation', 'canopy drip',              &
      'canopy snow unload', 'porous-layer spill', 'pond spill', 'fast node set to its curve',              &
      'leaves set to their curve', 'thin water layer as a film', 'pond drain cut',                         &
      'surface-water supply limit', 'transpiration supply limit', 'aerodynamic floors and caps',           &
      'stomatal floors',                                                                                   &
      'negative water read as zero', 'surface-water round-off clamp', 'water network held still',          &
      'water node held out', 'canopy-air solve unconverged', 'ground-stack fallback',                      &
      'soil-heat solve unconverged', 'RK45 step re-marched', 'stage clamp on trial values']
   !--- Each entry's amount: '-' where the step forms none and only the count is kept.
   character(len=8), parameter :: ADJ_UNIT(N_ADJ) = [character(len=8) ::                                  &
      '-', 'kg/m2', 'kg/m2', 'umol/m2', 'kg/m2', 'kg/m2', 'kg/m2', 'kg/m2', 'kg/m2', 'kg/m2', 'kg/m2',     &
      'kg/m2', 'J/m2', 'kg/m2', 'kg/m2', 'kg/m2', '-', '-', '-', 'kg/m2', '-', '-', '-', '-', '-', '-', '-']

   type :: adjustments_t
      logical     :: on = .false.             ! record only with the numerics report on; off, nothing is kept
      integer(lk) :: n(N_ADJ)     = 0_lk     ! [-] times the entry acted
      real(wp)    :: amount(N_ADJ) = 0.0_wp   ! [ADJ_UNIT] what it moved or cut, per m2 of ground, summed
   end type adjustments_t

contains

   !--- Add k (default 1) to count i, when a record is carried.
   pure subroutine tally(counts, i, k)
      type(solver_counts_t), optional, intent(inout) :: counts
      integer(ik),                     intent(in)    :: i
      integer(ik),           optional, intent(in)    :: k
      if (.not. present(counts)) return
      if (present(k)) then
         counts%n(i) = counts%n(i) + int(k, lk)
      else
         counts%n(i) = counts%n(i) + 1_lk
      end if
   end subroutine tally

   !--- Add b's counts into a's.
   pure subroutine solver_counts_merge(a, b)
      type(solver_counts_t), intent(inout) :: a
      type(solver_counts_t), intent(in)    :: b
      a%n = a%n + b%n
   end subroutine solver_counts_merge

   !--- One line per count: the total and its mean per fast step.
   subroutine solver_counts_report(c)
      type(solver_counts_t), intent(in) :: c
      integer(ik) :: i
      real(wp)    :: steps
      steps = real(max(c%n(SC_FAST_STEP), 1_lk), wp)
      write(*,'(a)') ' solver counts (every trial included)           total    per fast step'
      do i = 1_ik, N_SC
         write(*,'(3x,a40,i16,f14.3)') SC_NAME(i), c%n(i), real(c%n(i), wp) / steps
      end do
   end subroutine solver_counts_report

   !--- One action of entry i that moved or cut amount (its size is kept); nothing when it is zero.
   pure subroutine record_adjustment(adj, i, amount)
      type(adjustments_t), intent(inout) :: adj
      integer(ik),         intent(in)    :: i
      real(wp),            intent(in)    :: amount   ! [ADJ_UNIT(i)]
      if (.not. adj%on) return
      if (amount == 0.0_wp) return
      adj%n(i)      = adj%n(i) + 1_lk
      adj%amount(i) = adj%amount(i) + abs(amount)
   end subroutine record_adjustment

   !--- k actions of entry i whose amount the step does not form.
   pure subroutine count_adjustment(adj, i, k)
      type(adjustments_t), intent(inout) :: adj
      integer(ik),         intent(in)    :: i
      integer(ik),         intent(in)    :: k
      if (.not. adj%on) return
      adj%n(i) = adj%n(i) + int(k, lk)
   end subroutine count_adjustment

   !--- Fold b into a with weight w on the amounts: a patch's area share, or 1.
   pure subroutine adjustments_merge(a, b, w)
      type(adjustments_t), intent(inout) :: a
      type(adjustments_t), intent(in)    :: b
      real(wp),            intent(in)    :: w
      a%n      = a%n + b%n
      a%amount = a%amount + w * b%amount
   end subroutine adjustments_merge

   !--- Clear the counts and amounts, keeping the switch.
   pure subroutine adjustments_clear(adj)
      type(adjustments_t), intent(inout) :: adj
      adj%n      = 0_lk
      adj%amount = 0.0_wp
   end subroutine adjustments_clear

   !--- One line per entry: how often it acted and, where formed, what it moved or cut.
   subroutine adjustments_report(adj)
      type(adjustments_t), intent(in) :: adj
      integer(ik) :: i
      write(*,'(a)') ' post-hoc adjustments                            times      amount per m2'
      do i = 1_ik, N_ADJ
         if (ADJ_UNIT(i) == '-') then
            write(*,'(3x,a40,i16)') ADJ_NAME(i), adj%n(i)
         else
            write(*,'(3x,a40,i16,es14.4,1x,a)') ADJ_NAME(i), adj%n(i), adj%amount(i), trim(ADJ_UNIT(i))
         end if
      end do
   end subroutine adjustments_report

end module ed_numerics_diagnostics
