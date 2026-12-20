! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_work_counters -- the work counters of one fast step, the cost axis of a numerics
! comparison: the indices of the step report's work array (step_report_t%work), which the fast
! driver sums over the patches and sub-steps into the polygon's (polygon_t%work), and the output
! reads one by one (register_numerics). They count the accepted sub-steps the outputs report;
! every solve's work, the rejected sub-steps included, is ed_solve_counts.
!---~---
module ed_work_counters
   use ed_kinds, only : ik
   implicit none
   public
   private :: ik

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

end module ed_work_counters
