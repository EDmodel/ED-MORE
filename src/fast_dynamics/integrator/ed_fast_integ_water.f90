! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_fast_integ_water -- the soil-plant water network's step, implicit Euler on
! adaptive sub-steps (docs/science/soil_plant_water.md §3): water_step, its Newton sub-step,
! the Newton matrix and the sub-step's commit. The ESDIRK2 stage's canopy-air Newton is
! ed_fast_integ_stage's; the two share only the line search and the step bound of ed_numerics.
!---~---
module ed_fast_integ_water
   use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
   use ed_kinds, only : wp, ik
   use ed_constants,   only : tiny_num
   use ed_fast_integ_water_derivs, only : water_derivs, node_balance, wood_potentials, unknowns_from_water, &
                                         core_node_relations, pond_slack_head, same_material, core_derivs, &
                                         cohort_derivs, cohort_into_core
   use ed_fast_integ_control, only : water_scales
   use ed_fast_integ_types,   only : fast_static_state_t, WORK_WATER_NSUB, WORK_WATER_NEWTON, &
                                     WORK_WATER_REJECT, WORK_WATER_NFAIL, WORK_WATER_FORCED_NEWTON, &
                                     WORK_WATER_FORCED_FAST, WORK_WATER_FORCED_CUT, &
                                     WORK_WATER_FORCED_COHORT, WORK_WATER_NODE_UNSOLVED, &
                                     WORK_WATER_FAST_POND, WORK_WATER_FAST_SLOT, WORK_WATER_FAST_LAYER, &
                                     WORK_WATER_CUT_POND, WORK_WATER_CUT_SLOT, WORK_WATER_CUT_LAYER, &
                                     WORK_WATER_FORCED_HELD, WORK_WATER_LINE_SEARCH, &
                                     WORK_WATER_BLOCK_SWEEP, WORK_WATER_HELD_OUT
   use ed_fast_integ_march,   only : tol_set_t, GRP_THETA
   use ed_fast_integ_water_types, only : water_drive_t, water_tend_t, water_state_t, water_flows_t, &
                                        water_work_t, POND, WOOD, LEAF, COHORT_STORES, water_porous_t, FACE_HEAD_UNSET
   use ed_numerics,     only : sufficient_decrease, fraction_to_boundary, root_bracket_t, regula_falsi_point,       &
                               illinois_narrow, is_finite, newton_bracket_t, newton_in_bracket
   use ed_soil_hydr_lib,   only : pond_water_to_head, soil_layer_curve_t, curve_kinks, on_curve_corner
   use ed_soil_water,      only : ground_evaporation_setup
   use ed_linear_algebra, only : arrowhead_system_t, arrowhead_allocate, arrowhead_factor, arrowhead_solve, thomas_solve, &
                                 arrowhead_swap, arrowhead_copy_factor
   use ed_soil_params, only : soil_profile_t, soil_params_t
   use ed_pft_params, only : hydraulics_table_t
   use ed_numerics_diagnostics, only : solver_counts_t, tally, SC_WATER_EVAL_START, SC_WATER_EVAL_CLASS,       &
                                       SC_WATER_EVAL_NEWTON, SC_WATER_EVAL_BACKTRACK, SC_WATER_EVAL_REREAD,    &
                                       SC_WATER_NODE_SOLVE, SC_WATER_BLOCK_SOLVE, SC_WATER_REJECT_NEWTON,      &
                                       SC_WATER_REJECT_HELD_OUT, SC_WATER_REJECT_ERROR, SC_WATER_STEP_LIMITED, &
                                       SC_WATER_BACKTRACK, SC_BACKTRACK_POND, SC_BACKTRACK_POROUS,             &
                                       SC_BACKTRACK_SOIL, SC_BACKTRACK_WOOD, SC_BACKTRACK_LEAF,                &
                                       SC_FACE_TWO_MATERIAL, SC_COHORT_SOLVE, SC_COHORT_NEWTON,                &
                                       SC_COHORT_EVAL, SC_COHORT_UNSOLVED, adjustments_t, record_adjustment,   &
                                       adjustments_clear, ADJ_NODE_SNAP, ADJ_LEAF_SNAP, ADJ_POND_DRAIN,        &
                                       ADJ_TRANSP_SUPPLY
   implicit none
   private

   public :: water_step
   public :: water_jacobian_error, substep_in_bounds, inert_groups, solve_node, solve_cohort, &   ! used only by the tests
             water_substep_error

   !---~---
   !   The water network's Newton. The balance counts as solved when every store's imbalance
   ! over the sub-step is below NEWTON_TOL of the step's absolute water tolerance -- far inside
   ! the error the sub-step itself is allowed. A Newton step may take a soil layer or a tissue
   ! at most STEP_MAX_SHARE of the way to empty (fraction to the boundary), a soil layer's
   ! unknown no closer than SOIL_TAU_FLOOR, and move its saturation or relative water content by
   ! at most STEP_MAX_DRY. The floor lies far below any frozen layer's melt plateau
   ! (SE_MIN x MELT_DRY_SHARE) and far above the denormals whose powers the conductivity's slope
   ! cannot take.
   !---~---
   real(wp),    parameter :: NEWTON_TOL     = 1.0e-2_wp
   integer(ik), parameter :: NEWTON_MAX     = 25_ik
   integer(ik), parameter :: BACKTRACK_MAX  = 12_ik
   !---~---
   !   When none of its BACKTRACK_MAX trials meets Armijo's test or lowers the merit, the line search
   ! halves on BACKTRACK_DEEP more times looking for any fall, to 2^-39 of the step: a step past
   ! which only round-off moves a smooth merit.
   !---~---
   integer(ik), parameter :: BACKTRACK_DEEP = 28_ik
   real(wp),    parameter :: STEP_MAX_SHARE = 0.9_wp
   real(wp),    parameter :: STEP_MAX_DRY   = 0.2_wp
   real(wp),    parameter :: SOIL_TAU_FLOOR = 1.0e-12_wp
   !---~---
   !   The node classes (docs/science/soil_plant_water.md §3, "Node classes"). A core node whose
   ! time to relax to its neighbours, its storage over its flows' slope, is under FAST_SHARE of the
   ! sub-step is eliminated: its storage is then below the Newton tolerance's share of its flows,
   ! so a Newton step treats it as algebraic anyway. Its own balance is solved to
   ! NODE_SOLVE_SHARE of the Newton tolerance, so the slack it leaves its neighbour is negligible,
   ! in at most NODE_SOLVE_MAX steps.
   !---~---
   real(wp),    parameter :: FAST_SHARE       = NEWTON_TOL
   real(wp),    parameter :: NODE_SOLVE_SHARE = 1.0e-3_wp
   integer(ik), parameter :: NODE_SOLVE_MAX   = 200_ik
   !---~---
   !   The classes' hysteresis: a node keeps the class it had at the last accepted sub-step until
   ! the measure that put it there has moved CLASS_HYSTERESIS times past the threshold, so a node
   ! sitting at a threshold does not change class at round-off. A numerical choice: the classes
   ! change how a balance is solved, not what solves it.
   !---~---
   real(wp),    parameter :: CLASS_HYSTERESIS = 2.0_wp
   !---~---
   !   solve_node's bracket search: its first step Newton's, but at least NODE_STEP_MIN of the
   ! unknown (or of one), so it moves the unknown however flat the balance; how far one step may
   ! go towards zero on the dry side, to NODE_DRY_SHARE of the unknown, three decades of
   ! saturation a step, so a dry node crosses many decades geometrically and never steps to zero;
   ! and the steps out it takes before it gives up, NODE_BRACKET_MAX, each NODE_STEP_GROWTH times
   ! the last, which reach 4^40 (about 1e24) times the first, beyond any range of the unknown, so a
   ! balance not bracketed then has no change of sign. In the bracket, a spread wider than
   ! NODE_SPREAD_MAX (two decades) is halved geometrically, where the arithmetic midpoint would
   ! take about three points a decade, and a bracket narrower than NODE_ROUNDOFF epsilons of the
   ! unknown has closed to its last bits. A block of eliminated nodes takes at most
   ! BLOCK_NEWTON_MAX Newton steps or sweeps: a smooth block converges in under ten. Numerical
   ! choices: none moves a converged answer.
   !---~---
   real(wp),    parameter :: NODE_STEP_MIN    = 1.0e-3_wp
   real(wp),    parameter :: NODE_DRY_SHARE   = 1.0e-3_wp
   integer(ik), parameter :: NODE_BRACKET_MAX = 40_ik
   real(wp),    parameter :: NODE_SPREAD_MAX  = 1.0e2_wp
   real(wp),    parameter :: NODE_ROUNDOFF    = 8.0_wp
   real(wp),    parameter :: NODE_STEP_GROWTH = 4.0_wp
   integer(ik), parameter :: BLOCK_NEWTON_MAX = 50_ik
   !---~---
   !   The pond's own balance by Newton (solve_node): the most Newton steps it takes on a filling
   ! pond, whose balance is smooth and convex in its head, before the bracket search takes over.
   ! An empty pond's balance is a line in its head, solved in one step. A numerical choice.
   !---~---
   integer(ik), parameter :: POND_NEWTON_MAX  = 20_ik
   !---~---
   !   Each cohort's own balance (solve_cohort), solved inside every evaluation of the Newton's trial
   ! steps as a core node's own balance is, to NODE_SOLVE_SHARE of the Newton tolerance: the most
   ! Newton steps it takes on its two stores before it leaves what is left to the network's Newton.
   ! From the network's step's prediction it takes one or two. A numerical choice: it moves no
   ! converged answer.
   !---~---
   integer(ik), parameter :: COHORT_NEWTON_MAX = 20_ik
   !--- [-] The largest scaled imbalance the merit squares: far beyond any step the line search keeps.
   real(wp),    parameter :: MERIT_X_MAX      = 1.0e100_wp
   !---~---
   !   Its sub-steps: the error controller of an order-one method (exponent -1/2), its growth and
   ! shrink limits, the factor a sub-step whose Newton failed is cut by, and the shortest
   ! sub-step, as a share of the fast step, below which a sub-step is taken as it stands.
   !---~---
   real(wp),    parameter :: SAFETY = 0.9_wp, GROW_MAX = 4.0_wp, SHRINK_MIN = 0.2_wp
   real(wp),    parameter :: NEWTON_FAIL_CUT = 0.25_wp
   real(wp),    parameter :: H_MIN_SHARE = 1.0e-5_wp
   integer(ik), parameter :: TRIALS_MAX = 2000_ik

contains

   !---~---
   !   The soil-plant water network's step (docs/science/soil_plant_water.md §3): implicit
   ! Euler on adaptive sub-steps, each a Newton solve (eq. (2)) in every store's own
   ! unknown, with a block-arrowhead linear solve (ed_linear_algebra) and a filtered
   ! local-error estimate. Water moves by the flows themselves, so it is conserved to
   ! round-off whatever Newton's residual.
   !---~---

   !---~---
   !   water_step -- the network over one fast step, from the state set_water_state set, under
   ! the GRP_THETA tolerances. On return the state holds the end-of-step water, unknowns and
   ! potentials, the flows what each path moved, and work_count the network's work: accepted
   ! sub-steps, Newton iterations, rejected sub-steps, the sub-steps taken although they did
   ! not converge or meet the tolerance (counted, not hidden) with the reason and the worst
   ! store's class, the node balances left unsolved, and the core nodes by class. The drive is
   ! held over the step, so the ground evaporation's constant terms are set into it once, here.
   !   A sub-step forced at the shortest length commits a solution of its balance (Newton
   ! converged, only the error filter failed) as any other. A sub-step whose Newton fails at the
   ! shortest length is not taken: the core node whose balance was worst is held out of the
   ! network for the rest of the step, as an inert node is detached (inert_groups) -- its faces
   ! carry nothing and it takes only its own sources, the pond the water reaching it, a porous or
   ! soil layer its evaporation -- and the sub-step is retaken from its start at the rest of the
   ! step. The rest of the network, the plants' supply from the soil among it, goes on. Only when
   ! the worst store is a cohort's, or a node already held out, is an unconverged Newton iterate
   ! committed, if what it commits is a state of the network (substep_in_bounds): every store
   ! finite and at or above empty, its water within the error tolerance of its curve's at its
   ! unknown; otherwise the network holds still for the rest of the step, every store as it began
   ! the sub-step but the pond, which takes the water reaching it. Either way each unknown is then
   ! read again from its committed water, so the next sub-step starts on its curve.
   !---~---
   subroutine water_step(dt, static, profile, soil, hyd, drive, tols, water, work_count, counts)
      real(wp),                  intent(in)    :: dt
      type(fast_static_state_t), intent(in)    :: static
      type(soil_profile_t),      intent(in)    :: profile
      type(soil_params_t),       intent(in)    :: soil
      type(hydraulics_table_t),  intent(in)    :: hyd
      type(water_drive_t),       intent(inout) :: drive
      type(tol_set_t),           intent(in)    :: tols
      type(water_work_t),        intent(inout) :: water
      integer(ik),               intent(inout) :: work_count(:)   ! the step report's work counters
      type(solver_counts_t), optional, intent(inout) :: counts    ! every evaluation, rejection and backtrack
      real(wp)    :: t, h, h_min, err, rtol, atol
      real(wp)    :: scale_soil(water%nsoil), scale_coh(COHORT_STORES, water%ncoh)
      real(wp)    :: tau_soil(water%nsoil), tau_coh(COHORT_STORES, water%ncoh)
      integer(ik) :: trials, iters, i_sol, worst_at, n_unsolved, n_search, n_sweep
      logical     :: converged, last, spilled, forced, kept
      logical     :: reread   ! the next sub-step's unknowns are read again from the water committed
      logical     :: fast(water%nsoil), cut(water%nsoil)   ! the sub-step's eliminated and detached core nodes
      logical     :: held_out(water%nsoil)                 ! the core nodes held out for the rest of the step
      logical     :: was_fast(water%nsoil), was_cut(water%nsoil)   ! the classes of the last accepted sub-step
      type(water_state_t) :: start_state                   ! a forced sub-step's start, to hold still at
      type(water_flows_t) :: start_flows
      type(adjustments_t) :: start_adjustments             ! the adjustments before a forced sub-step's commit
      real(wp)    :: psi_top, dpsi_top, w_top, dw_top, k_top, dk_top   ! the top node at the step's start

      rtol = tols%rtol(GRP_THETA)
      atol = tols%atol(GRP_THETA)
      call clear_flows(water%flows)
      call adjustments_clear(water%adjustments)
      work_count(WORK_WATER_NSUB:WORK_WATER_NFAIL) = 0_ik
      work_count(WORK_WATER_FORCED_NEWTON:WORK_WATER_CUT_LAYER) = 0_ik
      work_count(WORK_WATER_FORCED_HELD:WORK_WATER_HELD_OUT) = 0_ik
      call arrowhead_allocate(water%sys, water%nsoil, water%ncoh, COHORT_STORES)
      call arrowhead_allocate(water%sys_start, water%nsoil, water%ncoh, COHORT_STORES)
      call water_scales(static, profile, hyd, drive%porous, scale_soil, scale_coh)
      call ground_evaporation_setup(profile, soil, drive%ground)
      water%start_ready = .false.
      water%face_head = FACE_HEAD_UNSET   ! the faces' heads are found afresh each step, whatever the thread solved last
      forced = .false.
      reread = .false.
      held_out = .false.
      was_fast = .false.
      was_cut  = .false.
      !---~---
      !   An empty pond starts at its slack (pond_slack_head): the head at which its face carries what
      ! reaches the ground, the top node as the step starts, or zero if the ground cannot take it all.
      !---~---
      if (water%state%water_soil(POND) <= 0.0_wp) then
         call core_node_relations(profile, drive, POND + 1_ik, water%state%tau_soil(POND + 1_ik), psi_top, dpsi_top, &
                                  w_top, dw_top, k_top, dk_top)
         water%state%tau_soil(POND) = pond_slack_head(profile, drive, psi_top)
      end if

      t = 0.0_wp
      h = dt
      h_min = H_MIN_SHARE * dt
      trials = 0_ik
      do while (t < dt * (1.0_wp - 1.0e-12_wp))
         h = min(h, dt - t)
         last = (h <= h_min) .or. (trials >= TRIALS_MAX)
         trials = trials + 1_ik
         tau_soil = water%state%tau_soil
         tau_coh = water%state%tau_coh
         call water_newton_substep(static, profile, soil, hyd, drive, h, atol, scale_soil, scale_coh,           &
                                   tau_soil, tau_coh, held_out, was_fast, was_cut, water, converged,                    &
                                   iters, i_sol, fast, cut, worst_at, n_unsolved, n_search, n_sweep, counts)
         work_count(WORK_WATER_NEWTON) = work_count(WORK_WATER_NEWTON) + iters
         work_count(WORK_WATER_NODE_UNSOLVED) = work_count(WORK_WATER_NODE_UNSOLVED) + n_unsolved
         work_count(WORK_WATER_LINE_SEARCH) = work_count(WORK_WATER_LINE_SEARCH) + n_search
         work_count(WORK_WATER_BLOCK_SWEEP) = work_count(WORK_WATER_BLOCK_SWEEP) + n_sweep
         if (.not. converged .and. .not. last) then
            work_count(WORK_WATER_REJECT) = work_count(WORK_WATER_REJECT) + 1_ik
            call tally(counts, SC_WATER_REJECT_NEWTON)
            h = max(h * NEWTON_FAIL_CUT, h_min)
            cycle
         end if
         !--- Failed at the shortest length: the worst core node held out, and the sub-step retaken at the rest of the step.
         if (.not. converged .and. worst_at >= 1_ik .and. worst_at <= water%nsoil) then
            if (.not. held_out(worst_at)) then
               held_out(worst_at) = .true.
               work_count(WORK_WATER_HELD_OUT) = work_count(WORK_WATER_HELD_OUT) + 1_ik
               work_count(WORK_WATER_REJECT) = work_count(WORK_WATER_REJECT) + 1_ik
               call tally(counts, SC_WATER_REJECT_HELD_OUT)
               h = dt - t
               cycle
            end if
         end if
         !---~---
         !   A sub-step whose start already balanced, or balanced once a group was detached, took no
         ! iteration: it ends where it began, so its error is zero, and it has no factorisation of its
         ! own to filter with.
         !---~---
         if (.not. converged) then
            err = huge(1.0_wp)
         else if (iters == 0_ik) then
            err = 0.0_wp
         else
            !--- One iteration: its only factorisation, the start's, is the last one too.
            if (iters == 1_ik) call arrowhead_copy_factor(water%sys_start, water%sys)
            call water_substep_error(water%sys_start, water%sys, h, water%ev(water%i_start), water%ev(i_sol),   &
                                     scale_soil, scale_coh, rtol, atol, fast .or. cut, err, worst_at)
         end if
         if (err > 1.0_wp .and. .not. last) then
            work_count(WORK_WATER_REJECT) = work_count(WORK_WATER_REJECT) + 1_ik
            call tally(counts, SC_WATER_REJECT_ERROR)
            h = max(h * max(SHRINK_MIN, SAFETY * err ** (-0.5_wp)), h_min)
            cycle
         end if
         forced = err > 1.0_wp
         if (forced) call count_forced(converged, worst_at)
         call count_classes(fast, WORK_WATER_FAST_POND, WORK_WATER_FAST_SLOT, WORK_WATER_FAST_LAYER)
         call count_classes(cut, WORK_WATER_CUT_POND, WORK_WATER_CUT_SLOT, WORK_WATER_CUT_LAYER)
         was_fast = fast
         was_cut  = cut .and. .not. held_out
         if (converged) then
            !--- A sub-step's balance that is not finite is never committed: the run stops.
            if (.not. finite_evaluation(water%ev(i_sol), tau_soil, tau_coh))                                  &
               error stop 'water_step: a sub-step of the soil-plant water network is not finite'
            call water_commit_substep(drive, h, tau_soil, tau_coh, water%ev(i_sol), water%state, water%flows,  &
                                      fast, cut, spilled, water%adjustments)
         else
            start_state = water%state
            start_flows = water%flows
            start_adjustments = water%adjustments
            kept = finite_evaluation(water%ev(i_sol), tau_soil, tau_coh)
            if (kept) then
               call water_commit_substep(drive, h, tau_soil, tau_coh, water%ev(i_sol), water%state, water%flows, &
                                         fast, cut, spilled, water%adjustments)
               kept = substep_in_bounds(water%state, water%ev(i_sol), scale_soil, scale_coh, rtol, atol)
            end if
            if (.not. kept) then
               !---~---
               !   Held still: every store stays as it began the sub-step, but the pond, which takes
               ! the water reaching it whatever the rest does (and spills it past its capacity). The
               ! start held would fail again as it just did, so the hold lasts the rest of the step.
               !---~---
               water%state = start_state
               water%flows = start_flows
               water%adjustments = start_adjustments
               h = dt - t
               call hold_pond(h)
               work_count(WORK_WATER_FORCED_HELD) = work_count(WORK_WATER_FORCED_HELD) + 1_ik
            end if
         end if
         !---~---
         !   The next sub-step starts where this one ended: its start is this one's solution, whose
         ! Jacobian sys still holds -- unless the spill moved the pond, or a node was detached, whose
         ! cut faces the next sub-step's classes must not read, or the sub-step was taken although its
         ! Newton had not converged, whose unknowns are read again from the water it committed. A
         ! sub-step forced by the error filter alone is a converged solution, its unknowns its water's:
         ! read again, an eliminated node's unknown would lose the balance its own solve gave it, and
         ! the next sub-step's error would see that balance's flow return at every length.
         !---~---
         water%i_start = i_sol
         reread = forced .and. .not. converged
         water%start_ready = .not. (spilled .or. any(cut) .or. reread)
         if (reread) call unknowns_from_water(static, profile, hyd, drive%ice(1:water%nsl), drive%porous, water%state)
         t = t + h
         work_count(WORK_WATER_NSUB) = work_count(WORK_WATER_NSUB) + 1_ik
         if (err <= 1.0_wp)                                                                                   &
            h = h * min(GROW_MAX, max(SHRINK_MIN, SAFETY * max(err, 1.0e-10_wp) ** (-0.5_wp))) ! clamp-ok: controller floor
      end do
      !--- The potentials an unconverged last sub-step left are its unknowns' as read again from its water.
      if (reread) then
         call water_derivs(static, profile, soil, hyd, drive, water%state%tau_soil, water%state%tau_coh,         &
                           water%ev(water%i_start), water%sys, .false., face_head=water%face_head)
         call count_evaluation(counts, SC_WATER_EVAL_REREAD, profile, drive, water%nsoil)
      end if
      water%state%psi_soil = water%ev(water%i_start)%psi_soil
      water%state%psi_coh  = water%ev(water%i_start)%psi_coh
   contains
      !--- The pond over a held span hh: the water reaching it, and its spill past its capacity.
      subroutine hold_pond(hh)
         real(wp), intent(in) :: hh   ! [s]
         real(wp) :: spill
         water%state%water_soil(POND) = water%state%water_soil(POND) + hh * drive%rain
         spill = max(0.0_wp, water%state%water_soil(POND) - drive%pond_capacity)
         spilled = spill > 0.0_wp
         water%flows%spill = water%flows%spill + spill
         water%state%water_soil(POND) = water%state%water_soil(POND) - spill
      end subroutine hold_pond

      !--- An accepted sub-step's nodes of a class, by kind: the pond, the porous layers, the soil layers.
      subroutine count_classes(mask, i_pond, i_slot, i_layer)
         logical,     intent(in) :: mask(:)
         integer(ik), intent(in) :: i_pond, i_slot, i_layer   ! their counters in work_count
         if (mask(POND)) work_count(i_pond) = work_count(i_pond) + 1_ik
         work_count(i_slot)  = work_count(i_slot)  + count(mask(2:1+drive%porous%n), kind=ik)
         work_count(i_layer) = work_count(i_layer) + count(mask(2+drive%porous%n:), kind=ik)
      end subroutine count_classes

      !---~---
      !   A sub-step taken although unconverged: why (its Newton had not converged, or it failed the
      ! error filter), and the class of its worst store (worst_at: a core node, or nsoil + the
      ! cohort stores' column-major index; 0 if unknown).
      !---~---
      subroutine count_forced(newton_ok, at)
         logical,     intent(in) :: newton_ok
         integer(ik), intent(in) :: at
         work_count(WORK_WATER_NFAIL) = work_count(WORK_WATER_NFAIL) + 1_ik
         if (.not. newton_ok) work_count(WORK_WATER_FORCED_NEWTON) = work_count(WORK_WATER_FORCED_NEWTON) + 1_ik
         if (at > water%nsoil) then
            work_count(WORK_WATER_FORCED_COHORT) = work_count(WORK_WATER_FORCED_COHORT) + 1_ik
         else if (at >= 1_ik) then
            if (fast(at)) work_count(WORK_WATER_FORCED_FAST) = work_count(WORK_WATER_FORCED_FAST) + 1_ik
            if (cut(at))  work_count(WORK_WATER_FORCED_CUT)  = work_count(WORK_WATER_FORCED_CUT) + 1_ik
         end if
      end subroutine count_forced
   end subroutine water_step

   !---~---
   !   Whether what a forced sub-step's unconverged iterate committed is a state of the network: every
   ! store's water finite and at or above empty, and within the error tolerance (atol of its scale
   ! plus rtol of its water) of what its curve holds at the iterate's unknown, the amount by which
   ! the iterate's balance missed. A store below empty or past what its curve holds there is the
   ! sign of an iterate gone wild.
   !---~---
   pure logical function substep_in_bounds(state, ev, scale_soil, scale_coh, rtol, atol) result(ok)
      type(water_state_t), intent(in) :: state   ! the water the iterate committed
      type(water_tend_t),  intent(in) :: ev      ! the network at the iterate
      real(wp),            intent(in) :: scale_soil(:), scale_coh(:,:), rtol, atol
      ok = all(is_finite(state%water_soil)) .and. all(is_finite(state%water_coh))
      if (.not. ok) return
      ok = all(state%water_soil >= 0.0_wp) .and. all(state%water_coh >= 0.0_wp)                               &
           .and. all(abs(state%water_soil - ev%water_soil) <= atol * scale_soil + rtol * abs(state%water_soil))  &
           .and. all(abs(state%water_coh - ev%water_coh) <= atol * scale_coh + rtol * abs(state%water_coh))
   end function substep_in_bounds

   !--- Whether a sub-step's evaluation and unknowns are all finite numbers.
   pure logical function finite_evaluation(ev, tau_soil, tau_coh) result(ok)
      type(water_tend_t), intent(in) :: ev
      real(wp),           intent(in) :: tau_soil(:), tau_coh(:,:)
      ok = all(is_finite(tau_soil)) .and. all(is_finite(tau_coh))                                             &
           .and. all(is_finite(ev%water_soil)) .and. all(is_finite(ev%inflow_soil))                           &
           .and. all(is_finite(ev%water_coh)) .and. all(is_finite(ev%inflow_coh))
   end function finite_evaluation

   !---~---
   !   One sub-step: Newton on the end-of-sub-step water balance, with the core nodes in their
   ! classes (docs/science/soil_plant_water.md §3, "Node classes"). At the sub-step's start, from
   ! its evaluation, a node whose time scale is far below the sub-step is fast (classify_fast), and
   ! adjacent fast nodes that relax at once make one block (fast_blocks); every
   ! evaluation first solves each block's balances together with its neighbours held (solve_block,
   ! nonlinear elimination), and Newton keeps their rows with a zero residual, so the factorised
   ! matrix gives the rest the Schur-eliminated step. At every iteration, a connected group of
   ! nodes the solve cannot see is detached (inert_groups), as is every node water_step holds out
   ! (held_out): its faces carry nothing and each member solves its own balance with its own
   ! sources. Every cohort is eliminated too: each trial step's evaluation solves each cohort's two
   ! balances with the core held (solve_cohort), from the step's own prediction of its stores, so
   ! Newton moves the core and its matrix is the Schur complement at the balanced cohorts (the
   ! implicit-function theorem), the one arrowhead_factor folds. A step that would carry a node
   ! across a kink of its curve stops there for the iteration (chop_at_kinks). The line search
   ! takes no step that raises the merit: when every trial would, Newton stops unconverged
   ! (n_search). The node balances left unsolved and the blocks solved by sweeps are counted
   ! (n_unsolved, n_sweep).
   !---~---
   subroutine water_newton_substep(static, profile, soil, hyd, drive, h, atol, scale_soil, scale_coh,             &
                                   tau_soil, tau_coh, held_out, was_fast, was_cut, water, converged,                    &
                                   iters, i_sol, fast, cut, worst_at, n_unsolved, n_search, n_sweep, counts)
      type(fast_static_state_t), intent(in)    :: static
      type(soil_profile_t),      intent(in)    :: profile
      type(soil_params_t),       intent(in)    :: soil
      type(hydraulics_table_t),  intent(in)    :: hyd
      type(water_drive_t),       intent(in)    :: drive
      real(wp),                  intent(in)    :: h, atol, scale_soil(:), scale_coh(:,:)
      real(wp),                  intent(inout) :: tau_soil(:), tau_coh(:,:)   ! start of sub-step in, solution out
      logical,                   intent(in)    :: held_out(:)   ! (nsoil) core nodes held out, detached whatever their links
      logical,                   intent(in)    :: was_fast(:), was_cut(:)   ! (nsoil) the last accepted sub-step's classes
      type(water_work_t),        intent(inout) :: water
      logical,                   intent(out)   :: converged
      integer(ik),               intent(out)   :: iters
      integer(ik),               intent(out)   :: i_sol   ! which of water%ev holds the solution
      logical,                   intent(out)   :: fast(:), cut(:)   ! (nsoil) the eliminated and detached nodes
      integer(ik),               intent(out)   :: worst_at     ! the store of the last worst imbalance (water_residual)
      integer(ik),               intent(out)   :: n_unsolved   ! node balances left unsolved
      integer(ik),               intent(out)   :: n_search     ! line searches that found no step lowering the merit
      integer(ik),               intent(out)   :: n_sweep      ! block solves that fell back to sweeps
      type(solver_counts_t), optional, intent(inout) :: counts  ! evaluations by reason, the store behind each backtrack
      real(wp) :: res_soil(water%nsoil), res_coh(COHORT_STORES, water%ncoh)
      real(wp) :: step_soil(water%nsoil), step_coh(COHORT_STORES, water%ncoh)
      real(wp) :: try_soil(water%nsoil), try_coh(COHORT_STORES, water%ncoh)
      real(wp) :: res2_soil(water%nsoil), res2_coh(COHORT_STORES, water%ncoh)
      real(wp) :: merit, merit_try, merit_best, worst, worst_try, lam, lam_max, lam_best, tol
      integer(ik) :: it, ib, i_try, worst_at_try
      integer(ik) :: worst_at_full          ! the worst store at a Newton step's full length (count_backtrack)
      real(wp) :: step_free(water%nsoil)   ! the step before chop_at_kinks
      real(wp) :: t_relax(water%nsoil)     ! [s] each core node's time to relax to its neighbours
      logical  :: at_once(water%nsoil)     ! each core node that relaxes at once (classify_fast)
      logical  :: ok, cut_new(water%nsoil), taken
      logical  :: chopped                  ! chop_at_kinks shortened the step
      real(wp) :: start_soil(water%nsoil)  ! the core nodes' unknowns before their own solves at the start
      real(wp) :: lam_coh(water%ncoh)      ! the share of its Newton step each cohort's prediction may take
      real(wp) :: tol_coh(COHORT_STORES, water%ncoh)   ! [kg/m2/s] each cohort store's own balance's tolerance
      integer(ik) :: n_coh_steps, n_coh_evals, n_coh_unsolved   ! the cohorts' own solves' work at one evaluation
      integer(ik) :: i

      converged = .false.
      iters = 0_ik
      worst_at = 0_ik
      n_unsolved = 0_ik
      n_search = 0_ik
      n_sweep = 0_ik
      fast = .false.
      cut  = .false.
      tol  = NEWTON_TOL * atol / h
      tol_coh = NODE_SOLVE_SHARE * tol * scale_coh
      !---~---
      !   The network at the start, evaluated unless it already is; the iterates are evaluated into
      ! the other slot, and the solution is the start until one is taken.
      !---~---
      i_sol = water%i_start
      i_try = 3_ik - water%i_start
      if (.not. water%start_ready) then
         call water_derivs(static, profile, soil, hyd, drive, tau_soil, tau_coh, water%ev(i_sol), water%sys, .true., &
                           face_head=water%face_head)
         call count_evaluation(counts, SC_WATER_EVAL_START, profile, drive, water%nsoil)
         water%start_ready = .true.
      end if
      call classify_fast(drive, tau_soil, water%sys, water%ev(i_sol), h, tol, scale_soil, was_fast, fast, t_relax,   &
                         at_once)
      call inert_groups(water%ev(i_sol), h, tol, scale_soil, was_cut, held_out, cut)
      cut  = cut .or. held_out
      fast = fast .and. .not. cut
      call fast_blocks(t_relax, at_once, fast)
      !---~---
      !   The eliminated and detached nodes' own solves, then the network again where they moved it.
      ! The start's evaluation already is the network at these unknowns when no node is detached (it
      ! joined every face) and no own solve moved its node (an empty pond that starts at its slack
      ! already balances), so it stands.
      !---~---
      if (any(fast) .or. any(cut)) then
         start_soil = tau_soil
         call solve_own_balances(tau_soil, tau_coh)
         if (any(cut) .or. any(tau_soil /= start_soil)) then
            water%start_ready = .false.
            call water_derivs(static, profile, soil, hyd, drive, tau_soil, tau_coh, water%ev(i_sol), water%sys,     &
                              .true., cut, water%face_head)
            call count_evaluation(counts, SC_WATER_EVAL_CLASS, profile, drive, water%nsoil)
         end if
      end if
      call water_residual(water%state, h, water%ev(i_sol), atol, scale_soil, scale_coh, res_soil, res_coh,      &
                          merit, worst, worst_at, cut)
      if (merit /= merit) return
      do it = 1_ik, NEWTON_MAX
         if (worst <= 1.0_wp) exit
         !--- A group the solve has lost sight of is detached; one whose links have returned rejoins.
         call inert_groups(water%ev(i_sol), h, tol, scale_soil, cut .and. .not. held_out, held_out, cut_new)
         cut_new = cut_new .or. held_out
         if (any(cut_new .neqv. cut)) then
            cut  = cut_new
            fast = fast .and. .not. cut
            call evaluate(tau_soil, tau_coh, i_sol, .false.)
            call count_evaluation(counts, SC_WATER_EVAL_CLASS, profile, drive, water%nsoil)
            call water_residual(water%state, h, water%ev(i_sol), atol, scale_soil, scale_coh, res_soil, res_coh,  &
                                merit, worst, worst_at, cut)
            if (merit /= merit) return
            if (worst <= 1.0_wp) exit
         end if
         !---~---
         !   An iteration counts from its factorisation: one that ends above, its start balanced once a
         ! group is detached, took no step, and the sub-step has no factorisation to filter with.
         !---~---
         iters = it
         call detach_rows(water%sys, cut, h, scale_soil)
         call water_newton_factor(water%sys, h, water%ev(i_sol), ok)
         if (.not. ok) return
         !--- A trial's evaluation replaces the Jacobian sys held, so the start's is gone.
         water%start_ready = .false.
         call arrowhead_solve(water%sys, merge(0.0_wp, -res_soil, fast .or. cut), -res_coh, step_soil, step_coh)
         !---~---
         !   The start's matrix and factorisation are kept for the error filter: the two systems are
         ! exchanged, and the iterates are evaluated into the other one, every entry an evaluation
         ! sets written afresh (water_derivs).
         !---~---
         if (it == 1_ik) call arrowhead_swap(water%sys, water%sys_start)
         !--- An eliminated or detached node's own solve, not the linear step, gives its unknown.
         step_soil = merge(0.0_wp, step_soil, fast .or. cut)
         step_free = step_soil
         call chop_at_kinks(profile, drive, tau_soil, step_soil)
         chopped = any(step_soil /= step_free)
         lam_max = step_limit(profile, drive%porous, tau_soil, step_soil)
         if (lam_max < 1.0_wp) call tally(counts, SC_WATER_STEP_LIMITED)
         !---~---
         !   Each cohort's step is the step's prediction of its stores, its own solve's start: kept
         ! inside its curves by its own bound, the core's step not shortened for it.
         !---~---
         do i = 1_ik, water%ncoh
            lam_coh(i) = cohort_step_limit(tau_coh(:, i), step_coh(:, i))
         end do
         lam = lam_max
         taken = .false.
         merit_best = huge(1.0_wp)
         lam_best = 0.0_wp
         do ib = 1_ik, BACKTRACK_MAX + BACKTRACK_DEEP
            call trial(lam, .true.)
            if (ib == 1_ik) then
               call count_evaluation(counts, SC_WATER_EVAL_NEWTON, profile, drive, water%nsoil)
               worst_at_full = merge(worst_at_try, 0_ik, merit_try == merit_try)
            else
               call count_evaluation(counts, SC_WATER_EVAL_BACKTRACK, profile, drive, water%nsoil)
            end if
            if (ib == 2_ik) call count_backtrack()
            if (merit_try == merit_try) then
               if (ib <= BACKTRACK_MAX) then
                  if (sufficient_decrease(merit_try, merit, lam)) then
                     taken = .true.
                     exit
                  end if
                  !---~---
                  !   A step chopped at a kink is not Newton's, and the decrease Armijo's test
                  ! expects of Newton's it cannot give: landing a node on a kink a hair away moves
                  ! the merit by a hair. It is taken if the merit does not grow, so the next step
                  ! may cross.
                  !---~---
                  if (chopped .and. merit_try <= merit) then
                     taken = .true.
                     exit
                  end if
                  if (merit_try < merit_best) then
                     merit_best = merit_try
                     lam_best   = lam
                  end if
               else if (merit_try < merit) then
                  taken = .true.
                  exit
               end if
            end if
            if (ib == BACKTRACK_MAX .and. merit_best < merit) exit
            lam = 0.5_wp * lam
         end do
         !---~---
         !   No trial met Armijo's test: the one of them that lowered the merit most is taken, else
         ! the first shorter one that lowers it at all, the merit falling along Newton's direction
         ! for every short enough step where the balances are smooth; if none does, Newton stops
         ! here, unconverged, rather than take a step that raises it.
         !---~---
         if (.not. taken) then
            if (.not. (merit_best < merit)) then
               n_search = n_search + 1_ik
               if (i_sol == i_try) then
                  call trial(0.0_wp, .false.)   ! the iterate's evaluation back in its slot, as it was
                  call count_evaluation(counts, SC_WATER_EVAL_BACKTRACK, profile, drive, water%nsoil)
               end if
               return
            end if
            call trial(lam_best, .true.)
            call count_evaluation(counts, SC_WATER_EVAL_BACKTRACK, profile, drive, water%nsoil)
         end if
         tau_soil = try_soil
         tau_coh = try_coh
         res_soil = res2_soil
         res_coh = res2_coh
         merit = merit_try
         worst = worst_try
         worst_at = worst_at_try
         i_sol = i_try
      end do
      !---~---
      !   The error estimate solves with the first iteration's factorisation, at the start, and
      ! the last one's, one Newton step behind the solution, not a fresh one at it: its filter
      ! needs the stiff exchanges' scale, not the exact matrix, and a factorisation per sub-step
      ! is saved.
      !---~---
      converged = worst <= 1.0_wp

   contains

      !---~---
      !   A Newton step whose full length failed the line search, and the store behind it: the one
      ! whose balance was the worst at that full-length trial (worst_at_full, as water_residual
      ! numbers the stores), by kind -- the pond, a porous layer, a soil layer, a cohort's wood or
      ! leaves.
      !---~---
      subroutine count_backtrack()
         integer(ik) :: at
         if (.not. present(counts)) return
         call tally(counts, SC_WATER_BACKTRACK)
         at = worst_at_full
         if (at < 1_ik) return
         if (at == POND) then
            call tally(counts, SC_BACKTRACK_POND)
         else if (at <= 1_ik + drive%porous%n) then
            call tally(counts, SC_BACKTRACK_POROUS)
         else if (at <= water%nsoil) then
            call tally(counts, SC_BACKTRACK_SOIL)
         else if (mod(at - water%nsoil - 1_ik, COHORT_STORES) + 1_ik == WOOD) then
            call tally(counts, SC_BACKTRACK_WOOD)
         else
            call tally(counts, SC_BACKTRACK_LEAF)
         end if
      end subroutine count_backtrack

      !---~---
      !   The network at share of the Newton step: its residuals and their measures. Each cohort
      ! starts from the step's prediction of its stores, at most its own bound's share (lam_coh),
      ! and is balanced there unless balanced is false.
      !---~---
      subroutine trial(share, balanced)
         real(wp), intent(in) :: share
         logical,  intent(in) :: balanced
         integer(ik) :: j
         try_soil = tau_soil + share * step_soil
         do j = 1_ik, water%ncoh
            try_coh(:, j) = tau_coh(:, j) + min(share, lam_coh(j)) * step_coh(:, j)
         end do
         call evaluate(try_soil, try_coh, i_try, balanced)
         call water_residual(water%state, h, water%ev(i_try), atol, scale_soil, scale_coh, res2_soil,             &
                             res2_coh, merit_try, worst_try, worst_at_try, cut)
      end subroutine trial

      !---~---
      !   The network at an iterate: each detached node's unknown from its own balance (solve_node)
      ! and each block of eliminated nodes' from their balances together (solve_block), the others'
      ! held; then the core's flows, each cohort solved to its own balance at them (solve_cohort,
      ! unless balanced is false: the iterate's cohorts as they are), its unknowns returned in tc,
      ! and its uptake out of the core; every store's flows and the Jacobian, the detached nodes'
      ! faces cut.
      !---~---
      subroutine evaluate(ts, tc, i_ev, balanced)
         real(wp),    intent(inout) :: ts(:), tc(:,:)
         integer(ik), intent(in)    :: i_ev
         logical,     intent(in)    :: balanced
         real(wp)    :: link(profile%n_active)
         integer(ik) :: j, n_steps, n_evals
         logical     :: solved
         call solve_own_balances(ts, tc)
         if (.not. balanced) then
            call water_derivs(static, profile, soil, hyd, drive, ts, tc, water%ev(i_ev), water%sys, .true., cut,   &
                              water%face_head)
            return
         end if
         call core_derivs(profile, soil, drive, ts, cut, water%ev(i_ev), water%sys, .true., water%face_head)
         n_coh_steps    = 0_ik
         n_coh_evals    = 0_ik
         n_coh_unsolved = 0_ik
         do j = 1_ik, water%ncoh
            call solve_cohort(static, profile, hyd, drive, j, cut, water%state%water_coh(:, j), h, tol_coh(:, j),   &
                              tc(:, j), water%ev(i_ev), water%sys, link, n_steps, n_evals, solved)
            call cohort_into_core(static, profile, drive, j, cut, link, water%ev(i_ev), water%sys, .true.)
            n_coh_steps = n_coh_steps + n_steps
            n_coh_evals = n_coh_evals + n_evals
            if (.not. solved) n_coh_unsolved = n_coh_unsolved + 1_ik
         end do
         !--- Counted once per evaluation, out of the cohorts' loop.
         call tally(counts, SC_COHORT_SOLVE, water%ncoh)
         call tally(counts, SC_COHORT_NEWTON, n_coh_steps)
         call tally(counts, SC_COHORT_EVAL, n_coh_evals)
         call tally(counts, SC_COHORT_UNSOLVED, n_coh_unsolved)
      end subroutine evaluate

      !---~---
      !   evaluate's first part: each detached node's own solve and each block of eliminated nodes',
      ! the others held. Only a soil layer's own balance reads the woods' potentials (its roots'
      ! uptake), not the pond's or a porous layer's, so they are found only where one is solved.
      !---~---
      subroutine solve_own_balances(ts, tc)
         real(wp),    intent(inout) :: ts(:)
         real(wp),    intent(in)    :: tc(:,:)
         real(wp)    :: psi_wood(water%ncoh), node_tol(water%nsoil)
         integer(ik) :: c, c2
         logical     :: solved, swept
         if (any(fast) .or. any(cut)) then
            c = 2_ik + drive%porous%n                ! the top soil layer
            if (any(fast(c:)) .or. any(cut(c:))) call wood_potentials(static, hyd, tc, psi_wood)
            node_tol = NODE_SOLVE_SHARE * NEWTON_TOL * atol * scale_soil / h
            c = 1_ik
            do while (c <= water%nsoil)
               if (cut(c)) then
                  call solve_node(static, profile, soil, drive, c, ts, water%state%water_soil(c), h, node_tol(c),   &
                                  cut, psi_wood, solved, face_head=water%face_head)
                  call tally(counts, SC_WATER_NODE_SOLVE)
                  if (.not. solved) n_unsolved = n_unsolved + 1_ik
                  c = c + 1_ik
               else if (fast(c)) then
                  c2 = c
                  do while (c2 < water%nsoil)
                     if (.not. fast(c2 + 1_ik)) exit
                     c2 = c2 + 1_ik
                  end do
                  call solve_block(static, profile, soil, drive, c, c2, ts, water%state%water_soil, h, node_tol,    &
                                   cut, psi_wood, solved, swept, water%face_head)
                  call tally(counts, SC_WATER_BLOCK_SOLVE)
                  if (.not. solved) n_unsolved = n_unsolved + 1_ik
                  if (swept) n_sweep = n_sweep + 1_ik
                  c = c2 + 1_ik
               else
                  c = c + 1_ik
               end if
            end do
         end if
      end subroutine solve_own_balances

   end subroutine water_newton_substep

   !---~---
   !   The fast core nodes at a sub-step's start (docs/science/soil_plant_water.md §3, "Node
   ! classes"): a node's storage S = |dW/dtau| over the flow part of its Jacobian column, L, the sum
   ! of how far its unknown moves every balance, is the time it takes to relax to its neighbours,
   ! whatever the unknown's scale. Below FAST_SHARE of the sub-step, with a link the solve can see
   ! (seen_links, as inert_groups reads them), its storage is under the Newton tolerance's share of
   ! its flows, and it is eliminated. So is a node whose net outflow at the start would empty it
   ! within the sub-step, its relaxation time taken as nil: its storage there, a trace pond's over
   ! its depression, says nothing of the empty store it becomes, which a Newton step linearised at
   ! the start would carry past the head where its face meets the node below. So, too, is a node
   ! that starts on a corner of its curve (on_curve_corner): a Newton step linearised there holds
   ! one side of the corner only, its own bracketed solve both. Of a run of adjacent fast nodes,
   ! those that relax at once are eliminated together, as blocks (fast_blocks). A node eliminated
   ! at the last accepted sub-step (was_fast) stays so until its time scale passes
   ! CLASS_HYSTERESIS times the threshold, and its link is seen at a CLASS_HYSTERESIS-th of the
   ! tolerance (seen_links).
   !---~---
   pure subroutine classify_fast(drive, tau_soil, sys, ev, h, tol, scale_soil, was_fast, fast, t_relax, at_once)
      type(water_drive_t),      intent(in)  :: drive
      real(wp),                 intent(in)  :: tau_soil(:)
      type(arrowhead_system_t), intent(in)  :: sys
      type(water_tend_t),       intent(in)  :: ev
      real(wp),                 intent(in)  :: h, tol, scale_soil(:)
      logical,                  intent(in)  :: was_fast(:)
      logical,                  intent(out) :: fast(:)
      real(wp),                 intent(out) :: t_relax(:)   ! [s] each node's time to relax to its neighbours
      logical,                  intent(out) :: at_once(:)   ! it holds no water where it starts, or starts on a corner
      real(wp)    :: big_l
      integer(ik) :: c, i, ib
      logical     :: seen(sys%nc), linked
      call seen_links(ev, tol, scale_soil, 1.0_wp / face_hysteresis(was_fast(1:sys%nc)), seen)
      do c = 1_ik, sys%nc
         big_l = 0.0_wp
         do i = 1_ik, sys%nc
            big_l = big_l + abs(sys%a(i, c))
         end do
         do ib = 1_ik, sys%nb
            big_l = big_l + abs(sys%c(c, ib))
         end do
         linked = seen(c) .or. ev%root_link(c) >= tol * scale_soil(c) / hysteresis(was_fast(c))
         if (c > 1_ik) linked = linked .or. seen(c - 1_ik)
         t_relax(c) = abs(ev%dwater_soil(c)) / max(big_l, tiny_num)
         at_once(c) = ev%dwater_soil(c) == 0.0_wp
         if (c > 1_ik .and. c <= 1_ik + drive%porous%n) then
            at_once(c) = at_once(c) .or. on_curve_corner(drive%porous%ice(c - 1_ik), tau_soil(c))
         else if (c > 1_ik + drive%porous%n) then
            at_once(c) = at_once(c) .or. on_curve_corner(drive%ice(c - 1_ik - drive%porous%n), tau_soil(c))
         end if
         !--- So does one that empties within the sub-step.
         if (at_once(c) .or. -h * ev%inflow_soil(c) > ev%water_soil(c)) t_relax(c) = 0.0_wp
         fast(c) = linked .and. t_relax(c) < FAST_SHARE * h * hysteresis(was_fast(c))
      end do
   end subroutine classify_fast

   !--- [-] The factor by which a class's threshold moves for a node that held the class (CLASS_HYSTERESIS), else 1.
   elemental real(wp) function hysteresis(held) result(f)
      logical, intent(in) :: held
      f = merge(CLASS_HYSTERESIS, 1.0_wp, held)
   end function hysteresis

   !--- [-] Each face's hysteresis (hysteresis): face c's when either of its nodes, c and c + 1, held the class.
   pure function face_hysteresis(held) result(f)
      logical, intent(in) :: held(:)
      real(wp) :: f(size(held))
      integer(ik) :: c
      do c = 1_ik, size(held, kind=ik)
         f(c) = hysteresis(held(c))
         if (c < size(held, kind=ik)) f(c) = hysteresis(held(c) .or. held(c + 1_ik))
      end do
   end function face_hysteresis

   !---~---
   !   The blocks of eliminated nodes (docs/science/soil_plant_water.md §3, "Node classes"). In a
   ! run of adjacent fast nodes, the members that relax at once (at_once, from classify_fast: their
   ! curve holds no water where they start, as an empty pond's or a frozen layer's whose pores ice
   ! and liquid fill, below zero head; or they start on a corner of their curve, on_curve_corner)
   ! stay eliminated, adjacent ones together as one block (solve_block): no Newton row of their own
   ! could hold them. The other members leave the run for the Newton, whose rows hold them; a run of
   ! such members alone keeps its fastest one eliminated (a node that empties within the sub-step
   ! first), so no eliminated node is solved against a neighbour held that moves as fast. A pond on
   ! top of a run that relaxes at once (an empty pond) passes its water through: the run below it is
   ! classed as if it were not there, and the pond stays eliminated, in one block with the node
   ! below it if that node stays eliminated too (solve_block's pond searches).
   !---~---
   pure subroutine fast_blocks(t_relax, at_once, fast)
      real(wp),                 intent(in)    :: t_relax(:)
      logical,                  intent(in)    :: at_once(:)
      logical,                  intent(inout) :: fast(:)
      integer(ik) :: c1, c2, nc, k
      nc = size(fast, kind=ik)
      c1 = 1_ik
      do while (c1 <= nc)
         if (.not. fast(c1)) then
            c1 = c1 + 1_ik
            cycle
         end if
         c2 = c1
         do while (c2 < nc)
            if (.not. fast(c2 + 1_ik)) exit
            c2 = c2 + 1_ik
         end do
         k = c1
         if (c1 == POND .and. at_once(c1)) k = c1 + 1_ik
         if (c2 > k) then
            if (any(at_once(k:c2))) then
               fast(k:c2) = at_once(k:c2)
            else
               fast(k:c2) = .false.
               fast(k - 1_ik + minloc(t_relax(k:c2), dim=1, kind=ik)) = .true.
            end if
         end if
         c1 = c2 + 1_ik
      end do
   end subroutine fast_blocks

   !---~---
   !   The chain's faces the solve can see: face c, joining nodes c and c + 1, is seen when a whole
   ! unit of either end's unknown moves either end's balance by the convergence tolerance (each
   ! weighed as water_residual weighs that balance), from its slopes whether or not it is cut, the
   ! tolerance moved by each face's factor (the classes' hysteresis).
   !---~---
   pure subroutine seen_links(ev, tol, scale_soil, factor, seen)
      type(water_tend_t), intent(in)  :: ev
      real(wp),           intent(in)  :: tol, scale_soil(:)
      real(wp),           intent(in)  :: factor(:)   ! (nc) [-] face c's tolerance over the convergence tolerance
      logical,            intent(out) :: seen(:)
      integer(ik) :: c, nc
      nc = size(seen, kind=ik)
      do c = 1_ik, nc - 1_ik
         seen(c) = max(abs(ev%face_dqa(c)), abs(ev%face_dqb(c)))                                               &
                   >= tol * min(scale_soil(c), scale_soil(c + 1_ik)) * factor(c)
      end do
      seen(nc) = .false.
   end subroutine seen_links

   !---~---
   !   The inert core nodes (docs/science/soil_plant_water.md §3, "Node classes"): the graph of the
   ! links the solve can see, each weighed as water_residual weighs a balance (a link is seen
   ! when a whole unit of one end's unknown moves the other end's balance by the convergence
   ! tolerance), read from every face's and root's slopes whether or not they are cut. A connected
   ! group none of whose members holds storage the solve can see, with no link it can see to a
   ! node outside it or to a cohort, is detached as one unit. Its matrix would be singular, or so
   ! close to it that a step sends its unknowns off by kilometres: an empty pond on sealed frozen
   ! ground, a frozen layer whose pores are full, and those with frozen porous layers between. A
   ! node detached before (was_cut) rejoins only once its storage or a link out is
   ! CLASS_HYSTERESIS times what the solve can see. A node held out for the rest of the step
   ! (held_out) is outside the network: its faces carry nothing, so they join no group, and its
   ! storage makes none active; a node whose only link was to it, an empty pond over a layer held
   ! out, is a group of its own, and detached if it holds nothing.
   !---~---
   pure subroutine inert_groups(ev, h, tol, scale_soil, was_cut, held_out, cut)
      type(water_tend_t), intent(in)  :: ev
      real(wp),           intent(in)  :: h, tol, scale_soil(:)
      logical,            intent(in)  :: was_cut(:)
      logical,            intent(in)  :: held_out(:)   ! the nodes held out for the rest of the step
      logical,            intent(out) :: cut(:)
      integer(ik) :: nc, c, first
      logical     :: seen_link(size(cut)), active
      real(wp)    :: seen_at
      nc = size(cut, kind=ik)
      call seen_links(ev, tol, scale_soil, face_hysteresis(was_cut(1:nc)), seen_link)
      do c = 1_ik, nc - 1_ik
         if (held_out(c) .or. held_out(c + 1_ik)) seen_link(c) = .false.
      end do
      cut = .false.
      !--- The chain's groups: runs of nodes joined by seen faces.
      first = 1_ik
      active = .false.
      do c = 1_ik, nc
         seen_at = tol * scale_soil(c) * hysteresis(was_cut(c))
         if (.not. held_out(c) .and. (abs(ev%dwater_soil(c)) / h >= seen_at .or. ev%root_link(c) >= seen_at))      &
            active = .true.
         if (.not. seen_link(c)) then
            if (.not. active) cut(first:c) = .true.
            first  = c + 1_ik
            active = .false.
         end if
      end do
   end subroutine inert_groups

   !--- A detached node's row and column cleared and its diagonal set, so the rest solve without it.
   pure subroutine detach_rows(sys, cut, h, scale_soil)
      type(arrowhead_system_t), intent(inout) :: sys
      logical,                  intent(in)    :: cut(:)
      real(wp),                 intent(in)    :: h, scale_soil(:)
      integer(ik) :: c
      do c = 1_ik, sys%nc
         if (.not. cut(c)) cycle
         sys%a(c, :) = 0.0_wp
         sys%a(:, c) = 0.0_wp
         sys%b(c, :) = 0.0_wp
         sys%c(c, :) = 0.0_wp
         sys%a(c, c) = scale_soil(c) / h
      end do
   end subroutine detach_rows

   !---~---
   !   solve_node -- core node c's unknown from its own balance (node_balance), every other store
   ! held, by a bracketed root search. The balance rises with the unknown (more water held, more
   ! flowing out), so the root lies on the side its sign points to: the search steps out that way
   ! from the current unknown, each step four times the last, Newton's at first (geometric towards
   ! zero on the dry side, the unknown being a saturation that may span many decades), so of
   ! several roots the nearest is taken. In the bracket it takes Newton's step where that lands
   ! inside and the last one at least halved the residual, else the Illinois method's point
   ! (ed_numerics), which closes in from both ends; it halves a bracket that has not halved over
   ! two points (a balance flat on one side, as an empty pond's over a dry litter, holds the
   ! Illinois point at that side), geometrically where the bracket spans decades. It is solved
   ! when the residual is within tol [kg/m2/s], far inside Newton's, or when the bracket has
   ! closed to round-off of the unknown with the residual within Newton's tolerance, the best the
   ! arithmetic gives; solved says whether it was, the unknown left at the best point found
   ! either way.
   !   The pond's own balance is first solved by Newton (pond_newton). Below zero head an empty
   ! pond holds no water and its face follows its line (kirchhoff_face), so its balance is a line
   ! in its head: from a point there, Newton's step lands on its root where that lies below zero
   ! as well, and the pond is solved without another evaluation. A filling pond's balance is
   ! smooth, rising and convex, so Newton kept in a bracket (ed_numerics' newton_bracket_t)
   ! converges from either side; the search above takes over if it has not in POND_NEWTON_MAX
   ! steps or the balance stops rising.
   !   For a block topped by an empty pond (solve_block) the search runs on the node under the pond,
   ! c, with the stores around it solved inside every evaluation, c held: the pond (w0_pond,
   ! tol_pond), and the block's nodes below c down to c_last (w0_all, tol_all) as their own block.
   ! The balance searched is then the sum of the pond's and c's, and its slope c's own with the
   ! pond's and the node below's folded in (the Schur complement). A point whose inner solves are
   ! within their tols ranks above any whose are not, so the best point is always a solved one
   ! when there is one, and is where every store is left.
   !---~---
   recursive subroutine solve_node(static, profile, soil, drive, c, ts, w0, h, tol, cut, psi_wood, solved,     &
                                   w0_pond, tol_pond, c_last, w0_all, tol_all, swept, face_head)
      type(fast_static_state_t), intent(in)    :: static
      type(soil_profile_t),      intent(in)    :: profile
      type(soil_params_t),       intent(in)    :: soil
      type(water_drive_t),       intent(in)    :: drive
      integer(ik),               intent(in)    :: c
      real(wp),                  intent(inout) :: ts(:)
      real(wp),                  intent(in)    :: w0, h, tol
      logical,                   intent(in)    :: cut(:)        ! (nsoil) the detached nodes
      real(wp),                  intent(in)    :: psi_wood(:)
      logical,                   intent(out)   :: solved
      real(wp),    optional,     intent(in)    :: w0_pond, tol_pond       ! [kg/m2], [kg/m2/s] the pond's
      integer(ik), optional,     intent(in)    :: c_last                  ! the block's last node
      real(wp),    optional,     intent(in)    :: w0_all(:), tol_all(:)   ! (nsoil) as solve_block's
      logical,     optional,     intent(out)   :: swept                   ! the nodes below were swept
      real(wp),    optional,     intent(inout) :: face_head(:)            ! (nsoil) [m] (node_balance)
      type(root_bracket_t) :: br
      real(wp)    :: x, r, dr, x_new, dx, x_best, r_best, dr_best, r_last, width, p_best
      real(wp)    :: ts_best(size(ts))                                    ! every unknown at the best point
      integer(ik) :: it, stalled
      logical     :: bracketed, newton_ok, with_pond, with_rest
      logical     :: inner_best                                           ! the best point's inner solves done
      with_pond = present(w0_pond)
      with_rest = present(c_last)
      if (present(swept)) swept = .false.
      if (with_rest) with_rest = c_last > c
      x = ts(c)
      x_best = x
      p_best = ts(POND)
      ts_best = ts
      inner_best = .false.
      r_best = huge(1.0_wp)
      dr_best = 0.0_wp
      call balance_at(x, r, dr)
      if (solved) return
      if (c == POND) then
         call pond_newton()
         if (solved) return
         x  = x_best
         r  = r_best
         dr = dr_best
      end if
      !--- Step out towards the root until the residual changes sign.
      br%a = x
      br%fa = r
      bracketed = .false.
      dx = -sign(NODE_STEP_MIN * max(abs(x), 1.0_wp), r)
      if (dr > 0.0_wp) then
         if (abs(r / dr) > abs(dx)) dx = -r / dr
      end if
      do it = 1_ik, NODE_BRACKET_MAX
         x_new = x + dx
         if (c /= POND) x_new = max(x_new, NODE_DRY_SHARE * x, SOIL_TAU_FLOOR)
         if (x_new == x) exit                           ! at the dry floor, the residual still of one sign
         x = x_new
         call balance_at(x, r, dr)
         if (solved) then
            ts(c) = x
            return
         end if
         if (r * br%fa < 0.0_wp) then
            bracketed = .true.
            exit
         end if
         br%a  = x
         br%fa = r
         dx = NODE_STEP_GROWTH * dx
      end do
      if (.not. bracketed) then
         ts(c) = x_best
         if (with_pond) ts(POND) = p_best
         if (with_rest) ts = ts_best
         return
      end if
      !--- The bracket's ends in order, a < b.
      br%b  = x
      br%fb = r
      if (br%a > br%b) then
         x_new = br%a
         br%a  = br%b
         br%b  = x_new
         x_new = br%fa
         br%fa = br%fb
         br%fb = x_new
      end if
      br%kept = 0_ik
      x  = x_best
      r  = r_best
      dr = dr_best
      newton_ok = .true.
      width = br%b - br%a
      stalled = 0_ik
      do it = 1_ik, NODE_SOLVE_MAX
         if (c /= POND .and. br%a > 0.0_wp .and. br%b > NODE_SPREAD_MAX * br%a) then
            x_new = sqrt(br%a * br%b)
         else if (stalled >= 2_ik) then
            x_new = 0.5_wp * (br%a + br%b)
         else
            x_new = regula_falsi_point(br)
            if (newton_ok .and. dr > 0.0_wp) then
               if (x - r / dr > br%a .and. x - r / dr < br%b) x_new = x - r / dr
            end if
         end if
         r_last = abs(r)
         x = x_new
         call balance_at(x, r, dr)
         if (solved) exit
         call illinois_narrow(br, x, r)
         newton_ok = abs(r) <= 0.5_wp * r_last
         !--- A bracket that has not halved over two points is halved outright at the third.
         if (br%b - br%a > 0.5_wp * width) then
            stalled = stalled + 1_ik
         else
            stalled = 0_ik
            width   = br%b - br%a
         end if
         !---~---
         !   Closed to round-off: the best the arithmetic gives, solved if within Newton's own
         ! tolerance (tol is NODE_SOLVE_SHARE of it), else the balance jumps there.
         !---~---
         if (br%b - br%a <= NODE_ROUNDOFF * epsilon(1.0_wp) * max(abs(br%a), abs(br%b))) then
            solved = abs(r_best) * NODE_SOLVE_SHARE <= tol
            exit
         end if
      end do
      ts(c) = x_best
      if (with_pond) ts(POND) = p_best
      if (with_rest) ts = ts_best
   contains
      !--- The pond's balance by Newton from x, where it stands at r with slope dr: solved, or the search's to do.
      subroutine pond_newton()
         type(newton_bracket_t) :: s
         integer(ik) :: k
         s = newton_bracket_t()
         do k = 1_ik, POND_NEWTON_MAX
            if (.not. (dr > 0.0_wp)) return
            if (x <= 0.0_wp .and. x - r / dr <= 0.0_wp) then
               x = x - r / dr                           ! the line's root: the balance there is zero to round-off
               ts(c)   = x
               x_best  = x
               r_best  = 0.0_wp
               dr_best = dr
               solved  = .true.
               return
            end if
            call newton_in_bracket(s, x, r, dr)
            call balance_at(x, r, dr)
            if (solved) return
         end do
      end subroutine pond_newton

      !---~---
      !   The balance at xx, its slope, and the best point so far; solved once it is within tol and
      ! the inner solves within theirs. With the stores around c solved inside: the nodes below
      ! first, then the pond, each with c at xx.
      !---~---
      subroutine balance_at(xx, rr, drr)
         real(wp), intent(in)  :: xx
         real(wp), intent(out) :: rr, drr
         real(wp) :: rp, drp, drp_up, drp_down, dr_up, dr_down, rb, drb, drb_up, drb_down
         logical  :: pond_ok, rest_ok, rest_swept, better
         ts(c) = xx
         pond_ok = .true.
         rest_ok = .true.
         if (with_rest) then
            if (c_last == c + 1_ik) then
               call solve_node(static, profile, soil, drive, c + 1_ik, ts, w0_all(c + 1_ik), h, tol_all(c + 1_ik), &
                               cut, psi_wood, rest_ok, face_head=face_head)
            else
               call solve_block(static, profile, soil, drive, c + 1_ik, c_last, ts, w0_all, h, tol_all, cut,       &
                                psi_wood, rest_ok, rest_swept, face_head)
               if (rest_swept .and. present(swept)) swept = .true.
            end if
         end if
         if (with_pond) then
            call solve_node(static, profile, soil, drive, POND, ts, w0_pond, h, tol_pond, cut, psi_wood, pond_ok,  &
                            face_head=face_head)
            call node_balance(static, profile, soil, drive, POND, ts, w0_pond, h, cut, psi_wood, rp, drp,       &
                              drp_up, drp_down, face_head)
            call node_balance(static, profile, soil, drive, c, ts, w0, h, cut, psi_wood, rr, drr, dr_up, dr_down,  &
                              face_head)
            pond_ok = abs(rp) <= tol_pond
            rr = rr + rp
            if (drp > 0.0_wp) drr = drr - dr_up * drp_down / drp
         else
            call node_balance(static, profile, soil, drive, c, ts, w0, h, cut, psi_wood, rr, drr, dr_up, dr_down,  &
                              face_head)
         end if
         if (with_rest) then
            call node_balance(static, profile, soil, drive, c + 1_ik, ts, w0_all(c + 1_ik), h, cut, psi_wood, rb,   &
                              drb, drb_up, drb_down, face_head)
            if (drb > 0.0_wp) drr = drr - dr_down * drb_up / drb
         end if
         if (with_rest) then
            better = (pond_ok .and. rest_ok .and. .not. inner_best) .or.                                       &
                     (((pond_ok .and. rest_ok) .eqv. inner_best) .and. abs(rr) < abs(r_best))
         else
            better = abs(rr) < abs(r_best)
         end if
         if (better) then
            x_best  = xx
            r_best  = rr
            dr_best = drr
            p_best  = ts(POND)
            if (with_rest) then
               ts_best = ts
               inner_best = pond_ok .and. rest_ok
            end if
         end if
         solved = abs(rr) <= tol .and. pond_ok .and. rest_ok
      end subroutine balance_at
   end subroutine solve_node

   !---~---
   !   solve_block -- the unknowns of a block of adjacent eliminated core nodes, c1 to c2, from their
   ! own balances solved together, the nodes outside held: Newton on the block's tridiagonal
   ! Jacobian (node_balance's slopes to the nodes above and below; thomas_solve), each step kept
   ! inside every node's curve as Newton's own steps are (node_step_limit) and backtracked until
   ! the block's merit, the sum of its squared imbalances each over its tol, falls by Armijo's
   ! test. Where Newton stalls, a sweep of each node's own bracketed solve (solve_node), down the
   ! block and back up, moves it on, and Newton resumes from there (swept). A single node is
   ! solve_node's alone. solved says whether every balance is within its tol.
   !   A block topped by the pond, which then holds no water (fast_blocks), is one bracketed search
   ! on the node under the pond (solve_node), with the pond and the block's nodes below solved
   ! inside every evaluation. The pond's face onto a thin node is far stiffer than that node's
   ! storage, and the pond's potential is linear in its unknown where the node's is not: in one
   ! Newton the two locked heads part by the curvature of the node's curve at any step that moves
   ! them, and the merit grows at every step the line search tries. A bracketed search cannot
   ! fail that way: the pair's balance rises with the node's unknown, so the root stays bracketed
   ! whatever the curvature. The pair's sum within half the node's tol, and the pond's within half
   ! that, leave each balance within its own.
   !---~---
   recursive subroutine solve_block(static, profile, soil, drive, c1, c2, ts, w0, h, tol, cut, psi_wood, solved, &
                                    swept, face_head)
      type(fast_static_state_t), intent(in)    :: static
      type(soil_profile_t),      intent(in)    :: profile
      type(soil_params_t),       intent(in)    :: soil
      type(water_drive_t),       intent(in)    :: drive
      integer(ik),               intent(in)    :: c1, c2
      real(wp),                  intent(inout) :: ts(:)
      real(wp),                  intent(in)    :: w0(:), h, tol(:)   ! (nsoil) each node's start water; [s]; [kg/m2/s]
      logical,                   intent(in)    :: cut(:)
      real(wp),                  intent(in)    :: psi_wood(:)
      logical,                   intent(out)   :: solved, swept
      real(wp),    optional,     intent(inout) :: face_head(:)   ! (nsoil) [m] (node_balance)
      real(wp)    :: r(c2 - c1 + 1_ik), lo(c2 - c1 + 1_ik), di(c2 - c1 + 1_ik), up(c2 - c1 + 1_ik)
      real(wp)    :: dx(c2 - c1 + 1_ik), x(c2 - c1 + 1_ik), merit, merit_try, lam
      integer(ik) :: n, it, ib, j, c
      logical     :: taken, one, singular
      n = c2 - c1 + 1_ik
      swept = .false.
      if (n == 1_ik) then
         call solve_node(static, profile, soil, drive, c1, ts, w0(c1), h, tol(c1), cut, psi_wood, solved,           &
                         face_head=face_head)
         return
      end if
      !--- The pond and one node: the search on the node, the pond solved inside it.
      if (c1 == POND .and. n == 2_ik) then
         call solve_node(static, profile, soil, drive, c2, ts, w0(c2), h, 0.5_wp * tol(c2), cut, psi_wood, solved, &
                         w0(c1), min(tol(c1), 0.5_wp * tol(c2)), face_head=face_head)
         return
      end if
      !--- The pond and two or more nodes: the nodes below the one under the pond solved inside too.
      if (c1 == POND) then
         call solve_node(static, profile, soil, drive, c1 + 1_ik, ts, w0(c1 + 1_ik), h, 0.5_wp * tol(c1 + 1_ik), &
                         cut, psi_wood, solved, w0(c1), min(tol(c1), 0.5_wp * tol(c1 + 1_ik)), c2, w0, tol, swept,  &
                         face_head)
         return
      end if
      call block_balance(r, lo, di, up, merit, solved)
      do it = 1_ik, BLOCK_NEWTON_MAX
         if (solved) return
         taken = .false.
         if (merit == merit) then
            call thomas_solve(lo, di, up, -r, dx, n, singular)
            if (.not. singular .and. all(is_finite(dx))) then
               lam = 1.0_wp
               do j = 1_ik, n
                  call node_step_limit(profile, drive%porous, c1 + j - 1_ik, ts(c1 + j - 1_ik), dx(j), lam)
               end do
               x = ts(c1:c2)
               do ib = 1_ik, BACKTRACK_MAX
                  ts(c1:c2) = x + lam * dx
                  call block_balance(r, lo, di, up, merit_try, solved)
                  if (merit_try == merit_try) then
                     if (sufficient_decrease(merit_try, merit, lam)) then
                        taken = .true.
                        exit
                     end if
                  end if
                  lam = 0.5_wp * lam
               end do
               if (.not. taken) ts(c1:c2) = x
            end if
         end if
         if (taken) then
            merit = merit_try
         else
            !---~---
            !   Newton stalled: one sweep of each node's own solve, down the block and back up, and
            ! Newton again from there.
            !---~---
            swept = .true.
            do j = 1_ik, 2_ik * n
               c = merge(c1 + j - 1_ik, c2 - (j - n) + 1_ik, j <= n)
               call solve_node(static, profile, soil, drive, c, ts, w0(c), h, tol(c), cut, psi_wood, one,           &
                               face_head=face_head)
            end do
            call block_balance(r, lo, di, up, merit, solved)
         end if
      end do
   contains
      !---~---
      !   The block's balances at ts and their slopes in their own and their block neighbours'
      ! unknowns (the Jacobian's sub-, main and super-diagonal), the merit over them, and whether
      ! every balance of the block is within its tol.
      !---~---
      subroutine block_balance(rr, a, b, cc, merit_out, ok)
         real(wp), intent(out) :: rr(:), a(:), b(:), cc(:), merit_out
         logical,  intent(out) :: ok
         integer(ik) :: k
         do k = 1_ik, n
            call node_balance(static, profile, soil, drive, c1 + k - 1_ik, ts, w0(c1 + k - 1_ik), h, cut, psi_wood, &
                              rr(k), b(k), a(k), cc(k), face_head)
         end do
         a(1)  = 0.0_wp
         cc(n) = 0.0_wp
         merit_out = sum((rr / tol(c1:c2)) ** 2)
         ok = all(abs(rr) <= tol(c1:c2))
         if (.not. all(is_finite(rr))) merit_out = ieee_value(merit_out, ieee_quiet_nan)
      end subroutine block_balance
   end subroutine solve_block

   !---~---
   !   Cohort i's own two balances, its wood's and its leaves', solved with the core held at ev's
   ! state (docs/science/soil_plant_water.md §3, "Cohorts"): Newton on the cohort's 2x2 block, its
   ! flows' slopes (cohort_derivs) plus its stores' storage, each step kept inside its curves as
   ! the network's own steps are (cohort_step_limit) and backtracked until the cohort's merit, the
   ! sum of its squared imbalances each over its tol, falls by Armijo's test. It stops when both
   ! balances are within their tol (solved), after COHORT_NEWTON_MAX steps, or when no step lowers
   ! the merit or the block is singular; it then keeps the best point it reached, and the network's
   ! Newton, which keeps the cohort's rows, takes up what is left. A leafless cohort's leaves and a
   ! moss's wood hold no water: their balance is their flows' alone, solved as any other. On
   ! return, tau is the cohort's unknowns, and ev's and sys's columns for it, and link, are at tau:
   ! the network's matrix folds the cohort in there (arrowhead_factor), which is the Jacobian of
   ! the core's balances with the cohort balanced. n_steps and n_evals count its Newton steps and
   ! its evaluations, the first included.
   !---~---
   subroutine solve_cohort(static, profile, hyd, drive, i, cut, w0, h, tol, tau, ev, sys, link, n_steps, n_evals,  &
                           solved)
      type(fast_static_state_t), intent(in)    :: static
      type(soil_profile_t),      intent(in)    :: profile
      type(hydraulics_table_t),  intent(in)    :: hyd
      type(water_drive_t),       intent(in)    :: drive
      integer(ik),               intent(in)    :: i
      logical,                   intent(in)    :: cut(:)      ! (nsoil) the core nodes detached from the solve
      real(wp),                  intent(in)    :: w0(:)       ! (2) [kg/m2] its stores' water at the sub-step's start
      real(wp),                  intent(in)    :: h           ! [s]
      real(wp),                  intent(in)    :: tol(:)      ! (2) [kg/m2/s] each balance's tolerance
      real(wp),                  intent(inout) :: tau(:)      ! (2) its unknowns: the start in, the solution out
      type(water_tend_t),        intent(inout) :: ev
      type(arrowhead_system_t),  intent(inout) :: sys
      real(wp),                  intent(out)   :: link(:)     ! (nsl) cohort_derivs's
      integer(ik),               intent(out)   :: n_steps, n_evals
      logical,                   intent(out)   :: solved
      real(wp)    :: r(COHORT_STORES), j11, j12, j21, j22, det, dx(COHORT_STORES), x(COHORT_STORES)
      real(wp)    :: merit, merit_try, lam
      integer(ik) :: it, ib
      logical     :: taken
      n_steps = 0_ik
      n_evals = 0_ik
      call cohort_balance(r, merit, solved)
      do it = 1_ik, COHORT_NEWTON_MAX
         if (solved .or. merit /= merit) return
         !--- The block's Newton step, in closed form.
         j11 = sys%d(WOOD, WOOD, i) + ev%dwater_coh(WOOD, i) / h
         j12 = sys%d(WOOD, LEAF, i)
         j21 = sys%d(LEAF, WOOD, i)
         j22 = sys%d(LEAF, LEAF, i) + ev%dwater_coh(LEAF, i) / h
         det = j11 * j22 - j12 * j21
         if (det == 0.0_wp .or. .not. is_finite(det)) return
         dx(WOOD) = -(j22 * r(WOOD) - j12 * r(LEAF)) / det
         dx(LEAF) = -(j11 * r(LEAF) - j21 * r(WOOD)) / det
         if (.not. all(is_finite(dx))) return
         n_steps = n_steps + 1_ik
         lam = cohort_step_limit(tau, dx)
         x = tau
         taken = .false.
         do ib = 1_ik, BACKTRACK_MAX
            tau = x + lam * dx
            call cohort_balance(r, merit_try, solved)
            if (merit_try == merit_try) then
               if (sufficient_decrease(merit_try, merit, lam)) then
                  taken = .true.
                  exit
               end if
            end if
            lam = 0.5_wp * lam
         end do
         if (.not. taken) then
            !--- No step lowered the merit: back to the point it had, its flows and slopes with it.
            tau = x
            call cohort_balance(r, merit, solved)
            return
         end if
         merit = merit_try
      end do
   contains
      !--- The cohort at tau: its flows and slopes, its balances, their merit, and whether both are within tol.
      subroutine cohort_balance(rr, merit_out, ok)
         real(wp), intent(out) :: rr(:), merit_out
         logical,  intent(out) :: ok
         integer(ik) :: j
         call cohort_derivs(static, profile, hyd, drive, i, tau, cut, ev, sys, .true., link)
         n_evals = n_evals + 1_ik
         do j = 1_ik, COHORT_STORES
            rr(j) = store_residual(ev%water_coh(j, i), w0(j), h, ev%inflow_coh(j, i))
         end do
         merit_out = sum((rr / tol) ** 2)
         ok = all(abs(rr) <= tol)
         if (.not. all(is_finite(rr))) merit_out = ieee_value(merit_out, ieee_quiet_nan)
      end subroutine cohort_balance
   end subroutine solve_cohort

   !---~---
   !   A Newton step that would carry a node across a kink of its curve's storage (curve_kinks:
   ! Campbell's air entry) lands on the kink instead, that node's step alone (Appleyard's
   ! chopping; Wang & Tchelepi 2013), which the line search takes if the merit does not grow;
   ! from the kink, the next step may cross.
   !---~---
   pure subroutine chop_at_kinks(profile, drive, tau_soil, step_soil)
      type(soil_profile_t), intent(in)    :: profile
      type(water_drive_t),  intent(in)    :: drive
      real(wp),             intent(in)    :: tau_soil(:)
      real(wp),             intent(inout) :: step_soil(:)
      integer(ik) :: c, n_porous
      n_porous = drive%porous%n
      do c = 2_ik, size(tau_soil, kind=ik)
         if (step_soil(c) == 0.0_wp) cycle
         if (c <= 1_ik + n_porous) then
            call chop(drive%porous%curve(c - 1_ik), tau_soil(c), step_soil(c))
         else
            call chop(profile%layer_curve(c - 1_ik - n_porous), tau_soil(c), step_soil(c))
         end if
      end do
   contains
      pure subroutine chop(cv, tau, d)
         type(soil_layer_curve_t), intent(in)    :: cv
         real(wp),                 intent(in)    :: tau
         real(wp),                 intent(inout) :: d
         real(wp)    :: kinks(1)
         integer(ik) :: n, i
         call curve_kinks(cv, kinks, n)
         do i = 1_ik, n
            call land(kinks(i), tau, d)
         end do
      end subroutine chop
      pure subroutine land(kink, tau, d)
         real(wp), intent(in)    :: kink, tau
         real(wp), intent(inout) :: d
         !--- On the kink already (to round-off, its scale floored near zero): the step may cross it.
         if (abs(tau - kink) <= 1.0e-12_wp * max(abs(kink), 1.0e-12_wp)) return   ! clamp-ok: scale near zero
         if ((tau - kink) * (tau + d - kink) < 0.0_wp) d = kink - tau
      end subroutine land
   end subroutine chop_at_kinks

   !--- One store's water-balance residual [kg/m2/s]: (W(tau) - W_start)/h - inflow.
   elemental real(wp) function store_residual(water, water_start, h, inflow) result(res)
      real(wp), intent(in) :: water, water_start, h, inflow
      res = (water - water_start) / h - inflow
   end function store_residual

   !---~---
   !   Every store's residual and, in the same pass, two measures of it, each store's imbalance
   ! over the sub-step against NEWTON_TOL of its absolute water tolerance: worst, below one,
   ! means the balance is solved; merit, the sum of squares, is what the line search asks to
   ! fall -- a Newton step always points down it, which is not true of the worst store alone.
   ! The soil's squares and the cohorts' are summed apart, then added. worst_at is the worst
   ! store: a core node, or nsoil + the cohort stores' column-major index. An imbalance that is not
   ! a finite number makes the merit NaN, which every caller refuses, before any bound applies.
   !---~---
   pure subroutine water_residual(state, h, ev, atol, scale_soil, scale_coh, res_soil, res_coh, merit, worst,    &
                                  worst_at, skip)
      type(water_state_t), intent(in)  :: state
      real(wp),            intent(in)  :: h, atol, scale_soil(:), scale_coh(:,:)
      type(water_tend_t),  intent(in)  :: ev
      real(wp),            intent(out) :: res_soil(:), res_coh(:,:), merit, worst
      integer(ik),         intent(out) :: worst_at
      logical, optional,   intent(in)  :: skip(:)   ! detached nodes: their water is their sources', whatever their curve
      real(wp)    :: tol, x, merit_coh
      integer(ik) :: c, i, j, nsoil
      logical     :: finite
      tol = NEWTON_TOL * atol
      merit = 0.0_wp
      worst = 0.0_wp
      worst_at = 0_ik
      finite = .true.
      nsoil = size(res_soil, kind=ik)
      do c = 1_ik, nsoil
         res_soil(c) = store_residual(ev%water_soil(c), state%water_soil(c), h, ev%inflow_soil(c))
         if (present(skip)) then
            if (skip(c)) res_soil(c) = 0.0_wp
         end if
         x = res_soil(c) * h / (tol * scale_soil(c))
         finite = finite .and. is_finite(x)
         x = sign(min(abs(x), MERIT_X_MAX), x)   ! clamp-ok: a wild trial's square stays finite, and is refused
         merit = merit + x * x
         if (abs(x) > worst) worst_at = c
         worst = max(worst, abs(x))
      end do
      merit_coh = 0.0_wp
      do i = 1_ik, size(res_coh, 2, kind=ik)
         do j = 1_ik, COHORT_STORES
            res_coh(j, i) = store_residual(ev%water_coh(j, i), state%water_coh(j, i), h, ev%inflow_coh(j, i))
            x = res_coh(j, i) * h / (tol * scale_coh(j, i))
            finite = finite .and. is_finite(x)
            x = sign(min(abs(x), MERIT_X_MAX), x)   ! clamp-ok: a wild trial's square stays finite, and is refused
            merit_coh = merit_coh + x * x
            if (abs(x) > worst) worst_at = nsoil + COHORT_STORES * (i - 1_ik) + j
            worst = max(worst, abs(x))
         end do
      end do
      merit = merit + merit_coh
      if (.not. finite) merit = ieee_value(merit, ieee_quiet_nan)
   end subroutine water_residual

   !---~---
   !   The largest share of a Newton step every core node can take: no porous or soil layer is
   ! driven more than STEP_MAX_SHARE of the way to empty, and none on the dry side moves its
   ! saturation by more than STEP_MAX_DRY. A wet porous or soil layer's unknown is its potential,
   ! so only the first applies to it: it keeps a step that would carry it past the branch point
   ! and below empty inside the curve. The pond's head is not bounded. The cohorts' stores are
   ! held to the same rules by their own bound (cohort_step_limit), not this one.
   !---~---
   pure real(wp) function step_limit(profile, porous, tau_soil, step_soil) result(lam)
      type(soil_profile_t),  intent(in) :: profile
      type(water_porous_t),  intent(in) :: porous
      real(wp),              intent(in) :: tau_soil(:), step_soil(:)
      integer(ik) :: c
      lam = 1.0_wp
      do c = 2_ik, 1_ik + porous%n + profile%n_active
         call node_step_limit(profile, porous, c, tau_soil(c), step_soil(c), lam)
      end do
   end function step_limit

   !---~---
   !   The largest share of a step d of one cohort's two unknowns tau (its tissues' relative water
   ! contents) that keeps both inside their curves, as step_limit does a core node's: neither tissue
   ! is driven more than STEP_MAX_SHARE of the way to empty, and neither on the dry side moves by
   ! more than STEP_MAX_DRY.
   !---~---
   pure real(wp) function cohort_step_limit(tau, d) result(lam)
      real(wp), intent(in) :: tau(:), d(:)   ! (2)
      integer(ik) :: j
      lam = 1.0_wp
      do j = 1_ik, COHORT_STORES
         lam = min(lam, fraction_to_boundary(tau(j), d(j), STEP_MAX_SHARE))
         call cap_dry_change(tau(j), d(j), lam)
      end do
   end function cohort_step_limit

   !---~---
   !   step_limit's rule for core node c, a porous or soil layer (the pond's head is not bounded):
   ! lam, the share of its step d taken from its unknown tau, held to what keeps it inside its curve.
   !---~---
   pure subroutine node_step_limit(profile, porous, c, tau, d, lam)
      type(soil_profile_t), intent(in)    :: profile
      type(water_porous_t), intent(in)    :: porous
      integer(ik),          intent(in)    :: c
      real(wp),             intent(in)    :: tau, d
      real(wp),             intent(inout) :: lam
      real(wp) :: se_switch
      if (c == POND) return
      if (c <= 1_ik + porous%n) then
         se_switch = porous%curve(c - 1_ik)%se_switch
      else
         se_switch = profile%layer_curve(c - 1_ik - porous%n)%se_switch
      end if
      lam = min(lam, fraction_to_boundary(tau - SOIL_TAU_FLOOR, d, STEP_MAX_SHARE))
      if (tau <= se_switch) call cap_dry_change(tau, d, lam)
   end subroutine node_step_limit

   !---~---
   !   The cap on the change applies below full saturation (an RWC or Se of one), where the
   ! potential steepens towards empty; above it the curve is gentle and Newton moves freely.
   !---~---
   pure subroutine cap_dry_change(tau, d, lam)
      real(wp), intent(in)    :: tau, d
      real(wp), intent(inout) :: lam
      if (tau < 1.0_wp .and. abs(d) > STEP_MAX_DRY) lam = min(lam, STEP_MAX_DRY / abs(d))
   end subroutine cap_dry_change

   !--- The storage term dW/dtau / h each store adds to the Newton matrix's diagonal.
   pure subroutine water_storage_diagonal(h, ev, add_soil, add_coh)
      real(wp),           intent(in)  :: h
      type(water_tend_t), intent(in)  :: ev
      real(wp),           intent(out) :: add_soil(:), add_coh(:,:)
      add_soil = ev%dwater_soil / h
      add_coh  = ev%dwater_coh / h
   end subroutine water_storage_diagonal

   !---~---
   !   Factor the Newton matrix: the flows' Jacobian of the latest evaluation (sys) plus the
   ! storage terms of ev.
   !---~---
   pure subroutine water_newton_factor(sys, h, ev, ok)
      type(arrowhead_system_t), intent(inout) :: sys
      real(wp),                 intent(in)    :: h
      type(water_tend_t),       intent(in)    :: ev
      logical,                  intent(out)   :: ok
      real(wp) :: add_soil(size(ev%dwater_soil)), add_coh(COHORT_STORES, size(ev%dwater_coh, 2))
      call water_storage_diagonal(h, ev, add_soil, add_coh)
      call arrowhead_factor(sys, add_soil, add_coh, ok)
   end subroutine water_newton_factor


   !---~---
   !   The sub-step's local error relative to its tolerance (<= 1 to accept): implicit Euler's
   ! h (F_end - F_start)/2, filtered twice through (I - h dF/dW)^-1 so a stiff exchange that
   ! has already settled does not read as error (docs/science/soil_plant_water.md §3). Each
   ! store is weighed against atol of its scale plus rtol of its water. One pass filters through
   ! the sub-step's first factorisation, at its start, the other through its last, near its end,
   ! each with its own state's storage slopes: an exchange stiff at either end is filtered, as
   ! one that shuts as it settles (a refilling tissue's one-way uptake at the foot of its ramp)
   ! is stiff only at the start. The last factorisation keeps the coupling rows of the solution
   ! the last evaluation wrote: close to the matrix at the end, which is all a filter needs.
   !   The filter damps; it never raises a store's error above the unfiltered one. It divides by
   ! the Newton matrix, which damps where the flows drain a store as it fills. Where a store's
   ! flows feed it as it fills, the matrix nears singular and the filter would amplify instead: a
   ! soil layer on a van Genuchten curve of n < 2 crossing saturation, whose conductivity falls
   ! steeply as it starts to dry, so that its drying cuts its inflow faster than its outflow, with
   ! only the specific storage to hold it. Each store's error is therefore the smaller of the two.
   !---~---
   pure subroutine water_substep_error(sys0, sys1, h, ev0, ev1, scale_soil, scale_coh, rtol, atol, skip, err,     &
                                       worst_at)
      type(arrowhead_system_t), intent(in) :: sys0, sys1 ! the Newton matrix, factored at the first and last iteration
      real(wp),                 intent(in) :: h
      type(water_tend_t),       intent(in) :: ev0, ev1   ! the network at the sub-step's start and end
      real(wp),                 intent(in) :: scale_soil(:), scale_coh(:,:), rtol, atol
      logical,                  intent(in) :: skip(:)    ! eliminated and detached nodes: their error is others'
      real(wp),                 intent(out) :: err       ! [-] the error over its tolerance
      integer(ik),              intent(out) :: worst_at  ! the store of the largest error, as water_residual's
      real(wp) :: v_soil(size(ev1%water_soil)), v_coh(COHORT_STORES, size(ev1%water_coh, 2))
      real(wp) :: r_soil(size(ev1%water_soil)), r_coh(COHORT_STORES, size(ev1%water_coh, 2))   ! unfiltered
      real(wp) :: e_soil(size(ev1%water_soil)), e_coh(COHORT_STORES, size(ev1%water_coh, 2))
      integer(ik) :: loc(2)
      real(wp) :: y_soil(size(ev1%water_soil)), y_coh(COHORT_STORES, size(ev1%water_coh, 2))
      v_soil = merge(0.0_wp, h * (ev1%inflow_soil - ev0%inflow_soil), skip)
      v_coh  = h * (ev1%inflow_coh - ev0%inflow_coh)
      r_soil = abs(v_soil)
      r_coh  = abs(v_coh)
      call arrowhead_solve(sys0, v_soil / h, v_coh / h, y_soil, y_coh)
      v_soil = merge(0.0_wp, ev0%dwater_soil * y_soil, skip)
      v_coh  = ev0%dwater_coh * y_coh
      call arrowhead_solve(sys1, v_soil / h, v_coh / h, y_soil, y_coh)
      v_soil = merge(0.0_wp, abs(ev1%dwater_soil * y_soil), skip)
      v_coh  = abs(ev1%dwater_coh * y_coh)
      !--- The smaller of the filtered and unfiltered error; a filtered error that is not a number stays one.
      v_soil = merge(r_soil, v_soil, r_soil < v_soil)
      v_coh  = merge(r_coh, v_coh, r_coh < v_coh)
      e_soil = 0.5_wp * v_soil / (atol * scale_soil + rtol * abs(ev1%water_soil))
      err = maxval(e_soil)
      worst_at = maxloc(e_soil, dim=1, kind=ik)
      if (size(v_coh, 2) > 0) then
         e_coh = 0.5_wp * v_coh / (atol * scale_coh + rtol * abs(ev1%water_coh))
         if (maxval(e_coh) > err) then
            loc = maxloc(e_coh, kind=ik)
            worst_at = size(e_soil, kind=ik) + COHORT_STORES * (loc(2) - 1_ik) + loc(1)
         end if
         err = max(err, maxval(e_coh))
      end if
      if (err /= err) err = huge(1.0_wp)
   end subroutine water_substep_error

   !---~---
   !   Accept a sub-step: advance each store's water by the flows themselves, spill the pond above
   ! its capacity, and add what each path moved to the step's amounts. A store whose own balance
   ! was solved apart -- a block of eliminated core nodes, a cohort's leaves on their one path
   ! (solve_cohort) -- takes its water from its own curve, and the faces from the block to its
   ! neighbour across its stronger link (the wood, for the leaves) carry the flows that close
   ! each member's balance; the neighbour absorbs the block's slack (docs/science/soil_plant_water.md
   ! §3, "Conservation"). Leaves whose wood holds no water to store (a moss's) are their plant's
   ! only store: the wood is closed the same way across its sapflow instead, its leaves absorbing
   ! the slack. Water only: the heat it carries is the energy solves'.
   !---~---
   subroutine water_commit_substep(drive, h, tau_soil, tau_coh, ev, state, flows, fast, cut, spilled, adj)
      type(water_drive_t), intent(in)    :: drive
      real(wp),            intent(in)    :: h, tau_soil(:), tau_coh(:,:)
      type(water_tend_t),  intent(in)    :: ev
      type(water_state_t), intent(inout) :: state
      type(water_flows_t), intent(inout) :: flows
      logical,             intent(in)    :: fast(:), cut(:)   ! the eliminated and the detached core nodes
      logical,             intent(out)   :: spilled   ! the pond spilled, so its unknown moved
      type(adjustments_t), optional, intent(inout) :: adj   ! the adjustments made, recorded (reporting only)
      real(wp) :: spill, sap(size(tau_coh, 2))
      real(wp) :: snapped, drained   ! [kg/m2/s] the slack the blocks passed on, the pond's drain cut (adjustments)
      real(wp) :: qf(size(tau_soil)), dinfl(size(tau_soil)), slack(size(tau_soil)), total, carried
      integer(ik) :: i, n_porous, nsoil, c, c1, c2, g
      logical     :: snap(size(tau_soil))   ! the eliminated nodes taken to their curve's water

      n_porous = drive%porous%n
      nsoil    = size(tau_soil, kind=ik)
      !--- Down the chain: face c joins node c to c + 1.
      qf = ev%face
      !---~---
      !   Each block of eliminated nodes at its curves' water: the faces from it to the neighbour
      ! across its stronger link carry the flows that close each member's balance there -- a
      ! neighbour that is not detached and holds the water the block's slack would take from it;
      ! else the other neighbour. If neither can, the block keeps the water its flows gave it, its
      ! slack Newton's, as any store's.
      !---~---
      dinfl = 0.0_wp
      snap  = fast
      snapped = 0.0_wp
      drained = 0.0_wp
      if (.not. fast(POND)) call drain_only_what_is_held()
      c1 = 1_ik
      do while (c1 <= nsoil)
         if (.not. fast(c1)) then
            c1 = c1 + 1_ik
            cycle
         end if
         c2 = c1
         do while (c2 < nsoil)
            if (.not. fast(c2 + 1_ik)) exit
            c2 = c2 + 1_ik
         end do
         do c = c1, c2
            slack(c) = (ev%water_soil(c) - state%water_soil(c)) / h - (ev%inflow_soil(c) + dinfl(c))
         end do
         total = sum(slack(c1:c2))
         !--- The neighbour across the stronger link (0 for none), else the other one.
         g = 0_ik
         if (c1 > 1_ik .and. c2 < nsoil) then
            g = merge(c1 - 1_ik, c2 + 1_ik, abs(ev%face_dqb(c1 - 1_ik)) >= abs(ev%face_dqa(c2)))
         else if (c1 > 1_ik) then
            g = c1 - 1_ik
         else if (c2 < nsoil) then
            g = c2 + 1_ik
         end if
         if (g > 0_ik) then
            if (.not. can_give(g, total)) then
               g = merge(c2 + 1_ik, c1 - 1_ik, g == c1 - 1_ik)
               if (g < 1_ik .or. g > nsoil) then
                  g = 0_ik
               else if (.not. can_give(g, total)) then
                  g = 0_ik
               end if
            end if
         end if
         if (g == 0_ik) then
            snap(c1:c2) = .false.
            c1 = c2 + 1_ik
            cycle
         end if
         carried = 0.0_wp
         if (g == c2 + 1_ik) then                ! down the block: face c carries what the members above it lack
            do c = c1, c2
               carried  = carried + slack(c)
               qf(c)    = qf(c) - carried
               dinfl(c) = dinfl(c) + slack(c)
            end do
         else                                   ! up the block: face c - 1 carries what the members below it lack
            do c = c2, c1, -1_ik
               carried    = carried + slack(c)
               qf(c - 1_ik) = qf(c - 1_ik) + carried
               dinfl(c)   = dinfl(c) + slack(c)
            end do
         end if
         dinfl(g) = dinfl(g) - total
         snapped  = snapped + abs(total)
         c1 = c2 + 1_ik
      end do
      if (fast(POND) .and. .not. snap(POND)) call drain_only_what_is_held()
      !---~---
      !   The flow that closes each cohort's leaves' balance at their curve's water, or, where its
      ! wood holds no water to store, its wood's (its uptake less its curve's water gained).
      !---~---
      do i = 1_ik, size(tau_coh, 2, kind=ik)
         if (ev%dwater_coh(WOOD, i) /= 0.0_wp) then
            sap(i) = (ev%water_coh(LEAF, i) - state%water_coh(LEAF, i)) / h + ev%transp(i)
         else
            sap(i) = ev%inflow_coh(WOOD, i) + ev%sapflow(i) - (ev%water_coh(WOOD, i) - state%water_coh(WOOD, i)) / h
         end if
      end do

      !---~---
      !   Water, by the flows; the eliminated nodes and the leaves at their curves, their neighbours
      ! and the woods across the faces that closed them.
      !---~---
      state%water_soil = state%water_soil + h * (ev%inflow_soil + dinfl)
      state%water_coh  = state%water_coh + h * ev%inflow_coh
      do c = 1_ik, nsoil
         if (snap(c)) state%water_soil(c) = ev%water_soil(c)
      end do
      do i = 1_ik, size(tau_coh, 2, kind=ik)
         if (ev%dwater_coh(WOOD, i) /= 0.0_wp) then
            state%water_coh(LEAF, i) = ev%water_coh(LEAF, i)
            state%water_coh(WOOD, i) = state%water_coh(WOOD, i) - h * (sap(i) - ev%sapflow(i))
         else
            state%water_coh(WOOD, i) = ev%water_coh(WOOD, i)
            state%water_coh(LEAF, i) = state%water_coh(LEAF, i) + h * (sap(i) - ev%sapflow(i))
         end if
      end do
      state%tau_soil = tau_soil
      state%tau_coh = tau_coh
      !---~---
      !   The adjustments, recorded once here rather than where each is made, which moves ifx's code for
      ! the loops: the slack the blocks and the cohort stores set to their curves passed on, the
      ! pond's drain cut, and the transpiration the leaves' water cut from the stomata's demand.
      !---~---
      if (present(adj)) then
         call record_adjustment(adj, ADJ_NODE_SNAP, h * snapped)
         call record_adjustment(adj, ADJ_POND_DRAIN, h * drained)
         call record_adjustment(adj, ADJ_LEAF_SNAP, h * sum(abs(sap - ev%sapflow)))
         call record_adjustment(adj, ADJ_TRANSP_SUPPLY, h * sum(drive%e_demand(1:size(sap)) - ev%transp(1:size(sap))))
      end if

      !--- Spill: water above the pond's capacity runs off.
      spill = max(0.0_wp, state%water_soil(POND) - drive%pond_capacity)
      spilled = spill > 0.0_wp
      if (spilled) then
         flows%spill = flows%spill + spill
         state%water_soil(POND) = drive%pond_capacity
         state%tau_soil(POND) = pond_water_to_head(drive%pond_capacity)
      end if

      !--- What each path moved.
      flows%face  = flows%face + h * qf
      flows%infil = flows%infil + h * max(qf(1), 0.0_wp)
      flows%exfil = flows%exfil + h * max(-qf(1), 0.0_wp)
      flows%porous_evap(1:n_porous) = flows%porous_evap(1:n_porous) + h * ev%porous_evap(1:n_porous)
      flows%drain   = flows%drain   + h * ev%drain
      flows%evap    = flows%evap    + h * ev%evap
      flows%uptake  = flows%uptake  + h * ev%uptake
      flows%sapflow = flows%sapflow + h * sap
      flows%transp  = flows%transp  + h * ev%transp
   contains
      !---~---
      !   The pond gives no more than it holds. Its water is its flows', and Newton, converged to
      ! its tolerance, may leave it drained a hair past empty; the face it drained through then
      ! carries that much less, the node below taking that much less as its own flows give it,
      ! through its slack if it is eliminated.
      !---~---
      subroutine drain_only_what_is_held()
         real(wp) :: past, cut_flux
         past = -(state%water_soil(POND) + h * (ev%inflow_soil(POND) + dinfl(POND)))
         if (past <= 0.0_wp .or. qf(1) <= 0.0_wp) return
         cut_flux    = min(past / h, qf(1))
         qf(1)       = qf(1) - cut_flux
         dinfl(POND) = dinfl(POND) + cut_flux
         dinfl(2)    = dinfl(2) - cut_flux
         drained     = drained + cut_flux
      end subroutine drain_only_what_is_held

      !--- Whether neighbour gg, not detached, holds the water a slack of amount would take from it.
      logical function can_give(gg, amount)
         integer(ik), intent(in) :: gg
         real(wp),    intent(in) :: amount   ! [kg/m2/s]
         can_give = .not. cut(gg)
         if (can_give) can_give = state%water_soil(gg) + h * (ev%inflow_soil(gg) + dinfl(gg) - amount) >= 0.0_wp
      end function can_give
   end subroutine water_commit_substep

   !---~---
   !   Count one evaluation of the network, by its reason, and the faces in it between two
   ! materials, each a Newton for the face's head in kirchhoff_face (the pond's face is not one).
   ! The face solve itself counts nothing: a count inside it moves ifx's code for it.
   !---~---
   pure subroutine count_evaluation(counts, reason, profile, drive, nsoil)
      type(solver_counts_t), optional, intent(inout) :: counts
      integer(ik),                    intent(in)    :: reason   ! SC_WATER_EVAL_*
      type(soil_profile_t),           intent(in)    :: profile
      type(water_drive_t),            intent(in)    :: drive
      integer(ik),                    intent(in)    :: nsoil
      integer(ik) :: c
      if (.not. present(counts)) return
      call tally(counts, reason)
      do c = POND + 1_ik, nsoil - 1_ik
         if (.not. same_material(profile, drive, c)) call tally(counts, SC_FACE_TWO_MATERIAL)
      end do
   end subroutine count_evaluation

   pure subroutine clear_flows(flows)
      type(water_flows_t), intent(inout) :: flows
      flows%face = 0.0_wp
      flows%uptake = 0.0_wp
      flows%sapflow = 0.0_wp
      flows%transp = 0.0_wp
      flows%infil = 0.0_wp
      flows%exfil = 0.0_wp
      flows%drain = 0.0_wp
      flows%evap = 0.0_wp
      flows%spill = 0.0_wp
      flows%porous_evap = 0.0_wp
   end subroutine clear_flows

   !---~---
   !   For the tests: how far the assembled Jacobian is from the residual's own derivative, at
   ! the current state for a sub-step of h -- the largest difference between J v and a
   ! central difference of the residual along v, relative to the largest entry of either. The
   ! drive is set up as water_step sets it.
   !---~---
   real(wp) function water_jacobian_error(static, profile, soil, hyd, drive, water, h) result(err)
      type(fast_static_state_t), intent(in)    :: static
      type(soil_profile_t),      intent(in)    :: profile
      type(soil_params_t),       intent(in)    :: soil
      type(hydraulics_table_t),  intent(in)    :: hyd
      type(water_drive_t),       intent(inout) :: drive
      type(water_work_t),        intent(inout) :: water
      real(wp),                  intent(in)    :: h
      type(water_tend_t) :: ev
      real(wp) :: v_soil(water%nsoil), v_coh(COHORT_STORES, water%ncoh)
      real(wp) :: jv_soil(water%nsoil), jv_coh(COHORT_STORES, water%ncoh)
      real(wp) :: rp_soil(water%nsoil), rp_coh(COHORT_STORES, water%ncoh)
      real(wp) :: rm_soil(water%nsoil), rm_coh(COHORT_STORES, water%ncoh)
      real(wp) :: add_soil(water%nsoil), add_coh(COHORT_STORES, water%ncoh)
      real(wp) :: eps, big
      integer(ik) :: c, i, j, l
      ev = water%ev(1)                       ! scratch of the network's shape
      call arrowhead_allocate(water%sys, water%nsoil, water%ncoh, COHORT_STORES)
      call ground_evaporation_setup(profile, soil, drive%ground)
      associate (st => water%state)
         do c = 1_ik, water%nsoil
            v_soil(c) = 1.0e-2_wp * (1.0_wp + 0.1_wp * real(c, wp)) * max(abs(st%tau_soil(c)), 1.0e-3_wp) ! clamp-ok: test step
         end do
         do i = 1_ik, water%ncoh
            do j = 1_ik, COHORT_STORES
               v_coh(j, i) = -1.0e-2_wp * (1.0_wp + 0.07_wp * real(i + j, wp)) * st%tau_coh(j, i)
            end do
         end do
         call water_derivs(static, profile, soil, hyd, drive, st%tau_soil, st%tau_coh, ev, water%sys, .true.)
         call water_storage_diagonal(h, ev, add_soil, add_coh)
         jv_soil = matmul(water%sys%a, v_soil) + add_soil * v_soil
         jv_coh = 0.0_wp
         do i = 1_ik, water%ncoh
            jv_soil = jv_soil + water%sys%b(:, i) * v_coh(WOOD, i)
            do l = 1_ik, COHORT_STORES
               jv_coh(l, i) = sum(water%sys%d(l, :, i) * v_coh(:, i)) + add_coh(l, i) * v_coh(l, i)
            end do
            jv_coh(WOOD, i) = jv_coh(WOOD, i) + sum(water%sys%c(:, i) * v_soil)
         end do
         eps = 1.0e-5_wp
         call water_derivs(static, profile, soil, hyd, drive, st%tau_soil + eps * v_soil, st%tau_coh + eps * v_coh, &
                           ev, water%sys, .false.)
         rp_soil = store_residual(ev%water_soil, st%water_soil, h, ev%inflow_soil)
         rp_coh  = store_residual(ev%water_coh, st%water_coh, h, ev%inflow_coh)
         call water_derivs(static, profile, soil, hyd, drive, st%tau_soil - eps * v_soil, st%tau_coh - eps * v_coh, &
                           ev, water%sys, .false.)
         rm_soil = store_residual(ev%water_soil, st%water_soil, h, ev%inflow_soil)
         rm_coh  = store_residual(ev%water_coh, st%water_coh, h, ev%inflow_coh)
      end associate
      rp_soil = (rp_soil - rm_soil) / (2.0_wp * eps)
      rp_coh = (rp_coh - rm_coh) / (2.0_wp * eps)
      big = max(maxval(abs(jv_soil)), maxval(abs(rp_soil)), tiny_num)
      err = maxval(abs(jv_soil - rp_soil)) / big
      if (water%ncoh > 0_ik) then
         big = max(maxval(abs(jv_coh)), maxval(abs(rp_coh)), tiny_num)
         err = max(err, maxval(abs(jv_coh - rp_coh)) / big)
      end if
   end function water_jacobian_error

end module ed_fast_integ_water
