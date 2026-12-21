! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_fast_integ_stepper -- one dt_fast of one patch. fast_step takes the run's
! configuration, the patch's site, its static state (what is fixed for the slow step), the
! forcing, the dynamic state it advances, the output it fills and this thread's workspace,
! and runs the step in order: the frozen record, the water network's step between its two
! parts, the march, and the update that commits it (docs/science/numerical_scheme.md
! §2-§3). adaptive_march is one controller for both schemes, ESDIRK2 (the default) or RK45
! (the explicit Cash-Karp integrator and the tests' explicit reference); a step RK45
! cannot resolve is marched again with ESDIRK2 on the same frozen record. Also each
! cohort's psi_leaf, and H and LE (atm_fluxes). There is no operator-split scheme.
!---~---
module ed_fast_integ_stepper
   use ed_kinds,              only : wp, ik, lk
   use ed_constants,          only : tiny_num, rho_h2o
   use ed_config,             only : ed_config_t
   use ed_fast_params,        only : INTEG_ESDIRK2, INTEG_RK45
   use ed_site_state_vars,    only : site_surface_t
   use ed_fast_integ_types,       only : fast_static_state_t, fast_dynamic_state_t, fast_forcing_t, &
                                         fast_output_t, fast_workspace_t, step_exports_t, frozen_t, &
                                         ensure_report_records, &
                                         WORK_INTEG_STEPS, WORK_INTEG_REJECT, WORK_RK45_RESCUE, &
                                         WORK_CLAMP_STAGE, WORK_STACK_NEWTON, WORK_STACK_FALLBACK, &
                                         WORK_STAGE_UNCONVERGED, WORK_STAGE_SINGULAR, &
                                         WORK_MARCH_FLOOR_ERROR, WORK_MARCH_NONFINITE, &
                                         WORK_MARCH_TRIAL_CAP, WORK_SOIL_HEAT_UNCONVERGED, &
                                         WORK_STACK_SWEEP_CAP, WORK_AERO_USTAR_FLOOR, WORK_AERO_ZETA_HELD, &
                                         WORK_AERO_WIND_FLOOR, WORK_AERO_GROUND_STAB_CAP, &
                                         WORK_AERO_COHORT_WIND_FLOOR, WORK_AERO_GBH_FLOOR, &
                                         WORK_AERO_REF_HEIGHT_FLOOR, WORK_LEAF_AT_G0, WORK_LEAF_VPD_FLOOR, &
                                         WORK_WATER_NEG_READ, WORK_WATER_FORCED_HELD, WORK_WATER_HELD_OUT
   use ed_fast_integ_march,       only : march_state_t, boundary_flux_t, error_control_t, state_init, &
                                         state_sub, state_zero, bflux_zero, bflux_add
   use ed_fast_integ_control,       only : build_error_control, state_wrms_grouped, step_control_factor
   use ed_fast_integ_frozen,        only : build_frozen, record_water_flows
   use ed_fast_integ_water,    only : water_step
   use ed_fast_integ_esdirk2,         only : esdirk2_step
   use ed_fast_integ_rk45,          only : rk45_step, rk45_state_railed, RK45_P_ORDER, RK45_WORK_CAP
   use ed_fast_integ_update,        only : commit_amounts_t, update_dynamic_state, close_ledgers
   use ed_plant_hydraulics, only : leaf_node_psi
   use ed_canopy_water,     only : absorb_surface_water
   use ed_fast_integ_water_types, only : WOOD, LEAF
   use ed_timer,            only : clock_now, add_time_since, TM_STEP_FROZEN, TM_STEP_WATER, TM_STEP_MARCH,    &
                                   TM_STEP_COMMIT
   use ed_numerics_diagnostics, only : tally, SC_FAST_STEP, SC_COHORT_STEP, SC_MARCH_TRIAL,                     &
                                       SC_MARCH_REJECT_ERROR, SC_MARCH_REJECT_NONFINITE, record_adjustment,     &
                                       count_adjustment, adjustments_merge, ADJ_HELD_LATENT, ADJ_PLANT_WATER,   &
                                       ADJ_SOIL_WATER, ADJ_OWED_CO2, ADJ_OWED_SHED, ADJ_CONDENSATION, ADJ_DRIP, &
                                       ADJ_UNLOAD, ADJ_POND_SPILL, ADJ_THIN_SNOW, ADJ_FILM_SUPPLY,              &
                                       ADJ_AERO_FLOOR, ADJ_STOMATAL_FLOOR, ADJ_NEG_WATER_READ, ADJ_WATER_HOLD,  &
                                       ADJ_WATER_HELD_OUT, ADJ_CAS_UNCONVERGED, ADJ_STACK_FALLBACK,             &
                                       ADJ_SOIL_HEAT_UNCONVERGED, ADJ_RK45_RESCUE, ADJ_STAGE_CLAMP
   implicit none
   private

   public :: fast_step
   public :: adaptive_march   ! used only by the tests

   !--- The ESDIRK2 march's trial cap, a backstop that should never trigger.
   integer(ik), parameter :: ESDIRK2_TRIAL_CAP = 4096_ik

contains

   !---~---
   !   Advance one dt_fast with the configured scheme ([fast].time_integrator):
   !   "esdirk2" (default) -- the 2-solve ESDIRK2, gamma = 1 - 1/sqrt(2); not IMEX, since the
   !                          biotic CO2 source is implicit and the explicit tableau is empty
   !                          (docs/science/numerical_scheme.md eq. (1)).
   !   "rk45"              -- the adaptive explicit Cash-Karp march, a full alternative a run
   !                          can choose and the explicit reference the tests compare against.
   !---~---
   subroutine fast_step(dt_fast, cfg, site, static, forcing, dynamic, out, work)
      real(wp),                   intent(in)    :: dt_fast
      type(ed_config_t),          intent(in)    :: cfg
      type(site_surface_t),       intent(in)    :: site      ! the patch's site: its soil and its ground
      type(fast_static_state_t),  intent(in)    :: static
      type(fast_forcing_t),       intent(inout) :: forcing   ! the air and sky in; the absorbed radiation out
      type(fast_dynamic_state_t), intent(inout) :: dynamic
      type(fast_output_t),        intent(inout) :: out       ! sized by the caller (ensure_output_capacity)
      type(fast_workspace_t),     intent(inout) :: work      ! this thread's step storage, reused step to step
      type(commit_amounts_t) :: moved
      type(error_control_t)  :: ec, ec_rk45
      real(wp)    :: dt0, dt_warm
      real(wp)    :: soil_reset   ! [kg/m2] the soil water the network's end value replaced (an adjustment)
      integer(ik) :: jcoh, n, nsl, nsteps, nrej
      integer(lk) :: lap                        ! [clock ticks] the timers' lap (0 with the report off)
      logical     :: kept

      lap = clock_now(work%times)
      n   = static%n
      nsl = site%soil_profile%n_active
      call ensure_report_records(work, out)
      call tally(work%counts, SC_FAST_STEP)
      call tally(work%counts, SC_COHORT_STEP, n)
      out%report%work(WORK_RK45_RESCUE) = 0_ik
      if (out%capture) out%cdiag(:, 1:n) = 0.0_wp

      !--- A moss's cells take in the rain and dew its shoots caught before the step.
      if (cfg%canopy_water_on)                                                                                 &
         call absorb_surface_water(n, static%is_moss(1:n), static%nplant(1:n),                                  &
                                   cfg%pft%hydraulics%pft(static%pft(1:n))%leaf_curve%water_sat                 &
                                   * static%bleaf(1:n), dynamic%leaf_water_mass, dynamic%leaf_surf_water,     &
                                   dynamic%leaf_surf_fliq)

      !---~---
      !   Each cohort's psi_leaf for the daily-maximum accumulator behind the next day's stomatal
      ! control (docs/science/leaf_gas_exchange.md §4.2), at state^n, the value the leaf kernel
      ! is handed.
      !---~---
      do jcoh = 1_ik, n
         out%psi_leaf_coh(jcoh) = leaf_node_psi(dynamic%leaf_water_mass(jcoh), static%bleaf(jcoh),              &
               dynamic%wood_water_mass(jcoh), static%bwood_water(jcoh),                                            &
               static%height(jcoh), cfg%pft%hydraulics%pft(static%pft(jcoh)))
      end do

      !--- The run's error control: tolerances and controller, eqs. (3)-(4), and the budget stops.
      ec = build_error_control(cfg)

      !---~---
      !   The frozen record, with the soil-plant water network stepped between its two parts: its
      ! time-mean flows are constants of the march (operator splitting; docs/science/
      ! numerical_scheme.md §2).
      !---~---
      associate (frozen => work%frozen, y => work%y_start, y_out => work%y_end, acc => work%step_flux)
      call build_frozen(dt_fast, cfg, site, static, forcing, dynamic, out, work%water, frozen, y, work%demand_tend, &
                        work%radiation, counts=work%counts)
      call add_time_since(work%times, TM_STEP_FROZEN, lap)
      call water_step(dt_fast, static, site%soil_profile, site%soil, cfg%pft%hydraulics, frozen%water_drive,     &
                      ec%tols, work%water, out%report%work, counts=work%counts)
      call record_water_flows(dt_fast, cfg, site, static, dynamic, work%water, out, frozen)
      call add_time_since(work%times, TM_STEP_WATER, lap)

      !---~---
      !   Warm start (docs/science/numerical_scheme.md §3 `esdirk2`): from the step this patch settled
      ! on last dt_fast; a first call starts from dt_fast. A fixed-sub-step march keeps it.
      !---~---
      dt0 = dt_fast
      if (dynamic%adapt_dt_last > tiny_num) dt0 = min(dynamic%adapt_dt_last, dt_fast)
      dt_warm = dynamic%adapt_dt_last

      kept = .false.
      if (cfg%time_integrator == INTEG_RK45) then
         !---~---
         !   RK45 is explicit over the whole column. On a dense, cold canopy the leaf <-> canopy-air
         ! coupling can be too stiff even at the sub-step floor: the march hits its work cap, or
         ! its 5th- and 4th-order solutions rail together and the controller accepts the railed
         ! state. Then the step is marched again with ESDIRK2, whose Newton solves that coupled
         ! pair, from the same frozen record (docs/science/numerical_scheme.md §3, `rk45`). The
         ! dynamic state is written only by the update, so nothing needs rolling back.
         !---~---
         ec_rk45 = ec
         ec_rk45%p_order = RK45_P_ORDER
         out%report%work(WORK_CLAMP_STAGE) = 0_ik
         out%report%theta_ood_max = 0.0_wp
         call adaptive_march(INTEG_RK45, y, frozen, site, n, nsl, dt_fast, ec_rk45, dt0, y_out, work, nsteps, nrej, &
                             acc=acc, dt_warm_out=dt_warm, clamp_n=out%report%work(WORK_CLAMP_STAGE),               &
                             ood_max=out%report%theta_ood_max, work_count=out%report%work)
         kept = nsteps + nrej < RK45_WORK_CAP .and. .not. rk45_state_railed(y_out, site, nsl)
         if (.not. kept) then
            out%report%work(WORK_RK45_RESCUE) = out%report%work(WORK_RK45_RESCUE) + 1_ik
            dt_warm = dynamic%adapt_dt_last
         end if
      end if

      if (.not. kept) then
         !---~---
         !   ESDIRK2: the default, and the RK45 rescue. It has no explicit stage, so theta_ood_max
         ! stays 0.
         !---~---
         out%report%work(WORK_CLAMP_STAGE) = 0_ik
         out%report%theta_ood_max = 0.0_wp
         call adaptive_march(INTEG_ESDIRK2, y, frozen, site, n, nsl, dt_fast, ec, dt0, y_out, work, nsteps, nrej,       &
                             acc=acc, dt_warm_out=dt_warm, clamp_n=out%report%work(WORK_CLAMP_STAGE),                &
                             work_count=out%report%work)
      end if
      !--- Work counters; the water network's own work is counted in water_step.
      out%report%work(WORK_INTEG_STEPS)  = nsteps
      out%report%work(WORK_INTEG_REJECT) = nrej
      out%report%work(WORK_STACK_NEWTON)   = acc%stack_newton
      out%report%work(WORK_STACK_FALLBACK) = acc%stack_fallback
      out%report%work(WORK_STACK_SWEEP_CAP) = acc%stack_sweep_cap
      out%report%work(WORK_STAGE_UNCONVERGED) = acc%stage_unconverged
      out%report%work(WORK_STAGE_SINGULAR) = acc%stage_singular
      out%report%work(WORK_SOIL_HEAT_UNCONVERGED) = acc%soil_heat_unconverged
      call add_time_since(work%times, TM_STEP_MARCH, lap)

      !--- The march's soil water, which the update replaces by the network's end value, for the adjustments.
      soil_reset = 0.0_wp
      if (out%report%adjustments%on)                                                                           &
         soil_reset = rho_h2o * sum(site%soil_profile%dz(1:nsl) * abs(frozen%hydrology%theta1(1:nsl) - y_out%theta(1:nsl)))
      call update_dynamic_state(dt_fast, cfg, site, static, frozen, acc, dt_warm, y_out, dynamic, out, moved)
      call close_ledgers(dt_fast, site, forcing, static, frozen, y, y_out, acc, moved, ec%debug_error, out%report)
      call atm_fluxes(out%report%exports, dt_fast, out%le_flux, out%h_flux)
      out%rnet = acc%rad_net / dt_fast
      call record_step_adjustments()
      call add_time_since(work%times, TM_STEP_COMMIT, lap)
      end associate

   contains

      !---~---
      !   The step's post-hoc adjustments, recorded for the numerics report (ed_numerics_diagnostics;
      ! docs/science/numerical_scheme.md §5c) from numbers the step has already made: it reads
      ! them and changes none.
      !---~---
      subroutine record_step_adjustments()
         integer(ik) :: i
         real(wp)    :: plant
         if (.not. out%report%adjustments%on) return
         associate (adj => out%report%adjustments, w => out%report%work, ex => out%report%exports,                &
                    fz => work%frozen, acc => work%step_flux)
            call count_adjustment(adj, ADJ_HELD_LATENT, 1_ik)
            plant = 0.0_wp
            do i = 1_ik, n
               plant = plant + abs(static%nplant(i) * dynamic%leaf_water_mass(i) - work%water%state%water_coh(LEAF, i)) &
                             + abs(static%nplant(i) * dynamic%wood_water_mass(i) - work%water%state%water_coh(WOOD, i))
            end do
            call record_adjustment(adj, ADJ_PLANT_WATER, plant)
            call record_adjustment(adj, ADJ_SOIL_WATER, soil_reset)
            call record_adjustment(adj, ADJ_OWED_CO2, static%slow_co2_rate * dt_fast)
            call record_adjustment(adj, ADJ_OWED_SHED, static%shed_water_rate * dt_fast)
            call record_adjustment(adj, ADJ_CONDENSATION, acc%whole_cond)
            call record_adjustment(adj, ADJ_DRIP, ex%veg_surface_drip_export)
            call record_adjustment(adj, ADJ_UNLOAD, ex%canopy_unload_export)
            call record_adjustment(adj, ADJ_POND_SPILL, ex%runoff_surf_export)
            call record_adjustment(adj, ADJ_THIN_SNOW, fz%stage%film_heat)
            call record_adjustment(adj, ADJ_FILM_SUPPLY, acc%film_cut)
            !--- The water network's commits recorded their own (water_commit_substep).
            call adjustments_merge(adj, work%water%adjustments, 1.0_wp)
            call count_adjustment(adj, ADJ_AERO_FLOOR, w(WORK_AERO_USTAR_FLOOR) + w(WORK_AERO_ZETA_HELD)          &
                            + w(WORK_AERO_WIND_FLOOR) + w(WORK_AERO_GROUND_STAB_CAP) + w(WORK_AERO_COHORT_WIND_FLOOR) &
                            + w(WORK_AERO_GBH_FLOOR) + w(WORK_AERO_REF_HEIGHT_FLOOR))
            call count_adjustment(adj, ADJ_STOMATAL_FLOOR, w(WORK_LEAF_AT_G0) + w(WORK_LEAF_VPD_FLOOR))
            call count_adjustment(adj, ADJ_NEG_WATER_READ, w(WORK_WATER_NEG_READ))
            call count_adjustment(adj, ADJ_WATER_HOLD, w(WORK_WATER_FORCED_HELD))
            call count_adjustment(adj, ADJ_WATER_HELD_OUT, w(WORK_WATER_HELD_OUT))
            call count_adjustment(adj, ADJ_CAS_UNCONVERGED, w(WORK_STAGE_UNCONVERGED))
            call count_adjustment(adj, ADJ_STACK_FALLBACK, w(WORK_STACK_FALLBACK))
            call count_adjustment(adj, ADJ_SOIL_HEAT_UNCONVERGED, w(WORK_SOIL_HEAT_UNCONVERGED))
            call count_adjustment(adj, ADJ_RK45_RESCUE, w(WORK_RK45_RESCUE))
            call count_adjustment(adj, ADJ_STAGE_CLAMP, w(WORK_CLAMP_STAGE))
         end associate
      end subroutine record_step_adjustments
   end subroutine fast_step

   !---~---
   !   adaptive_march -- march the column to t_end with one scheme (INTEG_ESDIRK2, ESDIRK2; or
   ! INTEG_RK45, Cash-Karp), accepting a step when the grouped norm of its embedded error is
   ! within tolerance (docs/science/numerical_scheme.md eq. (3)) and sizing the next by
   ! step_control_factor (eq. (4), p from ec). ESDIRK2's error is measured against its
   ! first-order embedded solution, relative to the step's start state; RK45's is the 5th - 4th
   ! difference, relative to the 5th-order solution. The march stops after trial_cap trials:
   ! RK45's work cap (the stepper then marches ESDIRK2) or ESDIRK2's backstop. Returns the step
   ! and reject counts; acc sums the accepted steps' boundary-flux amounts.
   !---~---
   subroutine adaptive_march(scheme, y0, frozen, site, n, nsl, t_end, ec, dt_init, y_out, work, nsteps, nrej,       &
                             acc, dt_warm_out, clamp_n, ood_max, work_count)
      integer(ik),           intent(in)  :: scheme
      type(march_state_t),  intent(in)  :: y0
      type(frozen_t), intent(in)  :: frozen
      type(site_surface_t),  intent(in)  :: site
      integer(ik),           intent(in)  :: n, nsl
      real(wp),              intent(in)  :: t_end, dt_init
      type(error_control_t), intent(in)  :: ec       ! tolerances and controller (ed_fast_integ_control)
      type(march_state_t),  intent(inout) :: y_out  ! filled in place
      type(fast_workspace_t), intent(inout) :: work  ! this thread's march and stage storage
      integer(ik),           intent(out) :: nsteps, nrej
      type(boundary_flux_t), optional, intent(inout) :: acc  ! accumulated boundary-flux amounts (ledger)
      !---~---
      !   Warm start (docs/science/numerical_scheme.md §3 `esdirk2`): the last accepted step that the
      ! interval's end did not cut short, or larger, what an end-cut step's controller proposes,
      ! to seed the next call.
      !---~---
      real(wp),    optional, intent(out) :: dt_warm_out
      !---~---
      !   Stage-clamp count over the march, rejected trials included: a clamp still says the
      ! controller probed too far. Accumulated, so the caller zeroes it.
      !---~---
      integer(ik), optional, intent(inout) :: clamp_n
      !---~---
      !   [m3/m3] running max of theta's excursion outside its domain at each trial's start, each a
      ! place an explicit right-hand side was evaluated (theta_ood_max). Accumulated.
      !---~---
      real(wp),    optional, intent(inout) :: ood_max
      !---~---
      !   The step's work counts (WORK_*), of which the march sets three: the sub-steps accepted at
      ! the floor length although their error was above 1, the non-finite sub-steps committed at
      ! the floor, and 1 if the march stopped at the trial cap before t_end. Set, not accumulated.
      !---~---
      integer(ik), optional, intent(inout) :: work_count(:)

      real(wp)             :: t, dt, err, fac, dt_floor
      real(wp)             :: dt_try, dt_warm
      integer(ik)          :: trial_cap, k
      logical              :: clamped
      trial_cap = ESDIRK2_TRIAL_CAP
      if (scheme == INTEG_RK45) trial_cap = RK45_WORK_CAP
      associate (y => work%y_march, y_new => work%y_new, y_err => work%y_err, y_lo => work%y_lo,                 &
                 bfsub => work%trial_flux)
         if (present(acc)) call bflux_zero(acc, n)
         !---~---
         !   Sub-step floor t_end/64, at least 1e-2 s. ESDIRK2's backward-Euler stages are L-stable,
         ! so a floor step stays bounded even when its error is above tolerance; the floor caps a
         ! stiff transient at 64 sub-steps and surfaces a non-finite state promptly. For RK45 a
         ! floor step is not guaranteed stable, so reaching the floor marks a pathological step.
         !---~---
         dt_floor = max(1.0e-2_wp, t_end / 64.0_wp)   ! clamp-ok: the smallest sub-step [s] (above)

         call state_init(y0, n, nsl, y)
         if (present(work_count)) work_count(WORK_MARCH_FLOOR_ERROR:WORK_MARCH_TRIAL_CAP) = 0_ik
         t = 0.0_wp
         dt = min(dt_init, t_end)
         nsteps = 0_ik
         nrej = 0_ik
         dt_warm = dt                                                ! fallback if every step is end-clamped
         do
            if (t >= t_end - tiny_num) exit
            dt_try = dt
            dt = min(dt, t_end - t)
            clamped = dt < dt_try - tiny_num
            if (present(ood_max)) then
               do k = 1_ik, nsl
                  ood_max = max(ood_max, y%theta(k) - site%soil_profile%theta_sat(k),                             &
                                site%soil_profile%theta_res(k) - y%theta(k))
               end do
            end if
            !---~---
            !   The step and its error under the grouped norm, eq. (3), over the states the march
            ! integrates (docs/science/numerical_scheme.md §3 `esdirk2`).
            !---~---
            call tally(work%counts, SC_MARCH_TRIAL)
            select case (scheme)
            case (INTEG_RK45)
               call rk45_step(y, frozen, site, n, nsl, dt, y_new, y_err, bf=bfsub, clamp_stage_n=clamp_n,         &
                              counts=work%counts)
               call state_zero(n, nsl, y_lo)
               err = state_wrms_grouped(y_err, y_lo, y_new, n, nsl, ec%tols)
            case default
               call esdirk2_step(y, frozen, site, ec, n, nsl, dt, y_new, y_err, work%stages, bf=bfsub,      &
                                     clamp_n=clamp_n, counts=work%counts)
               call state_sub(y_new, y_err, n, nsl, y_lo)               ! the 1st-order embedded solution
               err = state_wrms_grouped(y_new, y_lo, y, n, nsl, ec%tols)
            end select
            !---~---
            !   A non-finite error means the step was too big (typically the canopy air overshot to
            ! where qsat overflows): reject it and shrink by fmin, since the NaN poisons the factor.
            ! A non-finite floor step is committed, so the driver's state guard reports it.
            !---~---
            if (err /= err .or. dt /= dt) then
               if (dt <= dt_floor) then
                  if (present(work_count)) work_count(WORK_MARCH_NONFINITE) = work_count(WORK_MARCH_NONFINITE) + 1_ik
                  call state_init(y_new, n, nsl, y)
                  t = t + dt_floor
                  nsteps = nsteps + 1_ik
                  exit
               end if
               nrej = nrej + 1_ik
               call tally(work%counts, SC_MARCH_REJECT_NONFINITE)
               dt = max(dt * ec%fmin, dt_floor)
               cycle
            end if
            fac = step_control_factor(err, ec)
            if (err <= 1.0_wp .or. dt <= dt_floor) then
               if (present(work_count) .and. err > 1.0_wp)                                                    &
                  work_count(WORK_MARCH_FLOOR_ERROR) = work_count(WORK_MARCH_FLOOR_ERROR) + 1_ik
               call state_init(y_new, n, nsl, y)
               if (present(acc)) call bflux_add(acc, bfsub)          ! accumulate only accepted sub-steps
               t = t + dt
               nsteps = nsteps + 1_ik
               !---~---
               !   The warm-start seed is the step just accepted, before the growth factor: a grown
               ! proposal over-estimates (docs/science/numerical_scheme.md §3 `esdirk2`). A step the
               ! interval's end cut short can only raise it, to the step the controller asked for
               ! before the cut, capped at the interval: otherwise a seed below the interval stays
               ! there, every later interval taking a step at the seed and an end-cut one.
               !---~---
               if (clamped) then
                  dt_warm = max(dt_warm, min(dt_try, t_end))
               else
                  dt_warm = dt
               end if
               dt = dt * fac
            else
               nrej = nrej + 1_ik
               call tally(work%counts, SC_MARCH_REJECT_ERROR)
               dt = dt * fac
            end if
            if (nsteps + nrej >= trial_cap) then
               if (present(work_count) .and. t < t_end - tiny_num) work_count(WORK_MARCH_TRIAL_CAP) = 1_ik
               exit
            end if
         end do
         call state_init(y, n, nsl, y_out)
         if (present(dt_warm_out)) dt_warm_out = dt_warm
      end associate
   end subroutine adaptive_march

   !---~---
   !   atm_fluxes -- the canopy-air -> atmosphere fluxes the run reports, from the ledger's own
   ! boundary export over the step, so the reported ET is the conserved vapour export:
   ! LE = the vapour's latent heat export / dt (update_dynamic_state books it at the final
   ! canopy-air temperature, the energy budget's outflows reading the same number) and
   ! H = sensible export / dt, the b-weighted g_atm_heat*cp(r_atm)*(T_cas - theta_atm), not the
   ! enthalpy export minus LE (docs/science/numerical_scheme.md §5b).
   !---~---
   pure subroutine atm_fluxes(exports, dt_fast, le_flux, h_flux)
      type(step_exports_t), intent(in)  :: exports
      real(wp),             intent(in)  :: dt_fast
      real(wp),             intent(out) :: le_flux, h_flux   ! [W/m2] step-mean CAS -> atmosphere
      le_flux = exports%atm_le_export  / dt_fast
      h_flux  = exports%atm_heat_export / dt_fast
   end subroutine atm_fluxes

end module ed_fast_integ_stepper
