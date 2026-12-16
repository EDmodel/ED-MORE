! SPDX-License-Identifier: Apache-2.0
!---~---
!   The commit: the applier advances only the carbon and derives the geometry from it and
! holds each tissue's temperature through its change of mass, the driver's tendency
! follows the applier's rule, and a decline aimed at the floor ends on it.
!---~---
module test_slow_update_commit
   use ed_kinds,                only : wp, ik
   use ed_constants,            only : tissue_c_wood_dry
   use ed_allometry_lib,        only : carbon_to_structure
   use ed_therm_lib,            only : tissue_dry_heat_capacity
   use ed_config,               only : ed_config_t, growth_window_steps
   use ed_cohort_state_vars,    only : cohort_deriv_alloc, cohort_bad_field, cohort_field_name, cohort_tissue_temps
   use ed_polygon_state_vars,   only : polygon_t
   use ed_slow_update,          only : update_cohort_states, update_cohort_derivatives
   use ed_slow_state,           only : slow_step_data_t
   use ed_init_bare_ground,     only : init_bare_ground, add_cohort, finalize_init
   use ed_test_support,         only : banner, build_test_config, check, check_close
   use, intrinsic :: ieee_arithmetic,         only : ieee_value, ieee_quiet_nan
   implicit none
   private

   public :: run_commit

   type(ed_config_t)   :: cfg
   type(polygon_t)     :: poly

contains

   subroutine run_commit()
      call banner('the commit: the applier, the held temperatures, the tendency rule and the floor')
      cfg = build_test_config()

      !---~---
      !   The applier advances only the carbon and derives the geometry from it: a cohort
      ! that sheds every leaf ends with leaf area exactly 0, never a round-off negative, and its
      ! diameter and AGB are the allometry of its committed wood carbon.
      !---~---
      block
         real(wp) :: dt, diameter_c, h_c, ba_c, agb_c, la_c
         dt = 1.0_wp / 365.0_wp
         call init_bare_ground(poly, cfg, 1_ik)
         call add_cohort(poly, cfg, 1_ik, 2_ik, 0.5_wp, 3.0_wp)
         call finalize_init(poly)
         call cohort_deriv_alloc(poly%deriv, poly%cohort%n)
         !--- Shed a hair more leaf carbon than there is, as a rounded loss rate can.
         poly%deriv%d_leaf_carbon_dt(1)          = -poly%cohort%leaf_carbon(1) / dt * (1.0_wp + 1.0e-15_wp)
         poly%deriv%d_fineroot_carbon_dt(1)      = 0.0_wp
         poly%deriv%d_wood_carbon_dt(1)          = 0.01_wp
         poly%deriv%d_nonstructural_carbon_dt(1) = 0.0_wp
         poly%deriv%dln_nplant_dt(1)             = 0.0_wp
         call update_cohort_states(poly%cohort, poly%deriv, dt, cfg%demography%negligible_nplant)
         call check(poly%cohort%leaf_carbon(1) == 0.0_wp, 'applier: a full shed leaves no leaf carbon')
         call check(poly%cohort%leaf_area(1) == 0.0_wp, 'applier: and exactly no leaf area')
         call carbon_to_structure(poly%cohort%pft_table%allom(poly%cohort%pft(1)), poly%cohort%wood_carbon(1),        &
                                  poly%cohort%leaf_carbon(1), cfg%pft%wood_density(poly%cohort%pft(1)),     &
                                  poly%cohort%sla(1), diameter_c, h_c, ba_c, agb_c, la_c)
         call check(poly%cohort%diameter(1) == diameter_c .and. poly%cohort%height(1) == h_c                     &
                    .and. poly%cohort%agb(1) == agb_c, 'applier: geometry is the allometry of the carbon')

         !---~---
         !   An overdraw beyond round-off is an operator bug: the applier does not floor it (a
         ! floor would create the carbon it took), and the bounds guard names the pool.
         !---~---
         call init_bare_ground(poly, cfg, 1_ik)
         call add_cohort(poly, cfg, 1_ik, 2_ik, 0.5_wp, 3.0_wp)
         call finalize_init(poly)
         call cohort_deriv_alloc(poly%deriv, poly%cohort%n)
         poly%deriv%d_leaf_carbon_dt(1)          = 0.0_wp
         poly%deriv%d_fineroot_carbon_dt(1)      = 0.0_wp
         poly%deriv%d_wood_carbon_dt(1)          = 0.0_wp
         poly%deriv%d_nonstructural_carbon_dt(1) = -poly%cohort%nonstructural_carbon(1) / dt * 1.01_wp
         poly%deriv%dln_nplant_dt(1)             = 0.0_wp
         call check(cohort_bad_field(poly%cohort, 1_ik) == 0_ik, 'applier: the cohort starts in bounds')
         call update_cohort_states(poly%cohort, poly%deriv, dt, cfg%demography%negligible_nplant)
         call check(poly%cohort%nonstructural_carbon(1) < 0.0_wp, 'applier: a 1 % overdraw is not floored')
         call check(trim(cohort_field_name(cohort_bad_field(poly%cohort, 1_ik))) == 'nonstructural_carbon', &
                    'applier: the bounds guard names the overdrawn pool')
      end block

      !---~---
      !   The applier holds each tissue's temperature through its change of mass
      ! (update_cohort_states, through hold_cohort_tissue_temps; docs/science/
      ! vegetation_energy_dynamics.md eqs. (9)-(10)): the tissue made or lost came or went at the
      ! tissue's temperature. Wood that grows keeps its temperature, its energy rising by the new
      ! dry wood's heat at that temperature; a crown that sheds its last leaf, its water gone,
      ! holds no energy and takes its wood's temperature.
      !---~---
      block
         real(wp) :: dt, tl, tw, t_wood, e_wood, c_wood
         dt = 1.0_wp / 365.0_wp
         call init_bare_ground(poly, cfg, 1_ik)
         call add_cohort(poly, cfg, 1_ik, 1_ik, 0.3_wp, 20.0_wp)
         call finalize_init(poly)
         call cohort_tissue_temps(poly%cohort, 1_ik, tl, tw)
         call check(tl == poly%cohort%leaf_temp(1) .and. tw == poly%cohort%wood_temp(1),               &
                    'held temperatures: a cohort is born with the temperatures its energies give')
         t_wood = poly%cohort%wood_temp(1)
         e_wood = poly%cohort%wood_energy(1)
         c_wood = poly%cohort%wood_carbon(1)
         call cohort_deriv_alloc(poly%deriv, poly%cohort%n)
         poly%deriv%d_leaf_carbon_dt(1)          = 0.0_wp
         poly%deriv%d_fineroot_carbon_dt(1)      = 0.0_wp
         poly%deriv%d_wood_carbon_dt(1)          = 0.2_wp * c_wood / dt
         poly%deriv%d_nonstructural_carbon_dt(1) = 0.0_wp
         poly%deriv%dln_nplant_dt(1)             = 0.0_wp
         call update_cohort_states(poly%cohort, poly%deriv, dt, cfg%demography%negligible_nplant)
         call check(abs(poly%cohort%wood_temp(1) - t_wood) < 1.0e-10_wp,                              &
                    'held temperatures: wood that grows at its temperature keeps it')
         call check(abs(poly%cohort%wood_energy(1) - e_wood                                            &
                        - tissue_dry_heat_capacity(1.0_wp, poly%cohort%wood_carbon(1) - c_wood, tissue_c_wood_dry) &
                          * t_wood) <= 1.0e-9_wp * e_wood,                                             &
                    'held temperatures: and its energy rises by the new dry wood''s heat at that temperature')
         !--- The last leaf shed, as a rounded full shed is (it lands on 0), its water gone.
         poly%cohort%leaf_water_mass(1)          = 0.0_wp
         poly%deriv%d_leaf_carbon_dt(1)          = -poly%cohort%leaf_carbon(1) / dt * (1.0_wp + 1.0e-15_wp)
         poly%deriv%d_wood_carbon_dt(1)          = 0.0_wp
         call update_cohort_states(poly%cohort, poly%deriv, dt, cfg%demography%negligible_nplant)
         call check(poly%cohort%leaf_energy(1) == 0.0_wp, 'held temperatures: a leafless crown holds no energy')
         call check(poly%cohort%leaf_temp(1) == poly%cohort%wood_temp(1),                              &
                    'held temperatures: and takes its wood''s temperature')
      end block

      !---~---
      !   The driver's tendency follows the applier's rule: a step that empties a pool lands it on
      ! 0, and an overdraw reaches the applier as an overdraw, which the bounds guard names. A
      ! floor on the driver's tentative pool would create the carbon before the guard could see it.
      !---~---
      block
         type(slow_step_data_t) :: step
         real(wp) :: dt
         dt = 1.0_wp / 365.0_wp
         call init_bare_ground(poly, cfg, 1_ik)
         call add_cohort(poly, cfg, 1_ik, 2_ik, 0.5_wp, 3.0_wp)
         call finalize_init(poly)
         allocate(step%d_leaf(1), step%d_fineroot(1), step%d_wood(1), step%d_nonstructural(1))
         step%d_leaf(1)          = -poly%cohort%leaf_carbon(1) * (1.0_wp + 1.0e-15_wp)   ! a rounded full shed
         step%d_fineroot(1)      = 0.0_wp
         step%d_wood(1)          = 0.0_wp
         step%d_nonstructural(1) = -poly%cohort%nonstructural_carbon(1) * 1.01_wp        ! a 1 % overdraw
         call cohort_deriv_alloc(poly%deriv, poly%cohort%n)
         step%mortality = [0.0_wp]
         call update_cohort_derivatives(poly, step, dt, growth_window_steps(cfg), 1_ik)
         call update_cohort_states(poly%cohort, poly%deriv, dt, cfg%demography%negligible_nplant)
         call check(poly%cohort%leaf_carbon(1) == 0.0_wp, 'driver + applier: a rounded full shed lands on 0')
         call check(poly%cohort%nonstructural_carbon(1) < 0.0_wp,                                     &
                    'driver + applier: a 1 % overdraw reaches the applier, not floored on the way')
         call check(trim(cohort_field_name(cohort_bad_field(poly%cohort, 1_ik))) == 'nonstructural_carbon', &
                    'driver + applier: the bounds guard names the overdrawn pool')
      end block

      !---~---
      !   A density that declines to the floor ends ON it, which is where the cull takes a cohort.
      ! nplant * exp(log(floor/nplant)) is the floor only to an epsilon either side; a cohort an
      ! epsilon above the floor would never be culled, and would decline no further.
      !---~---
      block
         real(wp)    :: dt, n0
         integer(ik) :: k, n_on
         dt = 1.0_wp / 365.0_wp
         n_on = 0_ik
         do k = 1_ik, 200_ik
            !--- 200 starting densities across six decades, each aimed exactly at the floor.
            n0 = cfg%demography%negligible_nplant * 10.0_wp ** (6.0_wp * real(k, wp) / 200.0_wp)
            call init_bare_ground(poly, cfg, 1_ik)
            call add_cohort(poly, cfg, 1_ik, 2_ik, n0, 3.0_wp)
            call finalize_init(poly)
            call cohort_deriv_alloc(poly%deriv, poly%cohort%n)
            poly%deriv%d_leaf_carbon_dt(1)          = 0.0_wp
            poly%deriv%d_fineroot_carbon_dt(1)      = 0.0_wp
            poly%deriv%d_wood_carbon_dt(1)          = 0.0_wp
            poly%deriv%d_nonstructural_carbon_dt(1) = 0.0_wp
            poly%deriv%dln_nplant_dt(1)             = -(log(n0 / cfg%demography%negligible_nplant) / dt)
            call update_cohort_states(poly%cohort, poly%deriv, dt, cfg%demography%negligible_nplant)
            if (poly%cohort%nplant(1) == cfg%demography%negligible_nplant) n_on = n_on + 1_ik
         end do
         call check(n_on == 200_ik, 'applier: a decline aimed at the floor ends exactly on it')
      end block
   end subroutine run_commit


end module test_slow_update_commit

!---~---
!   The cull, terminate_cohorts, on ONE stand: the cohorts at or below the density floor go
! and the others stay (the cohort AT the floor is removed, the one a hair above it is kept);
! the removed cohorts' carbon is what the stand lost and reaches the patch litter, their
! water reaches the patch shed channel, and the tissue heat store falls; and their carbon is
! counted on the cull mortality row, not on the background or disturbance rows.
!---~---
module test_slow_update_cull
   use ed_kinds,                only : wp, ik
   use ed_constants,            only : yr_sec
   use ed_config,               only : ed_config_t
   use ed_polygon_state_vars,   only : polygon_t
   use ed_cohort_state_vars,    only : hold_cohort_tissue_temps
   use ed_diag_vars,            only : alloc_patch_diag, patch_diag_value, PA_MORT_C_BACKGROUND, PA_MORT_C_CULL,   &
                                       PA_MORT_C_DISTURB
   use ed_slow_update,          only : terminate_cohorts
   use ed_slow_state,           only : kill_report_t, kill_litter
   use ed_slow_ledger,          only : slow_store_t, slow_site_store, slow_tissue_energy, litter_carbon_total
   use ed_init_bare_ground,     only : init_bare_ground, add_cohort, finalize_init
   use ed_test_support,         only : banner, build_test_config, check, check_close
   implicit none
   private

   public :: run_cull

contains

   subroutine run_cull()
      type(ed_config_t)   :: cfg
      type(polygon_t)     :: poly
      type(kill_report_t) :: kills
      type(slow_store_t)  :: before, after
      logical, allocatable :: doomed(:)
      real(wp) :: floor_n, shed_water, shed_before, lit_before, kill_c, heat_before, heat_after
      real(wp) :: expect_c, expect_w, w_cohort
      integer(ik) :: i, n0

      call banner('the cull: removal, carbon and water to litter and the shed channel, the mortality row')
      cfg = build_test_config()
      !---~---
      !   soil_carbon_on is OFF: how much biomass died is demography, and the diagnostic row must
      ! not depend on the litter switch. The density floor is raised so a NORMAL cohort is
      ! culled: the alternative is a cohort so small its carbon is at the rounding floor, which
      ! would make the carbon assertions vacuous.
      !---~---
      cfg%soil_carbon%soil_carbon_on    = .false.
      cfg%demography%negligible_nplant = 0.30_wp
      floor_n = cfg%demography%negligible_nplant

      call init_bare_ground(poly, cfg, 1_ik)
      call add_cohort(poly, cfg, 1_ik, 2_ik, 0.20_wp, 20.0_wp)                       ! below the floor -> culled
      call add_cohort(poly, cfg, 1_ik, 2_ik, floor_n, 21.0_wp)                       ! AT the floor    -> culled
      call add_cohort(poly, cfg, 1_ik, 2_ik, nearest(floor_n, 1.0_wp), 22.0_wp)      ! a hair above    -> kept
      call add_cohort(poly, cfg, 1_ik, 2_ik, 0.50_wp, 23.0_wp)                       ! above it        -> kept
      call finalize_init(poly)
      !--- Arm the per-patch diagnostic block as a real run does, with a slow step's weight.
      call alloc_patch_diag(poly%patch%diag, poly%patch%n + 2_ik, .true.)
      poly%patch%diag%n = poly%patch%n
      poly%patch%diag%w(1:poly%patch%diag%cap) = cfg%dt_slow
      !--- Every cohort holds water and heat, so the cull has something to hand on.
      poly%cohort%leaf_water_mass(1:poly%cohort%n) = 0.02_wp
      poly%cohort%wood_water_mass(1:poly%cohort%n) = 0.05_wp
      poly%cohort%leaf_surf_water(1:poly%cohort%n) = 0.01_wp
      poly%cohort%wood_surf_water(1:poly%cohort%n) = 0.03_wp
      poly%cohort%leaf_temp(1:poly%cohort%n)       = 291.0_wp
      poly%cohort%wood_temp(1:poly%cohort%n)       = 289.0_wp
      do i = 1_ik, poly%cohort%n
         call hold_cohort_tissue_temps(poly%cohort, i)
      end do

      n0 = poly%cohort%n
      allocate(doomed(n0))
      doomed = .not. (poly%cohort%nplant(1:n0) > floor_n)
      call check(all(poly%cohort%nplant(1:n0) * poly%cohort%agb(1:n0) >= cfg%demography%min_cohort_carbon),     &
                 'cull fixture: every cohort clears the carbon floor, so only the density floor acts')
      call check(count(doomed) == 2_ik, 'cull fixture: the cohorts below and AT the floor are doomed')
      expect_c = 0.0_wp
      expect_w = 0.0_wp
      do i = 1_ik, n0
         if (.not. doomed(i)) cycle
         expect_c = expect_c + poly%cohort%nplant(i) * (poly%cohort%leaf_carbon(i) + poly%cohort%fineroot_carbon(i)  &
                                                     + poly%cohort%wood_carbon(i) + poly%cohort%nonstructural_carbon(i))
         w_cohort = poly%cohort%leaf_water_mass(i) + poly%cohort%wood_water_mass(i)                              &
                  + poly%cohort%leaf_surf_water(i) + poly%cohort%wood_surf_water(i)
         expect_w = expect_w + poly%cohort%nplant(i) * w_cohort
      end do
      call check(expect_c > 0.0_wp, 'cull fixture: the doomed cohorts carry carbon')
      shed_before = poly%patch%shed_water_rate(1)
      heat_before = slow_tissue_energy(poly)
      before      = slow_site_store(poly, cfg)
      lit_before  = litter_carbon_total(poly, poly%patch%litter_in)

      call terminate_cohorts(poly, cfg, shed_water, kills)
      call kill_litter(poly, kills, kill_c)
      after = slow_site_store(poly, cfg)

      !--- Removal: the cohorts at and below the floor go, and every survivor is above it.
      call check(poly%cohort%n == n0 - 2_ik, 'cull: exactly the two cohorts at or below the floor are removed')
      call check(all(poly%cohort%nplant(1:poly%cohort%n) > floor_n),                                      &
                 'cull: the cohort AT the floor is removed, the one above stays')

      !--- Its carbon: what the stand lost is what the cull reports, and it reaches the patch's litter.
      call check(kill_c > 0.0_wp, 'cull: the culled cohorts carried carbon')
      call check_close(before%carbon - after%carbon, kill_c, 1.0e-12_wp,                                   &
                       'cull: the carbon it reports is the carbon the stand lost')
      call check_close(litter_carbon_total(poly, poly%patch%litter_in) - lit_before, kill_c, 1.0e-12_wp,   &
                       'cull: its carbon reaches the patch litter')

      !--- Its water: reported, and delivered to the patch's shed channel, not the void.
      call check_close(shed_water, poly%patch%area(1) * expect_w, 1.0e-12_wp,                              &
                       'cull: reports the tissue + surface water it carried')
      call check_close(poly%patch%shed_water_rate(1) - shed_before, expect_w / cfg%dt_slow, 1.0e-12_wp,    &
                       'cull: the water reaches the patch shed channel, not the void')
      !---~---
      !   The cull's tissue HEAT is not reported by the operator: it is one part of the phase's
      ! thermal-mass change, which the driver brackets with slow_tissue_energy. Assert that the
      ! store SEES the loss, which is what makes that bracket able to declare it.
      !---~---
      heat_after = slow_tissue_energy(poly)
      call check(heat_after < heat_before, 'cull: the tissue heat store falls when a cohort goes')

      !--- The mortality row: the cull's carbon, and not also another pathway's.
      call check_close(site_amount(poly, cfg, PA_MORT_C_CULL), expect_c, 1.0e-12_wp,                       &
                       'PA_MORT_C_CULL == the culled cohorts'' every pool x its density')
      call check_close(site_amount(poly, cfg, PA_MORT_C_BACKGROUND), 0.0_wp, 1.0e-12_wp,                   &
                       'a cull is not also counted as background mortality')
      call check_close(site_amount(poly, cfg, PA_MORT_C_DISTURB), 0.0_wp, 1.0e-12_wp,                      &
                       'a cull is not also counted as disturbance mortality')
   end subroutine run_cull

   !---~---
   !   Site total of a patch diagnostic: Sum(area * value), the aggregation the output layer
   ! performs, times the elapsed years to turn the declared [kgC/m2/yr] rate back into the
   ! amount that flowed.
   !---~---
   real(wp) function site_amount(poly, cfg, slot) result(a)
      type(polygon_t),   intent(in) :: poly
      type(ed_config_t), intent(in) :: cfg
      integer(ik),       intent(in) :: slot
      real(wp)    :: x(16)
      integer(ik) :: n, p
      call patch_diag_value(poly%patch%diag, slot, x, n)
      a = 0.0_wp
      do p = 1_ik, n
         a = a + poly%patch%area(p) * x(p)
      end do
      a = a * (cfg%dt_slow / yr_sec)
   end function site_amount

end module test_slow_update_cull

!---~---
!   Cohort fusion and fission: what each conserves, the tolerance, the lockstep sort, carbon
! and leaf area through a fusion, geometry's one writer, the bounds guard and the growth
! window.
!---~---
module test_slow_update_cohorts
   use ed_kinds,             only : wp, ik
   use ed_constants,         only : pio4
   use ed_config,            only : ed_config_t
   use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan
   use ed_cohort_state_vars,            only : set_cohort_size, cohort_tissue_heat_capacity, set_cohort_size_from_carbon, &
                                               cohort_bad_field, cohort_field_name, cohort_deriv_block, cohort_deriv_alloc, &
                                               init_cohort, hold_cohort_tissue_temps
   use ed_polygon_state_vars,           only : polygon_t
   use ed_slow_update,   only : fill_cohort_deriv, fuse_2_cohorts, fuse_cohorts, split_cohorts,      &
                                max_cohort_count
   use ed_init_bare_ground, only : init_bare_ground, add_cohort, finalize_init
   use ed_output_reduce, only : total_nplant, total_agb
   use ed_diag_vars,        only : alloc_cohort_diag, cohort_diag_value, CO_LEAF_TEMP, CO_WOOD_TEMP
   use ed_allometry_lib,   only : storage_carbon_target
   use ed_test_support, only : banner, build_test_config, check, check_close
   implicit none
   private

   public :: run_cohort_operators

   type(ed_config_t) :: cfg
   type(polygon_t)  :: poly
   real(wp)            :: agb_tot, n0, agb0, diameter_avg
   real(wp)            :: wr, wd, leafmass_exp, woodmass_exp, ltemp_exp, wtemp_exp
   real(wp)            :: cl1, cw1, cl2, cw2, clf, cwf, e_leaf0, e_wood0
   real(wp) :: np1, np2, xdiag(4), surf_water0, e_sum0
   integer(ik) :: ndiag
   integer(ik)         :: j, pf

contains

   subroutine run_cohort_operators()
      call banner('cohort fusion/fission conservation')
      cfg = build_test_config()

      !--- 1. fuse_2_cohorts conserves N and AGB; diameter is re-derived, not averaged.
      call init_bare_ground(poly, cfg, 1_ik)
      call add_cohort(poly, cfg, 1_ik, 1_ik, 0.5_wp, 10.0_wp)
      call add_cohort(poly, cfg, 1_ik, 1_ik, 0.3_wp, 12.0_wp)
      call finalize_init(poly)                          ! sorted: index 1 = taller (diameter 12)
      agb_tot = poly%cohort%nplant(1)*poly%cohort%agb(1) + poly%cohort%nplant(2)*poly%cohort%agb(2)
      diameter_avg = 0.5_wp*(poly%cohort%diameter(1) + poly%cohort%diameter(2))
      !---~---
      !   Seed distinct fast state + predict the merge. The tissue TEMPERATURES are intensive per
      ! unit HEAT CAPACITY, so they fuse on the capacity that carries them -- what that conserves
      ! is the tissue ENERGY, which is asserted directly below as well as through the formula.
      ! A leaf-area weighting is roughly right for leaves and wrong for wood (whose capacity
      ! follows wood carbon and the sapwood ring, not leaf area).
      ! leaf_water_mass/wood_water_mass are EXTENSIVE like AGB (nplant-weighted, so the fused
      ! site-TOTAL water is conserved -- leaf-area-weighting them would not conserve it).
      !---~---
      poly%cohort%leaf_water_mass(1) = 2.0_wp
      poly%cohort%leaf_water_mass(2) = 5.0_wp
      poly%cohort%wood_water_mass(1) = 3.0_wp
      poly%cohort%wood_water_mass(2) = 7.0_wp
      poly%cohort%leaf_temp(1) = 300.0_wp
      poly%cohort%leaf_temp(2) = 305.0_wp
      poly%cohort%wood_temp(1) = 298.0_wp
      poly%cohort%wood_temp(2) = 306.0_wp
      !---~---
      !   And the surface water [kg/plant]: nplant-weighted like the tissue water, and part of the
      ! tissues' heat capacity, so set before the energies.
      !---~---
      poly%cohort%leaf_surf_water(1) = 0.02_wp
      poly%cohort%leaf_surf_water(2) = 0.06_wp
      poly%cohort%wood_surf_water(1) = 0.01_wp
      poly%cohort%wood_surf_water(2) = 0.00_wp
      !--- ...through their energies, the state: each tissue holds what it does at those temperatures.
      call hold_cohort_tissue_temps(poly%cohort, 1_ik)
      call hold_cohort_tissue_temps(poly%cohort, 2_ik)
      e_sum0 = poly%cohort%nplant(1) * (poly%cohort%leaf_energy(1) + poly%cohort%wood_energy(1))         &
             + poly%cohort%nplant(2) * (poly%cohort%leaf_energy(2) + poly%cohort%wood_energy(2))
      !---~---
      !   The four per-plant flux accumulators are EXTENSIVE too. Assert them, so the declared
      ! policy in fuse_cohort_fast_state has a witness for every kind it names.
      !---~---
      poly%cohort%gpp_accum(1)       = 1.0_wp
      poly%cohort%gpp_accum(2)       = 4.0_wp
      poly%cohort%leaf_resp_accum(1) = 0.2_wp
      poly%cohort%leaf_resp_accum(2) = 0.9_wp
      poly%cohort%stem_resp_accum(1) = 0.1_wp
      poly%cohort%stem_resp_accum(2) = 0.6_wp
      poly%cohort%root_resp_accum(1) = 0.3_wp
      poly%cohort%root_resp_accum(2) = 0.8_wp
      wr = poly%cohort%nplant(1) * poly%cohort%leaf_area(1)
      wd = poly%cohort%nplant(2) * poly%cohort%leaf_area(2)
      np1 = poly%cohort%nplant(1)
      np2 = poly%cohort%nplant(2)                                 ! captured BEFORE the fuse
      leafmass_exp = (poly%cohort%nplant(1)*2.0_wp + poly%cohort%nplant(2)*5.0_wp)                     &
                   / (poly%cohort%nplant(1) + poly%cohort%nplant(2))
      woodmass_exp = (poly%cohort%nplant(1)*3.0_wp + poly%cohort%nplant(2)*7.0_wp)                     &
                   / (poly%cohort%nplant(1) + poly%cohort%nplant(2))
      call cohort_tissue_heat_capacity(poly%cohort, 1_ik, cl1, cw1)
      call cohort_tissue_heat_capacity(poly%cohort, 2_ik, cl2, cw2)
      ltemp_exp = (cl1*300.0_wp + cl2*305.0_wp) / (cl1 + cl2)
      wtemp_exp = (cw1*298.0_wp + cw2*306.0_wp) / (cw1 + cw2)
      e_leaf0   = cl1*300.0_wp + cl2*305.0_wp
      e_wood0   = cw1*298.0_wp + cw2*306.0_wp
      !---~---
      !   The cohort DIAGNOSTIC block, holding one sample of the same tissue temperatures, must fuse
      ! them on the same weights as the prognostic state, so the two agree after the merge.
      !---~---
      call alloc_cohort_diag(poly%cohort%diag, poly%cohort%cap, .true.)
      poly%cohort%diag%n = 2_ik
      poly%cohort%diag%v(CO_LEAF_TEMP, 1:2) = [300.0_wp, 305.0_wp]
      poly%cohort%diag%v(CO_WOOD_TEMP, 1:2) = [298.0_wp, 306.0_wp]
      poly%cohort%diag%w(1:2) = 1.0_wp
      call fuse_2_cohorts(poly, 1_ik, 2_ik, cfg%demography%conservation_tol)
      call check_close(poly%cohort%nplant(1), 0.8_wp, 1.0e-12_wp, 'fused nplant must be summed')
      call check_close(poly%cohort%nplant(1)*poly%cohort%agb(1), agb_tot, 1.0e-12_wp,                  &
                       'fused total AGB not conserved')
      call check_close(poly%cohort%basal_area(1), pio4*poly%cohort%diameter(1)**2, 1.0e-12_wp,              &
                       'basal area inconsistent with re-derived diameter')
      call check(abs(poly%cohort%diameter(1) - diameter_avg) > 1.0e-6_wp, 'diameter must NOT be a plain average')
      call check_close(poly%cohort%leaf_water_mass(1), leafmass_exp, 1.0e-12_wp,                       &
                       'leaf_water_mass not nplant-weighted (extensive) on cohort fusion')
      call check_close(poly%cohort%wood_water_mass(1), woodmass_exp, 1.0e-12_wp,                       &
                       'wood_water_mass not nplant-weighted (extensive) on cohort fusion')
      call check_close(poly%cohort%leaf_surf_water(1), (np1*0.02_wp + np2*0.06_wp) / (np1 + np2), 1.0e-12_wp, &
                       'leaf_surf_water not nplant-weighted (extensive) on cohort fusion')
      call check_close(poly%cohort%wood_surf_water(1), np1*0.01_wp / (np1 + np2), 1.0e-12_wp,          &
                       'wood_surf_water not nplant-weighted (extensive) on cohort fusion')
      call check_close(poly%cohort%leaf_temp(1), ltemp_exp, 1.0e-9_wp,                                 &
                       'leaf_temp not heat-capacity-weighted on cohort fusion')
      call check_close(poly%cohort%wood_temp(1), wtemp_exp, 1.0e-9_wp,                                 &
                       'wood_temp not heat-capacity-weighted on cohort fusion')
      call cohort_diag_value(poly%cohort%diag, CO_LEAF_TEMP, xdiag, ndiag, 0.0_wp)
      call check_close(xdiag(1), poly%cohort%leaf_temp(1), 1.0e-9_wp,                                  &
                       'diagnostic leaf temperature fuses as the prognostic one (leaf heat capacity)')
      call cohort_diag_value(poly%cohort%diag, CO_WOOD_TEMP, xdiag, ndiag, 0.0_wp)
      call check_close(xdiag(1), poly%cohort%wood_temp(1), 1.0e-9_wp,                                  &
                       'diagnostic wood temperature fuses as the prognostic one (wood heat capacity)')
      !---~---
      !   The formulae above are the MEANS to this end: the merged tissue must hold the energy the
      ! two cohorts held. Asserted separately so a future change of weighting is judged on what
      ! it conserves, not on whether it matches today's expression. Both capacities are additive
      ! through the merge (the carbon pools and the tissue waters are all nplant-weighted), so
      ! both energies close exactly.
      !---~---
      call cohort_tissue_heat_capacity(poly%cohort, 1_ik, clf, cwf)
      call check_close(clf*poly%cohort%leaf_temp(1), e_leaf0, 1.0e-12_wp,                              &
                       'cohort fusion must conserve LEAF tissue energy exactly')
      call check_close(cwf*poly%cohort%wood_temp(1), e_wood0, 1.0e-12_wp,                              &
                       'cohort fusion must conserve WOOD tissue energy exactly')
      call check_close(poly%cohort%nplant(1) * (poly%cohort%leaf_energy(1) + poly%cohort%wood_energy(1)),   &
                       e_sum0, 1.0e-12_wp, 'cohort fusion sums the tissue energies, the state')
      block
         real(wp) :: nt
         nt = np1 + np2
         call check_close(poly%cohort%gpp_accum(1),       (np1*1.0_wp + np2*4.0_wp)/nt, 1.0e-12_wp,      &
                          'gpp_accum not nplant-weighted (extensive) on cohort fusion')
         call check_close(poly%cohort%leaf_resp_accum(1), (np1*0.2_wp + np2*0.9_wp)/nt, 1.0e-12_wp,      &
                          'leaf_resp_accum not nplant-weighted (extensive) on cohort fusion')
         call check_close(poly%cohort%stem_resp_accum(1), (np1*0.1_wp + np2*0.6_wp)/nt, 1.0e-12_wp,      &
                          'stem_resp_accum not nplant-weighted (extensive) on cohort fusion')
         call check_close(poly%cohort%root_resp_accum(1), (np1*0.3_wp + np2*0.8_wp)/nt, 1.0e-12_wp,      &
                          'root_resp_accum not nplant-weighted (extensive) on cohort fusion')
      end block

      !--- 2. fuse_cohorts reduces count to <= max_cohort, conserving N and AGB.
      call init_bare_ground(poly, cfg, 1_ik)
      do j = 1_ik, 200_ik
         !--- Low density so per-cohort LAI stays well under cohort_lai_cap (realistic).
         call add_cohort(poly, cfg, 1_ik, 1_ik, 2.0e-4_wp, 2.0_wp + 0.55_wp*real(j-1_ik, wp))  ! 2..111 cm
      end do
      call finalize_init(poly)
      n0   = total_nplant(poly)
      agb0 = total_agb(poly)
      call fuse_cohorts(poly, cfg)
      call check(max_cohort_count(poly) <= abs(cfg%demography%max_cohort), 'fusion did not reach max_cohort')
      call check_close(total_nplant(poly), n0,   1.0e-10_wp, 'fusion broke nplant conservation')
      call check_close(total_agb(poly),    agb0, cfg%demography%conservation_tol, 'fusion broke AGB conservation')

      !---~---
      !   2b. The fusion tolerance is a share of the patch's top height. Two saplings 1.0 and 1.1 cm
      ! wide (about 0.15 m apart) stay apart in a stand of saplings, where 0.02 of the top is
      ! about 5 cm, and merge once the patch holds a 60 cm tree, where it is about 0.6 m.
      !---~---
      call init_bare_ground(poly, cfg, 1_ik)
      call add_cohort(poly, cfg, 1_ik, 1_ik, 0.05_wp, 1.0_wp)
      call add_cohort(poly, cfg, 1_ik, 1_ik, 0.05_wp, 1.1_wp)
      call finalize_init(poly)
      call fuse_cohorts(poly, cfg)
      call check(poly%cohort%n == 2_ik, 'saplings 0.15 m apart merged in a sapling stand')
      call init_bare_ground(poly, cfg, 1_ik)
      call add_cohort(poly, cfg, 1_ik, 1_ik, 0.05_wp, 1.0_wp)
      call add_cohort(poly, cfg, 1_ik, 1_ik, 0.05_wp, 1.1_wp)
      call add_cohort(poly, cfg, 1_ik, 1_ik, 1.0e-3_wp, 60.0_wp)
      call finalize_init(poly)
      call fuse_cohorts(poly, cfg)
      call check(poly%cohort%n == 2_ik, 'saplings 0.15 m apart not merged under a 60 cm tree')

      !--- 3. split_cohorts conserves N and AGB and increases the count.
      call init_bare_ground(poly, cfg, 1_ik)
      call add_cohort(poly, cfg, 1_ik, 3_ik, 2.0_wp, 50.0_wp)   ! nplant*leaf_area >> cohort_lai_cap
      call finalize_init(poly)
      n0   = total_nplant(poly)
      agb0 = total_agb(poly)
      !---~---
      !   The surface water is per plant: each daughter keeps its parent's, so the patch's
      ! surface water is what it was.
      !---~---
      poly%cohort%leaf_surf_water(1) = 0.30_wp
      poly%cohort%wood_surf_water(1) = 0.05_wp
      surf_water0 = poly%cohort%nplant(1) * 0.35_wp
      !---~---
      !   The tissues away from their birth temperature, held to their energies, surface water included:
      ! each daughter keeps its parent's temperatures (the wood carbon it gained or lost held at
      ! them), and together they hold the parent's tissue energy.
      !---~---
      poly%cohort%leaf_temp(1) = 301.0_wp
      poly%cohort%wood_temp(1) = 296.0_wp
      call hold_cohort_tissue_temps(poly%cohort, 1_ik)
      ltemp_exp = poly%cohort%leaf_temp(1)
      wtemp_exp = poly%cohort%wood_temp(1)
      e_sum0    = poly%cohort%nplant(1) * (poly%cohort%leaf_energy(1) + poly%cohort%wood_energy(1))
      call split_cohorts(poly, cfg)
      call check(poly%cohort%n >= 2_ik, 'split did not create a second cohort')
      call check_close(total_nplant(poly), n0,   1.0e-12_wp, 'split broke nplant conservation')
      call check_close(total_agb(poly),    agb0, cfg%demography%conservation_tol, 'split broke AGB conservation')
      call check_close(sum(poly%cohort%nplant(1:poly%cohort%n) * (poly%cohort%leaf_surf_water(1:poly%cohort%n)        &
                                                                + poly%cohort%wood_surf_water(1:poly%cohort%n))),   &
                       surf_water0, 1.0e-12_wp, 'split broke canopy surface water conservation')
      do j = 1_ik, poly%cohort%n
         call check(abs(poly%cohort%leaf_temp(j) - ltemp_exp) < 1.0e-9_wp .and.                            &
                    abs(poly%cohort%wood_temp(j) - wtemp_exp) < 1.0e-9_wp,                                 &
                    'split: a daughter lost its parent''s tissue temperatures')
      end do
      call check_close(sum(poly%cohort%nplant(1:poly%cohort%n) * (poly%cohort%leaf_energy(1:poly%cohort%n)            &
                                                                + poly%cohort%wood_energy(1:poly%cohort%n))),       &
                       e_sum0, 1.0e-12_wp, 'split broke tissue energy conservation')

      !---~---
      !   4. Carbon pools/traits thread correctly through the lockstep sort reorder.
      ! 3 PFTs (sla 16/13/10) are inserted then height-sorted (reordered); re-deriving with
      ! each cohort's THREADED p_sla / p_aboveground_frac must reproduce its own PFT's
      ! on-allometry pools -- a mis-threaded per-cohort trait would misalign them.
      !---~---
      call init_bare_ground(poly, cfg, 1_ik)
      call add_cohort(poly, cfg, 1_ik, 1_ik, 1.0e-3_wp,  8.0_wp)   ! PFT 1 (shortest)
      call add_cohort(poly, cfg, 1_ik, 2_ik, 1.0e-3_wp, 40.0_wp)   ! PFT 2 (tallest -> sorts first)
      call add_cohort(poly, cfg, 1_ik, 3_ik, 1.0e-3_wp, 20.0_wp)   ! PFT 3
      call finalize_init(poly)                                     ! sort_cohorts reorders EVERY field
      do j = 1_ik, poly%cohort%n
         call set_cohort_size(poly%cohort, j)                      ! re-derive with the threaded traits
         pf = poly%cohort%pft(j)
         call check_close(poly%cohort%leaf_carbon(j) * cfg%pft%sla(pf), poly%cohort%leaf_area(j),        &
                          1.0e-9_wp, 'leaf_carbon*sla(pft) /= leaf_area after reorder (trait mis-threaded?)')
         call check_close(poly%cohort%wood_carbon(j) * cfg%pft%allom(pf)%aboveground_frac, poly%cohort%agb(j), &
                          1.0e-9_wp, 'wood_carbon*aboveground_frac(pft) /= agb after reorder')
      end do

      !---~---
      !   5. Fusion conserves the FOUR prognostic carbon pools: the storage buffer is
      ! nplant-weighted and CARRIED, not snapped back onto allometry (set_cohort_size_from_carbon
      ! path); the empirical set_cohort_size would reset the pools from size.
      !---~---
      block
         real(wp) :: lc_t, fc_t, wc_t, nc_t, nr5, nd5, alloc_store
         call init_bare_ground(poly, cfg, 1_ik)
         call add_cohort(poly, cfg, 1_ik, 1_ik, 0.5_wp, 10.0_wp)
         call add_cohort(poly, cfg, 1_ik, 1_ik, 0.3_wp, 12.0_wp)
         call finalize_init(poly)
         !--- Push one cohort's storage OFF allometry (the starvation buffer a reset would lose).
         poly%cohort%nonstructural_carbon(1) = 3.0_wp * poly%cohort%nonstructural_carbon(1)
         nr5 = poly%cohort%nplant(1)
         nd5 = poly%cohort%nplant(2)
         lc_t = nr5*poly%cohort%leaf_carbon(1)          + nd5*poly%cohort%leaf_carbon(2)
         fc_t = nr5*poly%cohort%fineroot_carbon(1)      + nd5*poly%cohort%fineroot_carbon(2)
         wc_t = nr5*poly%cohort%wood_carbon(1)          + nd5*poly%cohort%wood_carbon(2)
         nc_t = nr5*poly%cohort%nonstructural_carbon(1) + nd5*poly%cohort%nonstructural_carbon(2)
         call fuse_2_cohorts(poly, 1_ik, 2_ik, cfg%demography%conservation_tol)
         call check_close(poly%cohort%nplant(1)*poly%cohort%leaf_carbon(1),          lc_t, 1.0e-9_wp, &
                          'carbon fuse: leaf_carbon not conserved')
         call check_close(poly%cohort%nplant(1)*poly%cohort%fineroot_carbon(1),      fc_t, 1.0e-9_wp, &
                          'carbon fuse: fineroot_carbon not conserved')
         call check_close(poly%cohort%nplant(1)*poly%cohort%wood_carbon(1),          wc_t, 1.0e-9_wp, &
                          'carbon fuse: wood_carbon not conserved')
         call check_close(poly%cohort%nplant(1)*poly%cohort%nonstructural_carbon(1), nc_t, 1.0e-9_wp, &
                          'carbon fuse: nonstructural (storage) not conserved')
         !--- Prove storage was CARRIED, not reset to the allometric storage target.
         alloc_store = storage_carbon_target(cfg%pft%storage_cushion(1), poly%cohort%leaf_carbon(1),   &
                                             poly%cohort%fineroot_carbon(1))
         call check(abs(poly%cohort%nonstructural_carbon(1) - alloc_store) > 1.0e-6_wp,               &
                    'carbon fuse must CARRY off-allometry storage, not snap it to allometry')
      end block

      !---~---
      !   6. Fusion of cohorts with different SLA conserves leaf AREA: sla blends on leaf
      ! carbon, the quantity it converts, so sum(nplant*leaf_carbon*sla) is what the fused
      ! cohort shows. A leaf-area-weighted sla would give sum(LA*sla)/sum(LA) instead. The leaf
      ! turnover rate is the share of the leaf carbon lost a year, so it too blends on leaf
      ! carbon, and the fused cohort loses the leaf carbon its two parents did; with the two
      ! SLAs differing, a leaf-area weight would not.
      !---~---
      block
         real(wp) :: lai0, loss0
         call init_bare_ground(poly, cfg, 1_ik)
         call add_cohort(poly, cfg, 1_ik, 1_ik, 0.5_wp, 10.0_wp)
         call add_cohort(poly, cfg, 1_ik, 1_ik, 0.3_wp, 12.0_wp)
         call finalize_init(poly)
         poly%cohort%sla(1) = 12.0_wp
         poly%cohort%sla(2) = 24.0_wp                                     ! shade-acclimated donor
         poly%cohort%leaf_turnover_rate(1) = 1.0_wp
         poly%cohort%leaf_turnover_rate(2) = 0.4_wp
         call set_cohort_size_from_carbon(poly%cohort, 1_ik)
         call set_cohort_size_from_carbon(poly%cohort, 2_ik)
         lai0 = poly%cohort%nplant(1)*poly%cohort%leaf_area(1) + poly%cohort%nplant(2)*poly%cohort%leaf_area(2)
         loss0 = poly%cohort%nplant(1)*poly%cohort%leaf_carbon(1)*poly%cohort%leaf_turnover_rate(1)       &
               + poly%cohort%nplant(2)*poly%cohort%leaf_carbon(2)*poly%cohort%leaf_turnover_rate(2)
         call fuse_2_cohorts(poly, 1_ik, 2_ik, cfg%demography%conservation_tol)
         call check_close(poly%cohort%nplant(1)*poly%cohort%leaf_area(1), lai0, 1.0e-12_wp,              &
                          'fusion of cohorts with different SLA must conserve leaf area')
         call check_close(poly%cohort%nplant(1)*poly%cohort%leaf_carbon(1)*poly%cohort%leaf_turnover_rate(1), &
                          loss0, 1.0e-12_wp, 'fusion must conserve the leaf carbon turned over a year')
         !---~---
         !   The same at any size: two LEAFLESS cohorts, whose leaf carbon has decayed to ~1e-193
         ! (as in a BCI run). A blend that skipped weights below 1e-30 would keep one SLA here.
         !---~---
         call init_bare_ground(poly, cfg, 1_ik)
         call add_cohort(poly, cfg, 1_ik, 1_ik, 0.5_wp, 10.0_wp)
         call add_cohort(poly, cfg, 1_ik, 1_ik, 0.3_wp, 12.0_wp)
         call finalize_init(poly)
         poly%cohort%sla(1) = 12.0_wp
         poly%cohort%sla(2) = 24.0_wp
         poly%cohort%leaf_carbon(1) = 1.0e-193_wp
         poly%cohort%leaf_carbon(2) = 3.0e-193_wp
         call set_cohort_size_from_carbon(poly%cohort, 1_ik)
         call set_cohort_size_from_carbon(poly%cohort, 2_ik)
         lai0 = poly%cohort%nplant(1)*poly%cohort%leaf_area(1) + poly%cohort%nplant(2)*poly%cohort%leaf_area(2)
         call fuse_2_cohorts(poly, 1_ik, 2_ik, cfg%demography%conservation_tol)
         call check(abs(poly%cohort%nplant(1)*poly%cohort%leaf_area(1) - lai0) <= 1.0e-12_wp * lai0,      &
                    'fusion of leafless cohorts with different SLA must conserve their leaf area too')
      end block

      !---~---
      !   7. Geometry has ONE writer: a cohort placed on the allometry from its diameter carries
      ! exactly the geometry its carbon gives, so a restart that re-derives it gets the same bits.
      !---~---
      block
         real(wp) :: g0(5)
         call init_bare_ground(poly, cfg, 1_ik)
         call add_cohort(poly, cfg, 1_ik, 2_ik, 0.4_wp, 17.3_wp)
         call finalize_init(poly)
         g0 = [poly%cohort%diameter(1), poly%cohort%height(1), poly%cohort%basal_area(1),                    &
               poly%cohort%agb(1), poly%cohort%leaf_area(1)]
         call set_cohort_size_from_carbon(poly%cohort, 1_ik)
         call check(all([poly%cohort%diameter(1), poly%cohort%height(1), poly%cohort%basal_area(1),          &
                         poly%cohort%agb(1), poly%cohort%leaf_area(1)] == g0),                          &
                    'birth geometry must be the geometry derived from the birth carbon, bit for bit')

         !--- 8. The bounds guard names the first field out of bounds, and passes a sound cohort.
         call check(cohort_bad_field(poly%cohort, 1_ik) == 0_ik, 'a fresh cohort is in bounds')
         poly%cohort%leaf_surf_water(1) = -1.0e-30_wp
         call check(trim(cohort_field_name(cohort_bad_field(poly%cohort, 1_ik))) == 'leaf_surf_water',  &
                    'negative leaf surface water is out of bounds, however small')
         poly%cohort%nplant(1) = ieee_value(1.0_wp, ieee_quiet_nan)
         call check(trim(cohort_field_name(cohort_bad_field(poly%cohort, 1_ik))) == 'nplant',           &
                    'a NaN density is out of bounds, and checked first')
      end block

      !---~---
      !   9. The growth window's sum is the buffer's: once a large sample has been evicted, a
      ! window of zeros averages exactly zero; and a recruit in a reused slot starts empty.
      !---~---
      block
         type(cohort_deriv_block) :: deriv
         integer(ik) :: k, pos, nwin
         real(wp)    :: sample
         call init_bare_ground(poly, cfg, 1_ik)
         call add_cohort(poly, cfg, 1_ik, 1_ik, 0.4_wp, 17.3_wp)
         call finalize_init(poly)
         nwin = int(size(poly%cohort%growth_hist, 1), ik)
         call cohort_deriv_alloc(deriv, poly%cohort%n)
         pos = 0_ik
         do k = 1_ik, 3_ik * nwin
            pos = mod(pos, nwin) + 1_ik
            sample = 0.0_wp
            if (k <= 2_ik * nwin) sample = 0.1_wp
            if (k == 1_ik)        sample = 1.0e8_wp
            call fill_cohort_deriv(poly%cohort, 1_ik, deriv, cfg%dt_years, 0.0_wp, sample,             &
                                   poly%cohort%leaf_carbon(1), poly%cohort%fineroot_carbon(1),         &
                                   poly%cohort%wood_carbon(1), poly%cohort%nonstructural_carbon(1),    &
                                   nwin, pos)
         end do
         call check(poly%cohort%growth_avg(1) == 0.0_wp,                                                &
                    'a window of zero growth averages exactly zero after a large sample left it')
         call check(poly%cohort%growth_accum(1) == sum(poly%cohort%growth_hist(1:nwin, 1)),             &
                    'the window''s sum is the buffer''s')
         !--- Any birth state: the window is the point.
         call init_cohort(poly%cohort, 1_ik, cfg%pft, 1_ik, 1_ik, 0.1_wp, 1.0_wp, 288.15_wp, -0.1_wp)
         call check(all(poly%cohort%growth_hist(1:nwin, 1) == 0.0_wp) .and.                             &
                    poly%cohort%growth_count(1) == 0_ik, 'a recruit in a reused slot starts with an empty window')
      end block
   end subroutine run_cohort_operators


end module test_slow_update_cohorts

!---~---
!   The ground's surface layers as a gap or a fusion blends them: a ground surface stamped with
! a pack and a litter, each where asked; the check that a blend holds each of its
! extensive fields as the weighted mix of two; and a stand's fields per unit area of its site.
!---~---
module test_slow_update_ground
   use ed_kinds,                 only : wp, ik
   use ed_therm_lib,             only : temp_to_internal_energy
   use ed_polygon_state_vars,    only : polygon_t
   use ed_patch_state_vars,      only : ground_surface_state_t, surface_layer_energy_at, set_surface_layer_depth,   &
                                        surface_layer_of
   use ed_ground_surface_params, only : ground_surface_layer_params_t, LITTER_LAYER, WATER_LAYER, N_POROUS
   use ed_test_support,          only : check_close
   implicit none
   private
   public :: ground_layers, check_ground_mix, ground_totals, N_GROUND_FIELD

   !--- The extensive fields: the water layer's water, energy and depth, then each porous layer's matter, water, energy.
   integer(ik), parameter :: N_GROUND_FIELD = 3_ik + 3_ik * N_POROUS
   character(len=*), parameter :: FIELD_NAME(N_GROUND_FIELD) = [character(len=24) ::                          &
      'the water layer''s water', 'the water layer''s energy', 'the water layer''s depth',                       &
      'the litter''s matter', 'the litter''s water', 'the litter''s energy']

contains

   !---~---
   !   A ground surface holding, where asked, a pack of 40 kg/m2 at 265 K and 16 cm deep, and 1.35
   ! kg/m2 of litter holding 10 kg/m2 of water at 270 K.
   !---~---
   function ground_layers(o, with_pack, with_litter) result(gs)
      type(ground_surface_layer_params_t), intent(in) :: o
      logical,                             intent(in) :: with_pack, with_litter
      type(ground_surface_state_t) :: gs
      if (with_pack) then
         gs%water(WATER_LAYER)  = 40.0_wp
         gs%energy(WATER_LAYER) = temp_to_internal_energy(0.0_wp, 40.0_wp, 265.0_wp, 0.0_wp)
         gs%depth(WATER_LAYER)  = 0.16_wp
      end if
      if (with_litter) then
         gs%dry_mass(LITTER_LAYER) = 1.35_wp
         call set_surface_layer_depth(gs, o)
         gs%water(LITTER_LAYER)  = 10.0_wp
         gs%energy(LITTER_LAYER) = surface_layer_energy_at(surface_layer_of(gs, LITTER_LAYER), o%porous(LITTER_LAYER), &
                                                          270.0_wp)
      end if
   end function ground_layers

   !--- A ground surface's extensive fields, in FIELD_NAME's order.
   function ground_fields(gs) result(f)
      type(ground_surface_state_t), intent(in) :: gs
      real(wp)    :: f(N_GROUND_FIELD)
      integer(ik) :: k
      f(1) = gs%water(WATER_LAYER)
      f(2) = gs%energy(WATER_LAYER)
      f(3) = gs%depth(WATER_LAYER)
      do k = 1_ik, N_POROUS
         f(3_ik * k + 1_ik) = gs%dry_mass(k)
         f(3_ik * k + 2_ik) = gs%water(k)
         f(3_ik * k + 3_ik) = gs%energy(k)
      end do
   end function ground_fields

   !--- Each extensive field of got is w1 times a's plus w2 times b's, to round-off.
   subroutine check_ground_mix(got, w1, a, w2, b, what)
      type(ground_surface_state_t), intent(in) :: got, a, b
      real(wp),                     intent(in) :: w1, w2
      character(len=*),             intent(in) :: what
      real(wp)    :: fg(N_GROUND_FIELD), fa(N_GROUND_FIELD), fb(N_GROUND_FIELD)
      integer(ik) :: j
      fg = ground_fields(got)
      fa = ground_fields(a)
      fb = ground_fields(b)
      do j = 1_ik, N_GROUND_FIELD
         call check_close(fg(j), w1 * fa(j) + w2 * fb(j), 1.0e-12_wp,                                           &
                          what//': '//trim(FIELD_NAME(j))//' is not the area-weighted mix')
      end do
   end subroutine check_ground_mix

   !--- The stand's extensive ground-surface fields per m2 of its site, each patch's by its area.
   function ground_totals(p) result(t)
      type(polygon_t), intent(in) :: p
      real(wp)    :: t(N_GROUND_FIELD), f(N_GROUND_FIELD)
      integer(ik) :: ip
      t = 0.0_wp
      do ip = 1_ik, p%patch%n
         f = ground_fields(p%patch%ground_surface(ip))
         t = t + p%patch%area(ip) * f
      end do
   end function ground_totals

end module test_slow_update_ground

!---~---
!   Treefall gaps: one gap per site, the survivors' density, the donors' remainder, the area
! conserved, the ground's surface layers the gap takes from its donor, and the diagnostic rows.
!---~---
module test_slow_update_gaps
   use ed_kinds,              only : wp, ik
   use ed_config,             only : ed_config_t
   use ed_patch_state_vars,   only : DIST_TREEFALL, ground_surface_state_t
   use ed_polygon_state_vars, only : polygon_t
   use test_slow_update_ground, only : ground_layers, check_ground_mix, ground_totals, N_GROUND_FIELD
   use ed_slow_update, only : apply_patch_disturbance
   use ed_diag_vars,                   only : PA_DISTURB_AREA, PA_LE, PA_MORT_C_CULL, alloc_patch_diag, patch_diag_value
   use ed_constants,                   only : yr_sec
   use ed_init_bare_ground, only : init_bare_ground, add_cohort, finalize_init
   use ed_output_reduce, only : total_area, total_nplant
   use ed_test_support, only : banner, build_test_config, check, check_close
   use ed_slow_state,  only : kill_report_t, decide_disturbance
   implicit none
   private

   public :: run_treefall_gaps
   type(kill_report_t)  :: kills   ! what the cull and the treefall killed
   real(wp)             :: dist_frac          ! the treefall decision's share
   logical, allocatable :: dist_survives(:)   ! and its survivors
   real(wp)            :: shed_water   ! an operator's shed water, unread here

   type(ed_config_t) :: cfg
   type(polygon_t)  :: poly
   integer(ik)         :: ig, ip, i0, i1, i, n_gap_cohorts, n_slot
   real(wp)            :: disturb_rate(8)
   real(wp)            :: n_before, h_tall, h_short, surf_water_before, surf_water_after, frac_expect
   real(wp)            :: le(8), le_site, cull_before, cull_after, w_canopy
   type(ground_surface_state_t) :: gs_donor                                 ! the donor's ground surface
   real(wp)            :: ground_before(N_GROUND_FIELD), ground_after(N_GROUND_FIELD)

contains

   subroutine run_treefall_gaps()
      call banner('treefall patch disturbance')
      cfg = build_test_config()

      !--- One patch with a tall canopy cohort and a short understorey cohort.
      call init_bare_ground(poly, cfg, 1_ik)
      call add_cohort(poly, cfg, 1_ik, 2_ik, 0.20_wp, 40.0_wp)   ! tall  (height >> threshold)
      call add_cohort(poly, cfg, 1_ik, 2_ik, 0.50_wp,  3.0_wp)   ! short (height <  threshold)
      call finalize_init(poly)
      h_tall  = poly%cohort%height(1)                                ! sorted tallest-first
      h_short = poly%cohort%height(poly%cohort%n)
      call check(h_tall  >= cfg%demography%disturbance_survive_height, 'tall cohort should exceed threshold')
      call check(h_short <  cfg%demography%disturbance_survive_height, 'short cohort should be below threshold')
      n_before = total_nplant(poly)
      !---~---
      !   The survivor's surface water [kg/plant] goes into the gap with it; the site total of
      ! the SURVIVOR's surface water is conserved across the split.
      !---~---
      poly%cohort%leaf_surf_water(poly%cohort%n) = 0.25_wp
      surf_water_before = poly%patch%area(1) * poly%cohort%nplant(poly%cohort%n) * 0.25_wp

      !---~---
      !   Turn the per-patch diagnostic block ON. It defaults OFF (a run with no diagnostics
      ! allocates nothing and every entry point no-ops), so a test that wants to read a slot
      ! must ask for it: a slot nothing reads can sit at a silent zero unseen.
      !---~---
      call alloc_patch_diag(poly%patch%diag, poly%patch%n + 1_ik, .true.)
      !---~---
      !   The shed water the last slow step left the donor's ground, still to be delivered, of which
      ! the gap takes its share; and the tissue water the dying canopy holds, which the gap receives.
      !---~---
      poly%patch%shed_water_rate(1) = 7.0_wp
      w_canopy = poly%cohort%nplant(1) * (poly%cohort%leaf_water_mass(1) + poly%cohort%wood_water_mass(1))
      call check(w_canopy > 0.0_wp, 'the dying canopy holds tissue water')
      !--- The donor's ground: a pack on a litter, which the gap takes per unit area.
      poly%patch%ground_surface(1) = ground_layers(cfg%ground_surface, .true., .true.)
      gs_donor = poly%patch%ground_surface(1)
      ground_before = ground_totals(poly)

      call decide_disturbance(poly, cfg, 1.0_wp, dist_frac, dist_survives)
      call apply_patch_disturbance(poly, cfg, dist_frac, dist_survives, shed_water, kills)

      !--- A new age-0 treefall gap patch was opened; area is conserved.
      call check(poly%patch%n == 2_ik, 'disturbance should add exactly one gap patch')
      call check(poly%site%n == 1_ik .and. poly%site%patch_count(1) == 2_ik .and.                             &
                 all(poly%patch%owner_site(1:2) == 1_ik), 'the gap patch is in the polygon''s one site')
      call check_close(total_area(poly), 1.0_wp, 1.0e-9_wp, 'disturbance broke area conservation')

      !---~---
      !   The disturbed-area flux is REPORTED. A slot declared and never written reads as a
      ! silent zero -- which no conservation check can see, because zero disturbed area is a
      ! perfectly conservative answer. Assert the VALUE, not merely that it is finite.
      !
      !   Asserted through patch_diag_value -- the SAME reader the output layer uses -- and not
      ! off the raw accumulator. The block is (value, weight) and the reader returns
      ! value/weight, so reading `v` directly tests the contribution rather than the number the
      ! variable emits, and can pass a contribution that is a factor yr_sec wrong. The weight
      ! is what a year of fast steps accumulates, because that is the window a once-a-year
      ! disturbance is normalized over; the answer is then the declared [1/yr] rate.
      !---~---
      poly%patch%diag%n      = poly%patch%n
      poly%patch%diag%w(1:poly%patch%n) = yr_sec
      frac_expect = 1.0_wp - exp(-cfg%demography%patch_disturbance_rate * 1.0_wp)
      call check(frac_expect > 1.0e-6_wp, 'the fixture must actually disturb something')
      call patch_diag_value(poly%patch%diag, PA_DISTURB_AREA, disturb_rate, n_slot)
      call check_close(disturb_rate(1), frac_expect, 1.0e-12_wp,                                       &
                       'PA_DISTURB_AREA must report the fraction the donor lost, in 1/yr')

      ig = 0_ik
      do ip = 1_ik, poly%patch%n
         if (poly%patch%dist_type(ip) == DIST_TREEFALL) ig = ip
      end do
      call check(ig > 0_ik, 'no treefall gap patch found')
      call check_close(poly%patch%age(ig), 0.0_wp, 1.0e-12_wp, 'gap patch should have age 0')
      call check_close(poly%patch%shed_water_rate(ig), 7.0_wp + w_canopy / cfg%dt_slow, 1.0e-12_wp,    &
                       'the gap takes its donor''s pending shed water per unit area, and the dead canopy''s water')
      call check_close(sum(poly%patch%area(1:2) * poly%patch%shed_water_rate(1:2)),                     &
                       7.0_wp + dist_frac * w_canopy / cfg%dt_slow, 1.0e-12_wp,                         &
                       'the site is delivered all the shed water it was owed, and the dead canopy''s')
      !--- The gap holds its donor's ground per unit area, the donor keeps its own, and the stand's is unchanged.
      call check_ground_mix(poly%patch%ground_surface(ig), 1.0_wp, gs_donor, 0.0_wp, gs_donor, 'the treefall gap')
      call check_ground_mix(poly%patch%ground_surface(3_ik - ig), 1.0_wp, gs_donor, 0.0_wp, gs_donor, 'its donor')
      ground_after = ground_totals(poly)
      do i = 1_ik, N_GROUND_FIELD
         call check_close(ground_after(i), ground_before(i), 1.0e-12_wp,                                       &
                          'a treefall gap keeps the stand''s ground surface per unit area')
      end do

      !--- The gap holds ONLY survivors (height < threshold): the short cohort.
      i0 = poly%patch%cohort_offset(ig)
      i1 = i0 + poly%patch%cohort_count(ig) - 1_ik
      n_gap_cohorts = poly%patch%cohort_count(ig)
      call check(n_gap_cohorts == 1_ik, 'gap should contain exactly the one survivor cohort')
      surf_water_after = 0.0_wp
      do ip = 1_ik, poly%patch%n
         i0 = poly%patch%cohort_offset(ip)
         i1 = i0 + poly%patch%cohort_count(ip) - 1_ik
         do i = i0, i1
            if (poly%cohort%height(i) < cfg%demography%disturbance_survive_height)                                &
               surf_water_after = surf_water_after + poly%patch%area(ip) * poly%cohort%nplant(i) * poly%cohort%leaf_surf_water(i)
         end do
      end do
      call check_close(surf_water_after, surf_water_before, 1.0e-12_wp,                                         &
                       'disturbance broke the survivor surface-water conservation')
      i0 = poly%patch%cohort_offset(ig)
      i1 = i0 + poly%patch%cohort_count(ig) - 1_ik
      do i = i0, i1
         call check(poly%cohort%height(i) < cfg%demography%disturbance_survive_height,                        &
                    'tall canopy cohort must not survive in the gap')
      end do

      !--- Net plant number drops (the disturbed canopy fraction is killed).
      call check(total_nplant(poly) < n_before, 'canopy mortality should reduce plant number')

      !---~---
      !   TWO donors of unequal area and unequal surface water: the gap's survivor copies take
      ! their donors' densities diluted by frac*area(d)/new_area and keep their per-plant surface
      ! water, so the site's survivor surface water is what it was.
      !---~---
      call init_bare_ground(poly, cfg, 2_ik)
      poly%patch%area(1) = 0.6_wp
      poly%patch%area(2) = 0.4_wp
      call add_cohort(poly, cfg, 1_ik, 2_ik, 0.20_wp, 40.0_wp)   ! tall, dies
      call add_cohort(poly, cfg, 1_ik, 2_ik, 0.50_wp,  3.0_wp)   ! short survivor, WET
      call add_cohort(poly, cfg, 2_ik, 2_ik, 0.20_wp, 40.0_wp)   ! tall, dies
      call add_cohort(poly, cfg, 2_ik, 2_ik, 0.50_wp,  3.0_wp)   ! short survivor, dry
      call finalize_init(poly)
      surf_water_before = 0.0_wp
      do ip = 1_ik, poly%patch%n
         i0 = poly%patch%cohort_offset(ip)
         i1 = i0 + poly%patch%cohort_count(ip) - 1_ik
         do i = i0, i1
            if (poly%cohort%height(i) < cfg%demography%disturbance_survive_height .and. ip == 1_ik) then
               poly%cohort%leaf_surf_water(i) = 0.25_wp
               surf_water_before = surf_water_before + poly%patch%area(ip) * poly%cohort%nplant(i) * 0.25_wp
            end if
         end do
      end do
      !---~---
      !   Inside a step (the C API's patch operators), the step's patch diagnostics must survive the
      ! carving: the gap's ground was donor ground for the step so far, so the site mean
      ! Sum(area * value) is unchanged and the gap reads the donors' area-weighted value; a
      ! cleared gap slot would read 0 there and pull the site mean low by the disturbed fraction.
      ! Donor latent heat 100 and 300 W/m2 on areas 0.6 and 0.4: 180 W/m2 before and after.
      !---~---
      call alloc_patch_diag(poly%patch%diag, poly%patch%n + 1_ik, .true.)
      poly%patch%diag%n = poly%patch%n
      poly%patch%diag%w(1:2) = cfg%dt_slow
      poly%patch%diag%v(PA_LE, 1) = 100.0_wp * cfg%dt_slow
      poly%patch%diag%v(PA_LE, 2) = 300.0_wp * cfg%dt_slow
      call decide_disturbance(poly, cfg, 0.5_wp, dist_frac, dist_survives)
      call apply_patch_disturbance(poly, cfg, dist_frac, dist_survives, shed_water, kills)
      call patch_diag_value(poly%patch%diag, PA_LE, le, n_slot)
      call check(n_slot == poly%patch%n, 'the gap''s diagnostic slot is readable right after the disturbance')
      le_site = sum(poly%patch%area(1:n_slot) * le(1:n_slot))
      call check_close(le_site, 180.0_wp, 1.0e-9_wp,                                                   &
                       'disturbance leaves the area-weighted site mean of a patch diagnostic unchanged')
      ig = 0_ik
      do ip = 1_ik, poly%patch%n
         if (poly%patch%dist_type(ip) == DIST_TREEFALL) ig = ip
      end do
      call check_close(le(ig), 180.0_wp, 1.0e-9_wp, 'the gap inherits the donors'' area-weighted diagnostics')
      surf_water_after = 0.0_wp
      do ip = 1_ik, poly%patch%n
         i0 = poly%patch%cohort_offset(ip)
         i1 = i0 + poly%patch%cohort_count(ip) - 1_ik
         do i = i0, i1
            surf_water_after = surf_water_after + poly%patch%area(ip) * poly%cohort%nplant(i) * poly%cohort%leaf_surf_water(i)
         end do
      end do
      call check_close(total_area(poly), 1.0_wp, 1.0e-9_wp, 'two-donor disturbance broke area conservation')
      call check_close(surf_water_after, surf_water_before, 1.0e-12_wp,                                            &
                       'two-donor disturbance: survivor surface water goes into the gap with its plants')

      !---~---
      !   At a calendar boundary, as a run does it: the step's diagnostics were read and reset, so
      ! every weight is 0 and the slots hold only this boundary's events, here a cull. The gap
      ! takes its area-weighted share, so the stand total Sum(area * v) is unchanged.
      !---~---
      poly%patch%diag%w(1:poly%patch%n) = 0.0_wp
      poly%patch%diag%v(:, 1:poly%patch%n) = 0.0_wp
      do ip = 1_ik, poly%patch%n
         poly%patch%diag%v(PA_MORT_C_CULL, ip) = 1.0e-3_wp * real(ip, wp)
      end do
      cull_before = sum(poly%patch%area(1:poly%patch%n) * poly%patch%diag%v(PA_MORT_C_CULL, 1:poly%patch%n))
      call decide_disturbance(poly, cfg, 0.5_wp, dist_frac, dist_survives)
      call apply_patch_disturbance(poly, cfg, dist_frac, dist_survives, shed_water, kills)
      cull_after = sum(poly%patch%area(1:poly%patch%n) * poly%patch%diag%v(PA_MORT_C_CULL, 1:poly%patch%n))
      call check_close(cull_after, cull_before, 1.0e-15_wp,                                            &
                       'a boundary disturbance keeps the stand total of the events it carves')
      call check(all(poly%patch%diag%w(1:poly%patch%n) == 0.0_wp), 'and leaves every weight at 0')
   end subroutine run_treefall_gaps


end module test_slow_update_gaps

!---~---
!   Patch fusion and termination: plant number and area conserved, a sliver merged rather
! than dropped, the stores riding the patch lockstep (the ground's surface layers among them,
! each field the area-weighted mix), the tolerance ceiling.
!---~---
module test_slow_update_patches
   use ed_kinds,            only : wp, ik
   use ed_config,           only : ed_config_t, derive_parameters
   use ed_polygon_state_vars,        only : polygon_t
   use ed_init_bare_ground, only : init_bare_ground, add_cohort, finalize_init
   use ed_slow_update, only : fuse_patches, terminate_patches, sort_patches, patch_light_profile
   use ed_output_reduce, only : total_nplant, total_area
   use ed_cohort_state_vars, only : cohort_surface_water
   use ed_patch_state_vars, only : ground_surface_state_t, surface_layer_t, surface_layer_of, water_layer_ice
   use ed_ground_surface_params, only : WATER_LAYER
   use ed_ground_surface_lib, only : porous_layer_temp
   use ed_therm_lib, only : temp_to_internal_energy, internal_energy_to_temp, cas_enthalpy_to_temp
   use ed_constants, only : n_soil_layer_max
   use test_slow_update_ground, only : ground_layers, check_ground_mix
   use ed_test_support, only : banner, build_test_config, check, check_close
   implicit none
   private

   public :: run_patch_operators

   type(ed_config_t) :: cfg
   type(polygon_t)  :: poly
   real(wp)            :: n0, w_before, w_after, cas_before, cas_after, davg, surf_water0
   type(ground_surface_state_t) :: gs_a, gs_b   ! the two patches' ground surfaces before they fuse
   real(wp), allocatable :: light1(:), light2(:)
   integer(ik)         :: ip

contains

   subroutine run_patch_operators()
      call banner('patch fusion & termination conservation')
      cfg = build_test_config()

      !--- Two identical patches must fuse, conserving the polygon's N and total area.
      call init_bare_ground(poly, cfg, 2_ik)   ! area 0.5 each
      call add_cohort(poly, cfg, 1_ik, 2_ik, 0.4_wp, 18.0_wp)
      call add_cohort(poly, cfg, 1_ik, 1_ik, 0.7_wp,  6.0_wp)
      call add_cohort(poly, cfg, 2_ik, 2_ik, 0.4_wp, 18.0_wp)
      call add_cohort(poly, cfg, 2_ik, 1_ik, 0.7_wp,  6.0_wp)
      call finalize_init(poly)
      n0 = total_nplant(poly)
      !---~---
      !   Surface water is per plant: fusion rescales the densities and leaves the surface water
      ! alone, and the site's surface water, the area- and nplant-weighted sum, is what it was.
      !---~---
      poly%cohort%leaf_surf_water(1) = 0.20_wp
      poly%cohort%wood_surf_water(2) = 0.10_wp                                              ! patch 1
      poly%cohort%leaf_surf_water(3) = 0.40_wp                                               ! patch 2
      surf_water0 = site_surf_water(poly)
      call fuse_patches(poly, cfg)
      call check(poly%patch%n == 1_ik, 'identical patches should fuse to one')
      call check_close(total_area(poly),   1.0_wp, 1.0e-9_wp, 'total area not conserved by fusion')
      call check_close(total_nplant(poly), n0,     1.0e-9_wp, 'the polygon''s plant number not conserved by fusion')
      call check(poly%site%patch_offset(1) == 1_ik .and. poly%site%patch_count(1) == poly%patch%n,            &
                 'the site map covers the fused patch block')
      call check_close(site_surf_water(poly), surf_water0, 1.0e-12_wp, 'patch fusion broke canopy surface water conservation')

      !--- A negligible-area patch is removed and the remaining areas renormalize to 1.
      !---~---
      !   TWO doomed patches, not one: the merge loop reads the survivor's CSR slice, so a
      ! second sliver is the case a stale map would corrupt.
      !---~---
      call init_bare_ground(poly, cfg, 4_ik)
      poly%patch%area(1) = 0.6_wp
      poly%patch%area(2) = 0.4_wp - 2.0e-6_wp
      poly%patch%area(3) = 1.0e-6_wp                  ! below min_patch_area
      poly%patch%area(4) = 1.0e-6_wp                  ! and another
      call add_cohort(poly, cfg, 1_ik, 1_ik, 0.5_wp, 10.0_wp)
      call add_cohort(poly, cfg, 3_ik, 1_ik, 0.4_wp,  8.0_wp)
      call add_cohort(poly, cfg, 4_ik, 1_ik, 0.3_wp, 15.0_wp)   ! taller than the survivor's own cohort
      call finalize_init(poly)
      !---~---
      !   Give the doomed patch content UNLIKE its neighbours', which is the realistic case (a
      ! sliver is usually a fresh gap). Dropping it and renormalizing the survivors would
      ! destroy that content outright; it is merged into the largest survivor, so the site
      ! total must come through untouched.
      !---~---
      poly%patch%soil(1)%theta(1) = 0.20_wp
      poly%patch%soil(2)%theta(1) = 0.20_wp
      poly%patch%soil(3)%theta(1) = 0.45_wp        ! the slivers are much wetter
      poly%patch%soil(4)%theta(1) = 0.50_wp
      n0 = total_nplant(poly)
      w_before = sum(poly%patch%area(1:4) * [(poly%patch%soil(ip)%theta(1), ip = 1, 4)])
      call terminate_patches(poly, cfg)
      call check(poly%patch%n == 2_ik, 'sub-threshold patch not removed')
      call check_close(total_area(poly), 1.0_wp, 1.0e-9_wp, 'areas not renormalized to 1')
      w_after = sum(poly%patch%area(1:poly%patch%n)                                                   &
                    * [(poly%patch%soil(ip)%theta(1), ip = 1, poly%patch%n)])
      call check_close(w_after, w_before, 1.0e-12_wp,                                                 &
                       'terminate_patches must MERGE the sliver, not discard its content')
      call check_close(total_nplant(poly), n0, 1.0e-12_wp,                                            &
                       'terminate_patches must carry the slivers'' plants into the survivor')
      call check(tallest_first(poly), 'terminate_patches leaves each patch''s cohorts tallest first, '  &
                 // 'the order the cohort fusion after it scans in')

      !---~---
      !   Fast-biophysics reservoirs ride the patch lockstep.
      ! (a) area-weighted MERGE on fusion conserves the area-extensive store; (b) SORT keeps
      ! each reservoir bound to its patch. Both are silent-wrong if the lockstep misses them.
      !---~---
      call init_bare_ground(poly, cfg, 2_ik)
      poly%patch%area(1) = 0.75_wp
      poly%patch%area(2) = 0.25_wp
      call add_cohort(poly, cfg, 1_ik, 1_ik, 0.5_wp, 12.0_wp)   ! identical cohort in each patch
      call add_cohort(poly, cfg, 2_ik, 1_ik, 0.5_wp, 12.0_wp)   ! -> identical light profiles -> fuse
      call finalize_init(poly)
      poly%patch%soil(1)%theta(1)       = 0.20_wp
      poly%patch%soil(2)%theta(1)       = 0.40_wp
      poly%patch%cas(1)%can_enthalpy      = 1000.0_wp
      poly%patch%cas(2)%can_enthalpy      = 2000.0_wp
      poly%patch%soil(1)%energy(3) = 1.0e6_wp
      poly%patch%soil(2)%energy(3) = 3.0e6_wp
      !---~---
      !   DIFFERENT canopy depths, or this fixture cannot tell the two weightings apart. The
      ! canopy air is intensive per kg of AIR, and the air mass is area x depth, so the merged
      ! value is mass-weighted: (0.75*30*1000 + 0.25*10*2000)/(0.75*30 + 0.25*10) = 1100, not
      ! the 1250 an area weighting gives. Equal depths are exactly the case where the wrong
      ! answer and the right one agree.
      !---~---
      poly%patch%cas(1)%can_depth = 30.0_wp
      poly%patch%cas(2)%can_depth = 10.0_wp
      cas_before = poly%patch%area(1) * poly%patch%cas(1)%can_depth * poly%patch%cas(1)%can_enthalpy  &
                 + poly%patch%area(2) * poly%patch%cas(2)%can_depth * poly%patch%cas(2)%can_enthalpy
      !--- The ground's surface layers: a pack on a litter in the first patch, a litter alone in the second.
      poly%patch%ground_surface(1) = ground_layers(cfg%ground_surface, .true., .true.)
      poly%patch%ground_surface(2) = ground_layers(cfg%ground_surface, .false., .true.)
      gs_a = poly%patch%ground_surface(1)
      gs_b = poly%patch%ground_surface(2)
      call fuse_patches(poly, cfg)
      call check(poly%patch%n == 1_ik, 'reservoir patches should fuse to one')
      call check_ground_mix(poly%patch%ground_surface(1), 0.75_wp, gs_a, 0.25_wp, gs_b, 'patch fusion')
      call check_close(poly%patch%soil(1)%theta(1),       0.25_wp,   1.0e-9_wp, 'soil water not area-weighted on fusion')
      call check_close(poly%patch%soil(1)%energy(3), 1.5e6_wp,  1.0e-3_wp, 'soil energy not area-weighted on fusion')
      call check_close(poly%patch%cas(1)%can_depth,         25.0_wp,   1.0e-9_wp, 'CAS depth not area-weighted on fusion')
      call check_close(poly%patch%cas(1)%can_enthalpy,      1100.0_wp, 1.0e-9_wp, 'CAS enthalpy not AIR-MASS-weighted on fusion')
      !--- and the point of that weighting: the extensive content survives the merge.
      cas_after = poly%patch%area(1) * poly%patch%cas(1)%can_depth * poly%patch%cas(1)%can_enthalpy
      call check_close(cas_after, cas_before, 1.0e-12_wp, 'patch fusion must conserve canopy-air energy')
      call check_fusion_settles()

      call init_bare_ground(poly, cfg, 2_ik)
      poly%patch%age(1) = 1.0_wp
      poly%patch%age(2) = 5.0_wp                                          ! patch 2 is older
      poly%patch%soil(1)%theta(1) = 0.11_wp
      poly%patch%soil(2)%theta(1) = 0.55_wp
      call finalize_init(poly)
      call sort_patches(poly)                                             ! sorts age-descending: older first
      call check_close(poly%patch%age(1), 5.0_wp, 1.0e-12_wp, 'sort did not put the older patch first')
      call check_close(poly%patch%soil(1)%theta(1), 0.55_wp, 1.0e-12_wp, 'reservoir did not follow its patch through sort')

      !---~---
      !   The tolerance ceiling: dissimilar patches stay apart even above max_patch.
      ! A closed stand and a sparse understory, and max_patch = 1 asking for one patch. Under the
      ! shipped ceiling (0.15) they stay two; under an uncapped schedule, 0.10 x 1.5 per pass
      ! (0.76 by the sixth pass), they fuse.
      !---~---
      cfg = build_test_config()
      cfg%demography%max_patch = 1_ik
      call check_close(cfg%demography%patch_light_tol                                                    &
                       * cfg%demography%patch_light_tol_mult**(cfg%demography%n_patch_fusion_iter - 1_ik),  &
                       cfg%demography%patch_light_tol_max, 1.0e-12_wp, 'the last pass must use exactly the ceiling')
      call two_unlike_patches()
      allocate(light1(cfg%demography%n_height_layers), light2(cfg%demography%n_height_layers))
      call patch_light_profile(poly, cfg, 1_ik, light1)
      call patch_light_profile(poly, cfg, 2_ik, light2)
      davg = sum(abs(light1 - light2), mask=(light1 < 1.0_wp - 1.0e-7_wp .or. light2 < 1.0_wp - 1.0e-7_wp)) &
           / real(count(light1 < 1.0_wp - 1.0e-7_wp .or. light2 < 1.0_wp - 1.0e-7_wp), wp)
      call check(davg > 0.3_wp .and. davg < 0.7_wp,                                                  &
                 'fixture: the two light profiles must differ by between 0.3 and 0.7 on average')
      call fuse_patches(poly, cfg)
      call check(poly%patch%n == 2_ik, 'patches more different than the ceiling must stay apart above max_patch')
      !--- The uncapped schedule, spelled as a ceiling: 0.10 * 1.5**5 over six passes is a step of 1.5.
      cfg%demography%patch_light_tol_max = 0.10_wp * 1.5_wp**5
      call derive_parameters(cfg)
      call check_close(cfg%demography%patch_light_tol_mult, 1.5_wp, 1.0e-12_wp, 'ceiling 0.759375 must give the old 1.5 step')
      call two_unlike_patches()
      call fuse_patches(poly, cfg)
      call check(poly%patch%n == 1_ik, 'without the ceiling the same two patches fuse down to max_patch')
   end subroutine run_patch_operators

   !--- Each patch's cohorts in height order, tallest first.
   logical function tallest_first(p)
      type(polygon_t), intent(in) :: p
      integer(ik) :: q, i
      tallest_first = .true.
      do q = 1_ik, p%patch%n
         do i = p%patch%cohort_offset(q), p%patch%cohort_offset(q) + p%patch%cohort_count(q) - 2_ik
            if (p%cohort%height(i) < p%cohort%height(i + 1_ik)) tallest_first = .false.
         end do
      end do
   end function tallest_first
   !--- Two equal-area patches: a closed stand of 30 cm trees, and 5 cm saplings alone.
   subroutine two_unlike_patches()
      call init_bare_ground(poly, cfg, 2_ik)
      call add_cohort(poly, cfg, 1_ik, 1_ik, 0.012_wp, 30.0_wp)
      call add_cohort(poly, cfg, 2_ik, 1_ik, 0.050_wp,  5.0_wp)
      call finalize_init(poly)
   end subroutine two_unlike_patches
   !--- The site's canopy surface water [kg/m2 of site]: each cohort's, area-weighted by its patch.
   real(wp) function site_surf_water(p) result(w)
      type(polygon_t), intent(in) :: p
      integer(ik) :: i
      w = 0.0_wp
      do i = 1_ik, p%cohort%n
         w = w + p%patch%area(p%cohort%owner_patch(i)) * cohort_surface_water(p%cohort, i)
      end do
   end function site_surf_water

   !---~---
   !   A fusion reads what its blended amounts imply off them (settle_patch_stores): a cold pack
   ! fused with a warm pond loses some of its ice to the pond's heat, and its matrix shrinks with
   ! its ice by eq. (3) of ground_surface_layers.md; every temperature and liquid fraction it
   ! stores is what its energy gives.
   !---~---
   subroutine check_fusion_settles()
      type(surface_layer_t) :: wl
      real(wp)    :: t, fl, ice_mixed, ice_after, depth_mixed
      real(wp)    :: t_soil(n_soil_layer_max), f_soil(n_soil_layer_max)
      integer(ik) :: n
      call init_bare_ground(poly, cfg, 2_ik)                     ! area 0.5 each
      call add_cohort(poly, cfg, 1_ik, 1_ik, 0.5_wp, 12.0_wp)   ! identical light profiles: they fuse
      call add_cohort(poly, cfg, 2_ik, 1_ik, 0.5_wp, 12.0_wp)
      call finalize_init(poly)
      poly%patch%ground_surface(1) = ground_layers(cfg%ground_surface, .true., .false.)   ! 40 kg/m2 at 265 K
      associate (gs => poly%patch%ground_surface(2))                                       ! 60 kg/m2 at 290 K
         gs%water(WATER_LAYER)  = 60.0_wp
         gs%energy(WATER_LAYER) = temp_to_internal_energy(0.0_wp, 60.0_wp, 290.0_wp, 1.0_wp)
         gs%temp(WATER_LAYER)   = 290.0_wp
         gs%fliq(WATER_LAYER)   = 1.0_wp
      end associate
      ice_mixed   = 0.5_wp * water_layer_ice(surface_layer_of(poly%patch%ground_surface(1), WATER_LAYER))
      depth_mixed = 0.5_wp * poly%patch%ground_surface(1)%depth(WATER_LAYER)
      !--- A warmer soil and a warmer canopy air in the second patch.
      n = poly%site%surface(1)%soil_profile%n_active
      poly%patch%soil(2)%energy(1:n) = poly%patch%soil(2)%energy(1:n) + 5.0e6_wp
      poly%patch%cas(2)%can_enthalpy = poly%patch%cas(2)%can_enthalpy + 5.0e3_wp
      call fuse_patches(poly, cfg)
      call check(poly%patch%n == 1_ik, 'the pack''s patch and the pond''s fuse')
      !--- The water layer.
      wl = surface_layer_of(poly%patch%ground_surface(1), WATER_LAYER)
      call internal_energy_to_temp(wl%energy, wl%water, 0.0_wp, t, fl)
      call check(wl%temp == t .and. wl%fliq == fl, 'the fused water layer''s temperature and liquid fraction are its energy''s')
      ice_after = water_layer_ice(wl)
      call check(ice_after < ice_mixed, 'the pond''s heat melts some of the pack')
      call check_close(wl%depth, depth_mixed * ice_after / ice_mixed, 1.0e-12_wp,                               &
                       'the matrix shrinks with its ice (ground_surface_layers.md eq. (3))')
      !--- The soil.
      associate (prof => poly%site%surface(1)%soil_profile, soil => poly%patch%soil(1))
         call porous_layer_temp(soil%energy(1:n), soil%theta(1:n), prof%dry_heat_capacity(1:n),                 &
                                prof%layer_curve(1:n), t_soil(1:n), f_soil(1:n))
         call check(all(soil%temp(1:n) == t_soil(1:n)) .and. all(soil%fliq(1:n) == f_soil(1:n)),               &
                    'the fused soil''s temperatures and liquid fractions are its energies''')
      end associate
      !--- The canopy air.
      associate (cas => poly%patch%cas(1))
         call check(cas%can_temp == cas_enthalpy_to_temp(cas%can_enthalpy, cas%can_shv),                       &
                    'the fused canopy air''s temperature is its enthalpy''s')
      end associate
   end subroutine check_fusion_settles

end module test_slow_update_patches

!---~---
!   A recruit is born in its patch's state: the canopy air's temperature and the top soil
! layer's potential, not a global constant.
!---~---
module test_slow_update_birth
   use ed_kinds,                only : wp, ik
   use ed_config,               only : ed_config_t
   use ed_polygon_state_vars,   only : polygon_t
   use ed_patch_state_vars,     only : patch_physical_state
   use ed_soil_derive,          only : top_soil_psi
   use ed_cohort_state_vars,    only : init_cohort, expand_cohort_block
   use ed_plant_hydr_lib,       only : water_curve_t, tissue_water_to_psi
   use ed_init_bare_ground,     only : init_bare_ground, add_cohort, finalize_init
   use ed_test_support,         only : banner, build_test_config, check, check_close
   implicit none
   private

   public :: run_birth_state
   type(ed_config_t)   :: cfg
   type(polygon_t)     :: poly

contains

   subroutine run_birth_state()
      call banner('a recruit is born in its patch''s state')
      cfg = build_test_config()
      call init_bare_ground(poly, cfg, 1_ik)
      call add_cohort(poly, cfg, 1_ik, 2_ik, 0.3_wp, 18.0_wp)
      call finalize_init(poly)
      call expand_cohort_block(poly%cohort, poly%cohort%n + 1_ik)   ! room for the recruit
      call check_birth_temp()
   end subroutine run_birth_state

   !---~---
   !   A cohort is born in its patch's state (patch_physical_state): at the canopy-air temperature,
   ! its tissues at the top soil layer's potential.
   !---~---
   subroutine check_birth_temp()
      integer(ik) :: m
      real(wp)    :: t_birth, psi_birth, t_save
      type(water_curve_t) :: leaf_curve, wood_curve
      m = poly%cohort%n + 1_ik
      t_save = poly%patch%cas(1)%can_temp
      poly%patch%cas(1)%can_temp = 268.0_wp        ! a cold, seeded patch
      call patch_physical_state(poly%patch%cas(1), poly%patch%soil(1), poly%site%surface(1),       &
                                t_birth, psi_birth)
      call check_close(t_birth, 268.0_wp, 1.0e-12_wp, 'birth: a seeded patch gives its canopy-air temperature')
      call check_close(psi_birth, top_soil_psi(poly%site%surface(1)%soil_profile, poly%patch%soil(1)%theta(1)), &
                       1.0e-12_wp,                                                                        &
                       'birth: a seeded patch gives its top soil layer''s potential')
      call init_cohort(poly%cohort, m, cfg%pft, 1_ik, 1_ik, 0.01_wp, 0.45_wp, t_birth, psi_birth)
      call check_close(poly%cohort%leaf_temp(m), 268.0_wp, 1.0e-12_wp, 'birth: leaf starts at the patch temperature')
      call check_close(poly%cohort%wood_temp(m), 268.0_wp, 1.0e-12_wp, 'birth: wood starts at the patch temperature')
      leaf_curve = cfg%pft%hydro(1_ik)%leaf_curve
      wood_curve = cfg%pft%hydro(1_ik)%wood_curve
      call check_close(tissue_water_to_psi(poly%cohort%leaf_water_mass(m), leaf_curve,                &
                       poly%cohort%leaf_carbon(m)), psi_birth, 1.0e-9_wp,                               &
                       'birth: the leaves hold the water of that potential')
      poly%patch%cas(1)%can_temp = t_save
   end subroutine check_birth_temp

end module test_slow_update_birth

!---~---
!   The restructuring through the slow ledger, with soil carbon on: one month-and-year
! boundary and the step after it. Every phase runs and closes on all three currencies by
! the report's own test (slow_ledger_failures), each operator declares the carbon it
! moves, ids stay distinct and a new id is never an old one, and the boundary's dead
! carbon reaches the soil with the next step (docs/science/conservation.md §3, §5).
!---~---
module test_slow_update_ledger
   use ed_kinds,                only : wp, ik
   use ed_config,               only : ed_config_t
   use ed_polygon_state_vars,   only : polygon_t, patch_polygon_area
   use ed_biogeochem_params,    only : N_SOIL_POOL, IP_FAST_GRND
   use ed_constants,            only : c2b
   use ed_patch_state_vars,     only : set_litter_layer_from_carbon
   use ed_ground_surface_params, only : LITTER_LAYER
   use ed_ground_surface_lib,   only : porous_layer_matter
   use ed_init_bare_ground,     only : init_bare_ground, add_cohort, finalize_init
   use ed_slow_dynamics,        only : advance_boundary_dynamics, advance_slow_dynamics
   use ed_slow_ledger,          only : slow_ledger_t, slow_ledger_open, slow_ledger_failures,             &
                                       litter_carbon_total, SLOW_PHASE_ALLOCATE, SLOW_PHASE_GROW,         &
                                       SLOW_PHASE_RECRUIT, SLOW_PHASE_COHORT, SLOW_PHASE_DISTURB,         &
                                       SLOW_PHASE_PATCH, SLOW_PHASE_CANOPY, SLOW_PHASE_SOILC
   use ed_test_support,         only : banner, build_test_config, check
   implicit none
   private

   public :: run_restructure_ledger, run_litter_through_boundary

contains

   subroutine run_restructure_ledger()
      integer(ik), parameter :: AT_BOUNDARY(5) = [SLOW_PHASE_RECRUIT, SLOW_PHASE_COHORT, SLOW_PHASE_DISTURB,   &
                                                  SLOW_PHASE_PATCH, SLOW_PHASE_CANOPY]
      integer(ik), parameter :: IN_STEP(4) = [SLOW_PHASE_ALLOCATE, SLOW_PHASE_GROW, SLOW_PHASE_CANOPY,        &
                                              SLOW_PHASE_SOILC]
      character(len=8), parameter :: BOUNDARY_NAME(5) = [character(len=8) :: 'recruit', 'cohort', 'disturb',  &
                                                         'patch', 'canopy']
      character(len=8), parameter :: STEP_NAME(4) = [character(len=8) :: 'allocate', 'grow', 'canopy', 'soilc']
      type(ed_config_t)   :: cfg
      type(polygon_t)     :: poly
      type(slow_ledger_t) :: led
      integer(ik), allocatable :: patch_id0(:), cohort_id0(:)
      integer(ik) :: k, culled_id
      real(wp)    :: soil0, litter0

      call banner('the restructuring through the slow ledger, soil carbon on')
      cfg = build_test_config()
      cfg%soil_carbon%soil_carbon_on = .true.
      cfg%demography%patch_disturbance_rate = 0.2_wp   ! a gap large enough to kill canopy trees

      !---~---
      !   Canopy trees the treefall kills, understory it spares, a cohort at the density
      ! floor the cull removes, and a recruit pool that founds a cohort.
      !---~---
      call init_bare_ground(poly, cfg, 3_ik)
      call add_cohort(poly, cfg, 1_ik, 2_ik, 0.05_wp, 40.0_wp)
      call add_cohort(poly, cfg, 1_ik, 1_ik, 0.50_wp,  3.0_wp)
      call add_cohort(poly, cfg, 2_ik, 2_ik, 0.05_wp, 35.0_wp)
      call add_cohort(poly, cfg, 3_ik, 1_ik, 0.80_wp,  2.0_wp)
      call finalize_init(poly)
      poly%cohort%nplant(poly%patch%cohort_offset(3)) = cfg%demography%negligible_nplant
      culled_id = poly%cohort%global_id(poly%patch%cohort_offset(3))
      poly%patch%recruit_pool(:, 1) = 2.0_wp * cfg%demography%min_recruit_size
      patch_id0  = poly%patch%global_id(1:poly%patch%n)
      cohort_id0 = poly%cohort%global_id(1:poly%cohort%n)
      !--- The boundary: every phase runs and closes, and each operator declared what it moved.
      led%active = .true.
      call slow_ledger_open(led, poly, cfg)
      call advance_boundary_dynamics(poly, cfg, .true., .true., led)
      do k = 1_ik, size(AT_BOUNDARY, kind=ik)
         call check(led%n_mark(AT_BOUNDARY(k)) > 0_ik, 'the boundary''s '//trim(BOUNDARY_NAME(k))//' phase ran')
         call check(slow_ledger_failures(led, AT_BOUNDARY(k)) == 0_ik,                                     &
                    'the boundary''s '//trim(BOUNDARY_NAME(k))//' phase closes on carbon, water and energy')
      end do
      call check(led%decl_gross(SLOW_PHASE_RECRUIT)%carbon > 0.0_wp, 'a recruit''s carbon is declared')
      call check(led%decl_gross(SLOW_PHASE_COHORT)%carbon > 0.0_wp, 'the cull''s dead carbon is declared')
      call check(led%decl_gross(SLOW_PHASE_DISTURB)%carbon > 0.0_wp, 'the treefall''s dead carbon is declared')

      !--- Persistent ids: distinct, and a new one is never one used before.
      call check(all_distinct(poly%patch%global_id(1:poly%patch%n)), 'every patch has a distinct id')
      call check(all_distinct(poly%cohort%global_id(1:poly%cohort%n)), 'every cohort has a distinct id')
      call check(new_ids_are_new(poly%patch%global_id(1:poly%patch%n), patch_id0),                      &
                 'a gap takes an id never used before')
      call check(new_ids_are_new(poly%cohort%global_id(1:poly%cohort%n), cohort_id0),                   &
                 'a recruit or a split takes an id never used before')
      call check(.not. any(poly%cohort%global_id(1:poly%cohort%n) == culled_id), 'the culled cohort''s id is gone')

      !--- The step after: the boundary's dead carbon reaches the soil, and its phases close.
      litter0 = litter_carbon_total(poly, poly%patch%litter_in)
      call check(litter0 > 0.0_wp, 'the boundary''s dead carbon waits in the litter')
      soil0 = soil_carbon_total(poly)
      call advance_slow_dynamics(poly, cfg, led)
      call check(soil_carbon_total(poly) - soil0 >= litter0 * (1.0_wp - 1.0e-12_wp),                    &
                 'the next soil step takes the boundary''s dead carbon up')
      call check(litter_carbon_total(poly, poly%patch%litter_in) == 0.0_wp,                             &
                 'the litter accumulator ends the step empty')
      do k = 1_ik, size(IN_STEP, kind=ik)
         call check(slow_ledger_failures(led, IN_STEP(k)) == 0_ik,                                         &
                    'the step''s '//trim(STEP_NAME(k))//' phase closes on carbon, water and energy')
      end do
   end subroutine run_restructure_ledger

   !---~---
   !   The litter follows its pool through a boundary: litter on both sides of the layer's
   ! threshold (the middle patch's pool makes less than min_depth of litter, so it has a pool and
   ! no layer), which the gap and the fusions mix apart from the layers' matter. After them every
   ! layer holds its pool's matter, and the phases close on the dry heat that moved.
   !---~---
   subroutine run_litter_through_boundary()
      type(ed_config_t)   :: cfg
      type(polygon_t)     :: poly
      type(slow_ledger_t) :: led
      integer(ik) :: ip
      real(wp)    :: heat
      logical     :: follows
      call banner('the litter follows its pool through a gap and fusions')
      cfg = build_test_config()
      cfg%soil_carbon%soil_carbon_on = .true.
      cfg%demography%patch_disturbance_rate = 0.2_wp
      call init_bare_ground(poly, cfg, 3_ik)
      call add_cohort(poly, cfg, 1_ik, 2_ik, 0.05_wp, 40.0_wp)
      call add_cohort(poly, cfg, 2_ik, 2_ik, 0.05_wp, 35.0_wp)
      call add_cohort(poly, cfg, 3_ik, 1_ik, 0.80_wp,  2.0_wp)
      call finalize_init(poly)
      do ip = 1_ik, poly%patch%n
         poly%patch%soil_carbon(ip)%carbon(IP_FAST_GRND) = merge(1.0e-3_wp, 0.4_wp, ip == 2_ik)
         call set_litter_layer_from_carbon(poly%patch%ground_surface(ip), cfg%ground_surface,               &
                                           poly%patch%soil_carbon(ip)%carbon(IP_FAST_GRND),                 &
                                           poly%patch%soil(ip)%temp(1), heat)
      end do
      call check(poly%patch%ground_surface(2)%dry_mass(LITTER_LAYER) == 0.0_wp,                         &
                 'the middle patch''s litter pool makes no layer')
      led%active = .true.
      call slow_ledger_open(led, poly, cfg)
      call advance_boundary_dynamics(poly, cfg, .true., .true., led)
      follows = .true.
      do ip = 1_ik, poly%patch%n
         follows = follows .and. poly%patch%ground_surface(ip)%dry_mass(LITTER_LAYER)                       &
                   == porous_layer_matter(c2b * poly%patch%soil_carbon(ip)%carbon(IP_FAST_GRND),            &
                                          cfg%ground_surface%porous(LITTER_LAYER)%bulk_density,             &
                                          cfg%ground_surface%min_depth)
      end do
      call check(follows, 'after the gap and the fusions, every litter layer holds its pool''s matter')
      call check(slow_ledger_failures(led, SLOW_PHASE_DISTURB) == 0_ik .and.                             &
                 slow_ledger_failures(led, SLOW_PHASE_PATCH) == 0_ik,                                    &
                 'the gap''s and the fusions'' phases close on the litter''s dry heat')
   end subroutine run_litter_through_boundary

   logical function all_distinct(ids)
      integer(ik), intent(in) :: ids(:)
      integer(ik) :: i
      all_distinct = .true.
      do i = 2_ik, size(ids, kind=ik)
         if (any(ids(1:i - 1) == ids(i))) all_distinct = .false.
      end do
   end function all_distinct

   !--- Every id not in `old` exceeds all of them: ids are never reused.
   logical function new_ids_are_new(ids, old)
      integer(ik), intent(in) :: ids(:), old(:)
      integer(ik) :: i
      new_ids_are_new = .true.
      do i = 1_ik, size(ids, kind=ik)
         if (.not. any(old == ids(i)) .and. ids(i) <= maxval(old)) new_ids_are_new = .false.
      end do
   end function new_ids_are_new

   !--- The CENTURY pools over the polygon [kgC/m2].
   real(wp) function soil_carbon_total(poly)
      type(polygon_t), intent(in) :: poly
      real(wp)    :: x(N_SOIL_POOL)
      integer(ik) :: ip
      soil_carbon_total = 0.0_wp
      do ip = 1_ik, poly%patch%n
         x = poly%patch%soil_carbon(ip)%carbon
         soil_carbon_total = soil_carbon_total + patch_polygon_area(poly, ip) * sum(x)
      end do
   end function soil_carbon_total

end module test_slow_update_ledger

!---~---
!   The litter layer follows its pool (set_litter_layer_from_carbon, set_surface_layer_water):
! litter that shrinks passes the water its new depth cannot hold saturated to the water layer,
! with its energy; litter that vanishes passes all of it; matter that arrives brings what its own
! volume holds at the top soil layer's head, drawn from that layer with the energy its water has
! there, a matched pair, no more than the layer holds above its residual, its dry heat alone
! declared. On frozen ground the water comes with the soil's ice. The water and the energy, the
! declared terms included, close in every case.
!---~---
module test_slow_update_litter
   use ed_kinds,                only : wp, ik
   use ed_constants,            only : c2b, rho_h2o, cp_organic, cp_ice
   use ed_therm_lib,            only : internal_energy_liquid
   use ed_patch_state_vars,     only : patch_block, alloc_patch_block, ground_surface_state_t, surface_layer_energy_at, &
                                       set_surface_layer_depth, surface_layer_of, set_litter_layer_from_carbon,         &
                                       set_surface_layer_water
   use ed_ground_surface_params, only : ground_surface_layer_params_t, LITTER_LAYER, WATER_LAYER, N_POROUS
   use ed_ground_surface_lib,   only : porous_layer_matter
   use ed_soil_hydr_lib,        only : soil_head_to_theta
   use ed_test_support,         only : banner, check, check_close
   implicit none
   private
   public :: run_litter_follows
   real(wp), parameter :: SOIL_DZ = 0.1_wp   ! [m] the top soil layer's thickness
contains
   subroutine run_litter_follows()
      type(patch_block)      :: patch
      type(ground_surface_layer_params_t) :: o
      real(wp) :: heat(1), w0, e0, cap, th_in, add, u_frozen, t_before
      call banner('litter follows its pool')
      !--- A film thinner than min_depth is no layer; from it, all its matter is.
      associate (rho_b => o%porous(LITTER_LAYER)%bulk_density)
         call check(porous_layer_matter(0.5_wp * o%min_depth * rho_b, rho_b, o%min_depth) == 0.0_wp,           &
                    'litter thinner than the minimum depth is no layer')
         call check(porous_layer_matter(o%min_depth * rho_b, rho_b, o%min_depth) == o%min_depth * rho_b,       &
                    'litter at the minimum depth is a layer, all of it')
      end associate
      associate (m => o%porous(LITTER_LAYER))
         th_in = soil_head_to_theta(m%retention, -1.0_wp, m%theta_sat, m%theta_res, m%curve_par_a, m%curve_par_n)
      end associate
      call alloc_patch_block(patch, 1_ik, 1_ik)
      patch%n = 1_ik
      patch%soil(1)%theta(1)        = 0.30_wp
      patch%soil(1)%energy(1) = 2.0e8_wp
      associate (gs => patch%ground_surface(1))
         gs = ground_surface_state_t()
         gs%dry_mass(LITTER_LAYER) = 0.02_wp * o%porous(LITTER_LAYER)%bulk_density
         call set_surface_layer_depth(gs, o)
         gs%water(LITTER_LAYER)  = 0.5_wp * 0.02_wp * rho_h2o
         gs%energy(LITTER_LAYER) = surface_layer_energy_at(surface_layer_of(gs, LITTER_LAYER), o%porous(LITTER_LAYER), &
                                                          285.0_wp)
         !--- Shrinks to a fifth: 4 mm hold 3.92 kg/m2 saturated, of the 10 it held.
         w0 = total_water()
         e0 = total_energy()
         call follow_litter(0.004_wp * o%porous(LITTER_LAYER)%bulk_density, internal_energy_liquid(280.0_wp),      &
                            huge(1.0_wp))
         cap = o%porous(LITTER_LAYER)%theta_sat * rho_h2o * 0.004_wp
         call check_close(gs%water(LITTER_LAYER), cap, 1.0e-9_wp,                                                 &
                          'shrinking litter keeps what its depth holds saturated')
         call check_close(gs%water(WATER_LAYER), 10.0_wp - cap, 1.0e-9_wp, 'and passes the rest to the water layer')
         call check_close(total_water(), w0, 1.0e-9_wp, 'the water closes')
         call check_close(total_energy(), e0 + heat(1), 1.0e-9_wp * abs(e0),                                      &
                          'the energy closes on the matter''s declared heat')
         !--- Vanishes: all its water to the water layer.
         w0 = total_water()
         e0 = total_energy()
         call follow_litter(0.0_wp, internal_energy_liquid(280.0_wp), huge(1.0_wp))
         call check(gs%water(LITTER_LAYER) == 0.0_wp .and. gs%dry_mass(LITTER_LAYER) == 0.0_wp,                     &
                    'vanished litter holds nothing')
         call check_close(total_water(), w0, 1.0e-9_wp, 'vanishing: the water closes')
         call check_close(total_energy(), e0 + heat(1), 1.0e-9_wp * abs(e0), 'vanishing: the energy closes')
         !--- Appears from nothing: what its curve holds at the top soil's head (-1 m), drawn from the top soil.
         w0 = total_water()
         e0 = total_energy()
         call follow_litter(0.1_wp, internal_energy_liquid(280.0_wp), huge(1.0_wp))
         call check(gs%dry_mass(LITTER_LAYER) > 0.0_wp .and. gs%water(LITTER_LAYER) > 0.0_wp,                         &
                    'new litter appears holding water')
         call check_close(gs%water(LITTER_LAYER) / (rho_h2o * 0.1_wp / o%porous(LITTER_LAYER)%bulk_density),     &
                          0.1427_wp, 1.0e-3_wp,                                                                      &
                          'what its curve holds at the top soil''s head of -1 m')
         call check_close(total_water(), w0, 1.0e-9_wp, 'its water comes from the top soil')
         call check_close(total_energy(), e0 + heat(1), 1.0e-9_wp * abs(e0),                                      &
                          'the energy closes on the dry matter''s declared heat alone')
         call check_close(heat(1), cp_organic * 0.1_wp * 280.0_wp, 1.0e-9_wp, 'which enters at the top soil''s temperature')
         !--- Grows by half: the new matter brings what its own volume holds at the top soil's head.
         w0 = gs%water(LITTER_LAYER)
         call follow_litter(0.15_wp, internal_energy_liquid(280.0_wp), huge(1.0_wp))
         call check_close(gs%water(LITTER_LAYER), w0 + th_in * rho_h2o * 0.05_wp / o%porous(LITTER_LAYER)%bulk_density, &
                          1.0e-12_wp, 'growing litter brings the water its volume holds at the top soil''s head')
         !--- On frozen ground, a fifth liquid: the water comes with the soil's ice, at its energy there.
         u_frozen = 0.2_wp * internal_energy_liquid(268.0_wp) + 0.8_wp * cp_ice * 268.0_wp
         w0 = total_water()
         e0 = total_energy()
         add = gs%water(LITTER_LAYER)
         t_before = gs%temp(LITTER_LAYER)
         call follow_litter(0.2_wp, u_frozen, huge(1.0_wp))
         add = gs%water(LITTER_LAYER) - add
         call check(add > 0.0_wp, 'on frozen ground: the litter takes water from the soil')
         call check_close(total_water(), w0, 1.0e-9_wp, 'on frozen ground: the water closes')
         call check_close(total_energy(), e0 + heat(1), 1.0e-9_wp * abs(e0), 'on frozen ground: the energy closes')
         call check_close(heat(1), cp_organic * 0.05_wp * t_before, 1.0e-9_wp * heat(1),                              &
                          'the dry matter enters at the litter''s temperature')
         !--- A litter that holds no water vanishes: all its energy goes with its matter, declared.
         w0 = total_water()
         e0 = total_energy()
         gs%water(LITTER_LAYER)  = 0.0_wp
         gs%energy(LITTER_LAYER) = cp_organic * gs%dry_mass(LITTER_LAYER) * 276.123456789_wp
         e0 = total_energy()
         call follow_litter(0.0_wp, internal_energy_liquid(280.0_wp), huge(1.0_wp))
         call check(gs%energy(LITTER_LAYER) == 0.0_wp .and. gs%dry_mass(LITTER_LAYER) == 0.0_wp                   &
                    .and. gs%water(LITTER_LAYER) == 0.0_wp, 'a dry litter that vanishes keeps nothing')
         call check_close(total_energy(), e0 + heat(1), 1.0e-9_wp * abs(e0), 'and its energy is declared')
         !--- It returns, as before.
         call follow_litter(0.2_wp, internal_energy_liquid(280.0_wp), huge(1.0_wp))
         !--- The top soil holds little above its residual: the litter takes that much only.
         w0 = gs%water(LITTER_LAYER)
         call follow_litter(0.3_wp, internal_energy_liquid(280.0_wp), 1.0e-3_wp)
         call check_close(gs%water(LITTER_LAYER), w0 + 1.0e-3_wp, 1.0e-12_wp,                                     &
                          'no more than the top soil holds above its residual')
      end associate
   contains
      !---~---
      !   The slow step's commit and fill: the litter to the pool that makes litter_mass, new matter
      ! at 280 K, its water drawn from the top soil at a head of -1 m, at most spare.
      !---~---
      subroutine follow_litter(litter_mass, u_water, spare)
         real(wp), intent(in) :: litter_mass, u_water, spare
         real(wp) :: dry_before(N_POROUS), left, added, e_added
         associate (gs => patch%ground_surface(1))
            dry_before = gs%dry_mass(1:N_POROUS)
            call set_litter_layer_from_carbon(gs, o, litter_mass / c2b, 280.0_wp, heat(1))
            left = spare
            call set_surface_layer_water(gs, o, dry_before, -1.0_wp, u_water, added, e_added, left)
         end associate
         patch%soil(1)%theta(1)        = patch%soil(1)%theta(1) - added / (rho_h2o * SOIL_DZ)
         patch%soil(1)%energy(1) = patch%soil(1)%energy(1) - e_added / SOIL_DZ
      end subroutine follow_litter
      real(wp) function total_water()
         total_water = sum(patch%ground_surface(1)%water(1:N_POROUS)) + patch%ground_surface(1)%water(WATER_LAYER)            &
                       + rho_h2o * SOIL_DZ * patch%soil(1)%theta(1)
      end function total_water
      real(wp) function total_energy()
         total_energy = sum(patch%ground_surface(1)%energy(1:N_POROUS)) + patch%ground_surface(1)%energy(WATER_LAYER)         &
                        + SOIL_DZ * patch%soil(1)%energy(1)
      end function total_energy
   end subroutine run_litter_follows
end module test_slow_update_litter

!---~---
!   New litter on frozen ground (set_litter_layer_from_carbon and set_surface_layer_water at a start,
! commit_litter_layer and fill_new_litter_water in a run): a top soil layer at 268 K, a fifth of its
! water liquid on its freezing curve, under a metabolic litter pool that makes 2 cm of litter. At
! a start the litter's water arrives from outside, what its own volume holds at the head the top
! soil layer's liquid gives, with the energy that water has in the soil, and its dry matter at the
! soil's temperature, all of it declared; during a run the water is drawn from the top soil layer,
! whose water and the litter's together are unchanged, and the energy closes on the declared heat.
!---~---
module test_slow_update_sources
   use ed_kinds,                 only : wp, ik
   use ed_constants,             only : c2b, rho_h2o, cp_organic, cp_ice
   use ed_config,                only : ed_config_t
   use ed_therm_lib,             only : internal_energy_liquid
   use ed_biogeochem_params,     only : IP_FAST_GRND
   use ed_polygon_state_vars,    only : polygon_t
   use ed_patch_state_vars,      only : surface_layer_of, set_litter_layer_from_carbon, set_surface_layer_water, &
                                        litter_input_t
   use ed_ground_surface_params, only : LITTER_LAYER, WATER_LAYER, N_POROUS
   use ed_ground_surface_lib,    only : porous_layer_energy, porous_layer_temp
   use ed_soil_hydr_lib,         only : soil_liquid_capacity, soil_theta_to_head, soil_head_to_theta
   use ed_init_bare_ground,      only : init_bare_ground, finalize_init
   use ed_slow_update,           only : commit_litter_layer
   use ed_slow_state,            only : fill_new_litter_water
   use ed_test_support,          only : banner, build_test_config, check, check_close
   implicit none
   private
   public :: run_porous_sources
   real(wp), parameter :: T_SOIL = 268.0_wp      ! [K] the top soil layer's temperature
   real(wp), parameter :: FLIQ_SOIL = 0.2_wp     ! [-] its water's liquid fraction there
   real(wp), parameter :: LITTER = 0.9_wp        ! [kg/m2] the litter the pool makes: 2 cm at 45 kg/m3
contains
   subroutine run_porous_sources()
      type(ed_config_t) :: cfg
      type(polygon_t)   :: poly
      real(wp) :: heat(1), water(1), head, theta_in, u_water, w_new, e_new, w0, e0, dz1, e_water, t0
      real(wp) :: dry_before(N_POROUS, 1)
      call banner('new litter on frozen ground')
      cfg = build_test_config()

      !--- At a start: the water from outside, at the top soil layer's head, temperature and liquid fraction.
      call frozen_stand(cfg, poly)
      associate (c => poly%site%surface(1)%soil_profile%layer_curve(1), m => cfg%ground_surface%porous(LITTER_LAYER), &
                 se => poly%patch%soil(1), theta1 => poly%patch%soil(1)%theta(1))
         head     = soil_theta_to_head(c%retention, se%fliq(1) * theta1, c%theta_sat, c%theta_res, c%par_a, c%par_n)
         theta_in = soil_head_to_theta(m%retention, head, m%theta_sat, m%theta_res, m%curve_par_a, m%curve_par_n)
         w_new    = theta_in * rho_h2o * LITTER / m%bulk_density
         u_water  = se%fliq(1) * internal_energy_liquid(se%temp(1))                                    &
                    + (1.0_wp - se%fliq(1)) * cp_ice * se%temp(1)
         e_new    = cp_organic * LITTER * se%temp(1) + w_new * u_water
      end associate
      dry_before(:, 1) = poly%patch%ground_surface(1)%dry_mass(1:N_POROUS)
      call set_litter_layer_from_carbon(poly%patch%ground_surface(1), cfg%ground_surface,                         &
                                        poly%patch%soil_carbon(1)%carbon(IP_FAST_GRND), poly%patch%soil(1)%temp(1), &
                                        heat(1))
      call set_surface_layer_water(poly%patch%ground_surface(1), cfg%ground_surface, dry_before(:, 1), head, u_water, &
                                   water(1), e_water)
      heat(1) = heat(1) + e_water
      associate (layer => surface_layer_of(poly%patch%ground_surface(1), LITTER_LAYER))
         call check(layer%dry_mass == LITTER, 'new litter on frozen ground: the pool''s matter is the layer''s')
         call check(w_new > 0.0_wp, 'new litter on frozen ground: it holds water at the frozen soil''s head')
         call check_close(layer%water, w_new, 1.0e-12_wp,                                                          &
                          'new litter on frozen ground: it holds what its curve holds at the soil liquid''s head')
         call check_close(layer%energy, e_new, 1.0e-12_wp, 'new litter on frozen ground: its dry heat at the soil''s ' &
                          //'temperature, its water at the soil''s temperature and liquid fraction')
         call check_close(water(1), layer%water, 1.0e-12_wp, 'new litter on frozen ground: its water is declared')
         call check_close(heat(1), layer%energy, 1.0e-12_wp, 'new litter on frozen ground: and all its energy')
      end associate

      !--- During a run: the water drawn from the top soil layer, and only the dry heat declared.
      call frozen_stand(cfg, poly)
      dz1 = poly%site%surface(1)%soil_profile%dz(1)
      w0  = ground_water(poly, dz1)
      e0  = ground_energy(poly, dz1)
      dry_before(:, 1) = poly%patch%ground_surface(1)%dry_mass(1:N_POROUS)
      call commit_litter_layer(poly%patch, cfg%ground_surface, .false., heat)
      call fill_new_litter_water(poly, cfg, dry_before)
      call check(poly%patch%ground_surface(1)%water(LITTER_LAYER) > 0.0_wp,                                &
                 'drawn on frozen ground: the litter takes water from the soil')
      call check_close(ground_water(poly, dz1), w0, 1.0e-12_wp,                                                     &
                       'drawn on frozen ground: the top soil layer''s water and the litter''s are unchanged')
      call check_close(ground_energy(poly, dz1), e0 + heat(1), 1.0e-12_wp,                                          &
                       'drawn on frozen ground: the energy closes on the declared heat')

      !---~---
      !   The next step's litterfall, from leaves at 290 K onto the 268 K litter, enters the pool
      ! (as the soil-carbon step adds it, here with nothing decomposed) and the layer at its
      ! leaves' temperature: the dry heat the layer gains is the heat the litter brought.
      !---~---
      associate (lit => poly%patch%litter_in(1))
         lit = litter_input_t()
         lit%labile_grnd = 0.02_wp
         lit%heat_grnd   = cp_organic * c2b * lit%labile_grnd * 290.0_wp
         poly%patch%soil_carbon(1)%carbon(IP_FAST_GRND) = poly%patch%soil_carbon(1)%carbon(IP_FAST_GRND)        &
                                                          + lit%labile_grnd
      end associate
      e0 = poly%patch%ground_surface(1)%energy(LITTER_LAYER)
      t0 = poly%patch%ground_surface(1)%temp(LITTER_LAYER)
      call commit_litter_layer(poly%patch, cfg%ground_surface, .true., heat)
      call check_close(heat(1), poly%patch%litter_in(1)%heat_grnd, 1.0e-6_wp,                                   &
                       'litterfall: it comes at its leaves'' temperature')
      call check_close(poly%patch%ground_surface(1)%energy(LITTER_LAYER) - e0, heat(1), 1.0e-6_wp,               &
                       'litterfall: its heat is the layer''s')
      call check(poly%patch%ground_surface(1)%temp(LITTER_LAYER) > t0, 'litterfall: warmer litter warms the layer')
   contains
      !---~---
      !   One bare patch whose top soil layer is at T_SOIL, holding the water of which its freezing
      ! curve keeps FLIQ_SOIL liquid there, its energy that state's; no porous layer yet, and the
      ! pool that makes LITTER of litter.
      !---~---
      subroutine frozen_stand(c_in, p_out)
         type(ed_config_t), intent(in)  :: c_in
         type(polygon_t),   intent(out) :: p_out
         real(wp) :: theta_liq, dtheta
         call init_bare_ground(p_out, c_in, 1_ik)
         call finalize_init(p_out)
         associate (prof => p_out%site%surface(1)%soil_profile, se => p_out%patch%soil(1),                  &
                    theta1 => p_out%patch%soil(1)%theta(1))
            call soil_liquid_capacity(prof%layer_curve(1), T_SOIL, theta_liq, dtheta)
            theta1 = theta_liq / FLIQ_SOIL
            call check(theta1 < prof%theta_sat(1), 'frozen stand: the top soil layer holds its water within its pores')
            se%energy(1) = porous_layer_energy(T_SOIL, theta1, prof%dry_heat_capacity(1), prof%layer_curve(1))
            call porous_layer_temp(se%energy(1), theta1, prof%dry_heat_capacity(1), prof%layer_curve(1),        &
                                   se%temp(1), se%fliq(1))
            call check_close(se%temp(1), T_SOIL, 1.0e-10_wp, 'frozen stand: the top soil layer''s temperature')
            call check_close(se%fliq(1), FLIQ_SOIL, 1.0e-10_wp, 'frozen stand: its liquid fraction')
         end associate
         p_out%patch%soil_carbon(1)%carbon(IP_FAST_GRND) = LITTER / c2b
      end subroutine frozen_stand
      !--- [kg/m2] The top soil layer's water and the ground's surface layers'.
      real(wp) function ground_water(p, dz) result(w)
         type(polygon_t), intent(in) :: p
         real(wp),        intent(in) :: dz
         w = rho_h2o * dz * p%patch%soil(1)%theta(1) + p%patch%ground_surface(1)%water(WATER_LAYER)                &
             + p%patch%ground_surface(1)%water(LITTER_LAYER)
      end function ground_water
      !--- [J/m2] Their energy.
      real(wp) function ground_energy(p, dz) result(e)
         type(polygon_t), intent(in) :: p
         real(wp),        intent(in) :: dz
         e = dz * p%patch%soil(1)%energy(1) + p%patch%ground_surface(1)%energy(WATER_LAYER)                   &
             + p%patch%ground_surface(1)%energy(1)
      end function ground_energy
   end subroutine run_porous_sources
end module test_slow_update_sources

!---~---
!   test_slow_update -- the operators of ed_slow_update, the one writer of the stand's
! carbon and structure (docs/science/demography.md §2-§4): the commit, cohort fusion and
! fission, the treefall gaps, patch fusion and termination, a recruit's birth state, the
! restructuring through the slow ledger with soil carbon on, the litter layer following its
! pool, and new litter's water and energy on frozen ground. One module per section, and one the
! ground-surface sections share.
!---~---
program test_slow_update
   use test_slow_update_commit, only : run_commit
   use test_slow_update_cull, only : run_cull
   use test_slow_update_cohorts, only : run_cohort_operators
   use test_slow_update_gaps, only : run_treefall_gaps
   use test_slow_update_patches, only : run_patch_operators
   use test_slow_update_birth, only : run_birth_state
   use test_slow_update_ledger, only : run_restructure_ledger, run_litter_through_boundary
   use test_slow_update_litter, only : run_litter_follows
   use test_slow_update_sources, only : run_porous_sources
   use ed_test_support, only : test_report
   implicit none

   call run_commit()
   call run_cull()
   call run_cohort_operators()
   call run_treefall_gaps()
   call run_patch_operators()
   call run_birth_state()
   call run_restructure_ledger()
   call run_litter_through_boundary()
   call run_litter_follows()
   call run_porous_sources()

   call test_report('test_slow_update')
end program test_slow_update
