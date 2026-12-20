! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_slow_update -- the one place a slow step writes the stand's carbon and structure
! (docs/science/demography.md §2-§6). The laws of ed_demography decide; this module
! applies what it is given and never uses them (src/README.md rule 4). In three sections:
!   1. The step's commit: each cohort's tendencies and growth history, its pools (eq. (8))
!      and density, the recruit pool's credit, patch ageing, the overtopping LAI
!      (eq. (11)) and the canopy-air depth.
!   2. Recruitment: apply_recruitment founds a cohort from each full recruit pool (§3).
!   3. Disturbance: apply_patch_disturbance carves each site's treefall gap (§4).
! The cohorts' and the patches' resolution, which sorts, fuses, splits and culls them (§3, §4,
! eq. (10)), is ed_slow_restructure_cohorts' and ed_slow_restructure_patches'. What each
! operator conserves and hands to the slow ledger is demography.md §5.
!---~---
module ed_slow_update
   use ed_kinds,                only : wp, ik
   use ed_state_coupling,       only : next_growth_slot
   use ed_constants,            only : tiny_num, lnexp_min, lnexp_max, yr_sec, rho_dry_air_ref, umol_2_kgc, c2b
   use ed_ground_surface_params, only : ground_surface_layer_params_t
   use ed_biogeochem_params,    only : IP_FAST_GRND
   use ed_numerics,             only : equal_height_layers
   use ed_cohort_state_vars,    only : cohort_block, cohort_deriv_block, set_cohort_size_from_carbon, &
                                       hold_cohort_tissue_temps, expand_cohort_block, copy_cohort, &
                                       init_cohort, cohort_surface_water, cohort_water_enthalpy, &
                                       cohort_tissue_water, set_cohort_tissue_temps, cohort_deriv_alloc
   use ed_patch_state_vars,     only : patch_block, soil_carbon_state_t, blend_patch_stores, &
                                       add_shed_water, patch_physical_state, DIST_TREEFALL, &
                                       expand_patch_block, cas_set_depth, settle_patch_stores, &
                                       set_litter_layer_from_carbon
   use ed_polygon_state_vars,   only : polygon_t, rebuild_cohort_map, assign_cohort_id, patch_polygon_area, &
                                       assign_patch_id
   use ed_allometry_lib,        only : height_to_diameter, carbon_to_structure
   use ed_config,               only : ed_config_t, growth_window_steps
   use ed_diag_vars,            only : inherit_patch_diag, PA_DISTURB_AREA, PA_MORT_C_DISTURB, &
                                       CO_DDIAMETER_DT, CO_DAGB_DT, CO_MORT_RATE
   use ed_slow_ledger,          only : slow_ledger_t, slow_ledger_declare
   use ed_slow_state,           only : slow_step_data_t, kill_report_t, open_kill_report, report_kill,   &
                                       draw_root_zone_water
   use ed_therm_lib,            only : internal_energy_liquid
   use ed_slow_restructure_cohorts, only : sort_cohorts
   use ed_slow_restructure_patches, only : sort_patches
   implicit none
   private

   public :: commit_vegetation_step, update_cohort_derivatives, fill_cohort_deriv, update_cohort_states
   public :: advance_pool, accumulate_recruit_pool, age_patches, update_overtopping_lai
   public :: commit_trait_carbon, commit_soil_carbon, commit_litter_layer
   public :: refresh_canopy_depth, apply_recruitment, apply_patch_disturbance

   !---~---
   !   How far past its bound a quantity may land from round-off alone, in epsilons of the magnitudes
   ! it touches (demography.md §2). An emptied pool, or a density decline aimed at the floor, gets
   ! there through four roundings of half an epsilon each, so 4 leaves a factor of two to spare.
   !---~---
   real(wp), parameter :: ROUNDOFF_EPSILONS = 4.0_wp

contains

   !--- 1. The step's commit: tendencies, pools and density, recruit pool, ageing, canopy

   !---~---
   !   Commit one step's growth and mortality (docs/science/demography.md §2): take the growth
   ! history's slot for this step's sample, build each cohort's tendencies, keep the density
   ! and leaf carbon the commit starts from in the step record, then advance the pools and
   ! the density.
   !---~---
   subroutine commit_vegetation_step(poly, cfg, step)
      type(polygon_t),        intent(inout) :: poly
      type(ed_config_t),    intent(in)      :: cfg
      type(slow_step_data_t), intent(inout) :: step   ! reads the pools' changes and mortality; fills the *_before
      integer(ik) :: n_window

      n_window = growth_window_steps(cfg)
      poly%growth_hist_pos = next_growth_slot(poly%growth_hist_pos, n_window)
      call cohort_deriv_alloc(poly%deriv, poly%cohort%n)
      call update_cohort_derivatives(poly, step, cfg%dt_years, n_window, poly%growth_hist_pos)
      step%nplant_before      = poly%cohort%nplant(1:poly%cohort%n)
      step%leaf_carbon_before = poly%cohort%leaf_carbon(1:poly%cohort%n)
      call update_cohort_states(poly%cohort, poly%deriv, cfg%dt_years, cfg%demography%negligible_nplant)
   end subroutine commit_vegetation_step

   !---~---
   !   Each cohort's tendencies for the applier, which commits them: the four pools' rates of
   ! change, the log-space mortality rate, and the realized diameter rate, entered in the
   ! growth history that mortality averages. Nothing is committed here; the diameter comes from
   ! the allometry's inverse at the tentative pools (docs/science/demography.md §1-§2).
   !---~---
   subroutine update_cohort_derivatives(poly, step, dt_yr, n_window, hist_pos)
      type(polygon_t),          intent(inout) :: poly       ! fills poly%deriv and the growth history
      type(slow_step_data_t),   intent(in)    :: step       ! reads the pools' changes and mortality
      real(wp),                 intent(in)    :: dt_yr
      integer(ik),              intent(in)    :: n_window, hist_pos
      integer(ik) :: i
      real(wp)    :: lc_new, fc_new, wc_new, nc_new
      real(wp)    :: diameter_new, height_new, ba_new, agb_new, la_new, diameter_rate, ring_rate, ring_diameter
      real(wp)    :: ring_scratch(4)   ! the would-be height, basal area, AGB, leaf area: unused

      associate (cohort => poly%cohort, mortality => step%mortality)
         do i = 1_ik, cohort%n
            !---~---
            !   Tentative pools by the applier's own rule (advance_pool): an overdraw stays
            ! negative, for the bounds guard to name (docs/science/demography.md eq. (8)).
            !---~---
            lc_new = advance_pool(cohort%leaf_carbon(i),          step%d_leaf(i))
            fc_new = advance_pool(cohort%fineroot_carbon(i),      step%d_fineroot(i))
            wc_new = advance_pool(cohort%wood_carbon(i),          step%d_wood(i))
            nc_new = advance_pool(cohort%nonstructural_carbon(i), step%d_nonstructural(i))
            !---~---
            !   The tentative geometry, for the reported growth rates; update_cohort_states
            ! derives the same geometry from the committed pools.
            !---~---
            call carbon_to_structure(cohort%pft_table%allom(cohort%pft(i)), wc_new, lc_new,          &
                                     cohort%pft_table%wood_density(cohort%pft(i)), cohort%sla(i),   &
                                     diameter_new, height_new, ba_new, agb_new, la_new)
            !---~---
            !   The pools' tendencies, and the diameter rate into the growth history: the realized
            ! one, or with the stand frozen the one the unbuilt wood would have made
            ! (hold_frozen_growth), so the growth memory is a growing stand's.
            !---~---
            diameter_rate = (diameter_new - cohort%diameter(i)) / dt_yr
            ring_rate = diameter_rate
            if (allocated(step%wood_unbuilt)) then        ! a step built by hand may carry none
               if (step%wood_unbuilt(i) > 0.0_wp) then
                  call carbon_to_structure(cohort%pft_table%allom(cohort%pft(i)),                      &
                                           advance_pool(wc_new, step%wood_unbuilt(i)), lc_new,        &
                                           cohort%pft_table%wood_density(cohort%pft(i)), cohort%sla(i), &
                                           ring_diameter, ring_scratch(1), ring_scratch(2), ring_scratch(3), &
                                           ring_scratch(4))
                  ring_rate = (ring_diameter - cohort%diameter(i)) / dt_yr
               end if
            end if
            call fill_cohort_deriv(cohort, i, poly%deriv, dt_yr, mortality(i), ring_rate,           &
                                   lc_new, fc_new, wc_new, nc_new, n_window, hist_pos)
            !---~---
            !   Copy the reported rates into the slow cohort block, which follows the cohort
            ! reordering; poly%deriv does not (docs/science/diagnostics.md §8, "The one trap").
            !---~---
            if (cohort%sdiag%active) then
               cohort%sdiag%v(CO_DDIAMETER_DT,   i) = diameter_rate
               cohort%sdiag%v(CO_DAGB_DT,   i) = (agb_new - cohort%agb(i)) / dt_yr
               cohort%sdiag%v(CO_MORT_RATE, i) = mortality(i)
               cohort%sdiag%w(i)               = 1.0_wp
            end if
         end do
      end associate
   end subroutine update_cohort_derivatives

   !---~---
   !   Cohort i's tendency from the new carbon pools the caller computed (carbon allocation
   ! or empirical growth law): each pool's rate is (new - old)/dt, the density's is
   ! -mortality in log space. It also adds ring_sample to the growth history (eq. (2)).
   !---~---
   subroutine fill_cohort_deriv(cohort, i, deriv, dt_yr, mortality, ring_sample,                   &
                                leaf_carbon_new, fineroot_carbon_new, wood_carbon_new,              &
                                nonstructural_carbon_new, n_window, hist_pos)
      type(cohort_block),       intent(inout) :: cohort
      integer(ik),              intent(in)    :: i
      type(cohort_deriv_block), intent(inout) :: deriv
      real(wp),                 intent(in)    :: dt_yr, mortality, ring_sample
      real(wp),                 intent(in)    :: leaf_carbon_new, fineroot_carbon_new, wood_carbon_new
      real(wp),                 intent(in)    :: nonstructural_carbon_new
      integer(ik),              intent(in)    :: n_window, hist_pos

      deriv%d_leaf_carbon_dt(i)          = (leaf_carbon_new          - cohort%leaf_carbon(i))          / dt_yr
      deriv%d_fineroot_carbon_dt(i)      = (fineroot_carbon_new      - cohort%fineroot_carbon(i))      / dt_yr
      deriv%d_wood_carbon_dt(i)          = (wood_carbon_new          - cohort%wood_carbon(i))          / dt_yr
      deriv%d_nonstructural_carbon_dt(i) = (nonstructural_carbon_new - cohort%nonstructural_carbon(i)) / dt_yr
      deriv%dln_nplant_dt(i)             = -mortality
      !---~---
      !   Write the sample over the oldest and sum the window from the buffer itself, not as
      ! a running total (demography.md §1); the slots not yet written are 0, cleared by
      ! init_cohort.
      !---~---
      if (cohort%growth_count(i) < n_window) cohort%growth_count(i) = cohort%growth_count(i) + 1_ik
      cohort%growth_hist(hist_pos, i) = ring_sample
      cohort%growth_accum(i) = sum(cohort%growth_hist(1:n_window, i))
      cohort%growth_avg(i) = cohort%growth_accum(i) / real(cohort%growth_count(i), wp)
   end subroutine fill_cohort_deriv

   !---~---
   !   Advance every cohort's pools (advance_pool, eq. (8)) and density (advance_density, in
   ! log space, stopped at the floor `negligible`) by the tendencies over dt_yr, then
   ! derive the geometry from the committed carbon, as fusion and fission derive it. The
   ! tissue made or lost came or went at the tissue's temperature, which its energy is
   ! held to (demography.md §2; conservation.md §4).
   !---~---
   subroutine update_cohort_states(cohort, deriv, dt_yr, negligible)
      type(cohort_block),       intent(inout) :: cohort
      type(cohort_deriv_block), intent(in)    :: deriv
      real(wp),                 intent(in)    :: dt_yr, negligible
      integer(ik) :: i
      do i = 1_ik, cohort%n
         cohort%leaf_carbon(i)          = advance_pool(cohort%leaf_carbon(i),          deriv%d_leaf_carbon_dt(i) * dt_yr)
         cohort%fineroot_carbon(i)      = advance_pool(cohort%fineroot_carbon(i),      deriv%d_fineroot_carbon_dt(i) * dt_yr)
         cohort%wood_carbon(i)          = advance_pool(cohort%wood_carbon(i),          deriv%d_wood_carbon_dt(i) * dt_yr)
         cohort%nonstructural_carbon(i) = advance_pool(cohort%nonstructural_carbon(i),                    &
                                                       deriv%d_nonstructural_carbon_dt(i) * dt_yr)
         cohort%nplant(i)               = advance_density(cohort%nplant(i), deriv%dln_nplant_dt(i) * dt_yr, negligible)
         call set_cohort_size_from_carbon(cohort, i)
         call hold_cohort_tissue_temps(cohort, i)
      end do
   end subroutine update_cohort_states

   !---~---
   !   The density after the log-space change dln, stopped at the floor (demography.md §2).
   ! A decline that reaches the floor, to within the round-off of comparing the two in log
   ! space, ends exactly on it, so the cull finds it there; a cohort already at or below
   ! the floor is not taken lower. The `1 +` counts the quotient's own rounding.
   !---~---
   elemental pure real(wp) function advance_density(nplant, dln, floor) result(nplant_new)
      real(wp), intent(in) :: nplant   ! [plant/m2] the density
      real(wp), intent(in) :: dln      ! [-] its change in log space over the step, -mortality*dt
      real(wp), intent(in) :: floor    ! [plant/m2] the density floor, negligible_nplant
      real(wp) :: floor_dln
      floor_dln = min(0.0_wp, log(max(floor, tiny_num) / max(nplant, tiny_num)))
      if (floor_dln < 0.0_wp .and. dln - floor_dln <= ROUNDOFF_EPSILONS * epsilon(dln)              &
                                                     * (1.0_wp + abs(floor_dln) + abs(dln))) then
         nplant_new = floor
      else
         nplant_new = nplant * exp(min(max(max(dln, floor_dln), lnexp_min), lnexp_max))
      end if
   end function advance_density

   !---~---
   !   A carbon pool advanced by its change over the step, eq. (8). A result below zero by
   ! no more than ROUNDOFF_EPSILONS of |pool| + |change| is round-off and set to 0. An
   ! overdraw further below is left as it is, so the bounds check (cohort_bad_field) stops
   ! the run and names the pool (demography.md §2).
   !---~---
   elemental pure real(wp) function advance_pool(pool, change) result(pool_new)
      real(wp), intent(in) :: pool, change    ! [kgC/plant] the pool, and its change over the step
      pool_new = pool + change
      if (pool_new < 0.0_wp .and.                                                                  &
          -pool_new <= ROUNDOFF_EPSILONS * epsilon(pool_new) * (abs(pool) + abs(change))) pool_new = 0.0_wp
   end function advance_pool

   !---~---
   !   Credit one step's recruitment into each (PFT, patch) recruit pool, and report the seed
   ! rain, the part no parent at the site paid for. The parents' share is debited and credited
   ! in the same phase, so it is internal. include_pft gates the seed rain as it gates the rate
   ! (docs/science/demography.md §2; conservation.md §3).
   !---~---
   subroutine accumulate_recruit_pool(poly, cfg, recruitment, dt_yr, seed_rain_carbon)
      type(polygon_t),     intent(inout) :: poly
      type(ed_config_t),   intent(in)    :: cfg
      real(wp),            intent(in)    :: recruitment(:,:)  ! [plant/m2/yr] (pft, patch)
      real(wp),            intent(in)    :: dt_yr
      real(wp),            intent(out)   :: seed_rain_carbon  ! [kgC/m2 site] the external part
      integer(ik) :: ip, pf

      seed_rain_carbon = 0.0_wp
      associate (patch => poly%patch, pft => poly%cohort%pft_table)
         do ip = 1_ik, patch%n
            do pf = 1_ik, poly%n_pft
               patch%recruit_pool(pf, ip) = patch%recruit_pool(pf, ip) + recruitment(pf, ip) * dt_yr
               if (pft%include_pft(pf) /= 1_ik) cycle
               seed_rain_carbon = seed_rain_carbon + patch_polygon_area(poly, ip)                  &
                                * pft%seed_rain_recruits(pf) * dt_yr * pft%recruit_carbon(pf)
            end do
         end do
      end associate
   end subroutine accumulate_recruit_pool

   !--- Age every patch by dt_yr.
   subroutine age_patches(patch, dt_yr)
      type(patch_block), intent(inout) :: patch
      real(wp),          intent(in)    :: dt_yr
      integer(ik) :: ip
      do ip = 1_ik, patch%n
         patch%age(ip) = patch%age(ip) + dt_yr
      end do
   end subroutine age_patches

   !---~---
   !   The soil-carbon step's new pools and lignin, per patch, from ed_slow_state's
   ! advance_soil_carbon (docs/science/soil_carbon.md §6).
   !---~---
   subroutine commit_soil_carbon(patch, pools_new)
      type(patch_block),         intent(inout) :: patch
      type(soil_carbon_state_t), intent(in)    :: pools_new(:)   ! (patch)
      patch%soil_carbon(1:patch%n) = pools_new(1:patch%n)
   end subroutine commit_soil_carbon

   !---~---
   !   Each patch's litter layer follows its pool, as a cohort's size follows its carbon
   ! (set_litter_layer_from_carbon, docs/science/ground_surface_layers.md §5): its dry matter from
   ! the above-ground metabolic litter pool, matter that starts a layer entering at the top soil
   ! layer's temperature. with_inputs: the step's litter (litter_in) entered the pool, and its
   ! above-ground labile matter comes at the temperatures its tissues fell at. heat [J/m2]
   ! (patch) returns the dry heat that came in (out if < 0), for the caller to declare; the water
   ! new matter brings is ed_slow_state's fill_new_litter_water.
   !---~---
   subroutine commit_litter_layer(patch, params, with_inputs, heat)
      type(patch_block),                   intent(inout) :: patch
      type(ground_surface_layer_params_t), intent(in)    :: params
      logical,                             intent(in)    :: with_inputs
      real(wp),                            intent(out)   :: heat(:)   ! [J/m2] (patch)
      integer(ik) :: ip
      do ip = 1_ik, patch%n
         if (with_inputs) then
            call set_litter_layer_from_carbon(patch%ground_surface(ip), params,                                &
                                              patch%soil_carbon(ip)%carbon(IP_FAST_GRND),                      &
                                              patch%soil(ip)%temp(1), heat(ip),                                &
                                              c2b * patch%litter_in(ip)%labile_grnd,                           &
                                              patch%litter_in(ip)%heat_grnd)
         else
            call set_litter_layer_from_carbon(patch%ground_surface(ip), params,                                &
                                              patch%soil_carbon(ip)%carbon(IP_FAST_GRND),                      &
                                              patch%soil(ip)%temp(1), heat(ip))
         end if
      end do
   end subroutine commit_litter_layer

   !---~---
   !   The leaf and storage carbon a trait change leaves, at constant total carbon: the
   ! light plasticity's resorption and a restart's re-acclimation, from ed_slow_state
   ! (docs/science/plant_traits.md §4-§5). Leaf area follows the new SLA; the tissues
   ! keep their temperatures.
   !---~---
   subroutine commit_trait_carbon(poly, leaf_carbon_new, storage_new)
      type(polygon_t), intent(inout) :: poly
      real(wp),        intent(in)    :: leaf_carbon_new(:)   ! [kgC/plant] (cohort)
      real(wp),        intent(in)    :: storage_new(:)       ! [kgC/plant] (cohort)
      integer(ik) :: j
      do j = 1_ik, poly%cohort%n
         poly%cohort%leaf_carbon(j)          = leaf_carbon_new(j)
         poly%cohort%nonstructural_carbon(j) = storage_new(j)
         call set_cohort_size_from_carbon(poly%cohort, j)   ! leaf_area = sla*leaf_carbon
         call hold_cohort_tissue_temps(poly%cohort, j)      ! the moved leaf carbon left at the leaf's temperature
      end do
   end subroutine commit_trait_carbon

   !---~---
   !   Each cohort's overtopping LAI, eq. (11) of demography.md §6: the LAI of the taller
   ! cohorts in its patch, in one top-down pass. Equal-height cohorts share a layer and do
   ! not shade each other, as in the radiation (equal_height_layers).
   !---~---
   subroutine update_overtopping_lai(poly)
      type(polygon_t), intent(inout) :: poly
      integer(ik) :: ip, i0, i1, i, j, k, il, n_layer
      real(wp)    :: cum, over_lai, layer_lai

      associate (cohort => poly%cohort, patch => poly%patch)
         do ip = 1_ik, patch%n
            i0  = patch%cohort_offset(ip)
            i1  = i0 + patch%cohort_count(ip) - 1_ik
            block
               integer(ik) :: layer(i0:i1)
               call equal_height_layers(cohort%height(i0:i1), i1 - i0 + 1_ik, layer, n_layer)
               cum = 0.0_wp                                ! overtopping LAI accumulator
               i   = i0
               do il = 1_ik, n_layer
                  k = i
                  do while (k < i1)
                     if (layer(k + 1_ik) /= il) exit
                     k = k + 1_ik
                  end do
                  over_lai  = cum
                  layer_lai = 0.0_wp
                  do j = i, k
                     cohort%overtopping_lai(j) = over_lai
                     layer_lai = layer_lai + cohort%nplant(j) * cohort%leaf_area(j)
                  end do
                  cum = cum + layer_lai                     ! whole layer shades those below
                  i   = k + 1_ik
               end do
            end block
         end do
      end associate
   end subroutine update_overtopping_lai

   !---~---
   !   refresh_canopy_depth -- each patch's canopy-air depth, the tallest cohort plus the
   ! freeboard, floored. The only writer of can_depth, which sets the canopy air's
   ! capacity and the height the forcing is moved to (canopy_air_space_biophysics.md;
   ! forcing.md Step 2).
   !---~---
   subroutine refresh_canopy_depth(poly, cfg, ledger)
      type(polygon_t),     intent(inout) :: poly
      type(ed_config_t), intent(in)      :: cfg
      type(slow_ledger_t), intent(inout) :: ledger   ! an inactive one books nothing
      real(wp)    :: h_top, depth_new, de, dw, dc
      integer(ik) :: ip, i0, i1, i
      logical     :: book
      if (.not. allocated(poly%patch%cas)) return
      book = ledger%active   ! without an active ledger the resize is a plain geometry update
      do ip = 1_ik, poly%patch%n
         i0 = poly%patch%cohort_offset(ip)
         i1 = i0 + poly%patch%cohort_count(ip) - 1_ik
         h_top = 0.0_wp
         do i = i0, i1
            h_top = max(h_top, poly%cohort%height(i))
         end do
         depth_new = max(cfg%aero%min_canopy_depth, h_top + cfg%aero%canopy_freeboard)
         if (book) then
            !--- Air entrained or detrained is declared (conservation.md §3).
            call cas_set_depth(poly%patch%cas(ip), depth_new, rho_dry=rho_dry_air_ref,             &
                               de_open=de, dw_open=dw, dc_open=dc)
            call slow_ledger_declare(ledger,                                                       &
                     energy_in=patch_polygon_area(poly, ip) * de, water_in=patch_polygon_area(poly, ip) * dw, &
                     carbon_in=patch_polygon_area(poly, ip) * dc * umol_2_kgc)
         else
            call cas_set_depth(poly%patch%cas(ip), depth_new)
         end if
      end do
   end subroutine refresh_canopy_depth

   !--- 2. Recruitment: found a cohort from each full recruit pool

   !---~---
   !   Recruitment: a recruit pool the founding law releases founds one cohort at the
   ! smallest tracked height and is reset; a smaller pool carries over. The driver credits
   ! the pool daily (accumulate_recruit_pool) and this consumes it monthly (demography.md
   ! §2-§3). It changes the cohort count, so it lives with the cohort operators.
   !---~---
   subroutine apply_recruitment(poly, cfg, found, carbon_drawn, heat_drawn, water_drawn)
      type(polygon_t),     intent(inout) :: poly
      type(ed_config_t),   intent(in)    :: cfg
      logical,             intent(in)    :: found(:,:)   ! (pft, patch) the pools that found a cohort
      !---~---
      !   What the recruits drew from outside the model, for the caller to declare to the
      ! slow ledger: their carbon beyond the carbon_min per plant the pool paid for, their
      ! tissues' heat, and the water the rooted soil could not give them. Recruitment stands
      ! in for the sizes below each PFT's min_recruit_height, which the model does not
      ! represent, so the draw comes from the free atmosphere, not the canopy air
      ! (demography.md §3; conservation.md §3).
      !---~---
      real(wp),            intent(out)   :: carbon_drawn  ! [kgC/m2 site]
      real(wp),            intent(out)   :: heat_drawn    ! [J/m2 site]
      real(wp),            intent(out)   :: water_drawn   ! [kg/m2 site]
      integer(ik) :: ip, pf, np, m, nspawn, n_before, k
      real(wp)    :: recruit_diameter, endow, t_birth, psi_birth, c_tot, e_tot, w_tot, leaf_share, area
      real(wp), allocatable :: demand(:), delivered(:), enthalpy(:)

      c_tot = 0.0_wp
      e_tot = 0.0_wp
      w_tot = 0.0_wp
      carbon_drawn = 0.0_wp
      heat_drawn   = 0.0_wp
      water_drawn  = 0.0_wp
      np = poly%patch%n
      if (np < 1_ik) return

      !--- Count the pools that found a cohort.
      nspawn = 0_ik
      do ip = 1_ik, np
         do pf = 1_ik, poly%n_pft
            if (found(pf, ip)) nspawn = nspawn + 1_ik
         end do
      end do
      !---~---
      !   No pool reached it: nothing is born, so nothing is drawn (the seed rain is declared
      ! daily, as it arrives, by accumulate_recruit_pool).
      !---~---
      if (nspawn == 0_ik) return

      call expand_cohort_block(poly%cohort, poly%cohort%n + nspawn)
      n_before = poly%cohort%n
      m = poly%cohort%n
      associate (cohort => poly%cohort, patch => poly%patch, pft => poly%cohort%pft_table)
         do ip = 1_ik, np
            do pf = 1_ik, poly%n_pft
               if (.not. found(pf, ip)) cycle
               m = m + 1_ik
               !--- Every PFT recruits at its own min_recruit_height, on its own curve.
               recruit_diameter = height_to_diameter(cohort%pft_table%allom(pf), pft%min_recruit_height(pf))
               !---~---
               !   Born in its patch's state: at the canopy-air temperature, holding the water
               ! its tissues hold at the top soil layer's potential (patch_physical_state).
               !---~---
               call patch_physical_state(patch%cas(ip), patch%soil(ip),                          &
                                         poly%site%surface(patch%owner_site(ip)), t_birth, psi_birth)
               call init_cohort(cohort, m, pft, pf, ip, patch%recruit_pool(pf, ip), recruit_diameter,   &
                                t_birth, psi_birth)
               !---~---
               !   The draw: everything the new cohort holds, less the reproduction carbon the
               ! pool paid for at carbon_min per plant.
               !---~---
               endow = cohort%leaf_carbon(m) + cohort%fineroot_carbon(m)                           &
                     + cohort%wood_carbon(m) + cohort%nonstructural_carbon(m)
               c_tot = c_tot + patch_polygon_area(poly, ip) * patch%recruit_pool(pf, ip)            &
                             * (endow - pft%recruit_carbon(pf))
               patch%recruit_pool(pf, ip) = 0.0_wp
            end do
         end do
         cohort%n = m
      end associate

      !---~---
      !   The recruits' water comes from the rooted soil, as the growth's does: each keeps the
      ! water it was born with, and the enthalpy the soil's water carries replaces that water's,
      ! tissue by tissue in proportion to its water (soil_plant_water.md §2). What the soil
      ! cannot give, the tissues' dry heat and that water's enthalpy at birth, is drawn from
      ! outside.
      !---~---
      allocate(demand(poly%cohort%n), delivered(poly%cohort%n), enthalpy(poly%cohort%n))
      demand = 0.0_wp
      associate (cohort => poly%cohort)
         do k = n_before + 1_ik, cohort%n
            demand(k) = max(cohort%leaf_water_mass(k), 0.0_wp) + max(cohort%wood_water_mass(k), 0.0_wp)
         end do
         call draw_root_zone_water(poly, demand, delivered, enthalpy)
         do k = n_before + 1_ik, cohort%n
            if (delivered(k) > 0.0_wp) then
               leaf_share = max(cohort%leaf_water_mass(k), 0.0_wp) / demand(k)
               cohort%leaf_energy(k) = cohort%leaf_energy(k) + leaf_share * (enthalpy(k)                &
                                     - delivered(k) * internal_energy_liquid(cohort%leaf_temp(k)))
               cohort%wood_energy(k) = cohort%wood_energy(k) + (1.0_wp - leaf_share) * (enthalpy(k)     &
                                     - delivered(k) * internal_energy_liquid(cohort%wood_temp(k)))
               call set_cohort_tissue_temps(cohort, k)
            end if
            area  = patch_polygon_area(poly, cohort%owner_patch(k))
            e_tot = e_tot + area * cohort%nplant(k)                                                     &
                          * (cohort%leaf_energy(k) + cohort%wood_energy(k) - enthalpy(k))
            w_tot = w_tot + area * (cohort_tissue_water(cohort, k) - cohort%nplant(k) * delivered(k))
         end do
      end associate

      carbon_drawn = c_tot
      heat_drawn   = e_tot
      water_drawn  = w_tot

      !--- Each new cohort takes a new id.
      do k = n_before + 1_ik, poly%cohort%n
         call assign_cohort_id(poly, k)
      end do

      call rebuild_cohort_map(poly)
      call sort_cohorts(poly)
   end subroutine apply_recruitment

   !--- 3. Disturbance: each site's treefall gap

   !---~---
   !   Treefall gaps (demography.md §4): the share `frac` of every patch's area the law
   ! decided becomes one age-0 gap per site. The cohorts it says survive move into it, the
   ! rest die in it, and each donor keeps (1-frac) of its area. Site
   ! area is conserved; plant number is not, since the killed canopy is the disturbance.
   !---~---
   subroutine apply_patch_disturbance(poly, cfg, frac, survives, water_shed, kills)
      type(polygon_t),       intent(inout) :: poly
      type(ed_config_t),   intent(in)    :: cfg
      real(wp),            intent(in)    :: frac          ! [-] the disturbed share (decide_disturbance)
      logical,             intent(in)    :: survives(:)   ! (cohort) survives into the gap
      !--- What the killed canopy handed on, for the caller to declare to the slow ledger.
      real(wp),            intent(out)   :: water_shed  ! [kg/m2 polygon] tissue + surface water -> the gaps' ground
      type(kill_report_t), intent(out)   :: kills       ! the killed canopy's carbon (kill_litter)
      integer(ik) :: np0, newp, d, i, i0, i1, m, m0, nsurv, is, p0, p1
      real(wp)    :: new_area, atot
      real(wp), allocatable :: donor_area(:)
      real(wp)    :: lost_density
      real(wp)    :: kill_frac, w_kill, w_tot

      w_tot = 0.0_wp
      water_shed = 0.0_wp
      call open_kill_report(kills, max(poly%cohort%n, 1_ik))

      np0 = poly%patch%n
      if (np0 < 1_ik .or. frac <= tiny_num) return

      !--- Disturbed area fraction this step, and the aggregate new-patch area.
      new_area = frac * sum(poly%patch%area(1:np0))
      if (new_area <= tiny_num) return

      !---~---
      !   The disturbed area, written on the donors before the gaps are added; each gap inherits
      ! its donors' rows (inherit_patch_diag, below). The rate frac/dt_yr [1/yr] times the
      ! weight dt_yr x yr_sec [s] is frac x yr_sec (diagnostics.md §4, "The slow rows").
      !---~---
      if (poly%patch%diag%active) then
         do i = 1_ik, np0
            poly%patch%diag%v(PA_DISTURB_AREA, i) = poly%patch%diag%v(PA_DISTURB_AREA, i)          &
                                                  + frac * yr_sec
         end do
      end if

      !---~---
      !   Count the survivors. The other branch writes the disturbance's mortality carbon on the
      ! donors, per m2 of their original ground: the shrunk donors and the gap that inherits
      ! their rows weigh it by that area, so the site total is exact (dt_yr cancels as above).
      !---~---
      nsurv = 0_ik
      do i = 1_ik, poly%cohort%n
         if (survives(i)) then
            nsurv = nsurv + 1_ik
         else if (poly%patch%diag%active) then
            d = poly%cohort%owner_patch(i)
            poly%patch%diag%v(PA_MORT_C_DISTURB, d) = poly%patch%diag%v(PA_MORT_C_DISTURB, d)      &
               + poly%cohort%nplant(i) * frac * yr_sec                                             &
                 * (poly%cohort%leaf_carbon(i)     + poly%cohort%fineroot_carbon(i)                &
                  + poly%cohort%wood_carbon(i)     + poly%cohort%nonstructural_carbon(i))
         end if
      end do

      call expand_patch_block(poly%patch, np0 + poly%site%n, poly%n_pft)
      call expand_cohort_block(poly%cohort, poly%cohort%n + nsurv)
      m0 = poly%cohort%n                         ! cohorts before the survivors are moved in
      allocate(donor_area(np0))

      !---~---
      !   One gap per site, cut from that site's patches: their areas are fractions of it. The
      ! gaps go at the end of the block, and sort_patches below puts each in its site.
      !---~---
      newp = np0
      do is = 1_ik, poly%site%n
         p0 = poly%site%patch_offset(is)
         p1 = p0 + poly%site%patch_count(is) - 1_ik
         if (p1 < p0) cycle
         new_area = frac * sum(poly%patch%area(p0:p1))
         if (new_area <= tiny_num) cycle
         newp = newp + 1_ik
         call assign_patch_id(poly, newp)   ! the gap's id, which the kill report names it by

         associate (cohort => poly%cohort, patch => poly%patch)
            !--- A new age-0 treefall gap.
            patch%area(newp)           = new_area
            patch%age(newp)            = 0.0_wp
            patch%dist_type(newp)      = DIST_TREEFALL
            patch%owner_site(newp)     = is
            !--- The handoffs, set from the donors' below; the integrator's seed starts cold.
            patch%owed(newp)%water_rate = 0.0_wp
            patch%owed(newp)%enthalpy_rate = 0.0_wp
            patch%owed(newp)%co2_rate   = 0.0_wp
            patch%adapt_dt_last(newp)   = 0.0_wp   ! a fresh gap cold-starts the controller
            patch%fast_cost(newp)       = 0.0_wp   ! and is not yet measured
            patch%n = newp

            !---~---
            !   The gap inherits the area-weighted mean of its donors' stores, the recruit pool among
            ! them: a gap does not sterilise the ground it opens (demography.md §4). So too the
            ! handoffs the last slow step left the donors' ground and air, as rates per m2 the next
            ! fast window delivers (the shed water and its heat, the CO2 owed; conservation.md §3):
            ! the donors keep 1 - frac of their area, so the gap, cut from the rest, takes the
            ! rest of what they are owed.
            !---~---
            atot = sum(patch%area(p0:p1))                       ! donors still hold pre-disturbance area here
            if (atot > tiny_num) then
               call blend_patch_stores(patch, newp, patch%area(p0) / atot, p0, 0.0_wp, p0,                   &
                                       cfg%ground_surface%water%refrozen_radius)
               do d = p0 + 1_ik, p1
                  call blend_patch_stores(patch, newp, 1.0_wp, newp, patch%area(d) / atot, d,                   &
                                          cfg%ground_surface%water%refrozen_radius)
               end do
               !--- The owed rates are summed over the donors in one pass, in place of the blend's running mean.
               patch%owed(newp)%water_rate = sum(patch%area(p0:p1) * patch%owed(p0:p1)%water_rate) / atot
               patch%owed(newp)%enthalpy_rate = sum(patch%area(p0:p1) * patch%owed(p0:p1)%enthalpy_rate) / atot
               patch%owed(newp)%co2_rate   = sum(patch%area(p0:p1) * patch%owed(p0:p1)%co2_rate) / atot
               call settle_patch_stores(patch, newp, poly%site%surface(is), cfg%ground_surface)
            end if

            !---~---
            !   Survivors move in at the density the disturbed share of their patch gives over the gap's
            ! area; the killed canopy's carbon, at that density, is reported for the gap's litter
            ! (soil_carbon.md §5).
            !---~---
            m = cohort%n
            do d = p0, p1
               i0 = patch%cohort_offset(d)
               i1 = i0 + patch%cohort_count(d) - 1_ik
               do i = i0, i1
                  if (.not. survives(i)) then                                     ! canopy dies in gap
                     !---~---
                     !   The killed canopy's water goes to the gap's ground down the channel turnover
                     ! shedding uses (conservation.md §3); its tissue heat is a thermal-mass change
                     ! the caller declares (conservation.md §4). kill_frac is the share of the
                     ! cohort's area density the gap takes, the factor the survivor branch uses.
                     !---~---
                     kill_frac = frac * patch%area(d)
                     w_kill = kill_frac * (cohort_tissue_water(cohort, i) + cohort_surface_water(cohort, i))
                     call add_shed_water(patch, newp, w_kill / new_area,                               &
                                         kill_frac * cohort%nplant(i) * cohort_water_enthalpy(cohort, i)   &
                                         / new_area, cfg%dt_slow)
                     w_tot = w_tot + poly%site%area(is) * w_kill   ! w_kill is per m2 of the site
                     lost_density = cohort%nplant(i) * (frac * patch%area(d) / new_area)
                     call report_kill(kills, patch%global_id(newp), cohort%pft(i),                    &
                              lost_density * cohort%leaf_carbon(i), lost_density * cohort%fineroot_carbon(i), &
                              lost_density * cohort%wood_carbon(i),                                    &
                              lost_density * cohort%nonstructural_carbon(i),                           &
                              cohort%leaf_temp(i), cohort%wood_temp(i))
                     cycle
                  end if
                  m = m + 1_ik
                  call copy_cohort(cohort, m, i)
                  cohort%nplant(m)      = cohort%nplant(i) * (frac * patch%area(d) / new_area)
                  cohort%owner_patch(m) = newp
               end do
            end do
            cohort%n = m

            !--- Donors keep the undisturbed remainder (all their cohorts intact).
            do d = p0, p1
               patch%area(d) = (1.0_wp - frac) * patch%area(d)
            end do
         end associate

         !---~---
         !   The gap takes its donors' diagnostic rows blended on area, so the stand's
         ! Sum(area x value) is unchanged by the carving (diagnostics.md §4). Every donor
         ! lost the same share, so their current areas blend as their original ones.
         !---~---
         donor_area = 0.0_wp
         donor_area(p0:p1) = poly%patch%area(p0:p1)
         call inherit_patch_diag(poly%patch%diag, newp, donor_area)
      end do

      water_shed = w_tot

      !--- The survivors copied into the gaps take new ids; the cohorts they came from keep theirs.
      do i = m0 + 1_ik, poly%cohort%n
         call assign_cohort_id(poly, i)
      end do

      call sort_patches(poly)                    ! each gap into its site's slice; both maps rebuilt
      call sort_cohorts(poly)
   end subroutine apply_patch_disturbance

end module ed_slow_update
