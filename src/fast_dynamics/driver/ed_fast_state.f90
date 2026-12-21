! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_fast_state -- moves the state between the polygon and a fast step's records.
! gather_patch fills a patch's static state (its cohorts' structure and traits, what that
! structure fixes -- roots, water paths, dry heat capacities (derive_cohort_terms) -- the
! canopy geometry and canopy-air top, the slow loop's daily inputs, the site's leaf table)
! and its dynamic state (the patch's stores and its cohorts' tissue state); scatter_patch
! writes the dynamic state back. accumulate_fast_to_slow keeps the
! window's sums the slow step reads: GPP, maintenance respiration, light hours, the
! predawn leaf potential and the decomposition scalars. The calendar day's sums (light hours,
! temperature, predawn potential) close at each midnight: plan_day_closes says after which
! sub-steps, close_cohort_day folds a patch's cohorts. seed_start_canopy_air puts a
! start's canopy air at the first forcing sample. static_state_fixture builds a test's
! static state through the birth path.
!---~---
module ed_fast_state
   use ed_kinds,                 only : wp, ik
   use ed_constants,             only : cm2_to_m2, c2b, t_3ple, umol_2_kgc, day_sec, par_w_2_umol, pi,      &
                                        tiny_num, tissue_c_leaf, tissue_c_wood_dry
   use ed_numerics,              only : ascending_order
   use ed_config,                only : ed_config_t
   use ed_pft_params,            only : pft_table_t, hydraulics_table_t
   use ed_allometry_lib,         only : GROWTH_TREE, GROWTH_MOSS, crown_exposed_fraction
   use ed_soil_params,           only : soil_profile_t
   use ed_plant_hydraulics,      only : cohort_root_profile, crown_gravity_head
   use ed_plant_hydr_lib,        only : plant_max_conductance, rhizosphere_conductance
   use ed_therm_lib,             only : tissue_dry_heat_capacity
   use ed_cohort_state_vars,     only : cohort_block, alloc_cohort_block, init_cohort, cohort_tissue_temps,       &
                                        set_cohort_tissue_temps, hold_cohort_tissue_temps
   use ed_met_types,             only : met_forcing_t
   use ed_patch_state_vars,      only : pack_matrix_depth, pack_total_depth, ground_surface_state_t, ground_store_t,   &
                                        surface_layer_t, set_cas_air
   use ed_ground_surface_params, only : ground_surface_layer_params_t, N_WATER_MAX, N_POROUS, N_SURFACE, WATER_LAYER, &
                                        LITTER_LAYER
   use ed_ground_surface_lib,    only : porous_layer_cover
   use ed_biophysics_params,     only : aero_params_t
   use ed_ground_optics,         only : ground_exposed_shares
   use ed_water_layer,           only : pack_of, water_layer_cover_of
   use ed_polygon_state_vars,    only : polygon_t
   use ed_state_defaults,        only : DMAX_PSI_LEAF_ACCUM_RESET
   use ed_canopy_aerodynamics,   only : canopy_flow_geometry
   use ed_fast_integ_types,          only : fast_static_state_t, fast_dynamic_state_t, fast_forcing_t, fast_output_t,  &
                                        ensure_static_capacity
   implicit none
   private

   public :: gather_patch, gather_patch_canopy, scatter_patch, accumulate_fast_to_slow, seed_start_canopy_air
   public :: plan_day_closes, close_cohort_day
   public :: derive_cohort_terms, set_canopy_flow
   public :: static_state_fixture   ! used only by the tests

   !--- [K] round-off allowed between a cohort's stored tissue temperatures and those its energy gives.
   real(wp), parameter :: TISSUE_TEMP_TOL    = 1.0e-6_wp

contains

   !---~---
   !   A start's first window (docs/science/canopy_air_space_biophysics.md, the start): each
   ! patch's canopy air takes its site's first forcing sample -- the air's temperature,
   ! humidity and CO2 -- and each cohort's tissues are held at that temperature, their water
   ! as it is. A restart keeps the canopy air its state file holds.
   !---~---
   subroutine seed_start_canopy_air(poly, met_first)
      type(polygon_t),     intent(inout) :: poly
      type(met_forcing_t), intent(in)    :: met_first(:)   ! (site) each site's first sub-step sample
      integer(ik) :: ip, i
      do ip = 1_ik, poly%patch%n
         associate (cas => poly%patch%cas(ip), m => met_first(poly%patch%owner_site(ip)))
            call set_cas_air(cas, m%air_temp, m%air_shv, m%co2)
            do i = poly%patch%cohort_offset(ip), poly%patch%cohort_offset(ip) + poly%patch%cohort_count(ip) - 1_ik
               poly%cohort%leaf_temp(i) = m%air_temp
               poly%cohort%wood_temp(i) = m%air_temp
               call hold_cohort_tissue_temps(poly%cohort, i)
            end do
         end associate
      end do
   end subroutine seed_start_canopy_air

   !---~---
   !   Gather patch ip for the window. The static state: the cohorts and what they fix on the
   ! site's soil layers, the canopy geometry, the canopy-air top with its roughness and
   ! displacement, the slow loop's daily inputs and the site's leaf table. The dynamic
   ! state: the patch's stores and each cohort's tissue energy, water and surface water. Every
   ! field is assigned, so neither needs seeding.
   !---~---
   subroutine gather_patch(poly, cfg, ip, static, dynamic)
      type(polygon_t),            intent(in)    :: poly
      type(ed_config_t),          intent(in)    :: cfg
      integer(ik),                intent(in)    :: ip
      type(fast_static_state_t),  intent(inout) :: static    ! sized to the largest patch (ensure_static_capacity)
      type(fast_dynamic_state_t), intent(inout) :: dynamic   ! sized to the largest patch (ensure_dynamic_capacity)
      real(wp)    :: t_leaf_e, t_wood_e
      integer(ik) :: i0, ncoh, i, j

      ncoh = poly%patch%cohort_count(ip)
      i0   = poly%patch%cohort_offset(ip)
      call gather_patch_canopy(poly, cfg, ip, static)
      call derive_cohort_terms(static, cfg%pft%hydraulics, poly%site%surface(poly%patch%owner_site(ip))%soil_profile)
      !---~---
      !   The canopy-air top, fixed for the day. Each forcing sample is moved to that top along the
      ! patch's log profile (docs/science/forcing.md §8).
      !---~---
      static%z_top = poly%patch%cas(ip)%can_depth
      !---~---
      !   The slow loop's daily inputs, held for the day and never written back: the soil-carbon
      ! pools (soil_carbon_step is their only writer; 0 with soil carbon off), the turnover
      ! shed water and the slow-step CO2 rate.
      !---~---
      static%soil_carbon     = poly%patch%soil_carbon(ip)
      static%shed_water_rate = poly%patch%owed(ip)%water_rate
      static%shed_water_enth = poly%patch%owed(ip)%enthalpy_rate
      static%slow_co2_rate   = poly%patch%owed(ip)%co2_rate
      !--- The site's leaf table, acclimated to its growth temperature by the slow step.
      static%leaf_photo = poly%site%leaf_photo(poly%patch%owner_site(ip))

      !--- The patch's stores.
      dynamic%cas           = poly%patch%cas(ip)
      !---~---
      !   The soil's and the surface layers' temperatures and liquid fractions are stored
      ! consistent with their energies: every writer reads them off what it wrote (the fast
      ! step's commit, a patch blend's settle_patch_stores, a start or a restart).
      !---~---
      dynamic%soil           = poly%patch%soil(ip)
      dynamic%ground_surface = poly%patch%ground_surface(ip)
      dynamic%adapt_dt_last = poly%patch%adapt_dt_last(ip)   ! per-patch, not loop-carried
      do j = 1_ik, ncoh
         i = i0 + j - 1_ik
         !---~---
         !   Tissue energy is the state the fast loop advances (per m2 of ground here). A slow
         ! operator that changed a tissue's mass without hold_cohort_tissue_temps leaves the
         ! stored temperatures off the ones the energy gives, and stops the run here.
         !---~---
         call cohort_tissue_temps(poly%cohort, i, t_leaf_e, t_wood_e)
         if (abs(t_leaf_e - poly%cohort%leaf_temp(i)) > TISSUE_TEMP_TOL .or.                          &
             abs(t_wood_e - poly%cohort%wood_temp(i)) > TISSUE_TEMP_TOL) then
            write(*, '(a,i0,4(a,es12.5))') ' fast_dynamics: cohort ', i, ' leaf ', poly%cohort%leaf_temp(i),    &
                  ' K stored vs ', t_leaf_e, ' K from its energy; wood ', poly%cohort%wood_temp(i), ' vs ', t_wood_e
            error stop 'fast_dynamics: a cohort''s tissue temperatures are not the ones its energy gives'
         end if
         !---~---
         !   A tissue at or below absolute zero, or not a number, has gone wrong: its emission's
         ! slope is negative there, so its balance would grow rather than relax. The run stops
         ! here, at the first step that reads it, naming the cohort.
         !---~---
         if (.not. (poly%cohort%leaf_temp(i) > 0.0_wp .and. poly%cohort%wood_temp(i) > 0.0_wp)) then
            write(*, '(a,i0,a,i0,a,i0,2(a,es12.5),a)') ' fast_dynamics: cohort ', i, ' (PFT ', poly%cohort%pft(i), &
                  ', patch ', ip, '): leaf ', poly%cohort%leaf_temp(i), ' K, wood ', poly%cohort%wood_temp(i), ' K'
            error stop 'fast_dynamics: a cohort''s tissue is at or below absolute zero'
         end if
         dynamic%leaf_energy(j) = poly%cohort%leaf_energy(i) * poly%cohort%nplant(i)
         dynamic%wood_energy(j) = poly%cohort%wood_energy(i) * poly%cohort%nplant(i)
         dynamic%leaf_temp(j)   = poly%cohort%leaf_temp(i)
         dynamic%wood_temp(j)   = poly%cohort%wood_temp(i)
         dynamic%leaf_surf_fliq(j) = poly%cohort%leaf_surf_fliq(i)
         dynamic%wood_surf_fliq(j) = poly%cohort%wood_surf_fliq(i)
         !---~---
         !   Tissue water is adopted as it is: fitting it to the capacity the biomass allows is
         ! the slow step's (docs/science/soil_plant_water.md §2).
         !---~---
         dynamic%leaf_water_mass(j) = poly%cohort%leaf_water_mass(i)
         dynamic%wood_water_mass(j) = poly%cohort%wood_water_mass(i)
         !--- The canopy's surface water, per plant on the cohort and per m2 of ground here (0 is dry).
         dynamic%leaf_surf_water(j) = poly%cohort%leaf_surf_water(i) * poly%cohort%nplant(i)
         dynamic%wood_surf_water(j) = poly%cohort%wood_surf_water(i) * poly%cohort%nplant(i)
      end do
   end subroutine gather_patch

   !---~---
   !   Gather patch ip's cohorts and the canopy they make for the window: what the forcing's
   ! reference heights need of a patch (its displacement), and the first part of gather_patch.
   !---~---
   subroutine gather_patch_canopy(poly, cfg, ip, static)
      type(polygon_t),            intent(in)    :: poly
      type(ed_config_t),          intent(in)    :: cfg
      integer(ik),                intent(in)    :: ip
      type(fast_static_state_t),  intent(inout) :: static    ! sized to the largest patch (ensure_static_capacity)
      real(wp)    :: pack_depth   ! [m] the pack's matrix depth
      integer(ik) :: j
      call gather_cohorts(static, poly%cohort, poly%patch%cohort_offset(ip), poly%patch%cohort_count(ip))
      !---~---
      !   The pack at the window's start buries each cohort's crown below its depth: the leaves and
      ! wood under it leave the canopy (docs/science/canopy_aerodynamics.md, "Snow on the canopy"):
      ! its matrix's depth over its layers.
      !---~---
      pack_depth = pack_matrix_depth(poly%patch%ground_surface(ip))
      do j = 1_ik, static%n
         associate (allom => poly%cohort%pft_table%allom(static%pft(j)))
            static%exposed(j) = crown_exposed_fraction(static%height(j), pack_depth, allom%crown_base_fraction,       &
                                                       allom%snow_bending)
         end associate
         static%lai(j) = static%lai(j) * static%exposed(j)
         static%wai(j) = static%wai(j) * static%exposed(j)
      end do
      !---~---
      !   Canopy geometry. The canopy's flow, fixed for the window, comes from its drag over the pack's
      ! top (set_canopy_flow, docs/science/canopy_aerodynamics.md §1): the pack at the window's start
      ! is the surface the plants stand on, over the ground's roughness the pack, the litter and the
      ! soil share.
      !---~---
      call set_canopy_flow(static, poly%cohort%pft_table, cfg%aero, pack_depth,                                   &
                           window_ground_roughness(poly%patch%ground_surface(ip), cfg%aero, cfg%ground_surface))
   end subroutine gather_patch_canopy

   !--- Write patch ip's evolved state back: its stores and each cohort's tissue state.
   subroutine scatter_patch(dynamic, poly, ip)
      type(fast_dynamic_state_t), intent(in)    :: dynamic
      type(polygon_t),            intent(inout) :: poly
      integer(ik),                intent(in)    :: ip
      integer(ik) :: i0, i, j
      i0 = poly%patch%cohort_offset(ip)
      poly%patch%cas(ip)           = dynamic%cas
      poly%patch%soil(ip)          = dynamic%soil
      poly%patch%ground_surface(ip) = dynamic%ground_surface
      poly%patch%adapt_dt_last(ip) = dynamic%adapt_dt_last
      do j = 1_ik, poly%patch%cohort_count(ip)
         i = i0 + j - 1_ik
         poly%cohort%leaf_energy(i)     = dynamic%leaf_energy(j) / poly%cohort%nplant(i)
         poly%cohort%wood_energy(i)     = dynamic%wood_energy(j) / poly%cohort%nplant(i)
         poly%cohort%leaf_water_mass(i) = dynamic%leaf_water_mass(j)
         poly%cohort%wood_water_mass(i) = dynamic%wood_water_mass(j)
         poly%cohort%leaf_surf_water(i) = dynamic%leaf_surf_water(j) / poly%cohort%nplant(i)
         poly%cohort%wood_surf_water(i) = dynamic%wood_surf_water(j) / poly%cohort%nplant(i)
         call set_cohort_tissue_temps(poly%cohort, i)
      end do
   end subroutine scatter_patch

   !---~---
   !   Add one fast step of patch ip to the sums the slow step reads. The cohorts' slots are
   ! disjoint across patches, so the threads need no reduction.
   !---~---
   subroutine accumulate_fast_to_slow(poly, cfg, ip, forcing, out, can_temp, exposed, t_buried)
      type(polygon_t),      intent(inout) :: poly
      type(ed_config_t),    intent(in)    :: cfg
      integer(ik),          intent(in)    :: ip
      type(fast_forcing_t), intent(in)    :: forcing
      type(fast_output_t),  intent(in)    :: out
      real(wp),             intent(in)    :: can_temp   ! [K] the patch's canopy air at the step's end
      real(wp),             intent(in)    :: exposed(:) ! [-] each cohort's crown above the snow pack
      real(wp),             intent(in)    :: t_buried   ! [K] what a buried crown sits at: the ground's surface
      real(wp)    :: dt_fast_days
      integer(ik) :: i0, i, j
      !---~---
      !   The day's integrals of the per-pool environment scalar and the matrix Rh, which the
      ! daily soil_carbon_step consumes (docs/science/soil_carbon.md §6).
      !---~---
      if (cfg%soil_carbon%soil_carbon_on) then
         dt_fast_days = cfg%dt_fast / day_sec
         associate (dx => poly%patch%decomp_xi(ip))
            dx%xi_days = dx%xi_days + out%report%exports%xi_step * dt_fast_days
            dx%rh_fast = dx%rh_fast + out%report%exports%rh_matrix_step * dt_fast_days
         end associate
      end if
      i0 = poly%patch%cohort_offset(ip)
      do j = 1_ik, poly%patch%cohort_count(ip)
         i = i0 + j - 1_ik
         !---~---
         !   Gross GPP and the maintenance losses [umol/plant/s -> kgC/plant], kept apart: the
         ! slow step's compute_carbon_allocation nets them.
         !---~---
         poly%cohort%gpp_accum(i)       = poly%cohort%gpp_accum(i)       + out%gpp_coh(j)       * cfg%dt_fast * umol_2_kgc
         poly%cohort%leaf_resp_accum(i) = poly%cohort%leaf_resp_accum(i) + out%leaf_resp_coh(j) * cfg%dt_fast * umol_2_kgc
         poly%cohort%stem_resp_accum(i) = poly%cohort%stem_resp_accum(i) + out%stem_resp_coh(j) * cfg%dt_fast * umol_2_kgc
         poly%cohort%root_resp_accum(i) = poly%cohort%root_resp_accum(i) + out%root_resp_coh(j) * cfg%dt_fast * umol_2_kgc
         !---~---
         !   Hours of light at the cohort's top, the phenology light cue: a step counts when the
         ! PAR there exceeds the PFT's par_min, and a crown the snow pack buries sees none.
         !---~---
         if (exposed(j) > 0.0_wp .and.                                                                    &
             forcing%par_top(j) * par_w_2_umol > cfg%pft%pheno(poly%cohort%pft(i))%par_min)               &
            poly%cohort%light_hours_accum(i) = poly%cohort%light_hours_accum(i) + cfg%dt_fast / 3600.0_wp
         !---~---
         !   The phenology's temperature: the canopy air the cohort's buds and leaves sit in, its
         ! patch's, time-integrated over the step (docs/science/plant_phenology.md §2); a crown the
         ! pack buries sits, for its buried share, at the ground's surface under it.
         !---~---
         poly%cohort%pheno_temp_accum(i) = poly%cohort%pheno_temp_accum(i)                                  &
                                           + (exposed(j) * can_temp + (1.0_wp - exposed(j)) * t_buried)     &
                                           * cfg%dt_fast / 3600.0_wp
         !---~---
         !   Running daily maximum of psi_leaf, the predawn value that drives tomorrow's stomatal
         ! control (docs/science/leaf_gas_exchange.md §4.2).
         !---~---
         poly%cohort%dmax_psi_leaf_accum(i) = max(poly%cohort%dmax_psi_leaf_accum(i), out%psi_leaf_coh(j))
      end do
   end subroutine accumulate_fast_to_slow

   !---~---
   !   The calendar-day clock of one fast window: after which sub-steps a day completes, and how
   ! many seconds of it the loop covered. The window starts `start_sec` seconds into its
   ! calendar (UTC) day, with `open_sec` seconds of that day already covered, and runs `nsub`
   ! sub-steps of `dt` seconds. closed_sec(isub) is the seconds covered by the day the sub-step
   ! completes (its end reaches midnight), 0 when it completes none; `open_sec` returns as the
   ! seconds covered of the day left open. The clock depends on the window's place in the day,
   ! not on dt_slow: a 12 h window completes a day every second window, a 2-day window two.
   !---~---
   pure subroutine plan_day_closes(start_sec, open_sec, nsub, dt, closed_sec)
      real(wp),    intent(in)    :: start_sec     ! [s] into the window's first day
      real(wp),    intent(inout) :: open_sec      ! [s] covered of the open day: in, then out
      integer(ik), intent(in)    :: nsub
      real(wp),    intent(in)    :: dt            ! [s] a sub-step
      real(wp),    intent(out)   :: closed_sec(:) ! (sub-step) [s]
      real(wp)    :: tod
      integer(ik) :: isub
      tod = start_sec
      do isub = 1_ik, nsub
         tod      = tod + dt
         open_sec = open_sec + dt
         closed_sec(isub) = 0.0_wp
         if (tod >= day_sec) then
            closed_sec(isub) = open_sec
            open_sec = 0.0_wp
            tod      = tod - day_sec
         end if
      end do
   end subroutine plan_day_closes

   !---~---
   !   Close the calendar day for one patch's cohorts. `covered` is the seconds the day was
   ! observed. Each cohort counts the days it saw complete this step (`days_seen`): its first
   ! sets the completed-day values and later ones keep their running mean, so a step of several
   ! days reads the mean temperature and light of the days the cohort saw (a cohort born
   ! mid-step, the days after its birth) and the latest predawn potential. The day's sums then
   ! start again.
   !---~---
   subroutine close_cohort_day(poly, ip, covered)
      type(polygon_t), intent(inout) :: poly
      integer(ik),     intent(in)    :: ip
      real(wp),        intent(in)    :: covered   ! [s]
      integer(ik) :: i, i0, k
      real(wp)    :: t_mean
      i0 = poly%patch%cohort_offset(ip)
      do i = i0, i0 + poly%patch%cohort_count(ip) - 1_ik
         t_mean = poly%cohort%pheno_temp_accum(i) / (covered / 3600.0_wp)
         poly%cohort%days_seen(i) = poly%cohort%days_seen(i) + 1_ik
         k = poly%cohort%days_seen(i)
         if (k <= 1_ik) then
            poly%cohort%pheno_temp_day(i)  = t_mean
            poly%cohort%light_hours_day(i) = poly%cohort%light_hours_accum(i)
         else
            poly%cohort%pheno_temp_day(i)  = poly%cohort%pheno_temp_day(i)                                 &
                                             + (t_mean - poly%cohort%pheno_temp_day(i)) / real(k, wp)
            poly%cohort%light_hours_day(i) = poly%cohort%light_hours_day(i)                                &
                  + (poly%cohort%light_hours_accum(i) - poly%cohort%light_hours_day(i)) / real(k, wp)
         end if
         if (poly%cohort%dmax_psi_leaf_accum(i) > 0.5_wp * DMAX_PSI_LEAF_ACCUM_RESET)                      &
            poly%cohort%predawn_psi_leaf(i) = poly%cohort%dmax_psi_leaf_accum(i)
         poly%cohort%light_hours_accum(i)   = 0.0_wp
         poly%cohort%pheno_temp_accum(i)    = 0.0_wp
         poly%cohort%dmax_psi_leaf_accum(i) = DMAX_PSI_LEAF_ACCUM_RESET
      end do
   end subroutine close_cohort_day

   !---~---
   !   Copy one patch's contiguous cohort section [i0, i0+ncoh-1] into the static state. Each
   ! line is a copy or a per-ground index; the geometry is cached on the cohort block
   ! (set_cohort_size_from_carbon), and the indices are formed here, so none carries a stale
   ! plant density; then the cohorts' order from the ground up. A new per-cohort input to
   ! the fast step is one field on the cohort block, one on fast_static_state_t and one line
   ! here.
   !---~---
   subroutine gather_cohorts(static, cohort, i0, ncoh)
      type(fast_static_state_t), intent(inout) :: static
      type(cohort_block),        intent(in)    :: cohort
      integer(ik),               intent(in)    :: i0      ! first cohort of the patch (CSR offset)
      integer(ik),               intent(in)    :: ncoh    ! cohorts in the patch
      integer(ik) :: i, j, pf
      call ensure_static_capacity(static, ncoh)
      associate (pft => cohort%pft_table)
      do j = 1_ik, ncoh
         i = i0 + j - 1_ik
         pf = cohort%pft(i)
         !--- Demographic inputs.
         static%pft(j)           = cohort%pft(i)
         static%nplant(j)        = cohort%nplant(i)
         static%diameter(j)           = cohort%diameter(i)
         static%height(j)        = cohort%height(i)
         static%leaf_area(j)     = cohort%leaf_area(i)
         !--- Per-ground indices: nplant * per-plant area, formed here, never stored.
         static%lai(j)           = cohort%nplant(i) * cohort%leaf_area(i)
         static%wai(j)           = cohort%nplant(i) * cohort%wood_area(i)
         static%wai_whole(j)     = static%wai(j)
         !--- Carbon pools the fast loop reads (capacitance + thermal stores).
         static%bleaf(j)         = cohort%leaf_carbon(i)
         static%broot(j)         = cohort%fineroot_carbon(i)
         static%bsap(j)          = cohort%sapwood_carbon(i)   ! sapwood ring -> hydraulics
         static%bwood(j)         = cohort%wood_carbon(i)      ! all wood     -> thermal store
         static%sap_area(j)      = cohort%sapwood_area(i) * cm2_to_m2   ! [cm2] -> [m2] (hydraulics)
         !--- Plastic leaf capacities + yesterday's daily-max leaf potential.
         static%vcmax25(j)       = cohort%vcmax25(i)
         static%rd25(j)          = cohort%rd25(i)
         static%dmax_psi_leaf(j) = cohort%dmax_psi_leaf(i)
         !---~---
         !   Canopy-element geometry, emissivities and respiration traits (the PFT's, from the
         ! block's table).
         !---~---
         static%leaf_width(j)          = pft%leaf_width(pf)
         static%branch_diam(j)         = pft%branch_diameter(pf)
         static%aboveground_frac(j)    = pft%allom(pf)%aboveground_frac
         static%is_woody(j)            = pft%allom(pf)%growth_form == GROWTH_TREE
         static%is_moss(j)             = pft%allom(pf)%growth_form == GROWTH_MOSS
         static%stem_resp_factor25(j)  = pft%stem_resp_factor25(pf)
         static%stem_resp_sapwood25(j) = pft%stem_resp_sapwood25(pf)
         !---~---
         !   Sapwood volume [m3/plant]: its carbon as dry mass over the PFT's wood density
         ! [g/cm3 = 1000 kg/m3]; biomass grows as density^0.976, so it barely depends on it.
         !---~---
         static%sap_volume(j)          = cohort%sapwood_carbon(i) * c2b / (1.0e3_wp * pft%wood_density(pf))
         static%root_resp_factor25(j)  = pft%root_resp_factor25(pf)
         static%leaf_stomata_sides(j)        = pft%leaf_stomata_sides(pf)
      end do
      end associate
      call ascending_order(static%height, ncoh, static%order)
   end subroutine gather_cohorts

   !---~---
   !   What the cohorts' structure fixes for the slow step on the site's soil layers: each
   ! cohort's fine roots by layer, within its own rooting depth, and the patch's profile,
   ! the cohorts' weighted by their fine-root carbon (a patch with no roots puts its weight
   ! in the top layer: it has no root respiration to weight); the water network's paths
   ! the intact wood-to-leaf path from the sapwood and the leaves in series, a grass's from its
   ! leaves alone (docs/science/plant_hydraulics.md eq. (10)), the head to the crown, each layer's rhizosphere from
   ! the roots' length there, half the distance between the roots of every cohort in it
   ! (docs/science/plant_hydraulics.md eq. (14)), none for a moss, which has no roots, and the
   ! carbon of the wood store (sapwood and fine roots, none for a moss); and the dry heat
   ! capacity of the leaves and of all the wood
   ! (docs/science/vegetation_energy_dynamics.md eq. (8)).
   !---~---
   subroutine derive_cohort_terms(static, hyd, profile)
      type(fast_static_state_t), intent(inout) :: static
      type(hydraulics_table_t),  intent(in)    :: hyd
      type(soil_profile_t),      intent(in)    :: profile
      real(wp)    :: z_top(profile%n_active), z_bot(profile%n_active), root_carbon, half_spacing
      real(wp)    :: root_len(profile%n_active, static%n)   ! [m/plant] each cohort's fine roots by layer
      integer(ik) :: i, k, n, nsl
      n   = static%n
      nsl = profile%n_active
      z_top(1:nsl) = -profile%soil_layer_z(1:nsl)
      z_bot(1:nsl) = -profile%soil_layer_z(2:nsl+1)
      static%root_frac_patch = 0.0_wp
      do i = 1_ik, n
         associate (hp => hyd%pft(static%pft(i)))
            call cohort_root_profile(static%height(i), hp, z_top(1:nsl), z_bot(1:nsl), static%root_frac(1:nsl, i))
            static%root_frac_patch(1:nsl) = static%root_frac_patch(1:nsl)                                    &
                                            + static%nplant(i)*static%broot(i)*static%root_frac(1:nsl, i)
            root_len(1:nsl, i)   = static%broot(i) * static%root_frac(1:nsl, i) * hp%specific_root_length
            static%k_plant(i)    = static%nplant(i) * plant_max_conductance(static%is_woody(i), hp%wood_kmax,   &
                                                                            static%sap_area(i), static%height(i), &
                                                                            hp%leaf_kmax, static%leaf_area(i))
            static%crown_head(i) = crown_gravity_head(static%height(i))
         end associate
         static%bwood_water(i)   = static%bsap(i) + static%broot(i)
         static%leaf_dry_hcap(i) = tissue_dry_heat_capacity(static%nplant(i), static%bleaf(i), tissue_c_leaf)
         static%wood_dry_hcap(i) = tissue_dry_heat_capacity(static%nplant(i), static%bwood(i), tissue_c_wood_dry)
      end do
      root_carbon = sum(static%root_frac_patch(1:nsl))
      if (root_carbon > tiny_num) then
         static%root_frac_patch(1:nsl) = static%root_frac_patch(1:nsl) / root_carbon
      else
         static%root_frac_patch(1:nsl) = 0.0_wp
         static%root_frac_patch(1) = 1.0_wp
      end if
      do k = 1_ik, nsl
         half_spacing = 1.0_wp / sqrt(pi * max(sum(static%nplant(1:n) * root_len(k, 1:n)) / profile%dz(k),    &
                                               tiny_num))
         do i = 1_ik, n
            static%g_rhizo(k, i) = rhizosphere_conductance(static%nplant(i), root_len(k, i), half_spacing,      &
                                                           hyd%pft(static%pft(i))%fine_root_radius)
         end do
      end do
      do i = 1_ik, n
         static%n_rooted(i) = findloc(static%g_rhizo(1:nsl, i) > 0.0_wp, .true., dim=1, back=.true., kind=ik)
      end do
   end subroutine derive_cohort_terms

   !---~---
   !   A fixture's static state: n cohorts born through init_cohort as a real recruit is,
   ! gathered by gather_cohorts with what they fix on the soil profile, and the PFT table's
   ! leaf table. The caller gives only each cohort's PFT, diameter and density and the soil;
   ! the canopy geometry and the daily inputs keep their defaults. A test that edits a
   ! cohort's structure afterwards calls derive_cohort_terms again.
   !---~---
   subroutine static_state_fixture(static, pft, ipft, diameter, nplant, profile)
      type(fast_static_state_t), intent(inout) :: static
      type(pft_table_t),         intent(in)    :: pft
      integer(ik),               intent(in)    :: ipft(:)    ! (n) PFT index per cohort
      real(wp),                  intent(in)    :: diameter(:)     ! (n) [cm]       diameter
      real(wp),                  intent(in)    :: nplant(:)  ! (n) [plant/m2] density
      type(soil_profile_t),      intent(in)    :: profile
      type(cohort_block) :: block
      type(aero_params_t) :: aero_default
      integer(ik)        :: j, n
      n = int(size(ipft), ik)
      call alloc_cohort_block(block, n, 1_ik)   ! growth ring buffer irrelevant to a fixture
      block%pft_table = pft                     ! as alloc_polygon sets it
      block%n = n
      do j = 1_ik, n
         !---~---
         !   The static state carries no tissue water or temperature, so the birth state reaches
         ! nothing: saturated (0 MPa) at the triple point.
         !---~---
         call init_cohort(block, j, pft, ipft(j), 1_ik, nplant(j), diameter(j), t_3ple, 0.0_wp)
      end do
      call gather_cohorts(static, block, 1_ik, n)
      call derive_cohort_terms(static, pft%hydraulics, profile)
      static%leaf_photo = pft%leaf_photo
      call set_canopy_flow(static, pft, aero_default, 0.0_wp, aero_default%soil_rough)
   end subroutine static_state_fixture

   !---~---
   !   The canopy's flow for the window (docs/science/canopy_aerodynamics.md §1): each cohort's drag
   ! area, its drag coefficient times its exposed leaf and wood area, spread over its crown from its
   ! base to its top, the top bent down by the pack while one lies on it (crown_exposed_fraction's
   ! bend); the stress ratio, displacement, roughness and each cohort's wind from them
   ! (canopy_flow_geometry), over the pack's top and a ground of roughness ground_rough. The cohorts
   ! must be gathered, with their exposed leaf and wood area.
   !---~---
   subroutine set_canopy_flow(static, pft, aero_cfg, pack_depth, ground_rough)
      type(fast_static_state_t), intent(inout) :: static
      type(pft_table_t),         intent(in)    :: pft
      type(aero_params_t),       intent(in)    :: aero_cfg
      real(wp),                  intent(in)    :: pack_depth     ! [m] the pack's depth: the bed the canopy stands on
      real(wp),                  intent(in)    :: ground_rough   ! [m] the ground's roughness length
      real(wp)    :: base(static%n), top(static%n), drag(static%n), bend
      integer(ik) :: j, pf
      do j = 1_ik, static%n
         pf   = static%pft(j)
         bend = 0.0_wp
         if (pack_depth > 0.0_wp) bend = pft%allom(pf)%snow_bending
         top(j)  = static%height(j) * (1.0_wp - bend)
         base(j) = pft%allom(pf)%crown_base_fraction * top(j)
         drag(j) = pft%drag_coefficient(pf) * (static%lai(j) + static%wai(j))
      end do
      call canopy_flow_geometry(aero_cfg, static%n, base, top, drag, pack_depth, ground_rough, static%geom,        &
                                static%wind_ratio(1:static%n))
      static%rough    = static%geom%rough
      static%displace = static%geom%displace
   end subroutine set_canopy_flow

   !---~---
   !   The roughness length of the ground the canopy stands on [m]: the pack's, the litter's and the
   ! soil's by their exposed shares of the ground at the window's start, in their logarithms (a
   ! surface of patches of several roughnesses has a roughness length that is their geometric
   ! mean, as a log profile averages them; Mason 1988).
   !---~---
   function window_ground_roughness(gs, aero_cfg, ground_cfg) result(z0g)
      type(ground_surface_state_t),       intent(in) :: gs
      type(aero_params_t),                intent(in) :: aero_cfg
      type(ground_surface_layer_params_t), intent(in) :: ground_cfg
      real(wp) :: z0g, cover, share(N_SURFACE), share_soil, porous_cover(N_POROUS)
      type(surface_layer_t) :: pack(N_WATER_MAX)
      integer(ik)           :: n
      call pack_of(gs, pack, n)
      cover = water_layer_cover_of(pack, n, ground_store_t(), pack_total_depth(gs) >= ground_cfg%min_depth,       &
                                   ground_cfg%water, aero_cfg%soil_rough)
      porous_cover = porous_layer_cover(gs%dry_mass(1:N_POROUS), ground_cfg%porous%area_per_mass,                  &
                                        ground_cfg%porous%clumping)
      call ground_exposed_shares(cover, gs%dry_mass(1:N_POROUS) > 0.0_wp, porous_cover, share, share_soil)
      z0g = exp(share(WATER_LAYER) * log(aero_cfg%snow_rough) + share(LITTER_LAYER) * log(aero_cfg%litter_roughness) &
                + share_soil * log(aero_cfg%soil_rough))
   end function window_ground_roughness

end module ed_fast_state
