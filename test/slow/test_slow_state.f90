! SPDX-License-Identifier: Apache-2.0
!---~---
!   Leaf phenology's wiring (ed_slow_state's advance_leaf_phenology): a two-cohort site
! through one synthetic Ithaca year; a step with no air temperature is skipped; each cue
! driver against a hand-computed value; a drought-deciduous and a light-exchanging PFT end
! to end.
!---~---
module test_slow_state_phenology
   use ed_kinds,                only : wp, ik
   use ed_config,               only : ed_config_t
   use ed_pft_derive,           only : pft_leaf_psi_tlp
   use ed_polygon_state_vars,   only : polygon_t
   use ed_init_bare_ground,     only : init_bare_ground, add_cohort
   use ed_slow_state,           only : advance_leaf_phenology
   use ed_constants,            only : day_sec
   use ed_time,                 only : daylength
   use ed_pft_params,           only : CUE_TEMP, CUE_NONE, CUE_WATER, CUE_LIGHT
   use ed_test_support,         only : build_test_config, check_close, check_int, check_true
   implicit none
   private

   public :: run_phenology_wiring

   real(wp), parameter :: TWOPI = 6.283185307179586_wp
   type(ed_config_t)   :: cfg
   type(polygon_t)     :: poly
   integer(ik) :: doy
   real(wp)    :: fl_decid_200, sh_decid_200, fl_decid_340, sh_decid_340
   real(wp)    :: fl_none_200, sh_none_200, fl_none_340, sh_none_340, gdd_summer

contains

   subroutine run_phenology_wiring()
      !---~---
      !   Config: PFT 1 temperate deciduous (warmth x light, cold x short days), the rest
      ! with no cues. This test calls advance_leaf_phenology directly.
      !---~---
      cfg = build_test_config()
      cfg%forcing%latitude               = 42.44_wp           ! Ithaca NY (northern hemisphere)
      cfg%pft%pheno(1)%flush_cue_mask        = CUE_TEMP + CUE_LIGHT
      cfg%pft%pheno(1)%shed_cue_mask         = CUE_TEMP + CUE_LIGHT
      cfg%pft%pheno(1)%flush_degree_days     = 92.0_wp
      cfg%pft%pheno(1)%shed_base_temp        = 290.37_wp
      cfg%pft%pheno(1)%shed_degree_days      = 48.0_wp
      cfg%pft%pheno(1)%flush_light_hours     = 10.35_wp
      cfg%pft%pheno(1)%shed_light_hours      = 9.83_wp

      !--- A site with two cohorts: cohort 1 = PFT 1 (deciduous), cohort 2 = PFT 2 (no cues).
      call init_bare_ground(poly, cfg, 1_ik)
      call add_cohort(poly, cfg, 1_ik, 1_ik, 0.5_wp, 10.0_wp)
      call add_cohort(poly, cfg, 1_ik, 2_ik, 0.5_wp, 10.0_wp)
      call check_int('two cohorts created', int(poly%cohort%n, ik), 2_ik)
      call check_close('cohort 1 born flushing',      poly%cohort%leaf_flush_tendency(1), 1.0_wp, 1.0e-9_wp)
      call check_close('cohort 1 born not senescing', poly%cohort%leaf_shed_tendency(1),  0.0_wp, 1.0e-9_wp)

      !--- Drive one synthetic year (dt_slow = 1 day).
      do doy = 1_ik, 365_ik
         call set_daily_drivers(poly, daily_tair(doy), daylength(cfg%forcing%latitude, doy))
         call advance_leaf_phenology(poly, cfg, doy)
         if (doy == 200_ik) then
            fl_decid_200 = poly%cohort%leaf_flush_tendency(1)
            sh_decid_200 = poly%cohort%leaf_shed_tendency(1)
            fl_none_200  = poly%cohort%leaf_flush_tendency(2)
            sh_none_200  = poly%cohort%leaf_shed_tendency(2)
            gdd_summer   = poly%cohort%growing_degree_days(1)
         end if
         if (doy == 340_ik) then
            fl_decid_340 = poly%cohort%leaf_flush_tendency(1)
            sh_decid_340 = poly%cohort%leaf_shed_tendency(1)
            fl_none_340  = poly%cohort%leaf_flush_tendency(2)
            sh_none_340  = poly%cohort%leaf_shed_tendency(2)
         end if
      end do


      !--- 3. A no-temperature step is skipped (tendencies + memory unchanged).
      block
         real(wp) :: fl_before, sh_before, gdd_before
         fl_before  = poly%cohort%leaf_flush_tendency(1)
         sh_before  = poly%cohort%leaf_shed_tendency(1)
         gdd_before = poly%cohort%growing_degree_days(1)
         call set_daily_drivers(poly, 0.0_wp, 0.0_wp)
         poly%site%tair_day_n(1) = 0_ik                            ! no fast sub-steps ran
         call advance_leaf_phenology(poly, cfg, 1_ik)
         call check_true('no-temperature step leaves the flush tendency unchanged', &
                         abs(poly%cohort%leaf_flush_tendency(1) - fl_before) < tiny(1.0_wp))
         call check_true('no-temperature step leaves the shed tendency unchanged', &
                         abs(poly%cohort%leaf_shed_tendency(1) - sh_before) < tiny(1.0_wp))
         call check_true('no-temperature step leaves the warmth sum unchanged', &
                         abs(poly%cohort%growing_degree_days(1) - gdd_before) < tiny(1.0_wp))
      end block

      !--- 4. THE CUE DRIVERS, each against a hand-computed value.

      !---~---
      !   4a. Temperature: 10 days at 288.15 K add 10 x (288.15 - 278.15) to the warmth sum;
      ! before midsummer the cold sum stays 0, after it 10 days at 280.15 K add
      ! 10 x (290.37 - 280.15). Each cohort reads the canopy air around it (pheno_temp_accum):
      ! cohort 2, 5 K cooler, sums its own warmth.
      !---~---
      block
         integer(ik) :: mask2
         mask2 = poly%cohort%pft_table%pheno(2)%flush_cue_mask
         poly%cohort%pft_table%pheno(2)%flush_cue_mask = CUE_TEMP
         call reset_pheno_memory(poly)
         do doy = 100_ik, 109_ik
            call set_daily_drivers(poly, 288.15_wp, 12.0_wp)
            poly%cohort%pheno_temp_accum(2) = 283.15_wp * 24.0_wp * cfg%dt_slow / day_sec
            call advance_leaf_phenology(poly, cfg, doy)
         end do
         call check_close('warmth sum after 10 days 10 K above base', poly%cohort%growing_degree_days(1), &
                          100.0_wp, 1.0e-9_wp)
         call check_close('a cohort in cooler canopy air sums its own warmth', poly%cohort%growing_degree_days(2), &
                          10.0_wp * max(0.0_wp, 283.15_wp - poly%cohort%pft_table%pheno(2)%flush_base_temp), 1.0e-9_wp)
         poly%cohort%pft_table%pheno(2)%flush_cue_mask = mask2
         call check_close('no cold sum before midsummer', poly%cohort%cold_degree_days(1), 0.0_wp, 0.0_wp)
         call reset_pheno_memory(poly)
         do doy = 250_ik, 259_ik
            call set_daily_drivers(poly, 280.15_wp, 12.0_wp)
            call advance_leaf_phenology(poly, cfg, doy)
         end do
         call check_close('cold sum after 10 days below the shed base', poly%cohort%cold_degree_days(1), &
                          10.0_wp * (290.37_wp - 280.15_wp), 1.0e-9_wp)
      end block

      !---~---
      !   4b. Water: the dry sum adds (psi_tlp - psi_pd) per day, against the PFT's DERIVED
      ! turgor-loss point; one wet day adds wet credit without wiping it.
      !---~---
      block
         real(wp) :: tlp, dry7
         poly%cohort%pft_table%pheno(1)%flush_cue_mask = CUE_NONE
         poly%cohort%pft_table%pheno(1)%shed_cue_mask  = CUE_WATER
         tlp = pft_leaf_psi_tlp(cfg%pft, 1_ik)
         call reset_pheno_memory(poly)
         poly%cohort%dmax_psi_leaf(1) = tlp - 1.0_wp           ! 1 MPa below the TLP
         do doy = 1_ik, 7_ik
            call set_daily_drivers(poly, 290.0_wp, 12.0_wp)
            call advance_leaf_phenology(poly, cfg, 200_ik)
         end do
         dry7 = poly%cohort%dry_psi_sum(1)
         call check_close('dry sum after 7 days 1 MPa below the TLP', dry7, 7.0_wp, 1.0e-12_wp)
         poly%cohort%dmax_psi_leaf(1) = tlp + 0.5_wp           ! one wet day
         call set_daily_drivers(poly, 290.0_wp, 12.0_wp)
         call advance_leaf_phenology(poly, cfg, 200_ik)
         call check_close('one wet day adds wet credit', poly%cohort%wet_psi_sum(1), 0.5_wp, 1.0e-12_wp)
         call check_close('one wet day does not wipe the dry sum', poly%cohort%dry_psi_sum(1), dry7, 0.0_wp)
      end block

      !---~---
      !   4c. Light: x += w*(h - x) with w = dt/window. From x = 0 with a constant input h
      ! and w = 0.1, after n days x = h*(1 - 0.9^n) EXACTLY. Each cohort reads its OWN
      ! hours of light (light_hours_accum, counted at its top): a shaded cohort's mean
      ! stays lower. A cohort with no light memory starts from its first day's hours.
      !---~---
      block
         real(wp) :: expect
         poly%cohort%pft_table%pheno(1:2)%shed_cue_mask = CUE_LIGHT
         poly%cohort%pft_table%pheno(1:2)%light_window  = 10.0_wp
         call reset_pheno_memory(poly)
         call set_daily_drivers(poly, 290.0_wp, 9.0_wp)
         call advance_leaf_phenology(poly, cfg, 200_ik)
         call check_close('a cohort with no light memory starts from its first day', &
                          poly%cohort%light_hours_mean(1), 9.0_wp, 0.0_wp)
         poly%cohort%light_hours_mean(1:2) = 0.0_wp
         do doy = 1_ik, 5_ik
            call set_daily_drivers(poly, 290.0_wp, 12.0_wp)
            poly%cohort%light_hours_accum(2) = 3.0_wp * cfg%dt_slow / day_sec    ! cohort 2 in shade
            call advance_leaf_phenology(poly, cfg, 200_ik)
         end do
         expect = 12.0_wp * (1.0_wp - 0.9_wp**5)
         call check_close('light running mean after 5 days of 12 h',                                &
                          poly%cohort%light_hours_mean(1), expect, 1.0e-9_wp)
         call check_close('a shaded cohort reads its own hours of light (3 h)',                     &
                          poly%cohort%light_hours_mean(2), expect / 4.0_wp, 1.0e-9_wp)
         poly%cohort%pft_table%pheno(2)%shed_cue_mask = CUE_NONE
      end block

      !--- 5. ACCEPTANCE: the drought-deciduous and light-exchanging habits, end to end.

      !---~---
      !   Drought deciduous (flush and shed both on water): full when watered, senescing under
      ! sustained drought, flushing again on rewet.
      !---~---
      block
         real(wp) :: shed_wet, shed_dry, flush_dry, flush_rewet, tlp
         integer(ik) :: d
         poly%cohort%pft_table%pheno(1)%flush_cue_mask = CUE_WATER
         poly%cohort%pft_table%pheno(1)%shed_cue_mask  = CUE_WATER
         tlp = pft_leaf_psi_tlp(cfg%pft, 1_ik)
         call reset_pheno_memory(poly)
         poly%cohort%dmax_psi_leaf(1) = 0.5_wp * tlp               ! well watered
         do d = 1_ik, 60_ik
            call set_daily_drivers(poly, 295.0_wp, 12.0_wp)
            call advance_leaf_phenology(poly, cfg, 200_ik)
         end do
         shed_wet = poly%cohort%leaf_shed_tendency(1)
         poly%cohort%dmax_psi_leaf(1) = tlp - 2.0_wp               ! sustained drought, past the TLP
         do d = 1_ik, 30_ik
            call set_daily_drivers(poly, 295.0_wp, 12.0_wp)
            call advance_leaf_phenology(poly, cfg, 200_ik)
         end do
         shed_dry  = poly%cohort%leaf_shed_tendency(1)
         flush_dry = poly%cohort%leaf_flush_tendency(1)
         poly%cohort%dmax_psi_leaf(1) = 0.5_wp * tlp               ! rewet
         do d = 1_ik, 30_ik
            call set_daily_drivers(poly, 295.0_wp, 12.0_wp)
            call advance_leaf_phenology(poly, cfg, 200_ik)
         end do
         flush_rewet = poly%cohort%leaf_flush_tendency(1)
         call check_true('drought-deciduous: no senescence when watered',  shed_wet < 0.05_wp,   shed_wet)
         call check_true('drought-deciduous: senesces under drought',      shed_dry > 0.8_wp,    shed_dry)
         call check_true('drought-deciduous: flush suppressed in drought', flush_dry < 0.2_wp,   flush_dry)
         call check_true('drought-deciduous: flushes again on rewet',      flush_rewet > 0.8_wp, flush_rewet)
      end block

      !--- Light-driven leaf exchange: flushing throughout, senescence rising with light.
      block
         real(wp) :: shed_dim, shed_bright, flush_bright
         integer(ik) :: d
         poly%cohort%pft_table%pheno(1)%flush_cue_mask       = CUE_NONE
         poly%cohort%pft_table%pheno(1)%shed_cue_mask        = CUE_LIGHT
         poly%cohort%pft_table%pheno(1)%shed_light_hours     = 6.0_wp
         poly%cohort%pft_table%pheno(1)%shed_light_sharpness = 2.0_wp         ! > 0: many bright hours trigger
         call reset_pheno_memory(poly)
         do d = 1_ik, 60_ik
            call set_daily_drivers(poly, 295.0_wp, 2.0_wp)       ! few bright hours
            call advance_leaf_phenology(poly, cfg, 200_ik)
         end do
         shed_dim = poly%cohort%leaf_shed_tendency(1)
         call reset_pheno_memory(poly)
         do d = 1_ik, 60_ik
            call set_daily_drivers(poly, 295.0_wp, 10.0_wp)      ! many bright hours
            call advance_leaf_phenology(poly, cfg, 200_ik)
         end do
         shed_bright  = poly%cohort%leaf_shed_tendency(1)
         flush_bright = poly%cohort%leaf_flush_tendency(1)
         call check_true('leaf exchange: little senescence under dim light', shed_dim < 0.05_wp,     shed_dim)
         call check_true('leaf exchange: senescence rises with light',       shed_bright > 0.8_wp,   shed_bright)
         call check_true('leaf exchange: still flushing while exchanging',   flush_bright > 0.99_wp, flush_bright)
      end block
   end subroutine run_phenology_wiring

   !---~---
   !   Fill what the fast loop fills: the site air-temperature sum and, per cohort, the time
   ! integral [K h] of its canopy air and the time [h] its top's PAR exceeded par_min over the
   ! step -- here `tair` and `hours` a day at every cohort, so the drivers' per-day values
   ! recover them exactly.
   !---~---
   subroutine set_daily_drivers(poly, tair, hours)
      type(polygon_t), intent(inout) :: poly
      real(wp),     intent(in)    :: tair, hours
      poly%site%tair_day_sum(1) = tair
      poly%site%tair_day_n(1) = 1_ik
      poly%cohort%pheno_temp_accum(1:poly%cohort%n)  = tair * 24.0_wp * cfg%dt_slow / day_sec
      poly%cohort%light_hours_accum(1:poly%cohort%n) = hours * cfg%dt_slow / day_sec
   end subroutine set_daily_drivers
   !--- Clear every phenology memory so each cue block starts from a known state.
   subroutine reset_pheno_memory(poly)
      type(polygon_t), intent(inout) :: poly
      associate (n => poly%cohort%n)
         poly%cohort%leaf_flush_tendency(1:n) = 1.0_wp
         poly%cohort%leaf_shed_tendency(1:n)  = 0.0_wp
         poly%cohort%growing_degree_days(1:n) = 0.0_wp
         poly%cohort%cold_degree_days(1:n)    = 0.0_wp
         poly%cohort%dry_psi_sum(1:n)         = 0.0_wp
         poly%cohort%wet_psi_sum(1:n)         = 0.0_wp
         poly%cohort%light_hours_mean(1:n)    = -1.0_wp      ! no light memory
      end associate
   end subroutine reset_pheno_memory
   !--- Ithaca-like daily-mean air temperature [K]: ~270 in winter, ~297 in summer.
   pure real(wp) function daily_tair(doy) result(t)
      integer(ik), intent(in) :: doy
      t = 283.15_wp + 14.0_wp * sin(TWOPI * (real(doy, wp) - 110.0_wp) / 365.0_wp)
   end function daily_tair

end module test_slow_state_phenology

!---~---
!   Thermal acclimation's wiring (ed_slow_state's acclimate_site_leaf_tables, and its
! switch in advance_one_step; docs/science/leaf_gas_exchange.md §2): each site's growth
! temperature starts from its own first day and follows its own days as a running mean,
! and each site's leaf table is the PFT table acclimated at its own mean; a site whose
! fast loop did not run keeps both; with acclimation off every table stays the PFT's own.
!---~---
module test_slow_state_acclimation
   use ed_kinds,                only : wp, ik
   use ed_constants,            only : t_kelvin
   use ed_config,               only : ed_config_t
   use ed_pft_params,           only : leaf_photo_table_t
   use ed_polygon_state_vars,   only : polygon_t
   use ed_state_defaults,       only : is_unset_positive
   use ed_init_bare_ground,     only : init_bare_sites, finalize_init
   use ed_plant_traits,         only : acclimate_leaf_photo_table
   use ed_slow_state,           only : acclimate_site_leaf_tables, rebuild_site_leaf_tables
   use ed_stepper,              only : advance_one_step, run_ledgers_t
   use ed_test_support,         only : banner, build_test_config, check_close, check_true
   implicit none
   private

   public :: run_thermal_acclimation

   real(wp), parameter :: T_COOL = t_kelvin + 10.0_wp   ! [K] the cool site's daily mean
   real(wp), parameter :: T_WARM = t_kelvin + 30.0_wp   ! [K] the warm site's
   real(wp), parameter :: WINDOW = 30.0_wp              ! [day] the running mean's window

contains

   subroutine run_thermal_acclimation()
      type(ed_config_t)        :: cfg
      type(polygon_t)          :: poly
      type(run_ledgers_t)      :: ledgers   ! never activated: the steps book nothing
      type(leaf_photo_table_t) :: warm_table
      real(wp)    :: t_new, gap0
      integer(ik) :: iday, is
      call banner('thermal acclimation: each site''s growth temperature and leaf table')
      cfg = build_test_config()
      cfg%leaf_physiology%thermal_acclimation = .true.
      cfg%leaf_physiology%acclim_window_days  = WINDOW

      !---~---
      !   1. A first day, 10 C at one site and 30 C at the other: each unset mean takes its own
      ! site's day, and each site's table is the PFT table acclimated there, so the warm site's
      ! entropy term is the lower.
      !---~---
      call two_sites(cfg, poly)
      call set_day(poly, [T_COOL, T_WARM])
      call acclimate_site_leaf_tables(poly, cfg%leaf_physiology, 1_ik)
      call check_close('an unset mean takes the cool site''s first day', poly%site%t_growth_avg(1), T_COOL, 0.0_wp)
      call check_close('an unset mean takes the warm site''s first day', poly%site%t_growth_avg(2), T_WARM, 0.0_wp)
      call check_tables_follow(poly, cfg, 'first day')
      call check_true('the warm site''s Vcmax entropy term is the lower',                                    &
                      poly%site%leaf_photo(2)%pft(1)%ds_vcmax < poly%site%leaf_photo(1)%pft(1)%ds_vcmax,     &
                      poly%site%leaf_photo(1)%pft(1)%ds_vcmax - poly%site%leaf_photo(2)%pft(1)%ds_vcmax)

      !---~---
      !   2. Thirty days at 20 C at the cool site, on a 30-day window: each day closes 1/30 of the
      ! gap to the day's temperature, so (29/30)**30 of the first gap is left. The warm site's
      ! fast loop runs no sub-step: its mean and its table stay.
      !---~---
      t_new = t_kelvin + 20.0_wp
      gap0  = poly%site%t_growth_avg(1) - t_new
      warm_table = poly%site%leaf_photo(2)
      do iday = 1_ik, 30_ik
         call set_day(poly, [t_new, T_COOL])
         poly%site%tair_day_n(2) = 0_ik
         call acclimate_site_leaf_tables(poly, cfg%leaf_physiology, 1_ik)
      end do
      call check_close('a month later (29/30)**30 of the gap is left', poly%site%t_growth_avg(1) - t_new,       &
                       gap0 * (1.0_wp - 1.0_wp / WINDOW)**30, 1.0e-9_wp)
      call check_tables_follow(poly, cfg, 'a month later')
      call check_close('a site with no sub-step keeps its mean', poly%site%t_growth_avg(2), T_WARM, 0.0_wp)
      call check_true('and its table', same_acclimated(poly%site%leaf_photo(2), warm_table))

      !--- 3. A step longer than the window takes the day's mean outright.
      call set_day(poly, [T_WARM, T_WARM])
      call acclimate_site_leaf_tables(poly, cfg%leaf_physiology, 2_ik * nint(WINDOW, ik))
      call check_close('a step longer than the window takes the day''s mean', poly%site%t_growth_avg(1), T_WARM,  &
                       1.0e-12_wp)

      !---~---
      !   4. Through advance_one_step, after a fast loop that saw 10 C and 30 C: with acclimation
      ! off every site's mean stays unset and its table the PFT's own; on, the same step seeds
      ! the means and acclimates the tables.
      !---~---
      cfg%leaf_physiology%thermal_acclimation = .false.
      call two_sites(cfg, poly)
      call set_day(poly, [T_COOL, T_WARM])
      call advance_one_step(poly, cfg, ledgers)
      do is = 1_ik, poly%site%n
         call check_true('acclimation off: the mean stays unset', is_unset_positive(poly%site%t_growth_avg(is)),  &
                         poly%site%t_growth_avg(is))
         call check_true('acclimation off: the table is the PFT''s own',                                          &
                         same_acclimated(poly%site%leaf_photo(is), cfg%pft%leaf_photo))
      end do
      cfg%leaf_physiology%thermal_acclimation = .true.
      call two_sites(cfg, poly)
      call set_day(poly, [T_COOL, T_WARM])
      call advance_one_step(poly, cfg, ledgers)
      call check_close('acclimation on: the step seeds the cool site''s mean', poly%site%t_growth_avg(1), T_COOL,  &
                       0.0_wp)
      call check_tables_follow(poly, cfg, 'through the step')

      !---~---
      !   5. A table is derived from its site's mean, so a state file holds the mean and the reader
      ! rebuilds the table: from the PFT table's own, the rebuild gives the tables the step made.
      !---~---
      block
         type(leaf_photo_table_t) :: made(2)
         made = poly%site%leaf_photo(1:2)
         do is = 1_ik, poly%site%n
            poly%site%leaf_photo(is) = cfg%pft%leaf_photo
         end do
         call rebuild_site_leaf_tables(poly, cfg%leaf_physiology)
         do is = 1_ik, poly%site%n
            call check_true('a rebuilt table is the one the step made', same_acclimated(poly%site%leaf_photo(is), made(is)), &
                            poly%site%t_growth_avg(is))
         end do
         call two_sites(cfg, poly)
         call rebuild_site_leaf_tables(poly, cfg%leaf_physiology)
         call check_true('a site with no mean yet keeps the PFT table',                                  &
                         same_acclimated(poly%site%leaf_photo(1), cfg%pft%leaf_photo), 0.0_wp)
      end block
   end subroutine run_thermal_acclimation

   !--- A polygon of two bare sites, each half of it, on the run's config.
   subroutine two_sites(cfg, poly)
      type(ed_config_t), intent(in)    :: cfg
      type(polygon_t),     intent(out) :: poly
      call init_bare_sites(poly, cfg, [1_ik, 1_ik], [cfg, cfg], [0.5_wp, 0.5_wp])
      call finalize_init(poly)
   end subroutine two_sites

   !--- Each site's daily-mean air temperature [K], as the last fast loop's one sub-step.
   subroutine set_day(poly, t_air)
      type(polygon_t), intent(inout) :: poly
      real(wp),        intent(in)    :: t_air(:)
      poly%site%tair_day_sum(1:2) = t_air
      poly%site%tair_day_n(1:2)   = 1_ik
   end subroutine set_day

   !--- Each site's table is the PFT table acclimated at that site's running mean.
   subroutine check_tables_follow(poly, cfg, tag)
      type(polygon_t),     intent(in) :: poly
      type(ed_config_t),   intent(in) :: cfg
      character(len=*),    intent(in) :: tag
      type(leaf_photo_table_t) :: expected
      integer(ik) :: is
      do is = 1_ik, poly%site%n
         expected = cfg%pft%leaf_photo
         associate (lp => cfg%leaf_physiology)
            call acclimate_leaf_photo_table(poly%site%t_growth_avg(is), lp%acclim_ds_vcmax_a, lp%acclim_ds_vcmax_b, &
                                            lp%acclim_ds_jmax_a, lp%acclim_ds_jmax_b, lp%acclim_jv_a,               &
                                            lp%acclim_jv_b, expected)
         end associate
         call check_true(tag//': the site''s table is acclimated at its own mean',                               &
                         same_acclimated(poly%site%leaf_photo(is), expected), poly%site%t_growth_avg(is))
      end do
   end subroutine check_tables_follow

   !--- Whether two tables hold the same entropy terms and Jmax:Vcmax ratios, every PFT.
   pure logical function same_acclimated(a, b)
      type(leaf_photo_table_t), intent(in) :: a, b
      same_acclimated = all(a%pft%ds_vcmax == b%pft%ds_vcmax) .and. all(a%pft%ds_jmax == b%pft%ds_jmax)       &
                        .and. all(a%jmax_vcmax_ratio == b%jmax_vcmax_ratio)
   end function same_acclimated

end module test_slow_state_acclimation

!---~---
!   The carbon step: a step without the fast loop grows wood and diameter, the driver's
! guards see the fast loop's states, the cached wood geometry follows the growth, a shaded
! cohort acclimates and resorbs, its fine roots turn over with its leaves when
! fineroot_turnover_plastic says so, the turnover sheds its water, a re-flushing cohort
! fills its new leaves on its own PFT's water curves with water its roots take from the soil
! layers they reach, and a restart's re-acclimation takes only the storage there is.
!---~---
module test_slow_state_carbon
   use ed_kinds,                    only : wp, ik
   use ed_constants,                only : grav_head, rho_h2o
   use ed_therm_lib,                only : internal_energy_liquid
   use ed_soil_hydr_lib,            only : soil_head_to_theta, PSI_AIR_DRY
   use ed_plant_hydr_lib,           only : water_curve_t, tissue_water_to_psi, tissue_psi_to_water
   use ed_allometry_lib, only : diameter_to_wai, sapwood_fraction
   use ed_config,                 only : ed_config_t
   use ed_cohort_state_vars,   only : cohort_bad_field, cohort_field_finite, cohort_field_name, &
                                      hold_cohort_tissue_temps
   use ed_patch_state_vars,    only : canopy_air_bad_field, clear_owed_rates
   use ed_polygon_state_vars, only : polygon_t
   use ed_slow_update, only : commit_trait_carbon
   use ed_slow_state,   only : advance_plant_traits, shed_turnover_water, reacclimate_plant_traits, &
                               slow_step_data_t, compute_carbon_allocation, clear_litter, fill_growth_water, &
                               record_wood_potential, draw_root_zone_water
   use ed_test_stand, only : one_stand
   use ed_stepper,                only : advance_one_step, run_ledgers_t
   use ed_test_support, only : banner, build_test_config, check, check_close
   use, intrinsic :: ieee_arithmetic, only : ieee_value, ieee_quiet_nan, ieee_positive_inf
   use ed_slow_ledger,  only : slow_ledger_t
   implicit none
   private

   public :: run_carbon_step
   real(wp), allocatable :: leaf_new(:), storage_new(:)   ! the traits' leaf and storage carbon
   type(slow_ledger_t) :: no_ledger    ! inactive: a test step books nothing
   type(run_ledgers_t) :: ledgers      ! never activated: the coupled steps book nothing

   type(ed_config_t)   :: cfg
   type(polygon_t)     :: poly
   real(wp)    :: wood0, diameter0
   integer(ik) :: istep

contains

   subroutine run_carbon_step()
      call banner('the carbon step: growth, its geometry, plasticity and the turnover shed')
      cfg = build_test_config()

      !--- 2. A step without the fast loop grows wood_carbon -> diameter; leaf_area stays leaf_carbon*sla.
      cfg%gpp_ref = 0.5_wp
      call one_stand(poly, cfg, 3_ik, 0.1_wp, 20.0_wp)   ! climax cohort
      wood0 = poly%cohort%wood_carbon(1)
      diameter0 = poly%cohort%diameter(1)
      do istep = 1_ik, 30_ik
         call advance_one_step(poly, cfg, ledgers)                  ! growth + mortality only
      end do
      call check(poly%cohort%wood_carbon(1) > wood0, 'carbon growth did not add wood_carbon')
      call check(poly%cohort%diameter(1) > diameter0,          'diameter did not increase with wood_carbon (the flip)')
      call check_close(poly%cohort%leaf_area(1), poly%cohort%leaf_carbon(1) * cfg%pft%sla(3_ik),   &
                       1.0e-9_wp, 'leaf_area /= leaf_carbon*sla after a slow-only step')
      call check(cohort_bad_field(poly%cohort, 1_ik) == 0_ik, 'a slow-only step left the cohort out of bounds')

      !---~---
      !   The driver's checks see the fast loop's states too: a non-finite canopy air or tissue
      ! energy is what the integrators commit when even their smallest step fails.
      !---~---
      block
         real(wp)    :: keep
         integer(ik) :: k
         if (allocated(poly%patch%cas)) then
            keep = poly%patch%cas(1)%can_shv
            poly%patch%cas(1)%can_shv = ieee_value(keep, ieee_quiet_nan)
            call check(canopy_air_bad_field(poly%patch%cas(1)) == 2_ik, 'a NaN canopy-air humidity is caught')
            poly%patch%cas(1)%can_shv = keep
            call check(canopy_air_bad_field(poly%patch%cas(1)) == 0_ik, 'the restored canopy air passes')
         end if
         keep = poly%cohort%leaf_energy(1)
         poly%cohort%leaf_energy(1) = ieee_value(keep, ieee_positive_inf)
         k = cohort_bad_field(poly%cohort, 1_ik)
         call check(trim(cohort_field_name(k)) == 'leaf_energy' .and. .not. cohort_field_finite(poly%cohort, 1_ik, k), &
                    'an infinite leaf energy is caught, as not finite')
         poly%cohort%leaf_energy(1) = keep
         call check(cohort_bad_field(poly%cohort, 1_ik) == 0_ik, 'the restored cohort passes')
      end block

      !---~---
      !   2b. The cached WOOD geometry must describe TODAY's tree, not the one 30 steps ago.
      ! wood_area / sapwood_carbon / sapwood_area are derived once per size change rather
      ! than recomputed every dt_fast, so the fast loop reads them in place. That is only
      ! safe while every path that moves diameter, basal_area or wood_carbon re-derives them,
      ! growth included. Assert it directly: a stale cache is invisible in a conservation
      ! ledger and shows up only as a slowly wrong tree.
      !---~---
      block
         real(wp) :: wa_fresh, fs_fresh
         associate (pft => poly%cohort%pft_table, pf => poly%cohort%pft(1))
            wa_fresh = diameter_to_wai(pft%allom(pf), poly%cohort%diameter(1), 1.0_wp)
            fs_fresh = sapwood_fraction(pft%allom(pf), poly%cohort%diameter(1))
         end associate
         call check(wa_fresh > 0.0_wp, 'wood-geometry fixture is degenerate (zero wood area)')
         call check_close(poly%cohort%wood_area(1), wa_fresh, 1.0e-13_wp,                           &
                          'cached wood_area is stale after growth')
         call check_close(poly%cohort%sapwood_carbon(1), fs_fresh * poly%cohort%wood_carbon(1),     &
                          1.0e-13_wp, 'cached sapwood_carbon is stale after growth')
         call check_close(poly%cohort%sapwood_area(1), fs_fresh * poly%cohort%basal_area(1),        &
                          1.0e-13_wp, 'cached sapwood_area is stale after growth')
      end block

      !--- 3. Trait plasticity: a SHADED cohort acclimates -- SLA up, Vcmax down, turnover down.
      block
         real(wp) :: sla0, vc0, ll0, ns0
         cfg%trait_dynamics%trait_plasticity_on = .true.
         poly%cohort%overtopping_lai(1) = 4.0_wp                  ! deep shade
         sla0 = poly%cohort%sla(1)
         vc0 = poly%cohort%vcmax25(1)
         ll0 = poly%cohort%leaf_turnover_rate(1)
         ns0  = poly%cohort%nonstructural_carbon(1)
         do istep = 1_ik, 200_ik                                  ! many steps so the slow relaxation shows
            call advance_plant_traits(poly, 1.0_wp, leaf_new, storage_new)
            call commit_trait_carbon(poly, leaf_new, storage_new)
         end do
         call check(poly%cohort%sla(1)     > sla0, 'shaded cohort: SLA acclimates upward')
         call check(poly%cohort%vcmax25(1) < vc0,  'shaded cohort: Vcmax acclimates downward')
         !---~---
         !   PFT 3 (climax) turns its leaves over at 0.33 /yr, below the ~0.39 /yr ED2 crossover, so
         ! kplastic_leaf_turnover is capped at 0 (docs/science/plant_traits.md eq. (4)) => a
         ! slow-turnover PFT keeps ONE rate through the canopy (never faster in shade).
         !---~---
         call check_close(poly%cohort%leaf_turnover_rate(1), ll0, 1.0e-12_wp,                       &
                          'slow-turnover PFT: leaf turnover rate is canopy-invariant (capped)')
         !--- SLA rose => the leaf pool overshot allometry; the excess was resorbed to storage.
         call check(poly%cohort%nonstructural_carbon(1) > ns0, 'SLA overshoot resorbed to storage')
         call check_close(poly%cohort%leaf_area(1), poly%cohort%leaf_carbon(1) * poly%cohort%sla(1),   &
                          1.0e-9_wp, 'leaf_area stays leaf_carbon*sla after resorption')
      end block

      !---~---
      !   3b. Plastic fine-root turnover (compute_carbon_allocation; docs/science/plant_traits.md
      ! §4). With fineroot_turnover_plastic the fine roots turn over at the PFT's rate times the
      ! cohort's leaf turnover over its top-of-canopy value; without it at the PFT's own rate,
      ! whatever the leaves do. Read from the fine-root litter one carbon step sheds, for a cohort
      ! at its top-of-canopy leaf turnover and at half of it.
      !---~---
      block
         real(wp) :: gamma_toc, root_off_half, root_off_toc, root_on_half, root_on_toc
         call one_stand(poly, cfg, 1_ik, 0.3_wp, 16.0_wp)
         gamma_toc = poly%cohort%pft_table%leaf_turnover_rate_toc(poly%cohort%pft(1))
         cfg%trait_dynamics%trait_plasticity_on = .true.

         cfg%trait_dynamics%fineroot_turnover_plastic = .false.
         poly%cohort%leaf_turnover_rate(1) = gamma_toc
         root_off_toc  = fineroot_litter(poly, cfg)
         poly%cohort%leaf_turnover_rate(1) = 0.5_wp * gamma_toc
         root_off_half = fineroot_litter(poly, cfg)

         cfg%trait_dynamics%fineroot_turnover_plastic = .true.
         poly%cohort%leaf_turnover_rate(1) = gamma_toc
         root_on_toc  = fineroot_litter(poly, cfg)
         poly%cohort%leaf_turnover_rate(1) = 0.5_wp * gamma_toc
         root_on_half = fineroot_litter(poly, cfg)
         cfg%trait_dynamics%fineroot_turnover_plastic = .false.

         call check(root_off_toc > 0.0_wp, 'the fixture''s fine roots shed no litter')
         call check_close(root_off_half, root_off_toc, 1.0e-14_wp,                                        &
                          'not plastic: the fine roots turn over at the PFT''s rate, whatever the leaves do')
         call check_close(root_on_toc, root_off_toc, 1.0e-14_wp,                                          &
                          'plastic, at the top-of-canopy leaf turnover: the PFT''s own fine-root rate')
         call check_close(root_on_half, 0.5_wp * root_off_toc, 1.0e-12_wp,                                &
                          'plastic, at half the top-of-canopy leaf turnover: half the fine-root litter')
      end block

      !---~---
      !   4. shed_turnover_water: a NET leaf/root LOSS sheds water in the SAME proportion as the
      ! carbon loss (remaining tissue's rwc unchanged), credited to the patch's shed_water_rate;
      ! a NET GAIN touches nothing (the tissue keeps its water mass; its capacity grows).
      !---~---
      block
         type(slow_step_data_t) :: step
         real(wp) :: leaf_water0, wood_water0, leaf_carbon0, fineroot_carbon0, nplant0
         real(wp) :: expect_leaf_shed, expect_wood_shed

         call one_stand(poly, cfg, 1_ik, 0.3_wp, 16.0_wp)
         poly%cohort%leaf_water_mass(1) = 4.0_wp
         poly%cohort%wood_water_mass(1) = 9.0_wp
         leaf_carbon0     = poly%cohort%leaf_carbon(1)
         fineroot_carbon0 = poly%cohort%fineroot_carbon(1)
         nplant0          = poly%cohort%nplant(1)
         leaf_water0      = poly%cohort%leaf_water_mass(1)
         wood_water0      = poly%cohort%wood_water_mass(1)

         allocate(step%d_leaf(1), step%d_fineroot(1), step%d_wood(1), step%d_nonstructural(1))
         step%d_wood = 0.0_wp
         step%d_nonstructural = 0.0_wp

         !--- (a) Net LOSS on both leaf and fine root: shed proportional to the carbon fraction lost.
         step%d_leaf(1)     = -0.25_wp * leaf_carbon0        ! sheds 25% of the leaf pool this step
         step%d_fineroot(1) = -0.10_wp * fineroot_carbon0    ! sheds 10% of the fine-root pool
         call shed_turnover_water(poly, cfg, step, no_ledger)
         expect_leaf_shed = leaf_water0 * 0.25_wp
         !---~---
         !   The fine roots hold their carbon's share of the store they share with the sapwood, and
         ! shed a tenth of that: the store's water per unit of its carbon is unchanged once the
         ! fine roots have lost their tenth.
         !---~---
         expect_wood_shed = wood_water0 * 0.10_wp * fineroot_carbon0                                    &
                          / (poly%cohort%sapwood_carbon(1) + fineroot_carbon0)
         call check_close(poly%cohort%leaf_water_mass(1), leaf_water0 - expect_leaf_shed, 1.0e-9_wp, &
                          'shed_turnover_water: leaf water sheds proportional to the carbon loss')
         call check_close(poly%cohort%wood_water_mass(1), wood_water0 - expect_wood_shed, 1.0e-9_wp, &
                          'shed_turnover_water: the fine roots shed their own share of the wood store')
         call check_close(poly%cohort%wood_water_mass(1)                                               &
                          / (poly%cohort%sapwood_carbon(1) + 0.9_wp * fineroot_carbon0),               &
                          wood_water0 / (poly%cohort%sapwood_carbon(1) + fineroot_carbon0), 1.0e-12_wp,   &
                          'shed_turnover_water: the wood store keeps its water per unit carbon')
         call check_close(poly%patch%shed_water_rate(1),                                              &
                          nplant0 * (expect_leaf_shed + expect_wood_shed) / cfg%dt_slow, 1.0e-9_wp,    &
                          'shed_turnover_water: patch rate = nplant-weighted shed amount / dt_slow')
         call check_close(poly%patch%shed_water_enth(1),                                              &
                          nplant0 * (expect_leaf_shed * internal_energy_liquid(poly%cohort%leaf_temp(1))  &
                                   + expect_wood_shed * internal_energy_liquid(poly%cohort%wood_temp(1))) &
                          / cfg%dt_slow, 1.0e-9_wp,                                                   &
                          'shed_turnover_water: the water leaves with its enthalpy at its tissue''s temperature')

         !---~---
         !   (b) Net GAIN: touches nothing (mass conserved; the larger capacity reads a lower rwc),
         ! and owes the ground nothing: the channel, emptied as a fast window empties it, stays empty.
         !---~---
         call clear_owed_rates(poly%patch, 1_ik)
         poly%cohort%leaf_water_mass(1) = leaf_water0    ! reset
         poly%cohort%wood_water_mass(1) = wood_water0
         step%d_leaf(1)     = 0.01_wp * leaf_carbon0
         step%d_fineroot(1) = 0.01_wp * fineroot_carbon0
         call shed_turnover_water(poly, cfg, step, no_ledger)
         call check_close(poly%cohort%leaf_water_mass(1), leaf_water0, 1.0e-12_wp,                    &
                          'shed_turnover_water: net GAIN leaves leaf water mass untouched')
         call check_close(poly%cohort%wood_water_mass(1), wood_water0, 1.0e-12_wp,                    &
                          'shed_turnover_water: net GAIN leaves wood water mass untouched')
         call check_close(poly%patch%shed_water_rate(1), 0.0_wp, 1.0e-12_wp,                           &
                          'shed_turnover_water: net GAIN owes the ground nothing')

         !--- (c) Full snap-to-bare (net loss == the entire pool): sheds to EXACTLY 0.
         poly%cohort%leaf_water_mass(1) = leaf_water0
         step%d_leaf(1)     = -leaf_carbon0
         step%d_fineroot(1) = 0.0_wp
         call shed_turnover_water(poly, cfg, step, no_ledger)
         call check_close(poly%cohort%leaf_water_mass(1), 0.0_wp, 1.0e-9_wp,                          &
                          'shed_turnover_water: full leaf-carbon loss sheds ALL leaf water')
      end block

      !---~---
      !   4b. fill_growth_water reads the cohort's OWN water curves. A bare PFT 2 cohort re-flushes
      ! from a stem a tenth drier than at birth: its new leaves take the water that puts them at
      ! the wood's potential less the crown's gravity head, and the store keeps that potential,
      ! both read on PFT 2's curves, the water taken from the soil (docs/science/soil_plant_water.md
      ! §2). The fixture's PFTs differ in every curve parameter, so PFT 1's curves give the leaves
      ! another amount.
      !---~---
      block
         integer(ik), parameter :: PFT = 2_ik
         type(slow_step_data_t) :: step
         type(water_curve_t)    :: leaf_own, wood_own, leaf_pft1, wood_pft1
         real(wp) :: wood_water0, wood_store, head, psi_wood0, psi_leaf, leaf_water, leaf_water_pft1
         call one_stand(poly, cfg, PFT, 0.3_wp, 16.0_wp)
         leaf_own  = cfg%pft%hydro(PFT)%leaf_curve
         wood_own  = cfg%pft%hydro(PFT)%wood_curve
         leaf_pft1 = cfg%pft%hydro(1_ik)%leaf_curve
         wood_pft1 = cfg%pft%hydro(1_ik)%wood_curve
         !--- Bare before the commit, so all its leaf carbon is new and holds no water yet.
         allocate(step%leaf_carbon_before(1))
         step%leaf_carbon_before(1)     = 0.0_wp
         poly%cohort%leaf_water_mass(1) = 0.0_wp
         poly%cohort%wood_water_mass(1) = 0.9_wp * poly%cohort%wood_water_mass(1)
         call hold_cohort_tissue_temps(poly%cohort, 1_ik)
         wood_water0 = poly%cohort%wood_water_mass(1)
         wood_store  = poly%cohort%sapwood_carbon(1) + poly%cohort%fineroot_carbon(1)
         head        = grav_head * poly%cohort%height(1)
         call record_wood_potential(poly, step)
         call fill_growth_water(poly, step)
         leaf_water = poly%cohort%leaf_water_mass(1)
         call check(leaf_water > 0.0_wp, 'fill_growth_water: the PFT 2 cohort''s new leaves take water')
         psi_wood0 = tissue_water_to_psi(wood_water0, wood_own, wood_store)
         psi_leaf  = tissue_water_to_psi(leaf_water, leaf_own, poly%cohort%leaf_carbon(1))
         call check(abs(psi_leaf - (psi_wood0 - head)) <= 1.0e-9_wp,                                         &
                    'fill_growth_water: PFT 2''s new leaves sit at its wood''s potential less the head, on its curves')
         call check(abs(tissue_water_to_psi(poly%cohort%wood_water_mass(1), wood_own, wood_store) - psi_wood0)  &
                    <= 1.0e-9_wp, 'fill_growth_water: the soil refills the wood store to its potential')
         !--- What PFT 1's curves would put in the same leaves: the check above tells the two apart.
         leaf_water_pft1 = tissue_psi_to_water(tissue_water_to_psi(wood_water0, wood_pft1, wood_store) - head,    &
                                               leaf_pft1, poly%cohort%leaf_carbon(1))
         call check(abs(leaf_water_pft1 - leaf_water) > 0.01_wp * leaf_water,                                 &
                    'fill_growth_water: PFT 1''s curves would give the leaves another amount')
      end block

      !---~---
      !   4c. draw_root_zone_water takes a cohort's demand from the layers its fine roots reach,
      ! each giving the same share of its spare liquid, with the liquid's enthalpy at the layer's
      ! temperature; a demand beyond the spare takes the spare and no more, and a cohort without
      ! fine roots takes nothing (docs/science/soil_plant_water.md §2).
      !---~---
      block
         real(wp) :: demand(1), delivered(1), enthalpy(1), theta0(20), energy0(20), drawn(20), u0(20)
         real(wp) :: share, n, dz(20), theta_dry(20), spare(20)
         integer(ik) :: k, nsl, nrooted
         call one_stand(poly, cfg, 1_ik, 0.3_wp, 20.0_wp)
         associate (soil => poly%patch%soil(1), prof => poly%site%surface(1)%soil_profile)
            nsl = prof%n_active
            dz(1:nsl)      = prof%dz(1:nsl)
            theta0(1:nsl)  = soil%theta(1:nsl)
            energy0(1:nsl) = soil%energy(1:nsl)
            u0(1:nsl)      = internal_energy_liquid(soil%temp(1:nsl))
            do k = 1_ik, nsl
               associate (c => prof%layer_curve(k))
                  theta_dry(k) = soil_head_to_theta(c%retention, PSI_AIR_DRY, c%theta_sat, c%theta_res, c%par_a, c%par_n)
               end associate
            end do
            spare(1:nsl) = (soil%fliq(1:nsl) * theta0(1:nsl) - theta_dry(1:nsl)) * rho_h2o * dz(1:nsl)
            n = poly%cohort%nplant(1)
            demand = 1.0e-3_wp / n                                    ! 1 g per m2 of ground
            call draw_root_zone_water(poly, demand, delivered, enthalpy)
            call check_close(delivered(1), demand(1), 1.0e-14_wp, 'root-zone draw: moist soil gives the whole demand')
            !--- Each a difference of the layers' stores, so closed to the stores' round-off.
            drawn(1:nsl) = (theta0(1:nsl) - soil%theta(1:nsl)) * rho_h2o * dz(1:nsl)
            call check(abs(sum(drawn(1:nsl)) - n * delivered(1))                                   &
                       <= 1.0e-13_wp * sum(theta0(1:nsl) * rho_h2o * dz(1:nsl)),                   &
                       'root-zone draw: the soil gives up what the cohort gets')
            call check(abs(sum((energy0(1:nsl) - soil%energy(1:nsl)) * dz(1:nsl)) - n * enthalpy(1)) &
                       <= 1.0e-13_wp * sum(abs(energy0(1:nsl)) * dz(1:nsl)),                       &
                       'root-zone draw: and the enthalpy it carries')
            call check(abs(sum(drawn(1:nsl) * u0(1:nsl)) - n * enthalpy(1))                        &
                       <= 1.0e-13_wp * sum(theta0(1:nsl) * rho_h2o * dz(1:nsl) * abs(u0(1:nsl))),   &
                       'root-zone draw: the water leaves each layer as liquid at its temperature')
            !--- Every rooted layer gives the same share of its spare water.
            nrooted = count(drawn(1:nsl) > 0.0_wp)
            call check(nrooted > 1_ik, 'root-zone draw: the cohort reaches more than one layer')
            share = drawn(1) / spare(1)
            do k = 2_ik, nrooted
               call check(abs(drawn(k) / spare(k) - share) <= 1.0e-9_wp * share,                    &
                          'root-zone draw: each rooted layer gives the same share of its spare water')
            end do
            !--- A demand beyond what the layers spare takes what they spare and no more.
            demand = 1.0e6_wp / n
            call draw_root_zone_water(poly, demand, delivered, enthalpy)
            call check(delivered(1) < demand(1) .and. delivered(1) > 0.0_wp,                        &
                       'root-zone draw: a demand beyond the spare water is met in part')
            call check(all(soil%fliq(1:nsl) * soil%theta(1:nsl) >= theta_dry(1:nsl) - 1.0e-12_wp), &
                       'root-zone draw: no layer gives water below its air-dry content')
            !--- No fine roots, no draw.
            poly%cohort%fineroot_carbon(1) = 0.0_wp
            theta0(1:nsl) = soil%theta(1:nsl)
            demand = 1.0e-3_wp / n
            call draw_root_zone_water(poly, demand, delivered, enthalpy)
            call check(delivered(1) == 0.0_wp .and. all(soil%theta(1:nsl) == theta0(1:nsl)),         &
                       'root-zone draw: a cohort without fine roots takes nothing')
         end associate
      end block

      !---~---
      !   Re-acclimation to a lower SLA asks storage for more leaf carbon: it takes only what
      ! storage holds, so the cohort's carbon is unchanged and its leaf area falls short.
      !---~---
      block
         real(wp) :: carbon0, leaf0, store0
         call one_stand(poly, cfg, 2_ik, 0.5_wp, 3.0_wp)
         poly%cohort%sla(1) = 2.0_wp * cfg%pft%sla(2_ik)       ! the file's SLA is half the cohort's
         leaf0  = poly%cohort%leaf_carbon(1)
         store0 = 0.25_wp * leaf0                              ! storage covers a quarter of the doubling
         poly%cohort%nonstructural_carbon(1) = store0
         carbon0 = leaf0 + store0
         call reacclimate_plant_traits(poly, cfg, leaf_new, storage_new)
         call commit_trait_carbon(poly, leaf_new, storage_new)
         call check(poly%cohort%sla(1) == cfg%pft%sla(2_ik), 'reacclimation takes the file''s SLA')
         call check(poly%cohort%nonstructural_carbon(1) == 0.0_wp, 'reacclimation empties storage, no further')
         call check_close(poly%cohort%leaf_carbon(1) + poly%cohort%nonstructural_carbon(1), carbon0,      &
                          1.0e-12_wp, 'reacclimation conserves the cohort''s leaf and storage carbon')
         call check(poly%cohort%leaf_carbon(1) < 2.0_wp * leaf0, 'the leaves take only what storage has')
      end block
   end subroutine run_carbon_step

   !---~---
   !   The fine-root carbon [kgC/m2] one compute_carbon_allocation sheds to patch 1's litter,
   ! from empty litter. The step moves no pool, so repeated calls see the same cohort.
   !---~---
   real(wp) function fineroot_litter(poly, cfg) result(shed)
      type(polygon_t),     intent(inout) :: poly
      type(ed_config_t), intent(in)      :: cfg
      type(slow_step_data_t) :: step
      call clear_litter(poly)
      call compute_carbon_allocation(poly, cfg, step)
      shed = poly%patch%litter_in(1)%fineroot_c
   end function fineroot_litter

end module test_slow_state_carbon

!---~---
!   test_slow_state -- the daily and monthly steps of ed_slow_state (docs/science/order_of_processes.md
! §4): leaf phenology's wiring, thermal acclimation's wiring and the carbon step (the allocation,
! growth water, shed water and the root-zone draw). One module per section.
!---~---
program test_slow_state
   use test_slow_state_phenology, only : run_phenology_wiring
   use test_slow_state_acclimation, only : run_thermal_acclimation
   use test_slow_state_carbon, only : run_carbon_step
   use ed_test_support, only : test_report
   implicit none

   call run_phenology_wiring()
   call run_thermal_acclimation()
   call run_carbon_step()

   call test_report('test_slow_state')
end program test_slow_state
