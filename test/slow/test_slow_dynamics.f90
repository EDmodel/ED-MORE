! SPDX-License-Identifier: Apache-2.0
!---~---
!   The slow step's paths the ledger cannot see: what the allocator routes out of the slow
! tier, mortality's water, the litter in lockstep with its patch and with soil carbon off,
! and reproduction reaching the recruit pool.
!---~---
module test_slow_dynamics_ledger_paths
   use ed_kinds,                only : wp, ik
   use ed_biogeochem_params,    only : IP_SLOW
   use ed_config,               only : ed_config_t
   use ed_soil_derive,          only : build_profile_hydraulics, soil_layers
   use ed_polygon_state_vars,   only : polygon_t
   use ed_ground_surface_params, only : WATER_LAYER
   use ed_soil_params,        only : soil_profile_t
   use ed_init_bare_ground, only : init_bare_ground, add_cohort, finalize_init
   use ed_test_stand, only : one_stand
   use ed_cohort_state_vars,  only : hold_cohort_tissue_temps
   use ed_slow_restructure_patches, only : fuse_2_patches
   use ed_slow_dynamics, only : vegetation_dynamics, restructure_stand
   use ed_slow_ledger,          only : slow_ledger_t, slow_ledger_open, SLOW_PHASE_GROW, SLOW_PHASE_ALLOCATE, &
                                       SLOW_PHASE_TISSUE_WATER, slow_ledger_failures
   use ed_allometry_lib,        only : GROWTH_GRASS, GROWTH_MOSS
   use ed_constants,            only : n_soil_layer_max, rho_h2o
   use ed_test_support, only : banner, build_test_config, check, check_close
   use ed_constants,          only : rho_dry_air_ref, day_sec
   use ed_diag_vars,          only : alloc_cohort_diag, CO_FROZEN_GROWTH, CO_PHENO_TEMP, CO_PHENO_LIGHT
   implicit none
   private

   public :: run_ledger_paths
   type(slow_ledger_t) :: no_ledger    ! inactive: a test step books nothing
   real(wp)    :: soil_bottoms(n_soil_layer_max)   ! [m] the column's layer bottoms, as the ledger builds them
   integer(ik) :: n_soil_layer

   real(wp), parameter  :: RHO = rho_dry_air_ref    ! the density the canopy-air store is valued at
   type(ed_config_t)    :: cfg
   type(polygon_t)      :: poly
   type(soil_profile_t) :: soil

contains

   subroutine run_ledger_paths()
      call banner('the slow step: routing, mortality water, litter, recruit pool')

      cfg = build_test_config()
      call init_bare_ground(poly, cfg, 1_ik)
      call add_cohort(poly, cfg, 1_ik, 2_ik, 0.3_wp, 18.0_wp)
      call add_cohort(poly, cfg, 1_ik, 1_ik, 0.8_wp,  6.0_wp)
      call finalize_init(poly)
      call check(poly%cohort%n == 2_ik .and. poly%patch%n == 1_ik, 'fixture: 2 cohorts in 1 patch')

      associate (sc => cfg%soil)
         call soil_layers(sc, soil_bottoms, n_soil_layer)
         call build_profile_hydraulics(n_soil_layer, sc%retention, soil_bottoms, sc%theta_sat, sc%theta_res, &
                                     sc%ksat, sc%curve_par_a, sc%curve_par_n, sc%psi_fc, soil)
      end associate

      !---~---
      !   Give every reservoir a non-zero value, so a perturbation below is a change to a store
      ! that already exists rather than the creation of one.
      !---~---
      poly%patch%soil(1)%theta(1:soil%n_active)      = 0.30_wp
      poly%patch%soil(1)%energy(1:soil%n_active) = 5.0e7_wp
      poly%patch%ground_surface(1)%water(WATER_LAYER)  = 5.0_wp
      poly%patch%ground_surface(1)%energy(WATER_LAYER) = -1.0e6_wp
      poly%patch%cas(1)%can_mixr      = 0.008_wp
      poly%patch%cas(1)%can_enthalpy = 2.9e5_wp
      poly%patch%cas(1)%can_co2      = 400.0_wp
      poly%patch%cas(1)%can_depth    = 20.0_wp
      poly%patch%soil_carbon(1)%carbon(IP_SLOW) = 3.0_wp
      poly%patch%recruit_pool(:,1)          = 0.0_wp
      poly%cohort%leaf_water_mass(1:2) = 0.02_wp
      poly%cohort%wood_water_mass(1:2) = 0.05_wp
      poly%cohort%leaf_surf_water(1:2) = 0.01_wp
      poly%cohort%wood_surf_water(1:2) = 0.03_wp
      call hold_cohort_tissue_temps(poly%cohort, 1_ik)   ! the tissues' energy with that internal and surface water
      call hold_cohort_tissue_temps(poly%cohort, 2_ik)

      call check_routing()
      call check_mortality_water()
      call check_litter_patch_lockstep()
      call check_litter_without_soil_carbon()
      call check_recruit_pool()
      call check_frozen_stand()
      call check_recruitment_off()
      call check_frozen_grass()
      call check_frozen_moss()
      call check_cue_rows()
   end subroutine run_ledger_paths

   subroutine check_routing()
      real(wp) :: co2_on, co2_off, lit_lossy, lit_perfect, dummy, dummy_2
      real(wp) :: lab0, lab1, wood0, wood1, n0, dd, dty
      !---~---
      !   Each variant runs on a FRESH stand. vegetation_dynamics COMMITS growth, so calling it
      ! twice on one site compares two different forests and the second comparison passes for
      ! the wrong reason (a mutation that should fail it does not).
      !---~---
      call run_variant(0.3_wp, 1.0_wp, co2_on,  dummy)
      call run_variant(0.0_wp, 1.0_wp, co2_off, dummy)
      call check(co2_on > 0.0_wp, 'routing: growth respiration reaches the owed CO2')
      call check(abs(co2_off) < abs(co2_on),                                                       &
                 'routing: zero construction cost => nothing owed (the channel is not a constant)')

      call run_variant(0.3_wp, 0.0_wp, dummy, lit_lossy)     ! every seed dies -> all necromass
      call run_variant(0.3_wp, 1.0_wp, dummy, lit_perfect)   ! every seed establishes -> none
      call check(lit_lossy > lit_perfect,                                                          &
                 'routing: the unestablished seed fraction becomes litter, not nothing')

      !---~---
      !   STARVATION rides the same channel with the OPPOSITE sign. The fast loop has already
      ! exhaled the full maintenance respiration; a stand that could not fund it means the
      ! loop OVER-reported, so the correction owed to the canopy air is NEGATIVE. A sign
      ! error here would quietly turn a starving forest into a CO2 source.
      !---~---
      call run_variant(0.3_wp, 1.0_wp, co2_on, dummy, starve=.true.)
      call check(co2_on < 0.0_wp, 'routing: a starving stand OWES the canopy air a negative flux')

      !---~---
      !   SINK LIMIT: the wood a binding limit leaves unbuilt reaches the soil as exudate, one for
      ! one, and since exudate costs (1+g) like wood the CO2 owed does not change. Mortality is
      ! off in both runs: it rises as growth falls, so the limited stand would also lose more
      ! trees to litter.
      !---~---
      call run_variant(0.3_wp, 1.0_wp, co2_on, dummy, lab_soil=lab0, wood=wood0, nplant0=n0,       &
                       immortal=.true.)
      call run_variant(0.3_wp, 1.0_wp, co2_off, dummy, max_rgr=1.0e-3_wp, lab_soil=lab1, wood=wood1, &
                       immortal=.true.)
      call check(wood1 < wood0, 'sink limit: a binding limit builds less wood')
      call check_close(lab1 - lab0, (wood0 - wood1) * n0, 1.0e-9_wp,                               &
                       'sink limit: the unbuilt wood arrives as below-ground labile litter')
      call check_close(co2_off, co2_on, 1.0e-9_wp,                                                 &
                       'sink limit: the exudate pays the growth respiration the wood would have')
      !--- An ABSOLUTE limit that binds grows the stem by exactly the limit: 0.2 cm/yr for a step.
      call run_variant(0.3_wp, 1.0_wp, dummy, dummy_2, max_agr=0.2_wp, ddiameter=dd, dt_yr=dty, immortal=.true.)
      call check_close(dd, 0.2_wp * dty, 1.0e-9_wp, 'sink limit: a binding absolute limit grows diameter by rate x dt')
   end subroutine check_routing
   !--- One slow step on a FRESH stand, returning the two routed quantities (CO2 rate, litter).
   subroutine run_variant(g_resp, repro_eff, co2_rate, litter_total, starve, max_rgr,              &
                          lab_soil, wood, nplant0, immortal, max_agr, ddiameter, dt_yr)
      real(wp), intent(in)  :: g_resp, repro_eff
      real(wp), intent(out) :: co2_rate, litter_total
      logical, optional, intent(in) :: starve
      real(wp), optional, intent(in)  :: max_rgr    ! pft.max_relative_growth_rate (default 0, no limit)
      real(wp), optional, intent(out) :: lab_soil   ! patch 1's below-ground labile litter
      real(wp), optional, intent(out) :: wood       ! the cohort's wood carbon after the step
      real(wp), optional, intent(out) :: nplant0    ! the cohort's density before the step
      logical,  optional, intent(in)  :: immortal   ! .true. => no background or low-growth mortality
      real(wp), optional, intent(in)  :: max_agr    ! pft.max_absolute_growth_rate (default 0, no limit)
      real(wp), optional, intent(out) :: ddiameter       ! the cohort's diameter growth over the step
      real(wp), optional, intent(out) :: dt_yr      ! the step's length [yr]
      real(wp) :: diameter_start
      type(ed_config_t)   :: c
      type(polygon_t)     :: st
      c = build_test_config()
      c%fast_biophysics_on = .true.
      c%demography%demography_on      = .true.         ! grows and dies; the structural operators run at boundaries only
      c%soil_carbon%soil_carbon_on     = .true.
      c%pft%growth_resp_factor(:)      = g_resp
      c%pft%recruit_carbon_efficiency(:) = repro_eff
      !---~---
      !   A SLOW leaf turnover, so turnover does not eat the whole supply before reproduction
      ! is reached. The allocator's priority order is leaf/root growth, then storage, then
      ! reproduction, then wood -- with the default ~1 /yr turnover this cohort's daily leaf
      ! replacement is 14x the photosynthate below and `avail` reaches zero before any seed
      ! is made, so the seed-loss assertion would pass while asserting nothing.
      !---~---
      c%pft%leaf_turnover_rate_toc(:) = 0.01_wp
      if (present(max_rgr)) c%pft%max_relative_growth_rate(:) = max_rgr
      if (present(max_agr)) c%pft%max_absolute_growth_rate(:) = max_agr
      if (present(dt_yr))   dt_yr = c%dt_years
      if (present(immortal)) then
         if (immortal) then
            c%pft%mort_gamma(:) = 0.0_wp
            c%pft%mort_alpha(:) = 0.0_wp
         end if
      end if
      call init_bare_ground(st, c, 1_ik)
      !---~---
      !   40 cm => ~25 m, clear of the 13.9 m reproduction height: a cohort below it allocates
      ! NOTHING to reproduction, and the seed-loss assertion would then be vacuously true.
      !---~---
      call add_cohort(st, c, 1_ik, 1_ik, 0.3_wp, 40.0_wp)
      call finalize_init(st)
      st%cohort%gpp_accum(1:st%cohort%n)       = 1.0_wp      ! generous: a clear surplus to allocate
      st%fast_seconds = 86400.0_wp   ! a window covered the step, so the allocator reads the sums
      st%cohort%leaf_resp_accum(1:st%cohort%n) = 0.0_wp
      st%cohort%stem_resp_accum(1:st%cohort%n) = 0.0_wp
      st%cohort%root_resp_accum(1:st%cohort%n) = 0.0_wp
      if (present(starve)) then
         if (starve) then
            !--- No photosynthate, a real maintenance bill, and no reserves to pay it with.
            st%cohort%gpp_accum(1:st%cohort%n)            = 0.0_wp
            st%fast_seconds = 86400.0_wp   ! a window covered the step, so the allocator reads the sums
            st%cohort%leaf_resp_accum(1:st%cohort%n)      = 1.0_wp
            st%cohort%nonstructural_carbon(1:st%cohort%n) = 0.0_wp
         end if
      end if
      if (present(nplant0)) nplant0 = st%cohort%nplant(1)
      diameter_start = st%cohort%diameter(1)
      call vegetation_dynamics(st, c, no_ledger)
      if (present(ddiameter)) ddiameter = st%cohort%diameter(1) - diameter_start
      if (present(lab_soil)) lab_soil = st%patch%litter_in(1)%labile_soil
      if (present(wood))     wood     = st%cohort%wood_carbon(1)
      co2_rate     = st%patch%owed(1)%co2_rate
      !---~---
      !   The litter accumulator is patch state, so it is read off the site rather than
      ! returned: st%patch%litter_in(1), in lockstep with patch 1.
      !---~---
      litter_total = st%patch%litter_in(1)%labile_grnd + st%patch%litter_in(1)%labile_soil          &
                   + st%patch%litter_in(1)%struct_grnd + st%patch%litter_in(1)%struct_soil
   end subroutine run_variant
   subroutine check_mortality_water()
      type(ed_config_t)   :: c
      type(polygon_t)     :: st
      real(wp) :: tis0, tis1, shed0, shed1, soil0, soil1
      c = build_test_config()
      c%fast_biophysics_on = .true.
      c%demography%demography_on      = .true.         ! the commit kills; the structural operators run at boundaries only
      call one_stand(st, c, 1_ik, 0.3_wp, 40.0_wp)
      st%cohort%gpp_accum(1:st%cohort%n)       = 1.0_wp     ! grow, so p1 /= p0 and the basis matters
      st%fast_seconds = 86400.0_wp   ! a window covered the step, so the allocator reads the sums
      st%cohort%leaf_resp_accum(1:st%cohort%n) = 0.0_wp
      st%cohort%stem_resp_accum(1:st%cohort%n) = 0.0_wp
      st%cohort%root_resp_accum(1:st%cohort%n) = 0.0_wp
      st%cohort%leaf_water_mass(1:st%cohort%n) = 0.7_wp
      st%cohort%wood_water_mass(1:st%cohort%n) = 2.3_wp
      tis0  = tissue_water_total(st)
      soil0 = soil_water_total(st)
      shed0 = shed_total(st, c)
      call vegetation_dynamics(st, c, no_ledger)
      tis1  = tissue_water_total(st)
      soil1 = soil_water_total(st)
      shed1 = shed_total(st, c)
      call check(shed1 > shed0, 'mortality water: the dying plants'' water is shed')
      call check(soil1 < soil0, 'mortality water: the survivors'' growth takes its water from the soil')
      !--- The soil's change is a difference of its store: closed to that store's round-off.
      call check(abs((shed1 - shed0) - ((tis0 + soil0) - (tis1 + soil1))) <= 1.0e-13_wp * soil0,      &
                 'every kg that leaves the tissue and the soil must arrive in the patch shed channel')
   end subroutine check_mortality_water
   pure function tissue_water_total(st) result(w)
      type(polygon_t), intent(in) :: st
      real(wp)    :: w
      integer(ik) :: ip, i, i0, i1
      w = 0.0_wp
      do ip = 1_ik, st%patch%n
         i0 = st%patch%cohort_offset(ip)
         i1 = i0 + st%patch%cohort_count(ip) - 1_ik
         do i = i0, i1
            w = w + st%patch%area(ip) * st%cohort%nplant(i)                                        &
                  * (st%cohort%leaf_water_mass(i) + st%cohort%wood_water_mass(i))
         end do
      end do
   end function tissue_water_total
   !--- The soil's water [kg/m2], the site's patches area-weighted.
   pure function soil_water_total(st) result(w)
      type(polygon_t), intent(in) :: st
      real(wp)    :: w
      integer(ik) :: ip, k
      w = 0.0_wp
      do ip = 1_ik, st%patch%n
         associate (prof => st%site%surface(st%patch%owner_site(ip))%soil_profile)
            do k = 1_ik, prof%n_active
               w = w + st%patch%area(ip) * st%patch%soil(ip)%theta(k) * rho_h2o * prof%dz(k)
            end do
         end associate
      end do
   end function soil_water_total
   pure function shed_total(st, c) result(w)
      type(polygon_t),     intent(in) :: st
      type(ed_config_t),   intent(in) :: c
      real(wp)    :: w
      integer(ik) :: ip
      w = 0.0_wp
      do ip = 1_ik, st%patch%n
         w = w + st%patch%area(ip) * st%patch%owed(ip)%water_rate * c%dt_slow
      end do
   end function shed_total
   !---~---
   !   THE LITTER ACCUMULATOR MUST RIDE THE PATCH ARRAY.
   !
   !   restructure_stand (apply_patch_disturbance) CREATES patches after vegetation_dynamics has
   ! filled the step's litter, and the consumer (advance_soil_carbon) loops to the NEW
   ! patch count. An accumulator sized to the patch count when it was filled is read past its
   ! end, feeding undefined memory into the CENTURY litter input.
   !
   !   The slow ledger cannot catch that: it DECLARES the same out-of-bounds read as a boundary
   ! term and so balances perfectly against the garbage. Only `-check bounds` sees it.
   !
   !   So the assertion is the INVARIANT -- the accumulator is patch state, at least as long as
   ! the patch array after the operators that change the patch count have run -- plus the
   ! quieter half: a FUSION must carry the litter across area-weighted rather than dropping or
   ! duplicating it (a local array misattributes one patch's litter to another).
   !---~---
   subroutine check_litter_patch_lockstep()
      type(ed_config_t)   :: c
      type(polygon_t)     :: st
      real(wp)    :: tot0, tot1
      integer(ik) :: np0

      c = build_test_config()
      c%fast_biophysics_on   = .true.
      c%demography%demography_on        = .true.        ! the structural operators are the point here
      c%demography%patch_disturbance_on = .true.
      c%soil_carbon%soil_carbon_on       = .true.        ! the only consumer of the accumulator
      call init_bare_ground(st, c, 2_ik)
      call add_cohort(st, c, 1_ik, 1_ik, 0.3_wp, 40.0_wp)
      call add_cohort(st, c, 2_ik, 1_ik, 0.3_wp, 35.0_wp)
      call finalize_init(st)
      st%cohort%gpp_accum(1:st%cohort%n)       = 1.0_wp
      st%fast_seconds = 86400.0_wp   ! a window covered the step, so the allocator reads the sums
      st%cohort%leaf_resp_accum(1:st%cohort%n) = 0.0_wp
      st%cohort%stem_resp_accum(1:st%cohort%n) = 0.0_wp
      st%cohort%root_resp_accum(1:st%cohort%n) = 0.0_wp
      np0 = st%patch%n

      call vegetation_dynamics(st, c, no_ledger)
      call restructure_stand(st, c, .true., .true., no_ledger)   ! monthly + annual: every operator fires

      !---~---
      !   THE invariant. `>=` not `==`: the patch block is capacity-allocated, so the array is
      ! allowed to be longer than the live patch count -- it must never be SHORTER.
      !---~---
      call check(size(st%patch%litter_in) >= st%patch%n,                                           &
                 'the litter accumulator is at least as long as the patch array')
      call check(allocated(st%patch%litter_in), 'the litter accumulator is patch state, not a local')

      !---~---
      !   A fusion must MOVE the litter, not lose it. Fusing two patches area-weighted leaves
      ! the site-wide litter flux unchanged, which is the same rule blend_soil_carbon obeys
      ! -- and has to, since this litter is on its way into those pools.
      !---~---
      if (st%patch%n >= 2_ik) then
         tot0 = litter_site_total(st)
         call fuse_2_patches(st, c%ground_surface, 1_ik, 2_ik)
         tot1 = litter_site_total(st)
         call check_close(tot1, tot0, 1.0e-12_wp * max(abs(tot0), 1.0_wp),                         &
                          'patch fusion conserves the site-wide litter flux')
      end if
   end subroutine check_litter_patch_lockstep
   !--- Area-weighted site total of today's litter [kgC/m2/day].
   pure function litter_site_total(st) result(t)
      type(polygon_t), intent(in) :: st
      real(wp)    :: t
      integer(ik) :: ip
      t = 0.0_wp
      do ip = 1_ik, st%patch%n
         t = t + st%patch%area(ip) * (st%patch%litter_in(ip)%labile_grnd                           &
                                    + st%patch%litter_in(ip)%labile_soil                           &
                                    + st%patch%litter_in(ip)%struct_grnd                           &
                                    + st%patch%litter_in(ip)%struct_soil)
      end do
   end function litter_site_total
   !---~---
   !   With the soil-carbon pools off, the litter is still recorded and still declared leaving at
   ! the growth phase: the same litter, and the same growth-phase residual, as with them on.
   ! Undeclared, the phase would read it as a carbon leak.
   !---~---
   subroutine check_litter_without_soil_carbon()
      real(wp) :: lit_on, lit_off, res_on, res_off
      call grow_one_step(.true.,  lit_on,  res_on)
      call grow_one_step(.false., lit_off, res_off)
      call check(lit_off > 0.0_wp, 'soil carbon off: the litter is still recorded')
      call check_close(lit_off, lit_on, 1.0e-12_wp * lit_on, 'soil carbon off: the same litter as with it on')
      call check_close(res_off, res_on, 1.0e-12_wp * max(lit_on, 1.0e-12_wp),                        &
                       'soil carbon off: the growth phase closes as it does with it on')
   end subroutine check_litter_without_soil_carbon
   subroutine grow_one_step(soil_carbon_on, litter, grow_residual)
      logical,  intent(in)  :: soil_carbon_on
      real(wp), intent(out) :: litter, grow_residual
      type(ed_config_t)   :: c
      type(polygon_t)     :: st
      type(slow_ledger_t) :: lg
      c = build_test_config()
      c%fast_biophysics_on = .true.
      c%demography%demography_on      = .true.         ! one step of growth, turnover and mortality, no boundary
      c%soil_carbon%soil_carbon_on     = soil_carbon_on
      call one_stand(st, c, 1_ik, 0.3_wp, 40.0_wp)
      st%cohort%gpp_accum(1:st%cohort%n)       = 1.0_wp
      st%fast_seconds = 86400.0_wp   ! a window covered the step, so the allocator reads the sums
      st%cohort%leaf_resp_accum(1:st%cohort%n) = 0.0_wp
      st%cohort%stem_resp_accum(1:st%cohort%n) = 0.0_wp
      st%cohort%root_resp_accum(1:st%cohort%n) = 0.0_wp
      lg%active = .true.
      call slow_ledger_open(lg, st, c)
      call vegetation_dynamics(st, c, lg)
      litter        = litter_site_total(st)
      grow_residual = lg%resid_sum(SLOW_PHASE_GROW)%carbon
   end subroutine grow_one_step
   !---~---
   !   The recruit pool is credited EVERY step, and what it holds is the reproduction carbon
   ! the parents were debited for. Two assertions, one per half of the contract: the
   ! CADENCE (credited every step, not sampled on month boundaries from one day's rate
   ! scaled up to stand for the month) and the CARBON LINK (the credit must follow
   ! recruit_carbon_efficiency, which is what makes pool x carbon_min the debited carbon).
   ! A third: under recruit_shade_decay the credit falls as exp(-k * LAI) of the patch.
   !---~---
   subroutine check_recruit_pool()
      real(wp) :: p1, p2, p_lo, p_hi, p_one, p_shade, lai
      call pool_after_steps(3_ik, 1.0e-3_wp, p1)
      call pool_after_steps(6_ik, 1.0e-3_wp, p2)
      call check(p1 > 0.0_wp, 'recruit pool: credited on an ordinary step, not only at month end')
      !---~---
      !   Six steps credit about twice what three do. NOT exactly twice: the stand grows
      ! between steps, so later steps produce a little more reproduction carbon. The point
      ! is that every step contributes -- a monthly sampling would leave p1 and p2 both
      ! identically zero, since neither run crosses a month boundary.
      !---~---
      call check(abs(p2 - 2.0_wp * p1) <= 0.01_wp * p2,                                            &
                 'recruit pool: six steps credit ~twice what three do (it integrates, not samples)')
      call pool_after_steps(3_ik, 1.0e-3_wp, p_lo)
      call pool_after_steps(3_ik, 2.0e-3_wp, p_hi)
      call check_close(p_hi, 2.0_wp * p_lo, 1.0e-9_wp,                                             &
                       'recruit pool: the credit follows recruit_carbon_efficiency')
      !--- One step, so both runs see the same stand and its LAI exactly.
      call pool_after_steps(1_ik, 1.0e-3_wp, p_one, lai=lai)
      call pool_after_steps(1_ik, 1.0e-3_wp, p_shade, shade_decay=0.5_wp)
      call check(lai > 0.1_wp, 'recruit pool: the shade test stand has leaves')
      call check_close(p_shade, p_one * exp(-0.5_wp * lai), 1.0e-9_wp,                             &
                       'recruit pool: the credit falls as exp(-recruit_shade_decay * patch LAI)')
   end subroutine check_recruit_pool
   !---~---
   !   Run `nstep` ordinary (non-month-boundary) slow steps on a fresh stand and return the
   ! accumulated recruit pool. Seed rain is off, so what accumulates is reproduction alone.
   !---~---
   subroutine pool_after_steps(nstep, repro_eff, pool, shade_decay, lai)
      integer(ik), intent(in)  :: nstep
      real(wp),    intent(in)  :: repro_eff
      real(wp),    intent(out) :: pool
      real(wp), optional, intent(in)  :: shade_decay   ! pft.recruit_shade_decay (default 0)
      real(wp), optional, intent(out) :: lai           ! the stand's LAI before the first step
      type(ed_config_t)   :: c
      type(polygon_t)     :: st
      integer(ik)         :: k
      c = build_test_config()
      c%fast_biophysics_on = .true.
      c%demography%demography_on      = .true.         ! the pool is credited; no boundary founds a cohort
      c%pft%recruit_carbon_efficiency(:) = repro_eff
      if (present(shade_decay)) c%pft%recruit_shade_decay(:) = shade_decay
      c%pft%seed_rain_recruits(:)      = 0.0_wp
      c%pft%leaf_turnover_rate_toc(:)  = 0.01_wp    ! [1/yr] keep turnover from eating the supply
      call one_stand(st, c, 1_ik, 0.3_wp, 40.0_wp)   ! above the reproduction height
      if (present(lai)) lai = sum(st%cohort%nplant(1:st%cohort%n) * st%cohort%leaf_area(1:st%cohort%n))
      do k = 1_ik, nstep
         st%cohort%gpp_accum(1:st%cohort%n)       = 1.0_wp
         st%fast_seconds = 86400.0_wp   ! a window covered the step, so the allocator reads the sums
         st%cohort%leaf_resp_accum(1:st%cohort%n) = 0.0_wp
         st%cohort%stem_resp_accum(1:st%cohort%n) = 0.0_wp
         st%cohort%root_resp_accum(1:st%cohort%n) = 0.0_wp
         call vegetation_dynamics(st, c, no_ledger)
      end do
      pool = st%patch%recruit_pool(1, 1)
   end subroutine pool_after_steps

   !---~---
   !   The frozen stand ([demography].demography_on = false): one step on two copies of one
   ! stand, demography on and off. Frozen, nothing changes the structure (wood, size,
   ! density, the recruit pool), the leaves, fine roots and storage take the allocation a
   ! growing step gives them, the carbon held out is the wood the growing step built plus
   ! the carbon it put in the recruit pool, the growth phase still closes, and the growth
   ! history records the diameter rate the growing step made.
   !---~---
   subroutine check_frozen_stand()
      type(ed_config_t)   :: c_on, c_off
      type(polygon_t)     :: grow, frozen
      type(slow_ledger_t) :: lg_on, lg_off
      real(wp) :: wood0, diameter0, height0, n0, held, built, pos_ring
      integer(ik) :: pos
      call frozen_fixture(.true.,  c_on,  grow)
      call frozen_fixture(.false., c_off, frozen)
      wood0 = frozen%cohort%wood_carbon(1)
      diameter0 = frozen%cohort%diameter(1)
      height0 = frozen%cohort%height(1)
      n0 = frozen%cohort%nplant(1)
      lg_on%active = .true.
      call slow_ledger_open(lg_on, grow, c_on)
      call vegetation_dynamics(grow, c_on, lg_on)
      lg_off%active = .true.
      call slow_ledger_open(lg_off, frozen, c_off)
      call vegetation_dynamics(frozen, c_off, lg_off)
      !--- The growing step grows, reproduces and kills, so the frozen checks below are not vacuous.
      call check(grow%cohort%wood_carbon(1) > wood0, 'frozen: the growing step builds wood')
      call check(grow%patch%recruit_pool(1, 1) > 0.0_wp, 'frozen: the growing step credits the recruit pool')
      call check(grow%cohort%nplant(1) < n0, 'frozen: the growing step kills')
      !--- Frozen: the structure as it was.
      call check(frozen%cohort%wood_carbon(1) == wood0 .and. frozen%cohort%diameter(1) == diameter0                 &
                 .and. frozen%cohort%height(1) == height0, 'frozen: no wood, no growth in size')
      call check(frozen%cohort%nplant(1) == n0, 'frozen: nobody dies')
      call check(frozen%patch%recruit_pool(1, 1) == 0.0_wp, 'frozen: no recruit is credited')
      !--- The leaves, fine roots and storage take the growing step's allocation.
      call check_close(frozen%cohort%leaf_carbon(1), grow%cohort%leaf_carbon(1), 1.0e-12_wp,              &
                       'frozen: the leaves take the same allocation')
      call check_close(frozen%cohort%fineroot_carbon(1), grow%cohort%fineroot_carbon(1), 1.0e-12_wp,      &
                       'frozen: the fine roots take the same allocation')
      call check_close(frozen%cohort%nonstructural_carbon(1), grow%cohort%nonstructural_carbon(1),         &
                       1.0e-12_wp, 'frozen: storage takes the same allocation')
      !--- What is held out is what the growing step built: its wood and its recruits' carbon.
      built = (grow%cohort%wood_carbon(1) - wood0)                                                         &
            + grow%patch%recruit_pool(1, 1) * grow%cohort%pft_table%recruit_carbon(1) / n0
      held  = frozen%cohort%sdiag%v(CO_FROZEN_GROWTH, 1) * c_off%dt_years
      call check(built > 0.0_wp, 'frozen: the growing step built something to hold out')
      call check_close(held, built, 1.0e-10_wp, 'frozen: the carbon held out is the growth not built')
      !--- The growth phase closes as a growing step's does.
      call check_close(lg_off%resid_sum(SLOW_PHASE_GROW)%carbon, lg_on%resid_sum(SLOW_PHASE_GROW)%carbon,    &
                       1.0e-12_wp, 'frozen: the growth phase closes as a growing step''s does')
      !--- The growth memory is the growing step's diameter rate.
      pos = frozen%growth_hist_pos
      pos_ring = grow%cohort%growth_hist(pos, 1)
      call check(pos_ring > 0.0_wp, 'frozen: the growing step records a diameter rate')
      call check_close(frozen%cohort%growth_hist(pos, 1), pos_ring, 1.0e-10_wp,                           &
                       'frozen: the growth history records the diameter rate the step would have made')
   end subroutine check_frozen_stand

   !---~---
   !   Recruitment off ([demography].recruitment_on = false): one step on two copies of one stand,
   ! recruitment on and off. With it off the stand grows and dies as before, the recruit pool is
   ! not credited (it stays at what it held), the carbon the recruits would have had is held out
   ! as frozen growth carbon, and the growth phase closes as the growing step's does.
   !---~---
   subroutine check_recruitment_off()
      type(ed_config_t)   :: c_on, c_off
      type(polygon_t)     :: grow, held_out
      type(slow_ledger_t) :: lg_on, lg_off
      real(wp), parameter :: POOL0 = 0.0125_wp
      real(wp) :: n0, built, held
      call frozen_fixture(.true., c_on,  grow)
      call frozen_fixture(.true., c_off, held_out)
      c_off%demography%recruitment_on = .false.
      grow%patch%recruit_pool(1, 1)     = POOL0
      held_out%patch%recruit_pool(1, 1) = POOL0
      n0 = held_out%cohort%nplant(1)
      lg_on%active = .true.
      call slow_ledger_open(lg_on, grow, c_on)
      call vegetation_dynamics(grow, c_on, lg_on)
      lg_off%active = .true.
      call slow_ledger_open(lg_off, held_out, c_off)
      call vegetation_dynamics(held_out, c_off, lg_off)
      call check(grow%patch%recruit_pool(1, 1) > POOL0, 'recruitment off: the recruiting step credits its pool')
      call check(held_out%patch%recruit_pool(1, 1) == POOL0, 'recruitment off: the recruit pool is as it was')
      call check(held_out%cohort%nplant(1) == grow%cohort%nplant(1) .and. held_out%cohort%nplant(1) < n0,         &
                 'recruitment off: the stand still loses plants as before')
      call check_close(held_out%cohort%wood_carbon(1), grow%cohort%wood_carbon(1), 1.0e-12_wp,                    &
                       'recruitment off: the wood grows as before')
      built = (grow%patch%recruit_pool(1, 1) - POOL0) * grow%cohort%pft_table%recruit_carbon(1) / n0
      held  = held_out%cohort%sdiag%v(CO_FROZEN_GROWTH, 1) * c_off%dt_years
      call check(built > 0.0_wp, 'recruitment off: the recruiting step took carbon for its recruits')
      call check_close(held, built, 1.0e-10_wp, 'recruitment off: the carbon the recruits would have had is held out')
      call check(slow_ledger_failures(lg_off, SLOW_PHASE_GROW) == 0_ik,                                           &
                 'recruitment off: the growth phase closes')
      call check_close(lg_off%resid_sum(SLOW_PHASE_GROW)%carbon, lg_on%resid_sum(SLOW_PHASE_GROW)%carbon,          &
                       1.0e-12_wp, 'recruitment off: the growth phase closes as the recruiting step''s does')
   end subroutine check_recruitment_off

   !---~---
   !   A grass in a frozen stand: a cohort with no wood, set at its PFT's height from a diameter of
   ! 0, is born on its allometry with the whole plant its recruit carbon, and takes a step
   ! with its structure unchanged. It builds no wood, so the carbon its leaves, roots,
   ! storage and seed leave over is root exudate, and the step closes.
   !---~---
   subroutine check_frozen_grass()
      real(wp), parameter :: HGRASS = 0.3_wp, NTILLER = 20.0_wp
      type(ed_config_t)   :: c
      type(polygon_t)     :: st
      type(slow_ledger_t) :: lg
      real(wp) :: whole_plant
      c = build_test_config()
      c%fast_biophysics_on = .true.
      c%demography%demography_on      = .false.
      c%pft%seed_rain_recruits(:)     = 0.0_wp
      c%pft%leaf_turnover_rate_toc(:) = 0.01_wp
      c%pft%allom(2)%growth_form      = GROWTH_GRASS
      c%pft%allom(2)%hgt_max          = HGRASS
      call one_stand(st, c, 2_ik, NTILLER, 0.0_wp)
      associate (co => st%cohort)
         call check(co%diameter(1) == 0.0_wp .and. co%wood_carbon(1) == 0.0_wp .and. co%agb(1) == 0.0_wp       &
                    .and. co%sapwood_area(1) == 0.0_wp .and. co%wood_area(1) == 0.0_wp,                 &
                    'frozen grass: born with no wood')
         call check(co%height(1) == HGRASS, 'frozen grass: born at its PFT''s height')
         call check(co%leaf_carbon(1) > 0.0_wp .and. co%fineroot_carbon(1) > 0.0_wp                       &
                    .and. co%nonstructural_carbon(1) > 0.0_wp, 'frozen grass: born with leaves, roots and storage')
         whole_plant = co%leaf_carbon(1) + co%fineroot_carbon(1) + co%nonstructural_carbon(1)
         call check_close(co%pft_table%recruit_carbon(2), whole_plant, 1.0e-12_wp,                           &
                          'frozen grass: a recruit''s carbon is the whole plant at its height')
      end associate
      call alloc_cohort_diag(st%cohort%sdiag, st%cohort%n, .true., slow_rows=.true.)
      st%cohort%gpp_accum(1:st%cohort%n)       = 0.05_wp
      st%fast_seconds = 86400.0_wp   ! a window covered the step, so the allocator reads the sums
      st%cohort%leaf_resp_accum(1:st%cohort%n) = 0.0_wp
      st%cohort%stem_resp_accum(1:st%cohort%n) = 0.0_wp
      st%cohort%root_resp_accum(1:st%cohort%n) = 0.0_wp
      lg%active = .true.
      call slow_ledger_open(lg, st, c)
      call vegetation_dynamics(st, c, lg)
      associate (co => st%cohort)
         call check(co%diameter(1) == 0.0_wp .and. co%wood_carbon(1) == 0.0_wp .and. co%height(1) == HGRASS    &
                    .and. co%nplant(1) == NTILLER, 'frozen grass: no wood, its height, nobody dies')
         call check(co%leaf_carbon(1) > 0.0_wp .and. co%fineroot_carbon(1) > 0.0_wp                       &
                    .and. co%nonstructural_carbon(1) > 0.0_wp, 'frozen grass: its pools stay positive')
      end associate
      call check(st%patch%litter_in(1)%exudate_c > 0.0_wp, 'frozen grass: the carbon it cannot build is exudate')
      call check(slow_ledger_failures(lg, SLOW_PHASE_ALLOCATE) == 0_ik                                      &
                 .and. slow_ledger_failures(lg, SLOW_PHASE_GROW) == 0_ik, 'frozen grass: the step closes')
   end subroutine check_frozen_grass

   !---~---
   !   A moss in a frozen stand: a grass with no roots. It is born at its PFT's height with no wood
   ! and no fine roots, so no wood store, its recruit carbon its leaves and storage, and its cells
   ! filled. Its leaves turn over by a tenth a step: the step sheds that share of its leaf water,
   ! its wood still holds none, and the step closes its carbon and its tissue water.
   !---~---
   subroutine check_frozen_moss()
      real(wp), parameter :: HMOSS = 0.04_wp, NSHOOT = 5000.0_wp
      type(ed_config_t)   :: c
      type(polygon_t)     :: st
      type(slow_ledger_t) :: lg
      c = build_test_config()
      c%fast_biophysics_on = .true.
      c%demography%demography_on      = .false.
      c%pft%seed_rain_recruits(:)     = 0.0_wp
      c%pft%leaf_turnover_rate_toc(:) = 0.1_wp
      c%pft%allom(2)%growth_form      = GROWTH_MOSS
      c%pft%allom(2)%hgt_max          = HMOSS
      c%pft%root_to_leaf_ratio(2)     = 0.0_wp
      call one_stand(st, c, 2_ik, NSHOOT, 0.0_wp)
      associate (co => st%cohort)
         call check(co%diameter(1) == 0.0_wp .and. co%wood_carbon(1) == 0.0_wp .and. co%fineroot_carbon(1) == 0.0_wp, &
                    'frozen moss: born with no wood and no roots')
         call check(co%height(1) == HMOSS .and. co%leaf_carbon(1) > 0.0_wp .and. co%nonstructural_carbon(1) > 0.0_wp, &
                    'frozen moss: born at its height, with leaves and storage')
         call check_close(co%pft_table%recruit_carbon(2), co%leaf_carbon(1) + co%nonstructural_carbon(1), 1.0e-12_wp, &
                          'frozen moss: a recruit''s carbon is its leaves and storage')
         call check(co%wood_water_mass(1) == 0.0_wp .and. co%leaf_water_mass(1) > 0.0_wp,                       &
                    'frozen moss: its wood holds no water, its cells do')
      end associate
      call alloc_cohort_diag(st%cohort%sdiag, st%cohort%n, .true., slow_rows=.true.)
      st%cohort%gpp_accum(1:st%cohort%n)       = 0.0_wp
      st%fast_seconds = 86400.0_wp   ! a window covered the step, so the allocator reads the sums
      st%cohort%leaf_resp_accum(1:st%cohort%n) = 0.0_wp
      st%cohort%stem_resp_accum(1:st%cohort%n) = 0.0_wp
      st%cohort%root_resp_accum(1:st%cohort%n) = 0.0_wp
      lg%active = .true.
      call slow_ledger_open(lg, st, c)
      call vegetation_dynamics(st, c, lg)
      associate (co => st%cohort)
         call check(co%diameter(1) == 0.0_wp .and. co%fineroot_carbon(1) == 0.0_wp .and. co%height(1) == HMOSS  &
                    .and. co%nplant(1) == NSHOOT, 'frozen moss: no wood, no roots, its height, nobody dies')
         call check(co%wood_water_mass(1) == 0.0_wp .and. co%leaf_water_mass(1) > 0.0_wp,                       &
                    'frozen moss: its wood still holds no water, its cells do')
      end associate
      call check(slow_ledger_failures(lg, SLOW_PHASE_ALLOCATE) == 0_ik                                      &
                 .and. slow_ledger_failures(lg, SLOW_PHASE_GROW) == 0_ik                                     &
                 .and. slow_ledger_failures(lg, SLOW_PHASE_TISSUE_WATER) == 0_ik,                            &
                 'frozen moss: the step closes its carbon and its tissue water')
   end subroutine check_frozen_moss

   !---~---
   !   The cue rows: a vegetation step's phenology writes each cohort's cues (its canopy-air
   ! temperature and hours of light) into its slow rows, which the step opens before anything
   ! writes to them, so the output reads what the kernel read.
   !---~---
   subroutine check_cue_rows()
      type(ed_config_t)   :: c
      type(polygon_t)     :: st
      type(slow_ledger_t) :: lg
      call frozen_fixture(.true., c, st)
      st%cohort%pheno_temp_day(1)    = 288.0_wp
      st%cohort%light_hours_day(1)   = 13.0_wp
      call vegetation_dynamics(st, c, lg, 150_ik)
      call check_close(st%cohort%sdiag%v(CO_PHENO_TEMP, 1), 288.0_wp, 1.0e-12_wp,                         &
                       'cue rows: the phenology temperature reaches its slow row')
      call check_close(st%cohort%sdiag%v(CO_PHENO_LIGHT, 1), 13.0_wp, 1.0e-12_wp,                         &
                       'cue rows: the hours of light reach their slow row')
   end subroutine check_cue_rows

   !--- One cohort above the reproduction height, a generous day's carbon, no seed rain.
   subroutine frozen_fixture(demography_on, c, st)
      logical,           intent(in)  :: demography_on
      type(ed_config_t), intent(out) :: c
      type(polygon_t),   intent(out) :: st
      c = build_test_config()
      c%fast_biophysics_on = .true.
      c%demography%demography_on       = demography_on
      c%pft%seed_rain_recruits(:)      = 0.0_wp
      c%pft%leaf_turnover_rate_toc(:)  = 0.01_wp    ! [1/yr] keep turnover from eating the supply
      call one_stand(st, c, 1_ik, 0.3_wp, 40.0_wp)
      call alloc_cohort_diag(st%cohort%sdiag, st%cohort%n, .true., slow_rows=.true.)
      st%cohort%gpp_accum(1:st%cohort%n)       = 1.0_wp
      st%fast_seconds = 86400.0_wp   ! a window covered the step, so the allocator reads the sums
      st%cohort%leaf_resp_accum(1:st%cohort%n) = 0.0_wp
      st%cohort%stem_resp_accum(1:st%cohort%n) = 0.0_wp
      st%cohort%root_resp_accum(1:st%cohort%n) = 0.0_wp
   end subroutine frozen_fixture

end module test_slow_dynamics_ledger_paths

!---~---
!   Mortality's carbon by pathway: the treefall, background mortality and the death of a
! cohort with no leaves and no storage, each on its own row (the cull's row is asserted with
! the cull itself, in test_slow_update).
!---~---
module test_slow_dynamics_mortality
   use ed_kinds,                 only : wp, ik
   use ed_config,                only : ed_config_t
   use ed_cohort_state_vars,     only : set_cohort_size_from_carbon
   use ed_polygon_state_vars,    only : polygon_t
   use ed_diag_vars,             only : PA_MORT_C_BACKGROUND, PA_MORT_C_CULL, PA_MORT_C_DISTURB
   use ed_init_bare_ground, only : init_bare_ground, add_cohort, finalize_init
   use ed_test_stand, only : one_stand
   use ed_slow_update, only : apply_patch_disturbance
   use ed_slow_dynamics, only : advance_slow_dynamics, advance_boundary_dynamics
   use ed_test_support,        only : banner, build_test_config, check, check_close
   use ed_test_patch_diag,     only : arm_patch_diag, site_amount
   use ed_slow_ledger,  only : slow_ledger_t
   use ed_slow_state,  only : kill_report_t, decide_disturbance
   implicit none
   private

   public :: run_mortality_pathways
   type(kill_report_t)  :: kills   ! what the cull and the treefall killed
   real(wp)             :: dist_frac          ! the treefall decision's share
   logical, allocatable :: dist_survives(:)   ! and its survivors
   type(slow_ledger_t) :: no_ledger    ! inactive: a test step books nothing
   real(wp)            :: shed_water   ! an operator's shed water, unread here

contains

   subroutine run_mortality_pathways()
      call banner('mortality carbon by pathway')
      call check_disturbance()
      call check_background()
      call check_exhausted()
   end subroutine run_mortality_pathways

   !---~---
   !   Total carbon one individual of cohort `i` carries. A whole-individual death takes every
   ! pool, which is what separates it from a turnover shed.
   !---~---
   pure real(wp) function plant_carbon(poly, i) result(c)
      type(polygon_t), intent(in) :: poly
      integer(ik),  intent(in) :: i
      c = poly%cohort%leaf_carbon(i) + poly%cohort%fineroot_carbon(i)                              &
        + poly%cohort%wood_carbon(i) + poly%cohort%nonstructural_carbon(i)
   end function plant_carbon
   !--- DISTURBANCE: the canopy killed when a gap opens.
   subroutine check_disturbance()
      type(ed_config_t)   :: cfg
      type(polygon_t)     :: poly
      real(wp)            :: frac, expect

      cfg = build_test_config()
      cfg%soil_carbon%soil_carbon_on = .false.          ! the split is demography, not litter
      call init_bare_ground(poly, cfg, 1_ik)
      call add_cohort(poly, cfg, 1_ik, 2_ik, 0.20_wp, 40.0_wp)   ! tall  -> dies in the gap
      call add_cohort(poly, cfg, 1_ik, 2_ik, 0.50_wp,  3.0_wp)   ! short -> survives into it
      call finalize_init(poly)
      call check(poly%cohort%height(1) >= cfg%demography%disturbance_survive_height,                          &
                 'disturbance fixture: cohort 1 is canopy')
      call check(poly%cohort%height(2) <  cfg%demography%disturbance_survive_height,                          &
                 'disturbance fixture: cohort 2 is understorey')
      call arm_patch_diag(poly, cfg)

      !---~---
      !   The oracle, on the state BEFORE the call, since the call removes the canopy cohort.
      ! One patch of unit area, so the site amount is just frac x its density x its pools.
      !---~---
      frac   = 1.0_wp - exp(-cfg%demography%patch_disturbance_rate * 1.0_wp)
      expect = poly%patch%area(1) * frac * poly%cohort%nplant(1) * plant_carbon(poly, 1_ik)
      call check(expect > 0.0_wp, 'disturbance fixture: the canopy carries carbon')

      call decide_disturbance(poly, cfg, 1.0_wp, dist_frac, dist_survives)
      call apply_patch_disturbance(poly, cfg, dist_frac, dist_survives, shed_water, kills)

      !---~---
      !   Asserted on the SITE AGGREGATE, not on the donor slot, because that is where the
      ! donor's area shrink lands: the carbon died on the frac of the donor that became the
      ! gap, and only Sum(area * value) after the shrink can show whether it was valued on
      ! the right ground.
      !---~---
      call check_close(site_amount(poly, cfg, PA_MORT_C_DISTURB), expect, 1.0e-12_wp,              &
                       'PA_MORT_C_DISTURB site total == the canopy carbon the gap consumed')
      call check_close(site_amount(poly, cfg, PA_MORT_C_BACKGROUND), 0.0_wp, 1.0e-12_wp,           &
                       'disturbance is not also counted as background mortality')
      call check_close(site_amount(poly, cfg, PA_MORT_C_CULL), 0.0_wp, 1.0e-12_wp,                 &
                       'disturbance is not also counted as a cull')
   end subroutine check_disturbance
   !--- BACKGROUND: the continuous hazard, through the real slow driver.
   subroutine check_background()
      type(ed_config_t)   :: cfg
      type(polygon_t)     :: poly
      real(wp)            :: n0, expect

      cfg = build_test_config()
      cfg%fast_biophysics_on = .false.       ! the hazard is a state question, not a GPP one
      cfg%soil_carbon%soil_carbon_on     = .false.       ! and the split is emitted whatever the soil pools do

      !---~---
      !   ONE cohort, so the per-step sort_cohorts cannot permute the axis between the density
      ! captured before the step and the pools read after it.
      !---~---
      call one_stand(poly, cfg, 2_ik, 0.50_wp, 20.0_wp)
      call arm_patch_diag(poly, cfg)
      !---~---
      !   With the fast loop off, the slow step weights the block itself, so the fixture's
      ! stand-in for the fast sub-steps' weight would count the step twice.
      !---~---
      poly%patch%diag%w = 0.0_wp

      n0 = poly%cohort%nplant(1)
      call advance_slow_dynamics(poly, cfg, no_ledger)                      ! no month/year boundary
      call check(poly%cohort%n == 1_ik, 'background fixture: the cohort survived the step')
      call check(n0 - poly%cohort%nplant(1) > 0.0_wp, 'the step actually killed some density')

      !---~---
      !   Valued on the density the applier REMOVED and the pools it LEFT: growth happens at the
      ! old density and mortality at the new pools, which is the decomposition
      ! accumulate_mortality_litter's header sets out. Reading the pools after the step is
      ! therefore not a convenience -- it is the definition.
      !---~---
      expect = (n0 - poly%cohort%nplant(1)) * plant_carbon(poly, 1_ik)
      call check_close(site_amount(poly, cfg, PA_MORT_C_BACKGROUND), expect, 1.0e-12_wp,           &
                       'PA_MORT_C_BACKGROUND == the removed density x the pools it left')
      call check_close(site_amount(poly, cfg, PA_MORT_C_CULL), 0.0_wp, 1.0e-12_wp,                 &
                       'background mortality is not also counted as a cull')
      call check_close(site_amount(poly, cfg, PA_MORT_C_DISTURB), 0.0_wp, 1.0e-12_wp,              &
                       'background mortality is not also counted as disturbance')
   end subroutine check_background
   !---~---
   !   A cohort with no leaves and no storage dies; one living on its storage does not.
   ! Both are leafless and dormant (no flush, so nothing grows) with a day's stem respiration
   ! and no photosynthesis, as in a dry season; only their storage differs. The first cannot pay
   ! its upkeep, so its density goes to the floor on its first step, through the background
   ! pathway, and the next month boundary culls it. The second pays its upkeep from storage
   ! through a 150-day dry season and loses density only at the growth-driven hazard.
   !---~---
   subroutine check_exhausted()
      type(ed_config_t)   :: cfg
      type(polygon_t)     :: poly
      real(wp)            :: n0, expect
      integer(ik)         :: day

      cfg = build_test_config()
      cfg%fast_biophysics_on = .true.        ! the allocator reads the accumulators set below
      cfg%soil_carbon%soil_carbon_on     = .false.

      !--- No storage: dead on the first step, at the floor, its carbon down the background path.
      call leafless_stand(poly, cfg, 0.0_wp)
      call arm_patch_diag(poly, cfg)        ! fast loop on: the fixture's weight stands in for it
      n0     = poly%cohort%nplant(1)
      expect = (n0 - cfg%demography%negligible_nplant) * plant_carbon(poly, 1_ik)
      call advance_slow_dynamics(poly, cfg, no_ledger)
      call check(poly%cohort%nplant(1) == cfg%demography%negligible_nplant,                                   &
                 'no leaves, no storage: the density reaches the floor on the first step')
      call check_close(site_amount(poly, cfg, PA_MORT_C_BACKGROUND), expect, 1.0e-9_wp,            &
                       'no leaves, no storage: its carbon dies down the background pathway')
      do day = 2_ik, 30_ik
         call advance_slow_dynamics(poly, cfg, no_ledger)
      end do
      call advance_boundary_dynamics(poly, cfg, .true., .false., no_ledger)
      call check(poly%cohort%n == 0_ik, 'no leaves, no storage: culled at the month boundary')

      !--- Storage for the season: the cohort lives on it, leafless, for 150 days.
      call leafless_stand(poly, cfg, 0.5_wp)
      n0 = poly%cohort%nplant(1)
      do day = 1_ik, 150_ik
         call advance_slow_dynamics(poly, cfg, no_ledger)
         if (mod(day, 30_ik) == 0_ik) call advance_boundary_dynamics(poly, cfg, .true., .false., no_ledger)
      end do
      call check(poly%cohort%n == 1_ik, 'leafless with storage: survives a 150-day dry season')
      call check(poly%cohort%nonstructural_carbon(1) > 0.0_wp .and. poly%cohort%leaf_carbon(1) == 0.0_wp, &
                 'leafless with storage: it paid its upkeep from storage and stayed leafless')
      call check(poly%cohort%nplant(1) > 0.9_wp * n0,                                              &
                 'leafless with storage: only the growth-driven hazard thinned it')
   end subroutine check_exhausted
   !---~---
   !   One leafless, dormant cohort holding `storage` [kgC/plant], with a day's stem respiration
   ! and no photosynthesis on every step (there is no fast loop to overwrite the accumulators).
   !---~---
   subroutine leafless_stand(poly, cfg, storage)
      type(polygon_t),     intent(inout) :: poly
      type(ed_config_t),   intent(in)    :: cfg
      real(wp),            intent(in)    :: storage
      real(wp), parameter :: STEM_RESP_DAY = 1.0e-3_wp   ! [kgC/plant] one day's stem respiration
      call one_stand(poly, cfg, 2_ik, 0.05_wp, 20.0_wp)
      poly%cohort%leaf_carbon(1)          = 0.0_wp
      poly%cohort%nonstructural_carbon(1) = storage
      call set_cohort_size_from_carbon(poly%cohort, 1_ik)
      poly%cohort%leaf_flush_tendency(1) = 0.0_wp      ! dormant: no flush, no turnover
      poly%cohort%gpp_accum(1)           = 0.0_wp
      poly%fast_seconds = 86400.0_wp   ! a window covered the step, so the allocator reads the sums
      poly%cohort%leaf_resp_accum(1)     = 0.0_wp
      poly%cohort%stem_resp_accum(1)     = STEM_RESP_DAY
      poly%cohort%root_resp_accum(1)     = 0.0_wp
   end subroutine leafless_stand

end module test_slow_dynamics_mortality

!---~---
!   The soil-carbon seam through the real driver: the daily step's Rh is the fast loop's,
! the pool moves and stays non-negative, and soil carbon off leaves it untouched; without
! the fast loop the pools decay at spinup_xi and there is no seam.
!---~---
module test_slow_dynamics_seam
   use ed_kinds,                 only : wp, ik
   use ed_biogeochem_params,     only : IP_FAST_GRND, IP_FAST_SOIL, IP_STRUCT_GRND, IP_STRUCT_SOIL, &
                                        IP_SLOW, N_SOIL_POOL
   use ed_respiration,           only : decomposition_transfer_matrix
   use ed_config,                only : ed_config_t
   use ed_soil_derive,           only : build_profile_hydraulics, build_profile_thermal
   use ed_soil_params,           only : soil_profile_t
   use ed_polygon_state_vars,    only : polygon_t
   use ed_init_bare_ground, only : init_bare_ground, add_cohort, finalize_init
   use ed_test_soil_grid, only : geometric_layer_bottoms
   use ed_constants,     only : n_soil_layer_max, day_sec
   use ed_soil_hydr_lib,   only : SOIL_RETENTION_VG
   use ed_fast_dynamics,         only : fast_dynamics, fast_threads_t
   use ed_init,                  only : init_fast_state
   use ed_slow_dynamics, only : advance_slow_dynamics
   use ed_slow_ledger, only : slow_ledger_t
   use ed_test_support, only : banner, build_test_config, check, check_close, check_true
   implicit none
   private

   public :: run_soil_seam
   type(slow_ledger_t) :: no_ledger    ! inactive: a test step books nothing
   real(wp) :: test_bottoms(n_soil_layer_max)   ! the geometric layers these checks are computed on

   integer(ik)            :: n_budget_fail
   integer(ik), parameter :: NSL = 10_ik
   type(ed_config_t)    :: cfg
   type(polygon_t)      :: poly
   type(fast_threads_t) :: threads        ! the fast loop's step data, kept over the windows as a run keeps it
   type(soil_profile_t) :: test_profile   ! the site's soil column (use_test_column)
   real(wp) :: total0, total1
   type(slow_ledger_t) :: seam   ! an inactive ledger, which keeps the run's seam worsts
   real(wp) :: we, ww

contains

   subroutine run_soil_seam()
      call banner('slow soil-carbon biogeochemistry (double-count gate)')

      cfg = build_test_config()
      cfg%fast_biophysics_on = .true.
      cfg%dt_fast            = 150.0_wp
      cfg%n_fast_per_slow    = 48_ik   ! 48 x 150 s = a 2 h fast window
      cfg%soil_carbon%soil_carbon_on     = .true.

      call geometric_layer_bottoms(2.0_wp, NSL, 3.0_wp, test_bottoms)
      call build_profile_hydraulics(NSL, SOIL_RETENTION_VG, test_bottoms, 0.43_wp, 0.078_wp,          &
                             2.89e-6_wp, 3.6_wp, 1.56_wp, -3.37_wp, test_profile)
      call build_profile_thermal(NSL, 3.0_wp, 0.15_wp, 2.0e6_wp, test_profile)
      cfg%init%soil_temp = 295.0_wp

      call init_bare_ground(poly, cfg, 1_ik)

      call use_test_column(poly)
      call add_cohort(poly, cfg, 1_ik, 3_ik, 0.5_wp, 20.0_wp)     ! one climax cohort (turnover -> litter)
      call finalize_init(poly)
      call init_fast_state(poly, cfg)

      !--- Seed a nonzero starting pool so decomposition (and hence Rh) is actually active.
      poly%patch%soil_carbon(1)%carbon(IP_FAST_GRND)   = 2.0_wp
      poly%patch%soil_carbon(1)%carbon(IP_FAST_SOIL)   = 1.0_wp
      poly%patch%soil_carbon(1)%carbon(IP_STRUCT_GRND) = 20.0_wp
      poly%patch%soil_carbon(1)%carbon(IP_STRUCT_SOIL) = 10.0_wp
      poly%patch%soil_carbon(1)%carbon(IP_SLOW)        = 500.0_wp

      total0 = sum(poly%patch%soil_carbon(1)%carbon)

      !---~---
      !   1. Run one real slow step: fast loop (accumulates decomp_xi against the FROZEN
      ! pool seeded above) THEN advance_slow_dynamics (vegetation turnover -> litter, then the
      ! daily soil_carbon_step consuming that litter + xi_int).
      !---~---
      call fast_dynamics(poly, cfg, threads, worst_energy=we, worst_water=ww, n_budget_fail=n_budget_fail)
      call check(n_budget_fail == 0_ik, 'fast loop whole-column budgets closed (n_fail == 0)')

      block
         real(wp) :: rh_fast_accum_ref
         rh_fast_accum_ref = poly%patch%decomp_xi(1)%rh_fast
         call check(rh_fast_accum_ref > 0.0_wp, 'fast loop accumulated positive matrix Rh over the day')

         call advance_slow_dynamics(poly, cfg, seam)

         call check_true('rh_seam_gap ~ 0 (the double-count gate)',                                   &
                         seam%worst_rh_gap < 1.0e-9_wp * max(rh_fast_accum_ref, 1.0_wp), seam%worst_rh_gap)
         !---~---
         !   The other two seam numbers the same call accumulates. Lambda is the freeze number:
         ! the fraction of a pool one slow step withdraws. It must be nonzero (the step DID
         ! decompose) and far below 1 (or freezing the pool across the step is unsound).
         !---~---
         call check_true('lignin passive-tracer residual ~ 0', seam%worst_lignin < 1.0e-12_wp,        &
                         seam%worst_lignin)
         call check_true('lambda is nonzero -- the step actually decomposed', seam%worst_lambda > 0.0_wp, &
                         seam%worst_lambda)
         call check_true('lambda << 1 -- the frozen-pool approximation is sound at a daily step',      &
                         seam%worst_lambda < 0.1_wp, seam%worst_lambda)
      end block

      total1 = sum(poly%patch%soil_carbon(1)%carbon)

      !---~---
      !   Direction is not asserted (this cohort's turnover litter can outweigh or be outweighed by
      ! Rh depending on the seeded pool -- test_soil_carbon's INDEPENDENT mass check (Rh
      ! recomputed from er*xi_int*K*X0, not from the closure definition) already guarantees
      ! dC_pool == litter_in - rh_today to machine precision); this just checks the driver seam
      ! actually moved the pool and stayed physical.
      !---~---
      call check(abs(total1 - total0) > 1.0e-6_wp, 'pool total changed (the daily step actually ran)')
      call check(total1 > 0.0_wp, 'pool total stayed physical (non-negative)')
      write(*,'(a,es12.5,a,es12.5,a)') '   (pool total: ', total0, ' -> ', total1, ' kgC/m2)'
      write(*,'(a,es12.5,a,es12.5,a)') '   (rh_seam_gap: ', seam%worst_rh_gap,                       &
                                       '   lambda: ', seam%worst_lambda, ')'

      !--- 2. OFF-PATH: soil_carbon_on = .false. must leave the pool exactly untouched.
      block
         type(polygon_t) :: poly2
         real(wp)     :: totalA, totalB
         cfg%soil_carbon%soil_carbon_on = .false.
         call init_bare_ground(poly2, cfg, 1_ik)
         call use_test_column(poly2)
         call add_cohort(poly2, cfg, 1_ik, 3_ik, 0.5_wp, 20.0_wp)
         call finalize_init(poly2)
         call init_fast_state(poly2, cfg)
         poly2%patch%soil_carbon(1)%carbon(IP_SLOW) = 500.0_wp
         totalA = poly2%patch%soil_carbon(1)%carbon(IP_SLOW)
         call fast_dynamics(poly2, cfg, threads)
         call advance_slow_dynamics(poly2, cfg, no_ledger)
         totalB = sum(poly2%patch%soil_carbon(1)%carbon)
         call check_close(totalB, totalA, 1.0e-12_wp, 'soil_carbon_on=.false.: pool exactly untouched')
      end block

      !---~---
      !   3. WITHOUT THE FAST LOOP the pools decay at spinup_xi over the step and there is no seam
      ! (soil_carbon.md §7). Lambda, the step's largest xi_int * k, is then spinup_xi times the
      ! step's days times the largest decay rate; with xi_int left at zero it was 0.
      !---~---
      block
         type(polygon_t)     :: poly3
         type(slow_ledger_t) :: seam3
         real(wp) :: a_mat(N_SOIL_POOL, N_SOIL_POOL), k_diag(N_SOIL_POOL), er(N_SOIL_POOL)
         real(wp), parameter :: XI = 0.4_wp
         cfg%soil_carbon%soil_carbon_on = .true.
         cfg%fast_biophysics_on         = .false.
         cfg%soil_carbon%spinup_xi      = XI
         call init_bare_ground(poly3, cfg, 1_ik)
         call use_test_column(poly3)
         call add_cohort(poly3, cfg, 1_ik, 3_ik, 0.5_wp, 20.0_wp)
         call finalize_init(poly3)
         call init_fast_state(poly3, cfg)
         poly3%patch%soil_carbon(1)%carbon(IP_FAST_GRND) = 2.0_wp
         poly3%patch%soil_carbon(1)%carbon(IP_SLOW)      = 500.0_wp
         call decomposition_transfer_matrix(poly3%patch%soil_carbon(1), cfg%soil_carbon, a_mat, k_diag, er)
         call advance_slow_dynamics(poly3, cfg, seam3)
         call check_close(seam3%worst_lambda, XI * cfg%dt_slow / day_sec * maxval(k_diag), 1.0e-12_wp,  &
                          'no fast loop: the pools decay at spinup_xi over the step')
         call check_true('no fast loop: no seam gap', seam3%worst_rh_gap == 0.0_wp, seam3%worst_rh_gap)
      end block
   end subroutine run_soil_seam

   !---~---
   !   The test's hand-built soil column is the site's, which the fast loop runs on, starting
   ! at 0.30 in every layer.
   !---~---
   subroutine use_test_column(p)
      type(polygon_t), intent(inout) :: p
      p%site%surface(1)%soil_profile = test_profile
      p%site%surface(1)%theta_start  = 0.30_wp
   end subroutine use_test_column

end module test_slow_dynamics_seam

!---~---
!   The slow rows' units: each reported rate times the elapsed time is the amount the step
! moved, with and without a fast loop.
!---~---
module test_slow_dynamics_diag
   use ed_kinds,                 only : wp, ik
   use ed_constants,             only : yr_sec, n_soil_layer_max
   use ed_config,                only : ed_config_t
   use ed_soil_derive,           only : build_profile_hydraulics, build_profile_thermal
   use ed_soil_params,           only : soil_profile_t
   use ed_polygon_state_vars,    only : polygon_t, reset_step_diagnostics
   use ed_diag_vars,             only : alloc_patch_diag, patch_diag_value, patch_diag_slow_row, PA_LITTER_LEAF, &
                                        PA_LITTER_FINEROOT, PA_LITTER_STRUCT, PA_RECRUIT_NPLANT, PA_DISTURB_AREA, PA_LE, PA_GPP
   use ed_init_bare_ground, only : init_bare_ground, add_cohort, finalize_init
   use ed_test_soil_grid, only : geometric_layer_bottoms
   use ed_soil_hydr_lib,         only : SOIL_RETENTION_VG
   use ed_fast_dynamics,         only : fast_dynamics, fast_threads_t
   use ed_init,                  only : init_fast_state
   use ed_slow_dynamics, only : advance_slow_dynamics, advance_boundary_dynamics, vegetation_dynamics
   use ed_test_support,          only : banner, build_test_config, check, check_close, check_true
   use ed_slow_ledger,  only : slow_ledger_t
   implicit none
   private

   public :: run_slow_rows
   type(slow_ledger_t) :: no_ledger    ! inactive: a test step books nothing
   real(wp) :: test_bottoms(n_soil_layer_max)   ! the geometric layers these checks are computed on

   integer(ik), parameter :: NSL = 10_ik
   type(ed_config_t)    :: cfg
   type(polygon_t)      :: poly
   type(fast_threads_t) :: threads        ! the fast loop's step data, kept over the windows as a run keeps it
   type(soil_profile_t) :: test_profile   ! the site's soil column (use_test_column)
   real(wp)             :: x(8), pool0, pool1, elapsed_yr, frac_expected
   integer(ik)          :: np

contains

   subroutine run_slow_rows()
      call banner('slow per-patch diagnostic units')

      cfg = build_test_config()
      cfg%fast_biophysics_on = .true.
      !---~---
      !   ONE full slow step of fast sub-steps: 96 x 900 s = 86400 s = cfg%dt_slow. This is the
      ! property check 1 asserts; it is set here rather than inherited so the mirror is explicit.
      !---~---
      cfg%dt_fast            = 900.0_wp
      cfg%n_fast_per_slow    = 96_ik
      cfg%soil_carbon%soil_carbon_on     = .true.

      call geometric_layer_bottoms(2.0_wp, NSL, 3.0_wp, test_bottoms)
      call build_profile_hydraulics(NSL, SOIL_RETENTION_VG, test_bottoms, 0.43_wp, 0.078_wp,        &
                             2.89e-6_wp, 3.6_wp, 1.56_wp, -3.37_wp, test_profile)
      call build_profile_thermal(NSL, 3.0_wp, 0.15_wp, 2.0e6_wp, test_profile)
      cfg%init%soil_temp = 295.0_wp

      call init_bare_ground(poly, cfg, 1_ik)

      call use_test_column(poly)
      call add_cohort(poly, cfg, 1_ik, 3_ik, 0.5_wp, 20.0_wp)     ! one climax cohort (turnover -> litter)
      call finalize_init(poly)
      call init_fast_state(poly, cfg)

      !---~---
      !   Turn the patch diagnostic block on by hand. In production ed_output_registry does this
      ! from the enabled-variable set; a test has no registry, and the block is a no-op at every
      ! entry point until it is active.
      !---~---
      call alloc_patch_diag(poly%patch%diag, max(poly%patch%cap, 1_ik), .true.)

      !--- 1. THE FIXTURE MIRRORS THE DRIVER: one fast window weighs exactly one slow step.
      call fast_dynamics(poly, cfg, threads)
      call check_close(poly%patch%diag%w(1), cfg%dt_slow, 1.0e-9_wp,                                  &
                       'fast window accumulates exactly dt_slow of weight (the fixture mirrors the driver)')
      elapsed_yr = poly%patch%diag%w(1) / yr_sec

      !---~---
      !   2. LITTER: reported rate x elapsed == the amount biogeochemistry consumed.
      ! The cohorts' day writes the rows and fills the accumulator; the soil step would take
      ! the litter up and clear it, so the check reads it before.
      !---~---
      pool0 = sum(poly%patch%recruit_pool(:, 1))
      call vegetation_dynamics(poly, cfg, no_ledger)
      pool1 = sum(poly%patch%recruit_pool(:, 1))

      call check(poly%patch%litter_in(1)%leaf_c > 0.0_wp, 'the step actually shed leaf litter')

      call patch_diag_value(poly%patch%diag, PA_LITTER_LEAF, x, np, 0.0_wp)
      call check(np >= 1_ik, 'the patch diagnostic block reports at least one slot')
      call check_close(x(1) * elapsed_yr, poly%patch%litter_in(1)%leaf_c, 1.0e-10_wp,                 &
                       'PA_LITTER_LEAF rate x elapsed == the leaf litter amount')
      write(*,'(a,es12.5,a)') '   (leaf litterfall: ', x(1), ' kgC/m2/yr)'

      call patch_diag_value(poly%patch%diag, PA_LITTER_FINEROOT, x, np, 0.0_wp)
      call check_close(x(1) * elapsed_yr, poly%patch%litter_in(1)%fineroot_c, 1.0e-10_wp,             &
                       'PA_LITTER_FINEROOT rate x elapsed == the fine-root litter amount')

      call patch_diag_value(poly%patch%diag, PA_LITTER_STRUCT, x, np, 0.0_wp)
      call check_close(x(1) * elapsed_yr,                                                             &
                       poly%patch%litter_in(1)%struct_grnd + poly%patch%litter_in(1)%struct_soil,     &
                       1.0e-10_wp, 'PA_LITTER_STRUCT rate x elapsed == the structural litter amount')

      !---~---
      !   3. RECRUITMENT: the same identity against the pool the SAME step credits. The pool is
      ! consumed only on a month boundary, and this step is not one, so its change IS the amount.
      !---~---
      call patch_diag_value(poly%patch%diag, PA_RECRUIT_NPLANT, x, np, 0.0_wp)
      call check(pool1 - pool0 > 0.0_wp, 'the step actually credited the recruit pool')
      call check_close(x(1) * elapsed_yr, pool1 - pool0, 1.0e-10_wp,                                  &
                       'PA_RECRUIT_NPLANT rate x elapsed == the recruit-pool credit')

      !---~---
      !   4. DISTURBANCE: fires on a year boundary, in a different file with its own expression, so
      ! it gets its own check. The amount is the area fraction its hazard removes over the one-
      ! year PATCH_DYNAMICS_INTERVAL it is called with. As in the driver, the boundary comes after
      ! the output has read the step and zeroed the block, so its event lands in the NEXT window,
      ! which the next fast loop then weighs.
      !---~---
      block
         call reset_step_diagnostics(poly)                          ! the output has read step 1
         call advance_boundary_dynamics(poly, cfg, .true., .true., no_ledger)  ! new month AND new year
         call fast_dynamics(poly, cfg, threads)                              ! the next step's window
         elapsed_yr = poly%patch%diag%w(1) / yr_sec
         call check_close(poly%patch%diag%w(1), cfg%dt_slow, 1.0e-9_wp,                               &
                          'the window after the boundary weighs exactly one slow step')
         frac_expected = 1.0_wp - exp(-cfg%demography%patch_disturbance_rate * 1.0_wp)   ! PATCH_DYNAMICS_INTERVAL
         call check(frac_expected > 0.0_wp, 'the test config actually disturbs')
         call patch_diag_value(poly%patch%diag, PA_DISTURB_AREA, x, np, 0.0_wp)
         call check_close(x(1) * elapsed_yr, frac_expected, 1.0e-9_wp,                                &
                          'PA_DISTURB_AREA rate x elapsed == the area fraction disturbed')
         write(*,'(a,es12.5,a,es12.5,a)') '   (disturbance: reported ', x(1),                         &
                                          ' 1/yr  vs configured hazard ', cfg%demography%patch_disturbance_rate, ' 1/yr)'
      end block

      !---~---
      !   5. A SLOW-ONLY RUN. No fast loop weighs the block or sets its patch count, so the
      ! slow step does both: the slow rows read their rates exactly as with a fast loop, and the
      ! fast rows are not slow rows (the output layer reports those as missing).
      !---~---
      block
         type(ed_config_t) :: cfg_slow
         cfg_slow = cfg
         cfg_slow%fast_biophysics_on = .false.
         call reset_step_diagnostics(poly)
         poly%patch%diag%n = 0_ik                                   ! as if no fast loop had ever run
         pool0 = sum(poly%patch%recruit_pool(:, 1))
         call advance_slow_dynamics(poly, cfg_slow, no_ledger)
         pool1 = sum(poly%patch%recruit_pool(:, 1))
         call check_close(poly%patch%diag%w(1), cfg%dt_slow, 1.0e-9_wp,                               &
                          'slow-only: the slow step weighs the block by dt_slow')
         call check(poly%patch%diag%n == poly%patch%n, 'slow-only: the slow step sets the patch count')
         elapsed_yr = poly%patch%diag%w(1) / yr_sec
         call patch_diag_value(poly%patch%diag, PA_RECRUIT_NPLANT, x, np, 0.0_wp)
         call check(np >= 1_ik .and. pool1 - pool0 > 0.0_wp, 'slow-only: the recruit row has a slot')
         call check_close(x(1) * elapsed_yr, pool1 - pool0, 1.0e-10_wp,                               &
                          'slow-only: PA_RECRUIT_NPLANT rate x elapsed == the recruit-pool credit')
         call check_true('slow-only: litter, recruitment and disturbance are slow rows',              &
                         patch_diag_slow_row(PA_LITTER_LEAF) .and. patch_diag_slow_row(PA_RECRUIT_NPLANT) &
                         .and. patch_diag_slow_row(PA_DISTURB_AREA))
         call check_true('slow-only: latent heat and GPP are fast rows',                              &
                         .not. (patch_diag_slow_row(PA_LE) .or. patch_diag_slow_row(PA_GPP)))
      end block
   end subroutine run_slow_rows

   !---~---
   !   The test's hand-built soil column is the site's, which the fast loop runs on, starting
   ! at 0.30 in every layer.
   !---~---
   subroutine use_test_column(p)
      type(polygon_t), intent(inout) :: p
      p%site%surface(1)%soil_profile = test_profile
      p%site%surface(1)%theta_start  = 0.30_wp
   end subroutine use_test_column

end module test_slow_dynamics_diag

!---~---
!   The restructuring through the slow ledger, with soil carbon on: one month-and-year
! boundary and the step after it. Every phase runs and closes on all three currencies by
! the report's own test (slow_ledger_failures), each operator declares the carbon it
! moves, ids stay distinct and a new id is never an old one, and the boundary's dead
! carbon reaches the soil with the next step (docs/science/conservation.md §3, §5).
!---~---
module test_slow_dynamics_restructure
   use ed_kinds,                only : wp, ik
   use ed_config,               only : ed_config_t
   use ed_polygon_state_vars,   only : polygon_t, patch_polygon_area, open_step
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
      call check(led%decl_gross(SLOW_PHASE_RECRUIT)%carbon == 0.0_wp .and. led%decl_gross(SLOW_PHASE_RECRUIT)%energy > 0.0_wp, &
                 'a recruit''s carbon is its pool''s, and its tissues'' heat is declared')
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
      call open_step(poly)
      call check(litter_carbon_total(poly, poly%patch%litter_in) == 0.0_wp,                             &
                 'the next step opens with the litter accumulator empty')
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

end module test_slow_dynamics_restructure

!---~---
!   test_slow_dynamics -- the slow step through ed_slow_dynamics (docs/science/order_of_processes.md
! §4): the paths the slow ledger cannot see, the restructuring through the slow ledger, mortality
! by pathway, the soil-carbon seam and the slow rows' units. One module per section.
!---~---
program test_slow_dynamics
   use test_slow_dynamics_ledger_paths, only : run_ledger_paths
   use test_slow_dynamics_restructure, only : run_restructure_ledger, run_litter_through_boundary
   use test_slow_dynamics_mortality, only : run_mortality_pathways
   use test_slow_dynamics_seam, only : run_soil_seam
   use test_slow_dynamics_diag, only : run_slow_rows
   use ed_test_support, only : test_report
   implicit none

   call run_ledger_paths()
   call run_restructure_ledger()
   call run_litter_through_boundary()
   call run_mortality_pathways()
   call run_soil_seam()
   call run_slow_rows()

   call test_report('test_slow_dynamics')
end program test_slow_dynamics
