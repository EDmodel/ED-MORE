! SPDX-License-Identifier: Apache-2.0
!---~---
!   test_canopy_water -- the canopy's surface water (ed_canopy_water;
! docs/science/vegetation_energy_dynamics.md, "The canopy's surface water").
!   1. INTERCEPTION (intercept_cohort): a dry canopy fills below its capacity with no drip
!      and an exact water balance, its leaves and its wood each meeting the rain at their own
!      extinction; a full one drips, holds its capacity and is wholly wet;
!      surface water above its capacity, as leaves fall from under it, drips the excess, and
!      throughfall plus the change in storage is still the rain.
!   1b. SNOW IN THE CROWNS: a cold cohort catches the same share of snow as of rain, up to its
!      frozen capacity, the wind unloading its ice at u/L; its cover takes ice's power and is all
!      frozen; ice melted to liquid drips what the smaller liquid capacity cannot hold, as rain;
!      under rain and snow on a store on its plateau, over capacity, in wind, the water and the
!      energy that pass, plus the store's change and what it takes, are what arrived.
!   1c. THE CASCADE (canopy_interception): two cohorts of different interception parameters, the
!      tallest first, the throughfall and drip of the first the second's rain and snow; the rain
!      and snow in are what the cohorts' stores change by, with what reaches the ground, in water
!      and in enthalpy, whether the first cohort is dry or over its capacity (and drips at its own
!      temperature).
!   1d. THE EVAPORATION'S LIMIT (limit_surface_evaporation): a surface's evaporation conductance
!      is scaled so that its evaporation over the step is at most what it holds and catches, and
!      is left alone below that and for dew.
!   1e. THE CLAMP (clamp_surface_water): a store above its capacity returns the overflow, one below
!      zero the deficit, one within them is left; the store and the overflow less the deficit are
!      the water before, and their net enthalpy is the overflow less the deficit at the energy
!      each tissue's surface water held.
!   2. A MOSS'S UPTAKE (absorb_surface_water): a tree keeps the water on its leaves; a moss whose
!      cells have room for part of it fills them to saturation and keeps the rest on its leaves,
!      and one with room for all takes all; each keeps its water. A moss's cells take only the
!      liquid of water partly frozen on its leaves.
!---~---
program test_canopy_water
   use ed_test_assert,    only : check, check_true, test_report
   use ed_kinds,          only : wp, ik
   use ed_canopy_water,   only : intercept_cohort, absorb_surface_water, precip_stream_t, canopy_water_law_t,    &
                                 canopy_water_out_t, alloc_canopy_water_out, canopy_interception,              &
                                 limit_surface_evaporation, clamp_surface_water
   use ed_constants,      only : t_3ple
   use ed_therm_lib,      only : internal_energy_liquid, internal_energy_ice
   implicit none

   call test_interception()
   call test_crown_snow()
   call test_cascade()
   call test_evaporation_limit()
   call test_clamp()
   call test_moss_uptake()

   call test_report('test_canopy_water')

contains

   !---~---
   !   1. One cohort of LAI 2 and SAI 0.5 under 0.1 mm/s of rain for 10 minutes, its surface water holding
   ! 0.1 kg/m2 per unit of leaf and of wood area (0.25 kg/m2 in all), the interception fraction's
   ! extinction 0.5 per unit of each and scale 1; liquid at 290 K, no wind.
   !---~---
   subroutine test_interception()
      type(precip_stream_t) :: above, below
      real(wp) :: w(2), ch(2), cp(2), ul(2), cap(2), tr, h, sw, fc, ein, bal, dt
      print '(a)', 'test_interception:'
      dt    = 600.0_wp
      above = precip_stream_t(rain=1.0e-4_wp, rain_h=internal_energy_liquid(290.0_wp))
      !--- Dry canopy fills below capacity: no drip, exact balance.
      w = 0.0_wp
      call one_cohort(above, w, [1.0_wp, 1.0_wp], 290.0_wp, 0.0_wp, dt, below, ch, tr, cp, h, ul, cap, sw, fc, ein)
      bal = below%rain + sum(ch)                          ! throughfall + storage rate
      call check('interception water balance', bal, above%rain, 1.0e-12_wp)
      call check('no drip below capacity', below%rain,                                                        &
                 above%rain * exp(-0.5_wp * 2.5_wp), 1.0e-16_wp)
      call check_true('leaf_water within capacity', sum(w + ch * dt) <= 0.25_wp + 1.0e-12_wp, sum(w + ch * dt))
      !--- Leaves and wood each at their own extinction: 0.75 per unit of leaf area, 0.25 of wood.
      call one_cohort(above, w, [1.0_wp, 1.0_wp], 290.0_wp, 0.0_wp, dt, below, ch, tr, cp, h, ul, cap, sw, fc, ein, &
                      k_int=[0.75_wp, 0.25_wp])
      call check('each tissue at its own extinction', below%rain,                                             &
                 above%rain * exp(-(0.75_wp * 2.0_wp + 0.25_wp * 0.5_wp)), 1.0e-16_wp)
      !--- Saturated canopy overflows: drip appears, storage capped.
      w = [0.2_wp, 0.05_wp]                               ! = 0.1*LAI + 0.1*SAI (full)
      call one_cohort(above, w, [1.0_wp, 1.0_wp], 290.0_wp, 0.0_wp, dt, below, ch, tr, cp, h, ul, cap, sw, fc, ein)
      call check('drip when full', below%rain, above%rain, 1.0e-16_wp)
      call check_true('capacity respected', sum(w + ch * dt) <= 0.25_wp + 1.0e-12_wp, sum(w + ch * dt))
      call check_true('sigma_w saturates to 1', abs(sw - 1.0_wp) < 1.0e-9_wp, sw)
      !---~---
      !   Surface water already ABOVE capacity (leaf area lost while full) drips the excess:
      ! storage capped, and throughfall + storage change = rain -- nothing discarded.
      !---~---
      w = [0.25_wp, 0.05_wp]                              ! capacity is 0.25: 0.05 too much
      call one_cohort(above, w, [1.0_wp, 1.0_wp], 290.0_wp, 0.0_wp, dt, below, ch, tr, cp, h, ul, cap, sw, fc, ein)
      call check_true('over capacity: storage capped', sum(w + ch * dt) <= 0.25_wp + 1.0e-12_wp, sum(w + ch * dt))
      bal = below%rain + sum(ch)
      call check('over capacity: the excess drips, the water balance holds', bal, above%rain, 1.0e-12_wp)
   end subroutine test_interception

   !---~---
   !   1b. The same cohort, its frozen capacities 6 kg/m2 per unit of leaf and of wood area (15 kg/m2
   ! in all), under 0.1 mm/s of snow at 263 K, its surface water ice at 263 K; the wind, when it
   ! blows, unloads it over a run of 1.56e5 m; the cover's powers 2/3 for liquid and 0.15 for ice.
   !---~---
   subroutine test_crown_snow()
      type(precip_stream_t) :: snow, rain, mixed, below
      real(wp) :: w(2), ch(2), cp(2), ul(2), cap(2), tr, h, sw, fc, ein, dt, f_pi, e_in, e_out, wind
      integer(ik) :: k
      print '(a)', 'test_crown_snow:'
      dt   = 600.0_wp
      f_pi = 1.0_wp - exp(-0.5_wp * 2.5_wp)
      snow = precip_stream_t(snow=1.0e-4_wp, snow_h=internal_energy_ice(263.0_wp))
      rain = precip_stream_t(rain=1.0e-4_wp, rain_h=internal_energy_liquid(263.0_wp))
      !--- One law for rain and snow: a dry cold cohort catches the same share of each.
      w = 0.0_wp
      call one_cohort(snow, w, [0.0_wp, 0.0_wp], 263.0_wp, 0.0_wp, dt, below, ch, tr, cp, h, ul, cap, sw, fc, ein)
      call check('snow: caught at the capture law''s share', sum(cp), f_pi * snow%snow, 1.0e-16_wp)
      call check('snow: the rest passes as snow', below%snow, (1.0_wp - f_pi) * snow%snow, 1.0e-16_wp)
      call check('snow: its capacity is the frozen one', sum(cap), 6.0_wp * 2.5_wp, 1.0e-12_wp)
      call check('snow: its cover takes ice''s power, all frozen', fc,                                          &
                 (f_pi * snow%snow * dt / 15.0_wp) ** 0.15_wp, 1.0e-12_wp)
      call one_cohort(rain, w, [0.0_wp, 0.0_wp], 263.0_wp, 0.0_wp, dt, below, ch, tr, cp, h, ul, cap, sw, fc, ein)
      call check('rain: the same share', sum(cp), f_pi * rain%rain, 1.0e-16_wp)
      call check('rain on a dry cold cohort: the liquid capacity', sum(cap), 0.25_wp, 1.0e-12_wp)
      !--- The wind unloads the ice at u / L.
      w    = [4.0_wp, 1.0_wp]
      wind = 5.0_wp
      call one_cohort(precip_stream_t(), w, [0.0_wp, 0.0_wp], 263.0_wp, wind, dt, below, ch, tr, cp, h, ul, cap, &
                      sw, fc, ein)
      call check('wind: the ice it unloads', sum(ul), 5.0_wp * (1.0_wp - exp(-wind * dt / 1.56e5_wp)) / dt,       &
                 1.0e-15_wp)
      call check('wind: as snow below', below%snow, sum(ul), 1.0e-16_wp)
      call check('wind: at its energy', below%snow_h, internal_energy_ice(263.0_wp), 1.0e-9_wp)
      !--- Ice melted to liquid drips what the liquid capacity cannot hold, as rain.
      w = [4.0_wp, 1.0_wp]
      call one_cohort(precip_stream_t(), w, [1.0_wp, 1.0_wp], t_3ple, 0.0_wp, dt, below, ch, tr, cp, h, ul, cap,  &
                      sw, fc, ein)
      call check('melted: it drips to the liquid capacity', below%rain, (5.0_wp - 0.25_wp) / dt, 1.0e-15_wp)
      call check('melted: as rain', below%snow, 0.0_wp, 0.0_wp)
      !---~---
      !   Rain and snow on a store on its plateau (a third liquid), in wind, one below its capacity,
      ! which catches, and one above it, which drips: the water and the energy that arrive pass, or
      ! stay in the store, or it takes.
      !---~---
      mixed = precip_stream_t(rain=4.0e-5_wp, snow=6.0e-5_wp, rain_h=internal_energy_liquid(274.0_wp),           &
                              snow_h=internal_energy_ice(t_3ple))
      e_in  = mixed%rain * mixed%rain_h + mixed%snow * mixed%snow_h
      do k = 1_ik, 2_ik
         w = merge([1.0_wp, 0.5_wp], [3.0_wp, 9.0_wp], k == 1_ik)
         call one_cohort(mixed, w, [1.0_wp, 1.0_wp] / 3.0_wp, t_3ple, 5.0_wp, dt, below, ch, tr, cp, h, ul, cap,  &
                         sw, fc, ein)
         call check('mixed: the water balance holds', below%rain + below%snow + sum(ch), mixed%rain + mixed%snow,  &
                    1.0e-15_wp)
         e_out = below%rain * below%rain_h + below%snow * below%snow_h
         call check('mixed: the energy balance holds', e_out + ein, e_in, 1.0e-10_wp * e_in)
         if (k == 1_ik) call check('mixed: it catches the capture law''s share', sum(cp),                         &
                                   f_pi * (mixed%rain + mixed%snow), 1.0e-16_wp)
         if (k == 2_ik) call check_true('mixed: it drips and unloads', below%rain > mixed%rain .and. sum(ul) > 0.0_wp, &
                                        sum(ul))
      end do
   end subroutine test_crown_snow

   !---~---
   !   1c. Two cohorts, the first (tall) of LAI 2 and SAI 0.5 at extinctions 0.5 and 0.5 with capacities
   ! of 0.1 kg/m2 per unit of area for liquid and for ice, the second of LAI 3 and SAI 0.2 at 0.7 and
   ! 0.3 with capacities of 0.2 for liquid and 8 for ice; a mix of rain at 290 K and snow at 268 K falls on them for 10
   ! minutes, in wind. Run twice: both cohorts dry, and the first over its capacity, its water at
   ! 280 K dripping. Each cohort's results are what intercept_cohort gives it on the stream the
   ! cohort above passes, and over the canopy the rain and snow in are what the stores change by
   ! and what reaches the ground, in water and in enthalpy.
   !---~---
   subroutine test_cascade()
      integer(ik), parameter :: N = 2_ik
      real(wp), parameter :: DT = 600.0_wp, WIND = 3.0_wp
      type(canopy_water_law_t), parameter :: LAW = canopy_water_law_t(alpha_pi=1.0_wp, cover_liq=2.0_wp / 3.0_wp,   &
                                                                       cover_ice=0.15_wp, unload_length=1.56e5_wp)
      type(canopy_water_out_t) :: out
      type(precip_stream_t)    :: top, through, mid, end_of
      real(wp) :: leaf_w(N), wood_w(N), leaf_fliq(N), wood_fliq(N), leaf_t(N), wood_t(N)
      real(wp) :: lai(N), wai(N), kl(N), kw(N), ml(N), mw(N), mil(N), miw(N)
      real(wp) :: change(2), transfer, capture(2), capture_h, unload(2), cap(2), sigma, fcov, ein, ein_sum
      real(wp) :: e_in, e_out, stored, w_in, w_out
      integer(ik) :: scenario
      character(len=:), allocatable :: tag
      print '(a)', 'test_cascade:'
      lai = [2.0_wp, 3.0_wp]
      wai = [0.5_wp, 0.2_wp]
      kl  = [0.5_wp, 0.7_wp]
      kw  = [0.5_wp, 0.3_wp]
      ml  = [0.1_wp, 0.2_wp]
      mw  = [0.1_wp, 0.2_wp]
      mil = [0.1_wp, 8.0_wp]     ! the first cohort's ice holds no more than its liquid, so snow cannot lift its capacity
      miw = [0.1_wp, 8.0_wp]
      top = precip_stream_t(rain=1.0e-4_wp, snow=5.0e-5_wp, rain_h=internal_energy_liquid(290.0_wp),             &
                            snow_h=internal_energy_ice(268.0_wp))
      leaf_fliq = 1.0_wp
      wood_fliq = 1.0_wp
      leaf_t = [280.0_wp, 285.0_wp]
      wood_t = leaf_t
      do scenario = 1_ik, 2_ik
         if (scenario == 1_ik) then
            tag = 'both dry: '
         else
            tag = 'the first over capacity: '
         end if
         leaf_w = 0.0_wp
         wood_w = 0.0_wp
         if (scenario == 2_ik) then
            leaf_w(1) = 0.3_wp    ! the first holds 0.3 + 0.05 against a capacity of 0.25
            wood_w(1) = 0.05_wp
         end if
         call alloc_canopy_water_out(out, N)
         call canopy_interception(N, top, leaf_w, wood_w, leaf_fliq, wood_fliq, leaf_t, wood_t, lai, wai, kl, kw, ml, mw, &
                                  mil, miw, LAW, WIND, DT, out, through)
         !--- Cohort by cohort, the second on what the first lets pass.
         call intercept_cohort(top, [leaf_w(1), wood_w(1)], [1.0_wp, 1.0_wp], [leaf_t(1), wood_t(1)], [lai(1), wai(1)],  &
                               [kl(1), kw(1)], [ml(1), mw(1)], [mil(1), miw(1)], LAW, WIND, DT, mid, change, transfer,    &
                               capture, capture_h, unload, cap, sigma, fcov, ein)
         call check(tag//'the first cohort leaf change is intercept_cohort''s', out%intercept_leaf(1), change(1), 0.0_wp)
         call check(tag//'the first cohort wood change is intercept_cohort''s', out%intercept_wood(1), change(2), 0.0_wp)
         call check(tag//'the first cohort catch is intercept_cohort''s', out%capture_leaf(1) + out%capture_wood(1),     &
                    sum(capture), 0.0_wp)
         ein_sum = ein
         call intercept_cohort(mid, [leaf_w(2), wood_w(2)], [1.0_wp, 1.0_wp], [leaf_t(2), wood_t(2)], [lai(2), wai(2)],   &
                               [kl(2), kw(2)], [ml(2), mw(2)], [mil(2), miw(2)], LAW, WIND, DT, end_of, change, transfer, &
                               capture, capture_h, unload, cap, sigma, fcov, ein)
         ein_sum = ein_sum + ein
         call check(tag//'the second cohort leaf change is intercept_cohort''s on the first''s throughfall and drip',    &
                    out%intercept_leaf(2), change(1), 0.0_wp)
         call check(tag//'the second cohort wood change is intercept_cohort''s on the first''s throughfall and drip',    &
                    out%intercept_wood(2), change(2), 0.0_wp)
         call check(tag//'the second cohort capacity is its own', out%cap_leaf(2), cap(1), 0.0_wp)
         call check(tag//'what reaches the ground is what the shorter cohort passes: rain', through%rain, end_of%rain,   &
                    0.0_wp)
         call check(tag//'what reaches the ground is what the shorter cohort passes: snow', through%snow, end_of%snow,   &
                    0.0_wp)
         call check(tag//'the enthalpy the stores took is the two cohorts''', out%enth_in, ein_sum,                      &
                    1.0e-12_wp * abs(ein_sum))
         !--- The second cohort's share of the catch is its own law's on what the first passed.
         call check(tag//'the second cohort catches its own share of what reaches it (rain and snow alike)',             &
                    (out%capture_leaf(2) + out%capture_wood(2)) / (mid%rain + mid%snow),                                  &
                    1.0_wp - exp(-(kl(2) * lai(2) + kw(2) * wai(2))), 1.0e-9_wp)
         !--- The balances over the canopy.
         stored = sum(out%intercept_leaf(1:N) + out%intercept_wood(1:N))
         w_in   = top%rain + top%snow
         w_out  = through%rain + through%snow
         call check(tag//'water: rain in = intercepted + reaching the ground', w_in, w_out + stored, 1.0e-15_wp)
         e_in  = top%rain * top%rain_h + top%snow * top%snow_h
         e_out = through%rain * through%rain_h + through%snow * through%snow_h
         call check(tag//'enthalpy: what arrives = what reaches the ground + what the stores took', e_in,                &
                    e_out + out%enth_in, 1.0e-10_wp * e_in)
         if (scenario == 1_ik) then
            call check_true(tag//'a dry first cohort drips nothing: what it passes is at the rain''s and snow''s enthalpy', &
                            mid%rain_h == top%rain_h .and. mid%snow_h == top%snow_h, mid%rain_h - top%rain_h)
         else
            call check_true(tag//'the first cohort drip cools the rain it passes (its water is at 280 K)',                 &
                            mid%rain_h < top%rain_h, mid%rain_h - top%rain_h)
         end if
      end do
   end subroutine test_cascade

   !---~---
   !   1d. Two cohorts' leaves and wood, each at a conductance of 2 m/s, evaporating at the rates the
   ! step starts with over 100 s. The first cohort's leaf holds 0.01 kg/m2 and catches 5e-5 kg/m2/s
   ! (0.015 in all) against a rate that drains 0.02, so its conductance is scaled by 0.75; its wood
   ! holds 0.5, more than it drains: unchanged. The second's leaf is dew (a rate below zero):
   ! unchanged; its wood holds 0.01 and loses 1e-4 kg/m2/s to drip and unloading, which leaves
   ! nothing: conductance 0.
   !---~---
   subroutine test_evaporation_limit()
      integer(ik), parameter :: N = 2_ik
      real(wp), parameter :: DT = 100.0_wp
      type(canopy_water_out_t) :: veg
      print '(a)', 'test_evaporation_limit:'
      call alloc_canopy_water_out(veg, N)
      veg%g_surf_leaf = 2.0_wp
      veg%g_surf_wood = 2.0_wp
      veg%intercept_leaf = [5.0e-5_wp, 0.0_wp]
      veg%intercept_wood = [0.0_wp, -1.0e-4_wp]
      call limit_surface_evaporation(N, DT, [0.01_wp, 0.2_wp], [0.5_wp, 0.01_wp], [2.0e-4_wp, -1.0e-5_wp],               &
                                     [2.0e-4_wp, 2.0e-4_wp], veg)
      call check('evaporation above what the surface holds and catches: the conductance is scaled to it',               &
                 veg%g_surf_leaf(1), 2.0_wp * 0.015_wp / 0.02_wp, 1.0e-14_wp)
      call check('evaporation below what the surface holds: the conductance is unchanged', veg%g_surf_wood(1), 2.0_wp,   &
                 0.0_wp)
      call check('dew is left alone', veg%g_surf_leaf(2), 2.0_wp, 0.0_wp)
      call check('water the store lets go is not also evaporated: nothing left, no evaporation', veg%g_surf_wood(2),      &
                 0.0_wp, 0.0_wp)
      !--- The scaled conductance holds the step's evaporation to the water there.
      call check('the scaled evaporation over the step is what the surface holds and catches',                            &
                 veg%g_surf_leaf(1) / 2.0_wp * 2.0e-4_wp * DT, 0.015_wp, 1.0e-14_wp)
      !--- A surface that evaporates nothing keeps its conductance whatever it holds.
      call alloc_canopy_water_out(veg, N)
      veg%g_surf_leaf = 3.0_wp
      veg%g_surf_wood = 3.0_wp
      call limit_surface_evaporation(N, DT, [0.0_wp, 0.0_wp], [0.0_wp, 0.0_wp], [0.0_wp, 0.0_wp], [0.0_wp, 0.0_wp], veg)
      call check_true('no evaporation, no scaling', all(veg%g_surf_leaf == 3.0_wp) .and. all(veg%g_surf_wood == 3.0_wp),    &
                      veg%g_surf_leaf(1))
   end subroutine test_evaporation_limit

   !---~---
   !   1e. Two cohorts: the first's leaf holds 0.30 kg/m2 against a capacity of 0.25 (0.05 over) and its
   ! wood 0.02 against 0.05 (within); the second's leaf is 2e-4 below zero (the step's evaporation
   ! overdrew it) and its wood 0.5 against 0.3 (0.2 over). The totals are added to what they hold on
   ! entry; the clamp returns the overflow and the deficit and the net enthalpy at each surface's
   ! starting energy, and the store plus the overflow less the deficit is the water it had.
   !---~---
   subroutine test_clamp()
      integer(ik), parameter :: N = 2_ik
      real(wp) :: leaf(N), wood(N), leaf0(N), wood0(N), cap_l(N), cap_w(N), u_l(N), u_w(N)
      real(wp) :: over, deficit, enth, over0, deficit0, enth0, enth_expect
      print '(a)', 'test_clamp:'
      leaf0 = [0.30_wp, -2.0e-4_wp]
      wood0 = [0.02_wp, 0.5_wp]
      cap_l = [0.25_wp, 0.4_wp]
      cap_w = [0.05_wp, 0.3_wp]
      u_l   = [3.0e5_wp, 2.0e5_wp]     ! [J/kg]
      u_w   = [3.5e5_wp, -1.0e5_wp]
      leaf = leaf0
      wood = wood0
      over0 = 0.01_wp
      deficit0 = 0.002_wp
      enth0 = 100.0_wp
      over = over0
      deficit = deficit0
      enth = enth0
      call clamp_surface_water(leaf, wood, cap_l, cap_w, u_l, u_w, N, over, deficit, enth)
      call check('the leaf over its capacity is cut to it', leaf(1), cap_l(1), 0.0_wp)
      call check('the wood within its capacity is untouched', wood(1), wood0(1), 0.0_wp)
      call check('the leaf below zero is brought to zero', leaf(2), 0.0_wp, 0.0_wp)
      call check('the wood over its capacity is cut to it', wood(2), cap_w(2), 0.0_wp)
      call check('the overflow is the excess over the capacities, added to what it was', over - over0,                  &
                 (leaf0(1) - cap_l(1)) + (wood0(2) - cap_w(2)), 1.0e-15_wp)
      call check('the deficit is the shortfall below zero, added to what it was', deficit - deficit0, 2.0e-4_wp, 1.0e-15_wp)
      call check('the store and the overflow less the deficit are the water before',                                      &
                 sum(leaf + wood) + (over - over0) - (deficit - deficit0), sum(leaf0 + wood0), 1.0e-15_wp)
      enth_expect = (leaf0(1) - cap_l(1)) * u_l(1) + (wood0(2) - cap_w(2)) * u_w(2) - 2.0e-4_wp * u_l(2)
      call check('the net enthalpy is the overflow less the deficit at each surface''s energy', enth - enth0, enth_expect, &
                 1.0e-10_wp * abs(enth_expect))
      !--- Within the capacities nothing is cut and nothing is added.
      leaf = [0.1_wp, 0.2_wp]
      wood = [0.03_wp, 0.1_wp]
      over = 0.0_wp
      deficit = 0.0_wp
      enth = 0.0_wp
      call clamp_surface_water(leaf, wood, cap_l, cap_w, u_l, u_w, N, over, deficit, enth)
      call check_true('within the capacities: no overflow, no deficit, no enthalpy', over == 0.0_wp .and. deficit == 0.0_wp &
                      .and. enth == 0.0_wp .and. leaf(1) == 0.1_wp .and. wood(2) == 0.1_wp, over)
   end subroutine test_clamp

   !---~---
   !   intercept_cohort for the test cohort: LAI 2, SAI 0.5; leaf and wood at one temperature, each
   ! at an extinction of 0.5 unless k_int gives theirs.
   !---~---
   subroutine one_cohort(above, w, fliq, temp, wind, dt, below, change, transfer, capture, capture_h, unload, cap, &
                         sigma, frozen_cover, enth_in, k_int)
      type(precip_stream_t), intent(in)  :: above
      real(wp),              intent(in)  :: w(2), fliq(2), temp, wind, dt
      type(precip_stream_t), intent(out) :: below
      real(wp),              intent(out) :: change(2), transfer, capture(2), capture_h, unload(2), cap(2), sigma
      real(wp),              intent(out) :: frozen_cover, enth_in
      real(wp), optional,    intent(in)  :: k_int(2)
      real(wp) :: k(2)
      k = 0.5_wp
      if (present(k_int)) k = k_int
      call intercept_cohort(above, w, fliq, [temp, temp], [2.0_wp, 0.5_wp], k, [0.1_wp, 0.1_wp], [6.0_wp, 6.0_wp],   &
                            canopy_water_law_t(alpha_pi=1.0_wp, cover_liq=2.0_wp / 3.0_wp, cover_ice=0.15_wp,      &
                                               unload_length=1.56e5_wp),                                           &
                            wind, dt, below, change, transfer, capture, capture_h, unload, cap, sigma, frozen_cover, &
                            enth_in)
   end subroutine one_cohort

   !---~---
   !   2. A tree (0.3 plants per m2) and two mosses (5000 shoots per m2, their cells holding 1e-4 kg
   ! of water per shoot at saturation). The first moss's cells hold 0.3 kg/m2, 0.2 short of full,
   ! under 0.5 kg/m2 of surface water; the second's 0.1, 0.4 short, under 0.3.
   !---~---
   subroutine test_moss_uptake()
      integer(ik), parameter :: N = 3_ik
      logical  :: absorbs(N)
      real(wp) :: nplant(N), cells_sat(N), cells(N), surf(N), water0(N), fliq(N)
      integer(ik) :: i
      print '(a)', 'test_moss_uptake:'
      absorbs   = [.false., .true., .true.]
      nplant    = [0.3_wp, 5000.0_wp, 5000.0_wp]
      cells_sat = [1.0_wp, 1.0e-4_wp, 1.0e-4_wp]
      cells     = [0.5_wp, 0.6e-4_wp, 0.2e-4_wp]
      surf      = [0.2_wp, 0.5_wp, 0.3_wp]
      water0    = cells * nplant + surf
      fliq      = 1.0_wp
      call absorb_surface_water(N, absorbs, nplant, cells_sat, cells, surf, fliq)
      call check('tree: it keeps the water on its leaves', surf(1), 0.2_wp, 0.0_wp)
      call check('tree: and its cells theirs', cells(1), 0.5_wp, 0.0_wp)
      call check('moss 1: its cells fill to saturation', cells(2), cells_sat(2), 1.0e-18_wp)
      call check('moss 1: the rest stays on its leaves', surf(2), 0.3_wp, 1.0e-14_wp)
      call check('moss 2: it takes all the water on its leaves', surf(3), 0.0_wp, 0.0_wp)
      call check('moss 2: into its cells', cells(3) * nplant(3), 0.4_wp, 1.0e-14_wp)
      do i = 1_ik, N
         call check('each keeps its water', cells(i) * nplant(i) + surf(i), water0(i), 1.0e-14_wp)
      end do
      !--- Moss 2 again, its 0.3 kg/m2 a third liquid: its cells take the 0.1 of liquid, the ice stays.
      cells(3) = 0.2e-4_wp
      surf(3)  = 0.3_wp
      fliq(3)  = 1.0_wp / 3.0_wp
      call absorb_surface_water(N, absorbs, nplant, cells_sat, cells, surf, fliq)
      call check('frozen moss: its cells take only the liquid', cells(3) * nplant(3), 0.2_wp, 1.0e-14_wp)
      call check('frozen moss: the ice stays on its leaves', surf(3), 0.2_wp, 1.0e-14_wp)
      call check('frozen moss: all of it ice', fliq(3), 0.0_wp, 1.0e-14_wp)
   end subroutine test_moss_uptake

end program test_canopy_water
