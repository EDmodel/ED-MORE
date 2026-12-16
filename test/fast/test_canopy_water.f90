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
!   2. A MOSS'S UPTAKE (absorb_surface_water): a tree keeps the water on its leaves; a moss whose
!      cells have room for part of it fills them to saturation and keeps the rest on its leaves,
!      and one with room for all takes all; each keeps its water. A moss's cells take only the
!      liquid of water partly frozen on its leaves.
!---~---
program test_canopy_water
   use ed_test_assert,    only : check, check_true, test_report
   use ed_kinds,          only : wp, ik
   use ed_canopy_water,   only : intercept_cohort, absorb_surface_water, clamp_surface_water, precip_stream_t,   &
                                 canopy_water_law_t
   use ed_constants,      only : t_3ple
   use ed_therm_lib,      only : internal_energy_liquid, internal_energy_ice
   implicit none

   call test_interception()
   call test_crown_snow()
   call test_moss_uptake()
   call test_surface_clamp()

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

   !---~---
   !   3. The clamp (clamp_surface_water) on two cohorts: the first's leaves hold 0.3 kg/m2 above their
   ! capacity of 1 and its wood 0.1 below zero; the second's leaves and wood are inside. The excess
   ! and the shortfall come back apart, the waters at their bounds, and the net enthalpy is the net
   ! water at the specific energy it was held at.
   !---~---
   subroutine test_surface_clamp()
      integer(ik), parameter :: N = 2_ik
      real(wp) :: leaf(N), wood(N), leaf_cap(N), wood_cap(N), u_leaf(N), u_wood(N)
      real(wp) :: overflow, deficit, net_enth
      print '(a)', 'test_surface_clamp:'
      leaf     = [1.3_wp, 0.4_wp]
      wood     = [-0.1_wp, 0.2_wp]
      leaf_cap = 1.0_wp
      wood_cap = 0.5_wp
      u_leaf   = 2.0e5_wp
      u_wood   = 3.0e5_wp
      overflow = 0.0_wp
      deficit  = 0.0_wp
      net_enth = 0.0_wp
      call clamp_surface_water(leaf, wood, leaf_cap, wood_cap, u_leaf, u_wood, N, overflow, deficit, net_enth)
      call check('clamp: the excess above capacity', overflow, 0.3_wp, 1.0e-14_wp)
      call check('clamp: the shortfall below zero', deficit, 0.1_wp, 1.0e-14_wp)
      call check('clamp: the leaves end at their capacity', leaf(1), 1.0_wp, 0.0_wp)
      call check('clamp: the wood ends at zero', wood(1), 0.0_wp, 0.0_wp)
      call check('clamp: water inside the bounds stays', leaf(2) + wood(2), 0.6_wp, 1.0e-14_wp)
      call check('clamp: the net enthalpy, each tissue at its own energy', net_enth,                          &
                 0.3_wp * 2.0e5_wp - 0.1_wp * 3.0e5_wp, 1.0e-8_wp)
   end subroutine test_surface_clamp

end program test_canopy_water
