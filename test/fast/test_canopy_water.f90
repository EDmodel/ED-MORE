! SPDX-License-Identifier: Apache-2.0
!---~---
!   test_canopy_water -- the canopy's surface water (ed_canopy_water;
! docs/science/vegetation_energy_dynamics.md, "The canopy's surface water").
!   1. INTERCEPTION (intercept_canopy_layer): a dry canopy fills below its capacity with
!      no drip and an exact water balance; a full one drips, holds its capacity and is
!      wholly wet; surface water above its capacity, as leaves fall from under it, drips the
!      excess, and throughfall plus the change in storage is still the rain.
!   2. A MOSS'S UPTAKE (absorb_surface_water): a tree keeps the water on its leaves; a moss whose
!      cells have room for part of it fills them to saturation and keeps the rest on its leaves,
!      and one with room for all takes all; each keeps its water. A moss's cells take only the
!      liquid of water partly frozen on its leaves.
!---~---
program test_canopy_water
   use ed_test_assert,    only : check, check_true, test_report
   use ed_kinds,          only : wp, ik
   use ed_canopy_water,   only : intercept_canopy_layer, absorb_surface_water
   implicit none

   call test_interception()
   call test_moss_uptake()

   call test_report('test_canopy_water')

contains

   !---~---
   !   1. One cohort of LAI 2 and SAI 0.5 under 0.1 mm/s of rain for 10 minutes, its surface water holding
   ! 0.1 kg/m2 per unit of leaf and of wood area (0.25 kg/m2 in all), the interception fraction's
   ! extinction 0.5 and scale 1.
   !---~---
   subroutine test_interception()
      real(wp) :: lw, tf, dr, sw, bal, rain, dt
      print '(a)', 'test_interception:'
      dt   = 600.0_wp
      rain = 1.0e-4_wp
      !--- Dry canopy fills below capacity: no drip, exact balance.
      lw = 0.0_wp
      call intercept_canopy_layer(lw, rain, 2.0_wp, 0.5_wp, dt, 0.1_wp, 0.1_wp, 0.5_wp, 1.0_wp,        &
                                  2.0_wp / 3.0_wp, tf, dr, sw)
      bal = tf + lw / dt                                ! throughfall + storage rate
      call check('interception water balance', bal, rain, 1.0e-12_wp)
      call check_true('no drip below capacity', dr < 1.0e-30_wp, dr)
      call check_true('leaf_water within capacity', lw <= 0.1_wp * 2.5_wp + 1.0e-12_wp, lw)
      !--- Saturated canopy overflows: drip appears, storage capped.
      lw = 0.25_wp                                       ! = 0.1*LAI + 0.1*SAI (full)
      call intercept_canopy_layer(lw, rain, 2.0_wp, 0.5_wp, dt, 0.1_wp, 0.1_wp, 0.5_wp, 1.0_wp,        &
                                  2.0_wp / 3.0_wp, tf, dr, sw)
      call check_true('drip when full', dr > 0.0_wp, dr)
      call check_true('capacity respected', lw <= 0.25_wp + 1.0e-12_wp, lw)
      call check_true('sigma_w saturates to 1', abs(sw - 1.0_wp) < 1.0e-9_wp, sw)
      !---~---
      !   Surface water already ABOVE capacity (leaf area lost while full) drips the excess:
      ! storage capped, and throughfall + storage change = rain -- nothing discarded.
      !---~---
      lw = 0.30_wp                                       ! capacity is 0.25: 0.05 too much
      call intercept_canopy_layer(lw, rain, 2.0_wp, 0.5_wp, dt, 0.1_wp, 0.1_wp, 0.5_wp, 1.0_wp,        &
                                  2.0_wp / 3.0_wp, tf, dr, sw)
      call check_true('over capacity: storage capped', lw <= 0.25_wp + 1.0e-12_wp, lw)
      bal = tf + (lw - 0.30_wp) / dt
      call check('over capacity: the excess drips, the water balance holds', bal, rain, 1.0e-12_wp)
   end subroutine test_interception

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
