! SPDX-License-Identifier: Apache-2.0
!---~---
!   test_canopy_water -- the canopy's surface water (ed_canopy_water;
! docs/science/vegetation_energy_dynamics.md, "The canopy's surface water").
!   1. INTERCEPTION (intercept_canopy_layer): a dry canopy fills below its capacity with
!      no drip and an exact water balance; a full one drips, holds its capacity and is
!      wholly wet; surface water above its capacity, as leaves fall from under it, drips the
!      excess, and throughfall plus the change in storage is still the rain.
!   2. A MOSS'S UPTAKE (absorb_surface_water): a tree keeps the water on its leaves; a moss with
!      room for part of it fills its store to saturation and keeps the rest on its leaves, and one
!      with room for all takes all; each keeps its water and its energy, its leaves their
!      temperature, and its store takes the mix's.
!---~---
program test_canopy_water
   use ed_test_assert,    only : check, check_true, test_report
   use ed_kinds,          only : wp, ik
   use ed_canopy_water,   only : intercept_canopy_layer, absorb_surface_water
   use ed_therm_lib,      only : tissue_temp_to_energy, tissue_energy_to_temp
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
                                  tf, dr, sw)
      bal = tf + lw / dt                                ! throughfall + storage rate
      call check('interception water balance', bal, rain, 1.0e-12_wp)
      call check_true('no drip below capacity', dr < 1.0e-30_wp, dr)
      call check_true('leaf_water within capacity', lw <= 0.1_wp * 2.5_wp + 1.0e-12_wp, lw)
      !--- Saturated canopy overflows: drip appears, storage capped.
      lw = 0.25_wp                                       ! = 0.1*LAI + 0.1*SAI (full)
      call intercept_canopy_layer(lw, rain, 2.0_wp, 0.5_wp, dt, 0.1_wp, 0.1_wp, 0.5_wp, 1.0_wp,        &
                                  tf, dr, sw)
      call check_true('drip when full', dr > 0.0_wp, dr)
      call check_true('capacity respected', lw <= 0.25_wp + 1.0e-12_wp, lw)
      call check_true('sigma_w saturates to 1', abs(sw - 1.0_wp) < 1.0e-9_wp, sw)
      !---~---
      !   Surface water already ABOVE capacity (leaf area lost while full) drips the excess:
      ! storage capped, and throughfall + storage change = rain -- nothing discarded.
      !---~---
      lw = 0.30_wp                                       ! capacity is 0.25: 0.05 too much
      call intercept_canopy_layer(lw, rain, 2.0_wp, 0.5_wp, dt, 0.1_wp, 0.1_wp, 0.5_wp, 1.0_wp,        &
                                  tf, dr, sw)
      call check_true('over capacity: storage capped', lw <= 0.25_wp + 1.0e-12_wp, lw)
      bal = tf + (lw - 0.30_wp) / dt
      call check('over capacity: the excess drips, the water balance holds', bal, rain, 1.0e-12_wp)
   end subroutine test_interception

   !---~---
   !   2. A tree (0.3 plants per m2) and two mosses (5000 shoots per m2, a store holding 2.5e-4 kg
   ! of water per shoot at saturation, no dry matter of its own), their leaves at 285 K holding
   ! 0.4 kg/m2 in their cells and their stores at 280 K. The first moss's store is 0.75 kg/m2,
   ! 0.5 short of full, under 0.8 kg/m2 of surface water; the second's 0.25, 1.0 short, under 0.6.
   !---~---
   subroutine test_moss_uptake()
      integer(ik), parameter :: N = 3_ik
      real(wp), parameter :: LEAF_DRY = 2000.0_wp, CELLS = 0.4_wp   ! [J/m2/K], [kg/m2]
      logical  :: absorbs(N)
      real(wp) :: nplant(N), store_sat(N), wood_dry(N), wood_surf(N), leaf_temp(N), wood_temp(N), store(N),   &
                  surf(N), leaf_e(N), wood_e(N), water0(N), energy0(N)
      integer(ik) :: i
      print '(a)', 'test_moss_uptake:'
      absorbs   = [.false., .true., .true.]
      nplant    = [0.3_wp, 5000.0_wp, 5000.0_wp]
      store_sat = [1.0_wp, 2.5e-4_wp, 2.5e-4_wp]
      wood_dry  = [1.0e4_wp, 0.0_wp, 0.0_wp]
      wood_surf = 0.0_wp
      leaf_temp = [290.0_wp, 285.0_wp, 285.0_wp]
      wood_temp = [290.0_wp, 280.0_wp, 280.0_wp]
      store     = [0.5_wp, 1.5e-4_wp, 0.5e-4_wp]
      surf      = [0.2_wp, 0.8_wp, 0.6_wp]
      do i = 1_ik, N
         leaf_e(i) = tissue_temp_to_energy(LEAF_DRY, CELLS + surf(i), leaf_temp(i))
         wood_e(i) = tissue_temp_to_energy(wood_dry(i), store(i) * nplant(i), wood_temp(i))
      end do
      water0  = store * nplant + surf
      energy0 = leaf_e + wood_e
      call absorb_surface_water(N, absorbs, nplant, store_sat, wood_dry, wood_surf, leaf_temp, store, surf,  &
                                leaf_e, wood_e, wood_temp)
      call check('tree: it keeps the water on its leaves', surf(1), 0.2_wp, 0.0_wp)
      call check('tree: and its store', store(1), 0.5_wp, 0.0_wp)
      call check('moss 1: its store fills to saturation', store(2), store_sat(2), 1.0e-18_wp)
      call check('moss 1: the rest stays on its leaves', surf(2), 0.3_wp, 1.0e-14_wp)
      call check('moss 2: it takes all the water on its leaves', surf(3), 0.0_wp, 0.0_wp)
      call check('moss 2: into its store', store(3) * nplant(3), 0.85_wp, 1.0e-14_wp)
      do i = 1_ik, N
         call check('each keeps its water', store(i) * nplant(i) + surf(i), water0(i), 1.0e-14_wp)
         call check('each keeps its energy', leaf_e(i) + wood_e(i), energy0(i), 1.0e-9_wp * energy0(i))
         call check('its leaves keep their temperature', tissue_energy_to_temp(leaf_e(i), CELLS + surf(i), LEAF_DRY), &
                    leaf_temp(i), 1.0e-9_wp)
      end do
      call check('moss 1: its store takes the mix''s temperature', wood_temp(2),                               &
                 (280.0_wp * 0.75_wp + 285.0_wp * 0.5_wp) / 1.25_wp, 1.0e-9_wp)
      call check('moss 2: its store takes the mix''s temperature', wood_temp(3),                               &
                 (280.0_wp * 0.25_wp + 285.0_wp * 0.6_wp) / 0.85_wp, 1.0e-9_wp)
   end subroutine test_moss_uptake

end program test_canopy_water
