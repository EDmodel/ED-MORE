! SPDX-License-Identifier: Apache-2.0
!---~---
!   test_ground_surface_lib -- the laws of the ground's surface layers (ed_ground_surface_lib).
!   1. POROUS PHASE (porous_layer_temp, porous_energy_state, porous_layer_energy,
!      porous_energy_at_temp): the all-liquid closed form; energy -> temperature -> energy
!      round-trips on the liquid line, on the freezing curve and on the plateau of water above
!      saturation at t_3ple; the apparent heat capacity against a central difference; started
!      from a nearby temperature, the inversion finds the root it finds from its bracket's top,
!      and a start outside the bracket is ignored.
!   2. POROUS LAYER (porous_layer_depth, porous_layer_capacity, porous_layer_fill,
!      porous_layer_resistance, porous_layer_matter): depth and capacity from the matter; the
!      resistance's dry and saturated limits; a layer only from min_depth.
!   3. WATER LAYER, MASS (water_layer_free_water, surface_layer_total_depth, matrix_depth_update,
!      new_snow_radius, grain_radius_mix, refrozen_grain_radius): a pond is all free water, a
!      layer under its hold has none, one over it the liquid less h/(1-h) of its ice; rain fills the matrix's pores and
!      adds no depth, a pond is as deep as its water; ice that forms fills the pores first, melt
!      shrinks the matrix at its density; new snow's radius is the cold one at and below its
!      ramp's start, the warm one from the freezing point, linear between; a mix keeps the two
!      ices' surface, a share of ice without grains taking no part; ice that freezes in a layer
!      mixes in at the refrozen radius, and melt leaves the grains.
!   4. WATER LAYER, SURFACE (water_layer_cover, water_layer_albedo, water_layer_resistance): the
!      cover of 1 and 10 cm at 250 kg/m3, and of 1 and 5 cm of ponded water; the albedo snow's
!      where the matrix is porous, ice's where it is closed, linear between, and open water's for
!      a pond; the resistance of the matrix and of the water standing above it.
!   5. A FILM ON A POROUS LAYER (film_on_porous_layer): the two at one temperature, their energy
!      shared exactly: below t_3ple the film is ice and the layer on its freezing curve, above it
!      both liquid, between them both at t_3ple, the film melting first.
!   6. COVERS AND EXPOSED SHARES (porous_layer_cover, exposed_shares): a porous layer's cover is
!      one less the gap fraction of its pieces' area index, none without matter, rising at the
!      slope clumping x area_per_mass, less where clumped; the exposed shares are the random
!      overlap's first contacts and, with the bare soil's, sum to the gap above them.
!   7. THE BARE SOIL'S ALBEDO (soil_surface_albedo): saturated when wet, brighter as the top layer
!      dries, never past the dry albedo.
!---~---
program test_ground_surface_lib
   use ed_test_assert,        only : check_true, check_close, test_report
   use ed_kinds,              only : wp, ik
   use ed_constants,          only : rho_h2o, rho_ice, t_3ple, cp_liq, cp_ice, tsupercool_liq, k_water, t_kelvin
   use ed_soil_hydr_lib,      only : soil_layer_curve_t, build_soil_layer_curve, SOIL_RETENTION_VG,            &
                                     soil_liquid_capacity
   use ed_ground_surface_lib, only : porous_layer_temp, porous_energy_state, porous_layer_energy,               &
                                     porous_energy_at_temp, porous_layer_depth, porous_layer_capacity,           &
                                     porous_layer_fill, porous_layer_resistance, porous_layer_matter,            &
                                     water_layer_free_water, surface_layer_total_depth, matrix_depth_update,     &
                                     new_snow_radius, grain_radius_mix, refrozen_grain_radius,                   &
                                     water_layer_cover, water_layer_albedo, water_layer_optics_shares,           &
                                     snow_matrix_conductivity,                                                   &
                                     water_layer_resistance, film_on_porous_layer, porous_layer_cover,           &
                                     exposed_shares, soil_surface_albedo
   use ed_therm_lib,          only : internal_energy_liquid
   implicit none

   call test_porous_phase()
   call test_porous_layer()
   call test_water_layer_mass()
   call test_water_layer_surface()
   call test_film_on_porous_layer()
   call test_covers()
   call test_soil_albedo()

   call test_report('test_ground_surface_lib')

contains

   !--- 1. The porous medium's phase.
   subroutine test_porous_phase()
      type(soil_layer_curve_t) :: c
      real(wp), parameter :: CDRY = 1.2e6_wp, THETA = 0.35_wp
      real(wp) :: temps(4), e, t, fl, de, e_lo, e_hi, fl2, liq, dliq, wmass, h, t_near, fl_near, de_near
      integer  :: i
      call build_soil_layer_curve(SOIL_RETENTION_VG, 0.4314_wp, 0.0981_wp, 0.7607_wp, 1.3554_wp, 4.54e-6_wp,   &
                                  0.05_wp, c)
      wmass = THETA * rho_h2o
      !--- The liquid line in closed form.
      e = porous_layer_energy(290.0_wp, THETA, CDRY, c)
      call porous_layer_temp(e, THETA, CDRY, c, t, fl)
      call check_close('the all-liquid line in closed form', t,                                             &
                       (e + wmass * cp_liq * tsupercool_liq) / (CDRY + wmass * cp_liq), 1.0e-9_wp)
      call check_close('all liquid above t_3ple', fl, 1.0_wp, 0.0_wp)
      !--- Round trips on both sides of the freezing point, the freezing curve's liquid below it.
      temps = [295.0_wp, t_3ple, 272.0_wp, 260.0_wp]
      do i = 1, size(temps)
         e = porous_layer_energy(temps(i), THETA, CDRY, c)
         call porous_energy_state(e, THETA, CDRY, c, t, fl, de)
         call check_close('energy -> temperature round-trips', t, temps(i), 1.0e-7_wp)
         call porous_energy_state(e, THETA, CDRY, c, t_near, fl_near, de_near, first_temp=temps(i) - 0.3_wp)
         call check_close('from a nearby start, the same temperature', t_near, t, 1.0e-9_wp)
         call check_close('and liquid fraction', fl_near, fl, 1.0e-9_wp)
         call check_close('and apparent heat capacity', de_near, de, 1.0e-9_wp * de)
         call porous_energy_state(e, THETA, CDRY, c, t_near, fl_near, de_near, first_temp=t_3ple + 5.0_wp)
         call check_close('a start outside the bracket is ignored', t_near, t, 0.0_wp)
         if (temps(i) < t_3ple) then
            call soil_liquid_capacity(c, temps(i), liq, dliq)
            call check_close('below freezing the curve holds the liquid', fl * THETA, min(liq, THETA), 1.0e-9_wp)
         end if
      end do
      !--- Water above saturation freezes on a plateau at t_3ple.
      call porous_energy_at_temp(t_3ple, 0.5_wp, CDRY, c, e_lo, de, fl2)
      e_hi = porous_layer_energy(t_3ple + 1.0e-6_wp, 0.5_wp, CDRY, c)
      call porous_layer_temp(0.5_wp * (e_lo + e_hi), 0.5_wp, CDRY, c, t, fl)
      call check_close('water beyond saturation freezes at t_3ple', t, t_3ple, 1.0e-9_wp)
      call check_true('and is part liquid there', fl > fl2 .and. fl < 1.0_wp, fl)
      !--- The apparent heat capacity against a central difference on the freezing curve.
      h = 1.0e-4_wp
      call porous_energy_at_temp(265.0_wp, THETA, CDRY, c, e, de, fl)
      call check_close('the apparent heat capacity is dE/dT', de,                                           &
                       (porous_layer_energy(265.0_wp + h, THETA, CDRY, c)                                    &
                        - porous_layer_energy(265.0_wp - h, THETA, CDRY, c)) / (2.0_wp * h), 1.0e-4_wp * de)
   end subroutine test_porous_phase

   !--- 2. A porous layer: litter at 45 kg/m3, theta_sat 0.98, k 0.10 dry and 0.1294 saturated.
   subroutine test_porous_layer()
      real(wp), parameter :: RHO_B = 45.0_wp, THETA_SAT = 0.98_wp, K_DRY = 0.10_wp, K_WET = 0.1294_wp
      real(wp), parameter :: MIN_DEPTH = 1.0e-4_wp
      real(wp) :: matter, depth, cap
      matter = 0.9_wp                                              ! 2 cm of litter
      depth  = porous_layer_depth(matter, RHO_B)
      cap    = porous_layer_capacity(matter, RHO_B, THETA_SAT)
      call check_close('depth is matter over bulk density', depth, 0.02_wp, 1.0e-15_wp)
      call check_close('capacity is theta_sat over the depth', cap, THETA_SAT * rho_h2o * 0.02_wp, 1.0e-12_wp)
      call check_close('fill is the share of the capacity', porous_layer_fill(0.5_wp * cap, cap), 0.5_wp, 1.0e-15_wp)
      call check_close('fill stops at saturation', porous_layer_fill(2.0_wp * cap, cap), 1.0_wp, 0.0_wp)
      call check_close('a dry layer conducts at k_dry', porous_layer_resistance(depth, 0.0_wp, K_DRY, K_WET),     &
                       depth / K_DRY, 1.0e-15_wp)
      call check_close('a saturated one at k_wet', porous_layer_resistance(depth, 1.0_wp, K_DRY, K_WET),          &
                       depth / K_WET, 1.0e-15_wp)
      call check_close('below min_depth no layer', porous_layer_matter(0.5_wp * MIN_DEPTH * RHO_B, RHO_B,         &
                       MIN_DEPTH), 0.0_wp, 0.0_wp)
      call check_close('from min_depth all of it', porous_layer_matter(MIN_DEPTH * RHO_B, RHO_B, MIN_DEPTH),      &
                       MIN_DEPTH * RHO_B, 0.0_wp)
   end subroutine test_porous_layer

   !--- 3. The water layer's mass: holding at LEAF-3's 1:9, the matrix at fresh snow's 250 kg/m3.
   subroutine test_water_layer_mass()
      real(wp), parameter :: H = 0.1_wp
      real(wp), parameter :: R_COLD = 50.0e-6_wp, R_WARM = 200.0e-6_wp, T_COLD = t_kelvin - 30.0_wp
      real(wp) :: w, ice, liq
      w = 2.0_wp
      call check_close('a pond is all free water', water_layer_free_water(w, 1.0_wp, H), w, 1.0e-15_wp)
      call check_close('a layer under its hold has none', water_layer_free_water(w, 0.05_wp, H), 0.0_wp, 0.0_wp)
      w   = 10.0_wp
      liq = 3.0_wp
      ice = w - liq
      call check_close('over the hold: the liquid less h/(1-h) of the ice', water_layer_free_water(w, liq / w, H), &
                       liq - H / (1.0_wp - H) * ice, 1.0e-12_wp)
      !--- Depth: 100 kg/m2 of snow is a 0.4 m matrix.
      call check_close('rain fills the pores and adds no depth', surface_layer_total_depth(0.4_wp, 100.0_wp, 10.0_wp),     &
                       0.4_wp, 0.0_wp)
      call check_close('a pond is as deep as its water', surface_layer_total_depth(0.0_wp, 0.0_wp, 50.0_wp), 0.05_wp,      &
                       1.0e-15_wp)
      call check_close('ice that forms fills the pores first', matrix_depth_update(0.4_wp, 100.0_wp, 110.0_wp),    &
                       0.4_wp, 0.0_wp)
      call check_close('a pond that freezes is solid ice', matrix_depth_update(0.0_wp, 0.0_wp, 50.0_wp),           &
                       50.0_wp / rho_ice, 1.0e-15_wp)
      call check_close('melt shrinks the matrix at its density', matrix_depth_update(0.4_wp, 100.0_wp, 50.0_wp),   &
                       0.2_wp, 1.0e-15_wp)
      !--- Grains.
      call check_close('new snow below the ramp: the cold radius', new_snow_radius(T_COLD - 5.0_wp, R_COLD, R_WARM,  &
                       T_COLD), R_COLD, 0.0_wp)
      call check_close('new snow above freezing: the warm radius',                                                  &
                       new_snow_radius(t_kelvin + 2.0_wp, R_COLD, R_WARM, T_COLD), R_WARM, 0.0_wp)
      call check_close('new snow midway: the mean radius', new_snow_radius(t_kelvin - 15.0_wp, R_COLD, R_WARM,      &
                       T_COLD), 0.5_wp * (R_COLD + R_WARM), 1.0e-18_wp)
      !--- 1 kg of 100 um and 1 kg of 300 um grains: the surface of 1.5 kg of 150 um ones.
      call check_close('a mix keeps the surface', grain_radius_mix(1.0_wp, 100.0e-6_wp, 1.0_wp, 300.0e-6_wp),       &
                       150.0e-6_wp, 1.0e-18_wp)
      call check_close('ice without grains takes no part', grain_radius_mix(5.0_wp, 0.0_wp, 1.0_wp, 300.0e-6_wp),   &
                       300.0e-6_wp, 0.0_wp)
      call check_close('grains without ice take no part', grain_radius_mix(0.0_wp, 80.0e-6_wp, 1.0_wp, 300.0e-6_wp), &
                       300.0e-6_wp, 0.0_wp)
      !--- 1 kg of 100 um grains that freezes 1 kg more at 1 mm: the surface of 2 kg of 2/11 mm ones.
      call check_close('ice that freezes in a layer mixes in at the refrozen radius',                            &
                       refrozen_grain_radius(100.0e-6_wp, 1.0_wp, 2.0_wp, 1.0e-3_wp), 2.0_wp / 11.0_wp * 1.0e-3_wp,  &
                       1.0e-18_wp)
      call check_close('ice that melts leaves the grains', refrozen_grain_radius(100.0e-6_wp, 2.0_wp, 1.0_wp,       &
                       1.0e-3_wp), 100.0e-6_wp, 0.0_wp)
      call check_close('a layer whose ice is all refrozen', refrozen_grain_radius(0.0_wp, 0.0_wp, 1.0_wp, 1.0e-3_wp), &
                       1.0e-3_wp, 0.0_wp)
   end subroutine test_water_layer_mass

   !---~---
   !   4. The water layer's surface. The cover at the shipped scale factor 2.5, exponent 1,
   ! reference density 100 kg/m3 and the ground's roughness 0.01 m: tanh(0.16) and tanh(1.6) for
   ! 1 and 10 cm of fresh snow, and tanh(0.04) and tanh(0.2) for 1 and 5 cm of ponded water. The
   ! conductivity at the shipped quadratic, Calonne et al. (2011)'s.
   !---~---
   subroutine test_water_layer_surface()
      real(wp), parameter :: A = 2.5_wp, M = 1.0_wp, RHO_REF = 100.0_wp, Z0 = 0.01_wp
      real(wp), parameter :: CALONNE(3) = [0.024_wp, -1.23e-4_wp, 2.5e-6_wp]
      real(wp) :: standing, porous
      call check_close('1 cm of fresh snow covers 0.16', water_layer_cover(0.01_wp, 250.0_wp, A, M, RHO_REF, Z0),  &
                       tanh(0.16_wp), 1.0e-15_wp)
      call check_close('10 cm of fresh snow covers 0.92', water_layer_cover(0.10_wp, 250.0_wp, A, M, RHO_REF, Z0), &
                       tanh(1.6_wp), 1.0e-15_wp)
      call check_close('1 cm of ponded water covers 0.04', water_layer_cover(0.01_wp, 1000.0_wp, A, M, RHO_REF, Z0), &
                       tanh(0.04_wp), 1.0e-15_wp)
      call check_close('5 cm of ponded water covers 0.20', water_layer_cover(0.05_wp, 1000.0_wp, A, M, RHO_REF, Z0), &
                       tanh(0.2_wp), 1.0e-15_wp)
      call check_close('porous snow has snow''s albedo', water_layer_albedo(0.0_wp, 1.0_wp, 0.85_wp, 0.6_wp, 0.1_wp), &
                       0.85_wp, 0.0_wp)
      call check_close('a matrix half closed is half ice''s', water_layer_albedo(0.0_wp, 0.5_wp, 0.85_wp, 0.6_wp,  &
                       0.1_wp), 0.725_wp, 1.0e-15_wp)
      call water_layer_optics_shares(0.1_wp, 25.0_wp, 0.0_wp, 550.0_wp, 830.0_wp, standing, porous)
      call check_close('fresh snow: nothing standing', standing, 0.0_wp, 0.0_wp)
      call check_close('fresh snow: its matrix all porous', porous, 1.0_wp, 1.0e-15_wp)
      call water_layer_optics_shares(0.0_wp, 0.0_wp, 50.0_wp, 550.0_wp, 830.0_wp, standing, porous)
      call check_close('a pond stands whole', standing, 1.0_wp, 1.0e-15_wp)
      call check_close('a pond is open water', water_layer_albedo(standing, porous, 0.85_wp, 0.6_wp, 0.1_wp),       &
                       0.1_wp, 1.0e-15_wp)
      call water_layer_optics_shares(50.0_wp / rho_ice, 50.0_wp, 0.0_wp, 550.0_wp, 830.0_wp, standing, porous)
      call check_close('a frozen pond is solid ice', water_layer_albedo(standing, porous, 0.85_wp, 0.6_wp, 0.1_wp), &
                       0.6_wp, 1.0e-12_wp)
      call water_layer_optics_shares(0.1_wp, 25.0_wp, 15.0_wp, 550.0_wp, 830.0_wp, standing, porous)
      call check_close('snow whose pores are not full stands none', standing, 0.0_wp, 0.0_wp)
      call water_layer_optics_shares(0.1_wp, 25.0_wp, 80.0_wp, 550.0_wp, 830.0_wp, standing, porous)
      call check_close('snow whose pores water fills to above stands a share', standing,                          &
                       (25.0_wp / rho_ice + 80.0_wp / rho_h2o - 0.1_wp) / surface_layer_total_depth(0.1_wp, 25.0_wp, 80.0_wp), &
                       1.0e-12_wp)
      call water_layer_optics_shares(0.1_wp, 50.0_wp, 0.0_wp, 550.0_wp, 830.0_wp, standing, porous)
      call check_close('snow at 500 kg/m3 has snow''s optics', porous, 1.0_wp, 0.0_wp)
      call water_layer_optics_shares(0.1_wp, 69.0_wp, 0.0_wp, 550.0_wp, 830.0_wp, standing, porous)
      call check_close('firn at 690 kg/m3 half snow''s, half ice''s', porous, 0.5_wp, 1.0e-12_wp)
      call water_layer_optics_shares(0.1_wp, 85.0_wp, 0.0_wp, 550.0_wp, 830.0_wp, standing, porous)
      call check_close('closed pores at 850 kg/m3 ice''s', porous, 0.0_wp, 0.0_wp)
      call check_close('the matrix conducts Calonne et al. (2011)''s 0.1495 W/m/K at 250 kg/m3',                  &
                       snow_matrix_conductivity(250.0_wp, CALONNE), 0.1495_wp, 1.0e-12_wp)
      call check_close('and their law at solid ice''s',                                                            &
                       snow_matrix_conductivity(rho_ice, CALONNE),                                                 &
                       2.5e-6_wp * rho_ice ** 2 - 1.23e-4_wp * rho_ice + 0.024_wp, 1.0e-12_wp)
      call check_close('the matrix alone', water_layer_resistance(0.4_wp, 0.4_wp, 0.15_wp), 0.4_wp / 0.15_wp,     &
                       0.0_wp)
      call check_close('and the water standing above it', water_layer_resistance(0.15_wp, 0.1_wp, 0.15_wp),       &
                       0.1_wp / 0.15_wp + 0.05_wp / k_water, 1.0e-12_wp)
   end subroutine test_water_layer_surface

   !---~---
   !   5. A film of 0.05 kg/m2 on a 1 cm porous layer holding 3 kg/m2, its dry matter 400 J/m2/K: below,
   ! at and above the triple point, the film and the layer share the total energy exactly at one
   ! temperature, the layer on its freezing curve.
   !---~---
   subroutine test_film_on_porous_layer()
      real(wp), parameter :: W_FILM = 0.05_wp, W_LAYER = 3.0_wp, C_DRY = 400.0_wp, DEPTH = 0.01_wp
      type(soil_layer_curve_t) :: c
      real(wp) :: theta, temps(2), e_total, t, fl, e_film, e_layer
      integer  :: i
      call build_soil_layer_curve(SOIL_RETENTION_VG, 0.85_wp, 0.18_wp, 50.0_wp, 1.45_wp, 1.3e-3_wp, DEPTH, c)
      theta = W_LAYER / (rho_h2o * DEPTH)
      temps = [265.0_wp, 280.0_wp]
      do i = 1, size(temps)
         e_layer = porous_layer_energy(temps(i), theta, C_DRY / DEPTH, c) * DEPTH
         if (temps(i) < t_3ple) then
            e_total = e_layer + W_FILM * cp_ice * temps(i)
         else
            e_total = e_layer + W_FILM * internal_energy_liquid(temps(i))
         end if
         call film_on_porous_layer(e_total, W_FILM, W_LAYER, C_DRY, DEPTH, c, t, fl, e_film)
         call check_close('film on a porous layer: one temperature', t, temps(i), 1.0e-7_wp)
         call check_close('film on a porous layer: the film ice below, liquid above', fl,                    &
                          merge(1.0_wp, 0.0_wp, temps(i) > t_3ple), 0.0_wp)
         call check_close('film on a porous layer: the layer keeps the rest, on its curve', e_total - e_film,  &
                          porous_layer_energy(t, theta, C_DRY / DEPTH, c) * DEPTH, 1.0e-3_wp)
      end do
      !--- At the triple point, half the film's fusion heat beyond its all-ice state: half of it melted.
      e_layer = porous_layer_energy(t_3ple, theta, C_DRY / DEPTH, c) * DEPTH
      e_total = e_layer + W_FILM * (cp_ice * t_3ple + 0.5_wp * (internal_energy_liquid(t_3ple) - cp_ice * t_3ple))
      call film_on_porous_layer(e_total, W_FILM, W_LAYER, C_DRY, DEPTH, c, t, fl, e_film)
      call check_close('film on a porous layer: at the triple point', t, t_3ple, 0.0_wp)
      call check_close('film on a porous layer: half of it melted', fl, 0.5_wp, 1.0e-9_wp)
   end subroutine test_film_on_porous_layer

   !--- 6. Covers and exposed shares: fallen leaves of 10 m2/kg, at random and clumped at 0.5.
   subroutine test_covers()
      real(wp), parameter :: AREA_PER_MASS = 10.0_wp, THIN = 1.0e-7_wp   ! [m2/kg], [kg/m2]
      real(wp) :: share(3), share_bare
      call check_close('no matter, no cover', porous_layer_cover(0.0_wp, AREA_PER_MASS, 1.0_wp), 0.0_wp, 0.0_wp)
      call check_close('a thin layer covers at the slope clumping x area_per_mass',                                  &
                       porous_layer_cover(THIN, AREA_PER_MASS, 0.5_wp) / THIN, 0.5_wp * AREA_PER_MASS,               &
                       1.0e-5_wp)
      call check_close('200 g/m2 at random: one less exp(-2)', porous_layer_cover(0.2_wp, AREA_PER_MASS, 1.0_wp),    &
                       1.0_wp - exp(-2.0_wp), 1.0e-15_wp)
      call check_true('clumped pieces cover less', porous_layer_cover(0.2_wp, AREA_PER_MASS, 0.5_wp)                 &
                      < porous_layer_cover(0.2_wp, AREA_PER_MASS, 1.0_wp))
      call exposed_shares(3_ik, [0.5_wp, 0.6_wp, 1.0_wp], share, share_bare)
      call check_close('the top layer over its cover', share(1), 0.5_wp, 1.0e-15_wp)
      call check_close('the next over its cover in the gaps above', share(2), 0.3_wp, 1.0e-15_wp)
      call check_close('a whole sheet takes what is left', share(3), 0.2_wp, 1.0e-15_wp)
      call check_close('and leaves no bare soil', share_bare, 0.0_wp, 0.0_wp)
      call exposed_shares(2_ik, [0.5_wp, 0.6_wp], share(1:2), share_bare, gap_above=0.8_wp)
      call check_close('under a gap of 0.8 the shares sum to it', sum(share(1:2)) + share_bare, 0.8_wp, 1.0e-15_wp)
   end subroutine test_covers

   !---~---
   !   The bare soil's albedo (CLM5's law): saturated albedo when wet, rising as the top layer dries,
   ! never past the dry albedo; class 9's visible pair, 0.26 dry and 0.15 saturated.
   !---~---
   subroutine test_soil_albedo()
      real(wp), parameter :: DRY = 0.26_wp, SAT = 0.15_wp, OFFSET = 0.11_wp, SLOPE = 0.40_wp
      call check_close('a wet top layer is at the saturated albedo', soil_surface_albedo(0.40_wp, DRY, SAT, OFFSET, SLOPE), &
                       SAT, 1.0e-15_wp)
      call check_close('from 0.275 m3/m3 down it brightens', soil_surface_albedo(0.20_wp, DRY, SAT, OFFSET, SLOPE),      &
                       SAT + OFFSET - SLOPE * 0.20_wp, 1.0e-15_wp)
      call check_close('a dry top layer: the gap closes at the dry albedo', soil_surface_albedo(0.0_wp, DRY, SAT,        &
                       OFFSET, SLOPE), DRY, 1.0e-15_wp)
      call check_close('never brighter than dry', soil_surface_albedo(0.0_wp, 0.20_wp, SAT, OFFSET, SLOPE), 0.20_wp,     &
                       1.0e-15_wp)
   end subroutine test_soil_albedo

end program test_ground_surface_lib
