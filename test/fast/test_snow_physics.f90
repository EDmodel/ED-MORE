! SPDX-License-Identifier: Apache-2.0
!---~---
!   test_snow_physics -- the snow pack's own processes (ed_snow_physics;
! docs/science/ground_surface_layers.md §2).
!   1. NEW SNOW'S DENSITY (fresh_snow_density): Anderson (1976)'s 50 kg/m3 at -15 C and
!      50 + 1.7 (T + 15)^1.5 above, held from +2 C; van Kampenhout et al. (2017)'s cold branch,
!      continuous at -15 C and held from its peak; the wind's packing, 0.6 kg/m3 in calm air.
!   2. SETTLING (pack_compact): a cold dry layer settles at its metamorphism's and its own
!      weight's rate, keeping its water and energy; one under a load, or wet, settles faster;
!      solid ice and a matrix at solid ice's density do not; a long step stops at solid ice.
!   3. DRIFT: a gale packs the top layer and fades with depth; a calm does not; a layer without
!      pores shields those below it.
!   4. GRAIN GROWTH (pack_grain_growth): dry grains grow, a step of 2 dt as two of dt at a point
!      of the fit's grid (the step's solution is exact), faster when warmer or across a
!      temperature gradient, grains finer than the fit's start as grains of it; wet grains by
!      Brun (1989)'s law exactly, a soaked layer's as at grain_wet_liquid_max; a layer without
!      ice has no grains.
!   5. SNOW'S ALBEDO (load_snow_tables, snow_albedo): ED-MORE's own files load, the fit starting
!      at 54.5 um; fine grains are brighter than coarse ones and the table falls with their size;
!      0.1 mm grains reflect over 0.97 of the visible and less of the near infrared, within 1e-4
!      of the optics file's own sum, in diffuse light and in a beam at a cosine of 2/3 or 0.2
!      (escape factors 1 and 0.6); a low sun's beam is reflected more.
!---~---
program test_snow_physics
   use ed_test_assert,           only : check, check_true, test_report
   use ed_kinds,                 only : wp, ik
   use ed_constants,             only : t_3ple, t_kelvin, rho_ice, grav, pi
   use ed_therm_lib,             only : temp_to_internal_energy
   use ed_patch_state_vars,      only : surface_layer_t, set_water_layer_temp, water_layer_ice
   use ed_ground_surface_params, only : water_material_t, snow_tables_t, BAND_VIS, BAND_NIR, N_ALBEDO_Z
   use ed_snow_physics,          only : fresh_snow_density, pack_compact, pack_grain_growth, snow_albedo
   use ed_snow_tables,           only : load_snow_tables
   implicit none

   call test_new_snow_density()
   call test_settling()
   call test_drift()
   call test_grain_growth()
   call test_snow_albedo()
   call test_report('test_snow_physics')

contains

   !--- A layer of water [kg/m2] at depth [m] and temp [K], a share fliq of its water liquid.
   function layer_of(water, depth, temp, fliq, grain) result(layer)
      real(wp), intent(in) :: water, depth, temp, fliq, grain
      type(surface_layer_t) :: layer
      layer = surface_layer_t()
      layer%water  = water
      layer%depth  = depth
      layer%grain  = grain
      layer%energy = temp_to_internal_energy(0.0_wp, water, temp, fliq)
      call set_water_layer_temp(layer)
   end function layer_of

   !--- 1. New snow's density.
   subroutine test_new_snow_density()
      type(water_material_t) :: p
      real(wp), parameter :: CALM = 266.861_wp * 0.5_wp ** 8.8_wp   ! [kg/m3] the wind term at no wind
      real(wp) :: b, x_peak
      print '(a)', 'test_new_snow_density:'
      call check('-15 C: 50 kg/m3', fresh_snow_density(t_kelvin - 15.0_wp, 0.0_wp, p), 50.0_wp + CALM, 1.0e-12_wp)
      call check('-10 C: 50 + 1.7 x 5^1.5', fresh_snow_density(t_kelvin - 10.0_wp, 0.0_wp, p),                    &
                 50.0_wp + 1.7_wp * 5.0_wp ** 1.5_wp + CALM, 1.0e-12_wp)
      call check('+5 C: held at +2 C''s', fresh_snow_density(t_kelvin + 5.0_wp, 0.0_wp, p),                        &
                 50.0_wp + 1.7_wp * 17.0_wp ** 1.5_wp + CALM, 1.0e-12_wp)
      !--- The cold branch: -(50/15 + 0.0333 x 15) Tc - 0.0333 Tc^2, Tc in C, held below -57.55 C.
      call check('-30 C: the cold branch', fresh_snow_density(t_kelvin - 30.0_wp, 0.0_wp, p),                     &
                 (50.0_wp / 15.0_wp + 0.0333_wp * 15.0_wp) * 30.0_wp - 0.0333_wp * 900.0_wp + CALM, 1.0e-10_wp)
      call check('the cold branch meets the warm at -15 C', fresh_snow_density(t_kelvin - 15.0_wp - 1.0e-9_wp,   &
                 0.0_wp, p), 50.0_wp + CALM, 1.0e-6_wp)
      b      = 50.0_wp / 15.0_wp + 0.0333_wp * 15.0_wp
      x_peak = b / (2.0_wp * 0.0333_wp)
      call check_true('its peak lies near -57.55 C', abs(x_peak - 57.55_wp) < 0.01_wp, x_peak)
      call check('-80 C: held at the peak', fresh_snow_density(t_kelvin - 80.0_wp, 0.0_wp, p),                     &
                 b * b / (4.0_wp * 0.0333_wp) + CALM, 1.0e-10_wp)
      call check('a 5 m/s wind packs it (van Kampenhout et al. 2017)',                                         &
                 fresh_snow_density(t_kelvin - 10.0_wp, 5.0_wp, p) - fresh_snow_density(t_kelvin - 10.0_wp, 0.0_wp, p), &
                 266.861_wp * ((1.0_wp + tanh(1.0_wp)) / 2.0_wp) ** 8.8_wp - CALM, 1.0e-10_wp)
   end subroutine test_new_snow_density

   !--- 2. Settling, in calm air.
   subroutine test_settling()
      type(water_material_t) :: p
      type(surface_layer_t)  :: pack(3), wet(1)
      real(wp), parameter :: DT = 900.0_wp, T_SNOW = 263.15_wp
      real(wp) :: rho, cold, rate, eta, w0, e0, depth_alone, depth_wet
      print '(a)', 'test_settling:'
      !--- One cold dry layer, 30 kg/m2 at 100 kg/m3: metamorphism and half its own weight.
      pack(1) = layer_of(30.0_wp, 0.3_wp, T_SNOW, 0.0_wp, 100.0e-6_wp)
      w0 = pack(1)%water
      e0 = pack(1)%energy
      call pack_compact(pack, 1_ik, p, 0.0_wp, DT)
      rho  = 100.0_wp
      cold = t_3ple - T_SNOW
      eta  = p%overburden_viscosity * (rho / p%overburden_density_scale)                                     &
             * exp(p%overburden_temp_coef * cold + p%overburden_density_coef * rho)
      rate = -p%metamorphism_rate * exp(-p%metamorphism_temp_coef * cold) - grav * 0.5_wp * 30.0_wp / eta
      call check('a cold dry layer settles at its rate', pack(1)%depth, 0.3_wp * exp(rate * DT), 1.0e-14_wp)
      call check_true('and it settles', pack(1)%depth < 0.3_wp, pack(1)%depth)
      call check('its water kept', pack(1)%water, w0, 0.0_wp)
      call check('its energy kept', pack(1)%energy, e0, 0.0_wp)
      depth_alone = pack(1)%depth
      !--- The same layer under 100 kg/m2 of snow settles faster.
      pack(1) = layer_of(100.0_wp, 1.0_wp, T_SNOW, 0.0_wp, 100.0e-6_wp)
      pack(2) = layer_of(30.0_wp, 0.3_wp, T_SNOW, 0.0_wp, 100.0e-6_wp)
      call pack_compact(pack, 2_ik, p, 0.0_wp, DT)
      call check_true('under a load it settles faster', pack(2)%depth < depth_alone, pack(2)%depth)
      !--- A wet layer at the freezing point settles faster than a dry one there.
      pack(1) = layer_of(30.0_wp, 0.3_wp, t_3ple, 0.0_wp, 100.0e-6_wp)
      call pack_compact(pack, 1_ik, p, 0.0_wp, DT)
      wet(1) = layer_of(30.0_wp, 0.3_wp, t_3ple, 0.05_wp, 100.0e-6_wp)
      call pack_compact(wet, 1_ik, p, 0.0_wp, DT)
      depth_wet = wet(1)%depth
      call check_true('a wet layer settles faster', depth_wet < pack(1)%depth, depth_wet)
      !--- Solid ice, and a pond, do not settle.
      pack(1) = layer_of(30.0_wp, 30.0_wp / rho_ice, T_SNOW, 0.0_wp, 100.0e-6_wp)
      pack(2) = layer_of(5.0_wp, 0.0_wp, 275.0_wp, 1.0_wp, 0.0_wp)
      call pack_compact(pack, 2_ik, p, 0.0_wp, DT)
      call check('a matrix of solid ice keeps its depth', pack(1)%depth, 30.0_wp / rho_ice, 0.0_wp)
      call check('a pond keeps none', pack(2)%depth, 0.0_wp, 0.0_wp)
      !--- A step of a year stops at solid ice.
      pack(1) = layer_of(30.0_wp, 0.3_wp, T_SNOW, 0.0_wp, 100.0e-6_wp)
      call pack_compact(pack, 1_ik, p, 0.0_wp, 1.0e12_wp)
      call check('a long step stops at solid ice', pack(1)%depth, water_layer_ice(pack(1)) / rho_ice, 1.0e-15_wp)
   end subroutine test_settling

   !--- 3. Drift.
   subroutine test_drift()
      type(water_material_t) :: p
      type(surface_layer_t)  :: calm(3), gale(3), shield(3)
      real(wp), parameter :: DT = 21600.0_wp, T_SNOW = 263.15_wp, GALE_WIND = 15.0_wp   ! six hours
      integer(ik) :: j
      print '(a)', 'test_drift:'
      do j = 1_ik, 3_ik
         calm(j) = layer_of(10.0_wp, 0.1_wp, T_SNOW, 0.0_wp, 60.0e-6_wp)
      end do
      gale   = calm
      shield = calm
      shield(1) = layer_of(10.0_wp, 10.0_wp / rho_ice, T_SNOW, 0.0_wp, 60.0e-6_wp)
      call pack_compact(calm, 3_ik, p, 0.0_wp, DT)
      call pack_compact(gale, 3_ik, p, GALE_WIND, DT)
      call pack_compact(shield, 3_ik, p, GALE_WIND, DT)
      call check_true('a gale packs the top layer', gale(1)%depth < 0.99_wp * calm(1)%depth, gale(1)%depth)
      call check_true('and less so the one below', gale(1)%depth / calm(1)%depth < gale(2)%depth / calm(2)%depth,  &
                      gale(2)%depth)
      call check('ice on top shields the snow below', shield(2)%depth, calm(2)%depth, 1.0e-15_wp)
      call check('drift moves no water', sum(gale%water), sum(calm%water), 0.0_wp)
      call check_true('the calm drifts nothing: its index is negative',                                         &
                      1.0_wp + p%drift_mobility_const - p%drift_wind_coef < 0.0_wp, p%drift_mobility_const)
   end subroutine test_drift

   !--- 4. Grain growth, over an hour, in 10 cm layers at 250 kg/m3 of 0.1 mm grains on a node 10 cm deep.
   subroutine test_grain_growth()
      type(water_material_t) :: p
      type(snow_tables_t)    :: tables, wet_only
      type(surface_layer_t)  :: once(1), twice(1), flat(1), cold(1), steep(1), fine(1), at_r0(1), wet(1), soaked(1), &
                                capped(1), pond(1)
      real(wp), parameter :: DT = 3600.0_wp, R = 100.0e-6_wp, THICK = 0.1_wp, ICE = 25.0_wp
      real(wp), parameter :: T_GRID = 263.15_wp    ! [K] a temperature of the fit's grid, as 0 K/m and 250 kg/m3 are
      real(wp) :: r3
      print '(a)', 'test_grain_growth:'
      call load_snow_tables(p, tables)
      once(1) = layer_of(ICE, THICK, T_GRID, 0.0_wp, R)
      twice   = once
      flat    = once
      steep   = once
      call pack_grain_growth(once, 1_ik, p, tables, T_GRID, THICK, 2.0_wp * DT)
      call pack_grain_growth(twice, 1_ik, p, tables, T_GRID, THICK, DT)
      call pack_grain_growth(twice, 1_ik, p, tables, T_GRID, THICK, DT)
      call check_true('dry grains grow', once(1)%grain > R, once(1)%grain)
      call check('a step of 2 dt grows them as two of dt', once(1)%grain, twice(1)%grain, 1.0e-15_wp)
      call pack_grain_growth(flat, 1_ik, p, tables, T_GRID, THICK, DT)
      cold(1) = layer_of(ICE, THICK, T_GRID - 20.0_wp, 0.0_wp, R)
      call pack_grain_growth(cold, 1_ik, p, tables, T_GRID - 20.0_wp, THICK, DT)
      call check_true('colder grains grow slower', cold(1)%grain - R < flat(1)%grain - R, cold(1)%grain)
      !--- The node below 10 K warmer: the layer's bottom 5 K warmer than its top, 50 K/m across it.
      call pack_grain_growth(steep, 1_ik, p, tables, T_GRID + 10.0_wp, THICK, DT)
      call check_true('a temperature gradient grows them faster', steep(1)%grain > flat(1)%grain, steep(1)%grain)
      fine(1)  = layer_of(ICE, THICK, T_GRID, 0.0_wp, 0.5_wp * tables%growth_r0)
      at_r0(1) = layer_of(ICE, THICK, T_GRID, 0.0_wp, tables%growth_r0)
      call pack_grain_growth(fine, 1_ik, p, tables, T_GRID, THICK, DT)
      call pack_grain_growth(at_r0, 1_ik, p, tables, T_GRID, THICK, DT)
      call check('grains finer than the fit''s start grow as grains of it', fine(1)%grain - 0.5_wp * tables%growth_r0, &
                 at_r0(1)%grain - tables%growth_r0, 1.0e-18_wp)
      !--- Wet growth alone: the fit's rates at nil.
      wet_only = tables
      wet_only%growth_rate0 = 0.0_wp
      wet(1) = layer_of(ICE / 0.95_wp, THICK, t_3ple, 0.05_wp, R)
      call pack_grain_growth(wet, 1_ik, p, wet_only, t_3ple, THICK, DT)
      r3 = R ** 3 + 3.0_wp * p%grain_wet_growth_coef * wet(1)%fliq ** 3 * DT / (4.0_wp * pi)
      call check('wet grains grow by Brun''s law', wet(1)%grain, r3 ** (1.0_wp / 3.0_wp), 1.0e-18_wp)
      soaked(1) = layer_of(ICE / 0.7_wp, THICK, t_3ple, 0.3_wp, R)
      capped(1) = layer_of(ICE / 0.9_wp, THICK, t_3ple, p%grain_wet_liquid_max, R)
      call pack_grain_growth(soaked, 1_ik, p, wet_only, t_3ple, THICK, DT)
      call pack_grain_growth(capped, 1_ik, p, wet_only, t_3ple, THICK, DT)
      call check('a soaked layer''s grow as at grain_wet_liquid_max', soaked(1)%grain, capped(1)%grain, 1.0e-15_wp)
      pond(1) = layer_of(ICE, 0.0_wp, 280.0_wp, 1.0_wp, 0.0_wp)
      call pack_grain_growth(pond, 1_ik, p, tables, 280.0_wp, THICK, DT)
      call check('a layer without ice has no grains', pond(1)%grain, 0.0_wp, 0.0_wp)
   end subroutine test_grain_growth

   !--- 5. Snow's albedo, in diffuse light unless a beam is named.
   subroutine test_snow_albedo()
      type(water_material_t) :: p
      type(snow_tables_t)    :: tables
      real(wp), parameter :: R = 100.0e-6_wp
      real(wp) :: fine(2), coarse(2), beam(2), low(2), high(2), summed(2)
      print '(a)', 'test_snow_albedo:'
      call load_snow_tables(p, tables)
      call check('the fit starts at 54.5 um', tables%growth_r0, 54.5e-6_wp, 1.0e-12_wp)
      call check_true('the table falls with the grains'' size',                                                 &
                      all(tables%albedo(2:, :, :) <= tables%albedo(:N_ALBEDO_Z - 1_ik, :, :)), tables%albedo(1, 1, 1))
      fine   = snow_albedo(tables, p%grain_shape_ratio, R, [0.0_wp, 0.0_wp], 1.0_wp)
      coarse = snow_albedo(tables, p%grain_shape_ratio, 10.0_wp * R, [0.0_wp, 0.0_wp], 1.0_wp)
      call check_true('fine grains are brighter than coarse ones', all(fine > coarse), coarse(BAND_NIR))
      call check_true('0.1 mm grains reflect over 0.97 of the visible', fine(BAND_VIS) > 0.97_wp, fine(BAND_VIS))
      call check_true('and less of the near infrared', fine(BAND_NIR) < fine(BAND_VIS) - 0.1_wp, fine(BAND_NIR))
      summed = optics_file_albedo(tables%optics_path, p%grain_shape_ratio, R, 1.0_wp, .false.)
      call check('diffuse: the table''s visible within 1e-4 of the file''s sum', fine(BAND_VIS), summed(BAND_VIS),     &
                 1.0e-4_wp)
      call check('diffuse: its near infrared too', fine(BAND_NIR), summed(BAND_NIR), 1.0e-4_wp)
      beam   = snow_albedo(tables, p%grain_shape_ratio, R, [1.0_wp, 1.0_wp], 2.0_wp / 3.0_wp)
      summed = optics_file_albedo(tables%optics_path, p%grain_shape_ratio, R, 1.0_wp, .true.)
      call check('a beam at a cosine of 2/3 (escape factor 1), visible', beam(BAND_VIS), summed(BAND_VIS), 1.0e-4_wp)
      call check('a beam at a cosine of 2/3, near infrared', beam(BAND_NIR), summed(BAND_NIR), 1.0e-4_wp)
      low    = snow_albedo(tables, p%grain_shape_ratio, R, [1.0_wp, 1.0_wp], 0.2_wp)
      summed = optics_file_albedo(tables%optics_path, p%grain_shape_ratio, R, 0.6_wp, .true.)
      call check('a beam at a cosine of 0.2 (escape factor 0.6), near infrared', low(BAND_NIR), summed(BAND_NIR),   &
                 1.0e-4_wp)
      high = snow_albedo(tables, p%grain_shape_ratio, R, [1.0_wp, 1.0_wp], 1.0_wp)
      call check_true('a low sun''s beam is reflected more', all(low > high), low(BAND_NIR))
   end subroutine test_snow_albedo

   !--- [-] The albedo in each band of a direct beam or diffuse light at escape factor u, summed over the optics file itself.
   function optics_file_albedo(path, shape_ratio, r, u, direct) result(albedo)
      character(len=*), intent(in) :: path
      real(wp),         intent(in) :: shape_ratio, r, u
      logical,          intent(in) :: direct
      real(wp) :: albedo(2)
      character(len=512) :: line
      real(wp) :: wavelength, index_im, w_dir, w_dif, w, total(2)
      integer  :: unit, i, n, band
      open(newunit=unit, file=trim(path), status='old', action='read')
      do
         read(unit, '(a)') line
         if (line(1:1) /= '#') exit
      end do
      read(line, *) n
      albedo = 0.0_wp
      total  = 0.0_wp
      do i = 1, n
         read(unit, *) wavelength, index_im, w_dir, w_dif
         band = merge(BAND_VIS, BAND_NIR, wavelength < 0.7e-6_wp)
         w    = merge(w_dir, w_dif, direct)
         total(band)  = total(band) + w
         albedo(band) = albedo(band) + w * exp(-(8.0_wp / 3.0_wp) * sqrt(4.0_wp * pi * index_im / wavelength          &
                                                                          * shape_ratio * r) * u)
      end do
      close(unit)
      albedo = albedo / total
   end function optics_file_albedo

end program test_snow_physics
