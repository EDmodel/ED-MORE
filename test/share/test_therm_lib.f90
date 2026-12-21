! SPDX-License-Identifier: Apache-2.0
!---~---
!   test_therm_lib -- the thermodynamics the stores share (ed_therm_lib).
!   1. TEMPERATURE RESPONSE (arrhenius_scale, peaked_arrhenius_scale,
!      kattge_knorr_entropy; docs/science/plant_respiration.md eq. (5),
!      docs/science/leaf_gas_exchange.md eq. (4)): each form is k25 at 25 C; Arrhenius
!      rises with temperature and the peaked form has an interior optimum; a warm-grown
!      plant's entropy shift keeps more capacity in heat and moves the optimum up.
!   2. DATUM (internal_energy_to_temp, temp_to_internal_energy, internal_energy_ice): the
!      phase-change inverter round-trips liquid and ice, is continuous at the ends of the
!      plateau at the triple point and sits at t_3ple on it; ice holds internal_energy_ice per
!      kilogram, and melting it at t_3ple costs the latent heat of fusion
!      (docs/science/coupled_biophysics.md, principle 1).
!   3. CLAUSIUS-CLAPEYRON (sat_vapor_pressure_temp_deriv): the slope of e_sat against a
!      finite difference, and e L / (Rv T**2) with the model's latent heat, over both phases;
!      sat_specific_humidity_and_slope gives sat_specific_humidity and its slope, liquid, ice
!      and mixed, to round-off.
!   4. ICE SATURATION (sat_vapor_pressure; docs/science/ground_surface_layers.md eq. (19)): an
!      absent liquid fraction is the liquid curve to the bit; the branches meet at the
!      triple point, at es_3ple; both phases agree with Murphy & Koop (2005); at 268 K the air saturated
!      over ice holds 3-8 % less vapour than over liquid.
!   5. SOIL CONDUCTIVITY (soil_thermal_conductivity; docs/science/soil_biophysics.md eq.
!      (11)): frozen soil conducts more than thawed; the Kersten number is Johansen's log
!      form thawed and the linear form frozen.
!   6. SOIL TEXTURE (soil_texture_to_thermal; soil_biophysics.md eq. (9)): CLM5's solids'
!      and dry soil's conductivities and the solids' heat capacity, computed apart.
!   7. MOIST AIR (sat_specific_humidity, rh_to_specific_humidity, specific_humidity_to_vpd,
!      vpd_to_vapor_pressure, dry_air_pressure, precip_phase; docs/science/forcing.md): the
!      humidity of a dewpoint is eps e / (p - (1 - eps) e) and RH = 1 at the dewpoint gives
!      it again; the VPD is read at the air's pressure: air half saturated at 70 kPa has half
!      e_sat of it there, and a humidity at 70 kPa holds 0.7 of the vapour pressure it holds
!      at 1 atm; vpd_to_vapor_pressure inverts air_vpd; the dry air's pressure P - e is its
!      density times R_d T (Dalton); the rain/snow split keeps the total, all rain when warm,
!      all snow when cold, part of each at the triple point.
!   8. THE AIR AT ANOTHER HEIGHT (lapse_air_temperature, lapse_pressure,
!      lapse_specific_humidity; forcing.md §8): the temperature falls at the rate given, the
!      pressure drops, barometrically when isothermal, the humidity keeps its relative
!      humidity, and nothing changes at dz = 0. 8b: the pressure lapses are moist air's
!      (moist_gas_constant, lapse_pressure, dry_adiabat_pressure; forcing.md eqs. (13), (15)):
!      the dry forms without vapour, the barometric law at the virtual temperature, and the
!      hydrostatic law integrated by small steps.
!   9. A TISSUE'S ENERGY (tissue_temp_to_energy, tissue_energy_to_temp;
!      docs/science/vegetation_energy_dynamics.md eqs. (9)-(10)): it is
!      temp_to_internal_energy with liquid water, tissue_energy_to_temp inverts it, and
!      water that comes or goes at the tissue's temperature leaves the temperature there.
!      9b. With surface water of either phase (tissue_surface_energy, tissue_surface_state;
!      eq. (10)): the surface water is ice below t_3ple and liquid above it, the plateau's
!      liquid share carries the energy at t_3ple, and without surface water the inverter is
!      tissue_energy_to_temp, bit for bit.
!  10. THE CANOPY AIR PER UNIT OF DRY AIR (cas_heat_capacity, cas_temp_to_enthalpy,
!      cas_enthalpy_to_temp, the mixing-ratio conversions, sat_mixing_ratio, dry_air_density;
!      docs/science/canopy_air_space_biophysics.md): the heat capacity is the slope of the
!      canopy air's enthalpy in temperature at fixed mixing ratio, the dry air's at r = 0 and
!      3.2 % above it at 17 g/kg; the enthalpy inverts to the temperature it came from and is
!      1 + r times the enthalpy per kg of moist air, whose specific heat times the moist
!      density is the same product; r and q invert each other, the vapour pressure and the
!      saturation are the specific humidity's, and the dry air's density is the moist air's
!      dry share.
!  12. THE RAIN/SNOW RAMP (precip_phase; forcing.md eq. (12)): at the shipped temperatures and w = 0
!      it is the linear ramp of 1 K either side of the triple point (to the bit under gfortran); rain + snow is the
!      total for any ramp and any weight; the ramp's own ends move the split; and w = 1 in dry air
!      snows where w = 0 rains.
!  13. THE WET BULB (wet_bulb_temperature; forcing.md eq. (12a)): the air's temperature at saturation,
!      below it otherwise and rising with humidity, a solution of its energy balance, and the
!      psychrometric chart's values and Stull (2011)'s fit to them.
!  11. KELVIN'S HUMIDITY (kelvin_humidity; docs/science/leaf_gas_exchange.md eq. (8a)): it is exactly
!      1 at zero potential, equals exp(psi / (rho_w R_v T)) with the potential in pascals (0.9856 at
!      -2 MPa and 25 C), falls as the potential does, and is a function of the potential and the
!      temperature only.
!---~---
program test_therm_lib
   use ed_test_assert,   only : check, check_true, test_report
   use ed_kinds,         only : wp, ik
   use ed_constants,     only : t_kelvin, t_3ple, r_wv, es_3ple, cp_ice, latent_heat_fusion, k_water, k_ice,   &
                                h2o_dry_ratio, latent_heat_vap_3ple, grav, r_dry, cp_air, virtual_temp_factor,    &
                                rho_h2o, grav_head, safe_exp, lnexp_min
   use ed_therm_lib,     only : arrhenius_scale, peaked_arrhenius_scale, low_temperature_limit,                   &
                                kattge_knorr_entropy,                                                              &
                                temp_to_internal_energy, internal_energy_to_temp, internal_energy_ice,            &
                                sat_vapor_pressure, sat_vapor_pressure_temp_deriv, sat_specific_humidity,         &
                                soil_thermal_conductivity, soil_texture_to_thermal, rh_to_specific_humidity,      &
                                soil_saturated_conductivities,                                                    &
                                precip_phase, lapse_air_temperature, lapse_pressure, lapse_specific_humidity,     &
                                specific_humidity_to_vpd, tissue_temp_to_energy, tissue_energy_to_temp,          &
                                tissue_surface_energy, tissue_surface_state, surface_water_energy,               &
                                internal_energy_liquid, latent_heat_vap, enthalpy_vapor, air_vpd,                 &
                                vpd_to_vapor_pressure, dry_air_pressure, air_density,                             &
                                specific_humidity_to_vapor_pressure, cas_heat_capacity, cas_temp_to_enthalpy,    &
                                moist_air_heat_capacity, specific_humidity_to_mixing_ratio,                       &
                                mixing_ratio_to_specific_humidity, mixing_ratio_to_vapor_pressure,                &
                                sat_mixing_ratio, dry_air_density,                                                &
                                cas_enthalpy_to_temp, moist_gas_constant, dry_adiabat_pressure, kelvin_humidity,         &
                                wet_bulb_temperature, sat_specific_humidity_and_slope,                            &
                                sat_specific_humidity_temp_deriv
   implicit none
   real(wp), parameter :: SCAN_LO = 5.0_wp, SCAN_HI = 55.0_wp   ! [C] the optimum scan's range

   call test_temperature_response()
   call test_datum()
   call test_latent_heat_vap()
   call test_clausius()
   call test_ice_saturation()
   call test_soil_conductivity()
   call test_soil_texture()
   call test_moist_air()
   call test_lapse()
   call test_moist_lapse()
   call test_tissue_energy()
   call test_tissue_surface_water()
   call test_cas_heat_capacity()
   call test_kelvin_humidity()
   call test_precip_phase()
   call test_wet_bulb()

   call test_report('test_therm_lib')

contains

   !---~---
   !   1. The temperature response of enzyme rates, at Vcmax's activation, deactivation and
   ! entropy (60 at 25 C; Ea 65330 J/mol, Hd 200000 J/mol, dS 650 J/mol/K). Kattge & Knorr
   ! (2007)'s acclimation shifts dS by the growth temperature; what it is for is moving where
   ! the response peaks, measured here from the function by a scan.
   !---~---
   subroutine test_temperature_response()
      real(wp), parameter :: VC25 = 60.0_wp, EA = 65330.0_wp, HD = 200000.0_wp, DS = 650.0_wp
      real(wp), parameter :: T_COLD = t_kelvin + 10.0_wp, T_WARM = t_kelvin + 30.0_wp
      real(wp) :: k25, k32, k45, ds_cold, ds_warm, k_cold, k_warm, topt_cold, topt_warm
      print '(a)', 'test_temperature_response:'
      call check('Arrhenius is k25 at 25 C', arrhenius_scale(40.49_wp, 79430.0_wp, t_kelvin + 25.0_wp), 40.49_wp,  &
                 1.0e-12_wp * 40.49_wp)
      call check_true('Arrhenius increases with temperature',                                                  &
                      arrhenius_scale(40.49_wp, 79430.0_wp, t_kelvin + 5.0_wp) <                              &
                      arrhenius_scale(40.49_wp, 79430.0_wp, t_kelvin + 35.0_wp))
      k25 = peaked_arrhenius_scale(VC25, EA, HD, DS, t_kelvin + 25.0_wp)
      k32 = peaked_arrhenius_scale(VC25, EA, HD, DS, t_kelvin + 32.0_wp)
      k45 = peaked_arrhenius_scale(VC25, EA, HD, DS, t_kelvin + 45.0_wp)
      call check('peaked is k25 at 25 C', k25, VC25, 1.0e-12_wp * VC25)
      call check_true('peaked has an interior thermal optimum', k32 > k25 .and. k32 > k45, k32)
      !---~---
      !   At a hot leaf temperature the warm-acclimated plant keeps more capacity than the
      ! cold-acclimated one, and its optimum sits higher.
      !---~---
      ds_cold = kattge_knorr_entropy(668.39_wp, 1.07_wp, T_COLD)
      ds_warm = kattge_knorr_entropy(668.39_wp, 1.07_wp, T_WARM)
      k_cold  = peaked_arrhenius_scale(VC25, EA, HD, ds_cold, t_kelvin + 38.0_wp)
      k_warm  = peaked_arrhenius_scale(VC25, EA, HD, ds_warm, t_kelvin + 38.0_wp)
      call check_true('warm acclimation retains more Vcmax at 38 C than cold acclimation', k_warm > k_cold,   &
                      k_warm - k_cold)
      topt_cold = peak_temperature(ds_cold)
      topt_warm = peak_temperature(ds_warm)
      call check_true('the thermal optimum moves up with growth temperature (> 1 K over 20 K)',                &
                      topt_warm > topt_cold + 1.0_wp, topt_warm - topt_cold)
      call check_true('both optima lie inside the scan, not at its ends',                                       &
                      min(topt_cold, topt_warm) > t_kelvin + SCAN_LO .and. max(topt_cold, topt_warm) < t_kelvin + SCAN_HI, &
                      topt_warm - t_kelvin)

      !---~---
      !   The low-temperature limit, eq. (3b), at ED2's temperate values (4.7137 C, 0.4 /K):
      ! a half at the threshold, 1 / (1 + exp(0.4 x 4.7137)) = 0.132 at 0 C, near 1 when warm.
      !---~---
      call check('the low-temperature limit is a half at its threshold',                                      &
                 low_temperature_limit(t_kelvin + 4.7137_wp, t_kelvin + 4.7137_wp, 0.4_wp), 0.5_wp, 1.0e-15_wp)
      call check('and 1/(1 + exp(0.4 x 4.7137)) at 0 C', low_temperature_limit(t_kelvin, t_kelvin + 4.7137_wp, 0.4_wp), &
                 1.0_wp / (1.0_wp + exp(0.4_wp * 4.7137_wp)), 1.0e-15_wp)
      call check_true('above 0.999 at 25 C', low_temperature_limit(t_kelvin + 25.0_wp, t_kelvin + 4.7137_wp, 0.4_wp)  &
                      > 0.999_wp, low_temperature_limit(t_kelvin + 25.0_wp, t_kelvin + 4.7137_wp, 0.4_wp))
      call check_true('and it falls as the leaf cools', low_temperature_limit(t_kelvin - 5.0_wp, t_kelvin + 4.7137_wp,  &
                      0.4_wp) < low_temperature_limit(t_kelvin, t_kelvin + 4.7137_wp, 0.4_wp))
   end subroutine test_temperature_response

   !---~---
   !   The peak of the peaked response [K] by a scan at 0.05 K over [SCAN_LO, SCAN_HI] C, so the
   ! optimum is measured from the function rather than derived from a formula the test would
   ! check against itself; the scan reaches well past a warm-grown stand's optimum (38 C).
   !---~---
   pure real(wp) function peak_temperature(ds) result(t_opt)
      real(wp), intent(in) :: ds   ! [J/mol/K] the entropy term
      real(wp)    :: t, k, k_best
      integer(ik) :: j
      k_best = -1.0_wp
      t_opt  = 0.0_wp
      do j = 0_ik, nint((SCAN_HI - SCAN_LO) / 0.05_wp, ik)
         t = t_kelvin + SCAN_LO + 0.05_wp * real(j, wp)
         k = peaked_arrhenius_scale(60.0_wp, 65330.0_wp, 200000.0_wp, ds, t)
         if (k > k_best) then
            k_best = k
            t_opt  = t
         end if
      end do
   end function peak_temperature

   !---~---
   !   2. The phase-change inverter, per m3 of soil with 1000 J/m3/K of dry matter and 0.3 kg of
   ! water: liquid and ice round-trip; at both ends of the plateau at the triple point it reads t_3ple, and
   ! half way along it t_3ple and half liquid. And 5 kg of snow, with no dry matter: all ice,
   ! it holds internal_energy_ice per kilogram, and melting it at t_3ple costs 5 x 3.34e5 J.
   !---~---
   subroutine test_datum()
      real(wp), parameter :: DH = 1000.0_wp, WM = 0.3_wp, SWE = 5.0_wp
      real(wp) :: uext, t, fl, u_freeze, u_melt, u_ice, u_liq
      print '(a)', 'test_datum:'
      uext = temp_to_internal_energy(DH, WM, 290.0_wp, 1.0_wp)
      call internal_energy_to_temp(uext, WM, DH, t, fl)
      call check('liquid T round-trip', t, 290.0_wp, 1.0e-9_wp)
      call check_true('liquid fliq = 1', abs(fl - 1.0_wp) < 1.0e-12_wp, fl)
      uext = temp_to_internal_energy(DH, WM, 260.0_wp, 0.0_wp)
      call internal_energy_to_temp(uext, WM, DH, t, fl)
      call check('ice T round-trip', t, 260.0_wp, 1.0e-9_wp)
      call check_true('ice fliq = 0', abs(fl) < 1.0e-12_wp, fl)
      u_freeze = (DH + WM * cp_ice) * t_3ple
      u_melt   = u_freeze + WM * latent_heat_fusion
      call internal_energy_to_temp(u_freeze, WM, DH, t, fl)
      call check('continuity at u_freeze', t, t_3ple, 1.0e-9_wp)
      call internal_energy_to_temp(u_melt, WM, DH, t, fl)
      call check('continuity at u_melt', t, t_3ple, 1.0e-9_wp)
      call internal_energy_to_temp(0.5_wp * (u_freeze + u_melt), WM, DH, t, fl)
      call check('plateau temp = t_3ple', t, t_3ple, 1.0e-9_wp)
      call check('plateau fliq = 0.5', fl, 0.5_wp, 1.0e-9_wp)
      u_ice = temp_to_internal_energy(0.0_wp, SWE, 260.0_wp, 0.0_wp)
      call check('ice holds internal_energy_ice per kilogram', u_ice, SWE * internal_energy_ice(260.0_wp), 1.0e-6_wp)
      u_ice = temp_to_internal_energy(0.0_wp, SWE, t_3ple, 0.0_wp)
      u_liq = temp_to_internal_energy(0.0_wp, SWE, t_3ple, 1.0_wp)
      call check('melting at t_3ple costs the latent heat of fusion', u_liq - u_ice, SWE * 3.34e5_wp, 1.0e-3_wp)
   end subroutine test_datum

   !---~---
   !   3. The slope of the liquid curve against a central difference, and the Clausius-Clapeyron
   ! equation itself: de/dT = e L / (Rv T**2), with L the latent_heat_vap the energy budget uses,
   ! over liquid and over ice.
   !---~---
   subroutine test_clausius()
      real(wp), parameter :: DT = 1.0e-3_wp
      real(wp) :: ana, fd, temp
      integer  :: i
      print '(a)', 'test_clausius:'
      ana = sat_vapor_pressure_temp_deriv(295.0_wp)
      fd  = (sat_vapor_pressure(295.0_wp + DT) - sat_vapor_pressure(295.0_wp - DT)) / (2.0_wp * DT)
      call check('d(e_sat)/dT vs FD', ana, fd, 1.0e-3_wp * abs(fd) + 1.0e-6_wp)
      do i = 1, 5
         temp = 233.15_wp + 20.0_wp * real(i - 1, wp)
         call check('d(e_sat)/dT is Clausius-Clapeyron over liquid',                                &
                    sat_vapor_pressure_temp_deriv(temp, 1.0_wp),                                    &
                    sat_vapor_pressure(temp, 1.0_wp) * latent_heat_vap(temp, 1.0_wp) / (r_wv * temp**2), &
                    1.0e-10_wp * sat_vapor_pressure_temp_deriv(temp, 1.0_wp))
         call check('d(e_sat)/dT is Clausius-Clapeyron over ice',                                   &
                    sat_vapor_pressure_temp_deriv(temp, 0.0_wp),                                    &
                    sat_vapor_pressure(temp, 0.0_wp) * latent_heat_vap(temp, 0.0_wp) / (r_wv * temp**2), &
                    1.0e-10_wp * sat_vapor_pressure_temp_deriv(temp, 0.0_wp))
      end do
      call check_together()
   end subroutine test_clausius

   !--- The saturation and its slope together against the two functions, over the liquid, ice and both.
   subroutine check_together()
      real(wp), parameter :: TEMPS(4) = [250.0_wp, 268.0_wp, 273.16_wp, 305.0_wp]
      real(wp), parameter :: FLIQ(3)  = [0.0_wp, 0.4_wp, 1.0_wp]
      real(wp) :: qs, dq, worst
      integer  :: i, j
      worst = 0.0_wp
      do i = 1, size(TEMPS)
         call sat_specific_humidity_and_slope(TEMPS(i), 9.0e4_wp, qs, dq)
         worst = max(worst, abs(qs / sat_specific_humidity(TEMPS(i), 9.0e4_wp) - 1.0_wp),                      &
                     abs(dq / sat_specific_humidity_temp_deriv(TEMPS(i), 9.0e4_wp) - 1.0_wp))
         do j = 1, size(FLIQ)
            call sat_specific_humidity_and_slope(TEMPS(i), 9.0e4_wp, qs, dq, FLIQ(j))
            worst = max(worst, abs(qs / sat_specific_humidity(TEMPS(i), 9.0e4_wp, FLIQ(j)) - 1.0_wp),           &
                        abs(dq / sat_specific_humidity_temp_deriv(TEMPS(i), 9.0e4_wp, FLIQ(j)) - 1.0_wp))
         end do
      end do
      call check('the saturation and its slope together: the two functions'' values', worst, 0.0_wp,               &
                 1.0e-13_wp)
   end subroutine check_together

   !---~---
   !   4. SATURATION OVER ICE (docs/science/ground_surface_layers.md eq. (19)). The liquid curve over a
   ! frozen surface overstates e_sat by 10 % at -10 C and 34 % at -30 C, which would overdrive
   ! sublimation from the snow pack and from frozen soil. Three things must hold:
   !   (a) an ABSENT fliq gives the liquid curve (fliq = 1) BIT-IDENTICALLY;
   !   (b) the two branches meet EXACTLY at the triple point, so the blend puts no jump into the
   !       right-hand side an adaptive controller integrates;
   !   (c) the ice branch is actually accurate -- checked against Murphy & Koop (2005).
   !---~---
   subroutine test_ice_saturation()
      real(wp), parameter :: DT = 1.0e-3_wp
      real(wp) :: e_liq, e_ice, e_mix, fd, an
      print '(a)', 'test_ice_saturation:'

      !--- (a) absent fliq == fliq = 1 == the liquid curve, to the last bit.
      call check_true('absent fliq is bit-identical to fliq = 1 at 283 K',                        &
                      sat_vapor_pressure(283.15_wp) == sat_vapor_pressure(283.15_wp, 1.0_wp), 0.0_wp)
      call check_true('absent fliq is bit-identical to fliq = 1 at 253 K',                        &
                      sat_vapor_pressure(253.15_wp) == sat_vapor_pressure(253.15_wp, 1.0_wp), 0.0_wp)

      !---~---
      !   (b) both branches are es_3ple at t_3ple, because ice's latent heat there is the liquid's
      ! plus the fusion heat, so they meet EXACTLY at the triple point, where the plateau
      ! sits. A surface melting at t_3ple then sees no step in e_sat as fliq changes.
      !---~---
      call check('liquid branch is es_3ple at t_3ple', sat_vapor_pressure(t_3ple), es_3ple, 1.0e-9_wp)
      call check('ice branch is es_3ple at t_3ple', sat_vapor_pressure(t_3ple, 0.0_wp), es_3ple, 1.0e-9_wp)
      call check('half-frozen too, at t_3ple', sat_vapor_pressure(t_3ple, 0.5_wp), es_3ple, 1.0e-9_wp)

      !--- (c) accuracy against Murphy & Koop (2005) over ice, and the liquid curve's error.
      call check('e_sat over ice at -10 C (Murphy-Koop 259.892 Pa)',                              &
                 sat_vapor_pressure(t_kelvin - 10.0_wp, 0.0_wp), 259.892_wp, 0.1_wp)
      call check('e_sat over ice at -20 C (Murphy-Koop 103.252 Pa)',                              &
                 sat_vapor_pressure(t_kelvin - 20.0_wp, 0.0_wp), 103.252_wp, 0.1_wp)
      call check('e_sat over liquid at -20 C (Murphy-Koop 125.504 Pa)',                           &
                 sat_vapor_pressure(t_kelvin - 20.0_wp), 125.504_wp, 0.3_wp)
      call check('e_sat over liquid at 20 C (Murphy-Koop 2339.399 Pa)',                           &
                 sat_vapor_pressure(t_kelvin + 20.0_wp), 2339.399_wp, 5.0_wp)
      e_liq = sat_vapor_pressure(t_3ple - 10.0_wp, 1.0_wp)
      e_ice = sat_vapor_pressure(t_3ple - 10.0_wp, 0.0_wp)
      call check_true('liquid curve overstates a frozen surface by ~10 % at -10 C',               &
                      e_liq > 1.08_wp * e_ice .and. e_liq < 1.12_wp * e_ice, e_liq / e_ice)
      call check_true('at 268 K the air saturated over ice holds 3-8 % less vapour than over liquid',   &
                      sat_specific_humidity(268.0_wp, 101325.0_wp, 0.0_wp) <                              &
                      0.97_wp * sat_specific_humidity(268.0_wp, 101325.0_wp) .and.                        &
                      sat_specific_humidity(268.0_wp, 101325.0_wp, 0.0_wp) >                              &
                      0.92_wp * sat_specific_humidity(268.0_wp, 101325.0_wp),                             &
                      sat_specific_humidity(268.0_wp, 101325.0_wp, 0.0_wp) / sat_specific_humidity(268.0_wp, 101325.0_wp))

      !--- The blend is monotone in fliq and bracketed by the two pure branches.
      e_mix = sat_vapor_pressure(t_3ple - 15.0_wp, 0.4_wp)
      call check_true('blend lies between the ice and liquid curves',                             &
                      e_mix > sat_vapor_pressure(t_3ple - 15.0_wp, 0.0_wp) .and.                  &
                      e_mix < sat_vapor_pressure(t_3ple - 15.0_wp, 1.0_wp), e_mix)

      !--- The derivative follows the same branch as the value.
      fd = (sat_vapor_pressure(t_3ple - 20.0_wp + DT, 0.0_wp)                                     &
          - sat_vapor_pressure(t_3ple - 20.0_wp - DT, 0.0_wp)) / (2.0_wp * DT)
      an = sat_vapor_pressure_temp_deriv(t_3ple - 20.0_wp, 0.0_wp)
      call check('d(e_sat)/dT over ice vs FD', an, fd, 1.0e-4_wp * abs(fd) + 1.0e-9_wp)
      call check_true('absent fliq derivative is bit-identical to fliq = 1',                      &
                      sat_vapor_pressure_temp_deriv(253.15_wp) ==                                 &
                      sat_vapor_pressure_temp_deriv(253.15_wp, 1.0_wp), 0.0_wp)
   end subroutine test_ice_saturation

   !---~---
   !   5. Ice-aware conductivity: frozen saturated soil conducts more, as k_ice > k_water; and the
   ! Kersten number recovered from the conductivity is Johansen's log10 form thawed and
   ! Farouki's linear form in the relative saturation frozen.
   !---~---
   subroutine test_soil_conductivity()
      real(wp), parameter :: TS = 0.5_wp, TH = 0.15_wp, KSOL = 3.0_wp, KDRY = 0.15_wp
      real(wp) :: k_liq, k_frz, ksat_liq, ksat_frz, ke_liq, ke_frz, sr
      print '(a)', 'test_soil_conductivity:'
      k_liq = soil_thermal_conductivity(0.40_wp, 1.0_wp, 0.43_wp, 3.0_wp, 0.15_wp)   ! all-liquid saturation
      k_frz = soil_thermal_conductivity(0.40_wp, 0.0_wp, 0.43_wp, 3.0_wp, 0.15_wp)   ! all-ice saturation
      call check_true('frozen soil conducts more than liquid', k_frz > k_liq, k_frz - k_liq)
      sr       = TH / TS                                                     ! 0.30 (intermediate sat.)
      ksat_liq = KSOL ** (1.0_wp - TS) * k_water ** TS                       ! all-liquid geometric mean
      ksat_frz = KSOL ** (1.0_wp - TS) * k_ice   ** TS                       ! all-ice geometric mean
      ke_liq   = (soil_thermal_conductivity(TH, 1.0_wp, TS, KSOL, KDRY) - KDRY) / (ksat_liq - KDRY)
      ke_frz   = (soil_thermal_conductivity(TH, 0.0_wp, TS, KSOL, KDRY) - KDRY) / (ksat_frz - KDRY)
      call check('unfrozen Kersten is the log10 form',  ke_liq, log10(sr) + 1.0_wp, 1.0e-9_wp)
      call check('frozen Kersten is the linear s_r form', ke_frz, sr,               1.0e-9_wp)
      !--- A layer's saturated pair is the mean at a liquid fraction of one and of zero.
      call soil_saturated_conductivities(TS, KSOL, k_liq, k_frz)
      call check('the all-liquid saturated conductivity is the liquid fraction one''s', k_liq,                     &
                 KSOL ** (1.0_wp - TS) * k_water ** (TS * 1.0_wp) * k_ice ** (TS * 0.0_wp), 1.0e-15_wp * k_liq)
      call check('the all-ice saturated conductivity is the liquid fraction zero''s', k_frz,                        &
                 KSOL ** (1.0_wp - TS) * k_water ** (TS * 0.0_wp) * k_ice ** (TS * 1.0_wp), 1.0e-15_wp * k_frz)
   end subroutine test_soil_conductivity

   !---~---
   !   6. The mineral soil at Palo Verde's column (sand 33 %, clay 40 %, porosity 0.4456),
   ! computed apart from ED-MORE: solids by their quartz, the sand, 7.7^0.33 x 2.0^0.67 =
   ! 3.120556 W/m/K; dry bulk density 1496.88 kg/m3, so dry soil (0.135 x 1496.88 + 64.7) /
   ! (2700 - 0.947 x 1496.88) = 0.208022 W/m/K; and the solids' heat capacity (2.128 x 33 +
   ! 2.385 x 40) / 73 x 1e6 x 0.5544 = 1.257835e6 J/m3/K. Silt counts with the other minerals: a
   ! silty soil and a clayey one of the same sand conduct alike.
   !---~---
   subroutine test_soil_texture()
      real(wp) :: k_solid, k_dry, dry_cvol, k_silty, k_clayey
      print '(a)', 'test_soil_texture:'
      call soil_texture_to_thermal(33.0_wp, 40.0_wp, 0.4456_wp, k_solid, k_dry, dry_cvol)
      call check('solids conductivity by quartz', k_solid, 3.1205564_wp, 1.0e-6_wp)
      call soil_texture_to_thermal(20.0_wp, 10.0_wp, 0.45_wp, k_silty, k_dry, dry_cvol)
      call soil_texture_to_thermal(20.0_wp, 60.0_wp, 0.45_wp, k_clayey, k_dry, dry_cvol)
      call check('silt and clay conduct as the other minerals', k_silty, k_clayey, 1.0e-12_wp)
      call soil_texture_to_thermal(33.0_wp, 40.0_wp, 0.4456_wp, k_solid, k_dry, dry_cvol)
      call check('CLM5 dry conductivity', k_dry, 0.20802202_wp, 1.0e-7_wp)
      call check('CLM5 solids heat capacity', dry_cvol, 1.2578349e6_wp, 1.0_wp)
   end subroutine test_soil_texture

   !---~---
   !   7. Moist air: the humidity of a dewpoint, the VPD at the air's pressure, and the rain/snow
   ! split. The VPD reads the vapour pressure a specific humidity holds at the air's pressure,
   ! which is proportional to it (Dalton): at 70 kPa, about 3,000 m, a humidity holds 0.7 of the
   ! vapour pressure it holds at 1 atm, so read at p_std its VPD would be low by 0.3 of that.
   !---~---
   subroutine test_moist_air()
      real(wp), parameter :: TD = 285.0_wp, P = 98000.0_wp, TOT = 1.0e-4_wp
      real(wp), parameter :: T_AIR = 293.0_wp, Q_AIR = 0.006_wp, P_LOW = 0.7_wp * 101325.0_wp
      real(wp), parameter :: SNOW_T = t_3ple - 1.0_wp, RAIN_T = t_3ple + 1.0_wp   ! the shipped ramp
      real(wp) :: q, e, rain, snow, es, vpd_std, vpd_low
      print '(a)', '-- 7. moist air --'
      q = sat_specific_humidity(TD, P)
      e = sat_vapor_pressure(TD)
      call check('q from dewpoint == eps e/(p-(1-eps)e)', q, h2o_dry_ratio*e/(P-(1.0_wp-h2o_dry_ratio)*e), 1.0e-14_wp)
      call check_true('q in physical range', q > 0.001_wp .and. q < 0.02_wp, q)
      call check('rh=1 at T=Td matches dewpoint q', rh_to_specific_humidity(1.0_wp, TD, P), q, 1.0e-14_wp)
      es = sat_vapor_pressure(T_AIR)
      call check('air at half saturation at 70 kPa has a VPD of half e_sat there',                              &
                 specific_humidity_to_vpd(T_AIR, rh_to_specific_humidity(0.5_wp, T_AIR, P_LOW), P_LOW), 0.5_wp * es, &
                 1.0e-12_wp * es)
      vpd_std = specific_humidity_to_vpd(T_AIR, Q_AIR, 101325.0_wp)
      vpd_low = specific_humidity_to_vpd(T_AIR, Q_AIR, P_LOW)
      call check('at 70 kPa a humidity holds 0.7 of its vapour pressure at 1 atm (Dalton)', es - vpd_low,          &
                 0.7_wp * (es - vpd_std), 1.0e-12_wp * es)
      call check('vpd_to_vapor_pressure inverts air_vpd', vpd_to_vapor_pressure(T_AIR, air_vpd(T_AIR, 1200.0_wp)), &
                 1200.0_wp, 1.0e-9_wp)
      !---~---
      !   The dry air's partial pressure is its own density times R_d T: the moist air's density
      ! times its dry share 1 - q.
      !---~---
      e = specific_humidity_to_vapor_pressure(Q_AIR, P_LOW)
      call check('the dry air''s pressure P - e is rho (1 - q) R_d T (Dalton)', dry_air_pressure(P_LOW, e),       &
                 air_density(T_AIR, P_LOW, Q_AIR) * (1.0_wp - Q_AIR) * r_dry * T_AIR, 1.0e-9_wp * P_LOW)
      call precip_phase(TOT, t_3ple + 5.0_wp, Q_AIR, P, SNOW_T, RAIN_T, 0.0_wp, rain, snow)
      call check('warm -> all rain', rain, TOT, 1.0e-16_wp)
      call check('warm -> no snow',  snow, 0.0_wp, 1.0e-16_wp)
      call precip_phase(TOT, t_3ple - 5.0_wp, Q_AIR, P, SNOW_T, RAIN_T, 0.0_wp, rain, snow)
      call check('cold -> all snow', snow, TOT, 1.0e-16_wp)
      call precip_phase(TOT, t_3ple, Q_AIR, P, SNOW_T, RAIN_T, 0.0_wp, rain, snow)
      call check('at t_3ple mass conserved', rain + snow, TOT, 1.0e-16_wp)
      call check_true('partial snow at t_3ple', snow > 0.0_wp .and. snow < TOT, snow)
   end subroutine test_moist_air

   !--- 8. The air at another height: a site 500 m above (dz > 0) or below (dz < 0) its cell.
   subroutine test_lapse()
      real(wp), parameter :: DZ = 500.0_wp, G = 0.0065_wp
      real(wp), parameter :: T0 = 285.0_wp, P0 = 95000.0_wp, Q0 = 0.007_wp
      real(wp) :: t, p, t1, p1, q1, e0, e1
      print '(a)', '-- 8. the air at another height --'
      t = lapse_air_temperature(290.0_wp, DZ, G)
      call check('lapse cools a higher site', t, 290.0_wp - G*DZ, 1.0e-9_wp)
      call check('lapse dz=0 -> T unchanged', lapse_air_temperature(290.0_wp, 0.0_wp, G), 290.0_wp, 1.0e-30_wp)
      p = lapse_pressure(101325.0_wp, 290.0_wp, DZ, G, Q0)
      call check_true('pressure drops at a higher site', p < 101325.0_wp, 101325.0_wp - p)
      call check('lapse dz=0 -> P unchanged', lapse_pressure(101325.0_wp, 290.0_wp, 0.0_wp, G, Q0), 101325.0_wp, 1.0e-6_wp)
      call check('isothermal (gamma=0), dry air = barometric', lapse_pressure(101325.0_wp, 290.0_wp, DZ, 0.0_wp, 0.0_wp), &
                 101325.0_wp*exp(-9.80665_wp*DZ/(287.04_wp*290.0_wp)), 1.0e-2_wp)
      !--- A site 500 m below its cell keeps the cell's relative humidity.
      t1 = lapse_air_temperature(T0, -DZ, G)
      p1 = lapse_pressure(P0, T0, -DZ, G, Q0)
      q1 = lapse_specific_humidity(Q0, T0, P0, t1, p1)
      e0 = Q0 * P0 / (h2o_dry_ratio + (1.0_wp - h2o_dry_ratio) * Q0)
      e1 = q1 * p1 / (h2o_dry_ratio + (1.0_wp - h2o_dry_ratio) * q1)
      call check('relative humidity is held', e1 / sat_vapor_pressure(t1), e0 / sat_vapor_pressure(T0), 1.0e-12_wp)
      call check_true('a site 500 m below its cell is warmer and holds more vapour', q1 > Q0, q1 - Q0)
      call check('dz = 0 leaves q unchanged', lapse_specific_humidity(Q0, T0, P0, T0, P0), Q0, 1.0e-15_wp)
   end subroutine test_lapse

   !---~---
   !   8b. Moist air in the pressure lapses (docs/science/forcing.md eqs. (13) and (15)): the
   ! hydrostatic law takes the moist-air gas constant R_m = R_d (1 + 0.60783 q). Without vapour it
   ! is dry air's, so both laws are the dry forms. With q = 0.02 the isothermal lapse is the
   ! barometric law at the virtual temperature T (1 + 0.60783 q); the linear lapse and the dry
   ! adiabat are the hydrostatic law dp/dz = -p g / (R_m T(z)) integrated by small steps, and the
   ! adiabat is the linear lapse at gamma = g/cp. Moist air is lighter, so its pressure falls more
   ! slowly: 500 m up, ln p falls by 1/(1 + 0.60783 q) of dry air's, and the site's pressure is
   ! 0.07 % higher.
   !---~---
   subroutine test_moist_lapse()
      real(wp), parameter :: P0 = 95000.0_wp, T0 = 290.0_wp, DZ = 500.0_wp, G = 0.0065_wp, Q = 0.02_wp
      real(wp), parameter :: LIFT = 40.0_wp, GAMMA_DRY = grav / cp_air
      real(wp) :: t_virtual, p_dry, p_moist
      print '(a)', '-- 8b. moist air in the pressure lapses --'
      call check('no vapour: R_m is R_d to the bit', moist_gas_constant(0.0_wp), r_dry, 0.0_wp)
      call check('dry air: the linear lapse is the dry hypsometric form', lapse_pressure(P0, T0, DZ, G, 0.0_wp),   &
                 P0 * ((T0 - G * DZ) / T0) ** (grav / (r_dry * G)), 1.0e-14_wp * P0)
      call check('dry air: the isothermal lapse is the dry barometric form',                                     &
                 lapse_pressure(P0, T0, DZ, 0.0_wp, 0.0_wp), P0 * exp(-grav * DZ / (r_dry * T0)), 1.0e-14_wp * P0)
      call check('dry air: the adiabat is (T(dz)/T)**(cp/R_d)', dry_adiabat_pressure(P0, T0, LIFT, 0.0_wp),       &
                 P0 * ((T0 - GAMMA_DRY * LIFT) / T0) ** (cp_air / r_dry), 1.0e-14_wp * P0)
      t_virtual = T0 * (1.0_wp + virtual_temp_factor * Q)
      call check('moist, isothermal: the barometric law at the virtual temperature',                             &
                 lapse_pressure(P0, T0, DZ, 0.0_wp, Q), P0 * exp(-grav * DZ / (r_dry * t_virtual)), 1.0e-14_wp * P0)
      call check('moist, linear T(z): the hydrostatic law integrated', lapse_pressure(P0, T0, DZ, G, Q),            &
                 hydrostatic_pressure(P0, T0, DZ, G, Q), 1.0e-6_wp)
      call check('moist, the dry adiabat''s T(z): the hydrostatic law integrated',                                 &
                 dry_adiabat_pressure(P0, T0, LIFT, Q), hydrostatic_pressure(P0, T0, LIFT, GAMMA_DRY, Q), 1.0e-6_wp)
      call check('the adiabat is the linear lapse at gamma = g/cp', dry_adiabat_pressure(P0, T0, LIFT, Q),         &
                 lapse_pressure(P0, T0, LIFT, GAMMA_DRY, Q), 1.0e-9_wp)
      p_dry   = lapse_pressure(P0, T0, DZ, G, 0.0_wp)
      p_moist = lapse_pressure(P0, T0, DZ, G, Q)
      call check('moist air: ln p falls by R_d/R_m of dry air''s', log(P0 / p_moist) / log(P0 / p_dry),             &
                 1.0_wp / (1.0_wp + virtual_temp_factor * Q), 1.0e-12_wp)
      call check('moist air 500 m up: 0.07 % above dry air''s pressure', (p_moist - p_dry) / P0, 6.7e-4_wp, 0.2e-4_wp)
   end subroutine test_moist_lapse

   !---~---
   !   The pressure dz above air at (p0, t0) holding q, by the hydrostatic law dp/dz = -p g / (R T(z))
   ! with T(z) = t0 - gamma z and R = R_d (1 + 0.60783 q), integrated in ln p by the midpoint rule
   ! over 10,000 steps: a check independent of the closed forms.
   !---~---
   pure real(wp) function hydrostatic_pressure(p0, t0, dz, gamma, q) result(p)
      real(wp), intent(in) :: p0, t0, dz, gamma, q
      integer, parameter :: N_STEP = 10000
      real(wp) :: h, ln_p
      integer  :: i
      h    = dz / real(N_STEP, wp)
      ln_p = log(p0)
      do i = 1, N_STEP
         ln_p = ln_p - grav * h / (r_dry * (1.0_wp + virtual_temp_factor * q) * (t0 - gamma * (real(i, wp) - 0.5_wp) * h))
      end do
      p = exp(ln_p)
   end function hydrostatic_pressure

   !---~---
   !   The latent heat of liquid equals enthalpy_vapor less internal_energy_liquid and that of ice
   ! enthalpy_vapor less internal_energy_ice, at every temperature, supercooled liquid included;
   ! a mixture is their average weighted by the liquid share.
   !---~---
   subroutine test_latent_heat_vap()
      real(wp) :: t
      integer  :: i
      print '(a)', 'test_latent_heat_vap:'
      do i = 0, 4
         t = 240.0_wp + 20.0_wp * real(i, wp)
         call check('liquid: enthalpy_vapor - internal_energy_liquid', latent_heat_vap(t, 1.0_wp),            &
                    enthalpy_vapor(t) - internal_energy_liquid(t), 1.0e-6_wp)
         call check('ice: enthalpy_vapor - internal_energy_ice', latent_heat_vap(t, 0.0_wp),                  &
                    enthalpy_vapor(t) - internal_energy_ice(t), 1.0e-6_wp)
         call check('mixture: the liquid-weighted average', latent_heat_vap(t, 0.3_wp),                       &
                    0.3_wp * latent_heat_vap(t, 1.0_wp) + 0.7_wp * latent_heat_vap(t, 0.0_wp), 1.0e-6_wp)
      end do
      call check('liquid at t_3ple', latent_heat_vap(t_3ple, 1.0_wp), latent_heat_vap_3ple, 1.0e-9_wp)
      call check('ice at t_3ple', latent_heat_vap(t_3ple, 0.0_wp), latent_heat_vap_3ple + latent_heat_fusion, 1.0e-9_wp)
      call check_true('liquid L_v falls as the air warms', latent_heat_vap(303.15_wp, 1.0_wp) < latent_heat_vap(t_3ple, 1.0_wp))
   end subroutine test_latent_heat_vap

   !---~---
   !   9. A tissue of 5e4 J/K of dry matter holding 12 kg of water at 297.3 K, and 0.7 kg of water
   ! arriving or leaving at that temperature, carrying internal_energy_liquid per kilogram.
   !---~---
   subroutine test_tissue_energy()
      real(wp), parameter :: DRY = 5.0e4_wp, WATER = 12.0_wp, T_TISSUE = 297.3_wp, DW = 0.7_wp
      real(wp) :: e
      print '(a)', 'test_tissue_energy:'
      e = tissue_temp_to_energy(DRY, WATER, T_TISSUE)
      call check_true('the tissue datum is the soil''s: temp_to_internal_energy with liquid water',             &
                      abs(e - temp_to_internal_energy(DRY, WATER, T_TISSUE, 1.0_wp)) <= 1.0e-12_wp * abs(e))
      call check_true('tissue_energy_to_temp inverts tissue_temp_to_energy',                                    &
                      abs(tissue_energy_to_temp(e, WATER, DRY) - T_TISSUE) < 1.0e-10_wp)
      call check_true('water that arrives at the tissue''s temperature leaves it there',                        &
                      abs(tissue_energy_to_temp(e + DW * internal_energy_liquid(T_TISSUE), WATER + DW, DRY)      &
                          - T_TISSUE) < 1.0e-10_wp)
      call check_true('and so does water that leaves at it',                                                    &
                      abs(tissue_energy_to_temp(e - DW * internal_energy_liquid(T_TISSUE), WATER - DW, DRY)      &
                          - T_TISSUE) < 1.0e-10_wp)
   end subroutine test_tissue_energy

   !---~---
   !   9b. test_tissue_energy's tissue carrying 3 kg of surface water: at 268 K and 285 K, and on
   ! the plateau with a quarter of it liquid. Each energy inverts to its temperature and liquid
   ! share; the plateau's ends are the two lines' values at t_3ple; a kilogram of surface water
   ! holds surface_water_energy; and with no surface water the inverter is tissue_energy_to_temp,
   ! at 260 K and 300 K.
   !---~---
   subroutine test_tissue_surface_water()
      real(wp), parameter :: DRY = 5.0e4_wp, WATER = 12.0_wp, SURF = 3.0_wp
      real(wp), parameter :: T_COLD = 268.0_wp, T_WARM = 285.0_wp, F_MID = 0.25_wp
      real(wp) :: e, t, f, worst
      print '(a)', 'test_tissue_surface_water:'
      e = tissue_surface_energy(DRY, WATER, SURF, T_COLD, 0.0_wp)
      call tissue_surface_state(e, WATER, SURF, DRY, t, f)
      call check('below t_3ple the surface water is ice, and the energy inverts to its temperature', t, T_COLD, 1.0e-10_wp)
      call check('... with no liquid', f, 0.0_wp, 0.0_wp)
      e = tissue_surface_energy(DRY, WATER, SURF, T_WARM, 1.0_wp)
      call tissue_surface_state(e, WATER, SURF, DRY, t, f)
      call check('above t_3ple the surface water is liquid, and the energy inverts to its temperature', t, T_WARM,  &
                 1.0e-10_wp)
      call check('... all of it liquid', f, 1.0_wp, 0.0_wp)
      call check('above t_3ple the tissue is tissue_energy_to_temp with all its water', t,                         &
                 tissue_energy_to_temp(e, WATER + SURF, DRY), 0.0_wp)
      e = tissue_surface_energy(DRY, WATER, SURF, t_3ple, F_MID)
      call tissue_surface_state(e, WATER, SURF, DRY, t, f)
      call check('on the plateau the tissue sits at t_3ple', t, t_3ple, 0.0_wp)
      call check('... its surface water''s liquid share carrying the energy', f, F_MID, 1.0e-10_wp)
      call check('the plateau spans the surface water''s latent heat',                                             &
                 tissue_surface_energy(DRY, WATER, SURF, t_3ple, 1.0_wp)                                          &
                 - tissue_surface_energy(DRY, WATER, SURF, t_3ple, 0.0_wp), SURF * latent_heat_fusion, 1.0e-6_wp)
      call check('a kilogram of surface water holds surface_water_energy',                                         &
                 tissue_surface_energy(DRY, WATER, SURF + 1.0_wp, T_COLD, 0.4_wp)                                 &
                 - tissue_surface_energy(DRY, WATER, SURF, T_COLD, 0.4_wp), surface_water_energy(T_COLD, 0.4_wp),  &
                 1.0e-6_wp)
      worst = 0.0_wp
      e = tissue_temp_to_energy(DRY, WATER, 260.0_wp)
      call tissue_surface_state(e, WATER, 0.0_wp, DRY, t, f)
      worst = max(worst, abs(t - tissue_energy_to_temp(e, WATER, DRY)))
      call check('with no surface water below t_3ple, its phase would be ice', f, 0.0_wp, 0.0_wp)
      e = tissue_temp_to_energy(DRY, WATER, 300.0_wp)
      call tissue_surface_state(e, WATER, 0.0_wp, DRY, t, f)
      worst = max(worst, abs(t - tissue_energy_to_temp(e, WATER, DRY)))
      call check('without surface water the inverter is tissue_energy_to_temp, bit for bit', worst, 0.0_wp, 0.0_wp)
   end subroutine test_tissue_surface_water

   !---~---
   !   10. The canopy air per unit of dry air. Its heat capacity against a central difference of
   ! its enthalpy over +-0.5 K (exact, the enthalpy being linear in T at fixed r), at 0, 8 and
   ! 17 g of vapour per kg of dry air; then the same air per kg of moist air, at 1 atm and at
   ! 70 kPa.
   !---~---
   subroutine test_cas_heat_capacity()
      real(wp), parameter :: T_CAS = 299.3_wp, R(3) = [0.0_wp, 0.008_wp, 0.017_wp], P(2) = [101325.0_wp, 7.0e4_wp]
      real(wp) :: slope, q, enth_moist
      integer  :: i, k
      print '(a)', 'test_cas_heat_capacity:'
      do i = 1, size(R)
         slope = cas_temp_to_enthalpy(T_CAS + 0.5_wp, R(i)) - cas_temp_to_enthalpy(T_CAS - 0.5_wp, R(i))
         call check('the canopy air''s heat capacity is its enthalpy''s slope at fixed r', cas_heat_capacity(R(i)), &
                    slope, 1.0e-9_wp)
         call check('cas_enthalpy_to_temp inverts cas_temp_to_enthalpy',                                          &
                    cas_enthalpy_to_temp(cas_temp_to_enthalpy(T_CAS, R(i)), R(i)), T_CAS, 1.0e-10_wp)
         !--- The same air per kg of moist air: q = r / (1 + r), and 1 + r kg of it hold 1 kg of dry air.
         q = mixing_ratio_to_specific_humidity(R(i))
         call check('q = r / (1 + r)', q, R(i) / (1.0_wp + R(i)), 1.0e-18_wp)
         call check('r = q / (1 - q) inverts it', specific_humidity_to_mixing_ratio(q), R(i), 1.0e-17_wp)
         enth_moist = (1.0_wp - q) * cp_air * T_CAS + q * enthalpy_vapor(T_CAS)
         call check('the enthalpy per kg of dry air is 1 + r times that per kg of moist air',                     &
                    cas_temp_to_enthalpy(T_CAS, R(i)), (1.0_wp + R(i)) * enth_moist, 1.0e-9_wp)
         call check('the heat capacity per kg of dry air is 1 + r times the moist air''s specific heat',          &
                    cas_heat_capacity(R(i)), (1.0_wp + R(i)) * moist_air_heat_capacity(q), 1.0e-11_wp)
         do k = 1, size(P)
            call check('the vapour pressure from r is the vapour pressure from q',                               &
                       mixing_ratio_to_vapor_pressure(R(i), P(k)), specific_humidity_to_vapor_pressure(q, P(k)),  &
                       1.0e-10_wp)
            call check('the dry air''s density is the moist air''s dry share, rho (1 - q)',                       &
                       dry_air_density(T_CAS, P(k), R(i)), air_density(T_CAS, P(k), q) * (1.0_wp - q), 1.0e-12_wp)
            call check('so rho c_p of a sensible flux is the same product in either form',                       &
                       dry_air_density(T_CAS, P(k), R(i)) * cas_heat_capacity(R(i)),                              &
                       air_density(T_CAS, P(k), q) * moist_air_heat_capacity(q), 1.0e-9_wp)
         end do
      end do
      do k = 1, size(P)
         q = sat_specific_humidity(T_CAS, P(k))
         call check('the saturation mixing ratio is the saturation specific humidity''s, over liquid',           &
                    sat_mixing_ratio(T_CAS, P(k)), q / (1.0_wp - q), 1.0e-14_wp)
         q = sat_specific_humidity(265.0_wp, P(k), 0.0_wp)
         call check('and over ice', sat_mixing_ratio(265.0_wp, P(k), 0.0_wp), q / (1.0_wp - q), 1.0e-14_wp)
         call check('at saturation the vapour pressure from r is e_sat',                                         &
                    mixing_ratio_to_vapor_pressure(sat_mixing_ratio(T_CAS, P(k)), P(k)), sat_vapor_pressure(T_CAS), &
                    1.0e-9_wp)
      end do
      call check('dry canopy air: the dry air''s specific heat', cas_heat_capacity(0.0_wp), cp_air, 0.0_wp)
      call check('dry air: the moist air''s specific heat is the dry air''s', moist_air_heat_capacity(0.0_wp), cp_air, &
                 0.0_wp)
      call check_true('at 17 g/kg of dry air the heat capacity per kg of dry air is 3.2 % above the dry air''s',  &
                      abs(cas_heat_capacity(0.017_wp) / cp_air - 1.0316_wp) < 5.0e-4_wp, cas_heat_capacity(0.017_wp))
   end subroutine test_cas_heat_capacity

   !---~---
   !   11. Kelvin's humidity: 1 at zero potential, the closed form at -2 MPa and 25 C, monotone in
   ! the potential, and the expression the moss path computed inline, bit for bit.
   !---~---
   subroutine test_kelvin_humidity()
      real(wp), parameter :: T25 = t_kelvin + 25.0_wp
      real(wp) :: psi, prev, inline_h
      integer  :: i
      print '(a)', 'test_kelvin_humidity:'
      call check('no potential, saturation', kelvin_humidity(0.0_wp, T25), 1.0_wp, 0.0_wp)
      call check('-2 MPa at 25 C is exp(psi / (rho_w R_v T))', kelvin_humidity(-2.0_wp, T25),                &
                 exp(-2.0e6_wp / (rho_h2o * r_wv * T25)), 1.0e-12_wp)
      call check('-2 MPa at 25 C, the value the documentation quotes', kelvin_humidity(-2.0_wp, T25), 0.9856_wp, 1.0e-4_wp)
      prev = 1.0_wp
      do i = 1, 6
         psi = -0.5_wp * real(i, wp)
         call check_true('the humidity falls as the potential does', kelvin_humidity(psi, T25) < prev)
         prev = kelvin_humidity(psi, T25)
      end do
      call check_true('a colder leaf holds the same water drier',                                               &
                      kelvin_humidity(-2.0_wp, T25 - 20.0_wp) < kelvin_humidity(-2.0_wp, T25))
      inline_h = safe_exp(-37.5_wp / grav_head * grav / (r_wv * 281.7_wp))
      call check('the helper is the inline expression bit for bit', kelvin_humidity(-37.5_wp, 281.7_wp), inline_h, 0.0_wp)
      !--- The dry end: a potential far below the air-dry one gives the exponent's floor, a finite share, not underflow.
      call check('a leaf at -1e4 MPa holds the exponent''s floor', kelvin_humidity(-1.0e4_wp, T25), safe_exp(lnexp_min), 0.0_wp)
      call check_true('and that share is positive and far below the air-dry one',                                 &
                      kelvin_humidity(-1.0e4_wp, T25) > 0.0_wp .and. kelvin_humidity(-1.0e4_wp, T25) < 1.0e-12_wp,  &
                      kelvin_humidity(-1.0e4_wp, T25))
      call check('and a still drier leaf holds the same', kelvin_humidity(-1.0e8_wp, T25), kelvin_humidity(-1.0e4_wp, T25), 0.0_wp)
   end subroutine test_kelvin_humidity

   !---~---
   !   12. The rain/snow ramp.
   !---~---
   subroutine test_precip_phase()
      real(wp), parameter :: TOT = 2.5e-4_wp, P = 101325.0_wp, Q = 0.003_wp
      real(wp), parameter :: SNOW_T = t_3ple - 1.0_wp, RAIN_T = t_3ple + 1.0_wp
      real(wp) :: rain, snow, t, old_rain, worst, tsum, r0, s0, r1, s1
      integer  :: i
      print '(a)', 'test_precip_phase:'
      worst = 0.0_wp
      tsum  = 0.0_wp
      do i = -80, 80
         t = t_3ple + 0.173_wp * real(i, wp)
         call precip_phase(TOT, t, Q, P, SNOW_T, RAIN_T, 0.0_wp, rain, snow)
         old_rain = min(1.0_wp, max(0.0_wp, (t - (t_3ple - 1.0_wp)) / (2.0_wp * 1.0_wp))) * TOT
         worst = max(worst, abs(rain - old_rain), abs(snow - (TOT - old_rain)))
         tsum  = max(tsum, abs(rain + snow - TOT))
      end do
      !--- Bit for bit under gfortran (the harness); ifx may contract the two spellings of the same arithmetic differently.
      call check('the shipped keys give the 1 K ramp about the triple point', worst, 0.0_wp, 1.0e-15_wp * TOT)
      call check('rain + snow is the total on every step of the sweep', tsum, 0.0_wp, 1.0e-18_wp)
      !--- Another published ramp is another pair of temperatures: 0 and 3 degC, half snow at 1.5.
      call precip_phase(TOT, t_kelvin + 1.5_wp, Q, P, t_kelvin, t_kelvin + 3.0_wp, 0.0_wp, rain, snow)
      call check('a 0 to 3 degC ramp is half snow at 1.5 degC', snow, 0.5_wp * TOT, 1.0e-15_wp)
      call precip_phase(TOT, t_kelvin + 1.0_wp, Q, P, t_kelvin, t_kelvin + 3.0_wp, 0.0_wp, rain, snow)
      call check('and a third rain at 1 degC', rain, TOT / 3.0_wp, 1.0e-15_wp)
      !--- w = 1 follows the wet bulb: dry air at +2 degC (a wet bulb near -2) snows, where w = 0 is all rain.
      call precip_phase(TOT, t_kelvin + 2.0_wp, 0.5e-3_wp, P, SNOW_T, RAIN_T, 0.0_wp, r0, s0)
      call precip_phase(TOT, t_kelvin + 2.0_wp, 0.5e-3_wp, P, SNOW_T, RAIN_T, 1.0_wp, r1, s1)
      call check('w = 0: air at +2 degC rains', s0, 0.0_wp, 0.0_wp)
      call check_true('w = 1: the same dry air snows', s1 > 0.0_wp, s1)
      call check('and the total is kept', r1 + s1, TOT, 1.0e-18_wp)
      call precip_phase(TOT, t_kelvin + 2.0_wp, 0.5e-3_wp, P, SNOW_T, RAIN_T, 0.5_wp, rain, snow)
      call check_true('half the weight snows between the two', snow > s0 .and. snow < s1, snow)
      !--- Saturated air has the wet bulb of the air: the weight moves nothing.
      call precip_phase(TOT, t_3ple + 0.3_wp, sat_specific_humidity(t_3ple + 0.3_wp, P), P, SNOW_T, RAIN_T, 0.0_wp, r0, s0)
      call precip_phase(TOT, t_3ple + 0.3_wp, sat_specific_humidity(t_3ple + 0.3_wp, P), P, SNOW_T, RAIN_T, 1.0_wp, r1, s1)
      call check('saturated air: the wet bulb is the air, so the weight moves nothing', s1, s0, 1.0e-18_wp)
   end subroutine test_precip_phase

   !---~---
   !   13. The wet bulb: against the psychrometric chart (20 degC at half saturation is 13.8 degC, 30 degC
   ! 22.0 degC), Stull (2011)'s fit to the chart (from 0 degC up: below it the fit is of the ice bulb, and
   ! the solve's is the supercooled liquid's), the energy balance it solves, and its limits.
   !---~---
   subroutine test_wet_bulb()
      real(wp), parameter :: P = 101325.0_wp
      real(wp) :: t, q, tw, rh, tc, stull, worst, resid, prev
      real(wp), parameter :: COLD_AIR_C(6)  = [-20.0_wp, -15.0_wp, -10.0_wp, -10.0_wp, -5.0_wp, -2.0_wp]   ! [degC]
      real(wp), parameter :: COLD_AIR_RH(6) = [0.5_wp, 0.7_wp, 0.3_wp, 0.9_wp, 0.5_wp, 0.7_wp]            ! [-]
      real(wp), parameter :: COLD_BULB_C(6) = [-20.8401_wp, -15.7180_wp, -12.3449_wp, -10.3276_wp, -7.2290_wp, -3.5489_wp]
      integer  :: i, j
      print '(a)', 'test_wet_bulb:'
      call check('saturated air has the air''s wet bulb', wet_bulb_temperature(280.0_wp, sat_specific_humidity(280.0_wp, P), P), &
                 280.0_wp, 0.0_wp)
      q = rh_to_specific_humidity(0.5_wp, t_kelvin + 20.0_wp, P)
      call check('chart: 20 degC at 50 % is 13.8 degC', wet_bulb_temperature(t_kelvin + 20.0_wp, q, P), t_kelvin + 13.8_wp, 0.3_wp)
      q = rh_to_specific_humidity(0.5_wp, t_kelvin + 30.0_wp, P)
      call check('chart: 30 degC at 50 % is 22.0 degC', wet_bulb_temperature(t_kelvin + 30.0_wp, q, P), t_kelvin + 22.0_wp, 0.3_wp)
      !--- Stull's fit, good to 1 K at 5-99 % and -20 to 50 degC: the solve must lie within it.
      worst = 0.0_wp
      do i = 0, 4
         do j = 3, 9
            tc = 7.0_wp * real(i, wp)
            rh = 0.1_wp * real(j, wp)
            stull = tc * atan(0.151977_wp * sqrt(rh * 100.0_wp + 8.313659_wp)) + atan(tc + rh * 100.0_wp)                 &
                    - atan(rh * 100.0_wp - 1.676331_wp) + 0.00391838_wp * (rh * 100.0_wp) ** 1.5_wp                        &
                    * atan(0.023101_wp * rh * 100.0_wp) - 4.686035_wp
            tw = wet_bulb_temperature(t_kelvin + tc, rh_to_specific_humidity(rh, t_kelvin + tc, P), P) - t_kelvin
            worst = max(worst, abs(tw - stull))
         end do
      end do
      call check_true('against Stull (2011) over 0 to 28 degC and 30-90 %, within his 1 K', worst < 1.0_wp, worst)
      !---~---
      !   Below freezing, against a wet bulb of supercooled water made with Murphy & Koop (2005)'s saturation
      ! curve over liquid water (their eq. 10) in the same energy balance, solved apart from this code (the
      ! values are in degC; the two saturation curves differ by 0.1 % there and the bulbs by under 2 mK).
      ! Stull (2011)'s fit, whose stated range is -20 to 50 degC and 5-99 %, is not the reference below 0 degC:
      ! it is of the ice bulb, and it lies up to 1.7 K from the supercooled one (at -20 degC and 30 %), which is
      ! the ice bulb's difference and the fit's own error together.
      !---~---
      do j = 1, 6
         tc = COLD_AIR_C(j)
         rh = COLD_AIR_RH(j)
         tw = wet_bulb_temperature(t_kelvin + tc, rh_to_specific_humidity(rh, t_kelvin + tc, P), P) - t_kelvin
         call check('below freezing, the supercooled bulb of Murphy and Koop''s curve', tw, COLD_BULB_C(j), 3.0e-3_wp)
      end do
      !--- The root: its energy balance closes, it lies below the air's temperature and rises with humidity.
      t = t_kelvin + 1.0_wp
      prev = -huge(1.0_wp)
      do j = 1, 9
         q  = rh_to_specific_humidity(0.1_wp * real(j, wp), t, P)
         tw = wet_bulb_temperature(t, q, P)
         resid = moist_air_heat_capacity(q) * (t - tw) - latent_heat_vap(tw, 1.0_wp) * (sat_specific_humidity(tw, P) - q)
         call check('the wet bulb closes cp (T - Tw) = L (qs(Tw) - q)', resid, 0.0_wp, 5.0_wp)
         call check_true('it lies below the air''s temperature and above the last, drier air''s',                   &
                         tw < t .and. tw > prev, tw)
         prev = tw
      end do
   end subroutine test_wet_bulb

end program test_therm_lib
