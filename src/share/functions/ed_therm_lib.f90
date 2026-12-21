! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_therm_lib -- the thermodynamics the model's stores share, so each uses one formula:
! the specific energies of liquid, ice, vapour and canopy air in one datum and the energy
! -> temperature inverter with phase change (docs/science/soil_biophysics.md); moist
! air: saturation vapour pressure and humidity, VPD, the dry air's pressure, density and the gas
! constant (docs/science/ground_surface_layers.md eq. (19), docs/science/forcing.md eq. (11)); the
! canopy air per unit of dry air: mixing ratio, enthalpy and density
! (docs/science/canopy_air_space_biophysics.md, the three variables); the
! rain/snow split; the air at another height (docs/science/forcing.md §8); plant
! tissue heat capacity and energy (docs/science/vegetation_energy_dynamics.md eqs.
! (8)-(10)); soil heat: the thermal properties of a texture and the soil's conductivity
! and heat capacity (docs/science/soil_biophysics.md eqs. (9) and (11)); and the
! temperature response of enzyme rates (docs/science/plant_respiration.md eq. (5),
! docs/science/leaf_gas_exchange.md §2). The Johansen and CLM5 coefficients
! are fixed empirical constants, not model parameters.
!---~---
module ed_therm_lib
   use ed_kinds,       only : wp, ik
   use ed_constants,   only : tiny_num, cp_air, cp_vap, cp_liq, cp_ice, latent_heat_fusion,  &
                              latent_heat_vap_3ple,                                               &
                              t_3ple, tsupercool_liq, tsupercool_vap, r_dry, r_wv, es_3ple,        &
                              rho_h2o, k_water, k_ice, c2b, r_gas, t_ref_photo, safe_exp,      &
                              t_kelvin, grav, grav_head,                                            &
                              h2o_dry_ratio, virtual_temp_factor
   implicit none
   private

   !--- Energy datum: specific energies and the phase-change inverter.
   public :: internal_energy_to_temp, temp_to_internal_energy
   public :: latent_heat_vap, enthalpy_vapor, internal_energy_liquid, internal_energy_ice
   public :: precip_enthalpy, precip_phase, wet_bulb_temperature
   !--- Moist air.
   public :: sat_vapor_pressure, sat_specific_humidity, sat_vapor_pressure_temp_deriv, kelvin_humidity
   public :: sat_specific_humidity_temp_deriv, air_vpd, specific_humidity_to_vpd, vpd_to_vapor_pressure
   public :: vapor_pressure_to_specific_humidity, specific_humidity_to_vapor_pressure, rh_to_specific_humidity
   public :: dry_air_pressure, moist_gas_constant, moist_air_heat_capacity
   public :: air_density
   !--- The canopy air, per unit of dry air.
   public :: specific_humidity_to_mixing_ratio, mixing_ratio_to_specific_humidity
   public :: mixing_ratio_to_vapor_pressure, sat_mixing_ratio, dry_air_density
   public :: cas_temp_to_enthalpy, cas_enthalpy_to_temp, cas_heat_capacity
   !--- The air at another height.
   public :: lapse_air_temperature, lapse_pressure, lapse_specific_humidity, dry_adiabat_temperature
   public :: dry_adiabat_pressure
   !--- Plant tissue heat.
   public :: tissue_heat_capacity, tissue_dry_heat_capacity, tissue_temp_to_energy, tissue_energy_to_temp
   public :: tissue_surface_energy, tissue_surface_state, surface_water_energy, water_specific_energy
   !--- Soil heat.
   public :: soil_texture_to_thermal, soil_thermal_conductivity, soil_volumetric_heat_capacity
   public :: soil_saturated_conductivities, layer_thermal_conductivity
   !--- Temperature response of enzyme rates.
   public :: arrhenius_scale, peaked_arrhenius_scale, temp_response, low_temperature_limit
   public :: peaked_deactivation, temp_response_at
   public :: sat_specific_humidity_and_slope
   public :: kattge_knorr_entropy, kattge_knorr_jv_ratio
   public :: TEMP_RESPONSE_ARRHENIUS, TEMP_RESPONSE_PEAKED

   !---~---
   !   Mineral soil: the solids' conductivity by their quartz content, the geometric
   ! mean of quartz and the other minerals (Johansen 1975; Peters-Lidard et al. 1998,
   ! J. Atmos. Sci. 55:1209), the quartz taken as the sand; CLM5's solids heat capacity
   ! per sand and clay (Lawrence & Slater 2008; CLM5 technote 2.7.2); and the dry soil's
   ! conductivity from its bulk density (Johansen 1975). Grains are 2700 kg/m3.
   !---~---
   real(wp), parameter :: K_QUARTZ          = 7.7_wp      ! [W/m/K]    quartz
   real(wp), parameter :: K_OTHER_MINERALS  = 2.0_wp      ! [W/m/K]    the other minerals
   real(wp), parameter :: CV_SAND           = 2.128e6_wp  ! [J/m3/K]   sand grains
   real(wp), parameter :: CV_CLAY           = 2.385e6_wp  ! [J/m3/K]   clay grains
   real(wp), parameter :: CLM_GRAIN_DENSITY = 2700.0_wp   ! [kg/m3]
   !--- [-] Floor on the relative saturation, where Johansen's log10 form holds.
   real(wp), parameter :: SR_FLOOR = 0.05_wp

   !---~---
   !   The wet-bulb solve's bracket below the air temperature, and the temperature it stops at
   ! (a bisection, so the bracket is within the tolerance on return).
   !---~---
   real(wp),    parameter :: WET_BULB_SPAN_K = 50.0_wp   ! [K] the wet bulb lies within this of the air's temperature
   real(wp),    parameter :: WET_BULB_TOL_K  = 1.0e-6_wp ! [K] tolerance of the solve
   integer(ik), parameter :: WET_BULB_MAX_ITER = 60_ik   ! [-] most bisections (50 K / 2^60 is far below the tolerance)

   !--- The forms [leaf_physiology].temp_response_form selects.
   integer(ik), parameter :: TEMP_RESPONSE_ARRHENIUS = 1_ik  ! plain Arrhenius
   integer(ik), parameter :: TEMP_RESPONSE_PEAKED    = 2_ik  ! Arrhenius with high-temperature deactivation

contains

   !---~---
   !   Energy datum: the specific energies of liquid, ice and vapour, and the
   ! phase-change inverter (docs/science/soil_biophysics.md).
   !---~---

   !---~---
   !   Phase-change inverter: internal energy, water and dry heat capacity ->
   ! temperature and liquid fraction, per m3 of soil or per m2 of surface alike
   ! (docs/science/soil_biophysics.md). With no water the plateau is empty.
   !---~---
   elemental subroutine internal_energy_to_temp(uext, wmass, dry_hcap, temp, fliq)
      real(wp), intent(in)  :: uext, wmass, dry_hcap
      real(wp), intent(out) :: temp, fliq
      real(wp) :: u_freeze, u_melt
      u_freeze = (dry_hcap + wmass * cp_ice) * t_3ple
      u_melt   = u_freeze + wmass * latent_heat_fusion
      if (uext <= u_freeze) then                            ! all ice
         fliq = 0.0_wp
         temp = uext / (dry_hcap + wmass * cp_ice)
      else if (uext >= u_melt) then                         ! all liquid
         fliq = 1.0_wp
         temp = (uext + wmass * cp_liq * tsupercool_liq) / (dry_hcap + wmass * cp_liq)
      else                                                  ! mixed-phase plateau (wmass > 0 here)
         temp = t_3ple
         fliq = (uext - u_freeze) / (wmass * latent_heat_fusion)
      end if
   end subroutine internal_energy_to_temp

   !--- The inverse: temperature and liquid fraction -> internal energy.
   elemental function temp_to_internal_energy(dry_hcap, wmass, temp, fliq) result(uext)
      real(wp), intent(in) :: dry_hcap, wmass, temp, fliq
      real(wp)             :: uext
      uext = dry_hcap * temp + wmass * (fliq * cp_liq * (temp - tsupercool_liq)                &
                                        + (1.0_wp - fliq) * cp_ice * temp)
   end function temp_to_internal_energy

   !---~---
   !   Latent heat [J/kg] of the water that turns to vapour at temperature t_k, from Kirchhoff's
   ! law on the common datum, so it equals enthalpy_vapor less the source's own energy at t_k
   ! (docs/science/canopy_air_space_biophysics.md). Liquid vaporizes with
   ! latent_heat_vap_3ple + (cp_vap - cp_liq) (t_k - t_3ple), supercooled or not; ice sublimes with
   ! latent_heat_fusion + latent_heat_vap_3ple + (cp_vap - cp_ice) (t_k - t_3ple). The heat is their
   ! average weighted by fliq, the liquid share of the water that vaporizes.
   !---~---
   elemental function latent_heat_vap(t_k, fliq) result(l_v)
      real(wp), intent(in) :: t_k    ! [K]
      real(wp), intent(in) :: fliq   ! [-] liquid share of the vaporizing water
      real(wp)             :: l_v
      real(wp) :: l_liq, l_ice
      l_liq = latent_heat_vap_3ple + (cp_vap - cp_liq) * (t_k - t_3ple)
      l_ice = latent_heat_fusion + latent_heat_vap_3ple + (cp_vap - cp_ice) * (t_k - t_3ple)
      l_v   = fliq * l_liq + (1.0_wp - fliq) * l_ice
   end function latent_heat_vap

   !---~---
   !   Specific enthalpy of water vapour [J/kg] in the common datum, so a vapour flux
   ! carries its latent heat (docs/science/canopy_air_space_biophysics.md).
   !---~---
   elemental function enthalpy_vapor(t_k) result(h)
      real(wp), intent(in) :: t_k
      real(wp)             :: h
      h = cp_vap * (t_k - tsupercool_vap)
   end function enthalpy_vapor

   !--- Specific internal energy of liquid water [J/kg] (advected soil/xylem water).
   elemental function internal_energy_liquid(t_k) result(u)
      real(wp), intent(in) :: t_k
      real(wp)             :: u
      u = cp_liq * (t_k - tsupercool_liq)
   end function internal_energy_liquid

   !---~---
   !   Specific internal energy of ice [J/kg], zero at 0 K: the datum of the inverter's
   ! all-ice branch, so ice melting at t_3ple costs exactly latent_heat_fusion.
   !---~---
   elemental function internal_energy_ice(t_k) result(u)
      real(wp), intent(in) :: t_k
      real(wp)             :: u
      u = cp_ice * t_k
   end function internal_energy_ice

   !---~---
   !   The enthalpy precipitation brings, wherever it lands: rain as liquid at the air
   ! temperature above the canopy, snow as ice no warmer than freezing
   ! (docs/science/forcing.md §8). Rates give [W/m2], amounts [J/m2].
   !---~---
   elemental function precip_enthalpy(rain, snow, t_air) result(h)
      real(wp), intent(in) :: rain, snow   ! [kg/m2/s] or [kg/m2]
      real(wp), intent(in) :: t_air        ! [K] air temperature above the canopy
      real(wp)             :: h
      h = snow * internal_energy_ice(min(t_3ple, t_air)) + rain * internal_energy_liquid(t_air)
   end function precip_enthalpy

   !---~---
   !   The rain/snow split (docs/science/forcing.md eq. (12)): the share of the precipitation that
   ! falls as rain is a linear ramp in the temperature T_eff the phase follows, from 0 at t_snow (all
   ! snow at and below it) to 1 at t_rain (all rain at and above it); rainf + snowfall = the total.
   ! T_eff = (1 - w) T_air + w T_wet-bulb, so w = 0 follows the air's temperature and w = 1 the wet
   ! bulb's; the wet bulb is solved only when w > 0.
   !---~---
   elemental subroutine precip_phase(precip_total, tair_k, shv, p_pa, t_snow, t_rain, wet_bulb_weight, rainf, snowfall)
      real(wp), intent(in)  :: precip_total      ! [kg/m2/s] total precipitation
      real(wp), intent(in)  :: tair_k            ! [K] air temperature
      real(wp), intent(in)  :: shv               ! [kg/kg] air specific humidity (read when wet_bulb_weight > 0)
      real(wp), intent(in)  :: p_pa              ! [Pa] air pressure (read when wet_bulb_weight > 0)
      real(wp), intent(in)  :: t_snow, t_rain    ! [K] at and below t_snow all snow; at and above t_rain all rain
      real(wp), intent(in)  :: wet_bulb_weight   ! [-] w in [0, 1]: 0 the air's temperature, 1 the wet bulb's
      real(wp), intent(out) :: rainf, snowfall   ! [kg/m2/s]
      real(wp) :: t_eff, frac_liq
      t_eff = tair_k
      if (wet_bulb_weight > 0.0_wp) t_eff = (1.0_wp - wet_bulb_weight) * tair_k                            &
                                            + wet_bulb_weight * wet_bulb_temperature(tair_k, shv, p_pa)
      frac_liq = min(1.0_wp, max(0.0_wp, (t_eff - t_snow) / (t_rain - t_snow)))   ! clamp-ok: a share, the ramp's two ends
      rainf = frac_liq * precip_total
      snowfall = precip_total - rainf
   end subroutine precip_phase

   !---~---
   !   The wet-bulb temperature [K] of air at temperature t_k, specific humidity shv and pressure
   ! p_pa (docs/science/forcing.md eq. (12a)): the temperature Tw the air cools to by evaporating water
   ! into itself until it is saturated, c_p (T - Tw) = L_v(Tw) (q_sat(Tw, P) - q), found by bisection
   ! to WET_BULB_TOL_K. c_p is the moist air's at the record's humidity, L_v the liquid water's at
   ! Tw, and q_sat the liquid curve, so below freezing it is the wet bulb of supercooled water, not an
   ! ice bulb (the two differ by a few tenths of a kelvin near 0 degC). The residual falls with Tw,
   ! so the root is unique; the wet bulb lies below the air's temperature, and at saturation it is
   ! the air's.
   !---~---
   elemental function wet_bulb_temperature(t_k, shv, p_pa) result(t_wet)
      real(wp), intent(in) :: t_k, shv, p_pa   ! [K], [kg/kg], [Pa]
      real(wp)             :: t_wet            ! [K]
      real(wp) :: lo, hi, cp_moist
      integer(ik) :: it
      cp_moist = moist_air_heat_capacity(shv)
      t_wet = t_k
      if (sat_specific_humidity(t_k, p_pa) <= shv) return           ! saturated (or held to it): no cooling
      lo = t_k - WET_BULB_SPAN_K
      hi = t_k
      do it = 1_ik, WET_BULB_MAX_ITER
         t_wet = 0.5_wp * (lo + hi)
         if (cp_moist * (t_k - t_wet) - latent_heat_vap(t_wet, 1.0_wp) * (sat_specific_humidity(t_wet, p_pa) - shv) > 0.0_wp) then
            lo = t_wet                                                ! still too cold: the root is warmer
         else
            hi = t_wet
         end if
         if (hi - lo < WET_BULB_TOL_K) exit
      end do
      t_wet = 0.5_wp * (lo + hi)
   end function wet_bulb_temperature

   !---~---
   !   Moist air (docs/science/ground_surface_layers.md eq. (19), docs/science/forcing.md eq.
   ! (11)).
   !---~---

   !---~---
   !   Saturation vapour pressure [Pa] (docs/science/ground_surface_layers.md eq. (19)): Ambaum
   ! (2020) over liquid and over ice, blended by the liquid fraction fliq. Without fliq it is
   ! over liquid, as dewpoint and VPD need (docs/science/forcing.md §7).
   !---~---
   elemental function sat_vapor_pressure(t_k, fliq) result(esat)
      real(wp), intent(in)           :: t_k
      real(wp), intent(in), optional :: fliq    ! liquid fraction of the surface (absent = 1, all liquid)
      real(wp)                       :: esat, e_liq, e_ice, slope, fl
      call sat_phase(t_k, 1.0_wp, e_liq, slope)
      esat = e_liq
      if (present(fliq)) then
         fl = min(1.0_wp, max(0.0_wp, fliq))
         if (fl < 1.0_wp) then
            call sat_phase(t_k, 0.0_wp, e_ice, slope)
            esat = fl * e_liq + (1.0_wp - fl) * e_ice
         end if
      end if
   end function sat_vapor_pressure

   !---~---
   !   The saturation vapour pressure e [Pa] over one phase (phase = 1 liquid, 0 ice) and its
   ! slope de/dT [Pa/K] (docs/science/ground_surface_layers.md eqs. (19), (20)). The latent heat is the
   ! Kirchhoff L(T) of latent_heat_vap, so the slope is the Clausius-Clapeyron equation
   ! e L / (Rv T**2) by construction, and both phases meet at es_3ple at t_3ple.
   !---~---
   elemental subroutine sat_phase(t_k, phase, e_sat, de_sat)
      real(wp), intent(in)  :: t_k, phase
      real(wp), intent(out) :: e_sat, de_sat
      real(wp) :: l_ref, l_now, c_cond
      c_cond = phase * cp_liq + (1.0_wp - phase) * cp_ice
      l_ref  = latent_heat_vap(t_3ple, phase)
      l_now  = latent_heat_vap(t_k, phase)
      e_sat  = es_3ple * (t_3ple / t_k) ** ((c_cond - cp_vap) / r_wv)                            &
             * safe_exp(l_ref / (r_wv * t_3ple) - l_now / (r_wv * t_k))
      de_sat = e_sat * l_now / (r_wv * t_k * t_k)
   end subroutine sat_phase

   !---~---
   !   Saturation specific humidity [kg/kg]: q = eps e / (p - (1 - eps) e), eps
   ! h2o_dry_ratio, the conversion of docs/science/forcing.md eq. (11).
   !---~---
   elemental function sat_specific_humidity(t_k, p_pa, fliq) result(qs)
      real(wp), intent(in)           :: t_k, p_pa
      real(wp), intent(in), optional :: fliq
      real(wp)                       :: qs, esat
      if (present(fliq)) then
         esat = sat_vapor_pressure(t_k, fliq)
      else
         esat = sat_vapor_pressure(t_k)
      end if
      qs   = vapor_pressure_to_specific_humidity(esat, p_pa)
   end function sat_specific_humidity

   !---~---
   !   Specific humidity [kg/kg] of air at pressure p_pa holding vapour at pressure e_vap
   ! [Pa]: q = eps e / (p - (1 - eps) e), eps = h2o_dry_ratio (docs/science/forcing.md
   ! eq. (11)).
   !---~---
   elemental real(wp) function vapor_pressure_to_specific_humidity(e_vap, p_pa) result(q)
      real(wp), intent(in) :: e_vap, p_pa
      q = h2o_dry_ratio * e_vap / max(p_pa - (1.0_wp - h2o_dry_ratio) * e_vap, tiny_num)
   end function vapor_pressure_to_specific_humidity

   !---~---
   !   Its inverse: the vapour pressure [Pa] of air at pressure p_pa holding specific
   ! humidity q, e = q p / (eps + (1 - eps) q).
   !---~---
   elemental real(wp) function specific_humidity_to_vapor_pressure(q, p_pa) result(e_vap)
      real(wp), intent(in) :: q, p_pa
      e_vap = q * p_pa / max(h2o_dry_ratio + (1.0_wp - h2o_dry_ratio) * q, tiny_num)
   end function specific_humidity_to_vapor_pressure

   !---~---
   !   Specific humidity [kg/kg] from relative humidity (a fraction, held to [0, 1]) at
   ! temperature t_k and pressure p_pa, over liquid water.
   !---~---
   elemental real(wp) function rh_to_specific_humidity(rh, t_k, p_pa) result(q)
      real(wp), intent(in) :: rh, t_k, p_pa
      q = vapor_pressure_to_specific_humidity(min(1.0_wp, max(0.0_wp, rh)) * sat_vapor_pressure(t_k), p_pa)
   end function rh_to_specific_humidity

   !---~---
   !   The slope d(e_sat)/dT [Pa/K], at fixed fliq: on the plateau at the triple point, where fliq
   ! changes, the temperature is pinned at the triple point.
   !---~---
   elemental function sat_vapor_pressure_temp_deriv(t_k, fliq) result(desat)
      real(wp), intent(in)           :: t_k
      real(wp), intent(in), optional :: fliq
      real(wp)                       :: desat, fl, e_sat, d_ice
      call sat_phase(t_k, 1.0_wp, e_sat, desat)
      if (present(fliq)) then
         fl = min(1.0_wp, max(0.0_wp, fliq))
         if (fl < 1.0_wp) then
            call sat_phase(t_k, 0.0_wp, e_sat, d_ice)
            desat = fl * desat + (1.0_wp - fl) * d_ice
         end if
      end if
   end function sat_vapor_pressure_temp_deriv

   !---~---
   !   The slope d(q_sat)/dT [1/K] for the latent-flux linearizations
   ! (docs/science/vegetation_energy_dynamics.md eq. (2)).
   !---~---
   elemental function sat_specific_humidity_temp_deriv(t_k, p_pa, fliq) result(dqsdt)
      real(wp), intent(in)           :: t_k, p_pa
      real(wp), intent(in), optional :: fliq
      real(wp)                       :: dqsdt, esat, desat
      if (present(fliq)) then
         esat  = sat_vapor_pressure(t_k, fliq)
         desat = sat_vapor_pressure_temp_deriv(t_k, fliq)
      else
         esat  = sat_vapor_pressure(t_k)
         desat = sat_vapor_pressure_temp_deriv(t_k)
      end if
      dqsdt = h2o_dry_ratio * p_pa / max((p_pa - (1.0_wp - h2o_dry_ratio) * esat) ** 2, tiny_num) * desat
   end function sat_specific_humidity_temp_deriv

   !---~---
   !   Saturation specific humidity and its temperature derivative together, as
   ! sat_specific_humidity and sat_specific_humidity_temp_deriv give them, from one evaluation
   ! of each phase's saturation vapour pressure (sat_phase) instead of three.
   !---~---
   elemental subroutine sat_specific_humidity_and_slope(t_k, p_pa, qs, dqsdt, fliq)
      real(wp), intent(in)           :: t_k, p_pa   ! [K], [Pa]
      real(wp), intent(out)          :: qs          ! [kg/kg]
      real(wp), intent(out)          :: dqsdt       ! [kg/kg/K]
      real(wp), intent(in), optional :: fliq        ! liquid fraction of the surface (absent = 1, all liquid)
      real(wp) :: esat, desat, e_ice, d_ice, fl
      call sat_phase(t_k, 1.0_wp, esat, desat)
      if (present(fliq)) then
         fl = min(1.0_wp, max(0.0_wp, fliq))
         if (fl < 1.0_wp) then
            call sat_phase(t_k, 0.0_wp, e_ice, d_ice)
            esat  = fl * esat  + (1.0_wp - fl) * e_ice
            desat = fl * desat + (1.0_wp - fl) * d_ice
         end if
      end if
      qs    = vapor_pressure_to_specific_humidity(esat, p_pa)
      dqsdt = h2o_dry_ratio * p_pa / max((p_pa - (1.0_wp - h2o_dry_ratio) * esat) ** 2, tiny_num) * desat
   end subroutine sat_specific_humidity_and_slope

   !---~---
   !   The humidity of the air in equilibrium with liquid water held at potential psi (Kelvin's
   ! law), as a share of its saturation over free water: exp(g psi / (R_v T)), psi as a head in
   ! metres of water. It is 1 at psi = 0 and falls with the potential: at -2 MPa and 25 C, 0.9856.
   ! The leaf's evaporating sites and the soil's pores hold it (docs/science/leaf_gas_exchange.md
   ! eq. (8a)); free water, on a leaf or the ground, holds 1.
   !---~---
   elemental pure function kelvin_humidity(psi, t_k) result(h)
      real(wp), intent(in) :: psi   ! [MPa] the water's potential (<= 0)
      real(wp), intent(in) :: t_k   ! [K] its temperature
      real(wp)             :: h     ! [-] the humidity as a share of saturation
      h = safe_exp(psi / grav_head * grav / (r_wv * t_k))
   end function kelvin_humidity

   !--- VPD [Pa] from temperature and the actual vapour pressure.
   pure elemental real(wp) function air_vpd(temp, e_vap) result(vpd)
      real(wp), intent(in) :: temp    ! [K]
      real(wp), intent(in) :: e_vap   ! [Pa] actual vapour pressure
      vpd = max(0.0_wp, sat_vapor_pressure(temp) - e_vap)
   end function air_vpd

   !---~---
   !   The inverse of air_vpd: the vapour pressure [Pa] of air whose deficit to saturation
   ! at temperature temp is vpd, e = e_sat(temp) - vpd.
   !---~---
   pure elemental real(wp) function vpd_to_vapor_pressure(temp, vpd) result(e_vap)
      real(wp), intent(in) :: temp    ! [K]
      real(wp), intent(in) :: vpd     ! [Pa] the deficit to saturation at temp
      e_vap = sat_vapor_pressure(temp) - vpd
   end function vpd_to_vapor_pressure

   !---~---
   !   The dry air's partial pressure [Pa] in moist air at pressure p_pa holding vapour at
   ! pressure e_vap, p - e. A gas stated as a mole fraction of dry air, as CO2 and O2 are, has
   ! that fraction of this pressure as its partial pressure
   ! (docs/science/leaf_gas_exchange.md eq. (3)).
   !---~---
   pure elemental real(wp) function dry_air_pressure(p_pa, e_vap) result(p_dry)
      real(wp), intent(in) :: p_pa    ! [Pa] the air's pressure
      real(wp), intent(in) :: e_vap   ! [Pa] its vapour pressure
      p_dry = p_pa - e_vap
   end function dry_air_pressure

   !---~---
   !   VPD [Pa] from temperature, specific humidity and pressure. The vapour pressure e
   ! = q p / (eps + (1 - eps) q) is the exact inverse of docs/science/forcing.md eq.
   ! (11), so a saturated forcing record reads back as VPD = 0.
   !---~---
   pure elemental real(wp) function specific_humidity_to_vpd(temp, shv, pressure) result(vpd)
      real(wp), intent(in) :: temp      ! [K]
      real(wp), intent(in) :: shv       ! [kg/kg] specific humidity
      real(wp), intent(in) :: pressure  ! [Pa]
      real(wp) :: e_vap
      e_vap = specific_humidity_to_vapor_pressure(shv, pressure)
      vpd   = air_vpd(temp, e_vap)
   end function specific_humidity_to_vpd

   !--- Moist-air density [kg/m3], p / (R_m T) (moist_gas_constant).
   elemental function air_density(t_k, p_pa, shv) result(rho)
      real(wp), intent(in) :: t_k, p_pa, shv
      real(wp)             :: rho
      rho = p_pa / (moist_gas_constant(shv) * t_k)
   end function air_density

   !---~---
   !   The gas constant of moist air [J/kg/K] holding specific humidity shv,
   ! R_m = R_d (1 + (R_v/R_d - 1) q) (docs/science/forcing.md eq. (13)): R_m T = R_d T_v, the
   ! virtual temperature's form of the same law.
   !---~---
   elemental real(wp) function moist_gas_constant(shv) result(r_moist)
      real(wp), intent(in) :: shv   ! [kg/kg]
      r_moist = r_dry * (1.0_wp + virtual_temp_factor * shv)
   end function moist_gas_constant

   !---~---
   !   The specific heat of moist air [J/kg/K] per kg of moist air, (1 - q) c_p,dry + q c_p,vap:
   ! with the moist-air density, the c_p of a sensible flux between a surface and the air
   ! (rho c_p is the same product as the dry-air density times cas_heat_capacity), and the wet
   ! bulb's (docs/science/forcing.md eq. (12a)).
   !---~---
   elemental function moist_air_heat_capacity(shv) result(cp_moist)
      real(wp), intent(in) :: shv      ! [kg/kg] specific humidity
      real(wp)             :: cp_moist
      cp_moist = (1.0_wp - shv) * cp_air + shv * cp_vap
   end function moist_air_heat_capacity

   !---~---
   !   The canopy air, per unit of dry air (docs/science/canopy_air_space_biophysics.md, the
   ! three variables). Dry air is what the canopy air conserves: no surface emits any and none
   ! crosses its top on net, so its humidity is the mixing ratio r [kg vapour / kg dry air] and
   ! its enthalpy is per kg of dry air. The surfaces read specific humidity q, converted here.
   !---~---

   !--- Mixing ratio [kg vapour / kg dry air] from specific humidity [kg vapour / kg moist air], r = q / (1 - q).
   elemental real(wp) function specific_humidity_to_mixing_ratio(shv) result(mixr)
      real(wp), intent(in) :: shv
      mixr = shv / (1.0_wp - shv)
   end function specific_humidity_to_mixing_ratio

   !--- Its inverse: specific humidity [kg/kg moist air] from mixing ratio, q = r / (1 + r).
   elemental real(wp) function mixing_ratio_to_specific_humidity(mixr) result(shv)
      real(wp), intent(in) :: mixr
      shv = mixr / (1.0_wp + mixr)
   end function mixing_ratio_to_specific_humidity

   !---~---
   !   The vapour pressure [Pa] of air at pressure p_pa holding mixing ratio r,
   ! e = r p / (eps + r), eps = h2o_dry_ratio: specific_humidity_to_vapor_pressure at q = r / (1 + r).
   !---~---
   elemental real(wp) function mixing_ratio_to_vapor_pressure(mixr, p_pa) result(e_vap)
      real(wp), intent(in) :: mixr, p_pa
      e_vap = mixr * p_pa / max(h2o_dry_ratio + mixr, tiny_num)
   end function mixing_ratio_to_vapor_pressure

   !---~---
   !   Saturation mixing ratio [kg vapour / kg dry air]: the saturation specific humidity as a
   ! mixing ratio, r = eps e_sat / (p - e_sat), the conversion the canopy air's condensation
   ! applies to the saturation the tissues saw (surface_derivs).
   !---~---
   elemental function sat_mixing_ratio(t_k, p_pa, fliq) result(rs)
      real(wp), intent(in)           :: t_k, p_pa
      real(wp), intent(in), optional :: fliq
      real(wp)                       :: rs
      rs = specific_humidity_to_mixing_ratio(sat_specific_humidity(t_k, p_pa, fliq))
   end function sat_mixing_ratio

   !---~---
   !   The density of the dry air in moist air [kg dry air/m3], (p - e) / (R_d T): the moist-air
   ! density (air_density) times 1 - q. With the depth it is the canopy air's dry-air mass, and
   ! with the friction velocity its exchange with the atmosphere
   ! (docs/science/canopy_air_space_biophysics.md eq. (1), docs/science/canopy_aerodynamics.md
   ! eq. (6)).
   !---~---
   elemental function dry_air_density(t_k, p_pa, mixr) result(rho_dry)
      real(wp), intent(in) :: t_k, p_pa, mixr
      real(wp)             :: rho_dry
      rho_dry = dry_air_pressure(p_pa, mixing_ratio_to_vapor_pressure(mixr, p_pa)) / (r_dry * t_k)
   end function dry_air_density

   !---~---
   !   Canopy-air enthalpy per kg of dry air [J/kg dry air] from temperature and mixing ratio,
   ! h = c_p,dry T + r c_p,vap (T - T_scv): dry air from 0 K, vapour in the common datum
   ! (docs/science/canopy_air_space_biophysics.md, the three variables). It is 1 + r times the
   ! enthalpy per kg of moist air, so the datum is the moist air's.
   !---~---
   elemental function cas_temp_to_enthalpy(t_k, mixr) result(enth)
      real(wp), intent(in) :: t_k, mixr
      real(wp)             :: enth
      enth = cp_air * t_k + mixr * cp_vap * (t_k - tsupercool_vap)
   end function cas_temp_to_enthalpy

   !--- The inverse: canopy-air temperature [K] from its enthalpy per kg of dry air and mixing ratio.
   elemental function cas_enthalpy_to_temp(enth, mixr) result(t_k)
      real(wp), intent(in) :: enth, mixr
      real(wp)             :: t_k
      t_k = (enth + mixr * cp_vap * tsupercool_vap) / cas_heat_capacity(mixr)
   end function cas_enthalpy_to_temp

   !---~---
   !   The canopy air's heat capacity per kg of dry air [J/kg dry air/K], the slope of
   ! cas_temp_to_enthalpy in temperature at fixed mixing ratio, c_p,dry + r c_p,vap: at the
   ! atmosphere's mixing ratio, the c_p of the sensible heat the canopy air exchanges with it
   ! (docs/science/canopy_air_space_biophysics.md eq. (1a)).
   !---~---
   elemental function cas_heat_capacity(mixr) result(cp_cas)
      real(wp), intent(in) :: mixr     ! [kg/kg dry air] mixing ratio
      real(wp)             :: cp_cas
      cp_cas = cp_air + mixr * cp_vap
   end function cas_heat_capacity

   !---~---
   !   The air at another height (docs/science/forcing.md §8): the temperature, pressure
   ! and humidity a linear lapse gives a site dz above the air it is taken from, and
   ! the temperature dz above along the dry adiabat.
   !---~---

   !---~---
   !   Linear environmental lapse of air temperature (docs/science/forcing.md eq.
   ! (13)). dz = site - grid; gamma > 0 cools with height.
   !---~---
   elemental function lapse_air_temperature(tair_grid, dz, gamma) result(tair_site)
      real(wp), intent(in) :: tair_grid, dz, gamma
      real(wp) :: tair_site
      tair_site = tair_grid - gamma * dz
   end function lapse_air_temperature

   !---~---
   !   Hypsometric pressure of moist air under the same linear T(z), so P and T stay
   ! ideal-gas consistent: P_site = P_grid (T_site/T_grid)^(g/(R_m gamma)), or
   ! exp(-g dz/(R_m T)) as gamma -> 0, with R_m the moist-air gas constant of the air's
   ! humidity shv, held along the path (docs/science/forcing.md eq. (13)).
   !---~---
   elemental function lapse_pressure(psurf_grid, tair_grid, dz, gamma, shv) result(psurf_site)
      real(wp), intent(in) :: psurf_grid, tair_grid, dz, gamma
      real(wp), intent(in) :: shv   ! [kg/kg] specific humidity of the air
      real(wp) :: psurf_site, tair_site
      real(wp), parameter :: LAPSE_GAMMA_MIN = 1.0e-6_wp
      if (abs(gamma) > LAPSE_GAMMA_MIN) then
         tair_site  = tair_grid - gamma * dz
         psurf_site = psurf_grid * (tair_site / tair_grid) ** (grav / (moist_gas_constant(shv) * gamma))
      else
         psurf_site = psurf_grid * exp(-grav * dz / (moist_gas_constant(shv) * tair_grid))
      end if
   end function lapse_pressure

   !---~---
   !   Specific humidity at the site, holding relative humidity across the lapse
   ! (docs/science/forcing.md eq. (14)); holding q would dry a site below its cell.
   !---~---
   elemental function lapse_specific_humidity(q_grid, t_grid, p_grid, t_site, p_site) result(q_site)
      real(wp), intent(in) :: q_grid, t_grid, p_grid, t_site, p_site
      real(wp) :: q_site, e, rh
      e      = specific_humidity_to_vapor_pressure(max(q_grid, 0.0_wp), p_grid)
      rh     = e / sat_vapor_pressure(t_grid)
      q_site = rh_to_specific_humidity(rh, t_site, p_site)
   end function lapse_specific_humidity

   !---~---
   !   Air temperature dz above, along the dry adiabat: T - (g/cp) dz, which conserves
   ! the potential temperature theta = T + (g/cp) z (docs/science/forcing.md eq. (15)).
   !---~---
   elemental real(wp) function dry_adiabat_temperature(t_k, dz) result(t_dz)
      real(wp), intent(in) :: t_k, dz
      t_dz = t_k - (grav / cp_air) * dz
   end function dry_adiabat_temperature

   !---~---
   !   Air pressure dz above the air at (p_pa, t_k), under the temperature of the same dry adiabat:
   ! the hydrostatic integral of moist air holding shv under that linear temperature,
   ! p (T(dz)/T)**(cp/R_m) (docs/science/forcing.md eq. (15)).
   !---~---
   elemental real(wp) function dry_adiabat_pressure(p_pa, t_k, dz, shv) result(p_dz)
      real(wp), intent(in) :: p_pa, t_k, dz
      real(wp), intent(in) :: shv   ! [kg/kg] specific humidity of the air
      p_dz = p_pa * (dry_adiabat_temperature(t_k, dz) / t_k) ** (cp_air / moist_gas_constant(shv))
   end function dry_adiabat_pressure

   !--- Plant tissue heat (docs/science/vegetation_energy_dynamics.md eqs. (8)-(10)).

   !---~---
   !   A tissue's heat capacity [J/m2/K]: its dry matter plus the liquid water it holds
   ! (docs/science/vegetation_energy_dynamics.md eq. (8)).
   !---~---
   elemental pure real(wp) function tissue_heat_capacity(nplant, carbon, c_dry, water) result(cap)
      real(wp), intent(in) :: nplant   ! [plant/m2]
      real(wp), intent(in) :: carbon   ! [kgC/plant] the tissue's carbon
      real(wp), intent(in) :: c_dry    ! [J/kg/K]    specific heat of its dry matter
      real(wp), intent(in) :: water    ! [kg/plant]  the water it holds
      cap = tissue_dry_heat_capacity(nplant, carbon, c_dry) + water * nplant * cp_liq
   end function tissue_heat_capacity

   !---~---
   !   The dry part of a tissue's heat capacity [J/m2/K]: its carbon as dry mass, at
   ! its dry specific heat (tissue_c_leaf or tissue_c_wood_dry).
   !---~---
   elemental pure real(wp) function tissue_dry_heat_capacity(nplant, carbon, c_dry) result(cap)
      real(wp), intent(in) :: nplant   ! [plant/m2]
      real(wp), intent(in) :: carbon   ! [kgC/plant] the tissue's carbon
      real(wp), intent(in) :: c_dry    ! [J/kg/K]    specific heat of its dry matter
      cap = carbon * nplant * c2b * c_dry
   end function tissue_dry_heat_capacity

   !---~---
   !   A tissue's internal energy [J per plant, or per m2 with per-m2 inputs], with its
   ! water liquid at any temperature, since a live tissue is taken not to freeze
   ! (docs/science/vegetation_energy_dynamics.md eq. (9)).
   !---~---
   elemental pure real(wp) function tissue_temp_to_energy(dry_hcap, wmass, temp) result(e)
      real(wp), intent(in) :: dry_hcap   ! [J/K]  dry heat capacity
      real(wp), intent(in) :: wmass      ! [kg]   the water it holds
      real(wp), intent(in) :: temp       ! [K]
      e = dry_hcap * temp + wmass * cp_liq * (temp - tsupercool_liq)
   end function tissue_temp_to_energy

   !---~---
   !   The inverse (eq. (10)): the temperature of a tissue holding energy e. A tissue
   ! with neither dry matter nor water has no temperature of its own, and the caller
   ! gives it its parent's.
   !---~---
   elemental pure real(wp) function tissue_energy_to_temp(e, wmass, dry_hcap) result(temp)
      real(wp), intent(in) :: e          ! [J]
      real(wp), intent(in) :: wmass      ! [kg]
      real(wp), intent(in) :: dry_hcap   ! [J/K]
      temp = (e + wmass * cp_liq * tsupercool_liq) / (dry_hcap + wmass * cp_liq)
   end function tissue_energy_to_temp

   !---~---
   !   [J/kg] The specific internal energy of surface water of liquid fraction fliq at temp [K]:
   ! what a tissue's energy holds for each kilogram of it.
   !---~---
   elemental pure real(wp) function surface_water_energy(temp, fliq) result(u)
      real(wp), intent(in) :: temp, fliq   ! [K], [-]
      u = fliq * internal_energy_liquid(temp) + (1.0_wp - fliq) * internal_energy_ice(temp)
   end function surface_water_energy

   !--- [J/kg] Water's specific internal energy at a temperature and liquid fraction (the inverter's datum).
   elemental function water_specific_energy(temp, fliq) result(u)
      real(wp), intent(in) :: temp, fliq   ! [K], [-]
      real(wp) :: u
      u = fliq * internal_energy_liquid(temp) + (1.0_wp - fliq) * cp_ice * temp
   end function water_specific_energy

   !---~---
   !   A tissue's internal energy with the surface water it carries, w_surf of liquid fraction fliq
   ! (docs/science/vegetation_energy_dynamics.md eq. (9)): its own water liquid, the surface water
   ! a mixture of ice and liquid, as the ground's water layer is. All liquid, the two waters are
   ! one, summed as tissue_temp_to_energy sums a tissue's water.
   !---~---
   elemental pure real(wp) function tissue_surface_energy(dry_hcap, wmass, w_surf, temp, fliq) result(e)
      real(wp), intent(in) :: dry_hcap   ! [J/K] dry heat capacity
      real(wp), intent(in) :: wmass      ! [kg]  the water it holds
      real(wp), intent(in) :: w_surf     ! [kg]  the surface water it carries
      real(wp), intent(in) :: temp       ! [K]
      real(wp), intent(in) :: fliq       ! [-]   the surface water's liquid fraction
      if (fliq >= 1.0_wp) then
         e = tissue_temp_to_energy(dry_hcap, wmass + w_surf, temp)
      else
         e = tissue_temp_to_energy(dry_hcap, wmass, temp)                                              &
             + w_surf * (fliq * cp_liq * (temp - tsupercool_liq) + (1.0_wp - fliq) * cp_ice * temp)
      end if
   end function tissue_surface_energy

   !---~---
   !   The inverse (eq. (10)): the temperature of a tissue holding energy e, and its surface water's
   ! liquid fraction. The surface water is ice below t_3ple and liquid above it, and on the plateau
   ! at t_3ple its liquid fraction carries the energy, as the water layer's does
   ! (internal_energy_to_temp, its own water a dry heat capacity); on the liquid line it is
   ! tissue_energy_to_temp with all its water. Without surface water the liquid fraction is the
   ! phase surface water would take: 1 above t_3ple, 0 at and below it. A tissue with neither dry
   ! matter nor water has no temperature of its own, and the caller gives it its parent's.
   !---~---
   elemental pure subroutine tissue_surface_state(e, wmass, w_surf, dry_hcap, temp, fliq)
      real(wp), intent(in)  :: e          ! [J]
      real(wp), intent(in)  :: wmass      ! [kg]  the water it holds
      real(wp), intent(in)  :: w_surf     ! [kg]  the surface water it carries
      real(wp), intent(in)  :: dry_hcap   ! [J/K]
      real(wp), intent(out) :: temp       ! [K]
      real(wp), intent(out) :: fliq       ! [-]
      if (e >= tissue_surface_energy(dry_hcap, wmass, w_surf, t_3ple, 1.0_wp)) then
         temp = tissue_energy_to_temp(e, wmass + w_surf, dry_hcap)
         fliq = 1.0_wp
      else
         call internal_energy_to_temp(e + wmass * cp_liq * tsupercool_liq, w_surf, dry_hcap + wmass * cp_liq, &
                                      temp, fliq)
      end if
   end subroutine tissue_surface_state

   !--- Soil heat (docs/science/soil_biophysics.md §The soil thermal column).

   !---~---
   !   The thermal properties of one soil layer (docs/science/soil_biophysics.md eq. (9)).
   ! The solids conduct by their quartz, the sand's share of the fine earth: silt and clay
   ! count with the other minerals. One value for the other minerals, where Peters-Lidard
   ! et al. take 3.0 W/m/K below 20 % quartz, keeps the conductivity from jumping at 20 %
   ! sand. The heat capacity holds the solids only, since the model counts the water and ice
   ! itself; it weighs sand and clay alone, so a layer needs some of either: check_soil
   ! refuses one without.
   !---~---
   elemental subroutine soil_texture_to_thermal(sand, clay, theta_sat, k_solid, k_dry, dry_cvol)
      real(wp), intent(in)  :: sand       ! [%]      sand share of the fine earth
      real(wp), intent(in)  :: clay       ! [%]      clay share of the fine earth
      real(wp), intent(in)  :: theta_sat  ! [m3/m3]  porosity of the layer
      real(wp), intent(out) :: k_solid    ! [W/m/K]  conductivity of the soil solids
      real(wp), intent(out) :: k_dry      ! [W/m/K]  conductivity of the dry soil
      real(wp), intent(out) :: dry_cvol   ! [J/m3/K] heat capacity of the solids per layer volume
      real(wp) :: bulk_density, quartz
      quartz       = 0.01_wp * sand                                    ! [-] quartz share of the solids
      k_solid      = K_QUARTZ**quartz * K_OTHER_MINERALS**(1.0_wp - quartz)
      bulk_density = CLM_GRAIN_DENSITY * (1.0_wp - theta_sat)
      k_dry        = (0.135_wp*bulk_density + 64.7_wp) / (CLM_GRAIN_DENSITY - 0.947_wp*bulk_density)
      dry_cvol     = (CV_SAND*sand + CV_CLAY*clay) / (sand + clay) * (1.0_wp - theta_sat)
   end subroutine soil_texture_to_thermal

   !---~---
   !   Soil thermal conductivity [W/m/K], Johansen's made ice-aware
   ! (docs/science/soil_biophysics.md eq. (11)).
   !---~---
   elemental function soil_thermal_conductivity(theta, fliq, theta_sat, k_solid, k_dry) result(kappa)
      real(wp), intent(in) :: theta, fliq, theta_sat, k_solid, k_dry
      real(wp)             :: kappa, k_sat_liq, k_sat_ice
      call soil_saturated_conductivities(theta_sat, k_solid, k_sat_liq, k_sat_ice)
      kappa = layer_thermal_conductivity(theta, fliq, theta_sat, k_solid, k_dry, k_sat_liq, k_sat_ice)
   end function soil_thermal_conductivity

   !---~---
   !   A layer's saturated conductivity [W/m/K] all liquid and all ice: the geometric mean of its
   ! solids and its pores' water in that phase, a property of the layer (soil_profile_t's).
   !---~---
   elemental subroutine soil_saturated_conductivities(theta_sat, k_solid, k_sat_liq, k_sat_ice)
      real(wp), intent(in)  :: theta_sat, k_solid        ! [m3/m3], [W/m/K]
      real(wp), intent(out) :: k_sat_liq, k_sat_ice      ! [W/m/K]
      k_sat_liq = k_solid ** (1.0_wp - theta_sat) * k_water ** theta_sat
      k_sat_ice = k_solid ** (1.0_wp - theta_sat) * k_ice ** theta_sat
   end subroutine soil_saturated_conductivities

   !---~---
   !   soil_thermal_conductivity with the layer's saturated conductivities given
   ! (soil_saturated_conductivities): a layer all liquid or all ice reads its own; one partly
   ! frozen forms the geometric mean of its solids, liquid and ice.
   !---~---
   elemental function layer_thermal_conductivity(theta, fliq, theta_sat, k_solid, k_dry, k_sat_liq, k_sat_ice)   &
                      result(kappa)
      real(wp), intent(in) :: theta, fliq, theta_sat, k_solid, k_dry   ! [m3/m3], [-], [m3/m3], [W/m/K], [W/m/K]
      real(wp), intent(in) :: k_sat_liq, k_sat_ice                     ! [W/m/K]
      real(wp)             :: kappa, s_r, k_e, kappa_sat
      s_r = min(max(theta / max(theta_sat, tiny_num), SR_FLOOR), 1.0_wp)      ! relative saturation
      !--- Kersten number: Johansen's log form unfrozen, Farouki's linear frozen.
      k_e = fliq * (log10(s_r) + 1.0_wp) + (1.0_wp - fliq) * s_r
      k_e = min(max(k_e, 0.0_wp), 1.0_wp)
      !--- Saturated conductivity: the geometric mean of solids, liquid and ice.
      if (fliq >= 1.0_wp) then
         kappa_sat = k_sat_liq
      else if (fliq <= 0.0_wp) then
         kappa_sat = k_sat_ice
      else
         kappa_sat = k_solid ** (1.0_wp - theta_sat)                                         &
                     * k_water ** (theta_sat * fliq) * k_ice ** (theta_sat * (1.0_wp - fliq))
      end if
      kappa = k_e * kappa_sat + (1.0_wp - k_e) * k_dry
   end function layer_thermal_conductivity

   !--- Soil volumetric heat capacity [J/m3/K]: the solids plus the water and ice.
   elemental function soil_volumetric_heat_capacity(theta, fliq, dry_cvol) result(c_eff)
      real(wp), intent(in) :: theta, fliq, dry_cvol
      real(wp)             :: c_eff
      c_eff = dry_cvol + theta * rho_h2o * (fliq * cp_liq + (1.0_wp - fliq) * cp_ice)
   end function soil_volumetric_heat_capacity

   !---~---
   !   Temperature response of enzyme rates: how a rate scales from its 25 degC value
   ! (t_ref_photo) to the tissue temperature, by the plain Arrhenius form or the
   ! peaked form, which adds a high-temperature deactivation (Medlyn et al. 2002;
   ! docs/science/plant_respiration.md eq. (5)). Leaf gas exchange and stem and root
   ! respiration all scale through these routines, so the tissues share one thermal
   ! shape; docs/science/leaf_gas_exchange.md §2 says which rate takes which form.
   !---~---

   !--- Plain Arrhenius: k25 exp[Ea/(R Tref) (1 - Tref/T)], Tref = t_ref_photo.
   elemental pure function arrhenius_scale(k25, ea, t_leaf) result(k)
      real(wp), intent(in) :: k25       ! value at the reference temperature
      real(wp), intent(in) :: ea        ! [J/mol] activation energy
      real(wp), intent(in) :: t_leaf    ! [K] tissue temperature
      real(wp)             :: k
      k = k25 * safe_exp(ea / (r_gas * t_ref_photo) * (1.0_wp - t_ref_photo / t_leaf))
   end function arrhenius_scale

   !---~---
   !   Peaked Arrhenius: the Arrhenius rise times a high-temperature deactivation,
   ! normalised so k(t_ref_photo) = k25.
   !---~---
   elemental pure function peaked_arrhenius_scale(k25, ea, hd, ds, t_leaf) result(k)
      real(wp), intent(in) :: k25       ! value at the reference temperature
      real(wp), intent(in) :: ea        ! [J/mol]   activation energy
      real(wp), intent(in) :: hd        ! [J/mol]   deactivation energy
      real(wp), intent(in) :: ds        ! [J/mol/K] entropy term
      real(wp), intent(in) :: t_leaf    ! [K] tissue temperature
      real(wp)             :: k, fh_ref, fh_leaf
      fh_ref  = peaked_deactivation(hd, ds, t_ref_photo)
      fh_leaf = peaked_deactivation(hd, ds, t_leaf)
      k = arrhenius_scale(k25, ea, t_leaf) * fh_ref / fh_leaf
   end function peaked_arrhenius_scale

   !---~---
   !   The peaked form's deactivation at temperature t_k, 1 + exp((ds T - hd)/(R T)): at the
   ! reference temperature, a constant of the rate's parameters, which a caller that solves many
   ! steps with them computes once (temp_response_at).
   !---~---
   elemental pure function peaked_deactivation(hd, ds, t_k) result(fh)
      real(wp), intent(in) :: hd        ! [J/mol]   deactivation energy
      real(wp), intent(in) :: ds        ! [J/mol/K] entropy term
      real(wp), intent(in) :: t_k       ! [K]
      real(wp)             :: fh        ! [-]
      fh = 1.0_wp + safe_exp((ds * t_k - hd) / (r_gas * t_k))
   end function peaked_deactivation

   !---~---
   !   Kattge & Knorr (2007) acclimation of the peaked form's entropy term, dS = a - b
   ! T_growth[degC] (docs/science/leaf_gas_exchange.md eq. (4)), with T_growth a
   ! running mean of air temperature, the quantity the fit was made on.
   !---~---
   elemental pure function kattge_knorr_entropy(a_coef, b_coef, t_growth) result(ds)
      real(wp), intent(in) :: a_coef, b_coef   ! [J/mol/K], [J/mol/K2] intercept and slope
      real(wp), intent(in) :: t_growth         ! [K] growth temperature
      real(wp)             :: ds
      ds = a_coef - b_coef * (t_growth - t_kelvin)
   end function kattge_knorr_entropy

   !--- Kattge & Knorr (2007) acclimation of Jmax25/Vcmax25 = a - b T_growth[degC].
   elemental pure function kattge_knorr_jv_ratio(a_coef, b_coef, t_growth) result(jv)
      real(wp), intent(in) :: a_coef, b_coef   ! [-], [1/K] intercept and slope
      real(wp), intent(in) :: t_growth         ! [K] growth temperature
      real(wp)             :: jv
      jv = max(0.1_wp, a_coef - b_coef * (t_growth - t_kelvin))   ! clamp-ok: positive far outside the 11-35 C fit
   end function kattge_knorr_jv_ratio

   !---~---
   !   temp_response with the peaked form's deactivation at the reference temperature given,
   ! fh_ref = peaked_deactivation(hd, ds, t_ref_photo); the Arrhenius form ignores hd, ds and fh_ref.
   !---~---
   elemental pure function temp_response_at(form, k25, ea, hd, ds, fh_ref, t_leaf) result(k)
      integer(ik), intent(in) :: form   ! TEMP_RESPONSE_ARRHENIUS | TEMP_RESPONSE_PEAKED
      real(wp),    intent(in) :: k25, ea, hd, ds, fh_ref, t_leaf
      real(wp)                :: k
      select case (form)
      case (TEMP_RESPONSE_PEAKED)
         k = arrhenius_scale(k25, ea, t_leaf) * fh_ref / peaked_deactivation(hd, ds, t_leaf)
      case default
         k = arrhenius_scale(k25, ea, t_leaf)
      end select
   end function temp_response_at

   !--- The configured form; the Arrhenius form ignores hd and ds.
   elemental pure function temp_response(form, k25, ea, hd, ds, t_leaf) result(k)
      integer(ik), intent(in) :: form   ! TEMP_RESPONSE_ARRHENIUS | TEMP_RESPONSE_PEAKED
      real(wp),    intent(in) :: k25, ea, hd, ds, t_leaf
      real(wp)                :: k
      select case (form)
      case (TEMP_RESPONSE_PEAKED)
         k = peaked_arrhenius_scale(k25, ea, hd, ds, t_leaf)
      case default
         k = arrhenius_scale(k25, ea, t_leaf)
      end select
   end function temp_response

   !---~---
   !   The capacities' low-temperature limit (docs/science/leaf_gas_exchange.md §2, eq. (3b);
   ! ED2's Vm_low_temp, Moorcroft et al. 2001): 1 / (1 + exp(slope (t_low - t_leaf))), a half at
   ! t_low and falling exponentially below it.
   !---~---
   elemental pure function low_temperature_limit(t_leaf, t_low, slope) result(f)
      real(wp), intent(in) :: t_leaf   ! [K]   tissue temperature
      real(wp), intent(in) :: t_low    ! [K]   the temperature at which the limit is a half
      real(wp), intent(in) :: slope    ! [1/K] its steepness
      real(wp)             :: f
      f = 1.0_wp / (1.0_wp + safe_exp(slope * (t_low - t_leaf)))
   end function low_temperature_limit

end module ed_therm_lib
