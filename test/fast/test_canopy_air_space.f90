! SPDX-License-Identifier: Apache-2.0
!---~---
!   test_canopy_air_space -- the canopy-air box (ed_canopy_air_space;
! docs/science/canopy_air_space_biophysics.md eqs. (1)-(2)), stepped by
! cas_box_step_implicit.
!   1. ENTHALPY (eq. (2)): each step solves the box's backward-Euler enthalpy balance, and
!      the box warms toward a warmer atmosphere and its sources.
!   2. CO2 (eq. (1)): at the atmosphere's CO2 it holds still; displaced, it relaxes toward
!      the atmosphere without overshoot, more slowly over a weaker conductance; under a
!      constant source it settles at co2_atm + source/conductance; uptake draws it down
!      and respiration pushes it up.
!   3. THE CAPACITY BETWEEN STEPS (eq. (3)) and the blend of two canopy airs, on the dry air's
!      mass.
!   4. STEADY STATE (eq. (1a)): under a constant surface sensible heat and vapour source the
!      reported sensible heat is the surface's, plus the vapour's warming or cooling to the
!      canopy air's temperature, and the vapour exported is the vapour emitted; the enthalpy
!      export is the reported sensible heat and the vapour's enthalpy exactly.
!   5. DEW AND CONDENSATION: vapour taken from the canopy air at its own temperature (dew on a
!      surface) leaves the reported sensible heat at the surface's and imports vapour from the
!      atmosphere; supersaturated air condenses toward saturation, the condensate takes its
!      liquid enthalpy, and its latent heat leaves as sensible heat.
!---~---
program test_canopy_air_space
   use ed_test_assert,        only : check, check_true, test_report
   use ed_kinds,              only : wp, ik
   use ed_constants,          only : mmdry, cp_air, cp_vap
   use ed_therm_lib,          only : cas_temp_to_enthalpy, cas_enthalpy_to_temp, enthalpy_vapor, latent_heat_vap,   &
                                     sat_mixing_ratio, internal_energy_liquid
   use ed_canopy_air_space,   only : cas_env_t, cas_box_step_implicit, cas_box_time_deriv, cas_condensation,     &
                                     cas_atm_export
   use ed_patch_state_vars,   only : cas_state_t, cas_capacity_change, blend_cas
   implicit none

   real(wp), parameter :: T_ATM = 300.0_wp, P_AIR = 101325.0_wp   ! [K], [Pa] the air above tests 4 and 5's box

   call test_cas()
   call test_cas_co2()
   call test_cas_capacity_change()
   call test_steady_state()
   call test_dew_and_condensation()

   call test_report('test_canopy_air_space')

contains

   !---~---
   !   1. The enthalpy twin (eq. (2)), the vapour and CO2 twins held inert (no sources and no
   ! vapour conductance). Each
   ! step's backward-Euler balance, M_d (h_new - h) = dt (S + G (h_atm - h_new)), is assembled
   ! here from the step's result.
   !---~---
   subroutine test_cas()
      type(cas_env_t) :: cas_env
      real(wp) :: enth, mixr, temp, resid, enthalpy_atm, worst, enth_new, mixr_new, co2_new
      real(wp), parameter :: DRY_AIR_MASS = 1.2_wp * 20.0_wp   ! rho_dry * can_depth  [kg dry air/m2]
      real(wp), parameter :: GATM = 1.2_wp * 0.3_wp * 1.0_wp  ! rho_dry * ustar * heat_transfer_factor  [kg dry air/m2/s]
      integer(ik) :: step
      print '(a)', 'test_cas:'
      mixr = 0.012_wp
      enth = cas_temp_to_enthalpy(295.0_wp, mixr)                 ! CAS starts at 295 K
      temp = 295.0_wp
      enthalpy_atm = cas_temp_to_enthalpy(300.0_wp, mixr)             ! warmer atmosphere
      cas_env%dry_air_mass             = DRY_AIR_MASS
      cas_env%atm_conductance_enthalpy = GATM
      cas_env%atm_conductance_vapor    = 0.0_wp
      cas_env%atm_conductance_co2      = 0.0_wp
      cas_env%atm_enthalpy             = enthalpy_atm
      cas_env%atm_mixing_ratio         = 0.0_wp
      cas_env%atm_co2                  = 0.0_wp
      cas_env%surface_enthalpy_source  = 50.0_wp + 20.0_wp + 10.0_wp + 5.0_wp  ! cohort + ground sensible + vapour-enthalpy
      cas_env%surface_vapor_source     = 0.0_wp
      cas_env%biotic_co2_source        = 0.0_wp
      worst = 0.0_wp
      do step = 1_ik, 30_ik
         call cas_box_step_implicit(enth, mixr, 0.0_wp, cas_env, 60.0_wp, enth_new, mixr_new, co2_new)
         resid = cas_env%dry_air_mass * (enth_new - enth)                                        &
                 - 60.0_wp * (cas_env%surface_enthalpy_source                                    &
                              + cas_env%atm_conductance_enthalpy * (cas_env%atm_enthalpy - enth_new))
         worst = max(worst, abs(resid))
         enth = enth_new
         mixr = mixr_new
         temp = cas_enthalpy_to_temp(enth, mixr)
      end do
      call check_true('CAS energy residual ~ 0 (30 steps)', worst < 1.0e-6_wp, worst)
      call check_true('CAS warms toward atmosphere + surfaces', temp > 295.0_wp, temp)
   end subroutine test_cas

   !---~---
   !   2. The CO2 twin of the same box (docs/science/canopy_air_space_biophysics.md eq. (1)). At
   ! the atmosphere's CO2 with no source it holds still; displaced, it relaxes toward the
   ! atmosphere without overshoot at any step, and more slowly over a weaker conductance;
   ! under a constant source it settles at co2_atm + source/conductance; uptake draws it
   ! down and respiration pushes it up.
   !---~---
   subroutine test_cas_co2()
      real(wp), parameter :: CO2_ATM = 400.0_wp, RHO_AIR = 1.2_wp, USTAR = 0.3_wp, SOURCE = 5.0_wp
      real(wp) :: g_co2, c, c_weak
      integer(ik) :: step
      print '(a)', 'test_cas_co2:'
      g_co2 = RHO_AIR / mmdry * USTAR                    ! [mol/m2/s] dry air at RHO_AIR, transfer factor 1
      c = cas_co2_after(CO2_ATM, 0.0_wp, g_co2, 1800.0_wp)
      call check('no source at the atmosphere''s CO2: unchanged', c, CO2_ATM, 1.0e-9_wp)
      c = cas_co2_after(500.0_wp, 0.0_wp, g_co2, 60.0_wp)
      call check_true('displaced: relaxes toward the atmosphere', c > CO2_ATM .and. c < 500.0_wp, c)
      c_weak = cas_co2_after(500.0_wp, 0.0_wp, 0.5_wp * g_co2, 60.0_wp)
      call check_true('a weaker conductance relaxes more slowly', c_weak > c, c_weak - c)
      c = cas_co2_after(500.0_wp, 0.0_wp, g_co2, 1.0e9_wp)
      call check_true('a huge step does not overshoot the atmosphere (L-stable)', c >= CO2_ATM, c)
      call check('a huge step lands on the atmosphere', c, CO2_ATM, 1.0e-3_wp)
      c = CO2_ATM
      do step = 1_ik, 4000_ik
         c = cas_co2_after(c, SOURCE, g_co2, 60.0_wp)
      end do
      call check('a constant source settles at co2_atm + source/conductance', c, CO2_ATM + SOURCE / g_co2, 1.0e-4_wp)
      c = cas_co2_after(CO2_ATM, -15.0_wp, g_co2, 300.0_wp)
      call check_true('uptake draws the canopy air below the atmosphere', c < CO2_ATM, c)
      c = cas_co2_after(CO2_ATM, 10.0_wp, g_co2, 300.0_wp)
      call check_true('respiration pushes the canopy air above the atmosphere', c > CO2_ATM, c)
   end subroutine test_cas_co2

   !---~---
   !   One step of the CAS box's CO2, on a 20 m column of dry air at 1.2 kg/m3, its capacity the
   ! dry air's moles; the enthalpy and vapour twins are held inert.
   !---~---
   function cas_co2_after(co2, source, g_co2, dt) result(co2_new)
      real(wp), intent(in) :: co2, source, g_co2, dt
      real(wp) :: co2_new, enth_new, mixr_new
      type(cas_env_t) :: env
      env%dry_air_mass        = 1.2_wp * 20.0_wp
      env%atm_conductance_co2 = g_co2
      env%atm_co2             = 400.0_wp
      env%biotic_co2_source   = source
      call cas_box_step_implicit(0.0_wp, 0.0_wp, co2, env, dt, enth_new, mixr_new, co2_new)
   end function cas_co2_after

   !---~---
   !   3. The canopy air's content change when its dry-air mass moves between steps
   ! (docs/science/canopy_air_space_biophysics.md eq. (3)): nothing before a step has set it;
   ! then the new mass less the last, times the content per unit of dry air; a fused patch adds
   ! the masses by area, and stays unset if either was.
   !---~---
   subroutine test_cas_capacity_change()
      type(cas_state_t) :: a, b, c
      real(wp) :: de, dw, dc
      print '(a)', 'test_cas_capacity_change:'
      a%can_mixr     = 0.012_wp
      a%can_enthalpy = cas_temp_to_enthalpy(295.0_wp, a%can_mixr)
      a%can_co2      = 410.0_wp
      a%can_depth    = 20.0_wp
      call cas_capacity_change(a, 24.0_wp, de, dw, dc)
      call check('CAPACITY: nothing booked before a step set the dry-air mass', abs(de) + abs(dw) + abs(dc), 0.0_wp, 0.0_wp)
      a%dry_air_mass = 24.0_wp
      call cas_capacity_change(a, 23.9_wp, de, dw, dc)
      call check('CAPACITY: enthalpy, a thinner box gives up air at its own state', de, -0.1_wp * a%can_enthalpy, &
                 1.0e-9_wp)
      call check('CAPACITY: vapour', dw, -0.1_wp * 0.012_wp, 1.0e-15_wp)
      call check('CAPACITY: CO2 on the dry-air moles', dc, -0.1_wp / mmdry * 410.0_wp, 1.0e-9_wp)
      b = a
      b%can_depth    = 30.0_wp
      b%dry_air_mass = 36.0_wp
      c = blend_cas(0.25_wp, a, 0.75_wp, b)
      call check('CAPACITY: a fused patch adds the dry-air masses by area', c%dry_air_mass,                   &
                 0.25_wp * 24.0_wp + 0.75_wp * 36.0_wp, 1.0e-12_wp)
      b%dry_air_mass = 0.0_wp
      c = blend_cas(0.25_wp, a, 0.75_wp, b)
      call check('CAPACITY: with one unset, the fused patch is unset', c%dry_air_mass, 0.0_wp, 0.0_wp)
      !--- A tall humid air and a short dry one: each content per ground area is kept.
      b%can_mixr     = 0.004_wp
      b%can_enthalpy = cas_temp_to_enthalpy(301.0_wp, b%can_mixr)
      b%can_co2      = 520.0_wp
      b%can_depth    = 2.0_wp
      c = blend_cas(0.25_wp, a, 0.75_wp, b)
      call check('BLEND: the dry air''s mass', c%can_depth, 0.25_wp * a%can_depth + 0.75_wp * b%can_depth, 1.0e-12_wp)
      call check('BLEND: its enthalpy', c%can_depth * c%can_enthalpy,                                          &
                 0.25_wp * a%can_depth * a%can_enthalpy + 0.75_wp * b%can_depth * b%can_enthalpy, 1.0e-6_wp)
      call check('BLEND: its vapour', c%can_depth * c%can_mixr,                                                &
                 0.25_wp * a%can_depth * a%can_mixr + 0.75_wp * b%can_depth * b%can_mixr, 1.0e-14_wp)
      call check('BLEND: its CO2, on the same dry air', c%can_depth * c%can_co2,                               &
                 0.25_wp * a%can_depth * a%can_co2 + 0.75_wp * b%can_depth * b%can_co2, 1.0e-10_wp)
   end subroutine test_cas_capacity_change

   !---~---
   !   The box of tests 4 and 5: 24 kg of dry air per m2 venting 0.03 kg of dry air per m2 and
   ! second to air at 300 K and 11 g of vapour per kg of dry air.
   !---~---
   function vented_box() result(env)
      type(cas_env_t) :: env
      env%dry_air_mass             = 24.0_wp
      env%atm_conductance_enthalpy = 0.03_wp
      env%atm_conductance_vapor    = 0.03_wp
      env%atm_conductance_co2      = 0.03_wp / mmdry
      env%atm_mixing_ratio         = 0.011_wp
      env%atm_enthalpy             = cas_temp_to_enthalpy(T_ATM, env%atm_mixing_ratio)
   end function vented_box

   !---~---
   !   The box stepped to rest under its sources (a long backward-Euler step repeated), its
   ! temperature and mixing ratio there, and what it exports. cond_on applies the condensation
   ! sink at each step's start state, as the fast loop's stages apply it at theirs.
   !---~---
   subroutine box_at_rest(env, sensible, vapour, t_vapour, cond_on, temp, mixr, h_out, e_out, e_enth_out, cond)
      type(cas_env_t), intent(in)  :: env
      real(wp),        intent(in)  :: sensible   ! [W/m2]    the surfaces' sensible heat
      real(wp),        intent(in)  :: vapour     ! [kg/m2/s] the surfaces' vapour (< 0: taken from the air)
      real(wp),        intent(in)  :: t_vapour   ! [K] the temperature the vapour crosses at; <= 0: the canopy air's
      logical,         intent(in)  :: cond_on
      real(wp),        intent(out) :: temp, mixr, h_out, e_out, e_enth_out, cond
      type(cas_env_t) :: box
      real(wp) :: enth, enth_new, mixr_new, co2_new, cond_enth, t_cross
      integer(ik) :: step
      box  = env
      mixr = env%atm_mixing_ratio
      enth = env%atm_enthalpy
      cond = 0.0_wp
      cond_enth = 0.0_wp
      do step = 1_ik, 20000_ik
         temp = cas_enthalpy_to_temp(enth, mixr)
         t_cross = merge(t_vapour, temp, t_vapour > 0.0_wp)
         if (cond_on) call cas_condensation(box%dry_air_mass, mixr, sat_mixing_ratio(temp, P_AIR), temp, cond, cond_enth)
         box%surface_vapor_source    = vapour - cond
         box%surface_enthalpy_source = sensible + vapour * enthalpy_vapor(t_cross) - cond_enth
         call cas_box_step_implicit(enth, mixr, 400.0_wp, box, 30.0_wp, enth_new, mixr_new, co2_new)
         enth = enth_new
         mixr = mixr_new
      end do
      temp = cas_enthalpy_to_temp(enth, mixr)
      call cas_atm_export(box, temp, mixr, T_ATM, h_out, e_out, e_enth_out)
   end subroutine box_at_rest

   !---~---
   !   4. The box at rest under a constant sensible heat Hs and vapour source E
   ! (docs/science/canopy_air_space_biophysics.md eq. (1a)). Dry air is conserved, so nothing but
   ! the sources' own enthalpy leaves: the reported sensible heat is Hs when the vapour enters at
   ! the canopy air's temperature, and Hs + E c_pv (T_source - T_cas) when it enters warmer; the
   ! vapour exported is E; and the enthalpy export splits into the two reported parts exactly.
   ! Per kg of moist air, with no flow of the displaced air, the reported sensible heat would
   ! exceed Hs by E c_pd T_cas, about 30 W/m2 here.
   !---~---
   subroutine test_steady_state()
      type(cas_env_t) :: env
      real(wp), parameter :: HS = 120.0_wp, E = 1.0e-4_wp   ! [W/m2], [kg/m2/s]
      real(wp) :: temp, mixr, h_out, e_out, e_enth_out, cond, d_h, d_r, d_c, t_source
      print '(a)', 'test_steady_state:'
      env = vented_box()
      call box_at_rest(env, HS, E, 0.0_wp, .false., temp, mixr, h_out, e_out, e_enth_out, cond)
      call check('STEADY: vapour at the canopy air''s temperature, the reported H is the surface''s', h_out, HS, 1.0e-6_wp)
      call check('STEADY: the vapour exported is the vapour emitted', e_out, E, 1.0e-12_wp)
      call check_true('STEADY: the moist-air form''s excess, E c_pd T_cas, is absent (about 30 W/m2)',                &
                      abs(h_out - HS) < 1.0e-3_wp * E * cp_air * temp, E * cp_air * temp)
      call check('STEADY: the enthalpy export is the reported H and the vapour''s enthalpy',                        &
                 env%atm_conductance_enthalpy * (cas_temp_to_enthalpy(temp, mixr) - env%atm_enthalpy),               &
                 h_out + e_enth_out, 1.0e-9_wp)
      call check_true('STEADY: the canopy air is warmer and moister than the air above',                            &
                      temp > T_ATM .and. mixr > env%atm_mixing_ratio, temp - T_ATM)
      !--- The state is at rest: the rates of change vanish there.
      env%surface_vapor_source    = E
      env%surface_enthalpy_source = HS + E * enthalpy_vapor(temp)
      call cas_box_time_deriv(cas_temp_to_enthalpy(temp, mixr), mixr, 400.0_wp, env, d_h, d_r, d_c)
      call check_true('STEADY: at rest, the enthalpy and the mixing ratio hold still',                              &
                      abs(d_h) < 1.0e-9_wp .and. abs(d_r) < 1.0e-15_wp, abs(d_h))
      !--- Vapour from a surface some 8 K warmer than the canopy air it enters.
      env = vented_box()
      t_source = temp + 8.0_wp
      call box_at_rest(env, HS, E, t_source, .false., temp, mixr, h_out, e_out, e_enth_out, cond)
      call check('STEADY: warmer vapour adds E c_pv (T_source - T_cas) to the reported H', h_out,                   &
                 HS + E * cp_vap * (t_source - temp), 1.0e-6_wp)
      call check_true('STEADY: about 1.5 W/m2 here', h_out - HS > 1.0_wp .and. h_out - HS < 2.0_wp, h_out - HS)
      call check('STEADY: warmer vapour, the vapour exported is still the vapour emitted', e_out, E, 1.0e-12_wp)
   end subroutine test_steady_state

   !---~---
   !   5. Vapour leaving the canopy air. Dew on a surface takes vapour at the canopy air's own
   ! temperature: the reported sensible heat stays the surface's and the atmosphere supplies the
   ! vapour. Air held supersaturated by a strong source condenses toward saturation over
   ! TAU_COND: the vapour exported is the source less the condensate, the condensate leaves with
   ! its liquid enthalpy, and its latent heat, which stays in the air, leaves as sensible heat.
   !---~---
   subroutine test_dew_and_condensation()
      type(cas_env_t) :: env
      real(wp), parameter :: HS = -30.0_wp, DEW = -2.0e-5_wp   ! [W/m2], [kg/m2/s] a cold night's
      real(wp), parameter :: E_FOG = 6.0e-4_wp                 ! [kg/m2/s] enough vapour to saturate the box
      real(wp) :: temp, mixr, h_out, e_out, e_enth_out, cond, cond0, cond_enth, latent
      print '(a)', 'test_dew_and_condensation:'
      env = vented_box()
      call box_at_rest(env, HS, DEW, 0.0_wp, .false., temp, mixr, h_out, e_out, e_enth_out, cond)
      call check('DEW: the reported H is the surface''s', h_out, HS, 1.0e-6_wp)
      call check('DEW: the atmosphere supplies the vapour the dew takes', e_out, DEW, 1.0e-12_wp)
      call check_true('DEW: the canopy air is drier and cooler than the air above',                                 &
                      mixr < env%atm_mixing_ratio .and. temp < T_ATM, mixr)
      !--- The sink itself: nothing below saturation, the excess over TAU_COND (300 s) above it.
      call cas_condensation(24.0_wp, 0.010_wp, 0.012_wp, 290.0_wp, cond0, cond_enth)
      call check('CONDENSATION: none below saturation', cond0 + abs(cond_enth), 0.0_wp, 0.0_wp)
      call cas_condensation(24.0_wp, 0.013_wp, 0.012_wp, 290.0_wp, cond0, cond_enth)
      call check('CONDENSATION: the excess over saturation, on the dry air''s mass, over 300 s', cond0,            &
                 24.0_wp * 0.001_wp / 300.0_wp, 1.0e-15_wp)
      call check('CONDENSATION: the condensate takes its liquid enthalpy', cond_enth,                              &
                 cond0 * internal_energy_liquid(290.0_wp), 1.0e-9_wp)
      !--- A source strong enough to saturate the box.
      call box_at_rest(env, 0.0_wp, E_FOG, 0.0_wp, .true., temp, mixr, h_out, e_out, e_enth_out, cond)
      call check_true('CONDENSATION: the box rests above saturation and condenses',                                &
                      cond > 0.0_wp .and. mixr > sat_mixing_ratio(temp, P_AIR), cond)
      call check('CONDENSATION: the vapour exported is the source less the condensate', e_out, E_FOG - cond, 1.0e-10_wp)
      latent = enthalpy_vapor(temp) - internal_energy_liquid(temp)
      call check('CONDENSATION: the latent heat is the vapour''s enthalpy less the liquid''s', latent,            &
                 latent_heat_vap(temp, 1.0_wp), 1.0e-6_wp * latent)
      call check_true('CONDENSATION: its latent heat leaves as sensible heat',                                     &
                      abs(h_out - cond * latent) < 1.0e-3_wp * cond * latent, h_out - cond * latent)
   end subroutine test_dew_and_condensation

end program test_canopy_air_space
