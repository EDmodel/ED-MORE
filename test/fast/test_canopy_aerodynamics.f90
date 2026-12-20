! SPDX-License-Identifier: Apache-2.0
!---~---
!   test_canopy_aerodynamics -- the canopy's turbulent exchange (ed_canopy_aerodynamics;
! docs/science/canopy_aerodynamics.md §2-§4, eqs. (3), (7)-(11)).
!   1. NEUTRAL (mo_surface_layer): with the air and the canopy air alike, u* and the
!      scalar factor are the log law's, kappa u / ln(zldis/z0m) and kappa / ln(zldis/z0m),
!      and the same a hair either side of neutral.
!   2. STABILITY (mo_surface_layer): unstable gives a larger u* than neutral and stable a
!      smaller one; a stable night over a 30 m forest keeps zeta within zeta_max_stable
!      and its coupling rises with the wind; under a weak wind and hot canopy air the
!      sweeps settle on the root a 200-sweep solve finds.
!   3. CANOPY-TOP WIND (canopy_aerodynamics, §1, §4): u* is the log law's over the canopy's
!      own roughness and displacement, the canopy-top wind is u*/beta and a crown's wind its share
!      of it.
!   4. BOUNDARY LAYER (canopy_aerodynamics, eqs. (10)-(11)): a leaf's conductance is above
!      its floor and rises with the wind; an isothermal 5 cm leaf at 20 C has Monteith &
!      Unsworth's laminar flat-plate value with the air's tabulated viscosity and
!      diffusivity; a warm leaf and warm wood (both forced and free convection) take the
!      cube root of the sum of the cubes of the two Nusselt numbers (Churchill 1977), below
!      their sum and above the larger.
!      Each Nusselt number evaluated at its law alone (the crossovers of derive_aero) is the larger
!      of the two laws, from still air to a gale, and the two laws meet at each crossover.
!   5. TWO COHORTS (canopy_aerodynamics, eq. (14)): u* and the ground conductance are
!      positive, a closed canopy couples the ground less than bare soil, and the wind
!      falls top to bottom through the drag of the crowns above, of leaf and wood area
!      alike: leafless crowns of the same wood area meet the same wind, and wood slows it.
!   6. GROUND CONDUCTANCE (canopy_aerodynamics, eq. (7)): in series, the ground's sublayer and the
!      air above it under K(z) = K_h u/u_h + a_K u* h + k_K. Bare ground, and a vanishing plant
!      area, give CLM5's bare-soil conductance at either setting of (a_K, k_K); the air's resistance
!      is the integral of 1/K; the pack, litter and soil add by their shares over their own
!      roughness; a colder ground lowers the air's conductance by 1/(1 + gamma_g stab), over the
!      canopy's height above the pack. phi_m, the slope that sets K_h, has its four closed forms.
!   7. TIED COHORTS (canopy_aerodynamics, eq. (14)): a crown split into two cohorts of half
!      the leaf area meets the wind the whole crown does, and so does the cohort below.
!   8. CALLER ORDER (canopy_aerodynamics): the cohorts in any order meet the same winds, the tall
!      one the larger boundary layer; the wood's boundary layer follows the wood's temperature,
!      not the leaves'.
!   9. THE REFERENCE LEVEL (canopy_aerodynamics, §2): canopy air at the temperature and
!      humidity of the air at the canopy-air top is neutral, with no temperature scale,
!      whatever the reference height.
!  9b. SEPARATE HEIGHTS (mo_surface_layer): the wind and the scalars each have their own height;
!      neutral, u* is the log law's at the wind's height and the scalar factor the log law's at the
!      scalars'; a lower scalar height
!      conducts more (a smaller log) in the unstable and the stable alike.
!  10. THE PACK AS THE BED (canopy_flow_geometry, eq. (15)): the displacement stays between the
!      pack's top and the canopy's, moves continuously with the pack's depth, and a pack deeper
!      than the canopy leaves the ground's own roughness, 1.21 of it, over the pack's top; a
!      crown's share above the pack is whole, linear, or none.
!  11. CANOPY-AIR CONDUCTANCES (canopy_air_conductances, cas_atm_conductances, eq. (6)):
!      neutral, the log law's rho_dry kappa^2 u / ln^2((zref - d)/z0) for enthalpy and vapour,
!      the dry air exchanged, and its moles for CO2; more wind or a rougher canopy conducts more, a
!      buried canopy less, stable canopy air less and unstable more; at the patch kernel's
!      own state the re-solve gives what cas_atm_conductances makes of the kernel's u*.
!---~---
program test_canopy_aerodynamics
   use ed_test_assert,           only : check, check_true, test_report
   use ed_kinds,                 only : wp, ik
   use ed_constants,             only : von_karman, mmdry, grav
   use ed_biophysics_params,     only : aero_params_t, derive_aero
   use ed_canopy_aerodynamics,   only : aero_env_t, aero_args_t, aero_out_t, ensure_aero_out_capacity,          &
                                        canopy_aerodynamics, mo_surface_layer, momentum_profile_slope,          &
                                        set_aero_env_atm, set_aero_env_canopy, canopy_flow_geometry,            &
                                        canopy_air_conductances, cas_atm_conductances
   use ed_allometry_lib,         only : crown_exposed_fraction
   use ed_numerics,              only : cbrt
   implicit none

   real(wp), parameter :: CD = 0.2_wp   ! [-] the drag coefficient every cohort of these tests has

   call test_neutral()
   call test_stability_order()
   call test_canopy_top_wind()
   call test_boundary_layer()
   call test_mixed_convection()
   call test_two_cohorts()
   call test_ground_conductance()
   call test_momentum_slope()
   call test_tied_layer()
   call test_caller_order()
   call test_reference_level()
   call test_separate_heights()
   call test_pack_bed()
   call test_cas_conductances()
   call test_guard_counts()

   call test_report('test_canopy_aerodynamics')

contains

   !--- 1. Neutral log-law recovery.
   subroutine test_neutral()
      type(aero_params_t) :: cfg
      real(wp) :: ustar, heat_transfer_factor, zeta, rib, obu, uref, z0m, zldis, ln, us_side
      uref  = 5.0_wp
      z0m   = 0.1_wp
      zldis = 10.0_wp                                       ! displace = 0 => zldis = zref
      call mo_surface_layer(cfg, uref, zldis, zldis, 0.0_wp, z0m, 298.15_wp, 0.010_wp,                 &
                            298.15_wp, 0.010_wp, ustar, heat_transfer_factor, zeta, rib, obu)
      ln = log(zldis / z0m)
      call check('neutral ustar', ustar, von_karman * uref / ln, 1.0e-5_wp)
      call check('neutral heat_transfer_factor', heat_transfer_factor, von_karman / ln, 1.0e-6_wp)
      call check('neutral zeta ~ 0', zeta, 0.0_wp, 1.0e-6_wp)
      !---~---
      !   A hair either side of neutral gives the neutral answer: the convective velocity
      ! fades with the buoyancy flux, so the wind has no jump there.
      !---~---
      call mo_surface_layer(cfg, uref, zldis, zldis, 0.0_wp, z0m, 298.15_wp, 0.010_wp,                 &
                            298.15_wp + 1.0e-9_wp, 0.010_wp, us_side, heat_transfer_factor, zeta, rib, obu)
      call check('ustar a hair unstable of neutral', us_side, ustar, 1.0e-6_wp)
      call mo_surface_layer(cfg, uref, zldis, zldis, 0.0_wp, z0m, 298.15_wp, 0.010_wp,                 &
                            298.15_wp - 1.0e-9_wp, 0.010_wp, us_side, heat_transfer_factor, zeta, rib, obu)
      call check('ustar a hair stable of neutral', us_side, ustar, 1.0e-6_wp)
   end subroutine test_neutral

   !--- 2. Stability ordering: unstable > neutral > stable ustar.
   subroutine test_stability_order()
      type(aero_params_t) :: cfg
      real(wp) :: us_u, us_n, us_s, t1, z, r, o, g_1
      call mo_surface_layer(cfg, 3.0_wp, 10.0_wp, 10.0_wp, 0.0_wp, 0.1_wp, 298.15_wp, 0.010_wp,          &
                            298.15_wp, 0.010_wp, us_n, t1, z, r, o)                 ! neutral
      call mo_surface_layer(cfg, 3.0_wp, 10.0_wp, 10.0_wp, 0.0_wp, 0.1_wp, 296.15_wp, 0.010_wp,          &
                            300.15_wp, 0.010_wp, us_u, t1, z, r, o)                 ! CAS warmer -> unstable
      call mo_surface_layer(cfg, 3.0_wp, 10.0_wp, 10.0_wp, 0.0_wp, 0.1_wp, 300.15_wp, 0.010_wp,          &
                            296.15_wp, 0.010_wp, us_s, t1, z, r, o)                 ! air warmer -> stable
      call check_true('unstable ustar > neutral', us_u > us_n, us_u - us_n)
      call check_true('stable ustar < neutral',   us_s < us_n, us_n - us_s)
      !--- Canopy air 3 K colder than the air at zref over a 30 m forest (d 18.9 m, z0 3.9 m).
      call mo_surface_layer(cfg, 1.0_wp, 40.0_wp, 40.0_wp, 18.9_wp, 3.9_wp, 290.15_wp, 0.008_wp,         &
                            287.15_wp, 0.008_wp, us_s, t1, z, r, o)
      g_1 = us_s * t1
      call check_true('stable sweeps within zeta_max_stable', z <= cfg%zeta_max_stable, z)
      call mo_surface_layer(cfg, 2.0_wp, 40.0_wp, 40.0_wp, 18.9_wp, 3.9_wp, 290.15_wp, 0.008_wp,         &
                            287.15_wp, 0.008_wp, us_s, t1, z, r, o)
      call check_true('stable coupling rises with wind', us_s * t1 > 1.5_wp * g_1, us_s * t1 - g_1)
      !---~---
      !   Free convection: 0.5 m/s over a 30 m forest, the canopy air 5 K warmer, where four fixed
      ! sweeps missed the coupling by 19 %.
      !---~---
      call mo_surface_layer(cfg, 0.5_wp, 35.0_wp, 35.0_wp, 18.9_wp, 3.9_wp, 298.15_wp, 0.010_wp,         &
                            303.15_wp, 0.010_wp, us_s, t1, z, r, o)
      g_1 = us_s * t1
      cfg%n_iter_mo = 200_ik
      call mo_surface_layer(cfg, 0.5_wp, 35.0_wp, 35.0_wp, 18.9_wp, 3.9_wp, 298.15_wp, 0.010_wp,         &
                            303.15_wp, 0.010_wp, us_s, t1, z, r, o)
      call check('free convection: the sweeps settle on the root', g_1, us_s * t1, 1.0e-3_wp * us_s * t1)
   end subroutine test_stability_order

   !---~---
   !   A neutral patch at 20 C: the air and the canopy air alike, and the ground at their
   ! temperature, under a wind u_ref at zref = 30 m.
   !---~---
   function neutral_env(u_ref) result(env)
      real(wp), intent(in) :: u_ref   ! [m/s]
      type(aero_env_t)     :: env
      env%u_ref       = u_ref
      env%zref_wind   = 30.0_wp
      env%zref_scalar = 30.0_wp
      env%theta_atm = 293.15_wp
      env%can_temp  = 293.15_wp
      env%t_ground  = 293.15_wp
      env%shv_atm   = 0.010_wp
      env%can_shv   = 0.010_wp
   end function neutral_env

   !---~---
   !   The flow geometry of n cohorts, each with its crown from half its height to its top, a drag
   ! coefficient CD, over a bed (the pack's top) at height bed and a ground of roughness z0g. The
   ! open fraction of geom is left as it is.
   !---~---
   subroutine flow_geom(cfg, n, height, lai, wai, bed, z0g, geom, ratio)
      type(aero_params_t), intent(in)    :: cfg
      integer(ik),         intent(in)    :: n
      real(wp),            intent(in)    :: height(n), lai(n), wai(n)   ! [m], [m2/m2], [m2/m2]
      real(wp),            intent(in)    :: bed, z0g                    ! [m], [m]
      type(aero_args_t),   intent(inout) :: geom
      real(wp),            intent(out)   :: ratio(n)                    ! [-] each cohort's wind over the top's
      call canopy_flow_geometry(cfg, n, 0.5_wp * height, height, CD * (lai + wai), bed, z0g, geom, ratio)
   end subroutine flow_geom

   !---~---
   !   One cohort of 5 cm leaves at the top of a 20 m canopy, at the canopy air's temperature,
   ! under the neutral wind u_ref.
   !---~---
   subroutine one_leaf_cohort(u_ref, out, geom)
      real(wp),          intent(in)    :: u_ref   ! [m/s]
      type(aero_out_t),  intent(inout) :: out
      type(aero_args_t), intent(out)   :: geom
      type(aero_params_t) :: cfg
      real(wp) :: ratio(1)
      call flow_geom(cfg, 1_ik, [20.0_wp], [0.5_wp], [0.0_wp], 0.0_wp, cfg%soil_rough, geom, ratio)
      call ensure_aero_out_capacity(out, 1_ik)
      call canopy_aerodynamics(cfg, neutral_env(u_ref), geom, 1_ik, ratio, [293.15_wp], [293.15_wp], [0.05_wp],      &
                               [0.02_wp], out)
   end subroutine one_leaf_cohort

   !---~---
   !   3. The canopy-top wind (§1, §4): neutral, u* is the log law's over the canopy's roughness and
   ! displacement, u_h = u*/beta, and the cohort's wind is its crown's share of it, between the
   ! wind floor and u_h.
   !---~---
   subroutine test_canopy_top_wind()
      type(aero_out_t)    :: out
      type(aero_args_t)   :: geom
      real(wp), parameter :: U_REF = 3.0_wp, ZREF = 30.0_wp
      real(wp) :: ustar_log
      call one_leaf_cohort(U_REF, out, geom)
      ustar_log = von_karman * U_REF / log((ZREF - geom%displace) / geom%rough)
      call check('neutral u* is the log law''s over the canopy''s roughness and displacement', out%ustar,       &
                 ustar_log, 1.0e-6_wp)
      call check('the canopy-top wind is u*/beta', out%uh, out%ustar / geom%beta, 1.0e-14_wp)
      call check_true('the canopy-top wind is positive and below the wind at zref',                         &
                      out%uh > 0.0_wp .and. out%uh < U_REF, out%uh)
      call check_true('the cohort''s wind is below the canopy top''s', out%wind(1) <= out%uh, out%uh - out%wind(1))
   end subroutine test_canopy_top_wind

   !---~---
   !   4. The leaf boundary layer (eqs. (10)-(11)), through the kernel. An isothermal leaf has no
   ! free convection, so at the low Reynolds number of a 5 cm leaf in ~1.5 m/s its conductance is
   ! the laminar flat plate's, Nu = 0.60 Re^0.5 (Monteith & Unsworth 2013, Principles of
   ! Environmental Physics, ch. 10), g = Nu kappa_T / l, with the air's viscosity 1.51e-5 and
   ! thermal diffusivity 2.15e-5 m2/s at 20 C (their Appendix A.3). Within 1 %: the linear
   ! fits of the two air properties sit within 0.4 % of the table.
   !---~---
   subroutine test_boundary_layer()
      type(aero_params_t) :: cfg
      type(aero_out_t)    :: lo, hi, mid
      type(aero_args_t)   :: geom
      real(wp), parameter :: NU_20 = 1.51e-5_wp, KAPPA_20 = 2.15e-5_wp, WIDTH = 0.05_wp   ! [m2/s], [m2/s], [m]
      real(wp) :: g_plate
      call one_leaf_cohort(1.0_wp, lo, geom)
      call one_leaf_cohort(6.0_wp, hi, geom)
      call check_true('gbh positive above floor', lo%leaf_gbh(1) > cfg%gbhmos_min, lo%leaf_gbh(1))
      call check_true('gbh increases with wind', hi%leaf_gbh(1) > lo%leaf_gbh(1), hi%leaf_gbh(1) - lo%leaf_gbh(1))
      call one_leaf_cohort(3.0_wp, mid, geom)
      g_plate = 0.60_wp * sqrt(mid%wind(1) * WIDTH / NU_20) * KAPPA_20 / WIDTH
      call check('an isothermal 5 cm leaf: the laminar flat plate at 20 C', mid%leaf_gbh(1), g_plate,         &
                 1.0e-2_wp * g_plate)
   end subroutine test_boundary_layer

   !---~---
   !   4b. Mixed convection (eq. (11)). One cohort with leaf and wood 10 K above the canopy air, at a
   ! wind where forced and free convection both count. The reference rebuilds the Nusselt numbers
   ! of eq. (10) from the parameters and combines them as Churchill (1977): (Nu_f^3 + Nu_n^3)^(1/3),
   ! for the flat plate (leaf) and the cylinder (wood). The result is below the plain sum of the two
   ! and above the larger.
   !---~---
   subroutine test_mixed_convection()
      type(aero_params_t) :: cfg
      type(aero_args_t)   :: geom
      type(aero_out_t)    :: out
      real(wp), parameter :: T_AIR = 293.15_wp, DT = 10.0_wp, WIDTH = 0.05_wp, DIAM = 0.02_wp   ! [K], [K], [m], [m]
      real(wp) :: nu_v, al_th, re, gr, wind, ratio(1)
      real(wp) :: fl, nl, fw, nw
      call flow_geom(cfg, 1_ik, [20.0_wp], [0.5_wp], [0.0_wp], 0.0_wp, cfg%soil_rough, geom, ratio)
      call ensure_aero_out_capacity(out, 1_ik)
      call canopy_aerodynamics(cfg, neutral_env(0.5_wp), geom, 1_ik, ratio, [T_AIR + DT], [T_AIR + DT], [WIDTH],    &
                               [DIAM], out)
      wind  = out%wind(1)
      nu_v  = cfg%kin_visc0 * (1.0_wp + cfg%dkin_visc * (T_AIR - cfg%t_ref_air))
      al_th = cfg%th_diff0  * (1.0_wp + cfg%dth_diff  * (T_AIR - cfg%t_ref_air))
      !--- the leaf (flat plate)
      re = wind * WIDTH / nu_v
      gr = grav / (T_AIR * nu_v ** 2) * DT * WIDTH ** 3
      fl = max(cfg%aflat_lami * re ** cfg%nflat_lami, cfg%aflat_turb * re ** cfg%nflat_turb)
      nl = max(cfg%bflat_lami * gr ** cfg%mflat_lami, cfg%bflat_turb * gr ** cfg%mflat_turb)
      call check('a warm leaf: the cube root of the sum of the Nusselt cubes', out%leaf_gbh(1),            &
                 cbrt(fl ** 3 + nl ** 3) * al_th / WIDTH, 1.0e-3_wp * out%leaf_gbh(1))
      call check_true('a warm leaf: below the plain sum of the Nusselt numbers',                          &
                      out%leaf_gbh(1) < (fl + nl) * al_th / WIDTH, (fl + nl) * al_th / WIDTH - out%leaf_gbh(1))
      call check_true('a warm leaf: above the larger Nusselt number',                                     &
                      out%leaf_gbh(1) > max(fl, nl) * al_th / WIDTH, out%leaf_gbh(1) - max(fl, nl) * al_th / WIDTH)
      !--- the wood (cylinder)
      re = wind * DIAM / nu_v
      gr = grav / (T_AIR * nu_v ** 2) * DT * DIAM ** 3
      fw = max(cfg%ocyli_lami + cfg%acyli_lami * re ** cfg%ncyli_lami,                                    &
               cfg%ocyli_turb + cfg%acyli_turb * re ** cfg%ncyli_turb)
      nw = max(cfg%bcyli_lami * gr ** cfg%mcyli_lami, cfg%bcyli_turb * gr ** cfg%mcyli_turb)
      call check('warm wood: the cube root of the sum of the Nusselt cubes', out%wood_gbh(1),              &
                 cbrt(fw ** 3 + nw ** 3) * al_th / DIAM, 1.0e-3_wp * out%wood_gbh(1))
      call check_true('warm wood: below the plain sum of the Nusselt numbers',                            &
                      out%wood_gbh(1) < (fw + nw) * al_th / DIAM, (fw + nw) * al_th / DIAM - out%wood_gbh(1))
      call check_crossovers()
   end subroutine test_mixed_convection

   !---~---
   !   The laws alone against the larger of both: a leaf and wood from 0.05 to 20 m/s, 0.01 to 30 K
   ! warmer than the air, with the crossovers derived and without; and the laws at each crossover.
   !---~---
   subroutine check_crossovers()
      type(aero_params_t) :: both, alone
      type(aero_args_t)   :: geom
      type(aero_out_t)    :: a, b
      real(wp), parameter :: T_AIR = 293.15_wp, WIND(6) = [0.05_wp, 0.3_wp, 1.0_wp, 3.0_wp, 8.0_wp, 20.0_wp]
      real(wp), parameter :: DT(5) = [0.01_wp, 0.5_wp, 3.0_wp, 10.0_wp, 30.0_wp]
      real(wp) :: ratio(1), worst, x
      integer  :: i, j
      call derive_aero(alone)
      call check_true('every pair has a crossover', min(alone%re_cross_flat, alone%gr_cross_flat,        &
                      alone%re_cross_cyli, alone%gr_cross_cyli) > 0.0_wp)
      call flow_geom(both, 1_ik, [20.0_wp], [0.5_wp], [0.0_wp], 0.0_wp, both%soil_rough, geom, ratio)
      call ensure_aero_out_capacity(a, 1_ik)
      call ensure_aero_out_capacity(b, 1_ik)
      worst = 0.0_wp
      do i = 1, size(WIND)
         do j = 1, size(DT)
            call canopy_aerodynamics(both, neutral_env(WIND(i)), geom, 1_ik, ratio, [T_AIR + DT(j)],          &
                                     [T_AIR + DT(j)], [0.05_wp], [0.02_wp], a)
            call canopy_aerodynamics(alone, neutral_env(WIND(i)), geom, 1_ik, ratio, [T_AIR + DT(j)],         &
                                     [T_AIR + DT(j)], [0.05_wp], [0.02_wp], b)
            worst = max(worst, abs(b%leaf_gbh(1) / a%leaf_gbh(1) - 1.0_wp), abs(b%wood_gbh(1) / a%wood_gbh(1) - 1.0_wp))
         end do
      end do
      call check('the laws alone give the larger of both', worst, 0.0_wp, 4.0_wp * epsilon(1.0_wp))
      x = alone%re_cross_flat
      call check('the leaf''s forced laws meet at the crossover', alone%aflat_turb * x ** alone%nflat_turb,  &
                 alone%aflat_lami * x ** alone%nflat_lami, 1.0e-12_wp * alone%aflat_lami * x ** alone%nflat_lami)
      x = alone%re_cross_cyli
      call check('the wood''s forced laws meet at the crossover',                                          &
                 alone%ocyli_turb + alone%acyli_turb * x ** alone%ncyli_turb,                              &
                 alone%ocyli_lami + alone%acyli_lami * x ** alone%ncyli_lami,                              &
                 1.0e-12_wp * (alone%ocyli_lami + alone%acyli_lami * x ** alone%ncyli_lami))
   end subroutine check_crossovers

   !--- 5. Two cohorts under the default forcing.
   subroutine test_two_cohorts()
      type(aero_params_t) :: cfg
      type(aero_env_t)    :: env
      type(aero_args_t)   :: geom, geom_wood
      type(aero_out_t)    :: out, leafless
      integer(ik), parameter :: N = 2_ik
      real(wp), parameter :: HEIGHT(N) = [8.0_wp, 18.0_wp], LAI(N) = [1.5_wp, 2.0_wp]
      real(wp), parameter :: WAI(N) = [0.3_wp, 0.6_wp]
      real(wp), parameter :: TL(N) = [299.0_wp, 300.0_wp], TW(N) = [298.5_wp, 299.0_wp]
      real(wp), parameter :: LW(N) = [0.04_wp, 0.04_wp], BD(N) = [0.02_wp, 0.02_wp]
      real(wp) :: ratio(N), ratio_leafless(N), ratio_wood(N)
      call flow_geom(cfg, N, HEIGHT, LAI, 0.0_wp * LAI, 0.0_wp, cfg%soil_rough, geom, ratio)
      call ensure_aero_out_capacity(out, N)
      call canopy_aerodynamics(cfg, env, geom, N, ratio, TL, TW, LW, BD, out)

      call check_true('ustar > 0', out%ustar > 0.0_wp, out%ustar)
      call check_true('ggnet > 0', out%ggnet > 0.0_wp, out%ggnet)
      call check_true('ggnet <= ggsub (closed canopy)', out%ggnet <= out%ggsub + 1.0e-12_wp, out%ggsub - out%ggnet)
      call check_true('wind decreases top->bottom', out%wind(2) > out%wind(1), out%wind(2) - out%wind(1))
      call check('each cohort''s wind is its crown''s share of the canopy top''s', out%wind(2),            &
                 max(cfg%ugbmin, out%uh * ratio(2)), 1.0e-14_wp)
      call check_true('the top crown meets less than the canopy top''s wind, the lower one less still',     &
                      ratio(2) < 1.0_wp .and. ratio(1) < ratio(2), ratio(1))
      !--- The wind meets the wood as it meets the leaves: leafless crowns of the same plant area.
      call flow_geom(cfg, N, HEIGHT, 0.0_wp * LAI, LAI, 0.0_wp, cfg%soil_rough, geom, ratio_leafless)
      call ensure_aero_out_capacity(leafless, N)
      call canopy_aerodynamics(cfg, env, geom, N, ratio_leafless, TL, TW, LW, BD, leafless)
      call check('leafless crowns of the same wood area: the top cohort''s wind', leafless%wind(2),    &
                 out%wind(2), 1.0e-14_wp)
      call check('... and the bottom one''s', leafless%wind(1), out%wind(1), 1.0e-14_wp)
      !--- Wood on top of the leaves is more drag: the lower crown meets less of the canopy top's wind.
      call flow_geom(cfg, N, HEIGHT, LAI, WAI, 0.0_wp, cfg%soil_rough, geom_wood, ratio_wood)
      call check_true('leaves and wood: the lower crown meets less of the top''s wind than under the leaves alone', &
                      ratio_wood(1) < ratio(1), ratio(1) - ratio_wood(1))
      call check_true('... and the canopy''s displacement is deeper', geom_wood%displace > geom%displace,  &
                      geom_wood%displace - geom%displace)
   end subroutine test_two_cohorts

   !---~---
   !   The thin layer's conductance over a ground of roughness z0, CLM5's soil coefficient
   ! kappa u* / (0.13 (z0 u*/nu)^0.45) (Zeng & Dickinson 1998), with the air's viscosity linear in
   ! its temperature about 0 C, written out for the checks.
   !---~---
   real(wp) function clm_sublayer(cfg, ustar, temp, z0) result(g)
      type(aero_params_t), intent(in) :: cfg
      real(wp),            intent(in) :: ustar, temp, z0   ! [m/s], [K], [m]
      real(wp) :: nu
      nu = cfg%kin_visc0 * (1.0_wp + cfg%dkin_visc * (temp - cfg%t_ref_air))
      g  = von_karman * ustar / (0.13_wp * (z0 * ustar / nu) ** 0.45_wp)
   end function clm_sublayer

   !---~---
   !   The resistance of the air above the ground by Simpson's rule on a uniform canopy of one
   ! cohort (drag d_tot spread over [base, top]), for the wind of eq. (14) and the diffusivity
   ! K_h u/u_h + k_floor over [z_lo, z_hi]: the check on the closed forms of the library.
   !---~---
   real(wp) function simpson_resistance(d_tot, base, top, beta, k_top, k_floor, z_lo, z_hi) result(r)
      real(wp), intent(in) :: d_tot, base, top, beta, k_top, k_floor, z_lo, z_hi
      integer(ik), parameter :: NSEG = 20000_ik
      real(wp) :: dz, z, zeta_z, w, weight
      integer(ik) :: i
      dz = (z_hi - z_lo) / real(NSEG, wp)
      r  = 0.0_wp
      do i = 0_ik, NSEG
         z      = z_lo + dz * real(i, wp)
         zeta_z = d_tot * min(max((z - base) / (top - base), 0.0_wp), 1.0_wp)
         w      = exp(-(d_tot - zeta_z) / (2.0_wp * beta * beta))
         weight = merge(1.0_wp, merge(4.0_wp, 2.0_wp, mod(i, 2_ik) == 1_ik), i == 0_ik .or. i == NSEG)
         r      = r + weight / (k_top * w + k_floor)
      end do
      r = r * dz / 3.0_wp
   end function simpson_resistance

   !---~---
   !   6. The ground conductance (docs/science/canopy_aerodynamics.md eq. (7)): in series, the
   ! ground's sublayer then the air above it under K(z) = K_h u/u_h + a_K u* h + k_K. A patch
   ! with no plants, or with a vanishing area of them, has the bare ground's CLM5 conductance
   ! at either setting of (a_K, k_K); a canopy's air resistance is the integral of 1/K, found by
   ! quadrature of the wind of eq. (14); the pack, the litter and the soil add by their shares, each
   ! over its own roughness; and a cold ground lowers the air's resistance alone.
   !---~---
   subroutine test_ground_conductance()
      type(aero_params_t) :: cfg, cfg_a, cfg_k
      type(aero_env_t)    :: env
      type(aero_args_t)   :: geom
      type(aero_out_t)    :: out, out_a, out_k
      real(wp), parameter :: H = 20.0_wp, TL(1) = 293.15_wp, LW(1) = 0.04_wp, BD(1) = 0.02_wp
      real(wp) :: g_bare, ratio(1), none(1), zldis, k_top, k_floor, z_lo, z_hi, r_quad, gap
      integer(ik) :: setting
      cfg_a = cfg
      cfg_a%ground_eddy_scale = 0.004_wp
      cfg_a%ground_eddy_floor = 0.0_wp
      cfg_k = cfg
      cfg_k%ground_eddy_scale = 0.0_wp
      cfg_k%ground_eddy_floor = 0.001_wp
      env = neutral_env(3.0_wp)
      env%t_ground = env%can_temp + 2.0_wp           ! a warm ground: the stability factor is 1

      !--- Bare ground, at either setting: the sublayer alone, CLM5's bare-soil coefficient.
      call ensure_aero_out_capacity(out, 1_ik)
      call ensure_aero_out_capacity(out_a, 1_ik)
      call ensure_aero_out_capacity(out_k, 1_ik)
      do setting = 1_ik, 2_ik
         cfg = merge(cfg_a, cfg_k, setting == 1_ik)
         call flow_geom(cfg, 0_ik, none(1:0), none(1:0), none(1:0), 0.0_wp, cfg%soil_rough, geom, none(1:0))
         call canopy_aerodynamics(cfg, env, geom, 0_ik, none(1:0), TL, TL, LW, BD, out)
         g_bare = clm_sublayer(cfg, out%ustar, env%can_temp, cfg%soil_rough)
         call check('bare ground: no air resistance above the sublayer', out%rturb, 0.0_wp, 1.0e-12_wp)
         call check('bare ground: the CLM5 bare-soil conductance (a_K setting then k_K setting)', out%ggnet, g_bare,    &
                    1.0e-12_wp * g_bare)
         !--- A vanishing plant area gives the same: the ground conductance is continuous in the plants.
         call flow_geom(cfg, 1_ik, [H], [1.0e-8_wp], [0.0_wp], 0.0_wp, cfg%soil_rough, geom, ratio)
         call canopy_aerodynamics(cfg, env, geom, 1_ik, ratio, TL, TL, LW, BD, out)
         g_bare = clm_sublayer(cfg, out%ustar, env%can_temp, cfg%soil_rough)
         call check('a vanishing plant area reaches the bare-ground value', out%ggnet, g_bare, 1.0e-5_wp * g_bare)
      end do

      !--- A canopy of 4 m2/m2: the air's resistance is the integral of 1/K, by quadrature.
      cfg = cfg_a
      call flow_geom(cfg, 1_ik, [H], [4.0_wp], [0.0_wp], 0.0_wp, cfg%soil_rough, geom, ratio)
      call canopy_aerodynamics(cfg, env, geom, 1_ik, ratio, TL, TL, LW, BD, out_a)
      zldis   = max(env%zref_wind - geom%displace, 2.0_wp * geom%rough)
      k_top   = von_karman * out_a%ustar * (H - geom%displace) / (cfg%prandtl_turbulent * 1.0_wp)   ! neutral, phi_m = 1
      k_floor = cfg%ground_eddy_scale * out_a%ustar * H
      z_lo    = cfg%soil_rough
      z_hi    = geom%displace + geom%rough * exp(-cfg%roughness_sublayer)
      r_quad  = simpson_resistance(CD * 4.0_wp, 0.5_wp * H, H, geom%beta, k_top, k_floor, z_lo, z_hi)
      call check('a canopy: the air''s resistance is the integral of 1/K (a_K setting)', out_a%rturb, r_quad,    &
                 1.0e-6_wp * r_quad)
      call check('... in series with the sublayer', out_a%ggnet, 1.0_wp / (1.0_wp / out_a%ggsub + r_quad),       &
                 1.0e-6_wp * out_a%ggnet)
      cfg = cfg_k
      call flow_geom(cfg, 1_ik, [H], [4.0_wp], [0.0_wp], 0.0_wp, cfg%soil_rough, geom, ratio)
      call canopy_aerodynamics(cfg, env, geom, 1_ik, ratio, TL, TL, LW, BD, out_k)
      k_top  = von_karman * out_k%ustar * (H - geom%displace) / cfg%prandtl_turbulent
      r_quad = simpson_resistance(CD * 4.0_wp, 0.5_wp * H, H, geom%beta, k_top, cfg%ground_eddy_floor, z_lo, z_hi)
      call check('a canopy: the same for the k_K setting', out_k%rturb, r_quad, 1.0e-6_wp * r_quad)
      call check_true('a dense canopy shuts the ground off more under the diffusivity floor setting than the scale setting', &
                      out_k%rturb > out_a%rturb, out_k%rturb - out_a%rturb)

      !--- The pack, the litter and the soil add by their exposed shares, each over its roughness.
      cfg = cfg_a
      cfg%litter_roughness = 0.03_wp
      env%share_pack   = 0.3_wp
      env%share_litter = 0.2_wp
      call flow_geom(cfg, 0_ik, none(1:0), none(1:0), none(1:0), 0.0_wp, cfg%soil_rough, geom, none(1:0))
      call canopy_aerodynamics(cfg, env, geom, 0_ik, none(1:0), TL, TL, LW, BD, out)
      call check('the sublayer: the shares of pack, litter and soil, each by its own roughness', out%ggsub,          &
                 0.3_wp * clm_sublayer(cfg, out%ustar, env%can_temp, cfg%snow_rough)                                  &
                 + 0.2_wp * clm_sublayer(cfg, out%ustar, env%can_temp, 0.03_wp)                                       &
                 + 0.5_wp * clm_sublayer(cfg, out%ustar, env%can_temp, cfg%soil_rough), 1.0e-12_wp * out%ggsub)
      call check_true('a smoother pack raises the sublayer''s conductance over the soil''s',                          &
                      clm_sublayer(cfg, out%ustar, env%can_temp, cfg%snow_rough)                                      &
                      > clm_sublayer(cfg, out%ustar, env%can_temp, cfg%soil_rough), out%ggsub)
      env%share_pack   = 0.0_wp
      env%share_litter = 0.0_wp

      !--- A ground colder than the canopy air lowers the air's resistance's conductance, not the sublayer's.
      cfg = cfg_a
      call flow_geom(cfg, 1_ik, [H], [4.0_wp], [0.0_wp], 0.0_wp, cfg%soil_rough, geom, ratio)
      env%t_ground = env%can_temp - 0.2_wp
      call canopy_aerodynamics(cfg, env, geom, 1_ik, ratio, TL, TL, LW, BD, out)
      gap = 2.0_wp * grav * H * (env%can_temp - env%t_ground) / ((env%can_temp + env%t_ground) * out%ustar ** 2)
      call check_true('the stability is below its cap here', gap > 0.0_wp .and. gap < 10.0_wp, gap)
      call check('a cold ground: the factor 1 + gamma_g stab on the air''s resistance alone', out%ggnet,             &
                 1.0_wp / (1.0_wp / out%ggsub + (1.0_wp + cfg%gamma_g * gap) * out%rturb), 1.0e-12_wp * out%ggnet)
      call check('... and the resistance itself is the warm ground''s', out%rturb, out_a%rturb, 1.0e-12_wp * out_a%rturb)

      !--- A canopy the pack buries leaves no air above the pack to resist: the sublayer alone.
      env%t_ground = env%can_temp + 2.0_wp
      call flow_geom(cfg, 1_ik, [H], [0.0_wp], [0.0_wp], H + 1.0_wp, cfg%soil_rough, geom, ratio)
      call canopy_aerodynamics(cfg, env, geom, 1_ik, ratio, TL, TL, LW, BD, out)
      call check('a buried canopy: the sublayer alone', out%ggnet, clm_sublayer(cfg, out%ustar, env%can_temp,       &
                 cfg%soil_rough), 1.0e-12_wp * out%ggnet)
   end subroutine test_ground_conductance

   !---~---
   !   6b. phi_m (momentum_profile_slope), the slope of the momentum denominator D_m in the logarithm
   ! of the height at a fixed Obukhov length: 1 at neutral, the closed forms in each of the four
   ! ranges, and continuous across their transitions at -zeta_m and 1.
   !---~---
   subroutine test_momentum_slope()
      type(aero_params_t) :: cfg
      real(wp), parameter :: EPS = 1.0e-9_wp
      call check('phi_m is 1 at neutral', momentum_profile_slope(0.0_wp, cfg), 1.0_wp, 0.0_wp)
      call check('stable: 1 + 5 zeta', momentum_profile_slope(0.4_wp, cfg), 3.0_wp, 1.0e-14_wp)
      call check('very stable: 5 + zeta', momentum_profile_slope(3.0_wp, cfg), 8.0_wp, 1.0e-14_wp)
      call check('unstable: (1 - 16 zeta)^(-1/4)', momentum_profile_slope(-0.5_wp, cfg), 9.0_wp ** (-0.25_wp), 1.0e-14_wp)
      call check('very stable meets stable at 1', momentum_profile_slope(1.0_wp + EPS, cfg),                         &
                 momentum_profile_slope(1.0_wp, cfg), 1.0e-8_wp)
      call check('very unstable meets unstable at -zeta_m, within the constants'' rounding',                         &
                 momentum_profile_slope(-cfg%zeta_m - EPS, cfg), momentum_profile_slope(-cfg%zeta_m + EPS, cfg), 2.0e-3_wp)
      call check_true('unstable conditions give a smaller slope than neutral, stable a larger',                      &
                      momentum_profile_slope(-1.0_wp, cfg) < 1.0_wp .and. momentum_profile_slope(1.0_wp, cfg) > 1.0_wp, &
                      momentum_profile_slope(-1.0_wp, cfg))
   end subroutine test_momentum_slope

   !---~---
   !   7. Tied cohorts share one wind (docs/science/canopy_aerodynamics.md eq. (14)), as they share
   ! one radiation layer: test_two_cohorts' stand with its top crown split into two cohorts of half
   ! the leaf area each must give every cohort the wind the unsplit stand gives it.
   !---~---
   subroutine test_tied_layer()
      type(aero_params_t) :: cfg
      type(aero_env_t)    :: env
      type(aero_args_t)   :: geom, geom_split
      type(aero_out_t)    :: one, split
      real(wp), parameter :: H2(2) = [8.0_wp, 18.0_wp], LAI2(2) = [1.5_wp, 2.0_wp]
      real(wp), parameter :: TL2(2) = [299.0_wp, 300.0_wp], TW2(2) = [298.5_wp, 299.0_wp]
      real(wp), parameter :: LW2(2) = [0.04_wp, 0.04_wp], BD2(2) = [0.02_wp, 0.02_wp]
      real(wp), parameter :: H3(3) = [8.0_wp, 18.0_wp, 18.0_wp], LAI3(3) = [1.5_wp, 1.0_wp, 1.0_wp]
      real(wp), parameter :: TL3(3) = [299.0_wp, 300.0_wp, 300.0_wp], TW3(3) = [298.5_wp, 299.0_wp, 299.0_wp]
      real(wp), parameter :: LW3(3) = [0.04_wp, 0.04_wp, 0.04_wp], BD3(3) = [0.02_wp, 0.02_wp, 0.02_wp]
      real(wp) :: ratio2(2), ratio3(3)
      call flow_geom(cfg, 2_ik, H2, LAI2, 0.0_wp * LAI2, 0.0_wp, cfg%soil_rough, geom, ratio2)
      call flow_geom(cfg, 3_ik, H3, LAI3, 0.0_wp * LAI3, 0.0_wp, cfg%soil_rough, geom_split, ratio3)
      call check('tied: the same displacement', geom_split%displace, geom%displace, 1.0e-13_wp)
      call check('tied: the same roughness', geom_split%rough, geom%rough, 1.0e-13_wp)
      call ensure_aero_out_capacity(one, 2_ik)
      call ensure_aero_out_capacity(split, 3_ik)
      call canopy_aerodynamics(cfg, env, geom, 2_ik, ratio2, TL2, TW2, LW2, BD2, one)
      call canopy_aerodynamics(cfg, env, geom_split, 3_ik, ratio3, TL3, TW3, LW3, BD3, split)
      call check('tied: both halves of the top crown meet its wind', split%wind(2), one%wind(2), 1.0e-12_wp)
      call check('tied: the two halves meet the same wind', split%wind(3), split%wind(2), 0.0_wp)
      call check('tied: the cohort below meets the wind it met under the whole crown', split%wind(1),     &
                 one%wind(1), 1.0e-12_wp)
      call check('tied: the same leaf boundary layer', split%leaf_gbh(3), one%leaf_gbh(2), 1.0e-12_wp)
   end subroutine test_tied_layer

   !---~---
   !   8. The caller's cohort order. The kernel takes the cohorts in any order: the same stand
   ! handed tallest first or shortest first gives each cohort the same wind and boundary layer,
   ! the tall one more of each. The wood's boundary layer follows the wood's own temperature (free
   ! convection is driven by the surface-air difference), which catches one temperature array
   ! passed for both, letting a warm leaf raise the wood's conductance.
   !---~---
   subroutine test_caller_order()
      type(aero_params_t) :: cfg
      type(aero_env_t)    :: env
      type(aero_args_t)   :: geom, geom_up
      type(aero_out_t)    :: out, out_up, ref, warm_leaf, warm_wood
      integer(ik), parameter :: N = 2_ik
      real(wp), parameter :: HEIGHT(N) = [18.0_wp, 6.0_wp], LAI(N) = [2.0_wp, 2.0_wp]   ! tallest first
      real(wp), parameter :: LW(N) = [0.04_wp, 0.04_wp], BD(N) = [0.02_wp, 0.02_wp]
      real(wp)    :: t_air(N), t_warm(N), ratio(N), ratio_up(N)
      env%u_ref = 3.0_wp
      call flow_geom(cfg, N, HEIGHT, LAI, 0.0_wp * LAI, 0.0_wp, cfg%soil_rough, geom, ratio)
      call ensure_aero_out_capacity(out, N)
      call canopy_aerodynamics(cfg, env, geom, N, ratio, [300.0_wp, 300.0_wp], [300.0_wp, 300.0_wp], LW, BD, out)
      call check_true('caller order: the tall cohort (index 1) meets more wind', out%wind(1) > out%wind(2),        &
                      out%wind(1) - out%wind(2))
      call check_true('caller order: the tall cohort has the larger leaf boundary layer',                          &
                      out%leaf_gbw(1) > out%leaf_gbw(2), out%leaf_gbw(1) - out%leaf_gbw(2))
      !--- The same stand shortest first.
      call flow_geom(cfg, N, HEIGHT(N:1:-1), LAI(N:1:-1), 0.0_wp * LAI, 0.0_wp, cfg%soil_rough, geom_up, ratio_up)
      call ensure_aero_out_capacity(out_up, N)
      call canopy_aerodynamics(cfg, env, geom_up, N, ratio_up, [300.0_wp, 300.0_wp], [300.0_wp, 300.0_wp], LW, BD, out_up)
      call check('caller order: the same wind for the tall cohort in either order', out_up%wind(2), out%wind(1), 1.0e-12_wp)
      call check('caller order: ... and for the short one', out_up%wind(1), out%wind(2), 1.0e-12_wp)
      t_air  = env%can_temp
      t_warm = env%can_temp + 8.0_wp
      call ensure_aero_out_capacity(ref, N)
      call ensure_aero_out_capacity(warm_leaf, N)
      call ensure_aero_out_capacity(warm_wood, N)
      call canopy_aerodynamics(cfg, env, geom, N, ratio, t_air, t_air, LW, BD, ref)
      call canopy_aerodynamics(cfg, env, geom, N, ratio, t_warm, t_air, LW, BD, warm_leaf)
      call canopy_aerodynamics(cfg, env, geom, N, ratio, t_air, t_warm, LW, BD, warm_wood)
      call check_true('the wood''s boundary layer ignores the leaf temperature',                                   &
                      all(warm_leaf%wood_gbh(1:N) == ref%wood_gbh(1:N)), maxval(abs(warm_leaf%wood_gbh(1:N) - ref%wood_gbh(1:N))))
      call check_true('warm leaves raise the leaf boundary layer (free convection)',                               &
                      all(warm_leaf%leaf_gbh(1:N) > ref%leaf_gbh(1:N)), minval(warm_leaf%leaf_gbh(1:N) - ref%leaf_gbh(1:N)))
      call check_true('warm wood raises the wood boundary layer (free convection)',                                &
                      all(warm_wood%wood_gbh(1:N) > ref%wood_gbh(1:N)), minval(warm_wood%wood_gbh(1:N) - ref%wood_gbh(1:N)))
   end subroutine test_caller_order

   !---~---
   !   9. The reference level (docs/science/canopy_aerodynamics.md §2, "The reference level"): the
   ! surface layer compares the canopy air with the air at the canopy-air top, both referenced
   ! to that level, so canopy air at the temperature and humidity of the air there is neutral,
   ! with no temperature scale, whatever zref is. Referencing only the air to the ground would
   ! solve it as stable, tstar = heat_transfer_factor*(g/cp)*zref.
   !---~---
   subroutine test_reference_level()
      type(aero_params_t) :: cfg
      type(aero_env_t)    :: env
      type(aero_args_t)   :: geom
      type(aero_out_t)    :: out
      real(wp) :: ratio(1)
      call flow_geom(cfg, 1_ik, [38.0_wp], [5.0_wp], [0.0_wp], 0.0_wp, cfg%soil_rough, geom, ratio)
      call set_aero_env_atm(env, 3.0_wp, 43.0_wp, 43.0_wp, 300.0_wp, 0.015_wp)
      call set_aero_env_canopy(env, 300.0_wp, 0.015_wp, 300.0_wp)
      call ensure_aero_out_capacity(out, 1_ik)
      call canopy_aerodynamics(cfg, env, geom, 1_ik, ratio, [300.0_wp], [300.0_wp], [0.04_wp], [0.02_wp], out)
      call check('reference level: canopy air like the air above has no temperature scale', out%tstar, 0.0_wp, 0.0_wp)
      call check('reference level: canopy air like the air above is neutral', out%zeta, 0.0_wp, 0.0_wp)
   end subroutine test_reference_level

   !---~---
   !   9b. Separate heights for the wind and the scalars: a wind at 25 m and temperature and humidity at
   ! 8 m over a surface of z0 = 0.1 m and d = 4 m. Neutral, u* = kappa u / ln((25 - d)/z0) and the
   ! scalar factor kappa / ln((8 - d)/z0); a lower scalar height gives the larger factor whatever
   ! the stability.
   !---~---
   subroutine test_separate_heights()
      type(aero_params_t) :: cfg
      real(wp), parameter :: U = 4.0_wp, D = 4.0_wp, Z0 = 0.1_wp, ZW = 25.0_wp, ZT = 8.0_wp
      real(wp) :: ustar, f_t, zeta, rib, obu, us_w, f_w, f_low, f_high
      integer(ik) :: k
      real(wp), parameter :: AIR_DELTA(3) = [0.0_wp, -3.0_wp, 3.0_wp]   ! [K] canopy air minus air: neutral, warm, cold
      call mo_surface_layer(cfg, U, ZW, ZT, D, Z0, 298.15_wp, 0.010_wp, 298.15_wp, 0.010_wp, ustar, f_t, zeta, rib, obu)
      call check('separate heights, neutral: u* is the log law''s at the wind''s height', ustar,               &
                 von_karman * U / log((ZW - D) / Z0), 1.0e-6_wp)
      call check('separate heights, neutral: the scalar factor is the log law''s at the scalars'' height', f_t, &
                 von_karman / log((ZT - D) / Z0), 1.0e-6_wp)
      do k = 1_ik, 3_ik
         call mo_surface_layer(cfg, U, ZW, ZW, D, Z0, 298.15_wp, 0.010_wp, 298.15_wp - AIR_DELTA(k), 0.010_wp,   &
                               us_w, f_w, zeta, rib, obu)
         call mo_surface_layer(cfg, U, ZW, ZT, D, Z0, 298.15_wp, 0.010_wp, 298.15_wp - AIR_DELTA(k), 0.010_wp,   &
                               ustar, f_low, zeta, rib, obu)
         call check_true('a lower scalar height conducts more', f_low > f_w, f_low - f_w)
         call mo_surface_layer(cfg, U, ZW, ZW + 5.0_wp, D, Z0, 298.15_wp, 0.010_wp, 298.15_wp - AIR_DELTA(k),   &
                               0.010_wp, ustar, f_high, zeta, rib, obu)
         call check_true('a higher scalar height conducts less', f_high < f_w, f_w - f_high)
      end do
   end subroutine test_separate_heights

   !---~---
   !   10. The pack as the bed the canopy stands on (docs/science/canopy_aerodynamics.md §1, eq. (15)):
   ! a 2 m shrub, its crown from 1 m, under a pack swept from bare ground to 1.5 times its height, its
   ! leaf area above the pack (crown_exposed_fraction) the drag. The displacement lies between the
   ! pack's top and the canopy's, moves continuously with the pack, and under a pack above the shrub
   ! is the pack's top with the ground's own roughness, 1.21 of it, over it.
   !---~---
   subroutine test_pack_bed()
      type(aero_params_t) :: cfg
      type(aero_args_t)   :: geom
      integer(ik), parameter :: NS = 61_ik
      real(wp), parameter :: H = 2.0_wp, LAI = 1.5_wp, BASE_FRACTION = 0.5_wp   ! [m], [m2/m2], [-]
      real(wp) :: depth(NS), d(NS), z0(NS), step, ratio(1), exposed, z0_floor
      logical  :: inside
      integer(ik) :: k, nlast
      step = 1.5_wp * H / real(NS - 1_ik, wp)
      inside = .true.
      do k = 1_ik, NS
         depth(k) = step * real(k - 1_ik, wp)
         exposed  = crown_exposed_fraction(H, depth(k), BASE_FRACTION, 0.0_wp)
         call flow_geom(cfg, 1_ik, [H], [LAI * exposed], [0.0_wp], depth(k), cfg%soil_rough, geom, ratio)
         d(k)  = geom%displace
         z0(k) = geom%rough
         if (d(k) < depth(k) - 1.0e-12_wp .or. d(k) > max(H, geom%veg_height) + 1.0e-12_wp) inside = .false.
      end do
      call check_true('the displacement lies between the pack''s top and the canopy''s', inside, d(1))
      call check_true('the displacement moves continuously with the pack''s depth',                             &
                      all(abs(d(2:) - d(:NS - 1_ik)) <= 2.0_wp * step), maxval(abs(d(2:) - d(:NS - 1_ik))))
      z0_floor = cfg%soil_rough * exp(cfg%roughness_sublayer)
      !---~---
      !   Under a pack that leaves less than a twentieth of the crown the roughness is the ground's
      ! within a tenth: it falls to a shade under it as the canopy's last drag leaves, then returns.
      !---~---
      nlast = count(depth <= 0.95_wp * H)
      call check_true('a deeper pack never raises the roughness while it leaves a twentieth of the crown',        &
                      all(z0(2:nlast) <= z0(:nlast - 1_ik) * (1.0_wp + 1.0e-9_wp)), maxval(z0(2:nlast) - z0(:nlast - 1_ik)))
      call check_true('under a pack within 2 % of the canopy''s height the roughness is within a tenth of the ground''s', &
                      all(abs(pack(z0, depth >= 0.98_wp * H) / z0_floor - 1.0_wp) <= 0.1_wp),                       &
                      maxval(abs(pack(z0, depth >= 0.98_wp * H) / z0_floor - 1.0_wp)))
      call check('under a pack above the shrub: the displacement is the pack''s top', d(NS), depth(NS), 1.0e-12_wp)
      call check('... and the roughness is the ground''s, exp(psi_h) of it', z0(NS), z0_floor, 1.0e-12_wp)
      call check_true('a shrub in the open is rougher than under that pack', z0(1) > z0(NS), z0(1))
      !---~---
      !   A crown's share above the pack: whole with no pack or a pack below its base, none under a
      ! pack above its top, and linear in between; a bend lowers the top only under snow.
      !---~---
      call check('no pack: the crown is whole', crown_exposed_fraction(0.3_wp, 0.0_wp, 0.0_wp, 0.5_wp), 1.0_wp, 0.0_wp)
      call check('a pack below the crown''s base leaves it whole', crown_exposed_fraction(2.0_wp, 0.9_wp, 0.5_wp, 0.0_wp), &
                 1.0_wp, 0.0_wp)
      call check('a pack above the top buries it', crown_exposed_fraction(0.3_wp, 0.4_wp, 0.0_wp, 0.0_wp), 0.0_wp, 0.0_wp)
      call check('a crown from the ground, half under the pack', crown_exposed_fraction(0.4_wp, 0.2_wp, 0.0_wp, 0.0_wp), &
                 0.5_wp, 1.0e-15_wp)
      call check('a crown from 1 m to 2 m, a 1.5 m pack: half', crown_exposed_fraction(2.0_wp, 1.5_wp, 0.5_wp, 0.0_wp),  &
                 0.5_wp, 1.0e-15_wp)
      call check('a pack bends a 0.4 m shrub to 0.2 m, under 0.2 m of snow', crown_exposed_fraction(0.4_wp, 0.2_wp,     &
                 0.0_wp, 0.5_wp), 0.0_wp, 0.0_wp)
   end subroutine test_pack_bed

   !---~---
   !   11. The canopy-air <-> atmosphere conductances (docs/science/canopy_aerodynamics.md eq. (6)),
   ! re-solved at a canopy-air state (canopy_air_conductances) from the surface layer and the
   ! roughness, under a wind u at zref = 30 m (neutral_env). Neutral, u* = kappa u / ln and the
   ! profile factor is kappa / ln, ln = ln((zref - d)/z0), so g = rho_dry kappa^2 u / ln^2, the dry
   ! air exchanged; vapour takes the heat factor (z0q = z0h) and CO2 counts that dry air's moles,
   ! g / M_dry.
   !---~---
   subroutine test_cas_conductances()
      type(aero_params_t) :: cfg
      type(aero_env_t)    :: env
      type(aero_args_t)   :: geom
      type(aero_out_t)    :: out
      real(wp), parameter :: RHO = 1.2_wp, H = 20.0_wp, ZREF = 30.0_wp, U = 3.0_wp, PAI = 3.0_wp
      real(wp), parameter :: PACK_DEPTH(4) = [0.0_wp, 0.5_wp, 1.0_wp, 2.0_wp]   ! [m]
      real(wp) :: gh, gv, gc, g_log, ln, g(4), gk_h, gk_v, gk_c, ratio(1), exposed
      integer(ik) :: k
      env = neutral_env(U)
      call flow_geom(cfg, 1_ik, [H], [PAI], [0.0_wp], 0.0_wp, cfg%soil_rough, geom, ratio)
      call canopy_air_conductances(cfg, env, geom%displace, geom%rough, RHO, env%theta_atm, env%shv_atm, gh, gv, gc)
      ln    = log((ZREF - geom%displace) / geom%rough)
      g_log = RHO * von_karman ** 2 * U / ln ** 2
      call check('neutral: g = rho_dry kappa^2 u / ln^2((zref - d)/z0)', gh, g_log, 1.0e-12_wp * g_log)
      call check('vapour takes the enthalpy''s conductance (z0q = z0h)', gv, gh, 0.0_wp)
      call check('CO2: the same exchange counted in the dry air''s moles, 1/M_dry per kg', gc,                 &
                 gh / mmdry, 1.0e-12_wp * gc)
      !--- More wind conducts more: neutral, in proportion to it.
      do k = 1_ik, 4_ik
         env = neutral_env(U * 2.0_wp ** (k - 1_ik))
         call canopy_air_conductances(cfg, env, geom%displace, geom%rough, RHO, env%theta_atm, env%shv_atm, g(k), gv, gc)
      end do
      call check_true('a stronger wind conducts more', all(g(2:) > g(:3)), minval(g(2:) - g(:3)))
      call check('neutral, the conductance is linear in the wind', g(4), 8.0_wp * g(1), 1.0e-12_wp * g(4))
      !--- A rougher canopy (taller, under the same zref) conducts more.
      env = neutral_env(U)
      do k = 1_ik, 4_ik
         call flow_geom(cfg, 1_ik, [2.5_wp * 2.0_wp ** (k - 1_ik)], [PAI], [0.0_wp], 0.0_wp, cfg%soil_rough, geom, ratio)
         call canopy_air_conductances(cfg, env, geom%displace, geom%rough, RHO, env%theta_atm, env%shv_atm, g(k), gv, gc)
      end do
      call check_true('a rougher canopy conducts more (h 2.5, 5, 10, 20 m)', all(g(2:) > g(:3)),               &
                      minval(g(2:) - g(:3)))
      !--- A 2 m shrub under a deepening pack (0, 0.5, 1, 2 m) conducts less.
      do k = 1_ik, 4_ik
         exposed = crown_exposed_fraction(2.0_wp, PACK_DEPTH(k), 0.5_wp, 0.0_wp)
         call flow_geom(cfg, 1_ik, [2.0_wp], [1.5_wp * exposed], [0.0_wp], PACK_DEPTH(k), cfg%soil_rough, geom, ratio)
         call canopy_air_conductances(cfg, env, geom%displace, geom%rough, RHO, env%theta_atm, env%shv_atm, g(k), gv, gc)
      end do
      call check_true('a canopy on a deepening pack conducts less', all(g(2:) < g(:3)), maxval(g(2:) - g(:3)))
      !---~---
      !   Canopy air 3 K colder than the air above (stable) conducts less than neutral, 3 K warmer
      ! (unstable) more.
      !---~---
      call flow_geom(cfg, 1_ik, [H], [PAI], [0.0_wp], 0.0_wp, cfg%soil_rough, geom, ratio)
      call canopy_air_conductances(cfg, env, geom%displace, geom%rough, RHO, env%theta_atm - 3.0_wp, env%shv_atm, g(1), gv, gc)
      call canopy_air_conductances(cfg, env, geom%displace, geom%rough, RHO, env%theta_atm + 3.0_wp, env%shv_atm, g(2), gv, gc)
      call check_true('stable canopy air conducts less than neutral', g(1) < gh, gh - g(1))
      call check_true('unstable canopy air conducts more than neutral', g(2) > gh, g(2) - gh)
      !---~---
      !   The patch kernel's u* and profile factors at its own, unstable canopy air give, through
      ! cas_atm_conductances, the conductances the re-solve finds at that state: the frozen
      ! record's and the march's are one exchange.
      !---~---
      env%can_temp = env%theta_atm + 3.0_wp
      env%can_shv  = 0.012_wp
      call ensure_aero_out_capacity(out, 1_ik)
      call canopy_aerodynamics(cfg, env, geom, 1_ik, ratio, [env%can_temp], [env%can_temp], [0.05_wp], [0.02_wp], out)
      call cas_atm_conductances(RHO, out%ustar, out%heat_transfer_factor, out%vapour_transfer_factor, gk_h, gk_v, &
                                gk_c)
      call canopy_air_conductances(cfg, env, geom%displace, geom%rough, RHO, env%can_temp, env%can_shv, gh, gv, gc)
      call check('the kernel''s u* through cas_atm_conductances: the re-solved enthalpy conductance', gk_h, gh,   &
                 1.0e-12_wp * gh)
      call check('... and the re-solved vapour and CO2 conductances', abs(gk_v - gv) / gv + abs(gk_c - gc) / gc,  &
                 0.0_wp, 1.0e-12_wp)
   end subroutine test_cas_conductances

   !---~---
   !   One cohort over a 20 m canopy under the air and ground states env, with the aerodynamic
   ! parameters cfg: the evaluation's guard counts are in out.
   !---~---
   subroutine guard_case(cfg, env, out)
      type(aero_params_t), intent(in)    :: cfg
      type(aero_env_t),    intent(in)    :: env
      type(aero_out_t),    intent(inout) :: out
      type(aero_args_t) :: geom
      real(wp) :: ratio(1)
      call flow_geom(cfg, 1_ik, [20.0_wp], [0.5_wp], [0.0_wp], 0.0_wp, cfg%soil_rough, geom, ratio)
      call ensure_aero_out_capacity(out, 1_ik)
      call canopy_aerodynamics(cfg, env, geom, 1_ik, ratio, [293.15_wp], [293.15_wp], [0.05_wp], [0.02_wp], out)
   end subroutine guard_case

   !---~---
   !   The guards' counts (docs/science/diagnostics.md): a neutral breeze touches none of them; a
   ! calm over a strongly stable canopy air raises the wind to its floor, sits friction velocity at
   ! its floor and holds the stability at its bound; a canopy air far warmer than its ground
   ! holds the ground's stability at its cap; a conductance floor above every value counts each
   ! boundary layer, leaf and wood.
   !---~---
   subroutine test_guard_counts()
      type(aero_params_t) :: cfg
      type(aero_env_t)    :: env
      type(aero_out_t)    :: out
      real(wp)    :: raw
      integer(ik) :: iu, nhit
      print '(a)', 'test_guard_counts:'
      nhit = 0_ik
      call guard_case(cfg, neutral_env(3.0_wp), out)
      call check_true('guards: a neutral breeze touches none of the floors and caps',                          &
                      out%n_ustar_floor + out%n_zeta_held + out%n_wind_ref_floor + out%n_ground_stab_cap       &
                      + out%n_gbh_floor == 0_ik, real(out%n_ustar_floor, wp))
      env = neutral_env(0.2_wp)
      env%can_temp = 283.15_wp
      env%t_ground = 283.15_wp
      call guard_case(cfg, env, out)
      call check_true('guards: a wind under ubmin is counted', out%n_wind_ref_floor == 1_ik, real(out%n_wind_ref_floor, wp))
      call check_true('guards: a strongly stable calm sits friction velocity at its floor',                    &
                      out%n_ustar_floor == 1_ik .and. out%ustar == cfg%ustmin, out%ustar)
      call check_true('guards: ...and holds the stability at its bound', out%n_zeta_held == 1_ik, real(out%n_zeta_held, wp))
      call check_true('guards: a cohort wind at its floor is counted once',                                    &
                      out%n_wind_cohort_floor == merge(1_ik, 0_ik, out%wind(1) == cfg%ugbmin), out%wind(1))
      do iu = 1_ik, 3_ik
         env = neutral_env(0.7_wp + 1.0_wp * real(iu - 1_ik, wp))
         env%can_temp = 303.15_wp
         env%t_ground = 263.15_wp
         call guard_case(cfg, env, out)
         raw = 2.0_wp * grav * 20.0_wp * (env%can_temp - env%t_ground) / ((env%can_temp + env%t_ground) * out%ustar ** 2)
         call check_true('guards: the ground stability is counted exactly when it exceeds its cap',             &
                         out%n_ground_stab_cap == merge(1_ik, 0_ik, raw > 10.0_wp), raw)
         nhit = nhit + out%n_ground_stab_cap
      end do
      call check_true('guards: a canopy air far warmer than its ground holds the ground stability at its cap',  &
                      nhit > 0_ik, real(nhit, wp))
      cfg%gbhmos_min = 1.0e3_wp
      call guard_case(cfg, neutral_env(3.0_wp), out)
      call check_true('guards: a boundary-layer floor above every value counts the leaf and the wood',         &
                      out%n_gbh_floor == 2_ik, real(out%n_gbh_floor, wp))
      call check_true('guards: ...and the ground stability is free again', out%n_ground_stab_cap == 0_ik,       &
                      real(out%n_ground_stab_cap, wp))
   end subroutine test_guard_counts

end program test_canopy_aerodynamics
