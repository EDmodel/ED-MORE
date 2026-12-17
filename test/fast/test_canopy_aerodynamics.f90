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
!   5. TWO COHORTS (canopy_aerodynamics, eq. (14)): u* and the ground conductance are
!      positive, a closed canopy couples the ground less than bare soil, and the wind
!      falls top to bottom through the drag of the crowns above, of leaf and wood area
!      alike: leafless crowns of the same wood area meet the same wind, and wood slows it.
!   6. OPEN CANOPY (canopy_aerodynamics, eq. (7)): the ground conductance is the bare
!      value at W = 1, the dense-canopy value at W = 0, and rises monotonically between;
!      W = exp(-(LAI + WAI)); a bare patch couples as CLM5 couples bare soil. A ground colder
!      than the canopy air lowers the whole blend by 1/(1 + gamma_g stab), the open ground's
!      share too, over the canopy's height above the pack, so a buried canopy damps less.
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
!      neutral, the log law's rho kappa^2 u / ln^2((zref - d)/z0) for enthalpy and vapour,
!      and the dry air's moles for CO2; more wind or a rougher canopy conducts more, a
!      buried canopy less, stable canopy air less and unstable more; at the patch kernel's
!      own state the re-solve gives what cas_atm_conductances makes of the kernel's u*.
!---~---
program test_canopy_aerodynamics
   use ed_test_assert,           only : check, check_true, test_report
   use ed_kinds,                 only : wp, ik
   use ed_constants,             only : von_karman, mmdry, grav
   use ed_biophysics_params,     only : aero_params_t
   use ed_therm_lib,             only : cas_molar_density
   use ed_canopy_aerodynamics,   only : aero_env_t, aero_args_t, aero_out_t, ensure_aero_out_capacity,          &
                                        canopy_aerodynamics, mo_surface_layer, open_canopy_fraction,             &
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
   call test_open_canopy()
   call test_stable_ground()
   call test_tied_layer()
   call test_caller_order()
   call test_reference_level()
   call test_separate_heights()
   call test_pack_bed()
   call test_cas_conductances()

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
      geom%opencan_frac = 0.0_wp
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
      geom%opencan_frac = 0.0_wp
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
   end subroutine test_mixed_convection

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
      geom%opencan_frac = 0.0_wp
      call ensure_aero_out_capacity(out, N)
      call canopy_aerodynamics(cfg, env, geom, N, ratio, TL, TW, LW, BD, out)

      call check_true('ustar > 0', out%ustar > 0.0_wp, out%ustar)
      call check_true('ggnet > 0', out%ggnet > 0.0_wp, out%ggnet)
      call check_true('ggnet <= ggbare (closed canopy)', out%ggnet <= out%ggbare + 1.0e-12_wp, out%ggbare - out%ggnet)
      call check_true('wind decreases top->bottom', out%wind(2) > out%wind(1), out%wind(2) - out%wind(1))
      call check('each cohort''s wind is its crown''s share of the canopy top''s', out%wind(2),            &
                 max(cfg%ugbmin, out%uh * ratio(2)), 1.0e-14_wp)
      call check_true('the top crown meets less than the canopy top''s wind, the lower one less still',     &
                      ratio(2) < 1.0_wp .and. ratio(1) < ratio(2), ratio(1))
      !--- The wind meets the wood as it meets the leaves: leafless crowns of the same plant area.
      call flow_geom(cfg, N, HEIGHT, 0.0_wp * LAI, LAI, 0.0_wp, cfg%soil_rough, geom, ratio_leafless)
      geom%opencan_frac = 0.0_wp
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

   !--- 6. The open-canopy blend of the ground conductance (eq. (7)).
   subroutine test_open_canopy()
      type(aero_params_t) :: cfg
      type(aero_env_t)    :: env
      type(aero_args_t)   :: geom
      type(aero_out_t)    :: out
      integer(ik), parameter :: N = 2_ik, NW = 11_ik
      real(wp), parameter :: HEIGHT(N) = [8.0_wp, 18.0_wp], LAI(N) = [1.5_wp, 2.0_wp]
      real(wp), parameter :: TL(N) = [299.0_wp, 300.0_wp], TW(N) = [298.5_wp, 299.0_wp]
      real(wp), parameter :: LW(N) = [0.04_wp, 0.04_wp], BD(N) = [0.02_wp, 0.02_wp]
      real(wp) :: gg(NW), r_edmore, r_clm, nu, ratio(N), none(1)
      integer(ik) :: k
      call flow_geom(cfg, N, HEIGHT, LAI, 0.0_wp * LAI, 0.0_wp, cfg%soil_rough, geom, ratio)
      env%t_ground = env%can_temp + 2.0_wp           ! a warm ground: the dense term's stability is 0
      call ensure_aero_out_capacity(out, N)

      !--- The open fraction: 1 on bare ground, exp(-PAI) under plants.
      call check('a patch with no leaf or wood area is fully open', open_canopy_fraction(0.0_wp, 0.0_wp), &
                 1.0_wp, 0.0_wp)
      call check('W = exp(-(LAI + WAI))', open_canopy_fraction(5.0_wp, 1.0_wp), exp(-6.0_wp), 1.0e-15_wp)

      !--- The two limits, exactly, and a monotone rise between them.
      do k = 1_ik, NW
         geom%opencan_frac = real(k - 1_ik, wp) / real(NW - 1_ik, wp)
         call canopy_aerodynamics(cfg, env, geom, N, ratio, TL, TW, LW, BD, out)
         gg(k) = out%ggnet
         if (k == 1_ik) call check('W = 0: the dense-canopy conductance', out%ggnet, out%ggveg, 0.0_wp)
         if (k == NW)   call check('W = 1: the bare-ground conductance', out%ggnet, out%ggbare, 0.0_wp)
      end do
      call check_true('the bare-ground conductance exceeds the dense one', out%ggbare > out%ggveg,  &
                      out%ggbare - out%ggveg)
      call check_true('the ground conductance rises monotonically with W', all(gg(2:) > gg(:NW - 1)), &
                      minval(gg(2:) - gg(:NW - 1)))
      !---~---
      !   At LAI 6 (W = 0.0025) the blend is the linear weighting of the two terms, and the
      ! ground stays far closer to the dense value than to the bare one.
      !---~---
      geom%opencan_frac = open_canopy_fraction(6.0_wp, 0.0_wp)
      call canopy_aerodynamics(cfg, env, geom, N, ratio, TL, TW, LW, BD, out)
      call check('LAI 6: W ggbare + (1 - W) ggveg', out%ggnet,                                       &
                 geom%opencan_frac * out%ggbare + (1.0_wp - geom%opencan_frac) * out%ggveg, 1.0e-15_wp)
      call check_true('LAI 6: the ground couples nearly as under the dense form alone',                &
                      out%ggnet - out%ggveg < 0.01_wp * (out%ggbare - out%ggveg), out%ggnet / out%ggveg)
      !---~---
      !   A bare patch at 1.21 of the soil's roughness, neutral: 1/(u* temp1) + 1/ggbare is CLM5's
      ! (ln(zldis/z0m) + 0.13 (z0g u*/nu)^0.45) / (kappa u*), the resistance from the soil to zref.
      !---~---
      call flow_geom(cfg, 0_ik, none(1:0), none(1:0), none(1:0), 0.0_wp, cfg%soil_rough, geom, none(1:0))
      geom%opencan_frac = 1.0_wp
      env%can_temp  = 298.15_wp
      env%theta_atm = 298.15_wp
      env%t_ground  = 298.15_wp
      env%can_shv   = env%shv_atm
      call canopy_aerodynamics(cfg, env, geom, 0_ik, none(1:0), TL, TW, LW, BD, out)
      r_edmore = 1.0_wp / (out%ustar * out%heat_transfer_factor) + 1.0_wp / out%ggnet
      nu     = cfg%kin_visc0 * (1.0_wp + cfg%dkin_visc * (298.15_wp - cfg%t_ref_air))
      r_clm  = (log((env%zref_wind - out%displace) / out%rough)                                        &
                + 0.13_wp * (cfg%soil_rough * out%ustar / nu) ** 0.45_wp) / (von_karman * out%ustar)
      call check('a bare patch is coupled as CLM5 couples bare soil, over its roughness 1.21 z0g', r_edmore, r_clm,    &
                 1.0e-10_wp * r_clm)
   end subroutine test_open_canopy

   !---~---
   !   6b. A ground colder than the canopy air (eq. (7)): the stability of the air between the
   ! ground and the canopy top lowers the whole leg, the ground the wood leaves open as well as
   ! the ground under the leaves; a pack that buries most of the canopy leaves a thinner layer.
   !---~---
   subroutine test_stable_ground()
      type(aero_params_t) :: cfg
      type(aero_env_t)    :: env
      type(aero_args_t)   :: geom, geom_buried
      type(aero_out_t)    :: warm, cold, buried
      integer(ik), parameter :: N = 2_ik
      real(wp), parameter :: HEIGHT(N) = [8.0_wp, 18.0_wp], WAI(N) = [0.3_wp, 0.6_wp]   ! a leafless stand's wood
      real(wp), parameter :: TL(N) = [270.0_wp, 270.0_wp], TW(N) = [270.0_wp, 270.0_wp]
      real(wp), parameter :: LW(N) = [0.04_wp, 0.04_wp], BD(N) = [0.02_wp, 0.02_wp]
      real(wp), parameter :: BED = 16.2_wp   ! [m] a pack that buries 0.9 of the 18 m canopy
      real(wp) :: stab, blend, ratio(N), ratio_buried(N)
      call flow_geom(cfg, N, HEIGHT, 0.0_wp * WAI, WAI, 0.0_wp, cfg%soil_rough, geom, ratio)
      geom%opencan_frac = 0.5_wp        ! a leafless stand: its wood leaves half the ground open
      call flow_geom(cfg, N, HEIGHT, 0.0_wp * WAI, WAI, BED, cfg%soil_rough, geom_buried, ratio_buried)
      geom_buried%opencan_frac = 0.5_wp
      call ensure_aero_out_capacity(warm, N)
      call ensure_aero_out_capacity(cold, N)
      call ensure_aero_out_capacity(buried, N)

      env%t_ground = env%can_temp + 2.0_wp
      call canopy_aerodynamics(cfg, env, geom, N, ratio, TL, TW, LW, BD, warm)
      call check('a warm ground: the blend itself', warm%ggnet,                                    &
                 0.5_wp * warm%ggbare + 0.5_wp * warm%ggveg, 1.0e-15_wp)

      env%t_ground = env%can_temp - 0.2_wp
      call canopy_aerodynamics(cfg, env, geom, N, ratio, TL, TW, LW, BD, cold)
      stab  = 2.0_wp * grav * geom%veg_height * (env%can_temp - env%t_ground)                      &
              / ((env%can_temp + env%t_ground) * cold%ustar ** 2)
      blend = 0.5_wp * cold%ggbare + 0.5_wp * cold%ggveg
      call check_true('the stability is below its cap here', stab < 10.0_wp, stab)
      call check('a cold ground: the blend over 1 + gamma_g stab', cold%ggnet,                     &
                 blend / (1.0_wp + cfg%gamma_g * stab), 1.0e-14_wp * blend)
      call check_true('the open ground is damped too', cold%ggnet < 0.5_wp * cold%ggbare, cold%ggnet)

      call canopy_aerodynamics(cfg, env, geom_buried, N, ratio_buried, TL, TW, LW, BD, buried)
      stab  = 2.0_wp * grav * (geom_buried%veg_height - BED) * (env%can_temp - env%t_ground)       &
              / ((env%can_temp + env%t_ground) * buried%ustar ** 2)
      blend = 0.5_wp * buried%ggbare + 0.5_wp * buried%ggveg
      call check('a buried canopy: the layer above the pack, the canopy''s top less the pack''s', buried%ggnet,  &
                 blend / (1.0_wp + cfg%gamma_g * stab), 1.0e-14_wp * blend)
      call check_true('a buried canopy damps less than a standing one', buried%ggnet / blend        &
                      > cold%ggnet / (0.5_wp * cold%ggbare + 0.5_wp * cold%ggveg), buried%ggnet / blend)
   end subroutine test_stable_ground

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
      geom%opencan_frac = 0.0_wp
      geom_split%opencan_frac = 0.0_wp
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
      geom%opencan_frac = 0.0_wp
      call ensure_aero_out_capacity(out, N)
      call canopy_aerodynamics(cfg, env, geom, N, ratio, [300.0_wp, 300.0_wp], [300.0_wp, 300.0_wp], LW, BD, out)
      call check_true('caller order: the tall cohort (index 1) meets more wind', out%wind(1) > out%wind(2),        &
                      out%wind(1) - out%wind(2))
      call check_true('caller order: the tall cohort has the larger leaf boundary layer',                          &
                      out%leaf_gbw(1) > out%leaf_gbw(2), out%leaf_gbw(1) - out%leaf_gbw(2))
      !--- The same stand shortest first.
      call flow_geom(cfg, N, HEIGHT(N:1:-1), LAI(N:1:-1), 0.0_wp * LAI, 0.0_wp, cfg%soil_rough, geom_up, ratio_up)
      geom_up%opencan_frac = 0.0_wp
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
      geom%opencan_frac = 0.0_wp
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
   ! profile factor is kappa / ln, ln = ln((zref - d)/z0), so g = rho kappa^2 u / ln^2; vapour
   ! takes the heat factor (z0q = z0h) and CO2 counts the dry air's moles, rho (1 - q) / M_dry.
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
      call canopy_air_conductances(cfg, env, geom, RHO, env%theta_atm, env%shv_atm, gh, gv, gc)
      ln    = log((ZREF - geom%displace) / geom%rough)
      g_log = RHO * von_karman ** 2 * U / ln ** 2
      call check('neutral: g = rho kappa^2 u / ln^2((zref - d)/z0)', gh, g_log, 1.0e-12_wp * g_log)
      call check('vapour takes the enthalpy''s conductance (z0q = z0h)', gv, gh, 0.0_wp)
      call check('CO2: the same exchange counted in the dry air''s moles, (1 - q)/M_dry per kg', gc,           &
                 gh * (1.0_wp - env%shv_atm) / mmdry, 1.0e-12_wp * gc)
      !--- More wind conducts more: neutral, in proportion to it.
      do k = 1_ik, 4_ik
         env = neutral_env(U * 2.0_wp ** (k - 1_ik))
         call canopy_air_conductances(cfg, env, geom, RHO, env%theta_atm, env%shv_atm, g(k), gv, gc)
      end do
      call check_true('a stronger wind conducts more', all(g(2:) > g(:3)), minval(g(2:) - g(:3)))
      call check('neutral, the conductance is linear in the wind', g(4), 8.0_wp * g(1), 1.0e-12_wp * g(4))
      !--- A rougher canopy (taller, under the same zref) conducts more.
      env = neutral_env(U)
      do k = 1_ik, 4_ik
         call flow_geom(cfg, 1_ik, [2.5_wp * 2.0_wp ** (k - 1_ik)], [PAI], [0.0_wp], 0.0_wp, cfg%soil_rough, geom, ratio)
         call canopy_air_conductances(cfg, env, geom, RHO, env%theta_atm, env%shv_atm, g(k), gv, gc)
      end do
      call check_true('a rougher canopy conducts more (h 2.5, 5, 10, 20 m)', all(g(2:) > g(:3)),               &
                      minval(g(2:) - g(:3)))
      !--- A 2 m shrub under a deepening pack (0, 0.5, 1, 2 m) conducts less.
      do k = 1_ik, 4_ik
         exposed = crown_exposed_fraction(2.0_wp, PACK_DEPTH(k), 0.5_wp, 0.0_wp)
         call flow_geom(cfg, 1_ik, [2.0_wp], [1.5_wp * exposed], [0.0_wp], PACK_DEPTH(k), cfg%soil_rough, geom, ratio)
         call canopy_air_conductances(cfg, env, geom, RHO, env%theta_atm, env%shv_atm, g(k), gv, gc)
      end do
      call check_true('a canopy on a deepening pack conducts less', all(g(2:) < g(:3)), maxval(g(2:) - g(:3)))
      !---~---
      !   Canopy air 3 K colder than the air above (stable) conducts less than neutral, 3 K warmer
      ! (unstable) more.
      !---~---
      call flow_geom(cfg, 1_ik, [H], [PAI], [0.0_wp], 0.0_wp, cfg%soil_rough, geom, ratio)
      call canopy_air_conductances(cfg, env, geom, RHO, env%theta_atm - 3.0_wp, env%shv_atm, g(1), gv, gc)
      call canopy_air_conductances(cfg, env, geom, RHO, env%theta_atm + 3.0_wp, env%shv_atm, g(2), gv, gc)
      call check_true('stable canopy air conducts less than neutral', g(1) < gh, gh - g(1))
      call check_true('unstable canopy air conducts more than neutral', g(2) > gh, g(2) - gh)
      !---~---
      !   The patch kernel's u* and profile factors at its own, unstable canopy air give, through
      ! cas_atm_conductances, the conductances the re-solve finds at that state: the frozen
      ! record's and the march's are one exchange.
      !---~---
      env%can_temp = env%theta_atm + 3.0_wp
      env%can_shv  = 0.012_wp
      geom%opencan_frac = 0.0_wp
      call ensure_aero_out_capacity(out, 1_ik)
      call canopy_aerodynamics(cfg, env, geom, 1_ik, ratio, [env%can_temp], [env%can_temp], [0.05_wp], [0.02_wp], out)
      call cas_atm_conductances(RHO, cas_molar_density(RHO, env%can_shv), out%ustar, out%heat_transfer_factor,  &
                                out%vapour_transfer_factor, gk_h, gk_v, gk_c)
      call canopy_air_conductances(cfg, env, geom, RHO, env%can_temp, env%can_shv, gh, gv, gc)
      call check('the kernel''s u* through cas_atm_conductances: the re-solved enthalpy conductance', gk_h, gh,   &
                 1.0e-12_wp * gh)
      call check('... and the re-solved vapour and CO2 conductances', abs(gk_v - gv) / gv + abs(gk_c - gc) / gc,  &
                 0.0_wp, 1.0e-12_wp)
   end subroutine test_cas_conductances

end program test_canopy_aerodynamics
