! SPDX-License-Identifier: Apache-2.0
!---~---
!   test_plant_energy -- a tissue's energy balance (ed_plant_energy: tissue_energy_balance;
! docs/science/vegetation_energy_dynamics.md eqs. (1)-(8)).
!   1. EXACT RELAXATION (eqs. (3)-(7)): the closed-form tissue step, its diagnostic and
!      frozen limits, its energy identity and small-x branch, marched exactly against the
!      analytic relaxation; a store with no coupling warms by its forcing.
!   1b. THE PLATEAU ("Surface water of either phase"): a tissue with surface ice warming
!      across t_3ple stops there while the heat at t_3ple melts the ice, and with liquid
!      cooling across it stops while that freezes; it ends on the plateau exactly, or
!      beyond it once the room is spent; energy closes with the latent heat; splitting the
!      step in two gives the same end and the same melt; a tissue without surface water
!      crosses t_3ple as a line.
!   2. LATENT PATHWAYS: the stomata's and the wetted surface's; f_wet = 0 leaves no trace of
!      the surface water, f_wet = 1 is the surface water alone, and partial wetting closes the
!      balance.
!   3. THIN TISSUE (eqs. (1), (8)): energy closes at every area index, halving the area
!      halves every flux and keeps the temperature, and a tissue with no area takes the
!      temperature of what it grows from.
!   4. THE CANOPY'S SURFACE WATER (canopy_tissue_energy, eq. (2)): energy is conserved across
!      the canopy, its surface water capturing, passing between leaf and wood and evaporating,
!      with heat stores and the plant water's heat; rain captured at a tissue's own
!      temperature brings it no heat and warmer rain warms it; surface water passed from leaf
!      to wood charges the giver nothing and brings the receiver the giver's enthalpy;
!      evaporating surface water costs its tissue the vapour's enthalpy at the canopy air less
!      the energy it held at the tissue's start-of-step temperature and phase: the liquid's, or
!      the ice's as it sublimes.
!   5. THE TISSUE'S LONGWAVE (canopy_tissue_energy; "The longwave is held over the step"): the
!      tissue's net longwave is the two-stream's whatever its temperature does within the step,
!      so its net radiation is what the two-stream gave it and no emission slope damps it.
!   6. THE COMMIT (commit_tissue_energy; eqs. (9)-(10)): the energies gain exactly the
!      heat each tissue relaxed through and its water's enthalpy, the gained water arrives
!      at the tissue's start-of-step temperature, and the committed temperatures give back
!      the energies, so the next step starts where this one ended; surface water far heavier
!      than its tissue that evaporates within the step leaves the tissue at the step's
!      temperature, its heat capacity over the step being the tissue's own. The latent heat
!      the plateau took melts the surface ice it reads back with.
!   7. A LEAF'S HUMIDITY (canopy_tissue_energy, leaf_humidity): a leaf held at the canopy air's
!      temperature transpires rho g (h qsat - q_cas), saturation's at h = 1, none at the air's
!      humidity, and takes vapour up from air more humid than its sites, all of it where the
!      sites hold none.
!   8. DEW AND FROST on a dry leaf, the surface saturated over liquid water or over ice.
!   9. A DRY TISSUE'S STEP RESPONSE (set_tissue_lines; "A dry tissue's step response is a
!      line"): dry tissues transpiring the held rate give from their lines what their balance
!      gives, to round-off, over a range of canopy-air temperatures, with and without heat stores
!      and area, a leaf on either side of its dew edge; wetted tissue and tissue with surface ice
!      to melt are not on lines.
!---~---
program test_plant_energy
   use ed_test_assert,    only : check, check_true, test_report
   use ed_kinds,          only : wp, ik
   use ed_constants,      only : cp_air, cp_liq, cp_ice, pi, t_3ple, latent_heat_fusion
   use ed_therm_lib,      only : enthalpy_vapor, internal_energy_liquid, internal_energy_ice, latent_heat_vap,      &
                                 sat_specific_humidity, sat_specific_humidity_temp_deriv, tissue_temp_to_energy, &
                                 tissue_surface_energy
   use ed_canopy_water,   only : canopy_water_out_t, alloc_canopy_water_out
   use ed_numerics,       only : supply_limit
   use ed_plant_energy,   only : tissue_energy_balance, latent_pathway_t, plant_energy_env_t, canopy_tissue_energy,  &
                                 commit_tissue_energy, tissue_hcap_per_dt, set_tissue_lines
   implicit none

   !--- The canopy air the canopy tests run under.
   real(wp), parameter :: T_CAS = 298.0_wp, Q_CAS = 0.012_wp, P_AIR = 101325.0_wp, RHO_AIR = 1.2_wp
   !--- The longwave test's leaf: its shortwave, the net longwave the two-stream gave it, and its sensible coupling.
   real(wp), parameter :: LEAF_SW = 300.0_wp, LEAF_LW = -60.0_wp, LEAF_H = 40.0_wp

   call test_veg_exponential()
   call test_plateau()
   call test_veg_energy_diagnostic_wetted()
   call test_veg_energy_thin_tissue()
   call test_canopy_energy_closes()
   call test_surface_water_capture()
   call test_surface_water_transfer()
   call test_surface_water_evaporation()
   call test_held_evaporation()
   call test_tissue_longwave()
   call test_commit()
   call test_commit_buried()
   call test_leaf_humidity()
   call test_leaf_dew()
   call test_leaf_frost()
   call test_commit_heavy_surface_water()
   call test_commit_melt()
   call test_tissue_lines()

   call test_report('test_plant_energy')

contains

   !---~---
   !   EXACT EXPONENTIAL RELAXATION in tissue_energy_balance.
   !
   !   Under the Category-0 freeze the tissue equation is linear with tau = cap/denom, so the
   ! step has a closed form and the kernel uses it: endpoint weight exp(-x), flux weight
   ! (1-exp(-x))/x, x = denom/store_hcap_per_dt (docs/science/vegetation_energy_dynamics.md
   ! eqs. (3)-(7)). These checks pin the properties that make it usable -- the two limits, the
   ! conservation identity, the small-x branch, and (the one that matters) that marching it is
   ! EXACT, not merely convergent.
   !---~---
   subroutine test_veg_exponential()
      real(wp) :: dtt, ts, tr, dh, dt_diag_ref, ts_ref
      real(wp) :: t_cas, t0, sw, lw, h, les, ler, cap, dt, denom, tau, a_st
      real(wp) :: t_exact, t_march, worst, fe, lat
      type(latent_pathway_t) :: dry, none   ! the stomata's pathway; none: no surface water
      integer(ik) :: k, nstep
      print '(a)', 'test_veg_exponential:'
      t_cas = 295.0_wp
      sw = 300.0_wp
      lw = -40.0_wp
      h = 120.0_wp
      les = 30.0_wp
      ler = 25.0_wp
      dry = latent_pathway_t(slope=les, ref=ler)
      denom = h + les
      dt    = 1800.0_wp

      !---~---
      !   (a) store_hcap_per_dt -> 0 is the DIAGNOSTIC limit, exactly. This is why there is no
      ! diagnostic/prognostic selector: diagnostic is a limit of one formula, not a second
      ! branch.
      !---~---
      call tissue_energy_balance(sw, lw, 0.0_wp, h, dry, none, 0.0_wp, t_cas, t_cas, 0.0_wp, t_cas, 0.0_wp, &
                                 0.0_wp, dtt, ts, tr, fe, dh, lat)
      dt_diag_ref = (sw + lw - ler) / denom
      call check('store_hcap_per_dt = 0 gives the exact diagnostic offset', dtt, dt_diag_ref, 1.0e-12_wp)
      ts_ref = t_cas + dt_diag_ref

      !--- (b) store_hcap_per_dt -> huge FREEZES the store at its entry temperature.
      t0 = 288.0_wp
      call tissue_energy_balance(sw, lw, 0.0_wp, h, dry, none, 0.0_wp, t_cas, t_cas, 1.0e12_wp, t0, 0.0_wp, &
                                 0.0_wp, dtt, ts, tr, fe, dh, lat)
      call check('store_hcap_per_dt -> infinity holds the store at t_store0', ts, t0, 1.0e-6_wp)

      !---~---
      !   (c) THE CONSERVATION IDENTITY. The endpoint and step-average weights are different
      ! numbers, and pairing them correctly is exactly what makes the balance close:
      !   store_hcap_per_dt*(dt_end - dt_prev) + denom*dt_avg == numer.
      ! dt_avg is not returned, so recover it from dh = h*dt_avg.
      !---~---
      cap  = 4.0e4_wp                       ! a big cohort: tau = cap/denom is order dt
      a_st = cap / dt
      tau  = cap / denom
      call tissue_energy_balance(sw, lw, 0.0_wp, h, dry, none, 0.0_wp, t_cas, t_cas, a_st, t0, 0.0_wp, 0.0_wp, &
                                 dtt, ts, tr, fe, dh, lat)
      call check('energy balance closes with the endpoint/average pair',                            &
           a_st*(dtt - (t0 - t_cas)) + denom*(dh/h), sw + lw - ler, 1.0e-9_wp)

      !---~---
      !   (d) THE POINT: marching the kernel reproduces the analytic relaxation EXACTLY, not
      ! approximately. A backward-Euler storage term would drift here; this does not.
      ! T(t) = T_eq + (T0 - T_eq)*exp(-t/tau).
      !---~---
      nstep = 20_ik
      t_march = t0
      worst = 0.0_wp
      do k = 1_ik, nstep
         call tissue_energy_balance(sw, lw, 0.0_wp, h, dry, none, 0.0_wp, t_cas, t_cas, a_st, t_march, 0.0_wp, &
                                    0.0_wp, dtt, ts, tr, fe, dh, lat)
         t_march = ts
         t_exact = ts_ref + (t0 - ts_ref) * exp(-real(k, wp) * dt / tau)
         worst   = max(worst, abs(t_march - t_exact))
      end do
      call check_true('marching 20 steps is EXACT against the analytic relaxation', worst < 1.0e-10_wp, worst)

      !---~---
      !   (e) The small-x series branch (a very large capacity) must not lose precision where
      ! 1 - exp(-x) would cancel. tau = 1e6 s against dt = 1800 s puts x ~ 2.7e-4.
      !---~---
      a_st = 1.0e6_wp * denom / dt
      call tissue_energy_balance(sw, lw, 0.0_wp, h, dry, none, 0.0_wp, t_cas, t_cas, a_st, t0, 0.0_wp, 0.0_wp, &
                                 dtt, ts, tr, fe, dh, lat)
      call check('large-capacity limit stays accurate (series branch)',                             &
           a_st*(dtt - (t0 - t_cas)) + denom*(dh/h), sw + lw - ler, 1.0e-6_wp)

      !---~---
      !   (f) A store with NO coupling (x = 0) warms by its forcing over the step, numer*dt/cap,
      ! and passes nothing on: the relaxation needs no division by the coupling.
      !---~---
      a_st = cap / dt
      call tissue_energy_balance(sw, lw, 0.0_wp, 0.0_wp, latent_pathway_t(ref=ler), none, 0.0_wp, t_cas,         &
                                 t_cas, a_st, t0, 0.0_wp, 0.0_wp, dtt, ts, tr, fe, dh, lat)
      call check('no coupling: the store warms by numer*dt/cap', ts, t0 + (sw + lw - ler) / a_st, 1.0e-12_wp)
      call check_true('no coupling: no sensible heat leaves', dh == 0.0_wp, dh)
   end subroutine test_veg_exponential

   !---~---
   !   1b. THE PLATEAU. A tissue of 1e4 J/m2/K under 274 K canopy air, forced (100 W/m2 of
   ! shortwave, -20 of longwave, coupling 25 W/m2/K) towards 277.2 K from 270 K, its surface water
   ! ice; then one cooling from 276 K under 271 K air with no shortwave, its surface water
   ! liquid. A room of 1e9 J/m2 outlasts the step, one of 2.5e4 J/m2 does not.
   !---~---
   subroutine test_plateau()
      real(wp), parameter :: DT = 900.0_wp, CAP = 1.0e4_wp, H = 25.0_wp
      real(wp), parameter :: BIG = 1.0e9_wp, SMALL = 2.5e4_wp
      real(wp) :: a_st, dtt, ts, tr, fe, dh, lat, numer, worst, ts2, lat2, ts_line, t_mid
      type(latent_pathway_t) :: none
      integer(ik) :: k
      print '(a)', 'test_plateau:'
      a_st  = CAP / DT
      numer = 100.0_wp - 20.0_wp
      worst = 0.0_wp
      !--- Warming, ice: a big room holds it at t_3ple to the step's end.
      call warm(274.0_wp, 270.0_wp, a_st, BIG / DT, dtt, ts, dh, lat)
      call check('warming ice: the tissue ends on the plateau, at t_3ple exactly', ts, t_3ple, 0.0_wp)
      call check_true('warming ice: the heat at t_3ple melts it', lat > 0.0_wp, lat)
      worst = max(worst, abs(a_st * (ts - 270.0_wp) + lat + dh - numer) / numer)
      !--- A small room: the ice is gone within the step, and the tissue goes on warming.
      call warm(274.0_wp, 270.0_wp, a_st, SMALL / DT, dtt, ts, dh, lat)
      call check('warming ice: a room spent within the step melts all of it', lat * DT, SMALL, 1.0e-9_wp * SMALL)
      call check_true('warming ice: and the tissue goes on above t_3ple', ts > t_3ple, ts - t_3ple)
      worst = max(worst, abs(a_st * (ts - 270.0_wp) + lat + dh - numer) / numer)
      !--- Without surface water it crosses t_3ple as a line.
      call warm(274.0_wp, 270.0_wp, a_st, 0.0_wp, dtt, ts_line, dh, lat)
      call check('no surface water: no latent heat', lat, 0.0_wp, 0.0_wp)
      call check_true('no surface water: the tissue crosses t_3ple unhindered, ahead of the melting one',          &
                      ts_line > ts, ts_line - ts)
      !--- Cooling, liquid: the plateau freezes it.
      call tissue_energy_balance(0.0_wp, -60.0_wp, 0.0_wp, H, latent_pathway_t(), none, 0.0_wp, 271.0_wp,         &
                                 271.0_wp, a_st, 276.0_wp, 0.0_wp, BIG / DT, dtt, ts, tr, fe, dh, lat)
      call check('cooling liquid: the tissue ends on the plateau, at t_3ple exactly', ts, t_3ple, 0.0_wp)
      call check_true('cooling liquid: the heat it loses there freezes it', lat < 0.0_wp, lat)
      worst = max(worst, abs(a_st * (ts - 276.0_wp) + lat + dh + 60.0_wp) / 60.0_wp)
      call check_true('energy closes with the latent heat (four cases)', worst < 1.0e-12_wp, worst)
      !---~---
      !   Exact, not convergent: two half steps, the second's room what the first left, end where
      ! one whole step does, with the same melt. Both rooms: the one outlasting the step, and the
      ! one spent within it.
      !---~---
      worst = 0.0_wp
      do k = 1_ik, 2_ik
         associate (room => merge(BIG, SMALL, k == 1_ik))
            call warm(274.0_wp, 270.0_wp, a_st, room / DT, dtt, ts, dh, lat)
            call warm(274.0_wp, 270.0_wp, 2.0_wp * a_st, 2.0_wp * room / DT, dtt, t_mid, dh, lat2)
            call warm(274.0_wp, t_mid, 2.0_wp * a_st, 2.0_wp * (room - 0.5_wp * DT * lat2) / DT, dtt, ts2, dh, fe)
            worst = max(worst, abs(ts2 - ts), abs(0.5_wp * (lat2 + fe) - lat) / lat)
         end associate
      end do
      call check_true('two half steps end where one whole step does, with the same melt', worst < 1.0e-10_wp, worst)
   end subroutine test_plateau

   !---~---
   !   test_plateau's warming tissue from t0 under t_cas, at heat capacity rate a and melt room rate
   ! r: 100 W/m2 of shortwave, -20 of longwave and a sensible coupling of 25 W/m2/K.
   !---~---
   subroutine warm(t_cas, t0, a, r, dtt, ts, dh, lat)
      real(wp), intent(in)  :: t_cas, t0, a, r
      real(wp), intent(out) :: dtt, ts, dh, lat
      real(wp) :: tr, fe
      type(latent_pathway_t) :: none
      call tissue_energy_balance(100.0_wp, -20.0_wp, 0.0_wp, 25.0_wp, latent_pathway_t(), none, 0.0_wp,             &
                                 t_cas, t_cas, a, t0, r, 0.0_wp, dtt, ts, tr, fe, dh, lat)
   end subroutine warm

   subroutine test_veg_energy_diagnostic_wetted()
      !---~---
      !   Direct unit test of tissue_energy_balance's two latent pathways (the column tests exercise
      ! them only through the full integration). f_wet splits the latent flux into a (1-f_wet)
      ! DRY (stomatal) share and an f_wet WET (boundary-layer, surface water) share; DRY and WET carry two
      ! DIFFERENT conductances, so the three properties below are non-trivial (a bug that swapped
      ! or mixed them would still "look" plausible).
      !---~---
      real(wp) :: dt_temp, t_store, transp, dh, surface_evap
      real(wp) :: dt_temp2, t_store2, transp2, dh2, surface_evap2, lat
      real(wp), parameter :: ABS_SW = 400.0_wp, ABS_LW = -50.0_wp, H_COEFF = 12.0_wp
      real(wp), parameter :: T_CAS = 298.0_wp, T_PARENT = 298.0_wp
      type(latent_pathway_t) :: DRY, WET, none
      real(wp) :: h_vap
      print '(a)', 'test_veg_energy_diagnostic_wetted:'
      !--- Both pathways evaporate liquid at the canopy air's temperature.
      h_vap = latent_heat_vap(T_CAS, 1.0_wp)
      DRY   = latent_pathway_t(slope=8.0_wp,  ref=15.0_wp, h_vap=h_vap)   ! stomatal
      WET   = latent_pathway_t(slope=20.0_wp, ref=40.0_wp, h_vap=h_vap)   ! surface water

      !---~---
      !   1. f_wet = 0 leaves no trace of the surface water's pathway: the same result, bit for
      ! bit, as no surface-water pathway at all.
      !---~---
      call tissue_energy_balance(ABS_SW, ABS_LW, 0.0_wp, H_COEFF, DRY, none, 0.0_wp, T_CAS, T_PARENT, &
                                 0.0_wp, T_CAS, 0.0_wp, 0.0_wp, dt_temp, t_store, transp, surface_evap, dh, lat)
      call tissue_energy_balance(ABS_SW, ABS_LW, 0.0_wp, H_COEFF, DRY, WET, 0.0_wp, T_CAS, T_PARENT, &
                                 0.0_wp, T_CAS, 0.0_wp, 0.0_wp, dt_temp2, t_store2, transp2, surface_evap2, dh2, &
                                 lat)
      call check('f_wet=0 == no surface-water pathway (dt_temp)', dt_temp2, dt_temp, 1.0e-14_wp)
      call check('f_wet=0 == no surface-water pathway (transp)',  transp2,  transp,  1.0e-14_wp)
      call check_true('f_wet=0 -> surface_evap = 0 exactly', surface_evap2 == 0.0_wp, surface_evap2)

      !---~---
      !   2. FULLY WET (f_wet=1): the dry (stomatal) pathway must vanish -- a fully wet tissue
      ! transpires ~0 and evaporates its whole latent capacity through the wet pathway instead.
      ! SWAP-EQUIVALENCE: this must be algebraically IDENTICAL to calling the kernel with the
      ! surface water's pathway as the DRY one and no surface water -- not just approximately
      ! equal (both reduce to the same 2-unknown linear solve).
      !---~---
      call tissue_energy_balance(ABS_SW, ABS_LW, 0.0_wp, H_COEFF, DRY, WET, 1.0_wp, T_CAS, T_PARENT, &
                                 0.0_wp, T_CAS, 0.0_wp, 0.0_wp, dt_temp, t_store, transp, surface_evap, dh, lat)
      call tissue_energy_balance(ABS_SW, ABS_LW, 0.0_wp, H_COEFF, WET, none, 0.0_wp, T_CAS, T_PARENT, &
                                 0.0_wp, T_CAS, 0.0_wp, 0.0_wp, dt_temp2, t_store2, transp2, surface_evap2, dh2, &
                                 lat)
      call check_true('f_wet=1: dry pathway (transp) vanishes', abs(transp) < 1.0e-14_wp, transp)
      call check('f_wet=1: surface_evap == swap-equivalent transp', surface_evap, transp2, 1.0e-12_wp)
      call check('f_wet=1: dt_temp == swap-equivalent dt_temp',  dt_temp,   dt_temp2, 1.0e-12_wp)

      !---~---
      !   3. PARTIAL wetting (f_wet=0.4): the energy balance must still close -- the net radiation
      ! (shortwave and net longwave) splits EXACTLY into sensible + BOTH latent pathways, each at the
      ! pathway's h_vap (here latent_heat_vap at the canopy-air temperature) -- the identity the surface path relies
      ! on to make the CAS's temperature-dependent vapour-enthalpy credit balance against a store's
      ! liquid-enthalpy debit (for transpiration the leaf pays the full vapour enthalpy itself; the
      ! surface-water accounting does the same for surface_evap).
      !---~---
      call tissue_energy_balance(ABS_SW, ABS_LW, 0.0_wp, H_COEFF, DRY, WET, 0.4_wp, T_CAS, T_PARENT, &
                                 0.0_wp, T_CAS, 0.0_wp, 0.0_wp, dt_temp, t_store, transp, surface_evap, dh, lat)
      call check('partial f_wet: energy balance closes (net radiation = dh + latent)', ABS_SW + ABS_LW, &
                 dh + (transp + surface_evap) * h_vap, 1.0e-9_wp)
      call check_true('partial f_wet: surface_evap > 0 (wet pathway active)', surface_evap > 0.0_wp, surface_evap)
      call check_true('partial f_wet: transp > 0 (dry pathway still active)', transp > 0.0_wp, transp)
   end subroutine test_veg_energy_diagnostic_wetted


   subroutine test_veg_energy_thin_tissue()
      !---~---
      !   Every term of a tissue's balance -- absorbed radiation, the sapflow's enthalpy, the
      ! conductances -- and its heat capacity scale with the tissue's own area
      ! (docs/science/vegetation_energy_dynamics.md eqs. (1), (8)), so a thin tissue is simply a
      ! small one. Three properties, swept over an area index from 1e-6 to 10 for leaf and wood,
      ! with and without a heat store:
      !
      !   * CONSERVATION: within the step everything that enters leaves or is stored,
      !       abs_sw + abs_lw + q_extra == dh + Lv*(transp + surface_evap) + store_hcap_per_dt*(t_store - t0),
      !     to round-off. surface_derivs relies on it: the whole-column ledger books coh_rnet on
      !     the input side and coh_h/coh_qw as they reach the CAS, and nothing re-checks the
      !     tissue in between.
      !   * SPLIT INVARIANCE: halving the area (one cohort of two at half density) keeps the
      !     temperature and halves every flux. A floor in ground units on the coupling or the
      !     capacity breaks this for a thin tissue, pulling it toward the canopy air.
      !   * NO AREA: a tissue with no coupling and no heat capacity takes the temperature of what
      !     it grows from (t_parent) and carries no flux.
      !---~---
      real(wp) :: dt_temp, t_store, transp, dh, surface_evap
      real(wp) :: dt_h, t_h, transp_h, dh_h, surface_evap_h
      real(wp) :: ai, ast, resid, worst, worst_split, h_vap
      integer(ik) :: ia, il, is
      real(wp), parameter :: T_CAS = 298.0_wp, T0 = T_CAS - 0.5_wp, T_PARENT = 301.0_wp
      real(wp), parameter :: CAP_PER_AREA = 1500.0_wp   ! [J/m2 tissue/K] a leaf's dry tissue and water
      real(wp), parameter :: THIN_RNET = 400.0_wp - 50.0_wp   ! [W/m2 tissue] thin_tissue's shortwave and net longwave
      logical :: is_leaf
      print '(a)', 'test_veg_energy_thin_tissue:'
      h_vap = latent_heat_vap(T_CAS, 1.0_wp)   ! liquid at the canopy air's temperature
      worst = 0.0_wp
      worst_split = 0.0_wp
      do is = 0_ik, 1_ik
         do il = 1_ik, 2_ik
            is_leaf = (il == 1_ik)
            do ia = 1_ik, 15_ik
               ai = 1.0e-6_wp * (10.0_wp ** (0.5_wp * real(ia - 1_ik, wp)))
               ast = 0.0_wp
               if (is == 1_ik) ast = CAP_PER_AREA * ai / 900.0_wp
               call thin_tissue(ai, ast, is_leaf, dt_temp, t_store, transp, dh, surface_evap)
               resid = THIN_RNET*ai + 25.0_wp*ai - dh - h_vap*(transp + surface_evap) - ast * (t_store - T0)
               worst = max(worst, abs(resid) / (THIN_RNET*ai + 25.0_wp*ai))
               call thin_tissue(0.5_wp*ai, 0.5_wp*ast, is_leaf, dt_h, t_h, transp_h, dh_h, surface_evap_h)
               worst_split = max(worst_split, abs(t_h - t_store), abs(2.0_wp*dh_h - dh) / abs(dh),          &
                                 abs(2.0_wp*surface_evap_h - surface_evap) / abs(surface_evap))
            end do
         end do
      end do
      call check_true('a thin tissue conserves energy at every area index (60 cases)', worst < 1.0e-12_wp, worst)
      call check_true('half the area: the same temperature, half of every flux', worst_split < 1.0e-12_wp,       &
                      worst_split)
      !--- No area: no coupling and no heat capacity.
      call thin_tissue(0.0_wp, 0.0_wp, .true., dt_temp, t_store, transp, dh, surface_evap)
      call check('a tissue with no area takes the temperature of what it grows from', t_store, T_PARENT, 0.0_wp)
      call check_true('a tissue with no area carries no flux',                                                  &
                      dh == 0.0_wp .and. transp == 0.0_wp .and. surface_evap == 0.0_wp, dh)
   end subroutine test_veg_energy_thin_tissue

   !---~---
   !   One tissue of area index a at 298 K canopy air, starting 0.5 K below it, whose parent sits at
   ! 301 K: every coupling and forcing term proportional to a.
   !---~---
   subroutine thin_tissue(a, a_store, leaf, dtt, ts, tr, h_out, fe)
      real(wp), intent(in)  :: a, a_store
      logical,  intent(in)  :: leaf
      real(wp), intent(out) :: dtt, ts, tr, h_out, fe
      real(wp), parameter   :: GBH = 0.03_wp, RHO = 1.2_wp
      real(wp), parameter   :: T_CAS = 298.0_wp, T0 = T_CAS - 0.5_wp, T_PARENT = 301.0_wp
      real(wp) :: hc, les, ler, h_vap, lat
      hc  = merge(2.0_wp, pi, leaf) * a * GBH * RHO * cp_air
      les = merge( 8.0_wp * a, 0.0_wp, leaf)    ! stomatal (wood does not transpire)
      ler = merge(15.0_wp * a, 0.0_wp, leaf)
      h_vap = latent_heat_vap(T_CAS, 1.0_wp)   ! liquid at the canopy air's temperature
      call tissue_energy_balance(400.0_wp*a, -50.0_wp*a, 25.0_wp*a, hc,      &
                                 latent_pathway_t(slope=les, ref=ler, h_vap=h_vap), &
                                 latent_pathway_t(slope=20.0_wp*a, ref=40.0_wp*a, h_vap=h_vap), 0.4_wp, T_CAS, &
                                 T_PARENT, a_store, T0, 0.0_wp, 0.0_wp, dtt, ts, tr, fe, h_out, lat)
   end subroutine thin_tissue

   !---~---
   !   4. THE CANOPY'S SURFACE WATER (canopy_tissue_energy). Surface water is part of its
   ! tissue's energy, at the tissue's start-of-step liquid enthalpy u0 (as the commit values
   ! its change); its capture brings the rain's liquid enthalpy, its evaporation takes the
   ! vapour's at the canopy air's temperature, and water passed between a cohort's leaf and
   ! wood surface water leaves the giver at the giver's enthalpy. Then surface water, tissue
   ! and canopy air close with no slack (docs/science/vegetation_energy_dynamics.md eq. (2)).
   !---~---

   !---~---
   !   Two cohorts with everything on: radiation, sensible heat, heat stores, the plant water's
   ! heat, partly wet surfaces capturing rain and passing water leaf to wood in one cohort and
   ! wood to leaf in the other, transpiration held at the network's or free. What enters (the
   ! net radiation, the plant water's heat, the captured rain's liquid enthalpy) less what
   ! leaves into the canopy air (sensible heat, the vapour's enthalpy) is what the tissues
   ! store: their heat, cap*(T - T0), and their surface water's change at u0.
   !---~---
   subroutine test_canopy_energy_closes()
      type(plant_energy_env_t) :: env
      type(canopy_water_out_t) :: veg_surface
      real(wp) :: worst, resid, scale
      integer(ik) :: mode
      print '(a)', 'test_canopy_energy_closes:'
      worst = 0.0_wp
      do mode = 1_ik, 2_ik
         call canopy_inputs(2_ik, env, veg_surface)
         env%h_coeff_leaf  = [30.0_wp, 20.0_wp]
         env%g_transp_leaf = [0.006_wp, 0.004_wp]
         env%abs_sw        = [300.0_wp, 150.0_wp]
         env%abs_lw        = [-40.0_wp, -20.0_wp]
         env%h_coeff_w     = [8.0_wp, 5.0_wp]
         env%abs_sw_wood   = [20.0_wp, 10.0_wp]
         env%abs_lw_wood   = [-5.0_wp, -3.0_wp]
         env%leaf_hcap_per_dt = [5.0_wp, 3.0_wp]
         env%wood_hcap_per_dt = [60.0_wp, 40.0_wp]
         env%t_leaf0 = [301.0_wp, 299.0_wp]
         env%t_wood0 = [299.5_wp, 300.5_wp]
         env%qwflux_wl  = [2.0_wp, 1.0_wp]
         env%q_wood_net = [-1.5_wp, 0.5_wp]
         env%transp_held = mode == 1_ik
         env%transp_net  = [3.0e-5_wp, 1.5e-5_wp]
         veg_surface%f_wet_c     = [0.3_wp, 0.6_wp]
         veg_surface%g_surf_leaf = [0.02_wp, 0.01_wp]
         veg_surface%g_surf_wood    = [0.004_wp, 0.002_wp]
         veg_surface%capture_h      = internal_energy_liquid(293.0_wp)
         veg_surface%transfer_lw    = [5.0e-6_wp, -4.0e-6_wp]               ! leaf -> wood in one, wood -> leaf in the other
         veg_surface%capture_leaf   = [2.0e-5_wp, 1.0e-5_wp]
         veg_surface%capture_wood   = [1.0e-5_wp, 6.0e-6_wp]
         veg_surface%unload_leaf    = [3.0e-6_wp, 0.0_wp]                   ! the wind takes ice off one
         veg_surface%unload_wood    = [1.0e-6_wp, 0.0_wp]
         veg_surface%intercept_leaf = veg_surface%capture_leaf - veg_surface%unload_leaf - veg_surface%transfer_lw
         veg_surface%intercept_wood = veg_surface%capture_wood - veg_surface%unload_wood + veg_surface%transfer_lw
         call canopy_closure(env, veg_surface, resid, scale)
         worst = max(worst, abs(resid) / scale)
      end do
      call check_true('canopy_tissue_energy: energy is conserved across the canopy, its surface water included '// &
                      '(transpiration held and free)', worst < 1.0e-12_wp, worst)
   end subroutine test_canopy_energy_closes

   !--- The canopy's energy residual: what entered less what left less what was stored.
   subroutine canopy_closure(env, veg_surface, resid, scale)
      type(plant_energy_env_t), intent(in)  :: env
      type(canopy_water_out_t), intent(in)  :: veg_surface
      real(wp),                 intent(out) :: resid, scale
      real(wp) :: tl(size(env%abs_sw)), tw(size(env%abs_sw)), tr(size(env%abs_sw)), fl(size(env%abs_sw)), fw(size(env%abs_sw))
      real(wp) :: h, qw, transp, fe, rnet, u_l0(size(env%abs_sw)), u_w0(size(env%abs_sw)), gain, loss, stored
      call run_canopy(env, veg_surface, tl, tw, tr, fl, fw, h, qw, transp, fe, rnet)
      u_l0 = internal_energy_liquid(env%t_leaf0)
      u_w0 = internal_energy_liquid(env%t_wood0)
      gain   = rnet + sum(env%qwflux_wl + env%q_wood_net)                                                       &
               + sum((veg_surface%capture_leaf + veg_surface%capture_wood) * veg_surface%capture_h)               &
               - sum(veg_surface%unload_leaf * internal_energy_ice(env%t_leaf0)                                   &
                     + veg_surface%unload_wood * internal_energy_ice(env%t_wood0))
      loss   = h + qw
      stored = sum(env%leaf_hcap_per_dt * (tl - env%t_leaf0) + env%wood_hcap_per_dt * (tw - env%t_wood0))       &
               + sum((veg_surface%intercept_leaf - fl) * u_l0 + (veg_surface%intercept_wood - fw) * u_w0)
      resid = gain - loss - stored
      scale = abs(rnet) + sum(abs(env%qwflux_wl) + abs(env%q_wood_net)) + abs(h) + abs(qw)                       &
              + sum((abs(veg_surface%capture_leaf) + abs(veg_surface%capture_wood)) * veg_surface%capture_h)
   end subroutine canopy_closure

   !---~---
   !   Rain captured at a tissue's own temperature brings it no heat: capture on both tissues of a
   ! cohort at 300 K, the rain at 300 K, leaves both temperatures as they are with no capture,
   ! only the surface water growing; rain at 310 K warms both.
   !---~---
   subroutine test_surface_water_capture()
      type(plant_energy_env_t) :: env
      type(canopy_water_out_t) :: veg_surface
      real(wp) :: tl0(1), tw0(1), tl(1), tw(1), tr(1), fl(1), fw(1), h, qw, transp, fe, rnet
      print '(a)', 'test_surface_water_capture:'
      call one_wet_cohort(env, veg_surface, 300.0_wp, 300.0_wp)
      call run_canopy(env, veg_surface, tl0, tw0, tr, fl, fw, h, qw, transp, fe, rnet)
      veg_surface%intercept_leaf = 1.0e-5_wp
      veg_surface%intercept_wood = 1.0e-5_wp
      veg_surface%capture_leaf   = 1.0e-5_wp
      veg_surface%capture_wood   = 1.0e-5_wp
      veg_surface%capture_h      = internal_energy_liquid(300.0_wp)
      call run_canopy(env, veg_surface, tl, tw, tr, fl, fw, h, qw, transp, fe, rnet)
      call check('canopy_tissue_energy: rain captured at the tissues'' own temperature brings them no heat',       &
                 max(abs(tl(1) - tl0(1)), abs(tw(1) - tw0(1))), 0.0_wp, 1.0e-12_wp)
      veg_surface%capture_h = internal_energy_liquid(310.0_wp)
      call run_canopy(env, veg_surface, tl, tw, tr, fl, fw, h, qw, transp, fe, rnet)
      call check_true('canopy_tissue_energy: warmer rain warms the leaf and the wood that capture it',              &
                      tl(1) > tl0(1) .and. tw(1) > tw0(1), min(tl(1) - tl0(1), tw(1) - tw0(1)))
   end subroutine test_surface_water_capture

   !---~---
   !   Surface water passed from leaf to wood (no net capture) leaves the leaf at the leaf's enthalpy and
   ! reaches the wood at the leaf's: with leaf and wood at one temperature it moves neither, and
   ! from a warmer leaf it leaves the leaf as it was and warms the wood.
   !---~---
   subroutine test_surface_water_transfer()
      type(plant_energy_env_t) :: env
      type(canopy_water_out_t) :: veg_surface
      real(wp) :: tl0(1), tw0(1), tl(1), tw(1), tr(1), fl(1), fw(1), h, qw, transp, fe, rnet
      print '(a)', 'test_surface_water_transfer:'
      call one_wet_cohort(env, veg_surface, 300.0_wp, 300.0_wp)
      call run_canopy(env, veg_surface, tl0, tw0, tr, fl, fw, h, qw, transp, fe, rnet)
      call pass_leaf_to_wood(veg_surface, 5.0e-6_wp)
      call run_canopy(env, veg_surface, tl, tw, tr, fl, fw, h, qw, transp, fe, rnet)
      call check('canopy_tissue_energy: surface water passed between tissues at one temperature moves neither',           &
                 max(abs(tl(1) - tl0(1)), abs(tw(1) - tw0(1))), 0.0_wp, 1.0e-12_wp)
      call one_wet_cohort(env, veg_surface, 305.0_wp, 300.0_wp)
      call run_canopy(env, veg_surface, tl0, tw0, tr, fl, fw, h, qw, transp, fe, rnet)
      call pass_leaf_to_wood(veg_surface, 5.0e-6_wp)
      call run_canopy(env, veg_surface, tl, tw, tr, fl, fw, h, qw, transp, fe, rnet)
      call check('canopy_tissue_energy: the warmer leaf giving its surface water is charged nothing for it', tl(1), tl0(1),  &
                 1.0e-12_wp)
      call check_true('canopy_tissue_energy: the wood receiving it gains the leaf''s warmer water', tw(1) > tw0(1), &
                      tw(1) - tw0(1))
   end subroutine test_surface_water_transfer

   subroutine pass_leaf_to_wood(veg_surface, rate)
      type(canopy_water_out_t), intent(inout) :: veg_surface
      real(wp),                 intent(in)    :: rate   ! [kg/m2/s]
      veg_surface%transfer_lw    = rate
      veg_surface%intercept_leaf = -rate
      veg_surface%intercept_wood = rate
   end subroutine pass_leaf_to_wood

   !---~---
   !   Evaporating surface water costs its tissue the vapour's enthalpy at the canopy air less
   ! the liquid's at the tissue's start-of-step temperature, the rest being the surface water's
   ! own: a wood with only its surface water's pathway (no radiation, no sensible heat), fully
   ! wet, loses heat cap*(T - T0) per kilogram evaporated of exactly
   ! h_vapour(T_cas) - u_liquid(T0), from 2 K above the canopy air and 3 K below it.
   !---~---
   subroutine test_surface_water_evaporation()
      type(plant_energy_env_t) :: env
      type(canopy_water_out_t) :: veg_surface
      real(wp) :: tl(1), tw(1), tr(1), fl(1), fw(1), h, qw, transp, fe, rnet, t0, per_kg, worst, u0
      integer(ik) :: k
      print '(a)', 'test_surface_water_evaporation:'
      worst = 0.0_wp
      do k = 1_ik, 3_ik
         t0 = merge(T_CAS + 2.0_wp, T_CAS - 3.0_wp, k == 1_ik)
         call canopy_inputs(1_ik, env, veg_surface)
         env%t_leaf0 = t0
         env%t_wood0 = t0
         env%wood_hcap_per_dt = 50.0_wp
         veg_surface%f_wet_c = 1.0_wp
         veg_surface%g_surf_wood = 0.004_wp
         !--- The third: the wood's surface water ice, which sublimes (no room: no plateau to cross here).
         u0 = merge(internal_energy_ice(t0), internal_energy_liquid(t0), k == 3_ik)
         env%leaf_surf_u0 = [internal_energy_liquid(t0)]
         env%wood_surf_u0 = [u0]
         env%leaf_surf_fliq0 = [1.0_wp]
         env%wood_surf_fliq0 = [merge(0.0_wp, 1.0_wp, k == 3_ik)]   ! and the deficit over ice
         allocate(env%leaf_melt_room(1), env%leaf_freeze_room(1), env%wood_melt_room(1), env%wood_freeze_room(1), &
                  source=0.0_wp)
         call run_canopy(env, veg_surface, tl, tw, tr, fl, fw, h, qw, transp, fe, rnet)
         per_kg = -env%wood_hcap_per_dt(1) * (tw(1) - t0) / fw(1)
         worst = max(worst, abs(per_kg - (enthalpy_vapor(T_CAS) - u0)) / (enthalpy_vapor(T_CAS) - u0))
      end do
      call check_true('canopy_tissue_energy: evaporating surface water costs its tissue h_vapour(T_cas) less its '// &
                      'energy at T0, subliming ice the more', worst < 1.0e-10_wp, worst)
   end subroutine test_surface_water_evaporation

   !---~---
   !   A pathway held to a supply pays no more than the supply whatever the tissue's warming, and one
   ! held to a supply it never reaches pays what the unheld pathway does.
   !---~---
   subroutine test_held_evaporation()
      real(wp) :: dt_temp, t_store, transp, dh, surface_evap, surface_evap_free, lat, s_rate, ratio, dratio
      real(wp), parameter :: H_VAP = 2.45e6_wp
      type(latent_pathway_t) :: free, held, none
      integer(ik) :: k
      print '(a)', 'test_held_evaporation:'
      free = latent_pathway_t(slope=60.0_wp, ref=40.0_wp, h_vap=H_VAP)
      do k = 1_ik, 3_ik
         !--- A supply of one, one tenth and one hundredth of a kilogram per square metre an hour.
         s_rate = 1.0e-3_wp / 3600.0_wp * 10.0_wp ** (-(k - 1_ik))
         call supply_limit(40.0_wp / H_VAP, s_rate, ratio, dratio)
         held = latent_pathway_t(slope=dratio * 60.0_wp, ref=ratio * 40.0_wp, h_vap=H_VAP,                           &
                                 held=.true., supply=s_rate, free_ref=40.0_wp, free_slope=60.0_wp)
         call tissue_energy_balance(900.0_wp, -50.0_wp, 0.0_wp, 12.0_wp, none, held, 1.0_wp, 298.0_wp, 298.0_wp, &
                                    50.0_wp, 298.0_wp, 0.0_wp, 0.0_wp, dt_temp, t_store, transp, surface_evap, dh,       &
                                    lat)
         !--- Far beyond its supply the pathway pays the supply itself, to round-off.
         call check_true('a held pathway pays no more than its supply, however warm the tissue', surface_evap <=      &
                         s_rate * (1.0_wp + 1.0e-12_wp), surface_evap)
         call check_true('and it pays something while it has demand', surface_evap > 0.0_wp, surface_evap)
         call check_true('the balance has found the curve: the heat the tissue is left to keep is round-off',          &
                         abs(lat) <= 1.0e-8_wp * surface_evap * H_VAP, lat)
      end do
      !--- A supply far above the demand leaves the pathway as the unheld one is, to its second order.
      s_rate = 1.0e6_wp
      held = latent_pathway_t(slope=60.0_wp, ref=40.0_wp, h_vap=H_VAP, held=.true., supply=s_rate,                    &
                              free_ref=40.0_wp, free_slope=60.0_wp)
      call tissue_energy_balance(900.0_wp, -50.0_wp, 0.0_wp, 12.0_wp, none, held, 1.0_wp, 298.0_wp, 298.0_wp, &
                                 50.0_wp, 298.0_wp, 0.0_wp, 0.0_wp, dt_temp, t_store, transp, surface_evap, dh,       &
                                 lat)
      call tissue_energy_balance(900.0_wp, -50.0_wp, 0.0_wp, 12.0_wp, none, free, 1.0_wp, 298.0_wp, 298.0_wp, &
                                 50.0_wp, 298.0_wp, 0.0_wp, 0.0_wp, dt_temp, t_store, transp, surface_evap_free, dh,  &
                                 lat)
      call check('a supply it never reaches changes nothing', surface_evap, surface_evap_free, 1.0e-6_wp * surface_evap_free)
      !--- Dew is not held.
      held = latent_pathway_t(slope=60.0_wp, ref=-40.0_wp, h_vap=H_VAP, held=.true., supply=1.0e-9_wp,                &
                              free_ref=-40.0_wp, free_slope=60.0_wp)
      call tissue_energy_balance(-100.0_wp, -50.0_wp, 0.0_wp, 12.0_wp, none, held, 1.0_wp, 298.0_wp, 298.0_wp, &
                                 50.0_wp, 298.0_wp, 0.0_wp, 0.0_wp, dt_temp, t_store, transp, surface_evap, dh,        &
                                 lat)
      call check_true('dew passes whatever the supply', surface_evap < 0.0_wp, surface_evap)
   end subroutine test_held_evaporation

   !---~---
   !   5. THE TISSUE'S LONGWAVE. The two-stream's abs_lw is the tissue's net longwave with every
   ! emitter at its start-of-step temperature, and the balance holds it over the step: no
   ! emission slope enters. One leaf (no latent, no heat store) in sun under a 298 K canopy
   ! air sits at T_cas + (abs_sw + abs_lw)/h whatever its start temperature, and the net
   ! radiation it books is abs_sw + abs_lw, the two-stream's, exactly.
   !---~---
   subroutine test_tissue_longwave()
      real(wp) :: t, rnet, worst_t, worst_r
      integer(ik) :: k
      print '(a)', 'test_tissue_longwave:'
      worst_t = 0.0_wp
      worst_r = 0.0_wp
      do k = 1_ik, 3_ik
         call leaf_in_sun(T_CAS + 5.0_wp * real(k - 2_ik, wp), t, rnet)
         worst_t = max(worst_t, abs(t - (T_CAS + (LEAF_SW + LEAF_LW) / LEAF_H)))
         worst_r = max(worst_r, abs(rnet - (LEAF_SW + LEAF_LW)))
      end do
      call check_true('canopy_tissue_energy: the leaf balances its held net radiation against sensible heat alone, '// &
                      'whatever its start temperature', worst_t < 1.0e-11_wp, worst_t)
      call check_true('canopy_tissue_energy: the net radiation booked is the two-stream''s, exactly',              &
                      worst_r == 0.0_wp, worst_r)
   end subroutine test_tissue_longwave

   !---~---
   !   6. THE COMMIT (commit_tissue_energy). One cohort, one plant per m2, whose leaf and wood
   ! gain water over a 900 s step and relax from 300 K and 296 K towards 301.5 K and 296.8 K,
   ! each at its heat capacity over the step (tissue_hcap_per_dt: its dry matter and its
   ! start-of-step water).
   !---~---
   subroutine test_commit()
      real(wp), parameter :: DT = 900.0_wp
      real(wp), parameter :: DL = 2.0e3_wp, DW = 4.0e4_wp          ! [J/K] dry heat capacities
      real(wp), parameter :: WL0 = 0.8_wp, WW0 = 9.0_wp            ! [kg] start-of-step water
      real(wp), parameter :: DWL = 0.05_wp, DWW = 0.4_wp           ! [kg] the water each gains
      real(wp), parameter :: TL0 = 300.0_wp, TW0 = 296.0_wp, TL_AVG = 301.5_wp, TW_AVG = 296.8_wp
      type(plant_energy_env_t) :: env
      real(wp) :: e_leaf(1), e_wood(1), t_leaf(1), t_wood(1), f_leaf(1), f_wood(1)
      real(wp) :: store0, store1, heat, enth, tl_expect, tw_expect
      print '(a)', 'test_commit:'
      call commit_env(env, DL, WL0, DW, WW0, TL0, TW0, DT)
      env%leaf_water_enth = DWL / DT * internal_energy_liquid(TL0)
      env%wood_water_enth = DWW / DT * internal_energy_liquid(TW0)
      e_leaf = tissue_temp_to_energy(DL, WL0, TL0)
      e_wood = tissue_temp_to_energy(DW, WW0, TW0)
      t_leaf = TL0
      t_wood = TW0
      call commit_tissue_energy(env, no_capture(), [1.0_wp], DT, [TL_AVG], [TW_AVG], [0.0_wp], [0.0_wp], 1_ik, &
                                [WL0 + DWL], [WW0 + DWW], [0.0_wp], [0.0_wp], [0.0_wp], [0.0_wp], t_3ple, e_leaf, &
                                e_wood, t_leaf, t_wood, f_leaf, f_wood, store0, store1)
      heat = (DL + WL0 * cp_liq) * (TL_AVG - TL0) + (DW + WW0 * cp_liq) * (TW_AVG - TW0)
      enth = DWL * internal_energy_liquid(TL0) + DWW * internal_energy_liquid(TW0)
      tl_expect = ((DL + WL0 * cp_liq) * TL_AVG + DWL * cp_liq * TL0) / (DL + (WL0 + DWL) * cp_liq)
      tw_expect = ((DW + WW0 * cp_liq) * TW_AVG + DWW * cp_liq * TW0) / (DW + (WW0 + DWW) * cp_liq)
      call check_true('commit_tissue_energy: the tissues gain the heat they relaxed through and their '//      &
                      'water''s enthalpy', abs((store1 - store0) - (heat + enth)) <= 1.0e-12_wp * abs(heat + enth))
      call check_true('commit_tissue_energy: the gained water arrived at the tissues'' start-of-step '//       &
                      'temperatures', abs(t_leaf(1) - tl_expect) < 1.0e-9_wp .and. abs(t_wood(1) - tw_expect) < 1.0e-9_wp)
      call check_true('commit_tissue_energy: the committed temperatures give back the energies, so the next '// &
                      'step starts where this one ended',                                                      &
                      abs(tissue_temp_to_energy(DL, WL0 + DWL, t_leaf(1)) - e_leaf(1)) <= 1.0e-12_wp * abs(e_leaf(1)) &
                      .and. abs(tissue_temp_to_energy(DW, WW0 + DWW, t_wood(1)) - e_wood(1))                   &
                            <= 1.0e-12_wp * abs(e_wood(1)))
   end subroutine test_commit

   !---~---
   !   A cohort a snow pack buries to its crown's middle (buried share 0.5), relaxing as test_commit's
   ! with its exposed share's heat capacity, while the water layer's node brings its buried share to
   ! 272 K: each tissue gains its exposed share's relaxation and its buried share's move to 272 K.
   ! Buried whole, a cohort's store takes the heat the water reaching it brings.
   !---~---
   subroutine test_commit_buried()
      real(wp), parameter :: DT = 900.0_wp, B = 0.5_wp, T_BURIED = 272.0_wp
      real(wp), parameter :: DL = 2.0e3_wp, DW = 4.0e4_wp, WL0 = 0.8_wp, WW0 = 9.0_wp
      real(wp), parameter :: TL0 = 275.0_wp, TW0 = 274.0_wp, TL_AVG = 276.0_wp, TW_AVG = 274.5_wp
      type(plant_energy_env_t) :: env
      real(wp) :: e_leaf(1), e_wood(1), t_leaf(1), t_wood(1), f_leaf(1), f_wood(1), store0, store1, heat, cl, cw
      print '(a)', 'test_commit_buried:'
      call commit_env(env, DL, WL0, DW, WW0, TL0, TW0, DT)
      env%buried = B
      env%leaf_hcap_per_dt = (1.0_wp - B) * env%leaf_hcap_per_dt
      env%wood_hcap_per_dt = (1.0_wp - B) * env%wood_hcap_per_dt
      e_leaf = tissue_temp_to_energy(DL, WL0, TL0)
      e_wood = tissue_temp_to_energy(DW, WW0, TW0)
      t_leaf = TL0
      t_wood = TW0
      call commit_tissue_energy(env, no_capture(), [1.0_wp], DT, [TL_AVG], [TW_AVG], [0.0_wp], [0.0_wp], 1_ik, &
                                [WL0], [WW0], [0.0_wp], [0.0_wp], [0.0_wp], [0.0_wp], T_BURIED, e_leaf, e_wood, &
                                t_leaf, t_wood, f_leaf, f_wood, store0, store1)
      cl   = DL + WL0 * cp_liq
      cw   = DW + WW0 * cp_liq
      heat = (1.0_wp - B) * (cl * (TL_AVG - TL0) + cw * (TW_AVG - TW0)) + B * (cl * (T_BURIED - TL0) + cw * (T_BURIED - TW0))
      call check_true('commit_tissue_energy: a half-buried cohort gains its exposed share''s relaxation and its '//  &
                      'buried share''s move to the water layer''s temperature',                                      &
                      abs((store1 - store0) - heat) <= 1.0e-12_wp * abs(heat))
      call check('commit_tissue_energy: its leaf ends between the two', t_leaf(1),                                &
                 (1.0_wp - B) * TL_AVG + B * T_BURIED, 1.0e-9_wp)
      !---~---
      !   Buried whole, at the water layer's temperature, its wood taking 2 W/m2 with the water
      ! reaching it: its balance holds nothing, so its store takes that heat.
      !---~---
      call commit_env(env, DL, WL0, DW, WW0, T_BURIED, T_BURIED, DT)
      env%buried = 1.0_wp
      env%leaf_hcap_per_dt = 0.0_wp
      env%wood_hcap_per_dt = 0.0_wp
      env%q_wood_net = 2.0_wp
      e_leaf = tissue_temp_to_energy(DL, WL0, T_BURIED)
      e_wood = tissue_temp_to_energy(DW, WW0, T_BURIED)
      call commit_tissue_energy(env, no_capture(), [1.0_wp], DT, [T_BURIED], [T_BURIED], [0.0_wp], [0.0_wp], 1_ik, &
                                [WL0], [WW0], [0.0_wp], [0.0_wp], [0.0_wp], [0.0_wp], T_BURIED, e_leaf, e_wood, &
                                t_leaf, t_wood, f_leaf, f_wood, store0, store1)
      call check('commit_tissue_energy: a cohort buried whole keeps the heat of the water reaching it',           &
                 store1 - store0, 2.0_wp * DT, 1.0e-9_wp)
   end subroutine test_commit_buried

   !---~---
   !   A nearly leafless cohort at Palo Verde's first rains (one plant per m2): its leaf holds
   ! surface water of a thousand times its own heat capacity, which evaporates within the step
   ! while the leaf cools from 298 K to 297.5 K. The leaf's heat capacity over the step is its
   ! own, the surface water left out, and the commit reads the temperature back with the
   ! end-of-step surface water, so the leaf reads back at the step's temperature.
   !---~---
   subroutine test_commit_heavy_surface_water()
      real(wp), parameter :: DT = 900.0_wp
      real(wp), parameter :: DL = 3.4e-8_wp, WL = 1.0e-11_wp, F0 = 8.4e-9_wp   ! [J/K], [kg], [kg]
      real(wp), parameter :: DW = 4.0e4_wp, WW = 9.0_wp                       ! [J/K], [kg]
      real(wp), parameter :: TL0 = 298.0_wp, TL_AVG = 297.5_wp, TW0 = 298.0_wp
      type(plant_energy_env_t) :: env
      real(wp) :: e_leaf(1), e_wood(1), t_leaf(1), t_wood(1), f_leaf(1), f_wood(1), store0, store1
      print '(a)', 'test_commit_heavy_surface_water:'
      call commit_env(env, DL, WL, DW, WW, TL0, TW0, DT)
      e_leaf = tissue_temp_to_energy(DL, WL + F0, TL0)
      e_wood = tissue_temp_to_energy(DW, WW, TW0)
      t_leaf = TL0
      t_wood = TW0
      call commit_tissue_energy(env, no_capture(), [1.0_wp], DT, [TL_AVG], [TW0], [0.0_wp], [0.0_wp], 1_ik, [WL], &
                                [WW], [F0], [0.0_wp], [0.0_wp], [0.0_wp], t_3ple, e_leaf, e_wood, t_leaf, t_wood, &
                                f_leaf, f_wood, store0, store1)
      call check('commit_tissue_energy: surface water heavier than its tissue, evaporated within the step, leaves '//  &
                 'the tissue at the step''s temperature', t_leaf(1), TL_AVG, 1.0e-6_wp)
   end subroutine test_commit_heavy_surface_water

   !---~---
   !   A leaf carrying 0.5 kg of surface ice at 272 K whose balance took it to t_3ple and melted
   ! 0.2 kg's worth there: its energy gains that heat and the latent heat, and it reads back on the
   ! plateau, its surface water's sensible heat from 272 K to t_3ple a step behind, so the melt it
   ! shows is the latent heat less that.
   !---~---
   subroutine test_commit_melt()
      real(wp), parameter :: DT = 900.0_wp, DL = 2.0e3_wp, WL = 0.8_wp, DW = 4.0e4_wp, WW = 9.0_wp
      real(wp), parameter :: S = 0.5_wp, TL0 = 272.0_wp, TW0 = 272.0_wp, MELT = 0.2_wp * latent_heat_fusion
      type(plant_energy_env_t) :: env
      real(wp) :: e_leaf(1), e_wood(1), t_leaf(1), t_wood(1), f_leaf(1), f_wood(1), store0, store1, heat
      print '(a)', 'test_commit_melt:'
      call commit_env(env, DL, WL, DW, WW, TL0, TW0, DT)
      env%leaf_surf_u0 = internal_energy_ice(TL0)
      e_leaf = tissue_surface_energy(DL, WL, S, TL0, 0.0_wp)
      e_wood = tissue_temp_to_energy(DW, WW, TW0)
      t_leaf = TL0
      t_wood = TW0
      f_leaf = 0.0_wp
      f_wood = 1.0_wp
      call commit_tissue_energy(env, no_capture(), [1.0_wp], DT, [t_3ple], [TW0], [MELT], [0.0_wp], 1_ik, [WL], [WW], &
                                [S], [0.0_wp], [S], [0.0_wp], t_3ple, e_leaf, e_wood, t_leaf, t_wood, f_leaf, f_wood, &
                                store0, store1)
      heat = (DL + WL * cp_liq) * (t_3ple - TL0) + MELT
      call check_true('commit_tissue_energy: the leaf gains its relaxation''s heat and the latent heat',          &
                      abs((store1 - store0) - heat) <= 1.0e-12_wp * abs(heat))
      call check('commit_tissue_energy: it reads back on the plateau', t_leaf(1), t_3ple, 0.0_wp)
      call check('commit_tissue_energy: with the melt the latent heat less its ice''s sensible heat', f_leaf(1),     &
                 (MELT - S * cp_ice * (t_3ple - TL0)) / (S * latent_heat_fusion), 1.0e-10_wp)
   end subroutine test_commit_melt

   !--- One cohort's surface water capturing nothing: no rain, no transfer between its tissues.
   function no_capture() result(veg_surface)
      type(canopy_water_out_t) :: veg_surface
      call alloc_canopy_water_out(veg_surface, 1_ik)
   end function no_capture

   !---~---
   !   The commit's inputs for one cohort: each tissue's dry heat capacity, its heat capacity over
   ! the step (tissue_hcap_per_dt on its start-of-step water) and its start-of-step temperature,
   ! with no water arriving.
   !---~---
   subroutine commit_env(env, dry_leaf, w_leaf, dry_wood, w_wood, t_leaf0, t_wood0, dt)
      type(plant_energy_env_t), intent(out) :: env
      real(wp),                 intent(in)  :: dry_leaf, w_leaf, dry_wood, w_wood, t_leaf0, t_wood0, dt
      allocate(env%leaf_hcap_per_dt(1), env%wood_hcap_per_dt(1), env%t_leaf0(1), env%t_wood0(1),                 &
               env%leaf_dry_hcap(1), env%wood_dry_hcap(1), env%leaf_water_enth(1), env%wood_water_enth(1),        &
               env%leaf_wmass(1), env%wood_wmass(1), env%buried(1), env%qwflux_wl(1), env%q_wood_net(1))
      env%qwflux_wl        = 0.0_wp
      env%q_wood_net       = 0.0_wp
      env%leaf_wmass       = w_leaf
      env%wood_wmass       = w_wood
      env%buried           = 0.0_wp
      env%leaf_dry_hcap    = dry_leaf
      env%wood_dry_hcap    = dry_wood
      env%leaf_hcap_per_dt = tissue_hcap_per_dt(dry_leaf, w_leaf, dt)
      env%wood_hcap_per_dt = tissue_hcap_per_dt(dry_wood, w_wood, dt)
      env%t_leaf0          = t_leaf0
      env%t_wood0          = t_wood0
      env%leaf_water_enth  = 0.0_wp
      env%wood_water_enth  = 0.0_wp
      env%leaf_surf_u0     = [internal_energy_liquid(t_leaf0)]
      env%wood_surf_u0     = [internal_energy_liquid(t_wood0)]
   end subroutine commit_env

   !--- The leaf starting the step at t0: its temperature and net radiation from canopy_tissue_energy.
   subroutine leaf_in_sun(t0, t_leaf, rnet)
      real(wp), intent(in)  :: t0
      real(wp), intent(out) :: t_leaf, rnet
      type(plant_energy_env_t) :: env
      type(canopy_water_out_t) :: veg_surface
      real(wp) :: tl(1), tw(1), tr(1), fl(1), fw(1), h, qw, transp, fe
      call canopy_inputs(1_ik, env, veg_surface)
      env%abs_sw = LEAF_SW
      env%h_coeff_leaf = LEAF_H
      env%t_leaf0 = t0
      env%abs_lw = LEAF_LW
      call run_canopy(env, veg_surface, tl, tw, tr, fl, fw, h, qw, transp, fe, rnet)
      t_leaf = tl(1)
   end subroutine leaf_in_sun

   !---~---
   !   One cohort, partly wet, with leaf and wood exchanging sensible heat and longwave and holding
   ! heat, at the given start-of-step temperatures; no capture.
   !---~---
   subroutine one_wet_cohort(env, veg_surface, t_leaf0, t_wood0)
      type(plant_energy_env_t), intent(out) :: env
      type(canopy_water_out_t), intent(out) :: veg_surface
      real(wp),                 intent(in)  :: t_leaf0, t_wood0
      call canopy_inputs(1_ik, env, veg_surface)
      env%h_coeff_leaf = 30.0_wp
      env%g_transp_leaf = 0.005_wp
      env%abs_sw = 250.0_wp
      env%abs_lw = -30.0_wp
      env%h_coeff_w = 8.0_wp
      env%abs_sw_wood = 15.0_wp
      env%abs_lw_wood = -4.0_wp
      env%leaf_hcap_per_dt = 4.0_wp
      env%wood_hcap_per_dt = 50.0_wp
      env%t_leaf0 = t_leaf0
      env%t_wood0 = t_wood0
      veg_surface%f_wet_c = 0.5_wp
      veg_surface%g_surf_leaf = 0.02_wp
      veg_surface%g_surf_wood = 0.004_wp
      veg_surface%capture_h   = internal_energy_liquid(290.0_wp)
   end subroutine one_wet_cohort

   !---~---
   !   n cohorts with nothing on: every coefficient, flux, surface water and heat store zero, the tissues at
   ! the canopy air's temperature, transpiration free.
   !---~---
   subroutine canopy_inputs(n, env, veg_surface)
      integer(ik),              intent(in)  :: n
      type(plant_energy_env_t), intent(out) :: env
      type(canopy_water_out_t), intent(out) :: veg_surface
      allocate(env%h_coeff_leaf(n), env%g_transp_leaf(n), env%abs_sw(n), env%abs_lw(n),                        &
               env%h_coeff_w(n), env%abs_sw_wood(n), env%abs_lw_wood(n), env%leaf_hcap_per_dt(n),               &
               env%wood_hcap_per_dt(n), env%t_leaf0(n), env%t_wood0(n), env%qwflux_wl(n), env%q_wood_net(n),   &
               env%transp_net(n), env%buried(n), source=0.0_wp)
      allocate(env%leaf_humidity(n), source=1.0_wp)
      env%t_leaf0 = T_CAS
      env%t_wood0 = T_CAS
      env%transp_held = .false.
      call alloc_canopy_water_out(veg_surface, n)
      !--- Surface water that can give and take far more than these tests' fluxes: the limit does not bind.
      veg_surface%supply_leaf = 1.0e12_wp
      veg_surface%supply_wood = 1.0e12_wp
      veg_surface%capture_h = internal_energy_liquid(T_CAS)
   end subroutine canopy_inputs

   !---~---
   !   7. One dry leaf of area index 1 and conductance 4 mm/s, held at the canopy air's
   ! temperature by a vast heat capacity, its sites at humidity h: saturation (1), the air's own
   ! (q_cas/qsat) and half that.
   !---~---
   subroutine test_leaf_humidity()
      type(plant_energy_env_t) :: env
      type(canopy_water_out_t) :: veg_surface
      real(wp) :: tl(1), tw(1), tr(1), fl(1), fw(1), h, qw, transp, fe, rnet, qsat, h_air, scale, hs(4)
      integer(ik) :: k
      print '(a)', 'test_leaf_humidity:'
      qsat  = sat_specific_humidity(T_CAS, P_AIR)
      h_air = Q_CAS / qsat
      scale = RHO_AIR * 0.004_wp * qsat
      hs    = [1.0_wp, h_air, 0.5_wp * h_air, 0.0_wp]     ! the last, a leaf with no humidity at its sites: the dry case
      do k = 1_ik, 4_ik
         call canopy_inputs(1_ik, env, veg_surface)
         env%g_transp_leaf    = 0.004_wp
         env%leaf_hcap_per_dt = 1.0e12_wp
         env%leaf_humidity    = hs(k)
         call run_canopy(env, veg_surface, tl, tw, tr, fl, fw, h, qw, transp, fe, rnet)
         call check('a leaf at the air''s temperature transpires rho g (h qsat - q_cas)', tr(1),               &
                    RHO_AIR * 0.004_wp * (env%leaf_humidity(1) * qsat - Q_CAS), 1.0e-9_wp * scale)
      end do
      call check_true('a leaf with no humidity at its sites takes the air''s whole vapour up', tr(1) < 0.0_wp, tr(1))
   end subroutine test_leaf_humidity

   !---~---
   !   8. Dew on a dry leaf (docs/science/leaf_gas_exchange.md, "Dew on the dry leaf"). One dry leaf
   ! (area index 1, boundary layer 10 mm/s, stomata 4 mm/s) held by a vast heat capacity at a
   ! temperature at which the line of its saturation humidity lies below the canopy air's: the stomata
   ! and the boundary layer in series would put its surface above saturation, so the surface is
   ! saturated, the boundary layer carries the dew rho g_b (q_sat - q_cas) to it, the stomata carry
   ! rho g_s (h q_sat - q_sat) on to the leaf's sites (Kelvin's humidity h), and the rest of the dew
   ! wets the surface. The flux is continuous where the surface just reaches saturation; the leaf's
   ! heat closes with its surface water's energy; and a leaf that is not saturated is the series.
   !---~---
   subroutine test_leaf_dew()
      type(plant_energy_env_t) :: env
      type(canopy_water_out_t) :: veg_surface
      real(wp), parameter :: GB = 0.010_wp, GS = 0.004_wp
      real(wp) :: tl(1), tw(1), tr(1), fl(1), fw(1), h, qw, transp, fe, rnet, lat(1), lw(1)
      real(wp) :: qsat, slope, q_leaf, m_air, m_stom, dt_edge, g_tr, hk, tr_a, fl_a, tr_b, fl_b, u0
      real(wp), parameter :: HK_NEG = 0.99_wp
      integer(ik) :: k, held, wet
      real(wp) :: worst
      print '(a)', 'test_leaf_dew:'
      qsat  = sat_specific_humidity(T_CAS, P_AIR)
      slope = sat_specific_humidity_temp_deriv(T_CAS, P_AIR)
      g_tr  = GB * GS / (GB + GS)
      !--- A leaf 8 K below the canopy air, its water below zero potential (h < 1).
      call dew_leaf(env, veg_surface, T_CAS - 8.0_wp, HK_NEG, 1.0e12_wp)
      call run_canopy(env, veg_surface, tl, tw, tr, fl, fw, h, qw, transp, fe, rnet, lat, lw)
      q_leaf = qsat - 8.0_wp * slope
      m_air  = RHO_AIR * GB * (q_leaf - Q_CAS)
      m_stom = RHO_AIR * GS * (HK_NEG * q_leaf - q_leaf)
      call check('a dry leaf below the dew point: the stomata take up Kelvin''s rho g_s (h q_sat - q_sat)', tr(1), m_stom,  &
                 1.0e-9_wp * abs(m_air))
      call check('and the surface takes the rest of the boundary layer''s dew', fl(1), m_air - m_stom, 1.0e-9_wp * abs(m_air))
      call check_true('the dew wets the surface', fl(1) < 0.0_wp, fl(1))
      call check_true('and the symplast gains almost nothing of it', abs(tr(1)) < 0.05_wp * abs(fl(1)), tr(1))
      call check('the canopy air gives up what the boundary layer carries', tr(1) + fl(1), m_air, 1.0e-9_wp * abs(m_air))
      !--- At potential zero the stomata carry nothing; above it, they carry the vapour back out.
      call dew_leaf(env, veg_surface, T_CAS - 8.0_wp, 1.0_wp, 1.0e12_wp)
      call run_canopy(env, veg_surface, tl, tw, tr, fl, fw, h, qw, transp, fe, rnet)
      call check('no stomatal flux at potential zero', tr(1), 0.0_wp, 1.0e-15_wp)
      call dew_leaf(env, veg_surface, T_CAS - 8.0_wp, 1.01_wp, 1.0e12_wp)
      call run_canopy(env, veg_surface, tl, tw, tr, fl, fw, h, qw, transp, fe, rnet)
      call check_true('above potential zero the stomata carry vapour out', tr(1) > 0.0_wp, tr(1))
      call check('and the dew still arrives through the boundary layer', tr(1) + fl(1), m_air, 1.0e-9_wp * abs(m_air))
      !--- The edge: where the series puts the surface just at saturation, the two flux laws agree.
      hk = HK_NEG
      dt_edge = -(g_tr * (hk * qsat - Q_CAS) - GB * (qsat - Q_CAS)) / (slope * (g_tr * hk - GB))
      call dew_leaf(env, veg_surface, T_CAS + dt_edge - 1.0e-10_wp, hk, 1.0e12_wp)
      call run_canopy(env, veg_surface, tl, tw, tr, fl, fw, h, qw, transp, fe, rnet)
      tr_a = tr(1)
      fl_a = fl(1)
      call dew_leaf(env, veg_surface, T_CAS + dt_edge + 1.0e-10_wp, hk, 1.0e12_wp)
      call run_canopy(env, veg_surface, tl, tw, tr, fl, fw, h, qw, transp, fe, rnet)
      tr_b = tr(1)
      fl_b = fl(1)
      call check('the stomatal flux is continuous at the edge', tr_a, tr_b, 1.0e-12_wp)
      call check('and so is the flux into the air', tr_a + fl_a, tr_b + fl_b, 1.0e-12_wp)
      call check_true('and one side has no surface dew', min(abs(fl_a), abs(fl_b)) < 1.0e-12_wp, min(abs(fl_a), abs(fl_b)))
      !--- Warmer than the edge, a leaf is the series.
      call dew_leaf(env, veg_surface, T_CAS, hk, 1.0e12_wp)
      call run_canopy(env, veg_surface, tl, tw, tr, fl, fw, h, qw, transp, fe, rnet)
      call check('a leaf that is not saturated transpires the series', tr(1), RHO_AIR * g_tr * (hk * qsat - Q_CAS), &
                 1.0e-9_wp * RHO_AIR * g_tr * qsat)
      call check('and has no surface dew', fl(1), 0.0_wp, 1.0e-15_wp)
      !---~---
      !   The heat closes for leaves with a heat store of their own, across the edge, with and without a
      ! wetted share, and with the network's transpiration held or not: the net radiation is the sensible
      ! heat, the vapour's enthalpy the canopy air takes, less the surface water's energy, and the heat the
      ! leaf stores.
      !---~---
      worst = 0.0_wp
      do k = 0_ik, 29_ik
         do held = 0_ik, 1_ik
            do wet = 0_ik, 1_ik
               call dew_leaf(env, veg_surface, T_CAS - 12.0_wp + 0.5_wp * real(k, wp), HK_NEG, 4.0_wp + 20.0_wp * real(wet, wp))
               env%abs_sw = 0.0_wp
               env%abs_lw = -20.0_wp
               env%h_coeff_leaf = 10.0_wp
               veg_surface%f_wet_c = 0.3_wp * real(wet, wp)
               veg_surface%g_surf_leaf = 0.02_wp
               env%transp_held = held == 1_ik
               env%transp_net  = -2.0e-8_wp
               call run_canopy(env, veg_surface, tl, tw, tr, fl, fw, h, qw, transp, fe, rnet, lat, lw)
               u0 = env%leaf_surf_u0(1)
               worst = max(worst, abs(rnet - (h + qw - (u0 * fl(1)) + lat(1)                                     &
                                              + env%leaf_hcap_per_dt(1) * (tl(1) - env%t_leaf0(1)))))
            end do
         end do
      end do
      call check_true('leaves with a heat store: the heat closes along the whole sweep across the edge', worst < 1.0e-7_wp, worst)
      !--- Transpiration held at the network's uptake: the surface gets the rest of the dew.
      call dew_leaf(env, veg_surface, T_CAS - 8.0_wp, HK_NEG, 1.0e12_wp)
      env%transp_held = .true.
      env%transp_net  = 0.5_wp * m_stom
      call run_canopy(env, veg_surface, tl, tw, tr, fl, fw, h, qw, transp, fe, rnet)
      call check('held: the leaf keeps the network''s flux', tr(1), 0.5_wp * m_stom, 1.0e-15_wp)
      call check('held: the surface gets the rest of the dew', fl(1), m_air - 0.5_wp * m_stom, 1.0e-9_wp * abs(m_air))
   end subroutine test_leaf_dew

   !---~---
   !   8b. Frost on a dry leaf: the same leaf and the same rule as the dew test, its surface water ice (liquid share
   ! zero). The surface is then saturated over ice, which holds less vapour than the liquid's curve at the same
   ! temperature: the boundary layer carries rho g_b (q_ice - q_cas) to it, and the stomata carry the flux from that
   ! surface to the sites inside the leaf, whose water is liquid, rho g_s (h q_liq - q_ice). The heat closes with the
   ! ice's energy, and the dew the liquid surface would form is not the frost's.
   !---~---
   subroutine test_leaf_frost()
      type(plant_energy_env_t) :: env
      type(canopy_water_out_t) :: veg_surface
      real(wp), parameter :: GB = 0.010_wp, GS = 0.004_wp, HK = 0.99_wp
      real(wp) :: tl(1), tw(1), tr(1), fl(1), fw(1), h, qw, transp, fe, rnet, lat(1), lw(1)
      real(wp) :: q_liq, q_ice, m_air_ice, m_stom_ice, m_air_liq, worst, u0
      integer(ik) :: k
      print '(a)', 'test_leaf_frost:'
      q_liq     = sat_specific_humidity(T_CAS, P_AIR) - 8.0_wp * sat_specific_humidity_temp_deriv(T_CAS, P_AIR)
      q_ice     = sat_specific_humidity(T_CAS, P_AIR, 0.0_wp) - 8.0_wp * sat_specific_humidity_temp_deriv(T_CAS, P_AIR, 0.0_wp)
      m_air_liq  = RHO_AIR * GB * (q_liq - Q_CAS)
      m_air_ice  = RHO_AIR * GB * (q_ice - Q_CAS)
      m_stom_ice = RHO_AIR * GS * (HK * q_liq - q_ice)
      call check_true('over ice the line lies below the canopy air, so the leaf is in the dew branch', q_ice < Q_CAS, q_ice)
      call dew_leaf(env, veg_surface, T_CAS - 8.0_wp, HK, 1.0e12_wp)
      env%leaf_surf_fliq0 = [0.0_wp]
      env%leaf_surf_u0    = [internal_energy_ice(T_CAS - 8.0_wp)]
      call run_canopy(env, veg_surface, tl, tw, tr, fl, fw, h, qw, transp, fe, rnet, lat, lw)
      call check('a frosted leaf: the boundary layer carries rho g_b (q_ice - q_cas)', tr(1) + fl(1), m_air_ice,       &
                 1.0e-9_wp * abs(m_air_ice))
      call check('and the stomata the flux from the ice surface to the liquid sites', tr(1), m_stom_ice,               &
                 1.0e-9_wp * abs(m_air_ice))
      call check_true('the frost''s boundary-layer flux differs from the liquid surface''s',                          &
                      abs(m_air_ice - m_air_liq) > 0.05_wp * abs(m_air_liq), m_air_ice - m_air_liq)
      call check_true('the surface gains the rest as frost', fl(1) < 0.0_wp, fl(1))
      !--- The heat closes along the sweep across the edge, with the ice's energy.
      worst = 0.0_wp
      do k = 0_ik, 29_ik
         call dew_leaf(env, veg_surface, T_CAS - 12.0_wp + 0.5_wp * real(k, wp), HK, 4.0_wp)
         env%leaf_surf_fliq0 = [0.0_wp]
         env%leaf_surf_u0    = [internal_energy_ice(T_CAS - 12.0_wp + 0.5_wp * real(k, wp))]
         env%abs_sw = 0.0_wp
         env%abs_lw = -20.0_wp
         env%h_coeff_leaf = 10.0_wp
         call run_canopy(env, veg_surface, tl, tw, tr, fl, fw, h, qw, transp, fe, rnet, lat, lw)
         u0 = env%leaf_surf_u0(1)
         worst = max(worst, abs(rnet - (h + qw - (u0 * fl(1)) + lat(1)                                              &
                                        + env%leaf_hcap_per_dt(1) * (tl(1) - env%t_leaf0(1)))))
      end do
      call check_true('a frosted leaf with a heat store: the heat closes along the sweep', worst < 1.0e-7_wp, worst)
   end subroutine test_leaf_frost

   !--- One dry leaf of area index 1 for the dew test: the boundary layer 10 mm/s, the stomata 4 mm/s, humidity hk at its sites.
   subroutine dew_leaf(env, veg_surface, t_leaf, hk, hcap_per_dt)
      type(plant_energy_env_t), intent(out) :: env
      type(canopy_water_out_t), intent(out) :: veg_surface
      real(wp),                 intent(in)  :: t_leaf, hk, hcap_per_dt
      call canopy_inputs(1_ik, env, veg_surface)
      env%g_bl_leaf        = [0.010_wp]
      env%g_st_leaf        = [0.004_wp]
      env%g_transp_leaf    = 0.010_wp * 0.004_wp / 0.014_wp
      env%leaf_hcap_per_dt = hcap_per_dt
      env%leaf_humidity    = hk
      env%t_leaf0          = t_leaf
      env%leaf_surf_u0     = [internal_energy_liquid(t_leaf)]
      env%wood_surf_u0     = [internal_energy_liquid(T_CAS)]
      env%leaf_melt_room   = [0.0_wp]
      env%leaf_freeze_room = [0.0_wp]
      env%wood_melt_room   = [0.0_wp]
      env%wood_freeze_room = [0.0_wp]
      env%leaf_surf_fliq0  = [1.0_wp]
      env%wood_surf_fliq0  = [1.0_wp]
   end subroutine dew_leaf

   !---~---
   !   9. Seven cohorts under transpiration held at the network's: (1) leaf and wood with heat
   ! stores; (2) a leaf with no heat store; (3) a leaf with no area, on its wood; (4) a leaf and
   ! wood with no area; (5) a wetted cohort; (6) a leaf cold enough under its longwave to pass its
   ! dew edge as the canopy air cools; (7) wood with surface ice to melt. Their lines are taken
   ! about 298 K, and the canopy evaluated from 290 to 306 K, the air's humidity fixed, with and
   ! without them.
   !---~---
   subroutine test_tissue_lines()
      integer(ik), parameter :: N = 7_ik
      type(plant_energy_env_t) :: env, lined
      type(canopy_water_out_t) :: veg_surface
      real(wp), dimension(N) :: tl, tw, ll, lw, tr, fl, fw, tl_b, tw_b, ll_b, lw_b, tr_b, fl_b, fw_b
      real(wp) :: t_cas, h, qw, transp, fe, rnet, h_b, qw_b, transp_b, fe_b, rnet_b
      real(wp) :: worst_t, worst_f, worst_m
      integer(ik) :: k
      logical  :: past_edge
      print '(a)', 'test_tissue_lines:'
      call canopy_inputs(N, env, veg_surface)
      env%abs_sw           = [300.0_wp, 120.0_wp, 80.0_wp, 0.0_wp, 200.0_wp, 0.0_wp, 150.0_wp]
      env%abs_lw           = [-50.0_wp, -50.0_wp, -50.0_wp, 0.0_wp, -50.0_wp, -300.0_wp, -50.0_wp]
      env%abs_sw_wood      = 40.0_wp
      env%abs_lw_wood      = -10.0_wp
      env%h_coeff_leaf     = [30.0_wp, 25.0_wp, 0.0_wp, 0.0_wp, 30.0_wp, 30.0_wp, 30.0_wp]
      env%leaf_hcap_per_dt = [8.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 8.0_wp, 8.0_wp, 8.0_wp]
      env%h_coeff_w        = [5.0_wp, 5.0_wp, 5.0_wp, 0.0_wp, 5.0_wp, 5.0_wp, 5.0_wp]
      env%wood_hcap_per_dt = [200.0_wp, 200.0_wp, 200.0_wp, 0.0_wp, 200.0_wp, 200.0_wp, 200.0_wp]
      env%t_leaf0          = [299.0_wp, 297.0_wp, 298.0_wp, 298.0_wp, 299.0_wp, 288.0_wp, 299.0_wp]
      env%t_wood0          = 297.0_wp
      env%qwflux_wl        = 1.0_wp
      env%q_wood_net       = -0.5_wp
      env%transp_held      = .true.
      env%transp_net       = [2.0e-5_wp, 1.0e-5_wp, 0.0_wp, 0.0_wp, 2.0e-5_wp, -1.0e-6_wp, 2.0e-5_wp]
      allocate(env%g_bl_leaf(N), source=0.02_wp)
      allocate(env%g_st_leaf(N), source=0.005_wp)
      env%leaf_surf_u0 = internal_energy_liquid(env%t_leaf0)
      env%wood_surf_u0 = internal_energy_liquid(env%t_wood0)
      allocate(env%leaf_melt_room(N), env%leaf_freeze_room(N), env%wood_melt_room(N), env%wood_freeze_room(N),      &
               source=0.0_wp)
      env%wood_melt_room(7) = 5.0_wp
      allocate(env%leaf_surf_fliq0(N), env%wood_surf_fliq0(N), source=1.0_wp)
      veg_surface%f_wet_c(5)     = 0.3_wp
      veg_surface%g_surf_leaf(5) = 0.02_wp
      veg_surface%g_surf_wood(5) = 0.01_wp
      lined = env
      allocate(lined%leaf_line(N), lined%wood_line(N))     ! reset_plant_energy_env sizes them in the model
      call set_tissue_lines(lined, veg_surface, N, 298.0_wp)
      call check_true('dry tissues are on their lines', all(lined%leaf_line([1, 2, 3, 4, 6])%on)                      &
                      .and. all(lined%wood_line([1, 2, 3, 4, 6])%on))
      call check_true('a wetted cohort and wood with ice to melt are not',                                          &
                      .not. (lined%leaf_line(5)%on .or. lined%wood_line(5)%on .or. lined%wood_line(7)%on))
      worst_t = 0.0_wp
      worst_f = 0.0_wp
      worst_m = 0.0_wp
      past_edge = .false.
      do k = -4_ik, 4_ik
         t_cas = 298.0_wp + 2.0_wp * real(k, wp)
         call at_canopy_air(env, veg_surface, t_cas, tl, tw, ll, lw, tr, fl, fw, h, qw, transp, fe, rnet)
         call at_canopy_air(lined, veg_surface, t_cas, tl_b, tw_b, ll_b, lw_b, tr_b, fl_b, fw_b, h_b, qw_b, transp_b,   &
                            fe_b, rnet_b)
         worst_t = max(worst_t, maxval(abs(tl_b - tl)), maxval(abs(tw_b - tw)))
         worst_f = max(worst_f, abs(h_b - h), abs(qw_b - qw), abs(rnet_b - rnet), maxval(abs(ll_b - ll)),            &
                       maxval(abs(lw_b - lw)))
         worst_m = max(worst_m, maxval(abs(tr_b - tr)), maxval(abs(fl_b - fl)), maxval(abs(fw_b - fw)),              &
                       abs(transp_b - transp), abs(fe_b - fe))
         past_edge = past_edge .or. fl(6) < 0.0_wp
      end do
      call check_true('the cold leaf passes its dew edge within the sweep', past_edge)
      call check_true('the lines give the balance''s temperatures to round-off', worst_t < 1.0e-9_wp, worst_t)
      call check_true('and its heat fluxes', worst_f < 1.0e-9_wp, worst_f)
      call check_true('and its water fluxes', worst_m < 1.0e-15_wp, worst_m)
   end subroutine test_tissue_lines

   !--- canopy_tissue_energy at canopy-air temperature t_cas, the canopy air's humidity Q_CAS.
   subroutine at_canopy_air(e, veg_surface, t_cas, tl, tw, ll, lw, tr, fl, fw, h, qw, transp, fe, rnet)
      type(plant_energy_env_t), intent(in)  :: e
      type(canopy_water_out_t), intent(in)  :: veg_surface
      real(wp),                 intent(in)  :: t_cas
      real(wp),                 intent(out) :: tl(:), tw(:), ll(:), lw(:), tr(:), fl(:), fw(:), h, qw, transp, fe, rnet
      call canopy_tissue_energy(e, veg_surface, t_cas, Q_CAS, sat_specific_humidity(t_cas, P_AIR),                     &
                                sat_specific_humidity_temp_deriv(t_cas, P_AIR), sat_specific_humidity(t_cas, P_AIR, 0.0_wp), &
                                sat_specific_humidity_temp_deriv(t_cas, P_AIR, 0.0_wp), RHO_AIR, size(e%abs_sw, kind=ik), &
                                tl, tw, ll, lw, tr, fl, fw, h, qw, transp, fe, rnet)
   end subroutine at_canopy_air

   !---~---
   !   canopy_tissue_energy under the test canopy air. A test that gives no surface-water state has
   ! its surface water liquid at the tissues' start-of-step temperatures, with no plateau, and one
   ! that gives no phase has it liquid.
   !---~---
   subroutine run_canopy(env, veg_surface, tl, tw, tr, fl, fw, h, qw, transp, fe, rnet, lat_leaf, lat_wood)
      type(plant_energy_env_t), intent(in)  :: env
      type(canopy_water_out_t), intent(in)  :: veg_surface
      real(wp),                 intent(out) :: tl(:), tw(:), tr(:), fl(:), fw(:), h, qw, transp, fe, rnet
      real(wp), optional,       intent(out) :: lat_leaf(:), lat_wood(:)
      type(plant_energy_env_t) :: e
      real(wp) :: ll(size(env%abs_sw)), lw(size(env%abs_sw))
      e = env
      if (.not. allocated(e%leaf_surf_u0)) then
         e%leaf_surf_u0 = internal_energy_liquid(e%t_leaf0)
         e%wood_surf_u0 = internal_energy_liquid(e%t_wood0)
         allocate(e%leaf_melt_room(size(e%abs_sw)), e%leaf_freeze_room(size(e%abs_sw)), e%wood_melt_room(size(e%abs_sw)), &
                  e%wood_freeze_room(size(e%abs_sw)), source=0.0_wp)
      end if
      if (.not. allocated(e%leaf_surf_fliq0)) then
         allocate(e%leaf_surf_fliq0(size(e%abs_sw)), e%wood_surf_fliq0(size(e%abs_sw)), source=1.0_wp)
      end if
      tl = 0.0_wp
      tw = 0.0_wp
      tr = 0.0_wp
      fl = 0.0_wp
      fw = 0.0_wp
      call canopy_tissue_energy(e, veg_surface, T_CAS, Q_CAS, sat_specific_humidity(T_CAS, P_AIR),                      &
                                sat_specific_humidity_temp_deriv(T_CAS, P_AIR), sat_specific_humidity(T_CAS, P_AIR, 0.0_wp), &
                                sat_specific_humidity_temp_deriv(T_CAS, P_AIR, 0.0_wp), RHO_AIR, size(e%abs_sw, kind=ik), &
                                tl, tw, ll, lw, tr, fl, fw, h, qw, transp, fe, rnet)
      if (present(lat_leaf)) lat_leaf = ll
      if (present(lat_wood)) lat_wood = lw
   end subroutine run_canopy

end program test_plant_energy
