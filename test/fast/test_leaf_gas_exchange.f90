! SPDX-License-Identifier: Apache-2.0
!---~---
!   test_leaf_gas_exchange -- one leaf's gas exchange (ed_leaf_gas_exchange;
! docs/science/leaf_gas_exchange.md), on the in-code config fixture's leaf table.
!   1. C3 DEMAND (assimilation_demand_c3, eq. (2)): a hand-computed Ac, Aj and Ap, and
!      the co-limitation curvatures' cost against the sharp minimum.
!   2. REGIMES (assimilation_demand_c3): Rubisco, RuBP and product limitation where each
!      should bind.
!   3. THE SOLVE (solve_leaf_gas_exchange, §5): a midday C3 leaf converges inside its
!      bounds, and its gs is the Medlyn law's at the solution.
!   4. STOMATAL MODELS (§3): Leuning, Medlyn and Katul converge, and gs falls with VPD.
!   5. C4 (Collatz, §2): it draws Ci lower than C3; its PEP limb rises with temperature;
!      transpiration crosses gs and gb in series.
!   6. WATER STRESS (§4, eqs. (9)-(10)): the fast limb on the leaf potential and the slow
!      limb on the predawn potential, for every stomatal model; under Katul, every solve,
!      open or pinned at g0, lies on the CO2 diffusion line (eq. (1)); Katul behind a
!      thin boundary layer and at the dew point.
!   7. LIGHT: the night branch at PAR = 0, and a monotone light response.
!   8. O2 (eq. (3)): oxygen reaches Gamma* as well as the Michaelis term.
!   9. PRESSURE (rubisco_kinetics, eq. (3)): Gamma* as a mole fraction does not depend on
!      pressure; Kc and Ko are partial pressures. The CO2 and O2 are mole fractions of dry
!      air, so Kc and Ko are over the dry air's pressure P - e: with no vapour that is P;
!      Kc (P - e) is the Arrhenius partial pressure; Ac at a fixed Ci falls by the factor
!      the partial pressures give while Aj does not move; and a whole solve's carbon, C3
!      or C4, sees the pressure only through P - e.
!  10. A COHORT'S LEAF PAR (cohort_leaf_par): its absorbed PAR per unit of its own leaf
!      area, the same for a thin cohort as a thick one, none for a leafless one.
!  11. A LEAF WITHOUT STOMATA (§3.4), a moss's: its conductance is g0 under every stomatal
!      model, by day and at night, and its CO2 lies on the diffusion line through g0.
!  12. THE LEAF-SURFACE DEFICIT (§3, eq. (5a)): with the boundary layer on, every stomatal law reads
!      D_s = D gb / (gs + gb): a very thin layer recovers the air's deficit, D_s < D for a transpiring
!      leaf, the stomatal and boundary-layer water fluxes agree, and the explicit laws' gs is the
!      law's value at D_s; with it off D_s = D.
!  15. THE BATCH COUNTS THE LEAVES THAT MEET A FLOOR OR LEAVE THE Ci SOLVE UNCONVERGED
!      (leaf_gas_exchange_batch): of a lit leaf and a dark one, one sits at g0, and both converge.
!  16. THE BATCH IS THE SCALAR KERNEL: leaf by leaf, leaf_gas_exchange_batch gives bit for bit
!      what solve_leaf_gas_exchange gives that leaf alone, over light, deficit, potential and
!      capacity; its work counts are the leaves', their Ci residuals and the dark leaves' skips.
! The temperature responses are test_therm_lib's.
!---~---
program test_leaf_gas_exchange
   use ed_kinds,                only : wp, ik
   use ed_constants,            only : t_kelvin
   use ed_config,               only : ed_config_t, derive_parameters
   use ed_pft_derive,           only : pft_leaf_psi_tlp, pft_stomata_psi_onset, pft_wstress_psi_open,  &
                                       pft_wstress_psi_close
   use ed_pft_params,           only : HYD_UNSET, leaf_photo_pft_t
   use ed_leaf_params,          only : SM_LEUNING, SM_MEDLYN, SM_KATUL, COLIM_MIN, COLIM_QUADRATIC
   use ed_leaf_gas_exchange,    only : assimilation_demand_c3, rubisco_kinetics, stomata_gs_medlyn,          &
                                       solve_leaf_gas_exchange, leaf_env_t, leaf_out_t, LIM_NONE,         &
                                       LIM_RUBISCO, LIM_RUBP, LIM_C4_PEP, cohort_leaf_par,       &
                                       leaf_surface_deficit, stomata_gs_leuning, leaf_gas_exchange_batch,   &
                                       leaf_params_at_capacity
   use ed_numerics_diagnostics, only : solver_counts_t, SC_LEAF_SOLVE, SC_LEAF_CI_RESIDUAL, SC_LEAF_CLOSED_SKIP
   use ed_therm_lib,            only : arrhenius_scale, dry_air_pressure, vpd_to_vapor_pressure
   use ed_test_support,         only : banner, build_test_config, check, check_close
   implicit none

   type(ed_config_t)   :: cfg
   type(leaf_env_t)    :: env
   type(leaf_out_t)   :: flux, flux2
   real(wp) :: a_gross, ac, aj, ap, an0, an1, an2, prev
   real(wp) :: psi_tlp, jump, gs_top
   integer(ik) :: i, j, n_pinned
   integer(ik), dimension(3) :: sms = [ SM_LEUNING, SM_MEDLYN, SM_KATUL ]

   call banner('leaf gas exchange (photosynthesis + stomata)')
   cfg = build_test_config()

   !---~---
   !   1. C3 demand: hand-computed Ac/Aj known-answer (vcmax=100, j=120, ci=300, gstar=40,
   ! kc=400, ko=275000, o2=210000, tpu=15). Ac=100*260/(300+400*(1+210000/275000))
   ! = 25.8593; Aj=120*260/(4*300+8*40)=20.5263; Ap=3*15=45.
   !---~---
   call assimilation_demand_c3(300.0_wp, 100.0_wp, 120.0_wp, 15.0_wp, 40.0_wp, 400.0_wp, 275000.0_wp, &
                        210000.0_wp, COLIM_MIN, 0.98_wp, 0.95_wp, a_gross, ac, aj, ap)
   call check_close(ac, 25.85930_wp, 1.0e-4_wp, 'C3 Ac known-answer')
   call check_close(aj, 20.52632_wp, 1.0e-4_wp, 'C3 Aj known-answer')
   call check_close(ap, 45.0_wp,     1.0e-6_wp, 'C3 Ap known-answer')
   call check_close(a_gross, 20.52632_wp, 1.0e-4_wp, 'C3 min co-limitation picks Aj')

   !---~---
   !   1b. CO-LIMITATION strength. The two C3 smoothings must use the CO-LIMITATION
   ! curvatures, not theta_j (docs/science/leaf_gas_exchange.md §2). This is a REGIME
   ! assertion: at ambient CO2 Ac and Aj sit close together, so the smoothing penalty
   ! lands exactly where the model spends most of its time, and borrowing theta_j = 0.85
   ! costs ~29 % of assimilation against the sharp min(Ac,Aj,Ap). Measured here at PFT-1
   ! kinetics, Ci = 280, saturating light.
   !---~---
   block
      real(wp) :: a_min, a_new, a_old
      real(wp), parameter :: CI = 280.0_wp, VC = 60.0_wp, JR = 108.0_wp, TP = 15.0_wp
      real(wp), parameter :: GS = 42.75_wp, KC = 404.9_wp, KO = 278400.0_wp, O2 = 209000.0_wp
      call assimilation_demand_c3(CI, VC, JR, TP, GS, KC, KO, O2, COLIM_MIN,                     &
                           0.98_wp, 0.95_wp, a_min, ac, aj, ap)
      !--- The shipped curvatures.
      call assimilation_demand_c3(CI, VC, JR, TP, GS, KC, KO, O2, COLIM_QUADRATIC,               &
                           0.98_wp, 0.95_wp, a_new, ac, aj, ap)
      !--- What borrowing theta_j would do: the size of the error it makes.
      call assimilation_demand_c3(CI, VC, JR, TP, GS, KC, KO, O2, COLIM_QUADRATIC,               &
                           0.85_wp, 0.85_wp, a_old, ac, aj, ap)
      call check(a_old < 0.80_wp * a_min,                                                        &
                 'theta_j = 0.85 as a co-limitation curvature must cost > 20 % vs min()')
      call check(a_new > 0.88_wp * a_min,                                                        &
                 'co-limitation curvatures must keep the smoothed rate within 12 % of min()')
      call check(a_new < a_min,                                                                  &
                 'smoothing must still sit below the sharp min(), not above it')
      print '(a,3(f8.4,a))', '   [co-limitation] min(Ac,Aj,Ap) = ', a_min, ' | theta_*_c3 = ', a_new,     &
            ' | theta_j borrowed = ', a_old, ''
   end block

   !--- 2. C3 limitation regimes (raw demand, COLIM_MIN).
   !--- High light, low Ci -> Rubisco-limited.
   call assimilation_demand_c3(120.0_wp, 60.0_wp, 104.0_wp, 10.0_wp, 42.0_wp, 400.0_wp, 275000.0_wp,  &
                        209000.0_wp, COLIM_MIN, 0.98_wp, 0.95_wp, a_gross, ac, aj, ap)
   call check(ac < aj .and. ac < ap, 'low Ci, high light should be Rubisco-limited')
   !--- High Ci, low light (small J) -> RuBP/light-limited.
   call assimilation_demand_c3(300.0_wp, 60.0_wp, 20.0_wp, 10.0_wp, 42.0_wp, 400.0_wp, 275000.0_wp,   &
                        209000.0_wp, COLIM_MIN, 0.98_wp, 0.95_wp, a_gross, ac, aj, ap)
   call check(aj < ac .and. aj < ap, 'high Ci, low light should be RuBP-limited')
   !--- High Ci, high light, low TPU -> product-limited.
   call assimilation_demand_c3(600.0_wp, 60.0_wp, 104.0_wp, 2.0_wp, 42.0_wp, 400.0_wp, 275000.0_wp,   &
                        209000.0_wp, COLIM_MIN, 0.98_wp, 0.95_wp, a_gross, ac, aj, ap)
   call check(ap < ac .and. ap < aj, 'high Ci, low TPU should be product-limited')

   !--- 3. Full solve (PFT 1, C3, Medlyn default): convergence, bounds, the Medlyn law.
   env = std_env()
   call leaf_solve(env, 1_ik, flux)
   call check(flux%converged, 'C3 solve must converge')
   call check(flux%A_net > 0.0_wp, 'C3 net assimilation must be positive at midday')
   call check(flux%gs >= cfg%pft%stomatal_g0(1), 'gs must be at least the cuticular g0')
   call check(flux%ci > 0.0_wp .and. flux%ci < flux%cs, 'Ci must lie between 0 and Cs')
   call check(flux%limitation == LIM_RUBISCO .or. flux%limitation == LIM_RUBP,                 &
              'midday C3 leaf should be Rubisco- or RuBP-limited')
   !--- The converged gs reproduces the Medlyn law (root really solved the coupled system).
   call check_close(flux%gs, stomata_gs_medlyn(flux%A_net, flux%cs, env%vpd,                   &
                    cfg%pft%stomatal_g0(1), cfg%pft%stomatal_g1(1), cfg%leaf_physiology%vpd_min), 1.0e-4_wp, &
                    'back-computed gs must match the Medlyn model at the solution')

   !--- 4. All three stomatal models converge; gs decreases as VPD rises.
   do i = 1_ik, 3_ik
      cfg%leaf_physiology%stomatal_model = sms(i)
      call derive_parameters(cfg)
      env = std_env()
      env%vpd = 800.0_wp
      call leaf_solve(env, 1_ik, flux)
      env%vpd = 2500.0_wp
      call leaf_solve(env, 1_ik, flux2)
      call check(flux%converged .and. flux2%converged, 'each stomatal model must converge')
      call check(flux%gs >= cfg%pft%stomatal_g0(1) .and. flux%A_net > 0.0_wp,                  &
                 'each stomatal model must give a positive, open-stomata solution')
      call check(flux2%gs < flux%gs, 'gs must decrease as VPD increases')
   end do
   cfg%leaf_physiology%stomatal_model = SM_MEDLYN
   call derive_parameters(cfg)

   !--- 5. C3 vs C4 contrast (PFT 1 vs PFT 3): C4 runs and draws Ci lower (concentrating).
   env = std_env()
   call leaf_solve(env, 1_ik, flux)    ! C3
   call leaf_solve(env, 3_ik, flux2)   ! C4
   call check(flux2%converged .and. flux2%A_net > 0.0_wp, 'C4 leaf must converge and assimilate')
   call check(flux2%limitation == LIM_RUBISCO .or. flux2%limitation == LIM_RUBP .or.           &
              flux2%limitation == LIM_C4_PEP, 'C4 limitation flag must be a C4-valid regime')
   call check(flux2%ci / flux2%cs < flux%ci / flux%cs, 'C4 should operate at a lower Ci/Cs than C3')

   !---~---
   !   5b. C4 kp temperature response: at a CO2/PEP-limiting Ci the PEP-limited gross rate
   ! must RISE with leaf temperature, which it cannot with kp held at its 25 degC value.
   !---~---
   block
      real(wp) :: a_cold, a_warm
      env = std_env()
      env%ca = 40.0_wp                                       ! very low CO2 -> C4 PEP-limited
      env%leaf_temp = t_kelvin + 18.0_wp
      call leaf_solve(env, 3_ik, flux)           ! C4 (PFT 3), cold
      a_cold = flux%A_gross
      env%leaf_temp = t_kelvin + 34.0_wp
      call leaf_solve(env, 3_ik, flux2)          ! C4 (PFT 3), warm
      a_warm = flux2%A_gross
      call check(flux%converged .and. flux2%converged, 'C4 low-CO2 solve must converge at both temperatures')
      call check(flux%limitation == LIM_C4_PEP, 'low-CO2 C4 leaf should be PEP-limited (isolates kp)')
      call check(a_warm > a_cold, 'C4 PEP-limited gross assimilation must rise with temperature (kp now temp-scaled)')
   end block

   !---~---
   !   5c. Transpiration puts stomata gs and the boundary layer gb in SERIES when use_boundary_layer is on
   ! (gs alone would overestimate the water flux).
   !---~---
   block
      real(wp) :: e_series
      cfg%leaf_physiology%use_boundary_layer = .true.
      call derive_parameters(cfg)
      env = std_env()
      env%gb = 0.6_wp                                        ! finite water-vapour boundary conductance [mol/m2/s]
      call leaf_solve(env, 1_ik, flux)
      e_series = flux%gs * env%gb / (flux%gs + env%gb) * env%vpd / env%pressure
      call check_close(flux%transpiration, e_series, 1.0e-9_wp, 'transpiration uses the gs-gb series conductance')
      call check(flux%transpiration < flux%gs * env%vpd / env%pressure,                            &
                 'series transpiration is below the gs-only value (gb resistance applied)')
      cfg%leaf_physiology%use_boundary_layer = .false.
      call derive_parameters(cfg)
   end block

   !---~---
   !   6-. The fast limb is idle while the leaf holds turgor: psi_leaf above the turgor-loss
   ! point is inert.
   !---~---
   psi_tlp = pft_leaf_psi_tlp(cfg%pft, 1_ik)
   env = std_env()
   env%psi_leaf =  0.0_wp
   call leaf_solve(env, 1_ik, flux)
   an0 = flux%A_net
   env%psi_leaf = 0.9_wp * psi_tlp
   call leaf_solve(env, 1_ik, flux)
   an1 = flux%A_net
   call check_close(an1, an0, 1.0e-12_wp, 'psi_leaf above the turgor-loss point is inert')

   !---~---
   !   6. Water stress (PFT 1, Medlyn): A_net falls monotonically as the leaf wilts past its
   ! turgor-loss point, to -Rd once the fast limb has shut the biochemistry.
   !---~---
   env = std_env()
   env%psi_leaf =  0.0_wp
   call leaf_solve(env, 1_ik, flux)
   an0 = flux%A_net
   env%psi_leaf = 1.5_wp * psi_tlp
   call leaf_solve(env, 1_ik, flux)
   an1 = flux%A_net
   env%psi_leaf = 2.5_wp * psi_tlp
   call leaf_solve(env, 1_ik, flux)
   an2 = flux%A_net
   call check(an0 > an1 .and. an1 > an2, 'A_net must decrease as the leaf dries')
   call check_close(an2, -flux%rd, 1.0e-6_wp, 'fully stressed C3 leaf nets -Rd (beta_nonstomata = 0)')

   !---~---
   !   6a. The fast limb on a C4 leaf (PFT 3): it scales Vcmax, the light slope and kp, so a
   ! light-limited leaf at beta_nonstomata = 0.5 keeps about half its gross rate.
   !---~---
   block
      real(wp) :: psi_tlp_c4, ag_wet
      psi_tlp_c4 = pft_leaf_psi_tlp(cfg%pft, 3_ik)
      env = std_env()
      env%par = 200.0_wp
      call leaf_solve(env, 3_ik, flux)
      ag_wet = flux%A_gross
      env%psi_leaf = 1.5_wp * psi_tlp_c4
      call leaf_solve(env, 3_ik, flux)
      call check_close(flux%beta_nonstomata, 0.5_wp, 1.0e-12_wp, 'C4 fast limb: 0.5 half way')
      call check(abs(flux%A_gross / ag_wet - 0.5_wp) < 0.05_wp,                                        &
                 'a light-limited C4 leaf at beta_nonstomata 0.5 keeps about half its gross rate')
   end block

   !--- 6b. Katul under full water stress must CLOSE (g0 fallback), not return an open flux.
   cfg%leaf_physiology%stomatal_model = SM_KATUL
   call derive_parameters(cfg)
   env = std_env()
   env%psi_leaf =  0.0_wp
   call leaf_solve(env, 1_ik, flux)
   an0 = flux%A_net
   env%psi_leaf = -5.0_wp
   call leaf_solve(env, 1_ik, flux2)
   call check(flux2%converged, 'Katul full-stress solve must converge via the g0 fallback')
   call check(flux2%A_net < an0, 'Katul full water stress must reduce assimilation')
   call check_close(flux2%gs, cfg%pft%stomatal_g0(1), 1.0e-2_wp, 'Katul full-stress leaf must close to ~g0')

   !---~---
   !   6c. Under water stress the Katul optimum can fall below the cuticular floor g0; the solve
   ! then finds Ci again with gs pinned at g0, so A, gs and Ci stay on the CO2 diffusion line
   ! A_net = gs (Cs - Ci) / 1.6 (docs/science/leaf_gas_exchange.md eq. (1)). An open solve is on
   ! it by construction, its gs being back-computed from it; a pinned solve with the leaf still
   ! assimilating is on it only through that second solve, to the Ci solve's tolerance. The
   ! sweep, fine enough to reach the pinned case, must find every solve within 0.1 umol/mol of
   ! Ci of the line.
   !---~---
   n_pinned = 0_ik
   do i = 0_ik, 2000_ik
      env = std_env()
      env%psi_leaf = -0.002_wp * real(i, wp)                                ! 0 .. -4 MPa
      call leaf_solve(env, 1_ik, flux)
      call check(flux%converged, 'Katul stress sweep must converge')
      if (flux%gs <= cfg%pft%stomatal_g0(1) * (1.0_wp + 1.0e-6_wp) .and. flux%A_net > 0.0_wp)               &
         n_pinned = n_pinned + 1_ik
      call check(abs(flux%gs * (flux%cs - flux%ci) / 1.6_wp - flux%A_net) <= 0.1_wp * flux%gs / 1.6_wp,    &
                 'Katul: every solve, open or pinned at g0, lies on the CO2 diffusion line')
   end do
   print '(a,i0)', '   [Katul] solves pinned at g0 with the leaf assimilating: ', n_pinned
   call check(n_pinned > 0_ik, 'the Katul stress sweep reaches the g0-pinned solve with the leaf assimilating')

   !---~---
   !   6c2. Katul behind a thin boundary layer and at the dew point. With gb = 0.2 mol/m2/s the
   ! bracket ends where Ci = Cs, so a lit leaf keeps an open solve instead
   ! of the cuticular fallback; at VPD = 0 the conductance is the floored VPD's, as at 1 Pa.
   !---~---
   block
      logical  :: bl_saved
      real(wp) :: gs_dew
      bl_saved = cfg%leaf_physiology%use_boundary_layer
      cfg%leaf_physiology%use_boundary_layer = .true.
      call derive_parameters(cfg)
      env = std_env()
      env%gb = 0.2_wp
      call leaf_solve(env, 1_ik, flux)
      call check(flux%converged .and. flux%gs > 2.0_wp * cfg%pft%stomatal_g0(1),                        &
                 'Katul behind a thin boundary layer keeps its stomata open')
      cfg%leaf_physiology%use_boundary_layer = bl_saved
      call derive_parameters(cfg)
      env = std_env()
      env%vpd = 0.0_wp
      call leaf_solve(env, 1_ik, flux)
      gs_dew = flux%gs
      env%vpd = 1.0_wp
      call leaf_solve(env, 1_ik, flux)
      call check(flux%A_net > 0.0_wp .and. gs_dew > 2.0_wp * cfg%pft%stomatal_g0(1),                    &
                 'Katul at the dew point keeps its stomata open')
      call check_close(gs_dew, flux%gs, 1.0e-12_wp, 'Katul gs is continuous at the dew point')
   end block
   cfg%leaf_physiology%stomatal_model = SM_MEDLYN
   call derive_parameters(cfg)

   !---~---
   !   6d. Stomatal-limb stress (Sabot beta_stomata via psi): with psi_leaf = 0 the fast limb
   ! is idle, so a drop in the predawn potential must close stomata (gs falls) through g1.
   !---~---
   env = std_env()
   env%psi_leaf = 0.0_wp
   env%psi =  0.0_wp
   call leaf_solve(env, 1_ik, flux)
   an0 = flux%gs
   env%psi = -1.0_wp
   call leaf_solve(env, 1_ik, flux)
   an1 = flux%gs
   env%psi = -3.0_wp
   call leaf_solve(env, 1_ik, flux2)
   an2 = flux2%gs
   call check(flux2%converged, 'stomatal-limb (psi) solve must converge')
   call check(an0 > an1 .and. an1 > an2, 'gs must fall as soil water potential drops (beta_stomata on g1)')

   !---~---
   !   6e. The fast limb (beta_nonstomata) on the leaf's current potential: 1 down to the
   ! turgor-loss point, falling linearly to 0 at twice it (the defaults; the PFT file may set
   ! wstress_psi_open/_close). Every stomatal model ties gs to A, so as the leaf wilts gs falls
   ! continuously to the cuticular g0, and a wilted leaf nets -Rd by day.
   !---~---
   call check_close(pft_wstress_psi_open(cfg%pft, 1_ik),  psi_tlp,          1.0e-14_wp,                 &
                    'fast limb starts at the turgor-loss point')
   call check_close(pft_wstress_psi_close(cfg%pft, 1_ik), 2.0_wp * psi_tlp, 1.0e-14_wp,                 &
                    'fast limb completes at twice the turgor-loss point')
   env = std_env()
   env%psi_leaf = 0.9_wp * psi_tlp
   call leaf_solve(env, 1_ik, flux)
   call check_close(flux%beta_nonstomata, 1.0_wp, 0.0_wp, 'fast limb: 1 while the leaf holds turgor')
   env%psi_leaf = 1.5_wp * psi_tlp
   call leaf_solve(env, 1_ik, flux)
   call check_close(flux%beta_nonstomata, 0.5_wp, 1.0e-12_wp, 'fast limb: 0.5 half way')
   env%psi_leaf = 2.0_wp * psi_tlp
   call leaf_solve(env, 1_ik, flux)
   call check_close(flux%beta_nonstomata, 0.0_wp, 0.0_wp, 'fast limb: 0 at twice the turgor-loss point')
   do j = 1_ik, size(sms)
      cfg%leaf_physiology%stomatal_model = sms(j)
      call derive_parameters(cfg)
      env = std_env()
      env%psi_leaf = psi_tlp
      call leaf_solve(env, 1_ik, flux)
      gs_top = flux%gs
      jump = 0.0_wp
      prev = huge(1.0_wp)
      do i = 0_ik, 280_ik
         env%psi_leaf = psi_tlp * (0.8_wp + 1.4_wp * real(i, wp) / 280.0_wp)
         call leaf_solve(env, 1_ik, flux)
         call check(flux%converged .and. flux%gs >= cfg%pft%stomatal_g0(1) * (1.0_wp - 1.0e-12_wp),   &
                    'fast-limb sweep: converged, gs >= g0')
         !---~---
         !   to the Ci solve's tolerance (1e-3 ppm): near the g0 floor Cs - Ci is ~30 ppm, so the
         ! back-computed gs carries ~1e-5 relative noise (Katul switches to its g0 pass there).
         !---~---
         if (i > 0_ik) call check(flux%gs <= prev * (1.0_wp + 1.0e-4_wp) + 1.0e-12_wp,            &
                                  'fast-limb sweep: gs never rises as the leaf dries')
         if (i > 0_ik) jump = max(jump, prev - flux%gs)
         prev = flux%gs
      end do
      call check(jump < 0.05_wp * gs_top, 'fast-limb sweep: no step larger than 5% of gs at the turgor-loss point')
      env%psi_leaf = 2.1_wp * psi_tlp
      call leaf_solve(env, 1_ik, flux)
      call check_close(flux%gs, cfg%pft%stomatal_g0(1), 1.0e-9_wp, 'wilted leaf by day: gs is the cuticular g0')
      call check_close(flux%A_gross, 0.0_wp, 1.0e-12_wp, 'wilted leaf by day: no photosynthesis')
      call check_close(flux%A_net, -flux%rd, 1.0e-12_wp, 'wilted leaf by day: the leaf respires')
   end do
   cfg%leaf_physiology%stomatal_model = SM_MEDLYN
   call derive_parameters(cfg)

   !---~---
   !   6f. The stomatal stress begins at an onset: half the turgor-loss point unless the PFT
   ! file sets stomata_psi_onset. Above it beta_stomata is 1, so the gravity head a tall tree
   ! has in wet soil does not close its stomata; below it beta = exp(sref*(psi - onset)).
   !---~---
   psi_tlp = pft_leaf_psi_tlp(cfg%pft, 1_ik)
   call check_close(pft_stomata_psi_onset(cfg%pft, 1_ik), 0.5_wp * psi_tlp, 1.0e-14_wp,                 &
                    'onset defaults to half the turgor-loss point')
   env = std_env()
   env%psi_leaf = 0.0_wp
   env%psi = 0.0_wp
   call leaf_solve(env, 1_ik, flux)
   gs_top = flux%gs
   env%psi = 0.99_wp * pft_stomata_psi_onset(cfg%pft, 1_ik)
   call leaf_solve(env, 1_ik, flux)
   call check(flux%beta_stomata == 1.0_wp .and. flux%gs == gs_top, 'onset: no stress just above it')
   env%psi = pft_stomata_psi_onset(cfg%pft, 1_ik) - 0.5_wp
   call leaf_solve(env, 1_ik, flux)
   call check_close(flux%beta_stomata, exp(-0.5_wp * cfg%pft%wstress_sref_stomata(1)), 1.0e-14_wp,     &
                    'onset: beta = exp(sref*(psi - onset)) below it')
   cfg%pft%stomata_psi_onset(1) = -0.3_wp
   call derive_parameters(cfg)
   call check_close(pft_stomata_psi_onset(cfg%pft, 1_ik), -0.3_wp, 0.0_wp, 'onset: a set value is used')
   env%psi = -0.5_wp
   call leaf_solve(env, 1_ik, flux)
   call check_close(flux%beta_stomata, exp(-0.2_wp * cfg%pft%wstress_sref_stomata(1)), 1.0e-14_wp,     &
                    'onset: a set value moves the threshold')
   cfg%pft%stomata_psi_onset(1) = HYD_UNSET
   call derive_parameters(cfg)

   !--- 7. PAR sweep: night/closed branch at PAR=0, monotone rise, no NaNs, all converge.
   env = std_env()
   env%par = 0.0_wp
   call leaf_solve(env, 1_ik, flux)
   call check(flux%limitation == LIM_NONE, 'PAR=0 must hit the closed/night branch')
   call check_close(flux%A_net, -flux%rd, 1.0e-6_wp, 'night A_net must equal -Rd')
   call check_close(flux%gs, cfg%pft%stomatal_g0(1), 1.0e-12_wp, 'night gs must be g0')
   prev = -1.0e30_wp
   do i = 0_ik, 20_ik
      env%par = 100.0_wp * real(i, wp)
      call leaf_solve(env, 1_ik, flux)
      call check(flux%converged, 'every PAR level must converge')
      call check(flux%A_net == flux%A_net, 'A_net must never be NaN')   ! NaN /= itself
      call check(flux%A_net >= prev - 1.0e-9_wp, 'A_net must rise monotonically with PAR')
      prev = flux%A_net
   end do

   !---~---
   !   8. O2 propagates to BOTH places oxygen enters the C3 demand.
   ! Gamma* = 0.5*O/S_(c/o) is proportional to the O2 partial pressure
   ! (docs/science/leaf_gas_exchange.md eq. (3)). If o2_mol_frac reached only the Michaelis
   ! term Kc(1+O/Ko), raising O2 would inhibit carboxylation while leaving the
   ! photorespiratory penalty on Aj untouched.
   !---~---
   env = std_env()
   cfg%leaf_physiology%o2_mol_frac = 0.209_wp
   call derive_parameters(cfg)
   call leaf_solve(env, 1_ik, flux)
   an0 = flux%A_net                                           ! the calibration point
   cfg%leaf_physiology%o2_mol_frac = 0.105_wp
   call derive_parameters(cfg)
   call leaf_solve(env, 1_ik, flux)
   an1 = flux%A_net                                           ! half O2
   cfg%leaf_physiology%o2_mol_frac = 0.350_wp
   call derive_parameters(cfg)
   call leaf_solve(env, 1_ik, flux2)
   an2 = flux2%A_net                                          ! paleo-high O2
   call check(flux%converged .and. flux2%converged, 'the O2 sweep must converge')
   !--- Less O2 => less photorespiration => MORE assimilation, and vice versa. Monotone in O2.
   call check(an1 > an0, 'halving O2 must RAISE A_net (less photorespiration)')
   call check(an2 < an0, 'raising O2 to 35% must LOWER A_net (more photorespiration)')
   !---~---
   !   The response must run through Gamma*, NOT just the Michaelis term. This is the assertion
   ! a frozen Gamma* fails, and the thresholds are set from measuring BOTH on this exact
   ! fixture rather than guessed:
   !
   !                   O2 = 10.5%      O2 = 35%
   !   with Gamma*(O2)   +22.0 %       -23.7 %
   !   frozen Gamma*      +8.2 %       -10.5 %   <- Kc(1+O/Ko) acting alone
   !
   !   A >5% gate would pass on BOTH; 15% separates them with room on either side.
   !---~---
   call check((an1 - an0) / abs(an0) > 0.15_wp,                                                  &
              'halving O2 must raise A_net > 15% -- the response runs through Gamma*, not just Kc')
   call check((an2 - an0) / abs(an0) < -0.15_wp,                                                 &
              'raising O2 to 35% must cut A_net > 15% -- likewise')
   cfg%leaf_physiology%o2_mol_frac = 0.209_wp                 ! back to the shipped default
   call derive_parameters(cfg)

   !---~---
   !   9. Gamma* as a mole fraction does not depend on pressure (docs/science/leaf_gas_exchange.md
   ! eq. (3)): it is proportional to the O2 partial pressure, which scales with pressure as
   ! the CO2 partial pressure does. At 25 C and 21 % O2 it is Bernacchi et al. (2001)'s
   ! 42.75 umol/mol at sea level and at 3000 m (70 kPa) alike. Kc and Ko are partial
   ! pressures, so as mole fractions they scale as 1/P (here the dry air's pressure).
   !---~---
   block
      type(leaf_photo_pft_t)   :: pp
      real(wp) :: kc_low, ko_low, gstar_low, o2_low, kc_high, ko_high, gstar_high, o2_high
      pp = cfg%pft%leaf_photo%pft(1)
      call rubisco_kinetics(pp, t_kelvin + 25.0_wp, 101325.0_wp, kc_low, ko_low, gstar_low, o2_low)
      call rubisco_kinetics(pp, t_kelvin + 25.0_wp, 70000.0_wp, kc_high, ko_high, gstar_high, o2_high)
      call check(gstar_high == gstar_low, 'Gamma* in umol/mol does not depend on pressure')
      call check_close(gstar_low, 42.75_wp, 1.0e-12_wp, 'Gamma* at 25 C and 21 % O2 is 42.75 umol/mol')
      call check(o2_high == o2_low, 'O2 in umol/mol does not depend on pressure')
      call check_close(kc_high * 70000.0_wp, kc_low * 101325.0_wp, 1.0e-12_wp, 'Kc is a partial pressure')
      call check_close(ko_high * 70000.0_wp, ko_low * 101325.0_wp, 1.0e-12_wp, 'Ko is a partial pressure')
      !--- The same Gamma* at 35 C, where the Arrhenius factor is not 1.
      call rubisco_kinetics(pp, t_kelvin + 35.0_wp, 101325.0_wp, kc_low, ko_low, gstar_low, o2_low)
      call rubisco_kinetics(pp, t_kelvin + 35.0_wp, 70000.0_wp, kc_high, ko_high, gstar_high, o2_high)
      call check(gstar_high == gstar_low, 'Gamma* in umol/mol does not depend on pressure at 35 C')
   end block

   !---~---
   !   9b. The dry-air basis (docs/science/leaf_gas_exchange.md eq. (3)). The canopy air's CO2 and
   ! the O2 are mole fractions of dry air, so Kc and Ko are their partial pressures over the dry
   ! air's pressure P - e, in humid lowland air at 30 C (P = 100 kPa, e = 3 kPa) as at no vapour,
   ! where it is P. At a fixed Ci the Rubisco-limited rate then falls by (Ci + K0)/(Ci + Ke),
   ! with K = Kc (1 + O/Ko) built from the partial pressures, K_pp = Kc_pp (1 + x_O2 (P - e)/Ko_pp),
   ! over P - e; Gamma*, and with it the light-limited rate, does not move. A whole solve sees
   ! the pressure only through P - e in its carbon: (P + e, e) gives the A of (P, 0), for a
   ! Rubisco-limited C3 leaf and a PEP-limited C4 one, whose PEP slope follows the CO2 partial
   ! pressure; at a fixed P, vapour lowers both.
   !---~---
   block
      type(leaf_photo_pft_t) :: pp
      real(wp), parameter :: P_AIR = 1.0e5_wp, E_AIR = 3000.0_wp, CI_FIX = 280.0_wp, JRATE = 150.0_wp
      real(wp) :: t30, kc_pa, ko_pa, kc0, ko0, gs0, o20, kc1, ko1, gs1, o21, k0_ppm, k1_ppm
      real(wp) :: ag0, ac0, aj0, ap0, ag1, ac1, aj1, ap1, a_base
      integer(ik) :: ipft
      pp = cfg%pft%leaf_photo%pft(1)
      t30 = t_kelvin + 30.0_wp
      kc_pa = arrhenius_scale(pp%kc25, pp%ea_kc, t30)                      ! [Pa] partial pressures
      ko_pa = arrhenius_scale(pp%ko25, pp%ea_ko, t30)
      call rubisco_kinetics(pp, t30, dry_air_pressure(P_AIR, 0.0_wp), kc0, ko0, gs0, o20)
      call rubisco_kinetics(pp, t30, dry_air_pressure(P_AIR, E_AIR), kc1, ko1, gs1, o21)
      call check_close(kc0, kc_pa / P_AIR * 1.0e6_wp, 1.0e-14_wp, 'no vapour: Kc is over the total pressure')
      call check_close(ko0, ko_pa / P_AIR * 1.0e6_wp, 1.0e-14_wp, 'no vapour: Ko is over the total pressure')
      call check_close(kc1 * (P_AIR - E_AIR) * 1.0e-6_wp, kc_pa, 1.0e-13_wp, 'Kc (P - e) is the Arrhenius partial pressure')
      call check_close(ko1 * (P_AIR - E_AIR) * 1.0e-6_wp, ko_pa, 1.0e-13_wp, 'Ko (P - e) is the Arrhenius partial pressure')
      call check(gs1 == gs0 .and. o21 == o20, 'Gamma* and O2 as mole fractions do not depend on the vapour')
      !--- K from the partial pressures alone, then the Rubisco-limited rate at a fixed Ci.
      k0_ppm = kc_pa * (1.0_wp + pp%o2_mol_frac * P_AIR / ko_pa) / P_AIR * 1.0e6_wp
      k1_ppm = kc_pa * (1.0_wp + pp%o2_mol_frac * (P_AIR - E_AIR) / ko_pa) / (P_AIR - E_AIR) * 1.0e6_wp
      call assimilation_demand_c3(CI_FIX, 60.0_wp, JRATE, 15.0_wp, gs0, kc0, ko0, o20, COLIM_MIN,       &
                                  0.98_wp, 0.95_wp, ag0, ac0, aj0, ap0)
      call assimilation_demand_c3(CI_FIX, 60.0_wp, JRATE, 15.0_wp, gs1, kc1, ko1, o21, COLIM_MIN,       &
                                  0.98_wp, 0.95_wp, ag1, ac1, aj1, ap1)
      call check_close(ac1 / ac0, (CI_FIX + k0_ppm) / (CI_FIX + k1_ppm), 1.0e-12_wp,                    &
                       'vapour lowers Ac at a fixed Ci by (Ci + K0)/(Ci + Ke), K from the partial pressures')
      call check(ac1 < 0.99_wp * ac0 .and. ac1 > 0.98_wp * ac0,                                       &
                 'e/P = 3 % lowers Ac at Ci = 280 and 30 C by 1-2 %')
      call check(aj1 == aj0 .and. ap1 == ap0, 'the light- and TPU-limited rates do not depend on the vapour')
      print '(a,f8.4,a)', '   [dry air] Ac with e/P = 3 % over Ac with none: ', ac1 / ac0, ''
      !--- The whole solve: a Rubisco-limited C3 leaf (low CO2, full light) and a PEP-limited C4 leaf.
      do ipft = 1_ik, 3_ik, 2_ik
         env = std_env()
         env%ca = merge(150.0_wp, 40.0_wp, ipft == 1_ik)
         env%pressure = P_AIR
         env%vapor_pressure = 0.0_wp
         call leaf_solve(env, ipft, flux)
         a_base = flux%A_gross
         call check(flux%limitation == merge(LIM_RUBISCO, LIM_C4_PEP, ipft == 1_ik),                  &
                    'dry air: the C3 leaf is Rubisco-limited, the C4 leaf PEP-limited')
         env%pressure = P_AIR + E_AIR
         env%vapor_pressure = E_AIR
         call leaf_solve(env, ipft, flux2)
         call check_close(flux2%A_gross, a_base, 1.0e-14_wp,                                          &
                          'the leaf''s carbon sees the pressure only through P - e: (P + e, e) is (P, 0)')
         env%pressure = P_AIR
         call leaf_solve(env, ipft, flux2)
         call check(flux2%converged .and. flux2%A_gross < a_base, 'at a fixed P, vapour lowers A_gross')
      end do
   end block

   !---~---
   !   10. A cohort's leaf PAR is its absorbed PAR per unit of its own leaf area: a thin cohort's
   ! leaves see the same light as a thick one's when each absorbs in proportion to its leaf
   ! area, and a leafless cohort sees none. 5 W/m2 absorbed by LAI 0.05 at 4.6 umol/J is
   ! 460 umol/m2 leaf/s.
   !---~---
   call check_close(cohort_leaf_par(5.0_wp, 0.05_wp, 4.6_wp), 460.0_wp, 1.0e-12_wp,                    &
                    'the leaf PAR of a thin cohort (LAI 0.05) is its own')
   call check_close(cohort_leaf_par(5.0_wp, 0.05_wp, 4.6_wp), cohort_leaf_par(50.0_wp, 0.5_wp, 4.6_wp), 1.0e-12_wp, &
                    'the leaf PAR does not depend on the cohort''s thickness')
   call check(cohort_leaf_par(0.0_wp, 0.0_wp, 4.6_wp) == 0.0_wp, 'a leafless cohort absorbs nothing and sees no PAR')

   !---~---
   !   11. A leaf without stomata, a moss's: PFT 1's leaf with stomata = .false. and a floor g0 of
   ! 0.05 mol/m2/s, at the midday environment and at night.
   !---~---
   block
      type(leaf_photo_pft_t) :: moss
      type(leaf_out_t)       :: dry, dark, by_model(3)
      type(leaf_env_t)       :: e
      real(wp), parameter    :: G0_MOSS = 0.05_wp
      moss = cfg%pft%leaf_photo%pft(1)
      moss%stomata        = .false.
      moss%g0             = G0_MOSS
      e = std_env()
      do j = 1_ik, 3_ik
         call solve_leaf_gas_exchange(e, moss, sms(j), cfg%pft%leaf_photo%temp_response_form,                     &
                                      cfg%pft%leaf_photo%colimitation, .false., by_model(j))
      end do
      call check(all(by_model%converged) .and. all(by_model%gs == G0_MOSS),                                  &
                 'no stomata: the conductance is g0 under Leuning, Medlyn and Katul')
      call check(all(by_model%A_net == by_model(1)%A_net), 'no stomata: the stomatal model does not reach the leaf')
      dry = by_model(2)
      call check(dry%A_net > 0.0_wp, 'no stomata: a lit moss leaf assimilates')
      call check_close(dry%ci, dry%cs - 1.6_wp * dry%A_net / G0_MOSS, 1.0e-4_wp,                             &
                       'no stomata: Ci lies on the diffusion line through g0')
      !--- At night, the respired CO2 leaves through the same path.
      e%par = 0.0_wp
      call solve_leaf_gas_exchange(e, moss, SM_MEDLYN, cfg%pft%leaf_photo%temp_response_form,                  &
                                   cfg%pft%leaf_photo%colimitation, .false., dark)
      call check(dark%A_net < 0.0_wp .and. dark%gs == G0_MOSS, 'a moss at night respires through g0')
      call check_close(dark%ci, dark%cs - 1.6_wp * dark%A_net / G0_MOSS, 1.0e-9_wp,                          &
                       'at night its CO2 lies on the same diffusion line')
   end block

   !---~---
   !   12. The leaf-surface deficit (eq. (5a)), for each stomatal law. The helper's limits first:
   ! no boundary layer or no conductance leaves D alone, and equal conductances halve it.
   !---~---
   call check_close(leaf_surface_deficit(1500.0_wp, 0.3_wp, 0.0_wp), 1500.0_wp, 0.0_wp, 'no boundary layer: D_s = D')
   call check_close(leaf_surface_deficit(1500.0_wp, 0.3_wp, 0.3_wp),  750.0_wp, 1.0e-12_wp, 'equal conductances: D_s = D/2')
   call check_close(leaf_surface_deficit(1500.0_wp, 0.0_wp, 0.3_wp), 1500.0_wp, 1.0e-12_wp, 'closed stomata: D_s = D')
   do i = 1_ik, 3_ik
      block
         real(wp)               :: e_stom, e_bl, gs_law, p_dry, kc, ko, gstar, o2
         type(leaf_photo_pft_t) :: lp
         cfg%leaf_physiology%stomatal_model = sms(i)
         cfg%leaf_physiology%use_boundary_layer = .false.
         call derive_parameters(cfg)
         env = std_env()
         call leaf_solve(env, 1_ik, flux2)                    ! the air's deficit, no boundary layer
         call check_close(flux2%vpd_surface, env%vpd, 0.0_wp, 'without a boundary layer the stomata see D')
         cfg%leaf_physiology%use_boundary_layer = .true.
         call derive_parameters(cfg)
         env%gb = 1.0e8_wp                                    ! a boundary layer that offers no resistance
         call leaf_solve(env, 1_ik, flux)
         call check_close(flux%gs, flux2%gs, 1.0e-4_wp, 'gb -> infinity recovers the air-deficit conductance')
         call check_close(flux%vpd_surface, env%vpd, 1.0e-6_wp, 'gb -> infinity: D_s -> D')
         env%gb = 0.4_wp
         call leaf_solve(env, 1_ik, flux)
         call check(flux%converged .and. flux%A_net > 0.0_wp, 'the surface-deficit solve converges')
         call check(flux%vpd_surface < env%vpd .and. flux%vpd_surface > 0.0_wp, 'D_s < D for a transpiring leaf')
         call check_close(flux%vpd_surface, env%vpd * env%gb / (flux%gs + env%gb), 1.0e-12_wp, 'D_s = D gb/(gs + gb)')
         !--- Flux continuity: the stomatal flux gs D_s and the boundary layer's gb (e_s - e_a) are the one flux.
         e_stom = flux%gs * flux%vpd_surface
         e_bl   = flux%transpiration * env%pressure
         call check_close(e_stom, e_bl, 1.0e-9_wp, 'stomatal and boundary-layer water fluxes agree')
         e_bl   = env%gb * (env%vpd - flux%vpd_surface)       ! gb (e_s - e_a) with e_s - e_a = D - D_s
         call check_close(e_stom, e_bl, 1.0e-9_wp, 'the boundary layer carries the stomatal flux')
         !--- The explicit laws' conductance is the law's value at D_s, at the solution's A and Cs.
         lp = cfg%pft%leaf_photo%pft(1)
         p_dry = dry_air_pressure(env%pressure, env%vapor_pressure)
         call rubisco_kinetics(lp, env%leaf_temp, p_dry, kc, ko, gstar, o2)
         if (sms(i) == SM_MEDLYN) then
            gs_law = stomata_gs_medlyn(flux%A_net, flux%cs, flux%vpd_surface, lp%g0, lp%g1, lp%vpd_min)
            call check_close(flux%gs, gs_law, 1.0e-4_wp, 'Medlyn gs is the law at D_s')
         else if (sms(i) == SM_LEUNING) then
            gs_law = stomata_gs_leuning(flux%A_net, flux%cs, gstar, flux%vpd_surface, lp%g0, lp%g1, lp%d0)
            call check_close(flux%gs, gs_law, 1.0e-4_wp, 'Leuning gs is the law at D_s')
         else
            call check_close(flux%gs * (flux%cs - flux%ci) / 1.6_wp, flux%A_net, 1.0e-6_wp,        &
                             'Katul on the CO2 diffusion line at D_s')
         end if
         cfg%leaf_physiology%use_boundary_layer = .false.
         call derive_parameters(cfg)
      end block
   end do
   cfg%leaf_physiology%stomatal_model = SM_MEDLYN
   call derive_parameters(cfg)

   !---~---
   !   14. THE SOLVE'S FLOORS ARE COUNTED (leaf_out_t%at_g0, vpd_floored). A lit leaf at a
   ! moderate deficit has its stomata above g0 and its deficit above the floor; in the dark it
   ! sits at g0; at a deficit below the floor the Medlyn law's is raised to it, and the Leuning law
   ! has no such floor.
   !---~---
   cfg%leaf_physiology%stomatal_model = SM_MEDLYN
   call derive_parameters(cfg)
   env = std_env()
   call leaf_solve(env, 1_ik, flux)
   call check(.not. flux%at_g0 .and. .not. flux%vpd_floored, 'a lit leaf at a moderate deficit meets no floor')
   env%par = 0.0_wp
   call leaf_solve(env, 1_ik, flux)
   call check(flux%at_g0, 'a leaf in the dark sits at the cuticular conductance')
   env = std_env()
   env%vpd = 1.0_wp
   env%vapor_pressure = vpd_to_vapor_pressure(env%leaf_temp, env%vpd)
   call leaf_solve(env, 1_ik, flux)
   call check(flux%vpd_floored, 'a deficit under vpd_min is raised to it')
   cfg%leaf_physiology%stomatal_model = SM_LEUNING
   call derive_parameters(cfg)
   call leaf_solve(env, 1_ik, flux)
   call check(.not. flux%vpd_floored, 'the Leuning law has no deficit floor')
   cfg%leaf_physiology%stomatal_model = SM_MEDLYN
   call derive_parameters(cfg)

   !---~---
   !   15. THE BATCH'S COUNTS: a lit leaf and a dark one, on the one table. The dark leaf is the one at g0;
   ! the Ci solve meets its tolerance in both.
   !---~---
   env = std_env()
   call batch_counts()

   !---~---
   !   16. THE BATCH IS THE SCALAR KERNEL: six leaves, lit and dark, dry and stressed, at two
   ! capacities, through the batch and one at a time.
   !---~---
   env = std_env()
   call batch_is_scalar()

   write(*,'(a)') '   PASS'

contains

   !--- A lit leaf and a dark one through the batch kernel: the counts of leaves at g0 and unconverged.
   subroutine batch_counts()
      real(wp)    :: par(2), tleaf(2), vpd(2), psil(2), gb(2), vc(2), rd25(2), ag(2), gs(2), rd(2), e_air
      integer(ik) :: pft(2), n_g0, n_floor, n_unconv
      par   = [1500.0_wp, 0.0_wp]
      tleaf = env%leaf_temp
      vpd   = env%vpd
      psil  = 0.0_wp
      gb    = 0.0_wp
      pft   = 1_ik
      vc    = cfg%pft%leaf_photo%pft(1)%vcmax25
      rd25  = cfg%pft%leaf_photo%pft(1)%rd25
      e_air = env%vapor_pressure
      call leaf_gas_exchange_batch(2_ik, par, tleaf, vpd, env%ca, env%pressure, e_air, psil, gb, cfg%pft%leaf_photo, &
                                   pft, vc, rd25, ag, gs, rd, n_at_g0=n_g0, n_vpd_floored=n_floor, n_unconverged=n_unconv)
      call check(n_g0 == 1_ik, 'the batch counts the dark leaf, and only it, at the cuticular conductance')
      call check(n_unconv == 0_ik, 'the batch counts no leaf whose Ci solve missed its tolerance')
   end subroutine batch_counts

   !--- Each leaf of a batch against the scalar solve of that leaf alone, bit for bit, and the batch's work counts.
   subroutine batch_is_scalar()
      integer(ik), parameter :: NL = 6_ik
      real(wp)    :: par(NL), tleaf(NL), vpd(NL), psil(NL), psid(NL), gb(NL), vc(NL), rd25(NL)
      real(wp)    :: ag(NL), gs(NL), rd(NL), ci(NL), e_air
      integer(ik) :: pft(NL), n_res, total_res, n_dark, k
      type(leaf_env_t)     :: one
      type(leaf_out_t)     :: alone
      type(solver_counts_t) :: counts
      logical     :: same
      par   = [1500.0_wp, 800.0_wp, 0.0_wp, 200.0_wp, 1500.0_wp, 0.0_wp]
      tleaf = env%leaf_temp + [0.0_wp, 3.0_wp, -2.0_wp, 1.0_wp, 6.0_wp, 0.0_wp]
      vpd   = [1000.0_wp, 2500.0_wp, 500.0_wp, 800.0_wp, 3500.0_wp, 1200.0_wp]
      psil  = [0.0_wp, -0.8_wp, -0.2_wp, -1.5_wp, -2.0_wp, 0.0_wp]
      psid  = [0.0_wp, -0.3_wp, -0.1_wp, -0.9_wp, -1.2_wp, 0.0_wp]
      gb    = 0.0_wp
      pft   = 1_ik
      vc    = cfg%pft%leaf_photo%pft(1)%vcmax25 * [1.0_wp, 0.6_wp, 1.0_wp, 1.3_wp, 0.8_wp, 0.5_wp]
      rd25  = cfg%pft%leaf_photo%pft(1)%rd25 * [1.0_wp, 0.6_wp, 1.0_wp, 1.3_wp, 0.8_wp, 0.5_wp]
      e_air = env%vapor_pressure
      call leaf_gas_exchange_batch(NL, par, tleaf, vpd, env%ca, env%pressure, e_air, psil, gb, cfg%pft%leaf_photo, &
                                   pft, vc, rd25, ag, gs, rd, psi=psid, ci=ci, counts=counts)
      same = .true.
      total_res = 0_ik
      n_dark = 0_ik
      do k = 1_ik, NL
         one = env
         one%par = par(k)
         one%leaf_temp = tleaf(k)
         one%vpd = vpd(k)
         one%vapor_pressure = e_air
         one%psi_leaf = psil(k)
         one%psi = psid(k)
         one%gb = gb(k)
         call solve_leaf_gas_exchange(one, leaf_params_at_capacity(cfg%pft%leaf_photo, pft(k), vc(k), rd25(k)),     &
                                      cfg%pft%leaf_photo%stomatal_model, cfg%pft%leaf_photo%temp_response_form,  &
                                      cfg%pft%leaf_photo%colimitation, cfg%pft%leaf_photo%use_boundary_layer,     &
                                      alone, n_res)
         same = same .and. ag(k) == alone%A_gross .and. gs(k) == alone%gs .and. rd(k) == alone%rd                 &
                     .and. ci(k) == alone%ci
         total_res = total_res + n_res
         if (n_res == 0_ik) n_dark = n_dark + 1_ik
      end do
      call check(same, 'the batch gives each leaf bit for bit what the scalar solve gives it alone')
      call check(counts%n(SC_LEAF_SOLVE) == NL, 'the batch counts each leaf it solves')
      call check(counts%n(SC_LEAF_CI_RESIDUAL) == total_res, 'the batch counts the Ci residuals its leaves took')
      call check(n_dark >= 2_ik .and. counts%n(SC_LEAF_CLOSED_SKIP) == n_dark,                                  &
                 'the batch counts the dark leaves, which skip the Ci solve')
   end subroutine batch_is_scalar

   !--- A representative midday tropical leaf environment.
   function std_env() result(e)
      type(leaf_env_t) :: e
      e%par = 1500.0_wp
      e%leaf_temp = t_kelvin + 25.0_wp
      e%vpd = 1500.0_wp
      e%ca = 400.0_wp
      e%pressure = 101325.0_wp
      e%vapor_pressure = vpd_to_vapor_pressure(e%leaf_temp, e%vpd)
      e%psi_leaf = 0.0_wp
      e%gb = 0.0_wp
      e%psi = 0.0_wp
   end function std_env

   !---~---
   !   One leaf's gas exchange for PFT ipft, as the fast loop solves it: the configuration's
   ! leaf table, which the test derives again after changing a key it reads.
   !---~---
   subroutine leaf_solve(e, ipft, f)
      type(leaf_env_t),  intent(in)  :: e
      integer(ik),       intent(in)  :: ipft
      type(leaf_out_t), intent(out) :: f
      associate (t => cfg%pft%leaf_photo)
         call solve_leaf_gas_exchange(e, t%pft(ipft), t%stomatal_model, t%temp_response_form, t%colimitation,  &
                                      t%use_boundary_layer, f)
      end associate
   end subroutine leaf_solve

end program test_leaf_gas_exchange
