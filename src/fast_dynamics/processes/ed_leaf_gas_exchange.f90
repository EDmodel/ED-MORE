! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_leaf_gas_exchange -- leaf photosynthesis, stomatal conductance and their coupling
! (docs/science/leaf_gas_exchange.md §1-§5): the FvCB C3 and Collatz C4 demand, the
! Leuning, Medlyn and Katul stomatal models, the two water-stress controls, and
! solve_leaf_gas_exchange, which solves the coupled A-gs-Ci system as one bracketed root
! in Ci. leaf_gas_exchange_batch solves it over n leaves; what the day fixes of them, each
! leaf's parameters and the constants of its rates, a caller that keeps it builds once
! (build_leaf_structure).
!---~---
module ed_leaf_gas_exchange
   use ed_kinds,           only : wp, ik
   use ed_numerics_diagnostics, only : solver_counts_t, tally, SC_LEAF_SOLVE, SC_LEAF_CI_RESIDUAL, SC_LEAF_CLOSED_SKIP
   use ed_constants,       only : p_std, tiny_num, gsw_2_gsc, gbw_2_gbc, mol_2_umol, t_ref_photo
   use ed_leaf_params,     only : COLIM_QUADRATIC, SM_LEUNING, SM_KATUL
   use ed_pft_params,      only : PATH_C4
   use ed_pft_params,  only : leaf_photo_pft_t, leaf_photo_table_t
   use ed_therm_lib,       only : temp_response_at, peaked_deactivation, low_temperature_limit, arrhenius_scale, &
                                  dry_air_pressure, TEMP_RESPONSE_PEAKED
   use ed_numerics,        only : quadratic_smaller_root, root_bracket_t, regula_falsi_point, illinois_narrow
   implicit none
   private

   !---~---
   !   The O2 mole fraction and the pressure gstar25 is stated at (Bernacchi et al. 2001).
   ! Gamma* scales with the O2 mole fraction and not with pressure
   ! (docs/science/leaf_gas_exchange.md eq. (3)).
   !---~---
   real(wp), parameter :: O2_REF_GSTAR = 0.209_wp   ! [mol/mol]
   real(wp), parameter :: P_REF_GSTAR  = 1.0e5_wp   ! [Pa]
   !---~---
   !   The constants of the C3 rate equations (docs/science/leaf_gas_exchange.md eq. (2)):
   ! Aj = J (Ci - Gamma*) / (E_CARBOXYLATION Ci + E_OXYGENATION Gamma*), the 4 and 8 of Farquhar et al.
   ! (1980); Ap = TPU_CO2 TPU; and I2 = PSII_LIGHT_SHARE phi_psii absorptance PAR. The page cites Farquhar
   ! et al. (1980) for the form of eq. (2); no source was found for the 3 of Ap or the 0.5 of I2 beyond it.
   !---~---
   real(wp), parameter :: E_CARBOXYLATION = 4.0_wp   ! [-]
   real(wp), parameter :: E_OXYGENATION   = 8.0_wp   ! [-]
   real(wp), parameter :: TPU_CO2         = 3.0_wp   ! [-]
   real(wp), parameter :: PSII_LIGHT_SHARE = 0.5_wp  ! [-]
   !---~---
   !   The finite-difference step in Ci of Katul's optimality condition: a share of Ci, and no
   ! less than a floor [umol/mol].
   !---~---
   real(wp), parameter :: KATUL_DCI_REL = 1.0e-3_wp   ! [-]
   real(wp), parameter :: KATUL_DCI_MIN = 1.0e-2_wp   ! [umol/mol]

   !--- The leaf's environment and fluxes, and the limitation flags.
   public :: leaf_env_t, leaf_out_t
   public :: LIM_NONE, LIM_RUBISCO, LIM_RUBP, LIM_PRODUCT, LIM_C4_PEP

   !--- Photosynthetic demand.
   public :: assimilation_demand_c3, assimilation_demand_c4, electron_transport_j

   !--- Stomatal conductance.
   public :: stomata_gs_leuning, stomata_gs_medlyn, leaf_surface_deficit

   !--- [-] The least beta katul_lambda takes, so that lambda stays finite. A numerical guard with no source.
   real(wp), parameter :: BETA_FLOOR   = 1.0e-4_wp

   !--- The coupled Ci solver.
   public :: solve_leaf_gas_exchange, rubisco_kinetics
   public :: leaf_gas_exchange_batch, leaf_params_at_capacity, cohort_leaf_par
   public :: leaf_day_t, leaf_structure_t, build_leaf_structure, leaf_day_of

   real(wp),    parameter :: CI_TOL_PPM = 1.0e-3_wp    ! [umol/mol] Ci convergence tolerance (~1e-4 Pa)
   real(wp),    parameter :: LO_EPS_PPM = 1.0e-3_wp    ! [umol/mol] offset of the lower bracket above Gamma*
   integer(ik), parameter :: MAX_ITER   = 100_ik       ! [-] most iterations of the Ci root search
   real(wp),    parameter :: GS_TOL     = 1.0e-10_wp   ! [mol H2O/m2 leaf/s] tolerance of the surface-deficit gs solve

   !--- Which stomatal conductance a pass of the Ci solve uses (solve_leaf_gas_exchange).
   integer(ik), parameter :: GS_FROM_MODEL = 1_ik      ! the configured stomatal model
   integer(ik), parameter :: GS_CUTICULAR  = 2_ik      ! the cuticular floor g0 (the fallback)
   integer(ik), parameter :: GS_OPEN       = 3_ik      ! stomata fully open, Ci = Cs (Katul's bracket)

   !--- Limitation-regime flag of the binding term at the solution.
   integer(ik), parameter :: LIM_NONE    = 0_ik     ! no positive net assimilation (night, or net A <= 0)
   integer(ik), parameter :: LIM_RUBISCO = 1_ik     ! Rubisco-limited (C3 Ac) / Vcmax-limited (C4)
   integer(ik), parameter :: LIM_RUBP    = 2_ik     ! RuBP / light-limited (Aj)
   integer(ik), parameter :: LIM_PRODUCT = 3_ik     ! triose-phosphate-use limited (C3 Ap)
   integer(ik), parameter :: LIM_C4_PEP  = 4_ik     ! C4 PEPcase CO2 limitation (Ap)

   !---~---
   !   One leaf's environment, taken as given: the solve does no radiation, energy balance or
   ! hydraulics.
   !---~---
   type :: leaf_env_t
      real(wp) :: par        ! [umol photon/m2 leaf/s] incident PAR (the solve applies the absorptance)
      real(wp) :: leaf_temp  ! [K]    leaf temperature
      real(wp) :: vpd        ! [Pa]   leaf-to-air vapour-pressure deficit
      real(wp) :: ca         ! [umol/mol] the surrounding (canopy-air) CO2 mole fraction in dry air
      real(wp) :: pressure   ! [Pa]   air pressure
      !---~---
      !   The air's vapour pressure. CO2 and O2 are mole fractions of the dry air, so their
      ! partial pressures are those fractions of pressure - vapor_pressure (eq. (3)).
      !---~---
      real(wp) :: vapor_pressure   ! [Pa]
      real(wp) :: psi_leaf   ! [MPa]  the leaf's current water potential (<= 0); drives beta_nonstomata
      real(wp) :: gb         ! [mol H2O/m2 leaf/s] boundary-layer conductance (<= 0: none, Cs = Ca)
      !---~---
      !   The supply-side potential that drives the slow stomatal control: the leaf's predawn
      ! (previous day's maximum) potential (docs/science/leaf_gas_exchange.md §4.2); 0, the
      ! default, is well-watered. It is named neutrally because it equals the soil's
      ! potential only in wet soil.
      !---~---
      real(wp) :: psi = 0.0_wp  ! [MPa] supply-side water potential driving beta_stomata (Sabot 2022)
   end type leaf_env_t

   !--- Leaf-level fluxes returned by the solver.
   type :: leaf_out_t
      real(wp)    :: A_net        ! [umol CO2/m2 leaf/s] net assimilation (A_gross - Rd)
      real(wp)    :: A_gross      ! [umol CO2/m2 leaf/s] gross assimilation
      real(wp)    :: gs           ! [mol H2O/m2 leaf/s]  stomatal conductance to water vapour
      real(wp)    :: ci           ! [umol/mol]      intercellular CO2 mole fraction
      real(wp)    :: cs           ! [umol/mol]      leaf-surface CO2 mole fraction (= ca if no BL)
      real(wp)    :: vpd_surface  ! [Pa]            the vapour deficit at the leaf surface the stomatal law read (= vpd if no BL)
      real(wp)    :: transpiration! [mol H2O/m2 leaf/s]  E = g VPD / pressure: g = gs, or gs and gb in series
      real(wp)    :: rd           ! [umol CO2/m2 leaf/s] leaf dark respiration at leaf temperature
      integer(ik) :: limitation   ! [-] LIM_* of the binding rate
      logical     :: converged    ! .true. if the Ci solve met its tolerance
      !---~---
      !   The two water-stress controls the solve applied, reported so an inert control shows
      ! in the output (env%psi left at 0 makes beta_stomata identically 1).
      !---~---
      real(wp)    :: beta_stomata    = 1.0_wp  ! [-] the slow, stomatal control, eq. (10) (1 = unstressed)
      real(wp)    :: beta_nonstomata = 1.0_wp  ! [-] the fast control, the psi_leaf ramp on the potential rates, eq. (9)
      !---~---
      !   Which of the solve's floors bound it, counted by the callers: the leaf's stomata sit at the
      ! cuticular conductance g0 (no net assimilation to drive them, or a law that falls below it), and
      ! the vapour deficit the stomatal law read was raised to its floor (the Medlyn and Katul laws').
      !---~---
      logical     :: at_g0       = .false.
      logical     :: vpd_floored = .false.
   end type leaf_out_t

   !---~---
   !   What one leaf's solve reads that its parameters fix (leaf_day_of): the peaked temperature
   ! form's deactivation at the reference temperature for Vcmax (and TPU and the C4 PEPcase slope,
   ! which take its response), Jmax and Rd (peaked_deactivation; 1 in the Arrhenius form), and the
   ! slow stomatal control on the leaf's predawn potential, eq. (10).
   !---~---
   type :: leaf_day_t
      real(wp) :: fh_vcmax = 1.0_wp, fh_jmax = 1.0_wp, fh_rd = 1.0_wp   ! [-]
      real(wp) :: beta_stomata = 1.0_wp                                ! [-] 1 = unstressed
   end type leaf_day_t

   !---~---
   !   The leaves of a patch as the day fixes them (build_leaf_structure): each leaf's parameters
   ! at its capacities (leaf_params_at_capacity) and its leaf_day_t, and whether its predawn
   ! potential is the day's (psi_fixed) or, not yet known, the solve's caller's each step.
   !---~---
   type :: leaf_structure_t
      integer(ik) :: n = 0_ik
      type(leaf_photo_pft_t), allocatable :: p(:)
      type(leaf_day_t),       allocatable :: day(:)
      logical,                allocatable :: psi_fixed(:)
   end type leaf_structure_t

   !---~---
   !   Everything the Ci residual reads, passed explicitly so the residual is a module function
   ! (compiler trap: no contained function handed to a solver, docs/building.md).
   !---~---
   type :: ci_problem_t
      integer(ik) :: pathway, colimitation, stomatal_model    ! [-] PATH_*, COLIM_* and SM_* selectors
      integer(ik) :: gs_rule = GS_FROM_MODEL                  ! [-] GS_FROM_MODEL or GS_CUTICULAR
      real(wp)    :: vcmax, jrate, tpu, rd                    ! [umol/m2 leaf/s] at leaf temperature; jrate in electrons
      real(wp)    :: gstar, kc, ko, o2                        ! [umol/mol]
      real(wp)    :: aj_light, kp_eff                         ! [umol/m2 leaf/s], [mol/m2 leaf/s] C4 light rate, PEP slope
      real(wp)    :: theta_cj_c3, theta_ip_c3, theta_cj_c4, theta_ic_c4   ! [-] co-limitation curvatures
      real(wp)    :: ca                                       ! [umol/mol] ambient CO2
      real(wp)    :: gb                                       ! [mol H2O/m2 leaf/s] boundary-layer conductance
      logical     :: boundary_layer                           ! draw leaf-surface CO2 down through gb
      real(wp)    :: vpd, ddef                                ! [Pa], [mol/mol] leaf-to-air vapour deficit, two ways
      real(wp)    :: pressure                                 ! [Pa] air pressure, the mole-fraction basis of the deficit
      !---~---
      !   The stomatal models' g0, g1 (Leuning [-], Medlyn [kPa^0.5]) and d0, and the Katul
      ! lambda, with g1 and lambda after the slow water-stress control.
      !---~---
      real(wp)    :: g0, g1, d0, lambda                       ! [mol H2O/m2 leaf/s], [-] or [kPa^0.5], [Pa], [umol CO2/mol H2O]
      real(wp)    :: vpd_min                                  ! [kPa] the least VPD the Medlyn and Katul models use
   end type ci_problem_t


contains

   !--- Photosynthetic demand (docs/science/leaf_gas_exchange.md §2)

   !---~---
   !   Electron transport J: the smaller root of the non-rectangular hyperbola in absorbed
   ! PAR, I2 = 0.5 phi_psii absorptance PAR (docs/science/leaf_gas_exchange.md §2).
   !---~---
   elemental pure function electron_transport_j(par, absorptance, phi_psii, jmax, theta) result(j)
      real(wp), intent(in) :: par         ! [umol photon/m2 leaf/s] incident PAR
      real(wp), intent(in) :: absorptance ! [-] leaf PAR absorptance
      real(wp), intent(in) :: phi_psii    ! [-] electron yield of linear transport in low light
      real(wp), intent(in) :: jmax        ! [umol/m2 leaf/s] electron-transport capacity at leaf temperature
      real(wp), intent(in) :: theta       ! [-] curvature (0 < theta < 1)
      real(wp)             :: j, i2       ! [umol electron/m2 leaf/s] J; I2, the light PSII uses
      i2 = PSII_LIGHT_SHARE * phi_psii * absorptance * par
      j  = quadratic_smaller_root(theta, i2, jmax)
   end function electron_transport_j

   !---~---
   !   C3 demand: gross assimilation and the three raw limitation rates Ac, Aj and Ap
   ! (docs/science/leaf_gas_exchange.md eq. (2)).
   !---~---
   pure subroutine assimilation_demand_c3(ci, vcmax, j, tpu, gstar, kc, ko, o2, colim,               &
                                   theta_cj, theta_ip, A_gross, Ac, Aj, Ap)
      !---~---
      !   Ci, Gamma*, Kc, Ko and O2 in [umol/mol]; Vcmax, J and TPU in [umol/m2 leaf/s], at
      ! leaf temperature; the two co-limitation curvatures [-].
      !---~---
      real(wp),    intent(in)  :: ci, vcmax, j, tpu, gstar, kc, ko, o2, theta_cj, theta_ip
      integer(ik), intent(in)  :: colim                        ! [-] COLIM_* selector
      real(wp),    intent(out) :: A_gross, Ac, Aj, Ap          ! [umol CO2/m2 leaf/s]
      Ac = vcmax * (ci - gstar) / (ci + kc * (1.0_wp + o2 / ko))
      Aj = j     * (ci - gstar) / (E_CARBOXYLATION * ci + E_OXYGENATION * gstar)
      Ap = TPU_CO2 * tpu
      A_gross = combine_limits(Ac, Aj, Ap, colim, theta_cj, theta_ip)
   end subroutine assimilation_demand_c3

   !---~---
   !   C4 demand (Collatz 1992; docs/science/leaf_gas_exchange.md §2): Ac = Vcmax, Aj = the
   ! light-limited rate, Ap = kp_eff*Ci (PEPcase), with Gamma* ~ 0. The co-limitation
   ! curvatures are C4's own pair.
   !---~---
   pure subroutine assimilation_demand_c4(ci, vcmax, Aj_light, kp_eff, colim, theta_cj, theta_ic,    &
                                   A_gross, Ac, Aj, Ap)
      !---~---
      !   Ci in [umol/mol]; Vcmax and Aj_light in [umol/m2 leaf/s]; kp_eff in [mol/m2 leaf/s];
      ! the two co-limitation curvatures [-].
      !---~---
      real(wp),    intent(in)  :: ci, vcmax, Aj_light, kp_eff, theta_cj, theta_ic
      integer(ik), intent(in)  :: colim                        ! [-] COLIM_* selector
      real(wp),    intent(out) :: A_gross, Ac, Aj, Ap          ! [umol CO2/m2 leaf/s]
      real(wp) :: Ai
      Ac = vcmax
      Aj = Aj_light
      Ap = kp_eff * ci
      if (colim == COLIM_QUADRATIC) then
         Ai      = quadratic_smaller_root(theta_cj, Ac, Aj)   ! co-limit Rubisco & light
         A_gross = quadratic_smaller_root(theta_ic, Ai, Ap)   ! co-limit with PEPcase CO2
      else
         A_gross = min(Ac, Aj, Ap)
      end if
   end subroutine assimilation_demand_c4

   !---~---
   !   Combine the three C3 rates: sharp min, or two nested smoothing quadratics with one
   ! curvature per transition, neither of them theta_j (docs/science/leaf_gas_exchange.md
   ! §2, "The co-limitation curvatures are not theta_J").
   !---~---
   pure function combine_limits(Ac, Aj, Ap, colim, theta_cj, theta_ip) result(A)
      real(wp),    intent(in) :: Ac, Aj, Ap, theta_cj, theta_ip   ! [umol CO2/m2 leaf/s]; curvatures [-]
      integer(ik), intent(in) :: colim                            ! [-] COLIM_* selector
      real(wp)                :: A, Ai                            ! [umol CO2/m2 leaf/s] gross assimilation
      if (colim == COLIM_QUADRATIC) then
         Ai = quadratic_smaller_root(theta_cj, Ac, Aj)   ! co-limit Rubisco & RuBP
         A  = quadratic_smaller_root(theta_ip, Ai, Ap)   ! co-limit with product (TPU)
      else
         A = min(Ac, Aj, Ap)
      end if
   end function combine_limits


   !--- Stomatal conductance (docs/science/leaf_gas_exchange.md §3)

   !---~---
   !   Leuning (1995) semi-empirical stomatal conductance (docs/science/leaf_gas_exchange.md
   ! eq. (5)). With no positive net assimilation the stomata sit at the cuticular g0; Cs
   ! Gamma* is kept above zero so the law stays finite.
   !---~---
   pure function stomata_gs_leuning(a_net, cs, gstar, vpd, g0, g1, d0) result(gs)
      real(wp), intent(in) :: a_net   ! [umol/m2/s] net assimilation
      real(wp), intent(in) :: cs      ! [umol/mol]  leaf-surface CO2
      real(wp), intent(in) :: gstar   ! [umol/mol]  CO2 compensation point
      real(wp), intent(in) :: vpd     ! [Pa]        leaf-to-air VPD
      real(wp), intent(in) :: g0, g1  ! [mol H2O/m2/s], [-] cuticular conductance and slope
      real(wp), intent(in) :: d0      ! [Pa]        humidity sensitivity
      real(wp)             :: gs, denom   ! [mol H2O/m2/s] stomatal conductance
      if (a_net <= 0.0_wp) then
         gs = g0
         return
      end if
      denom = max(cs - gstar, tiny_num) * (1.0_wp + vpd / d0)
      gs = g0 + g1 * a_net / denom
   end function stomata_gs_leuning

   !---~---
   !   Medlyn et al. (2011) unified stomatal optimization (USO) conductance
   ! (docs/science/leaf_gas_exchange.md eq. (6)). With no positive net assimilation the
   ! stomata sit at the cuticular g0; Cs is kept above zero so the law stays finite.
   !---~---
   pure function stomata_gs_medlyn(a_net, cs, vpd, g0, g1, vpd_min) result(gs)
      real(wp), intent(in) :: a_net   ! [umol/m2/s] net assimilation
      real(wp), intent(in) :: cs      ! [umol/mol]  leaf-surface CO2
      real(wp), intent(in) :: vpd     ! [Pa]        leaf-to-air VPD
      real(wp), intent(in) :: g0, g1  ! [mol H2O/m2/s], [kPa^0.5] cuticular conductance and slope
      real(wp), intent(in) :: vpd_min ! [kPa]       the VPD used at least (g1/sqrt(D) is undefined at 0)
      real(wp)             :: gs, vpd_kpa   ! [mol H2O/m2/s] stomatal conductance; [kPa] the VPD used
      if (a_net <= 0.0_wp) then
         gs = g0
         return
      end if
      vpd_kpa = max(vpd * 1.0e-3_wp, vpd_min)
      gs = g0 + gsw_2_gsc * (1.0_wp + g1 / sqrt(vpd_kpa)) * a_net / max(cs, tiny_num)
   end function stomata_gs_medlyn

   !---~---
   !   The vapour deficit at the leaf surface, the one the stomatal laws are defined on
   ! (docs/science/leaf_gas_exchange.md eq. (5a)). The water leaving the stomata crosses the
   ! boundary layer in series, so gs (e_i - e_s) = gb (e_s - e_a): the leaf-to-air deficit D is shared
   ! between the two conductances, and the stomata see the part e_i - e_s = D gb / (gs + gb).
   ! Without a boundary layer (gb <= 0), or with no conductance at all, the surface is the air.
   !---~---
   elemental pure function leaf_surface_deficit(vpd, gs, gb) result(vpd_s)
      real(wp), intent(in) :: vpd   ! [Pa] leaf-to-air vapour deficit, e_sat(T_leaf) - e_air
      real(wp), intent(in) :: gs    ! [mol H2O/m2 leaf/s] stomatal conductance
      real(wp), intent(in) :: gb    ! [mol H2O/m2 leaf/s] boundary-layer conductance (<= 0: none)
      real(wp)             :: vpd_s ! [Pa] the deficit at the leaf surface
      if (gb > 0.0_wp .and. gs + gb > tiny_num) then
         vpd_s = vpd * gb / (max(gs, 0.0_wp) + gb)
      else
         vpd_s = vpd
      end if
   end function leaf_surface_deficit

   !---~---
   !   Katul marginal water-use efficiency lambda = lambda25 * beta^(-exp)
   ! (docs/science/leaf_gas_exchange.md §4.2): a drier leaf pays more for water, so its
   ! optimal stomata close. exp = 0 disables it; beta is taken at least BETA_FLOOR, so
   ! lambda stays finite.
   !---~---
   pure function katul_lambda(lambda25, beta, lambda_psi_exp) result(lambda)
      real(wp), intent(in) :: lambda25        ! [umol CO2/mol H2O] well-watered marginal WUE
      real(wp), intent(in) :: beta            ! [-] water-stress factor (0 = closed, 1 = open)
      real(wp), intent(in) :: lambda_psi_exp  ! [-] water-stress exponent
      real(wp)             :: lambda          ! [umol CO2/mol H2O] the stressed marginal WUE
      lambda = lambda25 * max(beta, BETA_FLOOR) ** (-lambda_psi_exp)
   end function katul_lambda

   !---~---
   !   The fast water-stress control, on capacity (docs/science/leaf_gas_exchange.md eq.
   ! (9)): a linear ramp in the current leaf potential, 0 at psi_close and 1 at psi_open,
   ! that scales Vcmax, Jmax and TPU (not Rd).
   !---~---
   elemental pure function capacity_stress_factor(psi_leaf, psi_close, psi_open) result(beta)
      real(wp), intent(in) :: psi_leaf              ! [MPa] the leaf's current water potential
      real(wp), intent(in) :: psi_close, psi_open   ! [MPa] where capacity is lost and where it is whole
      real(wp)             :: beta                  ! [-]   1 = unstressed
      beta = (psi_leaf - psi_close) / (psi_open - psi_close)
      beta = min(max(beta, 0.0_wp), 1.0_wp)
   end function capacity_stress_factor

   !---~---
   !   The slow water-stress control, on the stomata (docs/science/leaf_gas_exchange.md eq.
   ! (10)): exp(sref*(psi - psi_onset)) on the previous day's predawn potential, capped at
   ! 1, which scales g1 and raises the Katul lambda. There is no stress above the onset,
   ! so a tall tree in wet soil keeps its full g1.
   !---~---
   elemental pure function stomatal_stress_factor(psi, sref, psi_onset) result(beta)
      real(wp), intent(in) :: psi         ! [MPa]   the supply-side (predawn) potential
      real(wp), intent(in) :: sref        ! [1/MPa] the sensitivity
      real(wp), intent(in) :: psi_onset   ! [MPa]   where stress begins
      real(wp)             :: beta        ! [-]     1 = unstressed
      beta = min(1.0_wp, exp(sref * (psi - psi_onset)))
   end function stomatal_stress_factor


   !---~---
   !   C3 Rubisco kinetics at leaf temperature, as mole fractions of dry air [umol/mol], the
   ! basis of the CO2 they meet. Kc and Ko are partial pressures, divided by the dry air's
   ! pressure P - e; Gamma* scales with the O2 mole fraction and not with pressure
   ! (docs/science/leaf_gas_exchange.md eq. (3)).
   !---~---
   pure subroutine rubisco_kinetics(p, t_leaf, p_dry, kc, ko, gstar, o2)
      type(leaf_photo_pft_t),    intent(in)  :: p           ! the PFT's leaf parameters
      real(wp),                  intent(in)  :: t_leaf      ! [K] leaf temperature
      real(wp),                  intent(in)  :: p_dry       ! [Pa] the dry air's pressure at the leaf, P - e
      real(wp),                  intent(out) :: kc, ko, gstar, o2   ! [umol/mol]
      kc    = arrhenius_scale(p%kc25, p%ea_kc, t_leaf) / p_dry * mol_2_umol
      ko    = arrhenius_scale(p%ko25, p%ea_ko, t_leaf) / p_dry * mol_2_umol
      gstar = gamma_star(p, t_leaf)
      o2    = p%o2_mol_frac * mol_2_umol
   end subroutine rubisco_kinetics

   !--- [umol/mol] Gamma*, the C3 CO2 compensation point without Rd, at leaf temperature t_leaf [K].
   pure real(wp) function gamma_star(p, t_leaf) result(gstar)
      type(leaf_photo_pft_t), intent(in) :: p
      real(wp),               intent(in) :: t_leaf
      gstar = arrhenius_scale(p%gstar25, p%ea_gstar, t_leaf) / P_REF_GSTAR * mol_2_umol                &
              * (p%o2_mol_frac / O2_REF_GSTAR)
   end function gamma_star


   !--- The coupled Ci solver (docs/science/leaf_gas_exchange.md §5)

   !---~---
   !   Solve one leaf's coupled A-gs-Ci system (docs/science/leaf_gas_exchange.md §5). p
   ! carries every parameter, so the routine runs without a ed_config_t. With
   ! use_boundary_layer (and gb > 0) the boundary layer draws Cs down from Ca and sits in
   ! series with gs for transpiration; without it Cs = Ca. day is what p fixes of the solve
   ! (leaf_day_of), which the solve computes when it is not given. A leaf in the dark, no PAR
   ! reaching it, assimilates nothing at any Ci, so its net A at Ci = Ca is -Rd and its stomata
   ! are shut: it goes there at once, with only Rd and the stress controls computed. A C3 leaf
   ! does so only where Ca is above Gamma*, so that Rubisco's rate there is not negative.
   !---~---
   subroutine solve_leaf_gas_exchange(env, p, sm, temp_response_form, colim, use_boundary_layer, flux, n_residual, &
                                      day, exact_skip)
      type(leaf_env_t),          intent(in)  :: env     ! the leaf's environment
      type(leaf_photo_pft_t),    intent(in)  :: p       ! the PFT's leaf parameters, with the leaf's capacities
      integer(ik),               intent(in)  :: sm, temp_response_form, colim   ! [-] SM_*, the form, COLIM_*
      logical,                   intent(in)  :: use_boundary_layer   ! resolve the leaf boundary layer
      type(leaf_out_t),         intent(out) :: flux    ! the leaf's fluxes
      !--- The Ci residuals the root solves evaluated, 0 when the stomata were shut (the work counts).
      integer(ik), optional,     intent(out) :: n_residual
      type(leaf_day_t), optional, intent(in) :: day      ! what p fixes of the solve (leaf_day_of)
      logical,     optional,     intent(in)  :: exact_skip   ! take the dark leaf's skip (default); off only to test it
      type(leaf_day_t) :: d

      real(wp) :: t_leaf, pressure, p_dry, ca_ppm, o2_ppm, ddef, beta_nonstomata, beta_stomata, g1_eff
      real(wp) :: vcmax, jmax, jrate, tpu, rd, kc_ppm, ko_ppm, gstar_ppm, f_cold, f_vcmax
      real(wp) :: Aj_light, kp_eff, lambda_eff
      real(wp) :: lo0, hi0, ci_sol, An_open
      real(wp) :: A_gross, Ac, Aj, Ap, An, cs_sol, gs_sol
      logical  :: converged, do_boundary_layer
      type(ci_problem_t) :: prob

      t_leaf   = env%leaf_temp
      pressure = env%pressure
      p_dry    = dry_air_pressure(pressure, env%vapor_pressure)
      ca_ppm   = env%ca
      !---~---
      !   Katul's mole-fraction deficit D, floored at vpd_min as Medlyn's is: water costs
      ! nothing at D = 0, so the optimum would open the stomata without bound.
      !---~---
      ddef     = max(env%vpd, 1.0e3_wp * p%vpd_min) / pressure   ! vpd_min [kPa] -> [Pa]
      do_boundary_layer    = use_boundary_layer .and. env%gb > 0.0_wp
      if (present(day)) then
         d = day
      else
         d = leaf_day_of(p, temp_response_form, env%psi)
      end if

      !---~---
      !   Rd, and the two water-stress controls, on two time scales (§4): the fast one, eq. (9),
      ! ramps the potential rates on the leaf's current potential, Vcmax, Jmax and TPU below and
      ! a C4 leaf's light-limited rate and PEPcase slope (Rd is not scaled); the slow one, eq.
      ! (10), scales g1 and the Katul lambda on the previous day's predawn potential (d).
      !---~---
      rd = temp_response_at(temp_response_form, p%rd25, p%ea_rd, p%hd_rd, p%ds_rd, d%fh_rd, t_leaf)
      beta_nonstomata = capacity_stress_factor(env%psi_leaf, p%psi_close, p%psi_open)
      beta_stomata    = d%beta_stomata
      if (present(n_residual)) n_residual = 0_ik
      if (env%par == 0.0_wp .and. skip_on()) then
         if (p%pathway == PATH_C4) then
            call shut_stomata(0.0_wp - rd)
            return
         else if (ca_ppm >= gamma_star(p, t_leaf)) then
            call shut_stomata(0.0_wp - rd)
            return
         end if
      end if

      call rubisco_kinetics(p, t_leaf, p_dry, kc_ppm, ko_ppm, gstar_ppm, o2_ppm)
      !--- Vcmax's temperature factor, which TPU and the C4 PEPcase slope take too (§2).
      f_vcmax = temp_response_at(temp_response_form, 1.0_wp, p%ea_vcmax, p%hd_vcmax, p%ds_vcmax, d%fh_vcmax, t_leaf)
      vcmax = p%vcmax25 * f_vcmax
      jmax  = temp_response_at(temp_response_form, p%jmax25,  p%ea_jmax,  p%hd_jmax,  p%ds_jmax,  d%fh_jmax,  t_leaf)
      tpu   = p%tpu25 * f_vcmax
      !---~---
      !   The low-temperature limit, eq. (3b): the capacities fall away as the leaf nears and
      ! passes freezing, where the temperature response alone keeps a tenth of them at 0 degC.
      ! Rd keeps its own response.
      !---~---
      f_cold = low_temperature_limit(t_leaf, p%low_temp, p%low_temp_slope)
      vcmax  = vcmax * f_cold
      jmax   = jmax  * f_cold
      tpu    = tpu   * f_cold

      !--- The water-stress controls (above) on the potential rates and the stomata.
      vcmax = vcmax * beta_nonstomata
      jmax  = jmax  * beta_nonstomata
      tpu   = tpu   * beta_nonstomata
      g1_eff       = p%g1 * beta_stomata
      lambda_eff   = katul_lambda(p%lambda25, beta_stomata, p%lambda_psi_exp)

      !--- Light: C3 non-rectangular hyperbola J; C4 linear light-limited slope.
      if (p%pathway == PATH_C4) then
         gstar_ppm = 0.0_wp
         Aj_light  = p%quantum_yield * p%absorptance * env%par * beta_nonstomata
         !---~---
         !   The PEPcase slope kp takes Vcmax's temperature response, as tpu does (§2), and its
         ! water stress. It is a slope on the CO2 partial pressure stated at the standard
         ! pressure p_std, so kp*Ci follows the partial pressure, Ci times the dry air's pressure.
         !---~---
         kp_eff    = p%kp25 * f_vcmax * p_dry / p_std * beta_nonstomata
         jrate     = 0.0_wp
      else
         jrate     = electron_transport_j(env%par, p%absorptance, p%phi_psii, jmax, p%theta_j)
         Aj_light  = 0.0_wp
         kp_eff    = 0.0_wp
      end if

      prob = ci_problem_t(pathway = p%pathway, colimitation = colim, stomatal_model = sm,            &
                          vcmax = vcmax, jrate = jrate, tpu = tpu, rd = rd,                           &
                          gstar = gstar_ppm, kc = kc_ppm, ko = ko_ppm, o2 = o2_ppm,                   &
                          aj_light = Aj_light, kp_eff = kp_eff,                                       &
                          theta_cj_c3 = p%theta_cj_c3, theta_ip_c3 = p%theta_ip_c3,                   &
                          theta_cj_c4 = p%theta_cj_c4, theta_ic_c4 = p%theta_ic_c4,                   &
                          ca = ca_ppm, gb = env%gb, boundary_layer = do_boundary_layer,               &
                          vpd = env%vpd, ddef = ddef, pressure = pressure,                            &
                          g0 = p%g0, g1 = g1_eff, d0 = p%d0,                                          &
                          vpd_min = p%vpd_min,                                                        &
                          lambda = lambda_eff)

      !---~---
      !   Night or closed stomata: if net A at Ci = Ca, the best case, is <= 0 there is no
      ! positive root; gs is the cuticular g0 and Ci follows from the diffusion identity.
      !---~---
      An_open = ci_net_assimilation(prob, ca_ppm)
      if (An_open <= 0.0_wp) then
         call shut_stomata(An_open)
         return
      end if

      !---~---
      !   Bracket Ci in (Gamma*, Ci_open], the lower end LO_EPS_PPM above Gamma*, and find the
      ! root. Ci_open is Ci with the stomata fully open, where Ci = Cs: Ca without a boundary
      ! layer, and below it with one. Katul's residual is negative there, so it brackets; the
      ! explicit models' roots lie below it as well, and bracket to Ca, so only Katul pays
      ! for the extra solve. With no sign change (Katul under strong stress) fall back to the
      ! cuticular g0, which always brackets when net A(Ca) > 0.
      !---~---
      lo0 = gstar_ppm + LO_EPS_PPM
      hi0 = ca_ppm
      if (do_boundary_layer .and. sm == SM_KATUL .and. p%stomata) then
         prob%gs_rule = GS_OPEN
         call root_ci(prob, lo0, ca_ppm, hi0, converged, n_residual)
      end if
      !--- A leaf without stomata exchanges through g0 alone: its one pass is the g0-pinned one.
      prob%gs_rule = merge(GS_FROM_MODEL, GS_CUTICULAR, p%stomata)
      do                                                 ! at most two passes: model, then g0-pinned
         call root_ci(prob, lo0, hi0, ci_sol, converged, n_residual)
         !--- No sign change -> retry with the cuticular floor g0.
         if (.not. converged .and. prob%gs_rule /= GS_CUTICULAR) then
            prob%gs_rule = GS_CUTICULAR
            cycle
         end if

         !--- Assemble the solution: net A, surface CO2, back-computed gs, transpiration.
         call ci_assimilation_demand(prob, ci_sol, A_gross, Ac, Aj, Ap)
         An     = A_gross - rd
         cs_sol = ca_ppm
         if (do_boundary_layer) cs_sol = ca_ppm - gbw_2_gbc * An / env%gb
         !---~---
         !   The Katul optimum can land below the cuticular floor g0: re-solve once with gs
         ! pinned at g0, so A, gs, Ci and E stay mutually consistent (Leuning and Medlyn
         ! return gs >= g0).
         !---~---
         if (sm == SM_KATUL .and. prob%gs_rule == GS_FROM_MODEL .and. cs_sol - ci_sol > tiny_num) then
            if (gsw_2_gsc * An / (cs_sol - ci_sol) < p%g0) then
               prob%gs_rule = GS_CUTICULAR
               cycle
            end if
         end if
         exit
      end do
      !---~---
      !   Back-compute gs from the diffusion identity, at least g0. If the boundary layer
      ! pushed Cs to or below Ci, gs is g0 and Ci is set to Cs.
      !---~---
      if (.not. p%stomata) then
         gs_sol = p%g0                                   ! no stomata: Ci is the g0-pinned solve's
      else if (cs_sol - ci_sol > tiny_num) then
         gs_sol = max(gsw_2_gsc * An / (cs_sol - ci_sol), p%g0)
      else
         gs_sol = p%g0
         ci_sol = cs_sol
      end if
      call fill_flux(A_gross, An, gs_sol, ci_sol, cs_sol, rd, pick_limit(Ac, Aj, Ap, An), converged)

   contains

      !--- Stomata shut at the cuticular g0, net A An: Ci follows from the diffusion identity.
      subroutine shut_stomata(An_shut)
         real(wp), intent(in) :: An_shut   ! [umol CO2/m2 leaf/s]
         gs_sol = p%g0
         cs_sol = ca_ppm
         if (do_boundary_layer) cs_sol = ca_ppm - gbw_2_gbc * An_shut / env%gb
         if (gs_sol > tiny_num) then
            ci_sol = cs_sol - gsw_2_gsc * An_shut / gs_sol
         else
            ci_sol = cs_sol                               ! stomata shut: no exchange to set Ci by
         end if
         call fill_flux(An_shut + rd, An_shut, gs_sol, ci_sol, cs_sol, rd, LIM_NONE, .true.)
      end subroutine shut_stomata

      pure logical function skip_on()
         skip_on = .true.
         if (present(exact_skip)) skip_on = exact_skip
      end function skip_on

      !--- Map the binding gross rate to a limitation flag.
      pure function pick_limit(Rac, Raj, Rap, An_loc) result(lim)
         real(wp), intent(in) :: Rac, Raj, Rap, An_loc   ! [umol CO2/m2 leaf/s]
         integer(ik)          :: lim                     ! [-] LIM_*
         if (An_loc <= 0.0_wp) then
            lim = LIM_NONE
         else if (Rac <= Raj .and. Rac <= Rap) then
            lim = LIM_RUBISCO
         else if (Raj <= Rac .and. Raj <= Rap) then
            lim = LIM_RUBP
         else if (p%pathway == PATH_C4) then
            lim = LIM_C4_PEP
         else
            lim = LIM_PRODUCT
         end if
      end function pick_limit

      !--- Pack the output flux record.
      subroutine fill_flux(Ag, An_loc, gs, ci, cs, rd_loc, lim, conv)
         real(wp),    intent(in) :: Ag, An_loc, gs, ci, cs, rd_loc   ! in leaf_out_t's units
         integer(ik), intent(in) :: lim                              ! [-] LIM_*
         logical,     intent(in) :: conv
         flux%A_gross = Ag
         flux%A_net   = An_loc
         flux%gs      = gs
         flux%ci      = ci
         flux%cs      = cs
         flux%vpd_surface = merge(leaf_surface_deficit(env%vpd, gs, env%gb), env%vpd, do_boundary_layer)
         !---~---
         !   Transpiration on the total leaf-to-air conductance, gs in series with gb, as the
         ! CO2 solve does.
         !---~---
         if (do_boundary_layer) then
            flux%transpiration = gs * env%gb / (gs + env%gb) * env%vpd / pressure
         else
            flux%transpiration = gs * env%vpd / pressure
         end if
         flux%rd         = rd_loc
         flux%limitation = lim
         flux%converged  = conv
         !--- The two water-stress controls the solve applied, as diagnostic values.
         flux%beta_stomata    = beta_stomata
         flux%beta_nonstomata = beta_nonstomata
         flux%at_g0       = p%stomata .and. gs <= p%g0
         flux%vpd_floored = sm /= SM_LEUNING .and. env%vpd < 1.0e3_wp * p%vpd_min
      end subroutine fill_flux

   end subroutine solve_leaf_gas_exchange

   !--- Gross assimilation and the three raw limitation rates at a trial Ci.
   pure subroutine ci_assimilation_demand(prob, ci, Ag, Ac, Aj, Ap)
      type(ci_problem_t), intent(in)  :: prob
      real(wp),           intent(in)  :: ci               ! [umol/mol]
      real(wp),           intent(out) :: Ag, Ac, Aj, Ap   ! [umol CO2/m2 leaf/s]
      if (prob%pathway == PATH_C4) then
         call assimilation_demand_c4(ci, prob%vcmax, prob%aj_light, prob%kp_eff, prob%colimitation,  &
                                     prob%theta_cj_c4, prob%theta_ic_c4, Ag, Ac, Aj, Ap)
      else
         call assimilation_demand_c3(ci, prob%vcmax, prob%jrate, prob%tpu, prob%gstar, prob%kc,      &
                                     prob%ko, prob%o2, prob%colimitation, prob%theta_cj_c3,          &
                                     prob%theta_ip_c3, Ag, Ac, Aj, Ap)
      end if
   end subroutine ci_assimilation_demand

   !--- Net assimilation at a trial Ci [umol CO2/m2 leaf/s].
   pure real(wp) function ci_net_assimilation(prob, ci) result(an)
      type(ci_problem_t), intent(in) :: prob
      real(wp),           intent(in) :: ci   ! [umol/mol]
      real(wp) :: Ag, Ac, Aj, Ap
      call ci_assimilation_demand(prob, ci, Ag, Ac, Aj, Ap)
      an = Ag - prob%rd
   end function ci_net_assimilation

   !---~---
   !   The residual whose root is the solved Ci: Katul's optimality condition when the model
   ! sets gs, and otherwise the CO2 diffusion identity with an explicit conductance. Its unit
   ! is the chosen residual's.
   !---~---
   pure real(wp) function ci_residual(prob, ci) result(r)
      type(ci_problem_t), intent(in) :: prob
      real(wp),           intent(in) :: ci   ! [umol/mol]
      if (prob%gs_rule == GS_FROM_MODEL .and. prob%stomatal_model == SM_KATUL) then
         r = residual_optimality(prob, ci)
      else
         r = residual_explicit_gs(prob, ci)
      end if
   end function ci_residual

   !---~---
   !   The explicit stomatal law (Leuning or Medlyn) at the deficit it is given.
   !---~---
   pure real(wp) function explicit_gs_law(prob, an, cs, vpd) result(gs)
      type(ci_problem_t), intent(in) :: prob
      real(wp),           intent(in) :: an    ! [umol CO2/m2 leaf/s] net assimilation
      real(wp),           intent(in) :: cs    ! [umol/mol] leaf-surface CO2
      real(wp),           intent(in) :: vpd   ! [Pa] the vapour deficit the law reads
      if (prob%stomatal_model == SM_LEUNING) then
         gs = stomata_gs_leuning(an, cs, prob%gstar, vpd, prob%g0, prob%g1, prob%d0)
      else
         gs = stomata_gs_medlyn(an, cs, vpd, prob%g0, prob%g1, prob%vpd_min)
      end if
   end function explicit_gs_law

   !---~---
   !   The conductance of an explicit stomatal law given the leaf's A and Cs
   ! (docs/science/leaf_gas_exchange.md eq. (5a)). Without a boundary layer the law reads the
   ! leaf-to-air deficit. With one it reads the leaf-surface deficit, which depends on the
   ! conductance it sets, so gs is the root of gs - law(D_s(gs)) on [g0, law(D_s = 0)]: the law
   ! never falls below g0 and never exceeds its value at no deficit, and it falls as gs rises, so
   ! the root exists and is unique. It is found by the Illinois method to GS_TOL.
   !---~---
   pure real(wp) function explicit_gs_at_surface(prob, an, cs) result(gs)
      type(ci_problem_t), intent(in) :: prob
      real(wp),           intent(in) :: an    ! [umol CO2/m2 leaf/s] net assimilation
      real(wp),           intent(in) :: cs    ! [umol/mol] leaf-surface CO2
      type(root_bracket_t) :: br
      real(wp)    :: gc
      integer(ik) :: it
      if (.not. prob%boundary_layer .or. an <= 0.0_wp) then
         gs = explicit_gs_law(prob, an, cs, prob%vpd)         ! no boundary layer; or at g0, whatever the deficit
         return
      end if
      br%a  = prob%g0
      br%fa = br%a - explicit_gs_law(prob, an, cs, leaf_surface_deficit(prob%vpd, br%a, prob%gb))
      gs    = br%a
      if (br%fa >= 0.0_wp) return                              ! the law sits at g0
      br%b  = explicit_gs_law(prob, an, cs, 0.0_wp)
      br%fb = br%b - explicit_gs_law(prob, an, cs, leaf_surface_deficit(prob%vpd, br%b, prob%gb))
      gs    = br%b
      if (br%fb <= 0.0_wp) return                              ! the law reaches its ceiling: no deficit to spare
      do it = 1_ik, MAX_ITER
         gs = regula_falsi_point(br)
         gc = gs - explicit_gs_law(prob, an, cs, leaf_surface_deficit(prob%vpd, gs, prob%gb))
         if (gc == 0.0_wp) exit
         call illinois_narrow(br, gs, gc)
         if (br%b - br%a < GS_TOL) exit
      end do
   end function explicit_gs_at_surface

   !---~---
   !   Explicit-conductance residual for Leuning, Medlyn and the cuticular fallback: the trial
   ! Ci must satisfy the CO2 diffusion identity Ci = Cs - A / gs_co2 (eq. (1)), where the
   ! current conductance rule supplies gs. Returns Ci - Ci_predicted [umol/mol].
   !---~---
   pure real(wp) function residual_explicit_gs(prob, ci) result(r)
      type(ci_problem_t), intent(in) :: prob
      real(wp),           intent(in) :: ci   ! [umol/mol]
      real(wp) :: An_loc, cs_surf, gs, ci_pred
      An_loc  = ci_net_assimilation(prob, ci)            ! net assimilation A at this trial Ci
      !--- Leaf-surface CO2: ambient, less the boundary-layer drawdown by the CO2 flux.
      cs_surf = prob%ca
      if (prob%boundary_layer) cs_surf = prob%ca - gbw_2_gbc * An_loc / prob%gb
      !--- Stomatal conductance from the current rule.
      select case (prob%gs_rule)
      case (GS_OPEN)
         r = ci - cs_surf                                ! fully open stomata: Ci = Cs
         return
      case (GS_CUTICULAR)
         gs = prob%g0                                    ! closed-stomata fallback: gs pinned to g0
      case default
         gs = explicit_gs_at_surface(prob, An_loc, cs_surf)
      end select
      !---~---
      !   Ci predicted by CO2 diffusion through the stomata (gs is a water conductance, so the
      ! CO2 conductance is gs / gsw_2_gsc); residual = trial Ci minus predicted Ci.
      !---~---
      ci_pred = cs_surf - gsw_2_gsc * An_loc / max(gs, tiny_num)
      r       = ci - ci_pred
   end function residual_explicit_gs

   !---~---
   !   Katul optimality residual (no explicit gs), eq. (8): the first-order condition of
   ! max(A-lambda*E) written in Ci, whose root is the optimal Ci. Its unit is
   ! [umol CO2/m2 leaf/s x umol/mol].
   !---~---
   pure real(wp) function residual_optimality(prob, ci) result(r)
      type(ci_problem_t), intent(in) :: prob
      real(wp),           intent(in) :: ci   ! [umol/mol]
      real(wp) :: An_loc, cs_surf, dAn_dci, dci, ddef
      An_loc  = ci_net_assimilation(prob, ci)            ! net assimilation A at this trial Ci
      !--- Leaf-surface CO2 (ambient less boundary-layer drawdown), as for the gs models.
      cs_surf = prob%ca
      if (prob%boundary_layer) cs_surf = prob%ca - gbw_2_gbc * An_loc / prob%gb
      !---~---
      !   Marginal demand A' = dA/dCi by central difference (A(Ci) is the co-limited FvCB
      ! envelope, so the slope is taken numerically). The step is 1e-3 of Ci, and at least
      ! 1e-2 umol/mol.
      !---~---
      dci     = max(KATUL_DCI_REL * abs(ci), KATUL_DCI_MIN)   ! the finite-difference step [umol/mol]
      dAn_dci = (ci_net_assimilation(prob, ci + dci) - ci_net_assimilation(prob, ci - dci))          &
                / (2.0_wp * dci)
      !---~---
      !   The deficit the water costs at: the leaf-to-air one, or with a boundary layer the leaf
      ! surface's, at the conductance the trial Ci implies, gs = 1.6 A / (Cs - Ci) (eq. (5a)), with
      ! the same floor as the air's.
      !---~---
      ddef = prob%ddef
      if (prob%boundary_layer) then
         if (cs_surf - ci > tiny_num) then
            ddef = leaf_surface_deficit(prob%vpd, gsw_2_gsc * An_loc / (cs_surf - ci), prob%gb)
         else
            ddef = 0.0_wp                                 ! gs without limit: the deficit across the leaf surface vanishes
         end if
         ddef = max(ddef, 1.0e3_wp * prob%vpd_min) / prob%pressure   ! vpd_min [kPa] -> [Pa]
      end if
      !--- First-order optimality: A'(Cs-Ci)^2 = gsw_2_gsc * D * lambda * (A'(Cs-Ci) + A).
      r = dAn_dci * (cs_surf - ci)**2                                                              &
          - gsw_2_gsc * ddef * prob%lambda * (dAn_dci * (cs_surf - ci) + An_loc)
   end function residual_optimality

   !---~---
   !   The root of ci_residual on [lo, hi] by the Illinois method of ed_numerics
   ! (docs/science/leaf_gas_exchange.md §5). It stops when the bracket is within CI_TOL_PPM:
   ! a small move alone is not enough, as regula falsi can creep. A same-sign bracket returns
   ! the midpoint with converged = .false., so solve_leaf_gas_exchange can retry with the
   ! cuticular g0.
   !---~---
   pure subroutine root_ci(prob, lo, hi, ci, converged, n_residual)
      type(ci_problem_t), intent(in)  :: prob
      real(wp),           intent(in)  :: lo, hi   ! [umol/mol] the bracket
      real(wp),           intent(out) :: ci       ! [umol/mol] the root
      logical,            intent(out) :: converged
      integer(ik), optional, intent(inout) :: n_residual   ! the residuals evaluated, added to
      type(root_bracket_t) :: br
      real(wp)    :: fc
      integer(ik) :: it
      br%a  = lo
      br%b  = hi
      br%fa = ci_residual(prob, br%a)
      br%fb = ci_residual(prob, br%b)
      if (present(n_residual)) n_residual = n_residual + 2_ik
      converged = .false.
      ci = 0.5_wp * (br%a + br%b)
      if (br%fa * br%fb > 0.0_wp) return
      converged = .true.
      if (br%fa == 0.0_wp .or. br%fb == 0.0_wp) then
         ci = merge(br%a, br%b, br%fa == 0.0_wp)
         return
      end if
      do it = 1_ik, MAX_ITER
         ci = regula_falsi_point(br)
         fc = ci_residual(prob, ci)
         if (present(n_residual)) n_residual = n_residual + 1_ik
         if (fc == 0.0_wp) exit
         call illinois_narrow(br, ci, fc)
         if (br%b - br%a < CI_TOL_PPM) exit
      end do
      converged = fc == 0.0_wp .or. br%b - br%a < CI_TOL_PPM
   end subroutine root_ci

   !---~---
   !   leaf_params_at_capacity -- a PFT's table entry with one leaf's plastic capacities on
   ! top: Jmax25 and TPU25 scale with the leaf's Vcmax25 by the PFT's ratios. It is the
   ! one place a leaf's capacities meet the table, so every solve applies them alike.
   !---~---
   pure function leaf_params_at_capacity(table, ipft, vcmax25, rd25) result(p)
      type(leaf_photo_table_t), intent(in) :: table          ! the per-PFT leaf parameters
      integer(ik),              intent(in) :: ipft           ! [-] the leaf's PFT
      real(wp),                 intent(in) :: vcmax25, rd25  ! [umol/m2 leaf/s] the leaf's capacities at 25 degC
      type(leaf_photo_pft_t)               :: p              ! the PFT's parameters with those capacities
      p         = table%pft(ipft)
      p%vcmax25 = vcmax25
      p%jmax25  = table%jmax_vcmax_ratio(ipft) * vcmax25
      p%tpu25   = table%tpu_vcmax_ratio(ipft)  * vcmax25
      p%rd25    = rd25
   end function leaf_params_at_capacity

   !---~---
   !   leaf_day_of -- what a leaf's parameters p fix of its solve (leaf_day_t): the peaked form's
   ! deactivations at the reference temperature, and the slow stomatal control on the predawn
   ! potential psi [MPa].
   !---~---
   pure function leaf_day_of(p, temp_response_form, psi) result(d)
      type(leaf_photo_pft_t), intent(in) :: p
      integer(ik),            intent(in) :: temp_response_form   ! TEMP_RESPONSE_*
      real(wp),               intent(in) :: psi                  ! [MPa]
      type(leaf_day_t)                   :: d
      if (temp_response_form == TEMP_RESPONSE_PEAKED) then
         d%fh_vcmax = peaked_deactivation(p%hd_vcmax, p%ds_vcmax, t_ref_photo)
         d%fh_jmax  = peaked_deactivation(p%hd_jmax,  p%ds_jmax,  t_ref_photo)
         d%fh_rd    = peaked_deactivation(p%hd_rd,    p%ds_rd,    t_ref_photo)
      end if
      d%beta_stomata = stomatal_stress_factor(psi, p%sref_stomata, p%psi_onset)
   end function leaf_day_of

   !---~---
   !   build_leaf_structure -- n leaves as the day fixes them (leaf_structure_t): each one's
   ! parameters from the table at its PFT and capacities, and its leaf_day_t at its predawn
   ! potential psi where psi_fixed, the day's; elsewhere the solve's caller gives it each step.
   ! Its arrays are kept when they still hold n.
   !---~---
   pure subroutine build_leaf_structure(table, n, pft, vcmax25, rd25, psi, psi_fixed, s)
      type(leaf_photo_table_t), intent(in)    :: table                ! the per-PFT leaf parameters
      integer(ik),              intent(in)    :: n                    ! [-] number of leaves
      integer(ik),              intent(in)    :: pft(:)               ! [-] each leaf's PFT
      real(wp),                 intent(in)    :: vcmax25(:), rd25(:)  ! [umol/m2 leaf/s] its capacities at 25 degC
      real(wp),                 intent(in)    :: psi(:)               ! [MPa] its predawn potential
      logical,                  intent(in)    :: psi_fixed(:)         ! that potential is the day's
      type(leaf_structure_t),   intent(inout) :: s
      integer(ik) :: i
      call ensure_leaf_structure(s, n)
      s%n = n
      do i = 1_ik, n
         s%p(i)         = leaf_params_at_capacity(table, pft(i), vcmax25(i), rd25(i))
         s%day(i)       = leaf_day_of(s%p(i), table%temp_response_form, psi(i))
         s%psi_fixed(i) = psi_fixed(i)
      end do
   end subroutine build_leaf_structure

   !--- The leaves' arrays for n leaves, kept when they already hold n.
   pure subroutine ensure_leaf_structure(s, n)
      type(leaf_structure_t), intent(inout) :: s
      integer(ik),            intent(in)    :: n
      if (allocated(s%p)) then
         if (size(s%p, kind=ik) /= n) deallocate(s%p, s%day, s%psi_fixed)
      end if
      if (.not. allocated(s%p)) allocate(s%p(n), s%day(n), s%psi_fixed(n))
   end subroutine ensure_leaf_structure

   !---~---
   !   A cohort's leaf PAR per unit of its own leaf area [umol photon/m2 leaf/s]: abs_par is
   ! the PAR its leaves absorb divided by leaf_absorptance, so the result is the incident
   ! PAR solve_leaf_gas_exchange takes. The guard only keeps a leafless cohort, which
   ! absorbs nothing, at 0; a floor on the leaf area would spread a thin cohort's light
   ! over leaf area it does not have.
   !---~---
   elemental real(wp) function cohort_leaf_par(abs_par, lai, par_per_w) result(par)
      real(wp), intent(in) :: abs_par    ! [W/m2 ground] PAR the cohort's leaves absorb, over leaf_absorptance
      real(wp), intent(in) :: lai        ! [m2 leaf/m2 ground] the cohort's leaf area index
      real(wp), intent(in) :: par_per_w  ! [umol/J] PAR photons per joule
      par = abs_par / max(lai, tiny_num) * par_per_w
   end function cohort_leaf_par

   !---~---
   !   leaf_gas_exchange_batch -- solve_leaf_gas_exchange over n leaves on bare arrays: each
   ! leaf its own environment, PFT and capacities (through leaf_params_at_capacity), with
   ! the air (its CO2, pressure and vapour pressure) and the leaf table shared. Without psi
   ! the slow stomatal control is inert (psi = 0). With structure, the leaves as the day fixes them
   ! (build_leaf_structure, from the same table, PFTs and capacities), each solve reads them from it.
   ! The optional outputs are diagnostic values.
   !---~---
   subroutine leaf_gas_exchange_batch(n, par, leaf_temp, vpd, ca, pressure, vapor_pressure, psi_leaf, gb, &
                                      table, pft, vcmax25, rd25, a_gross, gs, rd, psi,        &
                                      a_net, ci, cs, transp, limitation, beta_stom, beta_nonstom, n_at_g0, n_vpd_floored,    &
                                      n_unconverged, counts, structure, exact_skips)
      integer(ik),         intent(in)  :: n                                                 ! [-] number of leaves
      !---~---
      !   Each leaf's environment, as leaf_env_t: par [umol photon/m2 leaf/s], leaf_temp [K],
      ! vpd [Pa], psi_leaf [MPa] and gb [mol H2O/m2 leaf/s].
      !---~---
      real(wp),            intent(in)  :: par(n), leaf_temp(n), vpd(n), psi_leaf(n), gb(n)
      real(wp),            intent(in)  :: ca, pressure, vapor_pressure                      ! [umol/mol], [Pa], [Pa] shared
      type(leaf_photo_table_t), intent(in) :: table                                       ! per-PFT parameters
      integer(ik),         intent(in)  :: pft(n)                                            ! [-] each leaf's PFT
      real(wp),            intent(in)  :: vcmax25(n), rd25(n)                   ! [umol/m2 leaf/s] plastic capacities at 25 degC
      real(wp),            intent(out) :: a_gross(n), gs(n), rd(n)   ! per m2 leaf: [umol CO2/s], [mol H2O/s], [umol CO2/s]
      real(wp), optional,  intent(in)  :: psi(n)                                       ! [MPa] predawn; absent => 0 (well-watered)
      !---~---
      !   Diagnostic outputs: a_net [umol CO2/m2 leaf/s], ci and cs [umol/mol],
      ! transp [mol H2O/m2 leaf/s], and beta_stom, beta_nonstom and limitation [-].
      !---~---
      real(wp),    optional, intent(out) :: a_net(n), ci(n), cs(n), transp(n)
      real(wp),    optional, intent(out) :: beta_stom(n), beta_nonstom(n)
      integer(ik), optional, intent(out) :: limitation(n)
      !---~---
      !   The leaves whose stomata sat at g0, whose vapour deficit was raised to its floor, and whose
      ! Ci solve ended without meeting its tolerance (leaf_out_t).
      !---~---
      integer(ik), optional, intent(out) :: n_at_g0, n_vpd_floored, n_unconverged
      !--- The leaves solved, their Ci residuals, and the leaves whose shut stomata skipped the solve.
      type(solver_counts_t), optional, intent(inout) :: counts
      type(leaf_structure_t), optional, intent(in) :: structure   ! the leaves as the day fixes them
      logical,     optional, intent(in)  :: exact_skips   ! solve_leaf_gas_exchange's exact_skip
      type(leaf_day_t)          :: d
      type(leaf_env_t)          :: env
      type(leaf_out_t)         :: flux
      type(leaf_photo_pft_t)    :: p
      integer(ik) :: i, n_residual
      if (present(n_at_g0))       n_at_g0       = 0_ik
      if (present(n_vpd_floored)) n_vpd_floored = 0_ik
      if (present(n_unconverged)) n_unconverged = 0_ik
      do i = 1_ik, n
         env%par = par(i)
         env%leaf_temp = leaf_temp(i)
         env%vpd = vpd(i)
         env%ca = ca
         env%pressure = pressure
         env%vapor_pressure = vapor_pressure
         env%psi_leaf = psi_leaf(i)
         env%gb = gb(i)
         if (present(psi)) then
            env%psi = psi(i)
         else
            env%psi = 0.0_wp
         end if
         if (present(structure)) then
            d = structure%day(i)
            if (.not. structure%psi_fixed(i))                                                                 &
               d%beta_stomata = stomatal_stress_factor(env%psi, structure%p(i)%sref_stomata, structure%p(i)%psi_onset)
            call solve_leaf_gas_exchange(env, structure%p(i), table%stomatal_model, table%temp_response_form,  &
                                         table%colimitation, table%use_boundary_layer, flux, n_residual, day=d, &
                                         exact_skip=exact_skips)
         else
            p = leaf_params_at_capacity(table, pft(i), vcmax25(i), rd25(i))
            call solve_leaf_gas_exchange(env, p, table%stomatal_model, table%temp_response_form,   &
                                         table%colimitation, table%use_boundary_layer, flux, n_residual,         &
                                         exact_skip=exact_skips)
         end if
         if (present(counts)) then
            call tally(counts, SC_LEAF_SOLVE)
            call tally(counts, SC_LEAF_CI_RESIDUAL, n_residual)
            if (n_residual == 0_ik) call tally(counts, SC_LEAF_CLOSED_SKIP)
         end if
         a_gross(i) = flux%A_gross
         gs(i) = flux%gs
         rd(i) = flux%rd
         if (present(a_net))        a_net(i)        = flux%A_net
         if (present(ci))           ci(i)           = flux%ci
         if (present(cs))           cs(i)           = flux%cs
         if (present(transp))       transp(i)       = flux%transpiration
         if (present(limitation))   limitation(i)   = flux%limitation
         if (present(beta_stom))    beta_stom(i)    = flux%beta_stomata
         if (present(beta_nonstom)) beta_nonstom(i) = flux%beta_nonstomata
         if (present(n_at_g0) .and. flux%at_g0)                n_at_g0       = n_at_g0 + 1_ik
         if (present(n_vpd_floored) .and. flux%vpd_floored)    n_vpd_floored = n_vpd_floored + 1_ik
         if (present(n_unconverged) .and. .not. flux%converged) n_unconverged = n_unconverged + 1_ik
      end do
   end subroutine leaf_gas_exchange_batch

end module ed_leaf_gas_exchange
