! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_fast_integ_march -- what the integrator marches: the march state (march_state_t: the canopy
! air, the ground surface's stores, the soil energies, the plant water) and its tendency
! (march_tend_t), the boundary-flux rates and amounts (stage_bflux_t, boundary_flux_t), the error
! control's tolerances (tol_set_t, error_control_t, the tolerance groups), and the march state's
! arithmetic. The state's fields are listed once, in state_to_array, array_to_state, tend_to_array
! and state_entry_rules; the combinators work on the flat array and never name a field. A new
! state field goes in those four, the type, pack_march_start, unpack_column_state and
! test_fast_integ_kernels (docs/science/numerical_scheme.md §2-§3).
!---~---
module ed_fast_integ_march
   use ed_kinds,                 only : wp, ik
   use ed_constants,             only : n_soil_layer_max
   use ed_therm_lib,             only : cas_temp_to_enthalpy, cas_enthalpy_to_temp
   use ed_biophysics_params,     only : aero_params_t
   use ed_canopy_aerodynamics,   only : aero_env_t
   use ed_canopy_air_space,      only : cas_env_t
   use ed_surface,               only : store_exchange_t
   use ed_ground_surface_lib,    only : porous_layer_temp
   use ed_soil_params,           only : soil_profile_t
   implicit none
   private

   public :: GRP_ENTH, GRP_MIXR, GRP_CO2, GRP_SE, GRP_LEAF_W, GRP_WOOD_W, GRP_THETA, N_TOL_GROUP, tol_set_t
   public :: error_control_t, surface_state_t, surface_tend_t, cas_boundary_t, esdirk2_stages_t
   public :: surface_source_slopes_t, march_state_t, march_tend_t, stage_bflux_t, boundary_flux_t
   public :: state_to_array, state_entry_rules, state_init, state_accum, state_extrap, state_sub
   public :: state_err_diff, state_zero, bflux_zero, bflux_add, bflux_bweight, clamp_cas, clamp_cas_point
   public :: boundary_amounts_t, amounts_zero, ensure_bflux_cohorts, ensure_cohort_arrays, counted_length
   public :: cas_extrapolate, diagnose_soil_temps, at_temp_bound, STATE_TEMP_MIN, STATE_TEMP_MAX

   !---~---
   !   The temperature bounds of a march state [K]: clamp_cas holds a stage's canopy air inside
   ! them, and a march that ends at one has railed (at_temp_bound).
   !---~---
   real(wp), parameter :: STATE_TEMP_MIN = 180.0_wp
   real(wp), parameter :: STATE_TEMP_MAX = 350.0_wp

   !---~---
   !   The tolerance groups, one per kind of state, each scaling its entries in the error norm
   ! (docs/science/numerical_scheme.md eq. (3)). GRP_THETA also sets the soil-plant water
   ! solver's own sub-step control, so one tolerance set governs both.
   !---~---
   integer(ik), parameter :: GRP_ENTH    = 1_ik   ! CAS enthalpy            [J/kg dry air]
   integer(ik), parameter :: GRP_MIXR    = 2_ik   ! CAS vapour mixing ratio [kg/kg dry air]
   integer(ik), parameter :: GRP_CO2     = 3_ik   ! CAS CO2 mole fraction   [umol/mol]
   integer(ik), parameter :: GRP_SE      = 4_ik   ! soil internal energy    [J/m3]
   integer(ik), parameter :: GRP_LEAF_W  = 5_ik   ! leaf internal water mass [kg/plant] (RK45 WRMS)
   integer(ik), parameter :: GRP_WOOD_W  = 6_ik   ! wood internal water mass [kg/plant] (RK45 WRMS)
   integer(ik), parameter :: GRP_THETA   = 7_ik   ! soil moisture           [m3/m3] (soil-water sub-solver)
   !--- No soil-temperature group: the state carries soil energy (GRP_SE).
   integer(ik), parameter :: N_TOL_GROUP = 7_ik

   !--- Per-field default absolute tolerances: the group defaults unless config overrides them.
   real(wp), parameter :: ATOL_ENTH_DEF   = 5.0e1_wp    ! [J/kg dry air]  (~0.05 K in enthalpy)
   real(wp), parameter :: ATOL_MIXR_DEF   = 1.0e-6_wp   ! [kg/kg dry air]
   real(wp), parameter :: ATOL_CO2_DEF    = 1.0e-1_wp   ! [umol/mol]
   real(wp), parameter :: ATOL_SE_DEF     = 1.0e3_wp    ! [J/m3]
   real(wp), parameter :: ATOL_LEAF_W_DEF = 1.0e-4_wp   ! [kg/plant]
   real(wp), parameter :: ATOL_WOOD_W_DEF = 1.0e-4_wp   ! [kg/plant]
   real(wp), parameter :: ATOL_THETA_DEF  = 1.0e-4_wp   ! [m3/m3] (== [fast].water_atol's default)

   !--- Per-group (rtol, atol). The WRMS normalizes state group g by atol(g) + rtol(g)*|y|.
   type :: tol_set_t
      real(wp) :: rtol(N_TOL_GROUP) = 1.0e-3_wp
      real(wp) :: atol(N_TOL_GROUP) = [ATOL_ENTH_DEF, ATOL_MIXR_DEF, ATOL_CO2_DEF, ATOL_SE_DEF,   &
                                       ATOL_LEAF_W_DEF, ATOL_WOOD_W_DEF, ATOL_THETA_DEF]
   end type tol_set_t

   !--- What an adaptive march runs under: the step-factor limits and the tolerances.
   type :: error_control_t
      real(wp)         :: safety     = 0.9_wp
      real(wp)         :: fmin       = 0.2_wp
      real(wp)         :: fmax       = 5.0_wp
      !---~---
      !   p of docs/science/numerical_scheme.md eq. (4), the embedded estimate's order: 1 ESDIRK2, 4
      ! RK45.
      !---~---
      integer(ik)      :: p_order    = 1_ik
      type(tol_set_t)  :: tols
      !---~---
      !   [fast].debug_error's budget stops: a breached ledger stops the run, and so does a soil
      ! heat step whose budget misses by more than soil_energy_budget_atol [K] of the column's
      ! heat capacity (atol_scale applied).
      !---~---
      logical          :: debug_error = .false.
      real(wp)         :: soil_energy_budget_atol = 1.0e-2_wp
   end type error_control_t

   !--- The prognostic CAS surface state advanced by the fast loop.
   type :: surface_state_t
      real(wp) :: cas_enthalpy = 0.0_wp    ! [J/kg dry air]  canopy-air enthalpy per kg of dry air
      real(wp) :: cas_mixr     = 0.0_wp    ! [kg/kg dry air] canopy-air vapour mixing ratio
      real(wp) :: cas_co2      = 0.0_wp    ! [umol/mol]  canopy-air CO2 mixing ratio
   end type surface_state_t

   !---~---
   !   CAS <-> atmosphere boundary: the canopy-air box (its dry-air mass, its conductances to the
   ! atmosphere and the reference-level state, the box kernel's own record), the surface-layer
   ! inputs a per-stage re-solve needs, and the biotic CO2 source. Plain scalars, so a stage
   ! can copy it and override the conductances.
   !---~---
   type :: cas_boundary_t
      type(cas_env_t) :: box   ! its sources are each evaluation's, set where the box is advanced
      !---~---
      !   The box's conductances are the state^n values, which seed the march and the diagnostics; a stage
      ! re-solves them at its own canopy-air state (docs/science/numerical_scheme.md §2, item 3;
      ! docs/science/canopy_aerodynamics.md §2). mo_live says env and the roughness below are set: it
      ! is false for a hand-built record, which supplies its own conductances (a re-solve from
      ! unset roughness and wind would not converge), true from build_frozen, and false
      ! again in ESDIRK2's stage copy once refreshed, so the Newton's repeated evaluations reuse
      ! it.
      !---~---
      logical :: mo_live = .false.            ! env and the roughness are set => re-solve per evaluation
      type(aero_params_t) :: aero_cfg         ! MO constants (copy; POD)
      type(aero_env_t)    :: env              ! the step's aerodynamic environment: the reference level, the canopy air
      real(wp) :: displace      = 0.0_wp      ! [m] the canopy's displacement height (flow_geom's)
      real(wp) :: rough         = 0.0_wp      ! [m] its roughness length
      real(wp) :: nee_biotic    = 0.0_wp      ! [umol/m2/s] frozen biotic CO2 source (Ra+Rh-GPP)
      !---~---
      !   The canopy air's densities and specific heat, held for the step at its start state: the
      ! moist air's density and specific heat, whose product is the c_p of every sensible flux a
      ! surface gives it, and the dry air's density, which sets its exchange with the atmosphere.
      !---~---
      real(wp) :: rho           = 0.0_wp      ! [kg/m3]   canopy-air (moist) density
      real(wp) :: rho_dry       = 0.0_wp      ! [kg dry air/m3] the density of its dry air
      real(wp) :: cp            = 0.0_wp      ! [J/kg/K]  its specific heat per kg of moist air (moist_air_heat_capacity)
      real(wp) :: press         = 0.0_wp      ! [Pa]      canopy-air pressure
   end type cas_boundary_t

   !---~---
   !   Surface-block tendencies and the diagnostics the ledgers and the plant-water update use
   ! (transp_c is each cohort's leaf water loss).
   !---~---
   type :: surface_tend_t
      real(wp) :: src_enth       = 0.0_wp     ! [W/m2]     summed surface enthalpy source into the CAS
      real(wp) :: src_vap        = 0.0_wp     ! [kg/m2/s]  summed surface vapour source into the CAS
      real(wp) :: g_top          = 0.0_wp     ! [W/m2]     net energy into the soil-top store
      real(wp) :: h_ground       = 0.0_wp     ! [W/m2]     ground sensible flux to the CAS
      real(wp) :: le_ground      = 0.0_wp     ! [W/m2]     ground latent flux to the CAS
      real(wp) :: h_canopy       = 0.0_wp     ! [W/m2]     the leaves' and wood's sensible flux to the CAS
      real(wp) :: coh_rnet       = 0.0_wp     ! [W/m2]     net radiation absorbed by the canopy
      real(wp) :: cond           = 0.0_wp     ! [kg/m2/s]  smooth condensation sink (dew) draining CAS supersat
      real(wp) :: cond_enth      = 0.0_wp     ! [W/m2]     liquid enthalpy the sink debited from the CAS
      real(wp) :: ground_rad     = 0.0_wp     ! [W/m2]     the ground's net radiation, snow's and bare soil's
      real(wp) :: film_cut       = 0.0_wp     ! [kg/m2/s]  the surface water's evaporation its supply cut (reporting)
      type(store_exchange_t) :: stores        ! [W/m2], [kg/m2/s] each surface store's exchange (0 without it)
      integer(ik) :: stack_newton   = 0_ik    ! the ground surface stack's Newton iterations (surface_stack_balance)
      integer(ik) :: stack_fallback = 0_ik    ! 1 if it fell back to Gauss-Seidel sweeps
      integer(ik) :: stack_sweep_cap = 0_ik   ! 1 if those sweeps reached their cap
      real(wp), allocatable :: leaf_temp(:)   ! [K]        diagnosed per-cohort leaf temperature
      real(wp), allocatable :: wood_temp(:)   ! [K]        diagnosed per-cohort wood temperature
      !---~---
      !   The heat that melted each cohort's leaf and wood surface water over the step, froze it if
      ! negative (tissue_energy_balance's latent): its plateau's share of the tissue's energy.
      !---~---
      real(wp), allocatable :: leaf_latent(:), wood_latent(:)   ! [W/m2]
      real(wp), allocatable :: transp_c(:)    ! [kg/m2/s]  per-cohort transpiration demand
      !---~---
      !   Per-cohort surface-water evaporation (dew if negative), the surface water's analogue of
      ! transp_c. Zero when canopy_water_on is off.
      !---~---
      real(wp), allocatable :: leaf_surface_evap(:), wood_surface_evap(:)   ! [kg/m2 ground/s]
   end type surface_tend_t

   !---~---
   !   The prognostic column state the integrators advance: a flat copy of the patch's stores
   ! that the schemes combine and measure as one vector. Plant water is carried as mass; psi
   ! is diagnosed from it once per dt_fast for the pre-pass (docs/science/soil_plant_water.md).
   !---~---
   type :: march_state_t
      real(wp) :: cas_enthalpy = 0.0_wp                    ! [J/kg dry air]
      real(wp) :: cas_mixr     = 0.0_wp                    ! [kg/kg dry air]
      real(wp) :: cas_co2      = 0.0_wp                    ! [umol/mol]
      real(wp) :: soil_energy(n_soil_layer_max) = 0.0_wp   ! [J/m3]   per soil layer
      real(wp) :: theta(n_soil_layer_max)       = 0.0_wp   ! [m3/m3]  per soil layer
      real(wp), allocatable :: leaf_water_mass(:) ! [kg/plant] internal leaf water (ncoh)
      real(wp), allocatable :: wood_water_mass(:) ! [kg/plant] internal wood water (ncoh)
      !---~---
      !   The leaves' and wood's surface water, distinct from the internal water above: it
      ! evaporates with no stomatal resistance. Per m2 of ground, unlike the per-plant fields above.
      !---~---
      real(wp), allocatable :: leaf_surf_water(:) ! [kg/m2 ground] canopy surface water on leaf
      real(wp), allocatable :: wood_surf_water(:) ! [kg/m2 ground] canopy surface water on wood
   end type march_state_t

   !---~---
   !   The surface's source slopes the canopy-air Newton's Jacobian is built from: how the
   ! enthalpy and vapour the surface hands the canopy air respond to the canopy air's enthalpy
   ! and mixing ratio, by forward differences (docs/science/numerical_scheme.md §3, "The stage
   ! Newton"). The stages keep one set over a patch's day; valid says a set is held.
   !---~---
   type :: surface_source_slopes_t
      real(wp) :: dsrc_enth_dh = 0.0_wp   ! [kg/m2/s]     d src_enth / d cas_enthalpy (W/m2 per J/kg)
      real(wp) :: dsrc_enth_dr = 0.0_wp   ! [W/m2]        d src_enth / d cas_mixr
      real(wp) :: dsrc_vap_dh  = 0.0_wp   ! [kg2/J/m2/s]  d src_vap / d cas_enthalpy (kg/m2/s per J/kg)
      real(wp) :: dsrc_vap_dr  = 0.0_wp   ! [kg/m2/s]     d src_vap / d cas_mixr
      logical  :: valid = .false.         ! a set is held
   end type surface_source_slopes_t

   !---~---
   !   Storage one thread's fast step reuses from step to step: the aerodynamic environment, the
   ! soil-plant water network, the frozen record, and the ESDIRK2 march's states and stages,
   ! filled in place and reallocated only when the cohort count changes. The stages are their own record so the
   ! march passes them beside its states. They carry the source slopes their Newton reuses, which
   ! the patch loop clears when each patch's day starts, so a patch never reads another's.
   !---~---
   type :: esdirk2_stages_t
      type(march_state_t) :: y2, base3, y3            ! the ARS(2,2,2) stages
      type(surface_tend_t) :: sf2, sf3                 ! the stages' surface tendencies
      type(surface_source_slopes_t) :: slopes          ! the stage Newton's source slopes, kept over a patch's day
   end type esdirk2_stages_t

   !--- The whole-column tendency vector + diagnostics.
   type :: march_tend_t
      real(wp) :: d_cas_enthalpy = 0.0_wp     ! [J/kg/s]     dh/dt, per kg of dry air
      real(wp) :: d_cas_mixr     = 0.0_wp     ! [kg/kg/s]    dr/dt, per kg of dry air
      real(wp) :: d_cas_co2      = 0.0_wp     ! [umol/mol/s] dC/dt
      !--- The canopy air's conductances to the atmosphere the tendency used, re-solved at the stage's state.
      real(wp) :: g_atm_heat = 0.0_wp, g_atm_vapour = 0.0_wp, g_atm_co2 = 0.0_wp
      real(wp) :: dedt(n_soil_layer_max)   = 0.0_wp   ! [W/m3] dsoil_energy/dt
      real(wp) :: dtheta_dt(n_soil_layer_max) = 0.0_wp! [1/s]  dtheta/dt
      real(wp), allocatable :: d_leaf_water_mass(:)   ! [kg/plant/s] frozen_sapflow - transp(stage)
      real(wp), allocatable :: d_wood_water_mass(:)   ! [kg/plant/s] frozen_uptake  - frozen_sapflow
      !--- The surface water's analogue of d_leaf_water_mass/d_wood_water_mass.
      real(wp), allocatable :: d_leaf_surf_water(:)   ! [kg/m2 ground/s] frozen_intercept_leaf - leaf_surface_evap
      real(wp), allocatable :: d_wood_surf_water(:)   ! [kg/m2 ground/s] frozen_intercept_wood - wood_surface_evap
      real(wp) :: g_top = 0.0_wp, drainage_rate = 0.0_wp
      real(wp) :: g_bottom = 0.0_wp   ! [W/m2] heat across the soil column's bottom face, positive UP
      real(wp), allocatable :: leaf_temp(:)
   end type march_tend_t

   !---~---
   !   ESDIRK2 conservation ledger: per-stage boundary-flux rates (from backward_euler_stage), and
   ! their b-weighted amounts summed over the accepted sub-steps (boundary_flux_t). Since Y3 - y
   ! = (1-gamma)*h*K2 + gamma*h*K3 (docs/science/numerical_scheme.md eq. (1)), the amounts
   ! telescope against the committed store change to machine precision.
   !---~---
   type :: stage_bflux_t                                    ! per-stage RATES
      real(wp) :: cas_enth_in = 0.0_wp, cas_enth_out = 0.0_wp    ! [W/m2]
      real(wp) :: cas_vap_in  = 0.0_wp, cas_vap_out  = 0.0_wp    ! [kg/m2/s]
      real(wp) :: cas_co2_in  = 0.0_wp, cas_co2_out  = 0.0_wp    ! [umol/m2/s]
      real(wp) :: soil_enth_in = 0.0_wp, soil_enth_out = 0.0_wp  ! [W/m2]
      real(wp) :: soil_wat_in  = 0.0_wp, soil_wat_out  = 0.0_wp  ! [kg/m2/s]
      real(wp) :: whole_enth_in = 0.0_wp, whole_enth_out = 0.0_wp! [W/m2]
      real(wp) :: whole_wat_in  = 0.0_wp                         ! [kg/m2/s] (the water out is atm_vap_out)
      real(wp) :: whole_cond    = 0.0_wp                         ! [kg/m2/s] condensate
      real(wp) :: whole_cond_enth = 0.0_wp                       ! [W/m2] its liquid enthalpy at the stage CAS temperature
      type(store_exchange_t) :: stores                           ! [W/m2], [kg/m2/s] each surface store's exchange
      integer(ik) :: stack_newton = 0_ik, stack_fallback = 0_ik   ! the stage's surface stack's work (surface_tend_t's)
      integer(ik) :: stack_sweep_cap = 0_ik                       ! 1 if the stack's sweeps reached their cap
      integer(ik) :: stage_unconverged = 0_ik     ! 1 if the stage's canopy-air Newton did not converge
      integer(ik) :: stage_singular    = 0_ik     ! 1 if it took the singular-Jacobian damped-diagonal step
      integer(ik) :: soil_heat_unconverged = 0_ik ! 1 if the stage's soil-heat Newton did not converge
      real(wp) :: veg_surface_evap = 0.0_wp                      ! [kg/m2/s] leaf and wood surface water evaporated (dew < 0)
      real(wp) :: leaf_dew = 0.0_wp                              ! [kg/m2/s] dew formed on the leaves (> 0)
      real(wp) :: film_cut = 0.0_wp                              ! [kg/m2/s] surface-water evaporation its supply cut
      real(wp) :: h_canopy     = 0.0_wp                          ! [W/m2]    the leaves' and wood's sensible heat to the CAS
      real(wp) :: h_ground     = 0.0_wp                          ! [W/m2]    the ground's (layers, soil) sensible heat to the CAS
      !---~---
      !   Net CAS -> atmosphere export at the ledger's own stage states and conductances: the
      ! reported H and LE (ed_fast_integ_stepper%atm_fluxes; docs/science/numerical_scheme.md §5b).
      !---~---
      real(wp) :: atm_heat_out = 0.0_wp                          ! [W/m2]    g_atm_heat*cp(r_atm)*(T_cas - theta_atm)
      real(wp) :: atm_vap_out  = 0.0_wp                          ! [kg/m2/s] g_atm_vapour*(r_cas - r_atm)
      !---~---
      !   The enthalpy the exported vapour carries (cas_atm_export) and the drainage's: with the
      ! reported H they are all of whole_enth_out, which close_ledgers checks.
      !---~---
      real(wp) :: atm_vap_enth_out = 0.0_wp                      ! [W/m2]    atm_vap_out * h_vapour(T_cas)
      real(wp) :: drain_enth_out   = 0.0_wp                      ! [W/m2]    the drainage's liquid enthalpy
      !---~---
      !   The net radiation the canopy and the ground absorbed, as their balances booked it: the
      ! reported net radiation, which is the two-stream's
      ! (docs/science/vegetation_energy_dynamics.md, "The longwave is held over the step").
      !---~---
      real(wp) :: rad_net = 0.0_wp                               ! [W/m2]
      !---~---
      !   The heat into the soil column through its bottom face, as the stage's soil heat booked it
      ! (+ up, into the column). With the net radiation it is all of whole_enth_in, which
      ! close_ledgers checks.
      !---~---
      real(wp) :: heat_bottom = 0.0_wp                           ! [W/m2]
   end type stage_bflux_t

   !---~---
   !   The boundary-flux amounts of a step or a sub-step: the column's (boundary_amounts_t, plain,
   ! so one assignment resets them) and each cohort's (boundary_flux_t, which extends them, its
   ! arrays sized by bflux_zero and ensure_bflux_cohorts and kept from step to step).
   !---~---
   type :: boundary_amounts_t                               ! accumulated AMOUNTS (J/m2, kg/m2, umol/m2)
      real(wp) :: cas_enth_in = 0.0_wp, cas_enth_out = 0.0_wp
      real(wp) :: cas_vap_in  = 0.0_wp, cas_vap_out  = 0.0_wp
      real(wp) :: cas_co2_in  = 0.0_wp, cas_co2_out  = 0.0_wp
      real(wp) :: soil_enth_in = 0.0_wp, soil_enth_out = 0.0_wp
      real(wp) :: soil_wat_in  = 0.0_wp, soil_wat_out  = 0.0_wp
      real(wp) :: whole_enth_in = 0.0_wp, whole_enth_out = 0.0_wp
      real(wp) :: whole_wat_in  = 0.0_wp   ! [kg/m2] (the water out is atm_vap_out)
      !---~---
      !   Condensate, apart from the vapour export: dew and fog land inside the column, and the
      ! update puts them in the water layer.
      !---~---
      real(wp) :: whole_cond    = 0.0_wp   ! [kg/m2] condensed vapour over the step (>= 0)
      !---~---
      !   ...and the liquid enthalpy it left the CAS with, b-weighted at each stage's own CAS
      ! temperature, as surface_derivs debited it; the deposit carries this, not u_liq(T_end).
      !---~---
      real(wp) :: whole_cond_enth = 0.0_wp ! [J/m2]
      !--- Each surface store's exchange over the step [J/m2, kg/m2], which the update commits to it.
      type(store_exchange_t) :: stores
      integer(ik) :: stack_newton = 0_ik, stack_fallback = 0_ik   ! the stages' surface stack's work, summed
      integer(ik) :: stack_sweep_cap = 0_ik, stage_unconverged = 0_ik, stage_singular = 0_ik   ! the stages' counts, summed
      integer(ik) :: soil_heat_unconverged = 0_ik
      real(wp) :: veg_surface_evap    = 0.0_wp    ! [kg/m2] leaf and wood surface water evaporated (dew < 0)
      real(wp) :: leaf_dew            = 0.0_wp    ! [kg/m2] dew formed on the leaves
      real(wp) :: film_cut            = 0.0_wp    ! [kg/m2] surface-water evaporation its supply cut (an adjustment)
      real(wp) :: h_canopy     = 0.0_wp    ! [J/m2]  the leaves' and wood's sensible heat to the CAS
      real(wp) :: h_ground     = 0.0_wp    ! [J/m2]  the ground's (its layers, soil) sensible heat to the CAS
      real(wp) :: atm_heat_out = 0.0_wp    ! [J/m2]  net CAS -> atmosphere sensible-heat export (reported H)
      real(wp) :: atm_vap_out  = 0.0_wp    ! [kg/m2] net CAS -> atmosphere vapour export (reported LE / L_v)
      real(wp) :: atm_vap_enth_out = 0.0_wp   ! [J/m2] the enthalpy that vapour carried
      real(wp) :: drain_enth_out   = 0.0_wp   ! [J/m2] the drainage's liquid enthalpy
      real(wp) :: rad_net      = 0.0_wp    ! [J/m2]  net radiation the canopy and the ground booked (reported)
      real(wp) :: heat_bottom  = 0.0_wp    ! [J/m2]  heat into the soil column through its bottom (reported)
   end type boundary_amounts_t

   type, extends(boundary_amounts_t) :: boundary_flux_t
      !---~---
      !   Per-cohort tissue-temperature time integrals [K*s], b-weighted over the stages and summed
      ! over the accepted sub-steps. A tissue's energy is committed from this time average, the
      ! complement of what the canopy air received (docs/science/numerical_scheme.md §5b).
      !---~---
      real(wp), allocatable :: tissue_leaf_int(:), tissue_wood_int(:)   ! [K*s]
      real(wp), allocatable :: tissue_leaf_latent(:), tissue_wood_latent(:)   ! [J/m2] the same for the latent heat
      !---~---
      !   Each cohort's transpiration over the step [kg/m2 ground], b-weighted the same way: the
      ! water its leaves were debited and the canopy air credited, which the diagnostics report.
      !---~---
      real(wp), allocatable :: transp_coh(:)
   end type boundary_flux_t

contains

   !---~---
   !   The state's fields, listed once. The integrator's bookkeeping works on one flat array per
   ! state; the three routines below are the only ones that name march_state_t's fields, and
   ! state_entry_rules the only one that says how each is treated. Fortran cannot check that a
   ! field is listed, so test_fast_integ_kernels runs every field through every combinator.
   ! Layout: CAS enthalpy, mixing ratio, CO2 | soil energy (1:nsl) | soil water (1:nsl) |
   !   per cohort: leaf, wood water | per cohort: leaf, wood surface water
   !---~---
   pure subroutine state_to_array(y, n, nsl, v)
      type(march_state_t), intent(in)  :: y
      integer(ik),          intent(in)  :: n, nsl
      real(wp),             intent(out) :: v(:)   ! the whole layout, or its counted_length(nsl) leading entries
      integer(ik) :: i, o
      v(1) = y%cas_enthalpy
      v(2) = y%cas_mixr
      v(3) = y%cas_co2
      v(4:3+nsl)       = y%soil_energy(1:nsl)
      if (size(v, kind=ik) == counted_length(nsl)) return
      v(4+nsl:3+2*nsl) = y%theta(1:nsl)
      o = 3_ik + 2_ik*nsl
      do i = 1_ik, n
         v(o+2*i-1) = y%leaf_water_mass(i)
         v(o+2*i) = y%wood_water_mass(i)
      end do
      o = o + 2_ik*n
      do i = 1_ik, n
         v(o+2*i-1) = y%leaf_surf_water(i)
         v(o+2*i) = y%wood_surf_water(i)
      end do
   end subroutine state_to_array

   !---~---
   !   The inverse. The per-cohort arrays are allocated only when they are missing or of another
   ! length, so a state reused from call to call is filled in place. Soil layers past nsl are 0.
   !---~---
   pure subroutine array_to_state(v, n, nsl, y)
      real(wp),             intent(in)    :: v(:)
      integer(ik),          intent(in)    :: n, nsl
      type(march_state_t), intent(inout) :: y
      integer(ik) :: i, o
      call ensure_cohort_arrays(y, n)
      y%cas_enthalpy = v(1)
      y%cas_mixr = v(2)
      y%cas_co2 = v(3)
      y%soil_energy = 0.0_wp
      y%theta = 0.0_wp
      y%soil_energy(1:nsl) = v(4:3+nsl)
      y%theta(1:nsl)       = v(4+nsl:3+2*nsl)
      o = 3_ik + 2_ik*nsl
      do i = 1_ik, n
         y%leaf_water_mass(i) = v(o+2*i-1)
         y%wood_water_mass(i) = v(o+2*i)
      end do
      o = o + 2_ik*n
      do i = 1_ik, n
         y%leaf_surf_water(i) = v(o+2*i-1)
         y%wood_surf_water(i) = v(o+2*i)
      end do
   end subroutine array_to_state

   !--- A tendency in the same layout.
   pure subroutine tend_to_array(k, n, nsl, v)
      type(march_tend_t), intent(in)  :: k
      integer(ik),         intent(in)  :: n, nsl
      real(wp),            intent(out) :: v(:)
      integer(ik) :: i, o
      v(1) = k%d_cas_enthalpy
      v(2) = k%d_cas_mixr
      v(3) = k%d_cas_co2
      v(4:3+nsl)       = k%dedt(1:nsl)
      v(4+nsl:3+2*nsl) = k%dtheta_dt(1:nsl)
      o = 3_ik + 2_ik*nsl
      do i = 1_ik, n
         v(o+2*i-1) = k%d_leaf_water_mass(i)
         v(o+2*i) = k%d_wood_water_mass(i)
      end do
      o = o + 2_ik*n
      do i = 1_ik, n
         v(o+2*i-1) = k%d_leaf_surf_water(i)
         v(o+2*i) = k%d_wood_surf_water(i)
      end do
   end subroutine tend_to_array

   !---~---
   !   How entry j of the flat array is treated: norm_group, its group's tolerances (0: none), and
   ! in_embedded_error, whether the march integrates it and so has an error to measure: the
   ! canopy air and the soil heat. The soil and plant water move at the water network's fixed
   ! rate on both schemes, and the surface water by operator-split maps, so their
   ! embedded difference is structurally zero: it is set to 0, not left as rounding noise, and
   ! the norm leaves them out.
   !---~---
   pure subroutine state_entry_rules(j, n, nsl, norm_group, in_embedded_error)
      integer(ik), intent(in)  :: j, n, nsl
      integer(ik), intent(out) :: norm_group
      logical,     intent(out) :: in_embedded_error
      integer(ik) :: o
      o = 3_ik + 2_ik*nsl
      if (j == 1_ik) then
         norm_group = GRP_ENTH
         in_embedded_error = .true.
      else if (j == 2_ik) then
         norm_group = GRP_MIXR
         in_embedded_error = .true.
      else if (j == 3_ik) then
         norm_group = GRP_CO2
         in_embedded_error = .true.
      else if (j <= counted_length(nsl)) then
         norm_group = GRP_SE
         in_embedded_error = .true.
      else if (j <= o) then
         norm_group = GRP_THETA
         in_embedded_error = .false.
      else if (j <= o + 2_ik*n) then
         norm_group = merge(GRP_LEAF_W, GRP_WOOD_W, mod(j - o, 2_ik) == 1_ik)
         in_embedded_error = .false.
      else
         norm_group = 0_ik
         in_embedded_error = .false.         ! surface water
      end if
   end subroutine state_entry_rules

   !---~---
   !   How many of the layout's entries the embedded error counts (state_entry_rules): they lead
   ! it, the canopy air's and the soil energy's, so the error norm packs those alone.
   !---~---
   pure integer(ik) function counted_length(nsl)
      integer(ik), intent(in) :: nsl
      counted_length = 3_ik + nsl
   end function counted_length

   !--- Allocate a state's per-cohort arrays for n cohorts, unless they already are.
   pure subroutine ensure_cohort_arrays(y, n)
      type(march_state_t), intent(inout) :: y
      integer(ik),          intent(in)    :: n
      if (allocated(y%leaf_water_mass) .and. allocated(y%wood_water_mass) .and.                   &
          allocated(y%leaf_surf_water) .and. allocated(y%wood_surf_water)) then
         if (size(y%leaf_water_mass) == n .and. size(y%wood_water_mass) == n .and.               &
             size(y%leaf_surf_water) == n .and. size(y%wood_surf_water) == n) return
      end if
      if (allocated(y%leaf_water_mass)) deallocate(y%leaf_water_mass)
      if (allocated(y%wood_water_mass)) deallocate(y%wood_water_mass)
      if (allocated(y%leaf_surf_water)) deallocate(y%leaf_surf_water)
      if (allocated(y%wood_surf_water)) deallocate(y%wood_surf_water)
      allocate(y%leaf_water_mass(n), y%wood_water_mass(n), y%leaf_surf_water(n), y%wood_surf_water(n))
   end subroutine ensure_cohort_arrays

   !--- The combinators, on the flat array. Each fills its output in place.
   !--- copy: y_stage = y.
   pure subroutine state_init(y, n, nsl, y_stage)
      type(march_state_t), intent(in)    :: y
      integer(ik),          intent(in)    :: n, nsl
      type(march_state_t), intent(inout) :: y_stage
      real(wp) :: v(3_ik + 2_ik*nsl + 4_ik*n)
      call state_to_array(y, n, nsl, v)
      call array_to_state(v, n, nsl, y_stage)
   end subroutine state_init

   !---~---
   !   y_stage = y_stage + a*k, in place; a stage of several k's is state_init and repeated
   ! state_accum.
   !---~---
   pure subroutine state_accum(y_stage, a, k, n, nsl)
      type(march_state_t), intent(inout) :: y_stage
      real(wp),             intent(in)    :: a
      type(march_tend_t),  intent(in)    :: k
      integer(ik),          intent(in)    :: n, nsl
      real(wp) :: vy(3_ik + 2_ik*nsl + 4_ik*n), vk(3_ik + 2_ik*nsl + 4_ik*n)
      call state_to_array(y_stage, n, nsl, vy)
      call tend_to_array(k, n, nsl, vk)
      vy = vy + a * vk
      call array_to_state(vy, n, nsl, y_stage)
   end subroutine state_accum

   !---~---
   !   Ledger helpers: b-weight two stage rates into amounts over dt (weights (1-gamma, gamma)
   ! times dt); zero an accumulator; add one sub-step's amounts.
   !---~---
   pure subroutine bflux_bweight(acc, s2, s3, dt, gam)
      type(boundary_amounts_t), intent(out) :: acc
      type(stage_bflux_t),  intent(in)  :: s2, s3
      real(wp),             intent(in)  :: dt, gam
      real(wp) :: b2, b3
      b2 = (1.0_wp - gam) * dt
      b3 = gam * dt
      acc%cas_enth_in   = b2*s2%cas_enth_in   + b3*s3%cas_enth_in
      acc%cas_enth_out  = b2*s2%cas_enth_out  + b3*s3%cas_enth_out
      acc%cas_vap_in    = b2*s2%cas_vap_in    + b3*s3%cas_vap_in
      acc%cas_vap_out   = b2*s2%cas_vap_out   + b3*s3%cas_vap_out
      acc%cas_co2_in    = b2*s2%cas_co2_in    + b3*s3%cas_co2_in
      acc%cas_co2_out   = b2*s2%cas_co2_out   + b3*s3%cas_co2_out
      acc%soil_enth_in  = b2*s2%soil_enth_in  + b3*s3%soil_enth_in
      acc%soil_enth_out = b2*s2%soil_enth_out + b3*s3%soil_enth_out
      acc%soil_wat_in   = b2*s2%soil_wat_in   + b3*s3%soil_wat_in
      acc%soil_wat_out  = b2*s2%soil_wat_out  + b3*s3%soil_wat_out
      acc%whole_enth_in = b2*s2%whole_enth_in + b3*s3%whole_enth_in
      acc%whole_enth_out= b2*s2%whole_enth_out+ b3*s3%whole_enth_out
      acc%whole_wat_in  = b2*s2%whole_wat_in  + b3*s3%whole_wat_in
      acc%whole_cond    = b2*s2%whole_cond    + b3*s3%whole_cond
      acc%whole_cond_enth = b2*s2%whole_cond_enth + b3*s3%whole_cond_enth
      acc%stores%energy_in  = b2*s2%stores%energy_in  + b3*s3%stores%energy_in
      acc%stores%vapour_out = b2*s2%stores%vapour_out + b3*s3%stores%vapour_out
      acc%stores%buried_heat = b2*s2%stores%buried_heat + b3*s3%stores%buried_heat
      acc%stack_newton      = s2%stack_newton + s3%stack_newton
      acc%stack_fallback    = s2%stack_fallback + s3%stack_fallback
      acc%stack_sweep_cap   = s2%stack_sweep_cap + s3%stack_sweep_cap
      acc%stage_unconverged = s2%stage_unconverged + s3%stage_unconverged
      acc%stage_singular    = s2%stage_singular + s3%stage_singular
      acc%soil_heat_unconverged = s2%soil_heat_unconverged + s3%soil_heat_unconverged
      acc%veg_surface_evap = b2*s2%veg_surface_evap + b3*s3%veg_surface_evap
      acc%leaf_dew         = b2*s2%leaf_dew + b3*s3%leaf_dew
      acc%film_cut         = b2*s2%film_cut + b3*s3%film_cut
      acc%h_canopy      = b2*s2%h_canopy      + b3*s3%h_canopy
      acc%h_ground      = b2*s2%h_ground      + b3*s3%h_ground
      acc%atm_heat_out  = b2*s2%atm_heat_out  + b3*s3%atm_heat_out
      acc%atm_vap_out   = b2*s2%atm_vap_out   + b3*s3%atm_vap_out
      acc%atm_vap_enth_out = b2*s2%atm_vap_enth_out + b3*s3%atm_vap_enth_out
      acc%drain_enth_out   = b2*s2%drain_enth_out   + b3*s3%drain_enth_out
      acc%rad_net       = b2*s2%rad_net       + b3*s3%rad_net
      acc%heat_bottom   = b2*s2%heat_bottom   + b3*s3%heat_bottom
   end subroutine bflux_bweight

   !--- Every amount of n cohorts zero, the per-cohort arrays kept when they already hold n.
   pure subroutine bflux_zero(acc, n)
      type(boundary_flux_t), intent(inout) :: acc
      integer(ik),           intent(in)    :: n
      call amounts_zero(acc%boundary_amounts_t)
      call ensure_bflux_cohorts(acc, n)
      acc%tissue_leaf_int = 0.0_wp
      acc%tissue_wood_int = 0.0_wp
      acc%tissue_leaf_latent = 0.0_wp
      acc%tissue_wood_latent = 0.0_wp
      acc%transp_coh = 0.0_wp
   end subroutine bflux_zero

   !--- Every amount zero, by intent(out) (an empty constructor is a docs/building.md trap).
   pure subroutine amounts_zero(acc)
      type(boundary_amounts_t), intent(out) :: acc
   end subroutine amounts_zero

   !--- The per-cohort arrays of n cohorts, kept when they already hold n; their values are the caller's to set.
   pure subroutine ensure_bflux_cohorts(acc, n)
      type(boundary_flux_t), intent(inout) :: acc
      integer(ik),           intent(in)    :: n
      if (allocated(acc%tissue_leaf_int)) then
         if (size(acc%tissue_leaf_int, kind=ik) == n) return
         deallocate(acc%tissue_leaf_int, acc%tissue_wood_int, acc%transp_coh, acc%tissue_leaf_latent,           &
                    acc%tissue_wood_latent)
      end if
      allocate(acc%tissue_leaf_int(n), acc%tissue_wood_int(n), acc%transp_coh(n))
      allocate(acc%tissue_leaf_latent(n), acc%tissue_wood_latent(n))
   end subroutine ensure_bflux_cohorts

   pure subroutine bflux_add(acc, s)
      type(boundary_flux_t), intent(inout) :: acc
      type(boundary_flux_t), intent(in)    :: s
      acc%cas_enth_in   = acc%cas_enth_in   + s%cas_enth_in
      acc%cas_enth_out  = acc%cas_enth_out  + s%cas_enth_out
      acc%cas_vap_in    = acc%cas_vap_in    + s%cas_vap_in
      acc%cas_vap_out   = acc%cas_vap_out   + s%cas_vap_out
      acc%cas_co2_in    = acc%cas_co2_in    + s%cas_co2_in
      acc%cas_co2_out   = acc%cas_co2_out   + s%cas_co2_out
      acc%soil_enth_in  = acc%soil_enth_in  + s%soil_enth_in
      acc%soil_enth_out = acc%soil_enth_out + s%soil_enth_out
      acc%soil_wat_in   = acc%soil_wat_in   + s%soil_wat_in
      acc%soil_wat_out  = acc%soil_wat_out  + s%soil_wat_out
      acc%whole_enth_in = acc%whole_enth_in + s%whole_enth_in
      acc%whole_enth_out= acc%whole_enth_out+ s%whole_enth_out
      acc%whole_wat_in  = acc%whole_wat_in  + s%whole_wat_in
      acc%whole_cond    = acc%whole_cond    + s%whole_cond
      acc%whole_cond_enth = acc%whole_cond_enth + s%whole_cond_enth
      acc%stores%energy_in  = acc%stores%energy_in  + s%stores%energy_in
      acc%stores%vapour_out = acc%stores%vapour_out + s%stores%vapour_out
      acc%stores%buried_heat = acc%stores%buried_heat + s%stores%buried_heat
      acc%stack_newton      = acc%stack_newton + s%stack_newton
      acc%stack_fallback    = acc%stack_fallback + s%stack_fallback
      acc%stack_sweep_cap   = acc%stack_sweep_cap + s%stack_sweep_cap
      acc%stage_unconverged = acc%stage_unconverged + s%stage_unconverged
      acc%stage_singular    = acc%stage_singular + s%stage_singular
      acc%soil_heat_unconverged = acc%soil_heat_unconverged + s%soil_heat_unconverged
      acc%veg_surface_evap = acc%veg_surface_evap + s%veg_surface_evap
      acc%leaf_dew         = acc%leaf_dew + s%leaf_dew
      acc%film_cut         = acc%film_cut + s%film_cut
      acc%h_canopy      = acc%h_canopy      + s%h_canopy
      acc%h_ground      = acc%h_ground      + s%h_ground
      acc%atm_heat_out  = acc%atm_heat_out  + s%atm_heat_out
      acc%atm_vap_out   = acc%atm_vap_out   + s%atm_vap_out
      acc%atm_vap_enth_out = acc%atm_vap_enth_out + s%atm_vap_enth_out
      acc%drain_enth_out   = acc%drain_enth_out   + s%drain_enth_out
      acc%rad_net       = acc%rad_net       + s%rad_net
      acc%heat_bottom   = acc%heat_bottom   + s%heat_bottom
      !---~---
      !   Only accepted sub-steps reach here, so the tissue integrals cover the same sub-steps as
      ! every other amount.
      !---~---
      if (allocated(acc%tissue_leaf_int) .and. allocated(s%tissue_leaf_int)) then
         acc%tissue_leaf_int = acc%tissue_leaf_int + s%tissue_leaf_int
         acc%tissue_wood_int = acc%tissue_wood_int + s%tissue_wood_int
      end if
      if (allocated(acc%tissue_leaf_latent) .and. allocated(s%tissue_leaf_latent)) then
         acc%tissue_leaf_latent = acc%tissue_leaf_latent + s%tissue_leaf_latent
         acc%tissue_wood_latent = acc%tissue_wood_latent + s%tissue_wood_latent
      end if
      if (allocated(acc%transp_coh) .and. allocated(s%transp_coh)) acc%transp_coh = acc%transp_coh + s%transp_coh
   end subroutine bflux_add

   !---~---
   !   out = (1-b)*y + b*Y2, the ARS stage-3 extrapolation base (b = (1-gamma)/gamma,
   ! docs/science/numerical_scheme.md eq. (1)). The plant water, the surface water and the pond are
   ! frozen through the stages, so for them this is y again (up to rounding).
   !---~---
   pure subroutine state_extrap(y, b, Y2, n, nsl, out)
      type(march_state_t), intent(in)    :: y, Y2
      real(wp),             intent(in)    :: b
      integer(ik),          intent(in)    :: n, nsl
      type(march_state_t), intent(inout) :: out
      real(wp) :: vy(3_ik + 2_ik*nsl + 4_ik*n), v2(3_ik + 2_ik*nsl + 4_ik*n)
      call state_to_array(y, n, nsl, vy)
      call state_to_array(Y2, n, nsl, v2)
      vy = (1.0_wp - b)*vy + b*v2
      call array_to_state(vy, n, nsl, out)
   end subroutine state_extrap

   !---~---
   !   Clamp a stage input's CAS enthalpy and mixing ratio into a wide physical range, so an
   ! overshoot (RK45's stages, ESDIRK2's extrapolated base) cannot reach a temperature where qsat
   ! overflows. A state in range is left as it is, bit for bit; one out of range keeps its
   ! temperature (clamped) at its clamped mixing ratio. nfire counts the calls that moved the state
   ! (WORK_CLAMP_STAGE).
   !---~---
   pure subroutine clamp_cas(s, nfire)
      type(march_state_t), intent(inout) :: s
      integer(ik), optional, intent(inout) :: nfire
      call clamp_cas_point(s%cas_enthalpy, s%cas_mixr, nfire)
   end subroutine clamp_cas

   !---~---
   !   clamp_cas on a canopy air alone, its enthalpy [J/kg dry air] and mixing ratio [kg/kg dry
   ! air]. The mixing ratio's upper bound is that of a specific humidity of 0.06.
   !---~---
   pure subroutine clamp_cas_point(enthalpy, mixr, nfire)
      real(wp),              intent(inout) :: enthalpy, mixr
      integer(ik), optional, intent(inout) :: nfire
      real(wp) :: t, mixr_c
      real(wp), parameter :: MIXR_LO = 1.0e-8_wp, MIXR_HI = 0.06_wp / (1.0_wp - 0.06_wp)
      mixr_c = min(max(mixr, MIXR_LO), MIXR_HI)
      t      = cas_enthalpy_to_temp(enthalpy, mixr_c)
      if (mixr_c == mixr .and. t >= STATE_TEMP_MIN .and. t <= STATE_TEMP_MAX) return
      t        = min(max(t, STATE_TEMP_MIN), STATE_TEMP_MAX)
      mixr     = mixr_c
      enthalpy = cas_temp_to_enthalpy(t, mixr_c)
      if (present(nfire)) nfire = nfire + 1_ik
   end subroutine clamp_cas_point

   !---~---
   !   The canopy air a stage is evaluated at when its base is the extrapolation (1 - b) y + b Y2 of
   ! two states: the mixing ratio and the temperature each extrapolated in their logarithm, r = r_y
   ! (r_2 / r_y)^b and T = T_y (T_2 / T_y)^b, so both stay positive for any b and the
   ! extrapolation cannot reach a mixing ratio below dry or a temperature below zero, as a straight
   ! line through the two can. The enthalpy follows from the two. It equals the straight line to
   ! the second order in the stage's relative change. Where a logarithm is undefined (a state that
   ! is not positive in mixing ratio or temperature) there is no extrapolation to form, and the stage
   ! is evaluated at Y2 itself; nfall counts those calls.
   !---~---
   pure subroutine cas_extrapolate(y, y2, b, enthalpy, mixr, nfall)
      type(march_state_t),   intent(in)    :: y, y2
      real(wp),              intent(in)    :: b           ! [-] the extrapolation weight
      real(wp),              intent(out)   :: enthalpy    ! [J/kg dry air]
      real(wp),              intent(out)   :: mixr        ! [kg/kg dry air]
      integer(ik), optional, intent(inout) :: nfall
      real(wp) :: t_y, t_2, t_e
      t_y = cas_enthalpy_to_temp(y%cas_enthalpy, y%cas_mixr)
      t_2 = cas_enthalpy_to_temp(y2%cas_enthalpy, y2%cas_mixr)
      if (y%cas_mixr > 0.0_wp .and. y2%cas_mixr > 0.0_wp .and. t_y > 0.0_wp .and. t_2 > 0.0_wp) then
         mixr     = y%cas_mixr * (y2%cas_mixr / y%cas_mixr) ** b
         t_e      = t_y * (t_2 / t_y) ** b
         enthalpy = cas_temp_to_enthalpy(t_e, mixr)
      else
         mixr     = y2%cas_mixr
         enthalpy = y2%cas_enthalpy
         if (present(nfall)) nfall = nfall + 1_ik
      end if
   end subroutine cas_extrapolate

   !---~---
   !   Is a temperature at or beyond a state bound? Within a microkelvin counts as at it, since a
   ! clamped canopy air's temperature comes back from its enthalpy a few bits off the bound.
   !---~---
   elemental logical function at_temp_bound(t)
      real(wp), intent(in) :: t
      real(wp), parameter :: AT_BOUND = 1.0e-6_wp   ! [K]
      at_temp_bound = t <= STATE_TEMP_MIN + AT_BOUND .or. t >= STATE_TEMP_MAX - AT_BOUND
   end function at_temp_bound

   !---~---
   !   The embedded error estimate of the ARS(2,2,2) step, err = (Y3 - base3) - (Y2 - y)
   ! (docs/science/numerical_scheme.md eq. (2)), for the entries state_entry_rules counts, and
   ! 0 for the rest.
   !---~---
   pure subroutine state_err_diff(Y3, base3, Y2, y, n, nsl, err)
      type(march_state_t), intent(in)    :: Y3, base3, Y2, y
      integer(ik),          intent(in)    :: n, nsl
      type(march_state_t), intent(inout) :: err
      real(wp)    :: v3(3_ik + 2_ik*nsl + 4_ik*n), vb(3_ik + 2_ik*nsl + 4_ik*n)
      real(wp)    :: v2(3_ik + 2_ik*nsl + 4_ik*n), vy(3_ik + 2_ik*nsl + 4_ik*n)
      integer(ik) :: j, grp
      logical     :: counted
      call state_to_array(Y3, n, nsl, v3)
      call state_to_array(base3, n, nsl, vb)
      call state_to_array(Y2, n, nsl, v2)
      call state_to_array(y, n, nsl, vy)
      do j = 1_ik, size(v3, kind=ik)
         call state_entry_rules(j, n, nsl, grp, counted)
         if (counted) then
            v3(j) = (v3(j) - vb(j)) - (v2(j) - vy(j))
         else
            v3(j) = 0.0_wp
         end if
      end do
      call array_to_state(v3, n, nsl, err)
   end subroutine state_err_diff

   !--- out = a - b, the state difference that forms the low-order embedded solution.
   pure subroutine state_sub(a, b, n, nsl, out)
      type(march_state_t), intent(in)    :: a, b
      integer(ik),          intent(in)    :: n, nsl
      type(march_state_t), intent(inout) :: out
      real(wp) :: va(3_ik + 2_ik*nsl + 4_ik*n), vb(3_ik + 2_ik*nsl + 4_ik*n)
      call state_to_array(a, n, nsl, va)
      call state_to_array(b, n, nsl, vb)
      va = va - vb
      call array_to_state(va, n, nsl, out)
   end subroutine state_sub

   !---~---
   !   A state for n cohorts with every field zero, filled in place, so the step-size norm can
   ! read an error that is already a difference (state_wrms_grouped takes two states).
   !---~---
   pure subroutine state_zero(n, nsl, z)
      integer(ik),          intent(in)    :: n, nsl
      type(march_state_t), intent(inout) :: z
      real(wp) :: v(3_ik + 2_ik*nsl + 4_ik*n)
      v = 0.0_wp
      call array_to_state(v, n, nsl, z)
   end subroutine state_zero

   !---~---
   !   Re-diagnose every layer's temperature and liquid fraction from the committed energy + water,
   ! each layer's inversion starting from soil_temp's value on entry (the step's start).
   !---~---
   pure subroutine diagnose_soil_temps(y_out, profile, nsl, soil_temp, soil_fliq)
      type(march_state_t), intent(in)    :: y_out
      type(soil_profile_t), intent(in)    :: profile
      integer(ik),          intent(in)    :: nsl
      real(wp),             intent(inout) :: soil_temp(:), soil_fliq(:)
      integer(ik) :: k
      do k = 1_ik, nsl
         call porous_layer_temp(y_out%soil_energy(k), y_out%theta(k), profile%dry_heat_capacity(k),             &
                              profile%layer_curve(k), soil_temp(k), soil_fliq(k), first_temp=soil_temp(k))
      end do
   end subroutine diagnose_soil_temps

end module ed_fast_integ_march
