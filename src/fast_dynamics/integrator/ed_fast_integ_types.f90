! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_fast_integ_types -- the fast loop's records. What fast_step takes besides the
! configuration and the site: the static state (the patch's cohorts and what they fix for
! the slow step), the dynamic state it advances, the forcing, the output (the step report,
! the aerodynamics, the per-cohort fluxes) and the workspace, with the work counters; and the
! frozen record (frozen_t) the step's evaluations read. The march state and its arithmetic
! are ed_fast_integ_march's, the soil-plant water network's records
! ed_fast_integ_water_types' (docs/science/numerical_scheme.md §2-§3).
!---~---
module ed_fast_integ_types
   use ed_kinds, only : wp, ik
   use ed_constants, only : n_soil_layer_max
   use ed_ground_surface_params, only : N_POROUS, N_SURFACE
   use ed_pft_params, only : leaf_photo_table_t
   use ed_patch_state_vars,   only : cas_state_t, soil_state_t, soil_carbon_state_t,      &
                                     ground_surface_state_t, ground_store_t, set_cas_air
   use ed_biogeochem_params,   only : N_SOIL_POOL
   use ed_budget_check, only : budget_t
   use ed_correction_register, only : correction_register_t
   use ed_solve_counts, only : solve_counts_t
   use ed_phase_timers, only : phase_times_t
   use ed_canopy_aerodynamics, only : aero_args_t, aero_out_t, ensure_aero_out_capacity
   use ed_plant_energy,   only : plant_energy_env_t
   use ed_canopy_water,   only : canopy_water_out_t
   use ed_surface, only : surface_env_t
   use ed_water_layer, only : water_stage_out_t
   use ed_diag_vars, only : N_CO_FAST_ROWS
   use ed_state_defaults,    only : UNSET_NEGATIVE
   use ed_fast_integ_march,      only : cas_boundary_t, esdirk2_stages_t, march_state_t
   use ed_fast_integ_water_types, only : plant_water_t, root_zone_t, soil_hydrology_t, water_drive_t, &
                                        water_work_t
   implicit none
   private

   public :: fast_static_state_t, fast_dynamic_state_t, fast_forcing_t, fast_output_t, fast_workspace_t
   public :: step_report_t, step_ledgers_t, step_exports_t, split_fails
   public :: WORK_INTEG_STEPS, WORK_INTEG_REJECT, WORK_WATER_NSUB, WORK_WATER_NEWTON, WORK_WATER_REJECT, &
             WORK_WATER_NFAIL, WORK_RK45_RESCUE, WORK_CLAMP_STAGE, WORK_WATER_FORCED_NEWTON, &
             WORK_WATER_FORCED_FAST, WORK_WATER_FORCED_CUT, WORK_WATER_FORCED_COHORT, &
             WORK_WATER_NODE_UNSOLVED, WORK_WATER_FAST_POND, WORK_WATER_FAST_SLOT, WORK_WATER_FAST_LAYER, &
             WORK_WATER_CUT_POND, WORK_WATER_CUT_SLOT, WORK_WATER_CUT_LAYER, WORK_STACK_NEWTON, &
             WORK_STACK_FALLBACK, WORK_WATER_FORCED_HELD, WORK_WATER_LINE_SEARCH, WORK_WATER_BLOCK_SWEEP, &
             WORK_WATER_HELD_OUT, N_WORK, WORK_STAGE_UNCONVERGED, WORK_STAGE_SINGULAR, &
             WORK_MARCH_FLOOR_ERROR, WORK_MARCH_NONFINITE, WORK_MARCH_TRIAL_CAP, WORK_SOIL_HEAT_UNCONVERGED, &
             WORK_STACK_SWEEP_CAP, WORK_AERO_USTAR_FLOOR, WORK_AERO_ZETA_HELD, WORK_AERO_WIND_FLOOR, &
             WORK_AERO_GROUND_STAB_CAP, WORK_AERO_COHORT_WIND_FLOOR, WORK_AERO_GBH_FLOOR, WORK_LEAF_AT_G0, &
             WORK_LEAF_VPD_FLOOR, WORK_LEAF_UNCONVERGED, WORK_WATER_NEG_READ, WORK_TISSUE_OVERFULL, WORK_AERO_REF_HEIGHT_FLOOR
   public :: ensure_static_capacity, ensure_dynamic_capacity, ensure_forcing_capacity, ensure_output_capacity
   public :: ensure_report_records
   public :: frozen_t
   public :: alloc_static_state, alloc_dynamic_state   ! used only by the tests

   !---~---
   !   The step's state of the patch's cohorts and everything else a fast step reads that is fixed
   ! for the slow step, gathered once per patch (gather_patch): each cohort's structure and slow-
   ! varying traits, the canopy geometry and the canopy-air top, the slow loop's daily inputs,
   ! and the site's leaf table.
   !---~---
   type :: fast_static_state_t
      integer(ik)              :: n = 0_ik
      integer(ik), allocatable :: pft(:)                       ! PFT index (into the PFT table)
      !---~---
      !   The cohorts from the ground up: order(k) is the k-th lowest (ascending_order of height). The
      ! cohorts are gathered tallest first; the radiation and the aerodynamics take them bottom to
      ! top, so the order is formed once, with the heights, and both read it.
      !---~---
      integer(ik), allocatable :: order(:)
      real(wp),    allocatable :: lai(:), wai(:), height(:)
      real(wp),    allocatable :: exposed(:)   ! [-] the share of the crown above the snow pack (lai, wai carry it)
      real(wp),    allocatable :: wai_whole(:) ! [m2/m2] the whole crown's wood area index, buried or not (respiration)
      real(wp),    allocatable :: leaf_width(:), branch_diam(:)
      real(wp),    allocatable :: aboveground_frac(:)          ! [--] gathered per-PFT (stem respiration)
      logical,     allocatable :: is_woody(:)                   ! gathered per-PFT: a tree, with wood and a xylem
      logical,     allocatable :: is_moss(:)                    ! gathered per-PFT: no roots, its water what it catches
      real(wp),    allocatable :: stem_resp_factor25(:)         ! [umol CO2/m2 stem/s @25C] gathered per-PFT
      real(wp),    allocatable :: stem_resp_sapwood25(:)        ! [umol CO2/m3 sapwood/s @25C] gathered per-PFT
      real(wp),    allocatable :: sap_volume(:)                 ! [m3/plant] sapwood volume (stem respiration)
      real(wp),    allocatable :: root_resp_factor25(:)         ! [umol CO2/kgC root/s @25C] gathered per-PFT
      real(wp),    allocatable :: leaf_stomata_sides(:)                          ! [-] gathered per-PFT: leaf sides with stomata
      real(wp),    allocatable :: leaf_area(:), nplant(:), diameter(:), broot(:)   ! [m2/plant],[plant/m2],[cm],[kgC/plant]
      real(wp),    allocatable :: bleaf(:), bsap(:), sap_area(:)              ! [kgC/plant],[kgC/plant],[m2] (hydraulics)
      !---~---
      !   Total wood carbon, not interchangeable with bsap: the sapwood sets the hydraulic
      ! capacitance, while all the wood, thin branches included, is the one thermal store
      ! (docs/science/vegetation_energy_dynamics.md §The store is ON).
      !---~---
      real(wp),    allocatable :: bwood(:)                                    ! [kgC/plant] total wood (thermal store)
      real(wp),    allocatable :: vcmax25(:), rd25(:)                         ! [umol/m2/s] per-cohort (plastic) capacities
      !---~---
      !   Yesterday's daily-maximum leaf water potential, the predawn potential behind the slow
      ! stomatal control (docs/science/leaf_gas_exchange.md §4.2). The frozen build always
      ! passes it, since leaf_gas_exchange_batch reads an absent `psi` as no stress.
      !---~---
      real(wp),    allocatable :: dmax_psi_leaf(:)                        ! [MPa] <= 0; UNSET_NEGATIVE => seed from soil
      !---~---
      !   What the cohorts' structure fixes for the slow step, derived once at the gather
      ! (ed_fast_state::derive_cohort_terms): each cohort's fine roots by soil layer and the
      ! patch's, weighted by fine-root carbon; the water network's paths, the intact xylem,
      ! each layer's rhizosphere and the head from the wood to the crown; and the dry heat
      ! capacity of the leaves and of all the wood.
      !---~---
      real(wp),    allocatable :: root_frac(:,:)          ! (n_soil_layer_max, n) [-] each cohort's fine roots
      real(wp)                 :: root_frac_patch(n_soil_layer_max) = 0.0_wp   ! [-] the patch's, summing to 1
      real(wp),    allocatable :: k_plant(:)              ! [kg/s/MPa per m2 ground] intact wood-to-leaf conductance
      real(wp),    allocatable :: g_rhizo(:,:)            ! (n_soil_layer_max, n) rhizosphere conductance per
                                                          ! unit soil conductivity [kg/s/MPa per m2, per m/s]
      real(wp),    allocatable :: crown_head(:)           ! [MPa] hydrostatic head from the wood to the leaves
      real(wp),    allocatable :: bwood_water(:)          ! [kgC/plant] sapwood and fine roots, the carbon of the
                                                          ! network's wood store
      real(wp),    allocatable :: leaf_dry_hcap(:), wood_dry_hcap(:)   ! [J/K per m2 ground]
      !---~---
      !   The canopy geometry, and the canopy-air top the forcing is moved to with the patch's
      ! roughness and displacement (docs/science/forcing.md §8).
      !---~---
      type(aero_args_t)        :: geom
      real(wp),    allocatable :: wind_ratio(:)   ! [-] each cohort's mean wind over the canopy top's (canopy_flow_geometry)
      real(wp)                 :: z_top    = 30.0_wp   ! [m] the canopy-air top, the forcing's reference height
      real(wp)                 :: rough    = 0.0_wp    ! [m] roughness length
      real(wp)                 :: displace = 0.0_wp    ! [m] zero-plane displacement height
      !---~---
      !   The patch's soil-carbon pools (docs/science/soil_carbon.md §7), held over the day's fast
      ! sub-steps: the fast Rh respires against them, and the daily soil_carbon_step alone writes
      ! the real pools. 0 when off.
      !---~---
      type(soil_carbon_state_t) :: soil_carbon
      !--- The day's leaf/root-turnover shed water, added to the ground's water input every sub-step.
      real(wp)                 :: shed_water_rate = 0.0_wp  ! [kg/m2 ground/s]
      real(wp)                 :: shed_water_enth = 0.0_wp  ! [W/m2 ground] its enthalpy, from the tissues it left
      !---~---
      !   The slow tier's CO2 owing (growth respiration and its corrections,
      ! docs/science/plant_respiration.md §6).
      !---~---
      real(wp)                 :: slow_co2_rate   = 0.0_wp  ! [umol/m2 ground/s]
      type(leaf_photo_table_t) :: leaf_photo   ! the site's leaf table, acclimated to its growth temperature
   end type fast_static_state_t

   !---~---
   !   The patch's stores and its cohorts' tissue state, the working copy a fast step advances:
   ! gathered from the persisted patch and cohort state and written back after (gather_patch,
   ! scatter_patch).
   !---~---
   type :: fast_dynamic_state_t
      type(cas_state_t)          :: cas               ! canopy-air-space twins (enthalpy/shv/co2)
      type(soil_state_t)         :: soil              ! soil column (theta and energy; temp, fliq diagnosed)
      type(ground_surface_state_t) :: ground_surface  ! the water layer and the litter
      real(wp), allocatable      :: leaf_energy(:)    ! [J/m2 ground] per-cohort leaf internal energy
      real(wp), allocatable      :: wood_energy(:)    ! [J/m2 ground] per-cohort wood internal energy
      real(wp), allocatable      :: leaf_temp(:)      ! [K] derived from leaf_energy
      real(wp), allocatable      :: wood_temp(:)      ! [K] derived from wood_energy
      real(wp), allocatable      :: leaf_surf_fliq(:) ! [-] its surface water's liquid share, derived with leaf_temp
      real(wp), allocatable      :: wood_surf_fliq(:) ! [-] its surface water's liquid share, derived with wood_temp
      !---~---
      !   Internal water mass, the prognostic hydraulic state; psi is diagnosed from it
      ! (tissue_water_to_psi) and never persisted (docs/science/soil_plant_water.md §2).
      !---~---
      real(wp), allocatable      :: leaf_water_mass(:) ! [kg/plant] internal leaf water
      real(wp), allocatable      :: wood_water_mass(:) ! [kg/plant] internal wood water
      !--- The leaves' and wood's surface water, per m2 of ground here; the cohort holds it per plant.
      real(wp), allocatable      :: leaf_surf_water(:) ! [kg/m2 ground] leaf surface water
      real(wp), allocatable      :: wood_surf_water(:) ! [kg/m2 ground] wood surface water
      !---~---
      !   Warm start for the adaptive march (docs/science/numerical_scheme.md §3, `esdirk2`): the step
      ! that seeds the next dt_fast's first sub-step; 0 = no history, start from dt_fast.
      !---~---
      real(wp)                   :: adapt_dt_last = 0.0_wp   ! [s] last accepted sub-step not cut by the step's end
   end type fast_dynamic_state_t

   !---~---
   !   The drivers of one fast step: the air at the patch's canopy-air top and the sky above it
   ! (patch_forcing), and the radiation the two-stream gives each cohort and the ground, which the
   ! step computes after the ground's stage (canopy_ground_radiation).
   !---~---
   type :: fast_forcing_t
      real(wp)              :: enthalpy_atm  = 0.0_wp   ! [J/kg dry air] reference-level enthalpy per kg of dry air
      real(wp)              :: mixr_atm      = 0.0_wp   ! [kg/kg dry air] reference-level vapour mixing ratio
      real(wp)              :: shv_atm       = 0.0_wp   ! [kg/kg]    reference-level specific humidity (the same vapour)
      real(wp)              :: co2_atm       = 400.0_wp ! [umol/mol] free-atmosphere CO2
      real(wp)              :: air_temp      = 288.0_wp ! [K]        reference-level air temperature
      real(wp)              :: wind          = 2.0_wp   ! [m/s]      wind at the patch's canopy-air top
      !---~---
      !   The surface layer's reference: the wind it takes is `wind` times wind_ref_ratio, at zref_wind,
      ! and the scalars are at zref_scalar [m above the ground] (forcing_reference). A record built by
      ! hand has the wind at the canopy-air top, 30 m.
      !---~---
      real(wp)              :: wind_ref_ratio = 1.0_wp  ! [-]       the reference wind over `wind`
      real(wp)              :: zref_wind      = 30.0_wp  ! [m]       height of the reference wind
      real(wp)              :: zref_scalar    = 30.0_wp  ! [m]       height of the reference temperature and humidity
      logical               :: ref_floored    = .false.  ! the sensor's height above the patch's zero plane is under 2 z0
      real(wp)              :: press         = 101325.0_wp  ! [Pa]   air pressure
      !---~---
      !   The sky: the sun's height and the radiation reaching the canopy's top in each band.
      ! sky_live says the driver set them, so the step runs them through the canopy; a record built
      ! by hand (a test fixture) leaves it false and gives the absorbed radiation below as it is.
      !---~---
      logical               :: sky_live      = .false.
      real(wp)              :: cosz          = 0.0_wp   ! [-]    cosine of the solar zenith angle
      real(wp)              :: par_beam      = 0.0_wp   ! [W/m2] visible beam
      real(wp)              :: par_diffuse   = 0.0_wp   ! [W/m2] visible diffuse
      real(wp)              :: nir_beam      = 0.0_wp   ! [W/m2] near-infrared beam
      real(wp)              :: nir_diffuse   = 0.0_wp   ! [W/m2] near-infrared diffuse
      real(wp)              :: lw_down       = 0.0_wp   ! [W/m2] longwave from the sky
      real(wp)              :: abs_sw_ground = 0.0_wp   ! [W/m2] shortwave the ground absorbs, snow and soil
      real(wp)              :: abs_lw_ground = 0.0_wp   ! [W/m2] net longwave at the ground, snow and soil
      !--- Each ground surface's radiation per unit of its exposed share (surface_shortwave).
      real(wp)              :: rnet_soil     = 0.0_wp   ! [W/m2] the bare soil's net all-wave radiation
      real(wp)              :: sw_surface(N_SURFACE) = 0.0_wp   ! [W/m2] the shortwave each layer absorbs
      real(wp)              :: lw_down_ground = 0.0_wp  ! [W/m2] the longwave reaching the ground
      real(wp)              :: rainfall      = 0.0_wp   ! [kg/m2/s] reference-level rainfall (intercepted downstream)
      real(wp)              :: snowfall      = 0.0_wp   ! [kg/m2/s] snowfall (drives snow accumulation)
      real(wp)              :: par_per_w     = 2.1_wp   ! [umol photon / (W absorbed)] absorbed->PAR-photon factor
      !---~---
      !   Top-of-canopy radiative fluxes per band, kept from the two-stream solve for comparison with a
      ! radiometer or a satellite product (docs/science/canopy_radiation_transfer.md §Surface radiative
      ! fluxes on the diagnostic path). Upwelling longwave includes the surface's own emission.
      !---~---
      real(wp) :: sw_in_vis = 0.0_wp, sw_in_nir = 0.0_wp   ! [W/m2] incident SW at canopy top, per band
      real(wp) :: sw_up_vis = 0.0_wp, sw_up_nir = 0.0_wp   ! [W/m2] upwelling SW leaving the canopy top
      real(wp) :: lw_up     = 0.0_wp                        ! [W/m2] upwelling LW leaving the canopy top
      real(wp), allocatable :: abs_sw(:), abs_lw(:)     ! [W/m2] absorbed SW (VIS+NIR) / net LW per cohort (leaf energy)
      real(wp), allocatable :: abs_par(:)               ! [W/m2] incident-equivalent PAR (VIS) per cohort; the leaf
                                                        ! model applies leaf_absorptance itself (photosynthesis)
      real(wp)              :: apar          = 0.0_wp   ! [W/m2] PAR (VIS) the leaves absorbed, all cohorts
      real(wp), allocatable :: abs_sw_wood(:), abs_lw_wood(:) ! [W/m2] absorbed SW / net LW per cohort (wood energy)
      real(wp), allocatable :: par_top(:)               ! [W/m2] PAR (VIS) reaching the cohort's top: the
                                                        ! phenology PAR cue's driver (canopy light gradient)
   end type fast_forcing_t

   !---~---
   !   The work counters of one fast step, the cost axis of a numerics comparison: indices of
   ! step_report_t%work, set by the step and accumulated site-wide by the fast driver.
   !---~---
   integer(ik), parameter :: WORK_INTEG_STEPS  = 1_ik   ! accepted integrator sub-steps
   integer(ik), parameter :: WORK_INTEG_REJECT = 2_ik   ! rejected integrator steps
   integer(ik), parameter :: WORK_WATER_NSUB   = 3_ik   ! the water network's accepted sub-steps
   integer(ik), parameter :: WORK_WATER_NEWTON = 4_ik   ! its Newton iterations
   integer(ik), parameter :: WORK_WATER_REJECT = 5_ik   ! its rejected sub-steps (too large an error, or Newton failed)
   integer(ik), parameter :: WORK_WATER_NFAIL  = 6_ik   ! its sub-steps taken at the shortest length although unconverged
   !---~---
   !   dt_fast steps whose RK45 step bailed or committed a railed state and were redone on
   ! ESDIRK2 (docs/science/numerical_scheme.md §3, `rk45`); a persistently high count flags a
   ! stiff regime.
   !---~---
   integer(ik), parameter :: WORK_RK45_RESCUE  = 7_ik
   !---~---
   !   Stage-clamp activations: how often clamp_cas bounded a throwaway stage input's canopy air
   ! so the right-hand side stays evaluable. A rising count means the trial step is too big;
   ! neither scheme clamps the committed state.
   !---~---
   integer(ik), parameter :: WORK_CLAMP_STAGE  = 8_ik
   !---~---
   !   Why the water network's sub-steps were taken although unconverged (WORK_WATER_NFAIL):
   ! those whose Newton had not converged, the rest having failed the error filter; and the class
   ! of the store whose imbalance (or error) was worst, an eliminated or a detached core node or a
   ! cohort's store, the rest a core node in the solve. Then the evaluations of an eliminated or
   ! detached node whose own balance solve_node left unsolved (solved to its tolerance it was not).
   !---~---
   integer(ik), parameter :: WORK_WATER_FORCED_NEWTON = 9_ik
   integer(ik), parameter :: WORK_WATER_FORCED_FAST   = 10_ik
   integer(ik), parameter :: WORK_WATER_FORCED_CUT    = 11_ik
   integer(ik), parameter :: WORK_WATER_FORCED_COHORT = 12_ik
   integer(ik), parameter :: WORK_WATER_NODE_UNSOLVED = 13_ik
   !---~---
   !   The water network's core nodes by class over its accepted sub-steps
   ! (docs/science/soil_plant_water.md §3, "Node classes"): eliminated (fast) and detached (cut),
   ! for the pond, the porous layers and the soil layers.
   !---~---
   integer(ik), parameter :: WORK_WATER_FAST_POND  = 14_ik
   integer(ik), parameter :: WORK_WATER_FAST_SLOT  = 15_ik
   integer(ik), parameter :: WORK_WATER_FAST_LAYER = 16_ik
   integer(ik), parameter :: WORK_WATER_CUT_POND   = 17_ik
   integer(ik), parameter :: WORK_WATER_CUT_SLOT   = 18_ik
   integer(ik), parameter :: WORK_WATER_CUT_LAYER  = 19_ik
   !---~---
   !   The ground surface's stack (surface_stack_balance) over the evaluations the march committed:
   ! its Newton iterations, and the evaluations that fell back to Gauss-Seidel sweeps.
   !---~---
   integer(ik), parameter :: WORK_STACK_NEWTON     = 20_ik
   integer(ik), parameter :: WORK_STACK_FALLBACK   = 21_ik
   !---~---
   !   The water network's failure paths: the core nodes held out of the network for the rest of
   ! a step because its Newton failed at the shortest sub-step with that node's balance the worst
   ! (WORK_WATER_HELD_OUT); the sub-steps forced at the shortest length with no node left to hold
   ! out, whose unconverged Newton iterate would have committed a store out of its bounds, from
   ! which the network held still for the rest of the step instead (WORK_WATER_FORCED_HELD); the
   ! Newton iterations stopped because no backtracked step lowered the merit
   ! (WORK_WATER_LINE_SEARCH); and the solves of a block of eliminated nodes whose Newton fell back
   ! to Gauss-Seidel sweeps (WORK_WATER_BLOCK_SWEEP).
   !---~---
   integer(ik), parameter :: WORK_WATER_FORCED_HELD = 22_ik
   integer(ik), parameter :: WORK_WATER_LINE_SEARCH = 23_ik
   integer(ik), parameter :: WORK_WATER_BLOCK_SWEEP = 24_ik
   integer(ik), parameter :: WORK_WATER_HELD_OUT    = 25_ik
   !---~---
   !   Where the fast step's numerics gave up on an exact answer, each over the committed march. The
   ! stage Newton (newton_surface_solve) of the canopy air left unconverged, and the stages that
   ! took its singular-Jacobian damped-diagonal step; the sub-steps accepted at the floor length
   ! although their error was above tolerance, the non-finite sub-steps committed at the floor, and
   ! the marches that stopped at the trial cap before the end of the interval; the soil heat's
   ! Newton left unconverged (soil_energy_step_implicit); and the ground surface stack's
   ! evaluations whose Gauss-Seidel sweeps reached their cap. The stage counts are of the ESDIRK2
   ! stages of the accepted sub-steps.
   !---~---
   integer(ik), parameter :: WORK_STAGE_UNCONVERGED    = 26_ik
   integer(ik), parameter :: WORK_STAGE_SINGULAR       = 27_ik
   integer(ik), parameter :: WORK_MARCH_FLOOR_ERROR    = 28_ik
   integer(ik), parameter :: WORK_MARCH_NONFINITE      = 29_ik
   integer(ik), parameter :: WORK_MARCH_TRIAL_CAP      = 30_ik
   integer(ik), parameter :: WORK_SOIL_HEAT_UNCONVERGED = 31_ik
   integer(ik), parameter :: WORK_STACK_SWEEP_CAP      = 32_ik
   !---~---
   !   Where a floor or a cap bound the step's surface-layer and leaf-solve results, counted at the
   ! step's start evaluation, the one every stage's conductances come from: the surface layer's
   ! friction velocity at its floor, a stability sweep held at a bound, the reference wind at its
   ! floor, the ground's stability at its cap; the cohorts whose in-canopy wind or boundary-layer
   ! conductance sat at its floor; and the leaves whose stomata sat at the cuticular conductance, whose
   ! vapour deficit was raised to its floor, or whose Ci solve left its tolerance unmet.
   !---~---
   integer(ik), parameter :: WORK_AERO_USTAR_FLOOR = 33_ik   ! surface-layer solves whose friction velocity sat at its floor
   integer(ik), parameter :: WORK_AERO_ZETA_HELD = 34_ik   ! surface-layer solves in which a sweep held the stability at a bound
   integer(ik), parameter :: WORK_AERO_WIND_FLOOR = 35_ik   ! solves whose reference wind was raised to its floor
   integer(ik), parameter :: WORK_AERO_GROUND_STAB_CAP = 36_ik   ! solves whose ground stability sat at its cap
   integer(ik), parameter :: WORK_AERO_COHORT_WIND_FLOOR = 37_ik   ! cohorts whose in-canopy wind was raised to its floor
   integer(ik), parameter :: WORK_AERO_GBH_FLOOR = 38_ik   ! leaf and wood boundary-layer conductances at their floor
   integer(ik), parameter :: WORK_LEAF_AT_G0 = 39_ik   ! leaf solves whose stomata sat at the cuticular conductance
   integer(ik), parameter :: WORK_LEAF_VPD_FLOOR = 40_ik   ! leaf solves whose vapour deficit was raised to its floor
   integer(ik), parameter :: WORK_WATER_NEG_READ = 41_ik   ! cohorts whose tissue or surface water read negative
   integer(ik), parameter :: WORK_LEAF_UNCONVERGED = 42_ik   ! leaf solves whose Ci solve did not meet its tolerance
   !---~---
   !   The cohorts that ended the step with a leaf or wood store above its saturated water by more
   ! than the water network's tolerance. No path of the network fills a store past saturation, so
   ! a count above zero is a path that does.
   !---~---
   integer(ik), parameter :: WORK_TISSUE_OVERFULL = 43_ik
   !---~---
   !   The surface-layer solves whose reference height above the zero plane, the wind's or the
   ! scalars', was raised to its floor of 2 z0: the sensor is within two roughness lengths of the
   ! patch's zero plane, or below it.
   !---~---
   integer(ik), parameter :: WORK_AERO_REF_HEIGHT_FLOOR = 44_ik
   integer(ik), parameter :: N_WORK                 = 44_ik

   !---~---
   !   The per-patch conservation ledgers. The per-kernel ledgers close by construction;
   ! whole_energy and whole_water set every store against the column's true boundary fluxes,
   ! which is what catches a leak across a seam (docs/science/numerical_scheme.md §5b).
   !---~---
   type :: step_ledgers_t
      type(budget_t) :: cas_energy, cas_water, cas_co2, soil_energy, soil_water
      type(budget_t) :: whole_energy, whole_water
      !---~---
      !   The column's enthalpy outflow against its named parts (the reported sensible heat, the
      ! exported vapour's enthalpy, the drainage's): no store, so it closes only if the parts are
      ! all of it (close_ledgers).
      !---~---
      type(budget_t) :: outflow_split
      !---~---
      !   The same for three more diagnostics, each summed from the flows that make it and set
      ! against the remainder it once was (close_ledgers): the column's enthalpy inflow against the
      ! net radiation and the heat through the soil's bottom; the precipitation against the
      ! surface water's net catch and the throughfall; and the canopy air's biotic CO2 source
      ! (NEE) against the respirations less GPP.
      !---~---
      type(budget_t) :: inflow_split, precip_split, nee_split
      !---~---
      !   Per-layer face mass closure, summed over layers: |the water a layer's theta moved - the
      ! water its faces were charged for|. It sees the vertical misplacement the whole-column
      ! ledgers cannot (docs/science/numerical_scheme.md §5b). A pre-formed residual, so only
      ! resid/worst/abs_sum/n_check/n_fail are set; n_fail counts unconverged water solves.
      !---~---
      type(budget_t) :: soil_face_mass
   end type step_ledgers_t

   !--- What the step exported, and the slow tier's inputs it produced.
   type :: step_exports_t
      real(wp)       :: gpp_last = 0.0_wp, nee_last = 0.0_wp   ! [umol/m2/s] this step's patch GPP and NEE
      !---~---
      !   The parts NEE was made of besides GPP, Rh and the growth respiration the slow step owes:
      ! the cohorts' maintenance respiration of their leaves, stems and roots (build_frozen). The
      ! respiration is summed from them: the autotrophic, those and the owed growth respiration;
      ! and the ecosystem's, that and Rh (close_ledgers' check and the patch row).
      !---~---
      real(wp)       :: leaf_resp_last = 0.0_wp, stem_resp_last = 0.0_wp, root_resp_last = 0.0_wp  ! [umol/m2/s]
      real(wp)       :: water_layer_cover = 0.0_wp             ! [-] the share of the ground the water layer covered
      real(wp)       :: porous_layer_cover(N_POROUS) = 0.0_wp  ! [-] each porous layer's cover of what lies beneath it
      !--- Net CAS -> atmosphere export over the step, b-weighted like the ledgers: the reported H, LE.
      real(wp)       :: atm_heat_export = 0.0_wp   ! [J/m2]  sensible heat over this dt_fast
      real(wp)       :: atm_vap_export  = 0.0_wp   ! [kg/m2] evapotranspiration over this dt_fast
      real(wp)       :: atm_le_export   = 0.0_wp   ! [J/m2]  latent heat over this dt_fast (reported LE * dt_fast)
      !---~---
      !   Water leaving the soil column over the step, as the water network moved it: the pond's
      ! spill (surface runoff) and the bottom flux (drainage; negative when an aquifer feeds it).
      !---~---
      real(wp)       :: runoff_surf_export = 0.0_wp   ! [kg/m2] over this dt_fast
      real(wp)       :: drainage_export    = 0.0_wp   ! [kg/m2] over this dt_fast
      !---~---
      !   The canopy air's vapour sources over the step, as its ledger booked them: the cohorts'
      ! transpiration, the evaporation of the leaves' and wood's surface water (net of dew onto
      ! it), the ground's (the water layer, the litter and the soil), and the condensate (dew, fog) it lost to
      ! the water layer. ET (atm_vap_export) is the first three less the condensate, less the
      ! canopy air's own vapour gain.
      !---~---
      real(wp)       :: transp_export      = 0.0_wp   ! [kg/m2] over this dt_fast
      real(wp)       :: veg_surface_evap_export   = 0.0_wp   ! [kg/m2] over this dt_fast
      real(wp)       :: ground_evap_export = 0.0_wp   ! [kg/m2] over this dt_fast
      real(wp)       :: cond_export        = 0.0_wp   ! [kg/m2] over this dt_fast
      !---~---
      !   The whole-column water budget's other terms over the step (docs/science/diagnostics.md
      ! §4, The budgets): the surface water's net capture of the rain and snow, the rest of them
      ! that passed the canopy (the throughfall), the pond's infiltration into the ground, the
      ! water layer's melt and sublimation, the tissue water the slow step shed, the surface water
      ! above capacity that dripped at its capture, and the change of every store; and four stores
      ! at the step's end.
      !---~---
      real(wp)       :: intercept_export    = 0.0_wp   ! [kg/m2] over this dt_fast
      real(wp)       :: throughfall_export  = 0.0_wp   ! [kg/m2] over this dt_fast: the rain and snow that reached the ground
      real(wp)       :: infiltration_export = 0.0_wp   ! [kg/m2] over this dt_fast
      real(wp)       :: melt_export         = 0.0_wp   ! [kg/m2] over this dt_fast: the water layer's ice to liquid, net
      real(wp)       :: sublimation_export  = 0.0_wp   ! [kg/m2] over this dt_fast (deposition < 0)
      real(wp)       :: shed_water_export   = 0.0_wp   ! [kg/m2] over this dt_fast
      real(wp)       :: veg_surface_drip_export = 0.0_wp        ! [kg/m2] over this dt_fast: surface water above capacity, dripped
      real(wp)       :: water_store_gain    = 0.0_wp   ! [kg/m2] over this dt_fast
      real(wp)       :: stomatal_uptake_export = 0.0_wp   ! [kg/m2] over this dt_fast: vapour taken up through the stomata
      real(wp)       :: leaf_dew_export        = 0.0_wp   ! [kg/m2] over this dt_fast: dew formed on the leaves
      real(wp)       :: veg_surface_water_store          = 0.0_wp   ! [kg/m2] at the step's end
      real(wp)       :: soil_water_store    = 0.0_wp   ! [kg/m2] at the step's end
      real(wp)       :: plant_water_store   = 0.0_wp   ! [kg/m2] at the step's end
      real(wp)       :: free_water          = 0.0_wp   ! [kg/m2] at the step's end: the water layer's, the pond
      !---~---
      !   The crowns' snow: the frozen share of the leaves' and wood's surface water at the step's
      ! end, the vapour it gave (sublimation; deposition < 0), and what the wind unloaded from it.
      !---~---
      real(wp)       :: canopy_snow_store         = 0.0_wp   ! [kg/m2] at the step's end
      real(wp)       :: canopy_sublimation_export = 0.0_wp   ! [kg/m2] over this dt_fast
      real(wp)       :: canopy_unload_export      = 0.0_wp   ! [kg/m2] over this dt_fast
      !---~---
      !   The whole-column energy budget's other terms over the step: the heat through the soil
      ! column's bottom (+ up, into it), the enthalpy the rain and snow carried in and the
      ! enthalpy the outflows carried out (runoff, drainage and the exported vapour's beyond LE),
      ! and the change of the soil's, the canopy's (its air and tissues) and the ground's surface
      ! layers' stores; and the sensible heat from the canopy and the ground to the canopy air.
      !---~---
      real(wp)       :: heat_bottom_export  = 0.0_wp   ! [J/m2] over this dt_fast
      real(wp)       :: precip_enth_export  = 0.0_wp   ! [J/m2] over this dt_fast
      real(wp)       :: outflow_enth_export = 0.0_wp   ! [J/m2] over this dt_fast
      real(wp)       :: heat_gain_soil      = 0.0_wp   ! [J/m2] over this dt_fast
      real(wp)       :: heat_gain_canopy    = 0.0_wp   ! [J/m2] over this dt_fast
      real(wp)       :: heat_gain_surface   = 0.0_wp   ! [J/m2] over this dt_fast
      real(wp)       :: h_canopy_export     = 0.0_wp   ! [J/m2] over this dt_fast
      real(wp)       :: h_ground_export     = 0.0_wp   ! [J/m2] over this dt_fast
      !---~---
      !   Soil-carbon Rh diagnostics (docs/science/soil_carbon.md §7), set by the frozen build when
      ! soil carbon is on (else 0). The fast driver accumulates them into the patch's day
      ! integrals, decomp_xi.
      !---~---
      real(wp)       :: xi_step(N_SOIL_POOL) = 0.0_wp   ! [-] this sub-step's per-pool env scalar
      real(wp)       :: rh_matrix_step       = 0.0_wp   ! [kgC/m2/day] this sub-step's matrix Rh
      !--- The canopy air's content change since the last step's dry-air mass (dry density x depth),
      !--- booked at this step's start: a budget term, + gained (cas_capacity_change).
      real(wp)       :: cas_capacity_energy = 0.0_wp   ! [J/m2]
      real(wp)       :: cas_capacity_water  = 0.0_wp   ! [kg/m2]
      real(wp)       :: cas_capacity_co2    = 0.0_wp   ! [umol/m2]
   end type step_exports_t

   !--- The step's report: its ledgers, its exports and its work.
   type :: step_report_t
      type(step_ledgers_t) :: ledgers
      type(step_exports_t) :: exports
      integer(ik)          :: work(N_WORK) = 0_ik   ! WORK_*
      !---~---
      !   How far theta lay outside its constitutive domain at an RK45 stage-1 input, which no
      ! clamp sees; telemetry, not a correction (docs/science/numerical_scheme.md §5b). 0 on
      ! ESDIRK2.
      !---~---
      real(wp)             :: theta_ood_max = 0.0_wp   ! [m3/m3] max excursion outside [theta_res, theta_sat]
      !---~---
      !   The post-hoc corrections the steps made (ed_correction_register), summed over the
      ! patch's window: the report is cleared when the window starts.
      !---~---
      type(correction_register_t) :: register
   end type step_report_t

   !---~---
   !   What one fast step reports: the report, the aerodynamics, each cohort's carbon fluxes and
   ! leaf potential, the canopy air's exchange with the atmosphere, and the per-cohort
   ! diagnostic capture (docs/science/diagnostics.md §1, stage [2]) when the run asks for it.
   !---~---
   type :: fast_output_t
      type(step_report_t)   :: report
      type(aero_out_t)      :: aero
      real(wp), allocatable :: gpp_coh(:)         ! [umol CO2/plant/s] gross GPP (fast->slow)
      real(wp), allocatable :: leaf_resp_coh(:)   ! [umol CO2/plant/s] leaf dark respiration
      real(wp), allocatable :: stem_resp_coh(:)   ! [umol CO2/plant/s] stem maintenance respiration
      real(wp), allocatable :: root_resp_coh(:)   ! [umol CO2/plant/s] fine-root maintenance respiration
      real(wp), allocatable :: psi_leaf_coh(:)    ! [MPa] the leaf potential at state^n (daily-max accumulator)
      real(wp)              :: le_flux = 0.0_wp   ! [W/m2] CAS -> atmosphere latent heat (ET), the step's mean
      real(wp)              :: h_flux  = 0.0_wp   ! [W/m2] CAS -> atmosphere sensible heat, the step's mean
      real(wp)              :: rnet    = 0.0_wp   ! [W/m2] net radiation the canopy and ground booked, the step's mean
      logical               :: capture = .false.  ! fill cdiag; off, nothing extra is computed
      real(wp), allocatable :: cdiag(:,:)         ! (N_CO_FAST_ROWS, cohort) per-cohort diagnostics
   end type fast_output_t

   !---~---
   !   The frozen record, by physical content (docs/science/numerical_scheme.md §2): what the
   ! pre-pass (build_frozen) evaluates once at state^n and every stage of either
   ! integrator reads. A kernel takes only the pieces it reads (surface_derivs: cas, tissue,
   ! veg_surface, ground, snow). The CAS <-> atmosphere conductances are re-solved per stage.
   !---~---

   !--- The container: everything held constant over one dt_fast, by physical content.
   type :: frozen_t
      type(cas_boundary_t)         :: cas          ! CAS <-> atmosphere boundary
      type(plant_energy_env_t)     :: tissue       ! per-cohort leaf/wood energy coefficients + heat store
      type(canopy_water_out_t)     :: veg_surface         ! the canopy's surface water
      type(surface_env_t)          :: ground       ! what the ground surface reads, the water layer among it
      type(water_stage_out_t)      :: stage        ! the water layer's stage: its free water, and what it moved
      real(wp) :: stage_soil_heat = 0.0_wp         ! [J/m2] the heat a film took from the top soil layer at the stage
      type(soil_hydrology_t)       :: hydrology    ! the water network's soil flows over the step
      type(root_zone_t)            :: roots        ! the network's root uptake and its placement by layer
      type(plant_water_t)          :: plant        ! the network's sapflow and uptake per plant
      type(water_drive_t)          :: water_drive  ! what drives the water network over the step
      !---~---
      !   The ground's surface layers over the step: the porous layers' energy at its start, and the
      ! water the network leaves them with their own evaporation not yet gone, which the update
      ! commits. The water layer over the step is the ground's pack (surface_env_t).
      !---~---
      type(ground_surface_state_t) :: surface
      !---~---
      !   The ground's surface stores at the step's start, before its stage moves anything: the
      ! water [kg/m2] and energy [J/m2] the whole-column ledgers start from.
      !---~---
      type(ground_store_t)         :: surface0
   end type frozen_t

   type :: fast_workspace_t
      type(water_work_t)    :: water                         ! the soil-plant water network
      type(frozen_t)        :: frozen                        ! the frozen record (prepare_frozen resets it)
      type(march_state_t)  :: y_march, y_new, y_err, y_lo   ! the ESDIRK2 march's state and trial step
      type(esdirk2_stages_t)    :: stages                        ! the ESDIRK2 step's stages
      !---~---
      !   This thread's solve counts and patch-level phase times over the window, which the driver
      ! sums after the patch loop: records of their own, apart from the physics. times%on is the
      ! numerics report's switch. Off, the clock is not read, counts stays unallocated, which makes
      ! it an absent argument to every solve so that nothing is counted, and the register books
      ! nothing (ensure_report_records).
      !---~---
      type(solve_counts_t), allocatable :: counts
      type(phase_times_t)   :: times
   end type fast_workspace_t

contains

   !--- Allocate a fast_static_state_t's cohort arrays and set their defaults.
   subroutine alloc_static_state(static, n)
      type(fast_static_state_t), intent(out) :: static
      integer(ik),               intent(in)  :: n
      integer(ik) :: i
      static%n = n
      allocate(static%pft(n), static%order(n), static%lai(n), static%wai(n), static%height(n), static%exposed(n), &
               static%wai_whole(n), static%wind_ratio(n),                                                      &
               static%leaf_width(n), static%branch_diam(n), static%aboveground_frac(n),                   &
               static%is_woody(n), static%is_moss(n), static%stem_resp_factor25(n), static%root_resp_factor25(n), &
               static%stem_resp_sapwood25(n), static%sap_volume(n),                                         &
               static%leaf_stomata_sides(n),                                                                        &
               static%leaf_area(n), static%nplant(n),                                                          &
               static%diameter(n), static%broot(n), static%bleaf(n), static%bsap(n), static%sap_area(n),           &
               static%bwood(n), static%vcmax25(n), static%rd25(n), static%dmax_psi_leaf(n))
      allocate(static%root_frac(n_soil_layer_max, n), static%k_plant(n), static%g_rhizo(n_soil_layer_max, n),      &
               static%crown_head(n), static%bwood_water(n), static%leaf_dry_hcap(n), static%wood_dry_hcap(n))
      static%pft = 1_ik
      static%order = [(n - i + 1_ik, i = 1_ik, n)]   ! tallest first, as the gather leaves them
      static%lai = 0.0_wp
      static%wai = 0.0_wp
      static%height = 0.0_wp
      static%exposed = 1.0_wp
      static%wai_whole = 0.0_wp
      static%wind_ratio = 1.0_wp
      static%leaf_width = 0.04_wp
      static%branch_diam = 0.02_wp
      static%aboveground_frac = 0.7_wp
      static%is_woody = .true.
      static%is_moss = .false.
      static%stem_resp_factor25 = 0.0_wp
      static%root_resp_factor25 = 0.0_wp
      static%stem_resp_sapwood25 = 0.0_wp
      static%sap_volume = 0.0_wp
      static%leaf_stomata_sides = 1.0_wp
      static%leaf_area = 0.0_wp
      static%nplant = 0.0_wp
      static%diameter = 0.0_wp
      static%broot = 0.0_wp
      static%bleaf = 0.0_wp
      static%bsap = 0.0_wp
      static%sap_area = 0.0_wp
      static%bwood = 0.0_wp
      static%vcmax25 = 0.0_wp
      static%rd25 = 0.0_wp
      !---~---
      !   Unset, not 0: a 0 would read as fully turgid and disable the stomatal stress limb for a
      ! caller that forgets to fill it; the sentinel makes the frozen build seed from the soil.
      !---~---
      static%dmax_psi_leaf = UNSET_NEGATIVE
      static%root_frac = 0.0_wp
      static%k_plant = 0.0_wp
      static%g_rhizo = 0.0_wp
      static%crown_head = 0.0_wp
      static%bwood_water = 0.0_wp
      static%leaf_dry_hcap = 0.0_wp
      static%wood_dry_hcap = 0.0_wp
   end subroutine alloc_static_state

   !---~---
   !   Grow-only capacity: reallocate only when the arrays hold fewer than n cohorts, else just
   ! set the active count. Every reader loops to static%n and the gather overwrites 1..n, so
   ! the caller sizes it once per fast_dynamics call, to the largest patch.
   !---~---
   subroutine ensure_static_capacity(static, n)
      type(fast_static_state_t), intent(inout) :: static
      integer(ik),               intent(in)    :: n
      if (.not. allocated(static%pft)) then
         call alloc_static_state(static, n)
      else if (size(static%pft) < n) then
         call alloc_static_state(static, n)
      else
         static%n = n
      end if
   end subroutine ensure_static_capacity

   !---~---
   !   Allocate a fast_dynamic_state_t and seed it from an initial canopy-air state, given as a
   ! temperature and a specific humidity and stored per unit of dry air.
   !---~---
   subroutine alloc_dynamic_state(dynamic, n_coh, can_temp0, can_shv0, can_co2, leaf_temp0)
      type(fast_dynamic_state_t), intent(out) :: dynamic
      integer(ik),                intent(in)  :: n_coh
      real(wp),                   intent(in)  :: can_temp0, can_shv0, can_co2, leaf_temp0   ! [K], [kg/kg], [umol/mol], [K]
      allocate(dynamic%leaf_energy(n_coh), dynamic%wood_energy(n_coh))
      allocate(dynamic%leaf_temp(n_coh), dynamic%wood_temp(n_coh))
      allocate(dynamic%leaf_surf_fliq(n_coh), dynamic%wood_surf_fliq(n_coh))
      allocate(dynamic%leaf_water_mass(n_coh), dynamic%wood_water_mass(n_coh))
      allocate(dynamic%leaf_surf_water(n_coh), dynamic%wood_surf_water(n_coh))
      dynamic%leaf_energy      = 0.0_wp    ! scratch seed: the gather sets it, a column fixture with tissue_temp_to_energy
      dynamic%wood_energy      = 0.0_wp
      dynamic%leaf_temp        = leaf_temp0
      dynamic%wood_temp        = leaf_temp0
      dynamic%leaf_surf_fliq   = 1.0_wp
      dynamic%wood_surf_fliq   = 1.0_wp
      dynamic%leaf_water_mass  = 0.0_wp    ! scratch seeds: the next gather overwrites them
      dynamic%wood_water_mass  = 0.0_wp
      dynamic%leaf_surf_water  = 0.0_wp
      dynamic%wood_surf_water  = 0.0_wp
      call set_cas_air(dynamic%cas, can_temp0, can_shv0, can_co2)
   end subroutine alloc_dynamic_state

   subroutine ensure_dynamic_capacity(dynamic, n_coh)
      type(fast_dynamic_state_t), intent(inout) :: dynamic
      integer(ik),                intent(in)    :: n_coh
      if (allocated(dynamic%leaf_temp)) then
         if (size(dynamic%leaf_temp) >= n_coh) return
         deallocate(dynamic%leaf_energy, dynamic%wood_energy, dynamic%leaf_temp, dynamic%wood_temp,             &
                    dynamic%leaf_water_mass, dynamic%wood_water_mass, dynamic%leaf_surf_water, dynamic%wood_surf_water)
         deallocate(dynamic%leaf_surf_fliq, dynamic%wood_surf_fliq)
      end if
      allocate(dynamic%leaf_energy(n_coh), dynamic%wood_energy(n_coh), dynamic%leaf_temp(n_coh),               &
               dynamic%wood_temp(n_coh), dynamic%leaf_water_mass(n_coh), dynamic%wood_water_mass(n_coh),        &
               dynamic%leaf_surf_water(n_coh), dynamic%wood_surf_water(n_coh), source=0.0_wp)
      allocate(dynamic%leaf_surf_fliq(n_coh), dynamic%wood_surf_fliq(n_coh), source=1.0_wp)
   end subroutine ensure_dynamic_capacity

   !---~---
   !   Grow-only capacity of the per-cohort forcing; its writers loop to n, so a larger capacity
   ! is exact.
   !---~---
   subroutine ensure_forcing_capacity(forcing, n)
      type(fast_forcing_t), intent(inout) :: forcing
      integer(ik),          intent(in)    :: n
      if (allocated(forcing%abs_sw)) then
         if (size(forcing%abs_sw) >= n) return
         deallocate(forcing%abs_sw, forcing%abs_lw, forcing%abs_par, forcing%abs_sw_wood, forcing%abs_lw_wood,  &
                    forcing%par_top)
      end if
      allocate(forcing%abs_sw(n), forcing%abs_lw(n), forcing%abs_par(n), forcing%abs_sw_wood(n),               &
               forcing%abs_lw_wood(n), forcing%par_top(n))
   end subroutine ensure_forcing_capacity

   !---~---
   !   Grow-only capacity of the per-cohort outputs, the aerodynamics' and, with `capture`, the
   ! diagnostic rows; every writer loops to n.
   !---~---
   !---~---
   !   The numerics report's records for a step: the solve counts allocated, and the step's and the
   ! water network's registers switched, as times%on says.
   !---~---
   subroutine ensure_report_records(work, out)
      type(fast_workspace_t), intent(inout) :: work
      type(fast_output_t),    intent(inout) :: out
      if (work%times%on .and. .not. allocated(work%counts)) allocate(work%counts)
      out%report%register%on = work%times%on
      work%water%register%on = work%times%on
   end subroutine ensure_report_records

   subroutine ensure_output_capacity(out, n, capture)
      type(fast_output_t), intent(inout) :: out
      integer(ik),         intent(in)    :: n
      logical,             intent(in)    :: capture
      call ensure_aero_out_capacity(out%aero, n)
      if (allocated(out%gpp_coh)) then
         if (size(out%gpp_coh) < n) deallocate(out%gpp_coh, out%leaf_resp_coh, out%stem_resp_coh, out%root_resp_coh, &
                                               out%psi_leaf_coh)
      end if
      if (.not. allocated(out%gpp_coh)) allocate(out%gpp_coh(n), out%leaf_resp_coh(n), out%stem_resp_coh(n),       &
                                                 out%root_resp_coh(n), out%psi_leaf_coh(n), source=0.0_wp)
      out%capture = capture
      if (.not. capture) return
      if (allocated(out%cdiag)) then
         if (size(out%cdiag, 2) < n) deallocate(out%cdiag)
      end if
      if (.not. allocated(out%cdiag)) allocate(out%cdiag(N_CO_FAST_ROWS, n), source=0.0_wp)
   end subroutine ensure_output_capacity

   !---~---
   !   The checks of a diagnostic summed from its parts against its remainder (the four splits of
   ! step_ledgers_t) that breached tolerance: what the end-of-run warning counts beside the
   ! whole-column budgets.
   !---~---
   pure integer(ik) function split_fails(ledgers) result(n_fail)
      type(step_ledgers_t), intent(in) :: ledgers
      n_fail = ledgers%outflow_split%n_fail + ledgers%inflow_split%n_fail + ledgers%precip_split%n_fail        &
               + ledgers%nee_split%n_fail
   end function split_fails

end module ed_fast_integ_types
