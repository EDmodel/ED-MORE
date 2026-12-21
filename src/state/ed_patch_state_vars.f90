! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_patch_state_vars -- what one patch holds, and the block of all the site's patches.
!
!   A patch holds five stores -- canopy air, the ground's surface layers, soil water, soil
! energy and soil carbon -- and two daily accumulators. Each is a derived type, and `patch_block` keeps an array
! of each, one element per patch, rather than one array per field as the cohort block
! does. A store is used whole and one patch at a time: a kernel takes one patch's store as
! its argument and sees nothing else of the state, the fast loop copies a patch's stores
! into its working column once a day and back, and a fusion or a gap mixes two stores with
! one blend. No hot loop reads one field across all patches, so an array per field would
! gain no speed, and the block's field lists would name about 46 fields instead of 7
! stores. The patch's own numbers (area, age, the daily rates) are plain arrays, and its
! cohort map is the CSR map explained in ed_cohort_state_vars. The stores' parameters
! are config (ed_soil_params), not state.
!---~---
module ed_patch_state_vars
   use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
   use ed_kinds,              only : wp, ik
   use ed_constants,          only : n_soil_layer_max, tiny_num, t_3ple, rho_h2o, cp_organic, c2b, mmdry
   use ed_therm_lib,          only : internal_energy_to_temp, cas_enthalpy_to_temp, cas_temp_to_enthalpy,          &
                                     specific_humidity_to_mixing_ratio
   use ed_numerics,           only : within_roundoff, moved_window
   use ed_soil_hydr_lib,      only : soil_layer_curve_t, build_soil_layer_curve, soil_head_to_theta
   use ed_ground_surface_lib, only : porous_layer_depth, porous_layer_capacity, porous_layer_temp,              &
                                     porous_layer_energy, porous_layer_matter, matrix_depth_update,           &
                                     exposed_shares, surface_layer_total_depth, grain_radius_mix,              &
                                     refrozen_grain_radius
   use ed_ground_surface_params, only : ground_surface_layer_params_t, porous_material_t, N_POROUS, LITTER_LAYER, &
                                        WATER_LAYER, N_WATER_MAX, N_SURFACE_LAYER_MAX, MASS_FROM_METABOLIC_LITTER
   use ed_diag_vars,          only : patch_diag_block, expand_diag_block, reorder_diag_block
   use ed_state_defaults,     only : UNSET_POSITIVE, CAN_CO2_UNSEEDED, CAN_DEPTH_UNSET
   use ed_state_coupling,     only : owed_t, owe, clear_owed, blend_owed
   use ed_soil_derive,        only : top_soil_psi
   use ed_site_state_vars,      only : site_surface_t
   use ed_biogeochem_params,    only : N_SOIL_POOL
   implicit none
   private

   public :: cas_state_t, soil_state_t, soil_carbon_state_t
   public :: ground_store_t, surface_layer_t, ground_surface_state_t
   public :: surface_layer_of, put_surface_layer
   public :: ground_store_present, surface_layer_totals, surface_layer_top_temp, store_move
   public :: surface_layer_curve, surface_layer_energy_at
   public :: set_water_layer_temp, water_layer_ice, set_surface_layer_temps, set_surface_layer_depth
   public :: water_layer_count, pack_water, pack_ice, pack_matrix_depth
   public :: pack_total_depth
   public :: set_litter_layer_from_carbon, set_surface_layer_water, spill_surface_layer_water
   public :: decomp_xi_t, litter_input_t
   public :: set_cas_air, blend_cas, cas_set_depth, cas_dry_air_mass, cas_content, cas_capacity_change
   public :: blend_ground_surface, blend_soil, blend_soil_carbon
   public :: soil_water_store, soil_energy_store
   public :: blend_decomp_xi, blend_litter_input, blend_patch_stores, settle_patch_stores, add_shed_water
   public :: add_owed_rates, clear_owed_rates
   public :: patch_block, alloc_patch_block, expand_patch_block, reorder_patch_block, free_patch_block
   public :: patch_physical_state
   public :: canopy_air_bad_field, canopy_air_field_name
   public :: DIST_PRIMARY, DIST_TREEFALL

   !--- A patch's disturbance class (patch_block%dist_type).
   integer(ik), parameter :: DIST_PRIMARY  = 1_ik   ! undisturbed / primary stand
   integer(ik), parameter :: DIST_TREEFALL = 2_ik   ! treefall-gap (age-0) patch

   !---~---
   !   The canopy air: three prognostic twins, each per unit of dry air, the depth that sizes the
   ! box, and the dry-air mass the patch's last fast step held
   ! (docs/science/canopy_air_space_biophysics.md).
   !---~---
   type :: cas_state_t
      real(wp) :: can_enthalpy = 0.0_wp                     ! [J/kg dry air] enthalpy per kg of dry air (prognostic)
      real(wp) :: can_mixr     = 0.0_wp                     ! [kg/kg dry air] vapour mixing ratio (prognostic)
      real(wp) :: can_co2      = CAN_CO2_UNSEEDED           ! [umol/mol] CO2 mixing ratio in dry air (prognostic)
      real(wp) :: can_temp     = UNSET_POSITIVE             ! [K]        diagnosed; unset until a start seeds it
      real(wp) :: can_depth    = CAN_DEPTH_UNSET            ! [m]        tallest cohort + freeboard, set by the slow step
      real(wp) :: dry_air_mass = 0.0_wp                     ! [kg dry air/m2] the last fast step's, which the next
                                                            !            step's change is booked from; 0 = none yet
   end type cas_state_t

   !---~---
   !   The ground's surface layers (docs/science/ground_surface_layers.md §1). A store holds water
   ! (liquid and ice) and its internal energy per ground area, its temperature and liquid fraction
   ! read off them; a store holding nothing is absent. A store alone is a parcel in passage: the
   ! free water, the condensate, a layer's totals.
   !---~---
   type :: ground_store_t
      real(wp) :: water  = 0.0_wp            ! [kg/m2] liquid and ice (prognostic)
      real(wp) :: energy = 0.0_wp            ! [J/m2]  internal energy (prognostic)
      real(wp) :: temp   = t_3ple            ! [K]     diagnosed
      real(wp) :: fliq   = 0.0_wp            ! [-]     liquid fraction, diagnosed
   end type ground_store_t

   !---~---
   !   One surface layer, the value a kernel works on: a store, its dry matter, and the depth of
   ! its frame. A porous layer's frame is its dry matter, its depth that matter over the
   ! material's bulk density (set_surface_layer_depth); a water layer's is its ice matrix, whose
   ! depth is prognostic and which holds no dry matter, and whose ice grains have a radius
   ! (none for a porous layer).
   !---~---
   type, extends(ground_store_t) :: surface_layer_t
      real(wp) :: dry_mass = 0.0_wp          ! [kg/m2] dry matter (the slow step's)
      real(wp) :: depth    = 0.0_wp          ! [m] the frame's depth
      real(wp) :: grain    = 0.0_wp          ! [m] a water layer's ice grains' radius (prognostic)
   end type surface_layer_t

   !---~---
   !   A patch's surface layers, one field per array, a slot per layer counted up from the soil
   ! (ed_ground_surface_params): the porous layers (LITTER_LAYER), then the water layer's layers,
   ! the pack, bottom first from WATER_LAYER, which hold snow, ice and ponded water, the bottom
   ! one's liquid beyond what its ice holds its free water, the pond. The pack's layers fill its
   ! slots from the bottom; the slots above its top hold nothing (water_layer_count).
   !---~---
   type :: ground_surface_state_t
      real(wp) :: dry_mass(N_SURFACE_LAYER_MAX) = 0.0_wp   ! [kg/m2] (the slow step's)
      real(wp) :: water(N_SURFACE_LAYER_MAX)    = 0.0_wp   ! [kg/m2] liquid and ice (prognostic)
      real(wp) :: energy(N_SURFACE_LAYER_MAX)   = 0.0_wp   ! [J/m2] internal energy (prognostic)
      real(wp) :: depth(N_SURFACE_LAYER_MAX)    = 0.0_wp   ! [m] the frame's depth
      real(wp) :: temp(N_SURFACE_LAYER_MAX)     = t_3ple   ! [K] diagnosed
      real(wp) :: fliq(N_SURFACE_LAYER_MAX)     = 0.0_wp   ! [-] liquid fraction, diagnosed
      real(wp) :: grain(N_SURFACE_LAYER_MAX)    = 0.0_wp   ! [m] a water layer's grain radius (prognostic)
   end type ground_surface_state_t

   !---~---
   !   The soil: each layer's water content (liquid and ice) and internal energy per
   ! volume, with its temperature and liquid fraction read off the two.
   !---~---
   type :: soil_state_t
      real(wp) :: theta(n_soil_layer_max)  = 0.0_wp   ! [m3/m3] volumetric water content (prognostic)
      real(wp) :: energy(n_soil_layer_max) = 0.0_wp   ! [J/m3]  internal energy (prognostic)
      real(wp) :: temp(n_soil_layer_max)   = 0.0_wp   ! [K]     diagnosed
      real(wp) :: fliq(n_soil_layer_max)   = 1.0_wp   ! [-]     liquid fraction, diagnosed
   end type soil_state_t

   !---~---
   !   The soil-carbon pools, the matrix state vector X (docs/science/soil_carbon.md
   ! §2) by IP_* index: written daily by soil_carbon_step, held fixed for the fast
   ! loop's heterotrophic respiration.
   !---~---
   type :: soil_carbon_state_t
      real(wp) :: carbon(N_SOIL_POOL) = 0.0_wp   ! [kgC/m2] by IP_* index, litter -> SOM -> passive
      !---~---
      !   lignin of the structural pools [kgC/m2], above (1) and below (2) ground, 0 <= L <= C:
      ! its fraction slows their decay
      !---~---
      real(wp) :: lignin(2) = 0.0_wp
   end type soil_carbon_state_t

   !---~---
   !   The day's decomposition scalars for soil_carbon_step: each pool's xi integrated
   ! over the day (docs/science/soil_carbon.md §7, eq. (5)), summed by the fast loop,
   ! by pool (IP_*).
   !---~---
   type :: decomp_xi_t
      real(wp) :: xi_days(N_SOIL_POOL) = 0.0_wp   ! [day] INT_day xi_j dt
      real(wp) :: rh_fast = 0.0_wp   ! [kgC/m2] today's fast-loop Rh, a check on soil_carbon_step's own
   end type decomp_xi_t

   !---~---
   !   The day's litter [kgC/m2/day], already split among the pools it enters
   ! (docs/science/soil_carbon.md §5).
   !---~---
   type :: litter_input_t
      real(wp) :: labile_grnd  = 0.0_wp      ! -> X(1) fast_grnd  (labile leaf, fruit; above-ground storage + wood)
      real(wp) :: labile_soil  = 0.0_wp      ! -> X(2) fast_soil  (labile fine root; below-ground storage + wood)
      real(wp) :: struct_grnd  = 0.0_wp      ! -> X(3) struct_grnd (structural leaf + CWD, above)
      real(wp) :: struct_soil  = 0.0_wp      ! -> X(4) struct_soil (structural fineroot + belowground CWD)
      real(wp) :: lignin_grnd  = 0.0_wp      ! lignin flux to struct_grnd (sets f_lignin of incoming litter)
      real(wp) :: lignin_soil  = 0.0_wp      ! lignin flux to struct_soil
      !---~---
      !   the same carbon by the tissue it came from, for output; they sum to the four pool streams.
      ! Leaf litter is counted after resorption, as a litter trap collects it.
      !---~---
      real(wp) :: leaf_c     = 0.0_wp      ! leaves (turnover, drop, dead plants)
      real(wp) :: fineroot_c = 0.0_wp      ! fine roots
      real(wp) :: wood_c     = 0.0_wp      ! wood of dead plants (stem + coarse roots)
      real(wp) :: storage_c  = 0.0_wp      ! non-structural carbon of dead plants
      real(wp) :: repro_c    = 0.0_wp      ! reproduction carbon that made no recruit (fruit, seed)
      real(wp) :: exudate_c  = 0.0_wp      ! root exudate (carbon the growth sink could not use)
      !---~---
      !   [J/m2] The dry heat labile_grnd brings the litter layer: each tissue's matter at its own
      ! temperature as it falls, as shed water carries its enthalpy (owed%enthalpy_rate).
      !---~---
      real(wp) :: heat_grnd  = 0.0_wp
   end type litter_input_t

   !---~---
   !   All patches of a polygon, sorted by site: an array per number, and an array of
   ! each store.
   !---~---
   type :: patch_block
      !--- 0. BLOCK RECORD
      integer(ik) :: n   = 0_ik       ! patches in use
      integer(ik) :: cap = 0_ik       ! allocated capacity
      !--- GENERATED patch fields: src/state/state_fields.toml, by scripts/lint/check_state_fields.py --write
      !--- 1. IDENTITY AND AREA
      integer(ik), allocatable :: global_id(:)   ! persistent id, never reused
      integer(ik), allocatable :: dist_type(:)   ! disturbance/land-use class
      integer(ik), allocatable :: owner_site(:)  ! its site in the polygon's site block; the first until placed in another
      real(wp),    allocatable :: area(:)        ! fraction of its site, sum = 1 (kept real64)
      real(wp),    allocatable :: age(:)         ! [yr]
      !--- 2. COHORT MAP: a CSR map into the cohort block (rebuild_cohort_map derives it, so a reorder leaves it)
      integer(ik), allocatable :: cohort_offset(:)  ! first cohort of the patch (1-based)
      integer(ik), allocatable :: cohort_count(:)   ! cohorts in the patch
      !--- 3. RECRUIT BANK
      real(wp),    allocatable :: recruit_pool(:,:)  ! [plant/m2] (pft, patch) recruits waiting to reach min_recruit_size
      !--- 4. CANOPY AIR
      type(cas_state_t), allocatable :: cas(:)  ! canopy air
      !--- 5. GROUND SURFACE LAYERS
      type(ground_surface_state_t), allocatable :: ground_surface(:)  ! the water layer and the litter
      !--- 6. SOIL WATER AND HEAT
      type(soil_state_t), allocatable :: soil(:)  ! soil water and heat
      !--- 7. SOIL CARBON
      type(soil_carbon_state_t), allocatable :: soil_carbon(:)  ! soil-carbon pools
      !--- 8. OWED RATES: made at the slow step, delivered by the next fast window, then cleared
      type(owed_t), allocatable :: owed(:)  ! shed water and its enthalpy, growth respiration (ed_state_coupling)
      !--- 9. WITHIN-STEP ACCUMULATORS (reset each step, never restarted)
      !---~---
      !   On the patch, not local to the slow driver, so a patch made or fused partway through the
      ! step keeps its own sums.
      !---~---
      type(decomp_xi_t),    allocatable :: decomp_xi(:)  ! the day's decomposition scalars
      type(litter_input_t), allocatable :: litter_in(:)  ! [kgC/m2/day] this step's litter
      !--- 10. SOLVER MEMORY
      !---~---
      !   Per patch, so a patch's first sub-step does not depend on which patch ran before it, or on
      ! the thread schedule (docs/science/numerical_scheme.md §3).
      !---~---
      real(wp),    allocatable :: adapt_dt_last(:)  ! [s] last accepted fast-loop sub-step
      !---~---
      !   The patch's wall time in the last fast window, which orders the next window's patch loop
      ! costliest first. Scheduling only: no result reads it, and it is never restarted.
      !---~---
      real(wp),    allocatable :: fast_cost(:)      ! [s]
      !--- END GENERATED patch fields
      !--- 11. OUTPUT ACCUMULATORS (ed_diag_vars; never restarted)
      type(patch_diag_block) :: diag   ! the fast loop's rows, then the slow step's
   end type patch_block

contains

   !---~---
   !   BLENDS: the store of a patch made from two, in a fusion or a disturbance gap. w1
   ! and w2 are area fractions, w1 = a1/(a1+a2), so a quantity per ground area keeps its
   ! site total; the canopy air is weighted by air mass instead. A blend mixes only what
   ! is stored and conserved. What those amounts imply -- the temperatures and liquid
   ! fractions, the porous layers' depths, the water layer's frame -- the caller reads off
   ! them once its blends are done (settle_patch_stores), as a fused cohort's size and
   ! temperatures are read off its merged carbon and energy
   ! (docs/science/coupled_biophysics.md, "Mixing two patches").
   !---~---

   !---~---
   !   Mix two canopy airs on what each quantity is per: enthalpy, vapour and CO2 are all per
   ! unit of dry air, so they mix on the dry air's mass, area x depth (the site's dry-air density
   ! cancels). The depth is area-weighted, the merged volume over the merged ground, and that is
   ! also the total mass weight.
   !---~---
   pure function blend_cas(w1, a, w2, b) result(c)
      real(wp),          intent(in) :: w1, w2
      type(cas_state_t), intent(in) :: a, b
      type(cas_state_t)             :: c
      real(wp) :: m1, m2, mt
      m1 = w1 * a%can_depth
      m2 = w2 * b%can_depth
      mt = m1 + m2
      c%can_depth = mt                                   ! = w1*d1 + w2*d2, the area-weighted depth
      !--- The last step's dry-air mass adds by area; with either unset the blend stays unset.
      if (a%dry_air_mass > 0.0_wp .and. b%dry_air_mass > 0.0_wp)                                    &
         c%dry_air_mass = w1 * a%dry_air_mass + w2 * b%dry_air_mass
      if (mt > tiny_num) then        ! below it, a blend has no air mass to conserve
         c%can_enthalpy = (m1 * a%can_enthalpy + m2 * b%can_enthalpy) / mt
         c%can_mixr     = (m1 * a%can_mixr     + m2 * b%can_mixr    ) / mt
         c%can_co2      = (m1 * a%can_co2      + m2 * b%can_co2     ) / mt
      else
         !--- both boxes are empty: nothing to conserve, so area weights
         c%can_enthalpy = w1 * a%can_enthalpy + w2 * b%can_enthalpy
         c%can_mixr     = w1 * a%can_mixr     + w2 * b%can_mixr
         c%can_co2      = w1 * a%can_co2      + w2 * b%can_co2
      end if
   end function blend_cas

   !---~---
   !   The canopy air filled with an air of the given temperature, specific humidity and CO2, held
   ! per unit of dry air: its mixing ratio, and its enthalpy at that temperature and mixing ratio.
   ! A start seeds the box this way from the air above it.
   !---~---
   elemental subroutine set_cas_air(cas, temp, shv, co2)
      type(cas_state_t), intent(inout) :: cas
      real(wp),          intent(in)    :: temp   ! [K]
      real(wp),          intent(in)    :: shv    ! [kg/kg] specific humidity
      real(wp),          intent(in)    :: co2    ! [umol/mol]
      cas%can_temp     = temp
      cas%can_mixr     = specific_humidity_to_mixing_ratio(shv)
      cas%can_co2      = co2
      cas%can_enthalpy = cas_temp_to_enthalpy(temp, cas%can_mixr)
   end subroutine set_cas_air

   !---~---
   !   Resize the canopy-air box when the canopy height changes. The box is open: a
   ! deeper canopy entrains air from above at the canopy-air state, so the intensive
   ! state stays and the content changes. The optional *_open outputs, which need
   ! rho_dry, report that exchange for a caller to book
   ! (docs/science/canopy_air_space_biophysics.md, the canopy air's three variables).
   !---~---
   pure subroutine cas_set_depth(cas, depth_new, rho_dry, de_open, dw_open, dc_open)
      type(cas_state_t),  intent(inout) :: cas
      real(wp),           intent(in)    :: depth_new  ! [m] new CAS depth
      real(wp), optional, intent(in)    :: rho_dry    ! [kg dry air/m3] the dry air's density
      real(wp), optional, intent(out)   :: de_open    ! [J/m2]     energy    entrained (+) / detrained (-)
      real(wp), optional, intent(out)   :: dw_open    ! [kg/m2]    vapour    entrained (+) / detrained (-)
      real(wp), optional, intent(out)   :: dc_open    ! [umol/m2]  CO2       entrained (+) / detrained (-)
      real(wp) :: dmass, de, dw, dc
      dmass = 0.0_wp
      if (present(rho_dry)) dmass = cas_dry_air_mass(rho_dry, depth_new - cas%can_depth)
      call cas_content(cas, dmass, de, dw, dc)
      if (present(de_open)) de_open = de
      if (present(dw_open)) dw_open = dw
      if (present(dc_open)) dc_open = dc
      cas%can_depth = depth_new
   end subroutine cas_set_depth

   !---~---
   !   The canopy air's dry-air mass [kg dry air/m2], the capacity of its three variables: the
   ! dry air's density times the depth; over mmdry it is the dry air's moles, CO2's capacity
   ! (docs/science/canopy_air_space_biophysics.md eq. (1)). The fast step and the slow ledger
   ! both take it from here.
   !---~---
   elemental real(wp) function cas_dry_air_mass(rho_dry, depth) result(dry_air_mass)
      real(wp), intent(in) :: rho_dry   ! [kg dry air/m3] the dry air's density
      real(wp), intent(in) :: depth     ! [m]             canopy-air depth
      dry_air_mass = rho_dry * depth
   end function cas_dry_air_mass

   !---~---
   !   What a dry-air mass holds at the canopy air's state: its energy and its vapour, per kg of
   ! dry air, and its CO2, per mole of dry air (over mmdry). The air a depth change entrains and
   ! the change between two steps' masses both take it from here.
   !---~---
   elemental subroutine cas_content(cas, dry_air_mass, energy, water, co2)
      type(cas_state_t), intent(in)  :: cas
      real(wp),          intent(in)  :: dry_air_mass   ! [kg dry air/m2] (< 0: air given up)
      real(wp),          intent(out) :: energy         ! [J/m2]
      real(wp),          intent(out) :: water          ! [kg/m2]
      real(wp),          intent(out) :: co2            ! [umol/m2]
      energy = dry_air_mass * cas%can_enthalpy
      water  = dry_air_mass * cas%can_mixr
      co2    = dry_air_mass / mmdry * cas%can_co2
   end subroutine cas_content

   !---~---
   !   The canopy air's content change when its dry-air mass moves between fast steps: the dry
   ! air's density follows the canopy air's temperature, humidity and pressure, and the slow step
   ! resizes its depth. Each step closes its own budgets at its own mass, so the change between
   ! two steps is booked here, as a budget term: this step's dry-air mass less the last step's,
   ! times the content per unit of dry air at this step's start (the open box takes in or gives
   ! up air at its own state). Zero until a step has set the mass
   ! (docs/science/canopy_air_space_biophysics.md eq. (3)).
   !---~---
   elemental subroutine cas_capacity_change(cas, dry_air_mass, d_energy, d_water, d_co2)
      type(cas_state_t), intent(in)  :: cas
      real(wp),          intent(in)  :: dry_air_mass     ! [kg dry air/m2] this step's
      real(wp),          intent(out) :: d_energy         ! [J/m2]    + gained
      real(wp),          intent(out) :: d_water          ! [kg/m2]   + gained
      real(wp),          intent(out) :: d_co2            ! [umol/m2] + gained
      d_energy = 0.0_wp
      d_water  = 0.0_wp
      d_co2    = 0.0_wp
      if (cas%dry_air_mass <= 0.0_wp) return
      call cas_content(cas, dry_air_mass - cas%dry_air_mass, d_energy, d_water, d_co2)
   end subroutine cas_capacity_change

   !---~---
   !   The soil column's water [kg/m2] and internal energy [J/m2], from theta [m3/m3] and the energy
   ! per volume [J/m3] over the layer thicknesses: plain ascending loops, which the fast step's and
   ! the slow step's ledgers both take from here.
   !---~---
   pure function soil_water_store(theta, dz, nsl) result(w)
      real(wp),    intent(in) :: theta(:), dz(:)
      integer(ik), intent(in) :: nsl
      real(wp) :: w
      integer(ik) :: k
      w = 0.0_wp
      do k = 1_ik, nsl
         w = w + theta(k) * dz(k) * rho_h2o
      end do
   end function soil_water_store

   pure function soil_energy_store(soil_energy, dz, nsl) result(e)
      real(wp),    intent(in) :: soil_energy(:), dz(:)
      integer(ik), intent(in) :: nsl
      real(wp) :: e
      integer(ik) :: k
      e = 0.0_wp
      do k = 1_ik, nsl
         e = e + soil_energy(k) * dz(k)
      end do
   end function soil_energy_store

   !---~---
   !   The ground's surface layers area-weighted: the porous layers slot by slot, each one's dry
   ! matter, water, energy and frame depth, all extensive, and the packs layer by layer as their
   ! depths' shares meet (blend_pack), ice that freezes as they mix of grains of refrozen_radius
   ! [m]. The porous layers' depths, and every layer's temperature and liquid fraction, are read
   ! off these by settle_patch_stores.
   !---~---
   pure function blend_ground_surface(w1, a, w2, b, refrozen_radius) result(c)
      real(wp),                     intent(in) :: w1, w2
      type(ground_surface_state_t), intent(in) :: a, b
      real(wp),                     intent(in) :: refrozen_radius
      type(ground_surface_state_t)             :: c
      integer(ik) :: k
      do k = 1_ik, N_POROUS
         c%dry_mass(k) = w1 * a%dry_mass(k) + w2 * b%dry_mass(k)
         c%water(k)    = w1 * a%water(k)    + w2 * b%water(k)
         c%energy(k)   = w1 * a%energy(k)   + w2 * b%energy(k)
         c%depth(k)    = w1 * a%depth(k)    + w2 * b%depth(k)
      end do
      if (water_layer_count(a) >= water_layer_count(b)) then
         call blend_pack(w1, a, w2, b, refrozen_radius, c)
      else
         call blend_pack(w2, b, w1, a, refrozen_radius, c)
      end if
   end function blend_ground_surface

   !---~---
   !   Two packs area-weighted, the one of more layers, g, keeping its layers: each layer of the
   ! other, o, gives each of g's layers what of it lies at the same shares of its own pack's
   ! depth, top down, so each pack's top snow mixes with the other's (each layer at an equal
   ! share of a pack of no depth), the last of g's layers it reaches taking what is left of it,
   ! so each amount is passed whole. Each layer's water, energy and matrix depth mix as amounts;
   ! its ice grains' radius is the mix's (grain_radius_mix), and where the mixed energy melts
   ! or freezes some of the ice the matrix follows it (matrix_depth_update), the ice that forms of
   ! grains of refrozen_radius [m] (refrozen_grain_radius).
   !---~---
   pure subroutine blend_pack(wg, g, wo, o, refrozen_radius, c)
      real(wp),                     intent(in)    :: wg, wo
      type(ground_surface_state_t), intent(in)    :: g, o
      real(wp),                     intent(in)    :: refrozen_radius
      type(ground_surface_state_t), intent(inout) :: c
      real(wp)    :: fg(0:N_WATER_MAX), fo(0:N_WATER_MAX)   ! each pack's layer bounds, shares of its depth from its top
      real(wp)    :: share(N_WATER_MAX, N_WATER_MAX)       ! of o's layer i, the share layer j of g takes
      real(wp)    :: ice_mixed(N_WATER_MAX), w, ice, width
      type(surface_layer_t) :: part, cell(N_WATER_MAX)
      integer(ik) :: ng, no, i, j, last
      ng = water_layer_count(g)
      no = water_layer_count(o)
      call pack_depth_shares(g, ng, fg)
      call pack_depth_shares(o, no, fo)
      share = 0.0_wp
      do i = 1_ik, no
         last  = 0_ik
         width = fo(i) - fo(i - 1_ik)
         do j = 1_ik, ng
            if (width > 0.0_wp) then
               share(j, i) = max(0.0_wp, min(fg(j), fo(i)) - max(fg(j - 1_ik), fo(i - 1_ik))) / width
            else if (last == 0_ik .and. fg(j) >= fo(i)) then
               share(j, i) = 1.0_wp   ! a layer of no depth: whole to the one its place lies in
            end if
            if (share(j, i) > 0.0_wp) last = j
         end do
         if (last > 0_ik) share(last, i) = 1.0_wp - (sum(share(1:ng, i)) - share(last, i))
      end do
      do j = 1_ik, ng
         cell(j) = surface_layer_t()
         ice_mixed(j) = 0.0_wp
         do i = 0_ik, no
            if (i == 0_ik) then
               part = surface_layer_of(g, WATER_LAYER + ng - j)
               w    = wg
            else
               if (.not. (share(j, i) > 0.0_wp)) cycle
               part = surface_layer_of(o, WATER_LAYER + no - i)
               w    = wo * share(j, i)
            end if
            ice = w * water_layer_ice(part)
            cell(j)%grain  = grain_radius_mix(ice_mixed(j), cell(j)%grain, ice, part%grain)
            ice_mixed(j)   = ice_mixed(j) + ice
            cell(j)%water  = cell(j)%water  + w * part%water
            cell(j)%energy = cell(j)%energy + w * part%energy
            cell(j)%depth  = cell(j)%depth  + w * part%depth
         end do
         call set_water_layer_temp(cell(j))
         cell(j)%grain = refrozen_grain_radius(cell(j)%grain, ice_mixed(j), water_layer_ice(cell(j)), refrozen_radius)
         cell(j)%depth = matrix_depth_update(cell(j)%depth, ice_mixed(j), water_layer_ice(cell(j)))
         call put_surface_layer(c, WATER_LAYER + ng - j, cell(j))
      end do
   end subroutine blend_pack

   !---~---
   !   A pack's n layers' bounds top down as shares of its whole depth, each layer's its depth
   ! (surface_layer_total_depth); each layer an equal share of a pack of no depth.
   !---~---
   pure subroutine pack_depth_shares(gs, n, f)
      type(ground_surface_state_t), intent(in)  :: gs
      integer(ik),                  intent(in)  :: n
      real(wp),                     intent(out) :: f(0:N_WATER_MAX)
      type(surface_layer_t) :: layer
      real(wp)    :: thick(N_WATER_MAX), total
      integer(ik) :: j
      f = 0.0_wp
      do j = 1_ik, n
         layer    = surface_layer_of(gs, WATER_LAYER + n - j)
         thick(j) = surface_layer_total_depth(layer%depth, water_layer_ice(layer), layer%fliq * layer%water)
      end do
      total = sum(thick(1:n))
      do j = 1_ik, n
         if (total > 0.0_wp) then
            f(j) = f(j - 1_ik) + thick(j) / total
         else
            f(j) = real(j, wp) / real(n, wp)
         end if
      end do
      if (n > 0_ik) f(n) = 1.0_wp
   end subroutine pack_depth_shares

   pure function blend_soil(w1, a, w2, b) result(c)
      real(wp),           intent(in) :: w1, w2
      type(soil_state_t), intent(in) :: a, b
      type(soil_state_t)             :: c
      c%theta  = w1 * a%theta  + w2 * b%theta
      c%energy = w1 * a%energy + w2 * b%energy
   end function blend_soil

   pure function blend_soil_carbon(w1, a, w2, b) result(c)
      real(wp),                  intent(in) :: w1, w2
      type(soil_carbon_state_t), intent(in) :: a, b
      type(soil_carbon_state_t)             :: c
      c%carbon = w1 * a%carbon + w2 * b%carbon
      c%lignin = w1 * a%lignin + w2 * b%lignin
   end function blend_soil_carbon

   pure function blend_decomp_xi(w1, a, w2, b) result(c)
      real(wp),          intent(in) :: w1, w2
      type(decomp_xi_t), intent(in) :: a, b
      type(decomp_xi_t)             :: c
      c%xi_days = w1 * a%xi_days + w2 * b%xi_days
      c%rh_fast = w1 * a%rh_fast + w2 * b%rh_fast
   end function blend_decomp_xi

   pure function blend_litter_input(w1, a, w2, b) result(c)
      real(wp),             intent(in) :: w1, w2
      type(litter_input_t), intent(in) :: a, b
      type(litter_input_t)             :: c
      c%labile_grnd   = w1 * a%labile_grnd   + w2 * b%labile_grnd
      c%labile_soil   = w1 * a%labile_soil   + w2 * b%labile_soil
      c%struct_grnd   = w1 * a%struct_grnd   + w2 * b%struct_grnd
      c%struct_soil   = w1 * a%struct_soil   + w2 * b%struct_soil
      c%lignin_grnd   = w1 * a%lignin_grnd   + w2 * b%lignin_grnd
      c%lignin_soil   = w1 * a%lignin_soil   + w2 * b%lignin_soil
      c%leaf_c        = w1 * a%leaf_c        + w2 * b%leaf_c
      c%fineroot_c    = w1 * a%fineroot_c    + w2 * b%fineroot_c
      c%wood_c        = w1 * a%wood_c        + w2 * b%wood_c
      c%storage_c     = w1 * a%storage_c     + w2 * b%storage_c
      c%repro_c       = w1 * a%repro_c       + w2 * b%repro_c
      c%exudate_c     = w1 * a%exudate_c     + w2 * b%exudate_c
      c%heat_grnd     = w1 * a%heat_grnd     + w2 * b%heat_grnd
   end function blend_litter_input


   !--- THE GROUND'S SURFACE LAYERS: what they hold, their temperature and their exchanges

   !--- Whether a store holds anything: water, or the energy a store that gave its last water keeps.
   pure logical function ground_store_present(store)
      class(ground_store_t), intent(in) :: store
      ground_store_present = store%water /= 0.0_wp .or. store%energy /= 0.0_wp
   end function ground_store_present

   !---~---
   !   Move water [kg/m2] and the energy it carries [J/m2] from one store to another, a matched
   ! pair: what the one gives the other takes, so every ledger that holds both sees no change. A
   ! store asked for more water than it holds beyond round-off stops the run; within round-off it
   ! gives what it holds. The amounts arrive as copies (value), so a store may give all it holds
   ! by passing its own water and energy.
   !---~---
   pure subroutine store_move(from, to, water, energy)
      class(ground_store_t), intent(inout) :: from, to
      real(wp), value,       intent(in)    :: water, energy
      real(wp) :: moved
      moved = water
      if (water > from%water) then
         if (.not. within_roundoff(from%water - water, from%water + water))                                   &
            error stop 'store_move: a store gave more water than it held'
         moved = from%water
      end if
      from%water  = from%water  - moved
      from%energy = from%energy - energy
      to%water    = to%water    + moved
      to%energy   = to%energy   + energy
   end subroutine store_move

   !--- Surface layer k of a patch's record, as the one layer a kernel works on.
   pure function surface_layer_of(gs, k) result(layer)
      type(ground_surface_state_t), intent(in) :: gs
      integer(ik),                  intent(in) :: k
      type(surface_layer_t) :: layer
      layer%dry_mass = gs%dry_mass(k)
      layer%water    = gs%water(k)
      layer%energy   = gs%energy(k)
      layer%depth    = gs%depth(k)
      layer%temp     = gs%temp(k)
      layer%fliq     = gs%fliq(k)
      layer%grain    = gs%grain(k)
   end function surface_layer_of

   !--- A layer back into slot k of a patch's record.
   pure subroutine put_surface_layer(gs, k, layer)
      type(ground_surface_state_t), intent(inout) :: gs
      integer(ik),                  intent(in)    :: k
      type(surface_layer_t),        intent(in)    :: layer
      gs%dry_mass(k) = layer%dry_mass
      gs%water(k)    = layer%water
      gs%energy(k)   = layer%energy
      gs%depth(k)    = layer%depth
      gs%temp(k)     = layer%temp
      gs%fliq(k)     = layer%fliq
      gs%grain(k)    = layer%grain
   end subroutine put_surface_layer

   !---~---
   !   The ground's surface layers' water [kg/m2] and energy [J/m2] together, the stores the fast,
   ! slow and restart ledgers read: the pack's layers', then the porous layers'.
   !---~---
   pure function surface_layer_totals(gs) result(store)
      type(ground_surface_state_t), intent(in) :: gs
      type(ground_store_t) :: store
      integer(ik) :: k
      store%water  = gs%water(WATER_LAYER)
      store%energy = gs%energy(WATER_LAYER)
      do k = WATER_LAYER + 1_ik, N_SURFACE_LAYER_MAX
         store%water  = store%water  + gs%water(k)
         store%energy = store%energy + gs%energy(k)
      end do
      do k = 1_ik, N_POROUS
         store%water  = store%water  + gs%water(k)
         store%energy = store%energy + gs%energy(k)
      end do
   end function surface_layer_totals

   !---~---
   !   [K] The temperature of the ground's top beneath the water layer, which the canopy air's
   ! stability and the buried tissue read: the porous layers' and the top soil node's, each
   ! weighted by its exposed share in the water layer's gaps (exposed_shares), the porous layers
   ! top down by their covers (porous_layer_cover). A whole sheet of litter is the litter's; no
   ! litter is the soil's.
   !---~---
   pure real(wp) function surface_layer_top_temp(gs, soil_temp_top, cover) result(t)
      type(ground_surface_state_t), intent(in) :: gs
      real(wp),                     intent(in) :: soil_temp_top    ! [K]
      real(wp),                     intent(in) :: cover(N_POROUS)  ! [-] each porous layer's
      real(wp)    :: top_down(N_POROUS), share(N_POROUS), share_soil
      integer(ik) :: k
      top_down = cover(N_POROUS:1:-1)
      call exposed_shares(N_POROUS, top_down, share, share_soil)
      t = share_soil * soil_temp_top
      do k = 1_ik, N_POROUS
         if (share(k) > 0.0_wp) t = t + share(k) * gs%temp(N_POROUS + 1_ik - k)
      end do
   end function surface_layer_top_temp

   !---~---
   !   A porous layer's water retention and conductivity, its material's as a soil layer's
   ! (build_soil_layer_curve), at its depth.
   !---~---
   pure function surface_layer_curve(m, layer) result(c)
      type(porous_material_t), intent(in) :: m
      type(surface_layer_t),   intent(in) :: layer
      type(soil_layer_curve_t)            :: c
      call build_soil_layer_curve(m%retention, m%theta_sat, m%theta_res, m%curve_par_a, m%curve_par_n, m%ksat,     &
                                  layer%depth, c)
   end function surface_layer_curve

   !---~---
   !   A porous layer's temperature and liquid fraction from its energy on its freezing curve, the
   ! soil's law (porous_layer_temp, docs/science/soil_biophysics.md eq. (15)): its water over its
   ! depth, its dry matter's heat capacity, and its material's curve at its depth
   ! (surface_layer_curve). Water left where the matter has gone is that water's, on pure water's
   ! law; the triple point, all liquid, where there is nothing.
   !---~---
   pure subroutine set_porous_layer_temp(layer, m)
      type(surface_layer_t),   intent(inout) :: layer
      type(porous_material_t), intent(in)    :: m
      layer%temp = t_3ple
      layer%fliq = 1.0_wp
      if (layer%dry_mass > 0.0_wp) then
         call porous_layer_temp(layer%energy / layer%depth, layer%water / (rho_h2o * layer%depth),                &
                                cp_organic * layer%dry_mass / layer%depth, surface_layer_curve(m, layer),          &
                                layer%temp, layer%fliq)
      else if (layer%water > 0.0_wp) then
         call internal_energy_to_temp(layer%energy, layer%water, 0.0_wp, layer%temp, layer%fliq)
      end if
   end subroutine set_porous_layer_temp

   !--- The water layer's temperature and liquid fraction from its energy; the triple point, frozen, when it holds no water.
   elemental subroutine set_water_layer_temp(layer)
      type(surface_layer_t), intent(inout) :: layer
      if (layer%water > 0.0_wp) then
         call internal_energy_to_temp(layer%energy, layer%water, 0.0_wp, layer%temp, layer%fliq)
      else
         layer%temp = t_3ple
         layer%fliq = 0.0_wp
      end if
   end subroutine set_water_layer_temp

   !--- [kg/m2] The water layer's ice, from its water and its liquid fraction.
   elemental real(wp) function water_layer_ice(layer) result(ice)
      type(surface_layer_t), intent(in) :: layer
      ice = (1.0_wp - layer%fliq) * layer%water
   end function water_layer_ice

   !--- How many layers the pack holds: its slots from the bottom up to the highest that holds anything (ground_store_present).
   pure integer(ik) function water_layer_count(gs) result(n)
      type(ground_surface_state_t), intent(in) :: gs
      integer(ik) :: j
      n = 0_ik
      do j = 1_ik, N_WATER_MAX
         if (ground_store_present(surface_layer_of(gs, WATER_LAYER + j - 1_ik))) n = j
      end do
   end function water_layer_count

   !--- [kg/m2] The pack's water, liquid and ice, over its layers.
   pure real(wp) function pack_water(gs) result(w)
      type(ground_surface_state_t), intent(in) :: gs
      integer(ik) :: k
      w = 0.0_wp
      do k = WATER_LAYER, N_SURFACE_LAYER_MAX
         w = w + gs%water(k)
      end do
   end function pack_water

   !--- [kg/m2] The pack's ice over its layers.
   pure real(wp) function pack_ice(gs) result(ice)
      type(ground_surface_state_t), intent(in) :: gs
      integer(ik) :: k
      ice = 0.0_wp
      do k = WATER_LAYER, N_SURFACE_LAYER_MAX
         ice = ice + water_layer_ice(surface_layer_of(gs, k))
      end do
   end function pack_ice

   !--- [m] The depth of the pack's ice matrix over its layers.
   pure real(wp) function pack_matrix_depth(gs) result(d)
      type(ground_surface_state_t), intent(in) :: gs
      integer(ik) :: k
      d = 0.0_wp
      do k = WATER_LAYER, N_SURFACE_LAYER_MAX
         d = d + gs%depth(k)
      end do
   end function pack_matrix_depth

   !--- [m] The pack's whole depth over its layers, each one's matrix or its water, whichever is deeper (surface_layer_total_depth).
   pure real(wp) function pack_total_depth(gs) result(d)
      type(ground_surface_state_t), intent(in) :: gs
      integer(ik) :: k
      d = 0.0_wp
      do k = WATER_LAYER, N_SURFACE_LAYER_MAX
         d = d + surface_layer_total_depth(gs%depth(k), (1.0_wp - gs%fliq(k)) * gs%water(k), gs%fliq(k) * gs%water(k))
      end do
   end function pack_total_depth

   !--- Each surface layer's temperature and liquid fraction from its energy, by its kind's law.
   pure subroutine set_surface_layer_temps(gs, params)
      type(ground_surface_state_t),        intent(inout) :: gs
      type(ground_surface_layer_params_t), intent(in)    :: params
      type(surface_layer_t) :: layer
      integer(ik) :: k
      do k = 1_ik, N_POROUS
         layer = surface_layer_of(gs, k)
         call set_porous_layer_temp(layer, params%porous(k))
         call put_surface_layer(gs, k, layer)
      end do
      do k = WATER_LAYER, N_SURFACE_LAYER_MAX
         layer = surface_layer_of(gs, k)
         call set_water_layer_temp(layer)
         call put_surface_layer(gs, k, layer)
      end do
   end subroutine set_surface_layer_temps

   !--- Each porous layer's depth from its dry matter, over its material's bulk density (porous_layer_depth).
   pure subroutine set_surface_layer_depth(gs, params)
      type(ground_surface_state_t),        intent(inout) :: gs
      type(ground_surface_layer_params_t), intent(in)    :: params
      integer(ik) :: k
      do k = 1_ik, N_POROUS
         gs%depth(k) = porous_layer_depth(gs%dry_mass(k), params%porous(k)%bulk_density)
      end do
   end subroutine set_surface_layer_depth

   !---~---
   !   Each porous layer's dry matter from its source's carbon, as a cohort's size follows its
   ! carbon (docs/science/ground_surface_layers.md §5): the above-ground metabolic litter pool's
   ! [kgC/m2] (mass_source), a layer only from min_depth (porous_layer_matter), or none. The
   ! step's inputs to that pool, matter_in [kg/m2] with its dry heat heat_in [J/m2] (given
   ! together; litter_input_t's heat_grnd), enter at the temperatures their tissues fell at,
   ! where there is a layer to enter. The rest of the change, matter that decomposed or that a
   ! blend brought, moves at the layer's temperature, or at t_new [K] (the top soil layer's) in
   ! a layer it starts. A layer that goes holding no water takes all its energy with its matter,
   ! the energy of its matter alone (its temperature is read off it only to the phase law's
   ! tolerance, far coarser than round-off). heat [J/m2] returns the dry heat that came in (out
   ! if < 0), for the caller to declare. The depth follows the matter; the water stays, and what
   ! new matter brings is set_surface_layer_water's.
   !---~---
   pure subroutine set_litter_layer_from_carbon(gs, params, litter_carbon, t_new, heat, matter_in, heat_in)
      type(ground_surface_state_t),        intent(inout) :: gs
      type(ground_surface_layer_params_t), intent(in)    :: params
      real(wp),                            intent(in)    :: litter_carbon   ! [kgC/m2]
      real(wp),                            intent(in)    :: t_new           ! [K]
      real(wp),                            intent(out)   :: heat            ! [J/m2]
      real(wp),                  optional, intent(in)    :: matter_in       ! [kg/m2]
      real(wp),                  optional, intent(in)    :: heat_in         ! [J/m2]
      real(wp)    :: target(N_POROUS), temp, dm, q_dry, m_in, q_in
      logical     :: fed(N_POROUS)   ! the slot the inputs enter: the pool's, with a layer after
      integer(ik) :: k
      heat = 0.0_wp
      m_in = 0.0_wp
      q_in = 0.0_wp
      if (present(matter_in)) then
         m_in = matter_in
         q_in = heat_in
      end if
      do k = 1_ik, N_POROUS
         target(k) = 0.0_wp
         if (params%porous(k)%mass_source == MASS_FROM_METABOLIC_LITTER)                                     &
            target(k) = porous_layer_matter(c2b * litter_carbon, params%porous(k)%bulk_density, params%min_depth)
         fed(k) = params%porous(k)%mass_source == MASS_FROM_METABOLIC_LITTER .and. target(k) > 0.0_wp      &
                  .and. m_in > 0.0_wp
      end do
      if (all(target == gs%dry_mass(1:N_POROUS)) .and. .not. any(fed)) return
      call set_surface_layer_temps(gs, params)
      do k = 1_ik, N_POROUS
         if (target(k) == gs%dry_mass(k) .and. .not. fed(k)) cycle
         temp = gs%temp(k)
         if (gs%dry_mass(k) <= 0.0_wp) temp = t_new
         dm    = target(k) - gs%dry_mass(k)
         q_dry = cp_organic * dm * temp
         if (fed(k)) q_dry = q_in + cp_organic * (dm - m_in) * temp
         if (target(k) <= 0.0_wp .and. .not. (gs%water(k) > 0.0_wp)) q_dry = -gs%energy(k)
         gs%dry_mass(k) = target(k)
         gs%energy(k)   = gs%energy(k) + q_dry
         heat = heat + q_dry
      end do
      call set_surface_layer_depth(gs, params)
      call set_surface_layer_temps(gs, params)
   end subroutine set_litter_layer_from_carbon

   !---~---
   !   The water the dry matter that arrived in each porous layer (beyond dry_before [kg/m2]) holds
   ! at matric head `head` [m], its own volume's on its material's curve, as a cohort's tissue
   ! water at birth is set from a potential: with water_energy [J/kg] per kilogram, and all layers
   ! together no more than spare [kg/m2] where it is given (what is left returns in it). Then what
   ! a layer holds beyond its saturation, the water matter that left did not take, passes to the
   ! water layer (spill_surface_layer_water). added [kg/m2] and e_added [J/m2] return the water
   ! that came and its energy, for the caller to take from where it came. Where no layer's matter
   ! changed, nothing is done.
   !---~---
   pure subroutine set_surface_layer_water(gs, params, dry_before, head, water_energy, added, e_added, spare)
      type(ground_surface_state_t),        intent(inout) :: gs
      type(ground_surface_layer_params_t), intent(in)    :: params
      real(wp),                            intent(in)    :: dry_before(:)   ! [kg/m2] (porous layer)
      real(wp),                            intent(in)    :: head            ! [m]
      real(wp),                            intent(in)    :: water_energy    ! [J/kg]
      real(wp),                            intent(out)   :: added, e_added  ! [kg/m2], [J/m2]
      real(wp),                  optional, intent(inout) :: spare           ! [kg/m2]
      real(wp)    :: dm, theta, add, e_add
      integer(ik) :: k
      added   = 0.0_wp
      e_added = 0.0_wp
      if (all(gs%dry_mass(1:N_POROUS) == dry_before)) return
      do k = 1_ik, N_POROUS
         dm = gs%dry_mass(k) - dry_before(k)
         if (.not. (dm > 0.0_wp)) cycle
         associate (m => params%porous(k))
            theta = soil_head_to_theta(m%retention, head, m%theta_sat, m%theta_res, m%curve_par_a, m%curve_par_n)
            add   = theta * rho_h2o * dm / m%bulk_density
         end associate
         if (present(spare)) then
            add   = max(0.0_wp, min(add, spare))
            spare = spare - add
         end if
         e_add = add * water_energy
         gs%water(k)  = gs%water(k)  + add
         gs%energy(k) = gs%energy(k) + e_add
         added   = added   + add
         e_added = e_added + e_add
      end do
      call spill_surface_layer_water(gs, params)
   end subroutine set_surface_layer_water

   !---~---
   !   [J/m2] A porous layer's energy at a temperature [K] with the matter and water it holds, on
   ! its freezing curve (porous_layer_energy); none with no matter.
   !---~---
   pure real(wp) function surface_layer_energy_at(layer, m, temp) result(e)
      type(surface_layer_t),   intent(in) :: layer
      type(porous_material_t), intent(in) :: m
      real(wp),                intent(in) :: temp
      e = 0.0_wp
      if (layer%dry_mass <= 0.0_wp) return
      e = porous_layer_energy(temp, layer%water / (rho_h2o * layer%depth), cp_organic * layer%dry_mass / layer%depth, &
                              surface_layer_curve(m, layer)) * layer%depth
   end function surface_layer_energy_at

   !---~---
   !   The water each porous layer holds beyond its saturation passes to the pack's bottom layer,
   ! its free water (store_move): its pores cannot hold it. It takes the energy that leaves the layer at its
   ! temperature on its freezing curve (surface_layer_energy_at), so the layer keeps its
   ! temperature. A slot with no matter holds nothing: all it holds, water and energy, a
   ! round-off's included, passes. The water network keeps a layer within its pores but for a
   ! sub-step it took although unconverged, and the slow step changes a layer's matter. That
   ! layer's frame and grains then follow its ice, as they do wherever a water layer gains or
   ! loses ice (matrix_depth_update, refrozen_grain_radius; docs/science/ground_surface_layers.md
   ! eq. (3)).
   !---~---
   pure subroutine spill_surface_layer_water(gs, params)
      type(ground_surface_state_t),        intent(inout) :: gs
      type(ground_surface_layer_params_t), intent(in)    :: params
      type(surface_layer_t) :: layer, kept, receiver   ! a porous layer, what it keeps, the pack's bottom layer
      real(wp)    :: excess, ice_before
      integer(ik) :: k
      call set_surface_layer_temps(gs, params)
      receiver = surface_layer_of(gs, WATER_LAYER)
      ice_before = water_layer_ice(receiver)
      do k = 1_ik, N_POROUS
         layer = surface_layer_of(gs, k)
         if (.not. (layer%dry_mass > 0.0_wp)) then
            if (.not. ground_store_present(layer)) cycle
            call store_move(layer, receiver, layer%water, layer%energy)
         else
            kept = layer
            kept%water = porous_layer_capacity(layer%dry_mass, params%porous(k)%bulk_density,                    &
                                               params%porous(k)%theta_sat)
            excess = layer%water - kept%water
            if (.not. (excess > 0.0_wp)) cycle
            call store_move(layer, receiver, excess, layer%energy - surface_layer_energy_at(kept, params%porous(k), &
                                                                                             layer%temp))
         end if
         call put_surface_layer(gs, k, layer)
      end do
      call put_surface_layer(gs, WATER_LAYER, receiver)
      call set_surface_layer_temps(gs, params)
      receiver = surface_layer_of(gs, WATER_LAYER)
      gs%grain(WATER_LAYER) = refrozen_grain_radius(receiver%grain, ice_before, water_layer_ice(receiver),      &
                                                    params%water%refrozen_radius)
      gs%depth(WATER_LAYER) = matrix_depth_update(receiver%depth, ice_before, water_layer_ice(receiver))
   end subroutine spill_surface_layer_water

   !---~---
   !   THE PATCH LOCKSTEP. The routines that list every patch field are written from
   ! src/state/state_fields.toml, as the cohorts' are; the block routines after them build on them.
   !---~---

   !--- GENERATED patch lockstep: src/state/state_fields.toml, by scripts/lint/check_state_fields.py --write
   !--- Allocate a block of `cap` patches, every slot at its unset value, a derived type's at its own defaults.
   subroutine alloc_patch_block(patch, cap, n_pft)
      type(patch_block), intent(inout) :: patch
      integer(ik),       intent(in)    :: cap, n_pft
      patch%cap = cap
      patch%n = 0_ik
      !--- 1. Identity and area
      allocate(patch%global_id(cap), patch%dist_type(cap), patch%owner_site(cap), patch%area(cap),               &
               patch%age(cap))
      patch%global_id  = 0_ik
      patch%dist_type  = DIST_PRIMARY
      patch%owner_site = 1_ik
      patch%area       = 0.0_wp
      patch%age        = 0.0_wp
      !--- 2. Cohort map
      allocate(patch%cohort_offset(cap), patch%cohort_count(cap))
      patch%cohort_offset = 0_ik
      patch%cohort_count  = 0_ik
      !--- 3. Recruit bank
      allocate(patch%recruit_pool(n_pft, cap))
      patch%recruit_pool = 0.0_wp
      !--- 4. Canopy air
      allocate(patch%cas(cap))
      !--- 5. Ground surface layers
      allocate(patch%ground_surface(cap))
      !--- 6. Soil water and heat
      allocate(patch%soil(cap))
      !--- 7. Soil carbon
      allocate(patch%soil_carbon(cap))
      !--- 8. Owed rates
      allocate(patch%owed(cap))
      !--- 9. Within-step accumulators
      allocate(patch%decomp_xi(cap), patch%litter_in(cap))
      !--- 10. Solver memory
      allocate(patch%adapt_dt_last(cap), patch%fast_cost(cap))
      patch%adapt_dt_last = 0.0_wp
      patch%fast_cost     = 0.0_wp
   end subroutine alloc_patch_block

   !--- Free every per-patch array.
   subroutine free_patch_block(patch)
      type(patch_block), intent(inout) :: patch
      patch%n = 0_ik
      patch%cap = 0_ik
      if (.not. allocated(patch%area)) return
      deallocate(patch%global_id, patch%dist_type, patch%owner_site, patch%area, patch%age,                      &
                 patch%cohort_offset, patch%cohort_count, patch%recruit_pool, patch%cas, patch%ground_surface,   &
                 patch%soil, patch%soil_carbon, patch%owed, patch%decomp_xi, patch%litter_in,                    &
                 patch%adapt_dt_last, patch%fast_cost)
   end subroutine free_patch_block

   !--- Move every per-patch array from src into dst, with the counts; src's are left unallocated.
   subroutine move_patch_block(src, dst)
      type(patch_block), intent(inout) :: src, dst
      dst%n = src%n
      dst%cap = src%cap
      !--- 1. Identity and area
      call move_alloc(src%global_id, dst%global_id)
      call move_alloc(src%dist_type, dst%dist_type)
      call move_alloc(src%owner_site, dst%owner_site)
      call move_alloc(src%area, dst%area)
      call move_alloc(src%age, dst%age)
      !--- 2. Cohort map
      call move_alloc(src%cohort_offset, dst%cohort_offset)
      call move_alloc(src%cohort_count, dst%cohort_count)
      !--- 3. Recruit bank
      call move_alloc(src%recruit_pool, dst%recruit_pool)
      !--- 4. Canopy air
      call move_alloc(src%cas, dst%cas)
      !--- 5. Ground surface layers
      call move_alloc(src%ground_surface, dst%ground_surface)
      !--- 6. Soil water and heat
      call move_alloc(src%soil, dst%soil)
      !--- 7. Soil carbon
      call move_alloc(src%soil_carbon, dst%soil_carbon)
      !--- 8. Owed rates
      call move_alloc(src%owed, dst%owed)
      !--- 9. Within-step accumulators
      call move_alloc(src%decomp_xi, dst%decomp_xi)
      call move_alloc(src%litter_in, dst%litter_in)
      !--- 10. Solver memory
      call move_alloc(src%adapt_dt_last, dst%adapt_dt_last)
      call move_alloc(src%fast_cost, dst%fast_cost)
   end subroutine move_patch_block

   !--- Copy slots 1:m of every per-patch field from src to dst (a block that grows).
   subroutine copy_patch_prefix(dst, src, m)
      type(patch_block), intent(inout) :: dst
      type(patch_block), intent(in)    :: src
      integer(ik),       intent(in)    :: m
      !--- 1. Identity and area
      dst%global_id(1:m)  = src%global_id(1:m)
      dst%dist_type(1:m)  = src%dist_type(1:m)
      dst%owner_site(1:m) = src%owner_site(1:m)
      dst%area(1:m)       = src%area(1:m)
      dst%age(1:m)        = src%age(1:m)
      !--- 2. Cohort map
      dst%cohort_offset(1:m) = src%cohort_offset(1:m)
      dst%cohort_count(1:m)  = src%cohort_count(1:m)
      !--- 3. Recruit bank
      dst%recruit_pool(:, 1:m) = src%recruit_pool(:, 1:m)
      !--- 4. Canopy air
      dst%cas(1:m) = src%cas(1:m)
      !--- 5. Ground surface layers
      dst%ground_surface(1:m) = src%ground_surface(1:m)
      !--- 6. Soil water and heat
      dst%soil(1:m) = src%soil(1:m)
      !--- 7. Soil carbon
      dst%soil_carbon(1:m) = src%soil_carbon(1:m)
      !--- 8. Owed rates
      dst%owed(1:m) = src%owed(1:m)
      !--- 9. Within-step accumulators
      dst%decomp_xi(1:m) = src%decomp_xi(1:m)
      dst%litter_in(1:m) = src%litter_in(1:m)
      !--- 10. Solver memory
      dst%adapt_dt_last(1:m) = src%adapt_dt_last(1:m)
      dst%fast_cost(1:m)     = src%fast_cost(1:m)
   end subroutine copy_patch_prefix

   !---~---
   !   Put old slot perm(k) at slot k, for k = lo..hi, in every per-patch field that moves with its
   ! slot. A vector subscript on the right is evaluated first, so the permutation is safe in place.
   !---~---
   subroutine permute_patch_fields(patch, perm, lo, hi)
      type(patch_block), intent(inout) :: patch
      integer(ik),       intent(in)    :: perm(:), lo, hi
      !--- 1. Identity and area
      patch%global_id(lo:hi)  = patch%global_id(perm(lo:hi))
      patch%dist_type(lo:hi)  = patch%dist_type(perm(lo:hi))
      patch%owner_site(lo:hi) = patch%owner_site(perm(lo:hi))
      patch%area(lo:hi)       = patch%area(perm(lo:hi))
      patch%age(lo:hi)        = patch%age(perm(lo:hi))
      !--- 3. Recruit bank
      patch%recruit_pool(:, lo:hi) = patch%recruit_pool(:, perm(lo:hi))
      !--- 4. Canopy air
      patch%cas(lo:hi) = patch%cas(perm(lo:hi))
      !--- 5. Ground surface layers
      patch%ground_surface(lo:hi) = patch%ground_surface(perm(lo:hi))
      !--- 6. Soil water and heat
      patch%soil(lo:hi) = patch%soil(perm(lo:hi))
      !--- 7. Soil carbon
      patch%soil_carbon(lo:hi) = patch%soil_carbon(perm(lo:hi))
      !--- 8. Owed rates
      patch%owed(lo:hi) = patch%owed(perm(lo:hi))
      !--- 9. Within-step accumulators
      patch%decomp_xi(lo:hi) = patch%decomp_xi(perm(lo:hi))
      patch%litter_in(lo:hi) = patch%litter_in(perm(lo:hi))
      !--- 10. Solver memory
      patch%adapt_dt_last(lo:hi) = patch%adapt_dt_last(perm(lo:hi))
      patch%fast_cost(lo:hi)     = patch%fast_cost(perm(lo:hi))
   end subroutine permute_patch_fields
   !--- END GENERATED patch lockstep

   !--- Make room for at least `need` patches, growing 1.5x; a no-op when there is room (as expand_cohort_block).
   subroutine expand_patch_block(patch, need, n_pft)
      type(patch_block), intent(inout) :: patch
      integer(ik),       intent(in)    :: need, n_pft
      type(patch_block)                :: tmp
      integer(ik)                      :: newcap
      if (need <= patch%cap) return
      newcap = max(need, (patch%cap * 3_ik) / 2_ik + 1_ik)
      call expand_diag_block(patch%diag, newcap)      ! in place; the move below leaves it alone
      call alloc_patch_block(tmp, newcap, n_pft)
      tmp%n = patch%n
      call copy_patch_prefix(tmp, patch, patch%n)
      call move_patch_block(tmp, patch)
   end subroutine expand_patch_block

   !---~---
   !   Put old patch perm(k) at position k, k = 1..m, in every per-patch field and the
   ! diagnostics, and make m the count (as reorder_cohort_block): only the slots the
   ! permutation moves are copied.
   !---~---
   subroutine reorder_patch_block(patch, perm, m)
      type(patch_block), intent(inout) :: patch
      integer(ik),       intent(in)    :: perm(:)
      integer(ik),       intent(in)    :: m
      integer(ik) :: lo, hi
      call moved_window(perm, m, lo, hi)
      if (lo <= hi) call permute_patch_fields(patch, perm, lo, hi)
      call reorder_diag_block(patch%diag, perm, m)
      patch%n = m
   end subroutine reorder_patch_block

   !--- THE PHYSICAL STATE A NEW COHORT IS BORN INTO

   !---~---
   !   A patch's canopy-air temperature [K] and the water potential of its top soil
   ! layer [MPa] (top_soil_psi), which a new cohort takes so it starts in equilibrium
   ! with where it stands. Every patch is seeded from its start (init_bare_sites, a
   ! restart's file, a gap's donors). `surf` is the patch's site's surface.
   !---~---
   pure subroutine patch_physical_state(cas, soil, surf, temp, psi)
      type(cas_state_t),         intent(in)  :: cas          ! the patch's canopy air
      type(soil_state_t),        intent(in)  :: soil         ! the patch's soil
      type(site_surface_t),      intent(in)  :: surf
      real(wp),                  intent(out) :: temp, psi
      temp = cas%can_temp
      psi  = top_soil_psi(surf%soil_profile, soil%theta(1))
   end subroutine patch_physical_state

   !--- BOUNDS: the check the driver runs every step

   !---~---
   !   The first of a canopy air's prognostic numbers -- enthalpy, humidity, CO2 -- that is
   ! not finite, 0 if none: what a fast-loop integrator that could not take even its smallest
   ! step leaves behind. The driver checks it every step.
   !---~---
   pure integer(ik) function canopy_air_bad_field(cas) result(k)
      type(cas_state_t), intent(in) :: cas
      real(wp)    :: x(3)
      integer(ik) :: j
      x = [cas%can_enthalpy, cas%can_mixr, cas%can_co2]
      k = 0_ik
      do j = 1_ik, size(x, kind=ik)
         if (.not. ieee_is_finite(x(j))) then
            k = j
            return
         end if
      end do
   end function canopy_air_bad_field

   !--- Name for the index canopy_air_bad_field returns.
   pure function canopy_air_field_name(k) result(nm)
      integer(ik), intent(in) :: k
      character(len=12)       :: nm
      character(len=12), parameter :: NAMES(3) = [character(len=12) :: 'can_enthalpy', 'can_mixr', 'can_co2']
      nm = '(none)'
      if (k >= 1_ik .and. k <= size(NAMES, kind=ik)) nm = NAMES(k)
   end function canopy_air_field_name

   !--- One patch's stores from two others', and its shed channel.

   !---~---
   !   Patch dst's stores as w1 x src1's plus w2 x src2's, in the file's section order: the
   ! recruit pool, the canopy air, the ground's surface layers, soil water and heat, soil carbon, the day's
   ! decomposition integral and litter, and the owed rates. Patch fusion and a new treefall gap both blend
   ! through it, so a store added to the patch is blended in both. Ice that freezes as the packs
   ! mix has grains of refrozen_radius [m] (blend_ground_surface).
   !---~---
   subroutine blend_patch_stores(patch, dst, w1, src1, w2, src2, refrozen_radius)
      type(patch_block), intent(inout) :: patch
      integer(ik),       intent(in)    :: dst, src1, src2
      real(wp),          intent(in)    :: w1, w2
      real(wp),          intent(in)    :: refrozen_radius
      patch%recruit_pool(:, dst) = w1 * patch%recruit_pool(:, src1) + w2 * patch%recruit_pool(:, src2)
      patch%cas(dst)         = blend_cas(w1, patch%cas(src1), w2, patch%cas(src2))
      patch%ground_surface(dst) = blend_ground_surface(w1, patch%ground_surface(src1), w2, patch%ground_surface(src2), &
                                                       refrozen_radius)
      patch%soil(dst)        = blend_soil(w1, patch%soil(src1), w2, patch%soil(src2))
      patch%soil_carbon(dst) = blend_soil_carbon(w1, patch%soil_carbon(src1), w2, patch%soil_carbon(src2))
      patch%decomp_xi(dst)   = blend_decomp_xi(w1, patch%decomp_xi(src1), w2, patch%decomp_xi(src2))
      patch%litter_in(dst)   = blend_litter_input(w1, patch%litter_in(src1), w2, patch%litter_in(src2))
      !--- The owed rates are per m2 of ground, so they blend on area like the stores.
      patch%owed(dst) = blend_owed(w1, patch%owed(src1), w2, patch%owed(src2))
   end subroutine blend_patch_stores

   !---~---
   !   After a patch's blends: what its blended amounts imply, read off them, so that the stored
   ! state is consistent before anything reads it.
   !   1. The canopy air's temperature, from its enthalpy and mixing ratio.
   !   2. Each soil layer's temperature and liquid fraction, from its energy and water.
   !   3. Each porous surface layer's depth, from its dry matter; each surface layer's
   !      temperature and liquid fraction, from its energy.
   !   The pack's layers' frames and grains are the blend's (blend_pack).
   !---~---
   pure subroutine settle_patch_stores(patch, ip, surf, params)
      type(patch_block),                   intent(inout) :: patch
      integer(ik),                         intent(in)    :: ip
      type(site_surface_t),                intent(in)    :: surf       ! the patch's site's surface
      type(ground_surface_layer_params_t), intent(in)    :: params
      integer(ik) :: n
      !--- 1. The canopy air.
      patch%cas(ip)%can_temp = cas_enthalpy_to_temp(patch%cas(ip)%can_enthalpy, patch%cas(ip)%can_mixr)
      !--- 2. The soil.
      n = surf%soil_profile%n_active
      call porous_layer_temp(patch%soil(ip)%energy(1:n), patch%soil(ip)%theta(1:n),                          &
                             surf%soil_profile%dry_heat_capacity(1:n), surf%soil_profile%layer_curve(1:n),    &
                             patch%soil(ip)%temp(1:n), patch%soil(ip)%fliq(1:n))
      !--- 3. The surface layers.
      call set_surface_layer_depth(patch%ground_surface(ip), params)
      call set_surface_layer_temps(patch%ground_surface(ip), params)
   end subroutine settle_patch_stores

   !---~---
   !   Add to patch ip's owed rates: the water of shed tissue [kg/m2/s] and its enthalpy [W/m2]
   ! to the ground, and the growth respiration [umol/m2/s] to the canopy air. This is the only
   ! writer of the three channels. A channel is empty when the slow step fills it (the fast
   ! window clears it once it has delivered), so adding is the same as setting, and a second
   ! writer in the same step (mortality, a gap's kill) lands on top (conservation.md §3).
   !---~---
   pure subroutine add_owed_rates(patch, ip, water_rate, enthalpy_rate, co2_rate)
      type(patch_block), intent(inout) :: patch
      integer(ik),       intent(in)    :: ip
      real(wp), optional, intent(in)   :: water_rate, enthalpy_rate, co2_rate
      call owe(patch%owed(ip), water_rate, enthalpy_rate, co2_rate)
   end subroutine add_owed_rates

   !--- Empty patch ip's owed rates: its fast window has delivered them, or none runs to.
   pure subroutine clear_owed_rates(patch, ip)
      type(patch_block), intent(inout) :: patch
      integer(ik),       intent(in)    :: ip
      call clear_owed(patch%owed(ip))
   end subroutine clear_owed_rates

   !---~---
   !   Add water [kg/m2 of patch] and its enthalpy [J/m2] to patch ip's shed channel, as rates
   ! over the slow step; the next fast window lands them on the ground (conservation.md §3).
   !---~---
   pure subroutine add_shed_water(patch, ip, water, enthalpy, dt_slow)
      type(patch_block), intent(inout) :: patch
      integer(ik),       intent(in)    :: ip
      real(wp),          intent(in)    :: water, enthalpy, dt_slow
      call add_owed_rates(patch, ip, water_rate = water / dt_slow, enthalpy_rate = enthalpy / dt_slow)
   end subroutine add_shed_water

end module ed_patch_state_vars
