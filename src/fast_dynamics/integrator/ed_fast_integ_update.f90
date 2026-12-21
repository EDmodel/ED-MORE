! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_fast_integ_update -- the end of a fast step, the same for both schemes.
! update_dynamic_state commits the march's end state, the water network's soil water, the
! tissues' energy, and the ground's surface layers with the condensate: the one place a step
! writes the dynamic state. close_ledgers closes the seven conservation ledgers on the march's
! boundary-flux amounts (docs/science/numerical_scheme.md §5b). Also the commit's parts
! and the store totals the ledgers read.
!---~---
module ed_fast_integ_update
   use ed_kinds,              only : wp, ik
   use ed_constants,          only : rho_h2o, tiny_num, mmh2o, mmdry, t_3ple, kgcday_2_umols
   use ed_config,             only : ed_config_t
   use ed_site_state_vars,    only : site_surface_t
   use ed_fast_integ_types,       only : fast_static_state_t, fast_dynamic_state_t, fast_forcing_t, &
                                         fast_output_t, step_report_t, frozen_t, WORK_TISSUE_OVERFULL
   use ed_fast_integ_march,       only : march_state_t, boundary_flux_t, diagnose_soil_temps
   use ed_plant_energy,       only : commit_tissue_energy
   use ed_canopy_water,       only : check_surface_water
   use ed_canopy_air_space,   only : check_cas_co2
   use ed_numerics_diagnostics, only : record_adjustment, ADJ_SURFACE_CLAMP
   use ed_patch_state_vars,   only : soil_water_store, soil_energy_store, ground_store_t, &
                                     surface_layer_totals, surface_layer_t, surface_layer_of, &
                                     put_surface_layer, set_surface_layer_temps, water_layer_ice
   use ed_ground_surface_params, only : N_POROUS, WATER_LAYER, N_WATER_MAX
   use ed_diag_vars,          only : CO_TRANSP
   use ed_surface, only : N_SURFACE_STORE
   use ed_water_layer, only : water_layer_commit, commit_surface_layer_exchange, put_pack
   use ed_therm_lib,          only : cas_enthalpy_to_temp, latent_heat_vap
   use ed_budget_check,       only : budget_check, BUDGET_ENERGY_RATE_FLOOR, BUDGET_WATER_RATE_FLOOR,           &
                                     BUDGET_CO2_RATE_FLOOR
   implicit none
   private

   public :: commit_amounts_t, update_dynamic_state, close_ledgers
   public :: unpack_column_state, transp_per_leaf_area   ! used only by the tests

   !---~---
   !   What the update moved besides the march, which the ledgers book: the tissue store
   ! (surface water included) before and after, the ground's surface stores at the step's end,
   ! and the vapour the ground and the crowns gave from ice.
   !---~---
   type :: commit_amounts_t
      real(wp) :: tissue_store0 = 0.0_wp, tissue_store1 = 0.0_wp  ! [J/m2]
      type(ground_store_t) :: surface1                            ! [kg/m2], [J/m2] the ground's surface stores at the end
      real(wp) :: vapour_ice = 0.0_wp                             ! [kg/m2] the ground's vapour from its frozen share
      real(wp) :: canopy_vapour_ice = 0.0_wp                      ! [kg/m2] the crowns' surface water's from its ice
   end type commit_amounts_t

contains

   !---~---
   !   update_dynamic_state -- commit one fast step. Soil water and the water layer's free water
   ! are the water network's: the march moved theta at the network's steady rate, and its
   ! end-of-step theta and free water are committed once, here. The surface water's evaporation is held
   ! to what it holds, so it ends non-negative up to round-off, which check_surface_water
   ! checks; water above a capacity stays and drips at the next capture. Each
   ! tissue's energy is committed from its time-average temperature over the march, the
   ! complement of what the canopy air received (docs/science/vegetation_energy_dynamics.md
   ! §One formulation). The condensate, dew and fog, lands inside the column, so it goes,
   ! mass and enthalpy paired, into the water layer, the ground's top water store.
   !---~---
   subroutine update_dynamic_state(dt_fast, cfg, site, static, frozen, acc, dt_warm, y_out, dynamic, out, moved)
      real(wp),                   intent(in)    :: dt_fast
      type(ed_config_t),          intent(in)    :: cfg
      type(site_surface_t),       intent(in)    :: site
      type(fast_static_state_t),  intent(in)    :: static
      type(frozen_t),      intent(in)    :: frozen
      type(boundary_flux_t),       intent(in)    :: acc       ! the march's boundary-flux amounts
      real(wp),                   intent(in)    :: dt_warm   ! [s] the step the next march starts from
      type(march_state_t),       intent(inout) :: y_out     ! the march's end state, committed as stored
      type(fast_dynamic_state_t), intent(inout) :: dynamic
      type(fast_output_t),        intent(inout) :: out
      type(commit_amounts_t),     intent(out)   :: moved
      real(wp)    :: t_leaf_avg(static%n), t_wood_avg(static%n), leaf_surf_water0(static%n), wood_surf_water0(static%n)
      real(wp)    :: t_buried   ! [K] the buried tissue's end temperature
      type(surface_layer_t) :: layer   ! a surface layer taking its exchange
      type(surface_layer_t) :: pack(N_WATER_MAX)                 ! the pack's layers, top down
      type(ground_store_t)  :: free, condensate                  ! what the bottom and the top layer take back
      real(wp)    :: free_end, ice_end
      real(wp)    :: clamped   ! [kg/m2] the surface water the round-off clamp added
      integer(ik) :: n, nsl, k, j, n_snow, top

      n   = static%n
      leaf_surf_water0(1:n) = dynamic%leaf_surf_water(1:n)              ! the surface water at the step's start
      wood_surf_water0(1:n) = dynamic%wood_surf_water(1:n)
      nsl = site%soil_profile%n_active
      y_out%theta(1:nsl)     = frozen%hydrology%theta1(1:nsl)
      if (cfg%canopy_water_on) then
         !---~---
         !   The vapour each tissue's surface water gave over the march, what it held and caught less
         ! what it holds, from its ice at its start's phase, as the balance valued it.
         !---~---
         moved%canopy_vapour_ice = sum((leaf_surf_water0(1:n) + frozen%veg_surface%intercept_leaf(1:n) * dt_fast     &
                                        - y_out%leaf_surf_water(1:n)) * (1.0_wp - frozen%tissue%leaf_surf_fliq0(1:n)) &
                                       + (wood_surf_water0(1:n) + frozen%veg_surface%intercept_wood(1:n) * dt_fast   &
                                        - y_out%wood_surf_water(1:n)) * (1.0_wp - frozen%tissue%wood_surf_fliq0(1:n)))
         call check_surface_water(y_out%leaf_surf_water, y_out%wood_surf_water, leaf_surf_water0, wood_surf_water0,  &
                                  frozen%veg_surface%intercept_leaf(1:n) * dt_fast,                               &
                                  frozen%veg_surface%intercept_wood(1:n) * dt_fast, n, clamped)
         call record_adjustment(out%report%adjustments, ADJ_SURFACE_CLAMP, clamped)
      end if
      call check_cas_co2(y_out%cas_co2, dynamic%cas%can_co2)
      call unpack_column_state(y_out, n, nsl, dynamic)
      out%report%work(WORK_TISSUE_OVERFULL) = count_overfull_cohorts(cfg, static, dynamic)
      !--- The dry-air mass this step held, which the next step books its change from.
      dynamic%cas%dry_air_mass = frozen%cas%box%dry_air_mass
      call diagnose_soil_temps(y_out, site%soil_profile, nsl, dynamic%soil%temp,                    &
                               dynamic%soil%fliq)
      t_leaf_avg(1:n) = acc%tissue_leaf_int(1:n) / dt_fast
      t_wood_avg(1:n) = acc%tissue_wood_int(1:n) / dt_fast
      !--- The buried tissue ends at the temperature the heat the pack's bottom node gave it brings it to.
      t_buried = t_3ple
      if (frozen%ground%buried_cap > 0.0_wp)                                                                   &
         t_buried = (acc%stores%buried_heat + frozen%ground%buried_energy) / frozen%ground%buried_cap
      call commit_tissue_energy(frozen%tissue, frozen%veg_surface, static%nplant, dt_fast, t_leaf_avg, t_wood_avg,   &
                                acc%tissue_leaf_latent, acc%tissue_wood_latent, n, dynamic%leaf_water_mass,       &
                                dynamic%wood_water_mass, leaf_surf_water0, wood_surf_water0,                      &
                                dynamic%leaf_surf_water, dynamic%wood_surf_water, t_buried, dynamic%leaf_energy,  &
                                dynamic%wood_energy, dynamic%leaf_temp, dynamic%wood_temp, dynamic%leaf_surf_fliq, &
                                dynamic%wood_surf_fliq, moved%tissue_store0, moved%tissue_store1)
      !---~---
      !   Each cohort's transpiration over the step, as the leaf water was debited, per area of the
      ! leaves above the snow pack that transpire it, as their photosynthesis is reported.
      !---~---
      if (out%capture .and. allocated(acc%transp_coh))                                                       &
         out%cdiag(CO_TRANSP, 1:n) = transp_per_leaf_area(acc%transp_coh(1:n), dt_fast, static%nplant(1:n),     &
                                                          static%leaf_area(1:n) * static%exposed(1:n))
      !---~---
      !   Each of the pack's layers takes its exchange over the march, the energy the canopy air,
      ! its neighbours and the soil received from it (docs/science/ground_surface_layers.md §3)
      ! and the vapour the canopy air received; the bottom one the heat its free water's flows
      ! carried and its free water back as the water network leaves it, and the top one the
      ! condensate with the enthalpy the canopy air gave up for it at each stage
      ! (boundary_flux_t). Each layer's store is its slot's.
      !---~---
      n_snow = frozen%ground%n_snow
      pack   = frozen%ground%pack
      do j = 1_ik, n_snow
         k = WATER_LAYER + n_snow - j
         free       = ground_store_t()
         free_end   = 0.0_wp
         condensate = ground_store_t()
         if (j == n_snow) then
            free     = frozen%stage%free
            free_end = frozen%hydrology%free_water1
         end if
         if (j == 1_ik) condensate = ground_store_t(water=acc%whole_cond, energy=acc%whole_cond_enth)
         call water_layer_commit(pack(j), acc%stores%energy_in(k), acc%stores%vapour_out(k), free, free_end,       &
                                 condensate, frozen%stage%ice_held(j), frozen%ground%params)
      end do
      !---~---
      !   Each porous layer takes its own (docs/science/ground_surface_layers.md §3): the march's energy,
      ! the heat of the water that passed through it included, and the vapour the water network
      ! took from it, which the canopy air received.
      !---~---
      dynamic%ground_surface = frozen%surface
      call put_pack(dynamic%ground_surface, pack, n_snow)
      do k = 1_ik, N_POROUS
         layer = surface_layer_of(dynamic%ground_surface, k)
         call commit_surface_layer_exchange(layer, acc%stores%energy_in(k), acc%stores%vapour_out(k))
         call put_surface_layer(dynamic%ground_surface, k, layer)
      end do
      call set_surface_layer_temps(dynamic%ground_surface, cfg%ground_surface)
      moved%surface1 = surface_layer_totals(dynamic%ground_surface)
      !---~---
      !   The pack's net melt over the step, its ice at the stage's start and the snow it took less
      ! its ice at the end and the ice its top layer, the one that exchanges, sublimated; and its
      ! free water at the end.
      !---~---
      top = WATER_LAYER + n_snow - 1_ik
      ice_end = 0.0_wp
      do k = WATER_LAYER, top
         ice_end = ice_end + water_layer_ice(surface_layer_of(dynamic%ground_surface, k))
      end do
      out%report%exports%melt_export = frozen%stage%ice_start + frozen%stage%snowfall - ice_end                  &
                                       - acc%stores%vapour_out(top) * (1.0_wp - dynamic%ground_surface%fliq(top))
      out%report%exports%free_water  = frozen%hydrology%free_water1
      !---~---
      !   The vapour the ground gave from ice: each store's, the pack's top layer's, each porous
      ! layer's and the top soil layer's, times its frozen share at the step's end, as the melt
      ! above splits the pack's.
      !---~---
      moved%vapour_ice = acc%stores%vapour_out(top) * (1.0_wp - dynamic%ground_surface%fliq(top))                &
                         + frozen%ground%soil_evap * dt_fast * (1.0_wp - dynamic%soil%fliq(1))
      do k = 1_ik, N_POROUS
         moved%vapour_ice = moved%vapour_ice + acc%stores%vapour_out(k) * (1.0_wp - dynamic%ground_surface%fliq(k))
      end do
      !--- And the crowns' (sublimation), as the tissues' balance valued it.
      moved%vapour_ice = moved%vapour_ice + moved%canopy_vapour_ice
      !--- The crowns' snow at the step's end and the ice the wind unloaded from them.
      out%report%exports%canopy_snow_store = sum((1.0_wp - dynamic%leaf_surf_fliq(1:n)) * dynamic%leaf_surf_water(1:n) &
                                                 + (1.0_wp - dynamic%wood_surf_fliq(1:n)) * dynamic%wood_surf_water(1:n))
      out%report%exports%canopy_sublimation_export = moved%canopy_vapour_ice
      out%report%exports%canopy_unload_export = sum(frozen%veg_surface%unload_leaf(1:n)                              &
                                                    + frozen%veg_surface%unload_wood(1:n)) * dt_fast
      !--- And the warm start of the next march.
      dynamic%adapt_dt_last = dt_warm
   end subroutine update_dynamic_state

   !---~---
   !   close_ledgers -- the seven conservation ledgers, from the march's b-weighted boundary-flux
   ! amounts, which close to round-off (docs/science/numerical_scheme.md §5b): the canopy air's
   ! energy, water and CO2, the soil's energy and water, and the whole column's water and
   ! energy; the splits of the column's enthalpy outflow and inflow, of the precipitation and of
   ! NEE into their named parts, so that no reported diagnostic is a remainder; and the step's
   ! canopy-air -> atmosphere exports. y is the march's start state and
   ! y_out the committed end. With halt ([fast].debug_error) a budget that does not close stops
   ! the run; the tolerance scales with the boundary flux, not the store.
   !---~---
   subroutine close_ledgers(dt_fast, site, forcing, static, frozen, y, y_out, acc, moved, halt, report)
      real(wp),                  intent(in)    :: dt_fast
      type(site_surface_t),      intent(in)    :: site
      type(fast_forcing_t),      intent(in)    :: forcing
      type(fast_static_state_t), intent(in)    :: static
      type(frozen_t),     intent(in)    :: frozen
      type(march_state_t),      intent(in)    :: y, y_out
      type(boundary_flux_t),      intent(in)    :: acc
      type(commit_amounts_t),    intent(in)    :: moved
      logical,                   intent(in)    :: halt
      type(step_report_t),       intent(inout) :: report
      real(wp)    :: dry_air_mass, cas_molar_capacity   ! [kg dry air/m2], [mol/m2] the canopy air's capacities
      real(wp)    :: enth0, mixr0, co20, enth1, mixr1, co21
      real(wp)    :: fliq   ! [-] liquid share of the exported vapour
      real(wp)    :: e_soil0, e_soil1, w_soil0, w_soil1, w_plant0, w_plant1
      real(wp)    :: surf_water0, surf_water1, intercept_total
      real(wp)    :: ground_w0, ground_w1, ground_e0, ground_e1   ! [kg/m2], [J/m2] the ground surface's stores
      integer(ik) :: n, nsl

      n   = static%n
      nsl = site%soil_profile%n_active
      dry_air_mass  = frozen%cas%box%dry_air_mass
      cas_molar_capacity = dry_air_mass / mmdry
      enth0 = y%cas_enthalpy
      mixr0  = y%cas_mixr
      co20  = y%cas_co2
      enth1 = y_out%cas_enthalpy
      mixr1  = y_out%cas_mixr
      co21  = y_out%cas_co2
      e_soil0 = soil_energy_store(y%soil_energy,     site%soil_profile%dz, nsl)
      e_soil1 = soil_energy_store(y_out%soil_energy, site%soil_profile%dz, nsl)
      w_soil0 = soil_water_store(y%theta,     site%soil_profile%dz, nsl)
      w_soil1 = soil_water_store(y_out%theta, site%soil_profile%dz, nsl)
      !---~---
      !   Plant water is a store: it absorbs the step's mismatch between transpiration and uptake
      ! (docs/science/plant_hydraulics.md eqs. (1)-(2)).
      !---~---
      w_plant0 = plant_water_store(static%nplant, y%leaf_water_mass,     y%wood_water_mass,     n)
      w_plant1 = plant_water_store(static%nplant, y_out%leaf_water_mass, y_out%wood_water_mass, n)
      !---~---
      !   The surface water, per m2 of ground (0 with canopy_water_on off). Its energy is its
      ! tissues', in the tissue store.
      !---~---
      surf_water0 = surface_water_store(y%leaf_surf_water,     y%wood_surf_water,     n)
      surf_water1 = surface_water_store(y_out%leaf_surf_water, y_out%wood_surf_water, n)
      !---~---
      !   The ground surface's stores, the water layer and the porous layers: at the start, before
      ! the ground's stage moved anything, and at the end. Before the stage the top soil layer also
      ! held the heat a film took from it (stage_soil_heat), which the march starts without.
      !---~---
      ground_w0 = frozen%surface0%water
      ground_w1 = moved%surface1%water
      ground_e0 = frozen%surface0%energy
      ground_e1 = moved%surface1%energy
      intercept_total = sum(frozen%veg_surface%intercept_leaf(1:n) + frozen%veg_surface%intercept_wood(1:n))

      report%exports%atm_heat_export = acc%atm_heat_out
      report%exports%atm_vap_export  = acc%atm_vap_out
      !---~---
      !   The reported latent heat, booked once: the vapour exported at its latent heat at the
      ! step's final canopy-air temperature, ice for the share of it the ground's stores gave from
      ! their ice (sublimation) and liquid for the rest. Both LE and the energy budget's outflows
      ! read this number.
      !---~---
      if (acc%atm_vap_out > tiny_num) then
         fliq = 1.0_wp - min(1.0_wp, max(0.0_wp, moved%vapour_ice / acc%atm_vap_out))
      else
         fliq = 1.0_wp
      end if
      report%exports%atm_le_export = acc%atm_vap_out * latent_heat_vap(cas_enthalpy_to_temp(enth1, mixr1), fliq)
      !---~---
      !   The vapour sources the canopy air was credited (surface_derivs' src_vap): transpiration,
      ! the surface water's, the ground's at the network's rate held over the step, and the snow pack's;
      ! and the condensate it was debited.
      !---~---
      report%exports%transp_export      = 0.0_wp
      if (allocated(acc%transp_coh)) report%exports%transp_export = sum(acc%transp_coh(1:n))
      report%exports%veg_surface_evap_export   = acc%veg_surface_evap
      report%exports%leaf_dew_export           = acc%leaf_dew
      report%exports%ground_evap_export = frozen%ground%soil_evap * dt_fast                                       &
                                          + sum(acc%stores%vapour_out(N_SURFACE_STORE:1_ik:-1_ik))   ! top down
      report%exports%cond_export        = acc%whole_cond
      !---~---
      !   The budgets' other terms, so both close from the output (docs/science/diagnostics.md §4,
      ! The budgets): the same amounts the two whole-column ledgers below set against their
      ! stores. The water's enthalpy is split by direction: the precipitation's in (what the
      ! surfaces keep of the rain and snow, and the rain and snow reaching the ground), and the outflows' out (the
      ! drainage, the runoff, and the exported vapour's beyond LE).
      !---~---
      report%exports%intercept_export    = intercept_total * dt_fast
      report%exports%infiltration_export = frozen%hydrology%pond_infil * dt_fast
      report%exports%sublimation_export  = sum(acc%stores%vapour_out(WATER_LAYER:N_SURFACE_STORE))
      report%exports%shed_water_export   = static%shed_water_rate * dt_fast
      !--- The surface water above capacity that dripped to the ground this step (inside the throughfall, no export).
      report%exports%veg_surface_drip_export      = sum(frozen%veg_surface%drip_leaf(1:n)                       &
                                                        + frozen%veg_surface%drip_wood(1:n)) * dt_fast
      report%exports%water_store_gain    = (w_soil1 + dry_air_mass*mixr1 + w_plant1 + surf_water1 + ground_w1)  &
                                           - (w_soil0 + dry_air_mass*mixr0 + w_plant0 + surf_water0 + ground_w0)
      report%exports%veg_surface_water_store          = surf_water1
      report%exports%soil_water_store    = w_soil1
      report%exports%plant_water_store   = w_plant1
      !--- The heat through the soil column's bottom, summed as each stage's soil heat booked it.
      report%exports%heat_bottom_export  = acc%heat_bottom
      report%exports%precip_enth_export  = frozen%veg_surface%enth_in*dt_fast                                     &
                                           + frozen%stage%inflow_enth
      !---~---
      !   The outflows' enthalpy beyond LE, each part accumulated as it left: the exported vapour's
      ! own enthalpy, the drainage's and the runoff's (docs/science/diagnostics.md §4).
      !---~---
      report%exports%outflow_enth_export = acc%atm_vap_enth_out - report%exports%atm_le_export                  &
                                           + acc%drain_enth_out + frozen%hydrology%runoff_enth*dt_fast
      report%exports%heat_gain_soil      = e_soil1 - (e_soil0 + frozen%stage_soil_heat)
      report%exports%heat_gain_canopy    = dry_air_mass*(enth1 - enth0) + moved%tissue_store1 - moved%tissue_store0
      report%exports%heat_gain_surface   = ground_e1 - ground_e0
      report%exports%h_canopy_export     = acc%h_canopy
      report%exports%h_ground_export     = acc%h_ground
      call budget_check(report%ledgers%cas_energy,                                                           &
                        dry_air_mass*enth0, dry_air_mass*enth1, acc%cas_enth_in, acc%cas_enth_out, &
                        dt_fast, BUDGET_ENERGY_RATE_FLOOR, 'cas_energy', halt)
      call budget_check(report%ledgers%cas_water,                                                            &
                        dry_air_mass*mixr0,  dry_air_mass*mixr1,  acc%cas_vap_in,  acc%cas_vap_out,  &
                        dt_fast, BUDGET_WATER_RATE_FLOOR, 'cas_water', halt)
      call budget_check(report%ledgers%cas_co2,                                                              &
                        cas_molar_capacity*co20, cas_molar_capacity*co21, acc%cas_co2_in,  acc%cas_co2_out,  &
                        dt_fast, BUDGET_CO2_RATE_FLOOR, 'cas_co2', halt)
      !---~---
      !   The column's enthalpy outflow is the reported sensible heat, the exported vapour's enthalpy
      ! and the drainage's, and nothing else: a check with no store, so that a term missing from the
      ! canopy air's balance shows here and is not absorbed by the reported outflow enthalpy.
      !---~---
      call budget_check(report%ledgers%outflow_split, 0.0_wp, 0.0_wp,                                         &
                        acc%atm_heat_out + acc%atm_vap_enth_out + acc%drain_enth_out, acc%whole_enth_out,       &
                        dt_fast, BUDGET_ENERGY_RATE_FLOOR, 'outflow_split', halt)
      !---~---
      !   Three more diagnostics are each summed from the flows that make it and checked, the same
      ! way, against the remainder it would otherwise be: the column's enthalpy inflow is the net
      ! radiation and the heat through the soil's bottom; the rain and snow are the surface
      ! water's net catch and the throughfall that passed the canopy; and the respiration, summed
      ! from the parts build_frozen made NEE of, is NEE + GPP. That sum is formed here only as the
      ! check's argument: stored by this routine, it moved ifx's optimised code for the step's
      ! reported H and LE in their last bit.
      !---~---
      call budget_check(report%ledgers%inflow_split, 0.0_wp, 0.0_wp, acc%rad_net + acc%heat_bottom,              &
                        acc%whole_enth_in, dt_fast, BUDGET_ENERGY_RATE_FLOOR, 'inflow_split', halt)
      call budget_check(report%ledgers%precip_split, 0.0_wp, 0.0_wp, (forcing%rainfall + forcing%snowfall) * dt_fast, &
                        report%exports%intercept_export + report%exports%throughfall_export,                     &
                        dt_fast, BUDGET_WATER_RATE_FLOOR, 'precip_split', halt)
      call budget_check(report%ledgers%nee_split, 0.0_wp, 0.0_wp,                                              &
                        (report%exports%leaf_resp_last + report%exports%stem_resp_last + report%exports%root_resp_last &
                         + static%slow_co2_rate + report%exports%rh_matrix_step * kgcday_2_umols) * dt_fast,         &
                        (report%exports%nee_last + report%exports%gpp_last) * dt_fast,                           &
                        dt_fast, BUDGET_CO2_RATE_FLOOR, 'nee_split', halt)
      call budget_check(report%ledgers%soil_energy, e_soil0, e_soil1, acc%soil_enth_in,                            &
                        acc%soil_enth_out, dt_fast, BUDGET_ENERGY_RATE_FLOOR, 'soil_energy', halt)
      !---~---
      !   Soil water: theta^n -> theta1, in through the top face net of evaporation and
      ! exfiltration (q_top), out through the bottom and to the roots.
      !---~---
      call budget_check(report%ledgers%soil_water,  w_soil0, w_soil1,                                              &
                        frozen%hydrology%q_top*rho_h2o*dt_fast,                                            &
                        (frozen%hydrology%drainage + frozen%roots%uptake)*dt_fast,                         &
                        dt_fast, BUDGET_WATER_RATE_FLOOR, 'soil_water', halt)
      !---~---
      !   Whole water: rainfall, snowfall and shed water in; the CAS vapour export, drainage and
      ! runoff out; soil, plant water, surface water, the ground's surface layers and canopy-air
      ! vapour stored. The water layer's vapour leaves through the vapour export, and its free
      ! water is its own through the water network, so neither needs a term.
      !---~---
      call budget_check(report%ledgers%whole_water,                                                                &
                        w_soil0 + dry_air_mass*mixr0 + w_plant0 + surf_water0 + ground_w0,             &
                        w_soil1 + dry_air_mass*mixr1 + w_plant1 + surf_water1 + ground_w1,             &
                        acc%whole_wat_in + (forcing%rainfall + forcing%snowfall + static%shed_water_rate)*dt_fast, &
                        acc%atm_vap_out + (frozen%hydrology%runoff_surf + frozen%hydrology%drainage)*dt_fast,   &
                        dt_fast, BUDGET_WATER_RATE_FLOOR, 'whole_water', halt)
      !---~---
      !   Whole energy: the free water's heat stays in the water layer's store, its flows moving it
      ! between the stores; the throughfall and the shed water come in at their enthalpy (the
      ! stage's inflow_enth), the surface water's catch at the precipitation's less what it let go
      ! at its own (veg_surface%enth_in), and the runoff (at the free water's temperature) leaves.
      !---~---
      call budget_check(report%ledgers%whole_energy,                                                               &
                        e_soil0 + frozen%stage_soil_heat + dry_air_mass*enth0 + moved%tissue_store0      &
                        + ground_e0,                                                                       &
                        e_soil1 + dry_air_mass*enth1 + moved%tissue_store1 + ground_e1,              &
                        acc%whole_enth_in + frozen%veg_surface%enth_in*dt_fast                                 &
                                          + frozen%stage%inflow_enth,                                         &
                        acc%whole_enth_out + frozen%hydrology%runoff_enth*dt_fast,         &
                        dt_fast, BUDGET_ENERGY_RATE_FLOOR, 'whole_energy', halt)
   end subroutine close_ledgers

   !--- The commit's parts and the store totals the ledgers read.

   !---~---
   !   A cohort's transpiration over a step [kg/m2 ground] as the rate per leaf area the
   ! diagnostics report [mol H2O/m2 leaf/s]; zero for a leafless cohort.
   !---~---
   elemental pure function transp_per_leaf_area(amount, dt, nplant, leaf_area) result(rate)
      real(wp), intent(in) :: amount      ! [kg/m2 ground] over dt
      real(wp), intent(in) :: dt          ! [s]
      real(wp), intent(in) :: nplant      ! [plant/m2]
      real(wp), intent(in) :: leaf_area   ! [m2 leaf/plant]
      real(wp) :: rate
      rate = 0.0_wp
      if (nplant * leaf_area > tiny_num) rate = amount / dt / (nplant * leaf_area) / mmh2o
   end function transp_per_leaf_area

   !---~---
   !   The cohorts whose leaf or wood store holds more water than its saturated content, by more than
   ! the water network's tolerance (water_atol, relative to the saturated water). No flow of the
   ! network fills a store past saturation; the count is how a path that does is seen.
   !---~---
   function count_overfull_cohorts(cfg, static, dynamic) result(n_over)
      type(ed_config_t),          intent(in) :: cfg
      type(fast_static_state_t),  intent(in) :: static
      type(fast_dynamic_state_t), intent(in) :: dynamic
      integer(ik) :: n_over
      real(wp)    :: leaf_sat, wood_sat   ! [kg/plant] the saturated water
      integer(ik) :: i
      n_over = 0_ik
      do i = 1_ik, static%n
         associate (hp => cfg%pft%hydraulics%pft(static%pft(i)))
            leaf_sat = hp%leaf_curve%water_sat * static%bleaf(i)
            wood_sat = hp%wood_curve%water_sat * static%bwood_water(i)
            if (dynamic%leaf_water_mass(i) > leaf_sat * (1.0_wp + cfg%water_atol)                                 &
                .or. dynamic%wood_water_mass(i) > wood_sat * (1.0_wp + cfg%water_atol)) n_over = n_over + 1_ik
         end associate
      end do
   end function count_overfull_cohorts

   !---~---
   !   The plant water's and the canopy surface water's totals for the conservation ledgers [per m2
   ! ground]; the soil column's are the patch state's (soil_water_store,
   ! soil_energy_store). Shared by both schemes, so a ledger built from these is the same
   ! arithmetic on both.
   !---~---
   pure function plant_water_store(nplant, leaf_mass, wood_mass, n) result(w)   ! [kg/m2] from [kg/plant]
      real(wp),    intent(in) :: nplant(:), leaf_mass(:), wood_mass(:)
      integer(ik), intent(in) :: n
      real(wp) :: w
      w = sum(nplant(1:n) * (leaf_mass(1:n) + wood_mass(1:n)))
   end function plant_water_store

   pure function surface_water_store(leaf_surf, wood_surf, n) result(w)   ! [kg/m2 ground], already ground-referenced
      real(wp),    intent(in) :: leaf_surf(:), wood_surf(:)
      integer(ik), intent(in) :: n
      real(wp) :: w
      w = sum(leaf_surf(1:n) + wood_surf(1:n))
   end function surface_water_store

   !---~---
   !   Unpack the committed column state into the dynamic state: CAS twins (and their
   ! temperature), soil energy and moisture, plant internal water, canopy surface water.
   !---~---
   pure subroutine unpack_column_state(y_out, n, nsl, dynamic)
      type(march_state_t),       intent(in)    :: y_out
      integer(ik),                intent(in)    :: n, nsl
      type(fast_dynamic_state_t), intent(inout) :: dynamic
      dynamic%cas%can_enthalpy = y_out%cas_enthalpy
      dynamic%cas%can_mixr = y_out%cas_mixr
      dynamic%cas%can_co2 = y_out%cas_co2
      dynamic%cas%can_temp = cas_enthalpy_to_temp(y_out%cas_enthalpy, y_out%cas_mixr)
      dynamic%soil%energy(1:nsl) = y_out%soil_energy(1:nsl)
      dynamic%soil%theta(1:nsl)       = y_out%theta(1:nsl)
      dynamic%leaf_water_mass(1:n) = y_out%leaf_water_mass(1:n)
      dynamic%wood_water_mass(1:n) = y_out%wood_water_mass(1:n)
      dynamic%leaf_surf_water(1:n) = y_out%leaf_surf_water(1:n)
      dynamic%wood_surf_water(1:n) = y_out%wood_surf_water(1:n)
   end subroutine unpack_column_state

end module ed_fast_integ_update
