! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_canopy_water -- the canopy's surface water
! (docs/science/vegetation_energy_dynamics.md, "The canopy's surface water"): one
! cohort's capacity-limited bucket with a Beer interception fraction
! (intercept_canopy_layer); the step's capture, swept down the height-sorted cohorts
! (canopy_interception); the evaporation of each tissue's surface water held to what it
! holds (limit_surface_evaporation); the surface water kept within its capacities at
! the step's end (clamp_surface_water); and a moss's uptake of the water on its shoots
! (absorb_surface_water). Surface water is part of its tissue's energy, and its evaporation
! is the tissue energy balance's wet pathway (ed_plant_energy).
!---~---
module ed_canopy_water
   use ed_kinds,       only : wp, ik
   use ed_constants,   only : tiny_num
   use ed_therm_lib,   only : internal_energy_liquid, tissue_energy_to_temp
   implicit none
   private

   public :: canopy_water_out_t
   public :: intercept_canopy_layer, canopy_interception, limit_surface_evaporation, clamp_surface_water
   public :: absorb_surface_water

   !---~---
   !   The canopy's surface water over one step, per cohort and per m2 of ground: the wetted
   ! fraction and surface-water evaporation conductances, the liquid enthalpy of the rain it
   ! exchanges water with, and the interception rates, held fixed over the step. Surface water
   ! is part of its tissue, at the tissue's temperature
   ! (docs/science/vegetation_energy_dynamics.md, "The canopy's surface water"). All zero
   ! when canopy_water_on is off.
   !---~---
   type :: canopy_water_out_t
      real(wp), allocatable :: g_surf_leaf(:), g_surf_wood(:)   ! [m/s] surface-water evaporation conductance, leaf/wood
      real(wp), allocatable :: f_wet_c(:)                    ! [-]   combined wetted fraction (sigma_w)
      !---~---
      !   The liquid enthalpy per kg of the rain passing through the canopy, at the
      ! throughfall's temperature: what the surface water's net capture brings into its tissue, and what
      ! its drip takes back out to the throughfall.
      !---~---
      real(wp) :: rain_liquid_enthalpy = 0.0_wp              ! [J/kg]
      !---~---
      !   Interception rates (capture and capacity only): a constant rate over the step that
      ! reproduces the bucket's one-shot update exactly.
      !---~---
      real(wp), allocatable :: intercept_leaf(:), intercept_wood(:)   ! [kg/m2 ground/s] per cohort
      !---~---
      !   Of each intercept, the surface water one tissue passes to the other within its cohort
      ! as the cohort's surface water is re-shared by capacity (positive leaf to wood, as when
      ! leaves fall); the rest is that tissue's share of the cohort's net capture.
      !---~---
      real(wp), allocatable :: transfer_lw(:)                         ! [kg/m2 ground/s] per cohort
   end type canopy_water_out_t

contains

   !---~---
   !   One cohort's canopy interception (docs/science/vegetation_energy_dynamics.md, "The
   ! canopy's surface water"): a capacity-limited surface-water bucket [kg/m2 ground] with a
   ! Beer interception fraction, returning the wetted fraction sigma_w (0 with no
   ! capacity). canopy_interception sweeps it down the height-sorted cohorts, each
   ! cohort's throughfall the next one's rain_above, so it is not elemental.
   !---~---
   pure subroutine intercept_canopy_layer(leaf_water, rain_above, lai, sai, dt, leaf_max, wood_max, k_int,     &
                                          alpha_pi, throughfall, drip, sigma_w)
      real(wp), intent(inout) :: leaf_water             ! [kg/m2 ground] the surface water, leaf and wood together
      real(wp), intent(in)    :: rain_above             ! [kg/m2/s] precipitation reaching the cohort
      real(wp), intent(in)    :: lai, sai               ! [m2/m2] leaf and stem area index
      real(wp), intent(in)    :: dt                     ! [s]
      real(wp), intent(in)    :: leaf_max, wood_max     ! [kg/m2 leaf], [kg/m2 wood] surface-water capacities
      real(wp), intent(in)    :: k_int, alpha_pi        ! [-] the interception fraction's extinction and scale
      real(wp), intent(out)   :: throughfall, drip      ! [kg/m2/s] all that reaches the layer below; the drip in it
      real(wp), intent(out)   :: sigma_w                ! [-] the wetted fraction
      real(wp) :: pai, f_pi, w_max, q_grab, room, q_intr, w_new, over
      pai    = lai + sai
      f_pi   = alpha_pi * (1.0_wp - exp(-k_int * pai))
      w_max  = leaf_max * lai + wood_max * sai
      q_grab = f_pi * rain_above
      room   = max(0.0_wp, w_max - leaf_water) / dt
      q_intr = min(q_grab, room)                                 ! bounded by the room left
      !---~---
      !   Surface water above capacity (leaf area shed while full) drips its excess to the
      ! layer below, so the water stays in the column.
      !---~---
      w_new = leaf_water + q_intr * dt
      over  = max(0.0_wp, w_new - w_max)
      leaf_water  = min(max(w_new, 0.0_wp), w_max)
      drip        = max(0.0_wp, q_grab - q_intr) + over / dt
      throughfall = (rain_above - q_grab) + drip                 ! gap-throughfall + drip -> below
      if (w_max > tiny_num) then
         sigma_w = min(1.0_wp, (leaf_water / w_max) ** (2.0_wp / 3.0_wp))
      else
         sigma_w = 0.0_wp
      end if
   end subroutine intercept_canopy_layer

   !---~---
   !   canopy_interception -- the step's capture into the canopy's surface water
   ! (docs/science/vegetation_energy_dynamics.md, "The canopy's surface water"): one
   ! leaf-and-wood bucket per cohort, tallest first, each cohort's throughfall the next
   ! one's rain. Capture only: the surface water's evaporation is the tissue energy
   ! balance's. Each cohort's surface water is shared between leaf and wood by capacity, so
   ! neither is left above its own, and returned as the rate whose Euler step over dt is the
   ! bucket's update; a cohort with no capacity passes its leaf and wood surface water on to
   ! the layer below. Returns what reaches the ground.
   !---~---
   pure subroutine canopy_interception(n, rain, leaf_water, wood_water, lai, wai, leaf_max, wood_max, k_int,     &
                                       alpha_pi, dt, intercept_leaf, intercept_wood, transfer_lw, f_wet,       &
                                       throughfall)
      integer(ik), intent(in)    :: n                                ! [-] number of cohorts, tallest first
      real(wp),    intent(in)    :: rain                             ! [kg/m2/s] rain above the canopy
      real(wp),    intent(in)    :: leaf_water(:), wood_water(:)     ! [kg/m2 ground] the surface water at the start
      real(wp),    intent(in)    :: lai(:), wai(:)                   ! [m2/m2] leaf and wood area index
      real(wp),    intent(in)    :: leaf_max(:), wood_max(:)         ! [kg/m2 leaf], [kg/m2 wood] capacities
      real(wp),    intent(in)    :: k_int, alpha_pi                  ! [-] intercept_canopy_layer's
      real(wp),    intent(in)    :: dt                               ! [s]
      real(wp),    intent(inout) :: intercept_leaf(:), intercept_wood(:)   ! [kg/m2 ground/s] each surface's change
      real(wp),    intent(inout) :: transfer_lw(:)                   ! [kg/m2 ground/s] leaf to wood within a cohort
      real(wp),    intent(inout) :: f_wet(:)                         ! [-] combined wetted fraction
      real(wp),    intent(out)   :: throughfall                      ! [kg/m2/s] what reaches the ground
      real(wp)    :: rain_above, combined_w, leaf_cap_i, wood_cap_i, throughfall_i, drip_i
      integer(ik) :: i
      rain_above = rain
      do i = 1_ik, n
         combined_w = leaf_water(i) + wood_water(i)
         leaf_cap_i = leaf_max(i) * lai(i)
         wood_cap_i = wood_max(i) * wai(i)
         call intercept_canopy_layer(combined_w, rain_above, lai(i), wai(i), dt, leaf_max(i), wood_max(i), k_int,  &
                                     alpha_pi, throughfall_i, drip_i, f_wet(i))
         if (leaf_cap_i + wood_cap_i > tiny_num) then
            intercept_leaf(i) = (combined_w*leaf_cap_i/(leaf_cap_i + wood_cap_i) - leaf_water(i)) / dt
            intercept_wood(i) = (combined_w*wood_cap_i/(leaf_cap_i + wood_cap_i) - wood_water(i)) / dt
            !--- The leaf's surface water above its share of the start's, re-shared to the wood.
            transfer_lw(i) = (leaf_water(i) - (leaf_water(i) + wood_water(i))*leaf_cap_i/(leaf_cap_i + wood_cap_i)) / dt
         else
            intercept_leaf(i) = -leaf_water(i) / dt
            intercept_wood(i) = -wood_water(i) / dt
            transfer_lw(i)    = 0.0_wp
         end if
         rain_above = throughfall_i   ! cascades to the next (shorter) cohort
      end do
      throughfall = rain_above        ! whatever survives the shortest (last) cohort
   end subroutine canopy_interception

   !---~---
   !   limit_surface_evaporation -- the evaporation conductance of each tissue's surface water
   ! scaled so that its evaporation over dt, at the rate leaf_surface_evap/wood_surface_evap
   ! the step starts with, cannot exceed what the surface water holds plus the step's capture
   ! (docs/science/soil_plant_water.md §4). Dew (a rate <= 0) is left alone.
   !---~---
   pure subroutine limit_surface_evaporation(n, dt, leaf_water, wood_water, leaf_surface_evap, wood_surface_evap, veg_surface)
      integer(ik),              intent(in)    :: n                                 ! [-] number of cohorts
      real(wp),                 intent(in)    :: dt                                ! [s]
      real(wp),                 intent(in)    :: leaf_water(:), wood_water(:)      ! [kg/m2 ground] the surface water
      real(wp),                 intent(in)    :: leaf_surface_evap(:), wood_surface_evap(:)   ! [kg/m2 ground/s] at the start
      type(canopy_water_out_t), intent(inout) :: veg_surface                              ! its conductances scaled in place
      real(wp)    :: avail_leaf, avail_wood
      integer(ik) :: i
      do i = 1_ik, n
         avail_leaf = leaf_water(i) + max(0.0_wp, veg_surface%intercept_leaf(i)) * dt
         if (leaf_surface_evap(i) > tiny_num) veg_surface%g_surf_leaf(i) = veg_surface%g_surf_leaf(i)                          &
              * min(1.0_wp, avail_leaf / (leaf_surface_evap(i)*dt))
         avail_wood = wood_water(i) + max(0.0_wp, veg_surface%intercept_wood(i)) * dt
         if (wood_surface_evap(i) > tiny_num)                                                                     &
            veg_surface%g_surf_wood(i) = veg_surface%g_surf_wood(i) * min(1.0_wp, avail_wood / (wood_surface_evap(i)*dt))
      end do
   end subroutine limit_surface_evaporation

   !---~---
   !   clamp_surface_water -- each cohort's leaf and wood surface water at the step's end,
   ! capped at leaf_max*LAI and wood_max*WAI and floored at 0. The excess cut (overflow) and the
   ! shortfall filled (deficit) are returned, so the column's water budget can count them,
   ! and their net enthalpy at each tissue's start-of-step temperature, the temperature
   ! the tissue's commit values its surface water's change at.
   !---~---
   pure subroutine clamp_surface_water(leaf_water, wood_water, lai, wai, leaf_max, wood_max, t_leaf0, t_wood0, n,   &
                                     surf_overflow, surf_deficit, surf_net_enth)
      real(wp),    intent(inout) :: leaf_water(:), wood_water(:)   ! [kg/m2 ground] the surface water
      real(wp),    intent(in)    :: lai(:), wai(:)                 ! [m2/m2] leaf and wood area index
      real(wp),    intent(in)    :: leaf_max(:), wood_max(:)       ! [kg/m2 leaf], [kg/m2 wood] per cohort
      real(wp),    intent(in)    :: t_leaf0(:), t_wood0(:)         ! [K] the tissues' start-of-step temperatures
      integer(ik), intent(in)    :: n                              ! [-] number of cohorts
      real(wp),    intent(inout) :: surf_overflow, surf_deficit    ! [kg/m2 ground] added to: the excess cut, the shortfall
      real(wp),    intent(inout) :: surf_net_enth                  ! [J/m2 ground] added to: (overflow - deficit) x u_liq
      real(wp)    :: leaf_cap_i, wood_cap_i, cut_leaf, cut_wood
      integer(ik) :: i
      do i = 1_ik, n
         leaf_cap_i = leaf_max(i) * lai(i)
         wood_cap_i = wood_max(i) * wai(i)
         cut_leaf = max(0.0_wp, leaf_water(i) - leaf_cap_i) - max(0.0_wp, -leaf_water(i))
         cut_wood = max(0.0_wp, wood_water(i) - wood_cap_i) - max(0.0_wp, -wood_water(i))
         surf_overflow = surf_overflow + max(0.0_wp, leaf_water(i) - leaf_cap_i)                             &
                                       + max(0.0_wp, wood_water(i) - wood_cap_i)
         surf_deficit  = surf_deficit  + max(0.0_wp, -leaf_water(i))                                         &
                                       + max(0.0_wp, -wood_water(i))
         surf_net_enth = surf_net_enth + cut_leaf * internal_energy_liquid(t_leaf0(i))                         &
                                       + cut_wood * internal_energy_liquid(t_wood0(i))
         leaf_water(i) = min(max(leaf_water(i), 0.0_wp), leaf_cap_i)
         wood_water(i) = min(max(wood_water(i), 0.0_wp), wood_cap_i)
      end do
   end subroutine clamp_surface_water

   !---~---
   !   absorb_surface_water -- a moss's water is the rain and dew its shoots catch: they take the
   ! water on their leaves into their store, up to its saturation, and what it cannot hold
   ! stays on them as surface water (docs/science/plant_hydraulics.md §1, "A moss"). Plants with
   ! roots draw from the soil and take none. The water carries its energy, at the leaf's
   ! temperature, from the leaf to the store: the leaf keeps its temperature and the store
   ! takes the mix's.
   !---~---
   pure subroutine absorb_surface_water(n, absorbs, nplant, store_sat, wood_dry_hcap, wood_surf_water, leaf_temp,   &
                                        wood_water_mass, leaf_surf_water, leaf_energy, wood_energy, wood_temp)
      integer(ik), intent(in)    :: n                    ! [-] number of cohorts
      logical,     intent(in)    :: absorbs(:)           ! the cohort takes up its surface water (a moss)
      real(wp),    intent(in)    :: nplant(:)            ! [plant/m2]
      real(wp),    intent(in)    :: store_sat(:)         ! [kg/plant] the store's water at saturation
      real(wp),    intent(in)    :: wood_dry_hcap(:)     ! [J/m2/K] the store's dry heat capacity
      real(wp),    intent(in)    :: wood_surf_water(:)   ! [kg/m2 ground] the store's own surface water
      real(wp),    intent(in)    :: leaf_temp(:)         ! [K]
      real(wp),    intent(inout) :: wood_water_mass(:)   ! [kg/plant] the store's water
      real(wp),    intent(inout) :: leaf_surf_water(:)   ! [kg/m2 ground]
      real(wp),    intent(inout) :: leaf_energy(:), wood_energy(:)   ! [J/m2 ground]
      real(wp),    intent(inout) :: wood_temp(:)         ! [K]
      real(wp)    :: taken, energy, w_wood
      integer(ik) :: i
      do i = 1_ik, n
         if (.not. absorbs(i) .or. nplant(i) <= 0.0_wp) cycle
         taken = min(leaf_surf_water(i), max(store_sat(i) - wood_water_mass(i), 0.0_wp) * nplant(i))
         if (taken <= 0.0_wp) cycle
         energy             = taken * internal_energy_liquid(leaf_temp(i))
         leaf_surf_water(i) = leaf_surf_water(i) - taken
         wood_water_mass(i) = wood_water_mass(i) + taken / nplant(i)
         leaf_energy(i)     = leaf_energy(i) - energy
         wood_energy(i)     = wood_energy(i) + energy
         w_wood             = max(wood_water_mass(i), 0.0_wp) * nplant(i) + wood_surf_water(i)
         wood_temp(i)       = tissue_energy_to_temp(wood_energy(i), w_wood, wood_dry_hcap(i))
      end do
   end subroutine absorb_surface_water

end module ed_canopy_water
