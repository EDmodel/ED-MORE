! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_canopy_water -- the canopy's surface water
! (docs/science/vegetation_energy_dynamics.md, "The canopy's surface water"), water of either
! phase: one cohort's capacity-limited store, shared by its leaves and wood, with one capture
! law for rain and snow and the wind's unloading of its ice (intercept_cohort); the crowns as
! the catch sees them, which change only when the patch is gathered (build_interception_structure);
! the step's capture, swept down the height-sorted cohorts (canopy_interception); the vapour exchange of each
! tissue's surface water held to what it holds (supply_limit, in ed_plant_energy); the surface water
! checked non-negative at the step's end (check_surface_water); and a moss's cells'
! uptake of the water on its shoots (absorb_surface_water). Surface water is part of its
! tissue's energy, its phase the one that energy gives (ed_therm_lib's tissue_surface_state),
! and its evaporation is the tissue energy balance's wet pathway (ed_plant_energy).
!---~---
module ed_canopy_water
   use ed_kinds,       only : wp, ik
   use ed_constants,   only : tiny_num
   use ed_numerics,    only : within_roundoff
   use ed_therm_lib,   only : internal_energy_liquid, internal_energy_ice
   implicit none
   private

   public :: canopy_water_out_t, precip_stream_t, canopy_water_law_t
   public :: alloc_canopy_water_out, intercept_cohort, canopy_interception
   public :: interception_structure_t, build_interception_structure, capture_fraction, unload_fraction
   public :: check_surface_water, surface_water_below_floor, absorb_surface_water

   integer(ik), parameter :: LEAF = 1_ik, WOOD = 2_ik   ! a cohort's two surfaces

   !---~---
   !   The precipitation passing down through the canopy: its rain and its snow, each with the
   ! energy a kilogram of it carries. Above the canopy rain is liquid at the air's temperature
   ! and snow ice at the air's or the triple point's, the colder (precip_enthalpy); below a
   ! cohort each one also carries what that cohort's surface water let go, at its energy.
   !---~---
   type :: precip_stream_t
      real(wp) :: rain   = 0.0_wp   ! [kg/m2/s]
      real(wp) :: snow   = 0.0_wp   ! [kg/m2/s]
      real(wp) :: rain_h = 0.0_wp   ! [J/kg] the rain's specific enthalpy
      real(wp) :: snow_h = 0.0_wp   ! [J/kg] the snow's
   end type precip_stream_t

   !---~---
   !   The surface water's laws, from the [fast] keys: the capture fraction's scale alpha_pi
   ! (its extinction is each PFT's, per unit leaf and wood area), the covered fraction's power of
   ! the fill for liquid water and for ice, and the run of wind that unloads the ice, its rate the
   ! wind speed over it.
   !---~---
   type :: canopy_water_law_t
      real(wp) :: alpha_pi        ! [-] the capture fraction's scale
      real(wp) :: cover_liq       ! [-] the covered fraction's power of the fill, liquid
      real(wp) :: cover_ice       ! [-] the same, ice
      real(wp) :: unload_length   ! [m] the run of wind that unloads the ice
   end type canopy_water_law_t

   !---~---
   !   The crowns as the step's catch sees them, per cohort tallest first: what changes only when
   ! the patch is gathered, once a day (build_interception_structure). Each cohort's leaf and wood
   ! area index, its capture fraction alpha_pi (1 - exp(-(k_leaf LAI + k_wood WAI)))
   ! (capture_fraction) and its surfaces' capacities per unit area for liquid water and for ice,
   ! its PFT's.
   !---~---
   type :: interception_structure_t
      integer(ik)           :: n = 0_ik         ! [-] number of cohorts
      real(wp), allocatable :: area(:,:)        ! (2, n) [m2/m2] leaf and wood area index
      real(wp), allocatable :: f_pi(:)          ! (n) [-] the capture fraction
      real(wp), allocatable :: max_liq(:,:)     ! (2, n) [kg/m2 of surface] capacity for liquid water
      real(wp), allocatable :: max_ice(:,:)     ! (2, n) [kg/m2 of surface] capacity for ice
   end type interception_structure_t

   !---~---
   !   The canopy's surface water over one step, per cohort and per m2 of ground, held fixed over
   ! the step (docs/science/vegetation_energy_dynamics.md, "The canopy's surface water"). Surface
   ! water is part of its tissue, at the tissue's temperature. All zero when canopy_water_on is
   ! off.
   !---~---
   type :: canopy_water_out_t
      real(wp), allocatable :: g_surf_leaf(:), g_surf_wood(:)   ! [m/s] surface-water evaporation conductance, leaf/wood
      real(wp), allocatable :: f_wet_c(:)                    ! [-]   combined covered fraction (sigma_w)
      real(wp), allocatable :: frozen_cover(:)               ! [-]   its frozen share: the crowns' snow, for the optics
      real(wp), allocatable :: cap_leaf(:), cap_wood(:)      ! [kg/m2 ground] each surface's capacity over the step
      !---~---
      !   Each surface's net change: a constant rate over the step that reproduces the store's
      ! one-shot update exactly.
      !---~---
      real(wp), allocatable :: intercept_leaf(:), intercept_wood(:)   ! [kg/m2 ground/s] per cohort
      !---~---
      !   Of each change, the surface water one tissue passes to the other within its cohort as
      ! the cohort's surface water is re-shared by capacity (positive leaf to wood, as when leaves
      ! fall).
      !---~---
      real(wp), allocatable :: transfer_lw(:)                         ! [kg/m2 ground/s] per cohort
      !---~---
      !   What each surface catches, at the specific enthalpy of the cohort's catch, and the ice
      ! the wind takes off it, at its tissue's temperature. What drips off a surface leaves at
      ! the energy its tissue holds for it, so it brings the tissue no heat.
      !---~---
      real(wp), allocatable :: capture_leaf(:), capture_wood(:)   ! [kg/m2 ground/s]
      real(wp), allocatable :: capture_h(:)                       ! [J/kg]
      real(wp), allocatable :: unload_leaf(:), unload_wood(:)     ! [kg/m2 ground/s]
      real(wp), allocatable :: drip_leaf(:), drip_wood(:)         ! [kg/m2 ground/s] the water above the capacity, dripped
      !---~---
      !   What each surface can give to evaporation over the step, as a rate: the water it holds
      ! after the step's catch, drip and unloading. Its evaporation is held to it smoothly
      ! (supply_limit, applied to the latent pathway in ed_plant_energy).
      !---~---
      real(wp), allocatable :: supply_leaf(:), supply_wood(:)     ! [kg/m2 ground/s]
      !--- The energy the canopy's surface water takes from the water passing through it.
      real(wp) :: enth_in = 0.0_wp                                ! [W/m2]
   end type canopy_water_out_t

contains

   !--- Every array of canopy_water_out_t for n cohorts, zero.
   pure subroutine alloc_canopy_water_out(out, n)
      type(canopy_water_out_t), intent(inout) :: out
      integer(ik),              intent(in)    :: n
      call fresh(out%g_surf_leaf)
      call fresh(out%g_surf_wood)
      call fresh(out%f_wet_c)
      call fresh(out%frozen_cover)
      call fresh(out%cap_leaf)
      call fresh(out%cap_wood)
      call fresh(out%intercept_leaf)
      call fresh(out%intercept_wood)
      call fresh(out%transfer_lw)
      call fresh(out%capture_leaf)
      call fresh(out%capture_wood)
      call fresh(out%capture_h)
      call fresh(out%unload_leaf)
      call fresh(out%drip_leaf)
      call fresh(out%drip_wood)
      call fresh(out%unload_wood)
      call fresh(out%supply_leaf)
      call fresh(out%supply_wood)
      out%enth_in = 0.0_wp
   contains
      pure subroutine fresh(a)
         real(wp), allocatable, intent(inout) :: a(:)
         if (allocated(a)) then
            if (size(a) /= n) deallocate(a)
         end if
         if (.not. allocated(a)) allocate(a(n))
         a = 0.0_wp
      end subroutine fresh
   end subroutine alloc_canopy_water_out

   !---~---
   !   One cohort's surface water over the step (docs/science/vegetation_energy_dynamics.md, "The
   ! canopy's surface water"), its leaves' (1) and wood's (2) as one store shared by their
   ! capacities. It catches the fraction alpha_pi (1 - exp(-(k_leaf LAI + k_wood WAI))) of the
   ! rain and the snow alike, up to the room its capacity leaves. Its capacity and its cover's
   ! power of the fill are the liquid and frozen ones weighted by the liquid share of what it
   ! holds and catches. Water above its capacity drips, each surface's at its own phase and
   ! energy; the wind takes the ice off each surface at the rate u / unload_length; and the rest
   ! passes to the cohort below, the catch's excess at the precipitation's phase and energy.
   ! Returns each surface's net change and catch, the leaf's surface water passed to the wood,
   ! the wetted fraction sigma_w = (W/W_max)^p, its frozen share, and the energy the store takes
   ! from the water passing.
   !---~---
   pure subroutine intercept_cohort(above, water, fliq, temp, area, f_pi, max_liq, max_ice, law, unload_frac, dt, &
                                    below, change, transfer, capture, capture_h, unload, cap, sigma,            &
                                    frozen_cover, enth_in, drip_out, exact_skip)
      type(precip_stream_t),    intent(in)  :: above         ! the rain and snow reaching the cohort
      real(wp),                 intent(in)  :: water(2)      ! [kg/m2 ground] the leaves' and wood's surface water
      real(wp),                 intent(in)  :: fliq(2)       ! [-] its liquid share, its tissue's energy's
      real(wp),                 intent(in)  :: temp(2)       ! [K] its tissue's temperature
      real(wp),                 intent(in)  :: area(2)       ! [m2/m2] leaf and wood area index
      real(wp),                 intent(in)  :: f_pi          ! [-] its capture fraction (capture_fraction)
      real(wp),                 intent(in)  :: max_liq(2)    ! [kg/m2 of surface] capacity for liquid water
      real(wp),                 intent(in)  :: max_ice(2)    ! [kg/m2 of surface] capacity for ice
      type(canopy_water_law_t), intent(in)  :: law
      real(wp),                 intent(in)  :: unload_frac   ! [-] the ice's share the wind takes over the step (unload_fraction)
      real(wp),                 intent(in)  :: dt            ! [s]
      type(precip_stream_t),    intent(out) :: below         ! what reaches the cohort below
      real(wp),                 intent(out) :: change(2)     ! [kg/m2 ground/s] each surface's net change
      real(wp),                 intent(out) :: transfer      ! [kg/m2 ground/s] leaf to wood, re-sharing the start's water
      real(wp),                 intent(out) :: capture(2)    ! [kg/m2 ground/s] what each surface catches
      real(wp),                 intent(out) :: capture_h     ! [J/kg] the catch's specific enthalpy
      real(wp),                 intent(out) :: unload(2)     ! [kg/m2 ground/s] the ice the wind takes off each surface
      real(wp),                 intent(out) :: cap(2)        ! [kg/m2 ground] each surface's capacity
      real(wp),                 intent(out) :: sigma         ! [-] the wetted fraction
      real(wp),                 intent(out) :: frozen_cover  ! [-] its frozen share
      real(wp),                 intent(out) :: enth_in       ! [W/m2] the energy the store takes from the water passing
      real(wp), optional,       intent(out) :: drip_out(2)   ! [kg/m2 ground/s] each surface's drip, the water above its capacity
      logical,  optional,       intent(in)  :: exact_skip    ! take the dry cohort's skip (default); off only to test it
      real(wp) :: grab_rain, grab_snow, grab, w0, f_c, w_max, room, q_intr, q_snow, q_rain, w_new, over
      real(wp) :: w_kept, w_end, drip(2), liq_out, ice_out, e_liq_out, e_ice_out, pass, p
      integer(ik) :: k

      grab_rain = f_pi * above%rain
      grab_snow = f_pi * above%snow
      grab      = grab_rain + grab_snow
      w0        = water(LEAF) + water(WOOD)
      !---~---
      !   The liquid share of what the cohort holds and catches sets its capacity's and its
      ! cover's phase: one less its ice's share, so it is exactly one with no ice, and all liquid
      ! when it holds and catches nothing.
      !---~---
      f_c = 1.0_wp
      if (w0 + grab * dt > tiny_num)                                                                           &
         f_c = 1.0_wp - ((1.0_wp - fliq(LEAF)) * water(LEAF) + (1.0_wp - fliq(WOOD)) * water(WOOD)             &
                         + grab_snow * dt) / (w0 + grab * dt)
      cap(:) = (f_c * max_liq(:) + (1.0_wp - f_c) * max_ice(:)) * area(:)
      w_max  = cap(LEAF) + cap(WOOD)
      !---~---
      !   A cohort that nothing reaches and that holds nothing, with room to hold some, keeps its
      ! capacity and nothing else: what the lines below give it, every amount a zero, without
      ! their work (a dry canopy between storms).
      !---~---
      if (above%rain == 0.0_wp .and. above%snow == 0.0_wp .and. water(LEAF) == 0.0_wp .and.                     &
          water(WOOD) == 0.0_wp .and. w_max > tiny_num .and. law%cover_liq > 0.0_wp .and. skip_on()) then
         capture_h    = above%rain_h
         change(:)    = 0.0_wp
         transfer     = 0.0_wp
         capture(:)   = 0.0_wp
         unload(:)    = 0.0_wp
         sigma        = 0.0_wp
         frozen_cover = 0.0_wp
         enth_in      = 0.0_wp
         if (present(drip_out)) drip_out = 0.0_wp
         below = precip_stream_t(rain=0.0_wp, snow=0.0_wp, rain_h=above%rain_h, snow_h=above%snow_h)
         return
      end if
      !--- The catch, bounded by the room left, rain and snow alike, at their mix's energy.
      room = 0.0_wp
      if (w_max > tiny_num) room = max(0.0_wp, w_max - w0) / dt
      q_intr = min(grab, room)
      q_snow = 0.0_wp
      if (grab_snow > 0.0_wp) q_snow = q_intr * (grab_snow / grab)
      q_rain    = q_intr - q_snow
      capture_h = above%rain_h
      if (grab_snow > 0.0_wp) capture_h = above%rain_h + (grab_snow / grab) * (above%snow_h - above%rain_h)
      !---~---
      !   Surface water above capacity (leaf area shed while full, or ice melted to the smaller
      ! liquid capacity) drips, so the water stays in the column; a cohort with no capacity
      ! lets all its surface water go.
      !---~---
      w_new  = w0 + q_intr * dt
      over   = max(0.0_wp, w_new - w_max)
      w_kept = min(max(w_new, 0.0_wp), w_max)
      if (w_max > tiny_num) then
         transfer = (water(LEAF) - w0 * cap(LEAF) / w_max) / dt
         do k = LEAF, WOOD
            drip(k)   = over * cap(k) / w_max / dt
            unload(k) = (1.0_wp - fliq(k)) * (w_kept * cap(k) / w_max) * unload_frac / dt
            change(k) = (w_kept * cap(k) / w_max - unload(k) * dt - water(k)) / dt
         end do
         w_end = w_kept - (unload(LEAF) + unload(WOOD)) * dt
         p     = f_c * law%cover_liq + (1.0_wp - f_c) * law%cover_ice
         sigma = min(1.0_wp, (w_end / w_max) ** p)
      else
         transfer  = 0.0_wp
         drip(:)   = water(:) / dt
         unload(:) = 0.0_wp
         change(:) = -water(:) / dt
         sigma     = 0.0_wp
      end if
      frozen_cover   = sigma * (1.0_wp - f_c)
      if (present(drip_out)) drip_out = drip
      capture(LEAF)  = change(LEAF) + transfer + drip(LEAF) + unload(LEAF)
      capture(WOOD)  = change(WOOD) - transfer + drip(WOOD) + unload(WOOD)
      !---~---
      !   What the store lets go, each surface's drip at its phase and energy, the energy its
      ! tissue holds for it, and its unloaded ice at its tissue's temperature.
      !---~---
      liq_out   = 0.0_wp
      ice_out   = 0.0_wp
      e_liq_out = 0.0_wp
      e_ice_out = 0.0_wp
      do k = LEAF, WOOD
         liq_out   = liq_out   + fliq(k) * drip(k)
         ice_out   = ice_out   + (1.0_wp - fliq(k)) * drip(k) + unload(k)
         e_liq_out = e_liq_out + fliq(k) * drip(k) * internal_energy_liquid(temp(k))
         e_ice_out = e_ice_out + ((1.0_wp - fliq(k)) * drip(k) + unload(k)) * internal_energy_ice(temp(k))
      end do
      enth_in = q_intr * capture_h - e_liq_out - e_ice_out
      !--- What passes the cohort: its gaps' and the catch's excess, and what the store let go.
      pass       = (above%rain - grab_rain) + max(0.0_wp, grab_rain - q_rain)
      below%rain = pass + liq_out
      below%rain_h = above%rain_h
      if (liq_out > 0.0_wp) below%rain_h = (pass * above%rain_h + e_liq_out) / below%rain
      pass       = (above%snow - grab_snow) + max(0.0_wp, grab_snow - q_snow)
      below%snow = pass + ice_out
      below%snow_h = above%snow_h
      if (ice_out > 0.0_wp) below%snow_h = (pass * above%snow_h + e_ice_out) / below%snow
   contains
      pure logical function skip_on()
         skip_on = .true.
         if (present(exact_skip)) skip_on = exact_skip
      end function skip_on
   end subroutine intercept_cohort

   !---~---
   !   canopy_interception -- the step's capture into the canopy's surface water
   ! (docs/science/vegetation_energy_dynamics.md, "The canopy's surface water"): intercept_cohort
   ! down the cohorts, tallest first, what passes each one the next one's precipitation. Capture,
   ! drip and unloading only: the surface water's evaporation is the tissue energy balance's.
   ! The crowns are the day's (build_interception_structure); the wind's share of the ice is the
   ! step's, one for every cohort. Returns, per cohort, each surface's net change as the rate whose
   ! Euler step over dt is the store's update and the rest of canopy_water_out_t; and the rain and
   ! snow that reach the ground, with their energy.
   !---~---
   pure subroutine canopy_interception(n, top, leaf_water, wood_water, leaf_fliq, wood_fliq, leaf_temp,       &
                                       wood_temp, crowns, law, wind, dt, out, through, exact_skips)
      integer(ik),              intent(in)    :: n                               ! [-] number of cohorts, tallest first
      type(precip_stream_t),    intent(in)    :: top                             ! the rain and snow above the canopy
      real(wp),                 intent(in)    :: leaf_water(:), wood_water(:)    ! [kg/m2 ground] at the start
      real(wp),                 intent(in)    :: leaf_fliq(:), wood_fliq(:)      ! [-] their liquid shares
      real(wp),                 intent(in)    :: leaf_temp(:), wood_temp(:)      ! [K] their tissues'
      type(interception_structure_t), intent(in) :: crowns                     ! the day's crowns
      type(canopy_water_law_t), intent(in)    :: law
      real(wp),                 intent(in)    :: wind                            ! [m/s] the wind that unloads the ice
      real(wp),                 intent(in)    :: dt                              ! [s]
      type(canopy_water_out_t), intent(inout) :: out                             ! allocated for n cohorts
      type(precip_stream_t),    intent(out)   :: through                         ! what reaches the ground
      logical, optional,        intent(in)    :: exact_skips                     ! intercept_cohort's exact_skip
      type(precip_stream_t) :: above, below
      real(wp)    :: change(2), capture(2), unload(2), cap(2), enth_in, drip(2), unload_frac
      integer(ik) :: i
      above       = top
      out%enth_in = 0.0_wp
      unload_frac = unload_fraction(wind, dt, law%unload_length)
      do i = 1_ik, n
         call intercept_cohort(above, [leaf_water(i), wood_water(i)], [leaf_fliq(i), wood_fliq(i)],            &
                               [leaf_temp(i), wood_temp(i)], crowns%area(:, i), crowns%f_pi(i),                 &
                               crowns%max_liq(:, i), crowns%max_ice(:, i), law, unload_frac, dt,                &
                               below, change, out%transfer_lw(i), capture, out%capture_h(i), unload, cap,       &
                               out%f_wet_c(i), out%frozen_cover(i), enth_in, drip, exact_skips)
         out%intercept_leaf(i) = change(LEAF)
         out%intercept_wood(i) = change(WOOD)
         out%capture_leaf(i)   = capture(LEAF)
         out%capture_wood(i)   = capture(WOOD)
         out%unload_leaf(i)    = unload(LEAF)
         out%drip_leaf(i)      = drip(LEAF)
         out%drip_wood(i)      = drip(WOOD)
         out%unload_wood(i)    = unload(WOOD)
         out%cap_leaf(i)       = cap(LEAF)
         out%cap_wood(i)       = cap(WOOD)
         out%supply_leaf(i)    = max(leaf_water(i) + change(LEAF) * dt, 0.0_wp) / dt
         out%supply_wood(i)    = max(wood_water(i) + change(WOOD) * dt, 0.0_wp) / dt
         out%enth_in           = out%enth_in + enth_in
         above = below        ! cascades to the next (shorter) cohort
      end do
      through = above         ! whatever passes the shortest (last) cohort
   end subroutine canopy_interception

   !---~---
   !   build_interception_structure -- the day's crowns for the catch (interception_structure_t),
   ! from each cohort's leaf and wood area index and its PFT's extinctions and capacities, tallest
   ! first; its arrays kept when they already hold n cohorts.
   !---~---
   pure subroutine build_interception_structure(n, lai, wai, leaf_k, wood_k, leaf_max, wood_max, leaf_ice_max,   &
                                                wood_ice_max, alpha_pi, crowns)
      integer(ik),              intent(in)    :: n                                  ! [-] number of cohorts
      real(wp),                 intent(in)    :: lai(:), wai(:)                     ! [m2/m2] leaf and wood area index
      real(wp),                 intent(in)    :: leaf_k(:), wood_k(:)               ! [1/(m2/m2)] their PFTs' extinction
      real(wp),                 intent(in)    :: leaf_max(:), wood_max(:)           ! [kg/m2 of surface] liquid capacities
      real(wp),                 intent(in)    :: leaf_ice_max(:), wood_ice_max(:)   ! [kg/m2 of surface] frozen ones
      real(wp),                 intent(in)    :: alpha_pi                           ! [-] the capture fraction's scale
      type(interception_structure_t), intent(inout) :: crowns
      integer(ik) :: i
      call ensure_interception_structure(crowns, n)
      crowns%n = n
      do i = 1_ik, n
         crowns%area(:, i)    = [lai(i), wai(i)]
         crowns%f_pi(i)       = capture_fraction(alpha_pi, leaf_k(i), lai(i), wood_k(i), wai(i))
         crowns%max_liq(:, i) = [leaf_max(i), wood_max(i)]
         crowns%max_ice(:, i) = [leaf_ice_max(i), wood_ice_max(i)]
      end do
   end subroutine build_interception_structure

   !--- The crowns' arrays for n cohorts, kept when they already hold n.
   pure subroutine ensure_interception_structure(crowns, n)
      type(interception_structure_t), intent(inout) :: crowns
      integer(ik),                    intent(in)    :: n
      if (allocated(crowns%f_pi)) then
         if (size(crowns%f_pi, kind=ik) /= n) deallocate(crowns%area, crowns%f_pi, crowns%max_liq, crowns%max_ice)
      end if
      if (.not. allocated(crowns%f_pi)) allocate(crowns%area(2, n), crowns%f_pi(n), crowns%max_liq(2, n),          &
                                                 crowns%max_ice(2, n))
   end subroutine ensure_interception_structure

   !--- [-] A crown's capture fraction, alpha_pi (1 - exp(-(k_leaf LAI + k_wood WAI))).
   elemental real(wp) function capture_fraction(alpha_pi, leaf_k, lai, wood_k, wai) result(f_pi)
      real(wp), intent(in) :: alpha_pi        ! [-] its scale
      real(wp), intent(in) :: leaf_k, wood_k  ! [1/(m2/m2)] the PFT's extinction per unit leaf and wood area
      real(wp), intent(in) :: lai, wai        ! [m2/m2] leaf and wood area index
      f_pi = alpha_pi * (1.0_wp - exp(-(leaf_k * lai + wood_k * wai)))
   end function capture_fraction

   !--- [-] The share of a crown's ice the wind takes over a step of dt [s], at wind [m/s] over the run unload_length [m].
   elemental real(wp) function unload_fraction(wind, dt, unload_length) result(frac)
      real(wp), intent(in) :: wind, dt, unload_length
      frac = 1.0_wp - exp(-wind * dt / unload_length)
   end function unload_fraction



   !---~---
   !   Whether a surface's water at the step's end is below zero by more than round-off of what it
   ! held and caught: the evaporation is held to that supply (supply_limit), so only round-off can
   ! take it below zero.
   !---~---
   elemental logical function surface_water_below_floor(water_end, water_start, caught) result(below)
      real(wp), intent(in) :: water_end     ! [kg/m2 ground] at the step's end
      real(wp), intent(in) :: water_start   ! [kg/m2 ground] at the step's start
      real(wp), intent(in) :: caught        ! [kg/m2 ground] what the step's catch added, net
      below = water_end < 0.0_wp .and. .not. within_roundoff(water_end, water_start + max(caught, 0.0_wp))
   end function surface_water_below_floor

   !---~---
   !   check_surface_water -- each cohort's leaf and wood surface water at the step's end. Its
   ! evaporation is held to what it holds (supply_limit), so it ends non-negative up to round-off,
   ! which is set to zero (the one amount, below round-off, that this adds; clamped returns it for
   ! the post-hoc adjustments). A cohort below zero by more than round-off is a broken balance, and
   ! the run stops with the cohort and its amounts.
   !---~---
   subroutine check_surface_water(leaf_water, wood_water, leaf_start, wood_start, leaf_caught, wood_caught, n,      &
                                  clamped)
      real(wp),    intent(inout) :: leaf_water(:), wood_water(:)     ! [kg/m2 ground] at the step's end
      real(wp),    intent(in)    :: leaf_start(:), wood_start(:)     ! [kg/m2 ground] at the step's start
      real(wp),    intent(in)    :: leaf_caught(:), wood_caught(:)   ! [kg/m2 ground] the step's net catch
      integer(ik), intent(in)    :: n                                ! [-] number of cohorts
      real(wp), optional, intent(out) :: clamped                     ! [kg/m2 ground] the water the clamp added
      character(len=160) :: msg
      integer(ik) :: i
      if (present(clamped)) clamped = 0.0_wp
      do i = 1_ik, n
         if (surface_water_below_floor(leaf_water(i), leaf_start(i), leaf_caught(i))) then
            write(msg, '(a,i0,a,3es12.4)') 'surface water: the leaf of cohort ', i,                          &
               ' ended below zero (end, start, caught) [kg/m2]:', leaf_water(i), leaf_start(i), leaf_caught(i)
            error stop trim(msg)
         end if
         if (surface_water_below_floor(wood_water(i), wood_start(i), wood_caught(i))) then
            write(msg, '(a,i0,a,3es12.4)') 'surface water: the wood of cohort ', i,                          &
               ' ended below zero (end, start, caught) [kg/m2]:', wood_water(i), wood_start(i), wood_caught(i)
            error stop trim(msg)
         end if
         if (present(clamped)) clamped = clamped - min(leaf_water(i), 0.0_wp) - min(wood_water(i), 0.0_wp)
         leaf_water(i) = max(leaf_water(i), 0.0_wp)   ! clamp-ok: round-off below zero, checked above
         wood_water(i) = max(wood_water(i), 0.0_wp)   ! clamp-ok: round-off below zero, checked above
      end do
   end subroutine check_surface_water

   !---~---
   !   absorb_surface_water -- a moss's water is the rain and dew its shoots catch, held on them as
   ! surface water: its cells take that water in, up to their saturation, and what they cannot
   ! hold stays on the shoots, to evaporate or drip as any canopy's surface water
   ! (docs/science/plant_hydraulics.md §1, "A moss"). Plants with roots draw from the soil and
   ! take none. The cells take only the liquid, the ice staying on the shoots until it melts.
   ! Both waters are the leaf's, at its temperature, so the leaf's energy and temperature are
   ! unchanged, and the surface water's liquid share is what is left of its liquid.
   !---~---
   pure subroutine absorb_surface_water(n, absorbs, nplant, cells_sat, leaf_water_mass, leaf_surf_water, surf_fliq)
      integer(ik), intent(in)    :: n                    ! [-] number of cohorts
      logical,     intent(in)    :: absorbs(:)           ! the cohort takes up its surface water (a moss)
      real(wp),    intent(in)    :: nplant(:)            ! [plant/m2]
      real(wp),    intent(in)    :: cells_sat(:)         ! [kg/plant] the leaf cells' water at saturation
      real(wp),    intent(inout) :: leaf_water_mass(:)   ! [kg/plant] the leaf cells' water
      real(wp),    intent(inout) :: leaf_surf_water(:)   ! [kg/m2 ground] the water on the leaves
      real(wp),    intent(inout) :: surf_fliq(:)         ! [-] its liquid share
      real(wp)    :: taken, liquid
      integer(ik) :: i
      do i = 1_ik, n
         if (.not. absorbs(i) .or. nplant(i) <= 0.0_wp) cycle
         liquid = surf_fliq(i) * leaf_surf_water(i)
         taken  = min(liquid, max(cells_sat(i) - leaf_water_mass(i), 0.0_wp) * nplant(i))
         if (taken <= 0.0_wp) cycle
         leaf_surf_water(i) = leaf_surf_water(i) - taken
         leaf_water_mass(i) = leaf_water_mass(i) + taken / nplant(i)
         if (leaf_surf_water(i) > 0.0_wp) surf_fliq(i) = min(1.0_wp, max(0.0_wp, (liquid - taken) / leaf_surf_water(i)))
      end do
   end subroutine absorb_surface_water

end module ed_canopy_water
