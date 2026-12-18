! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_water_layer -- the ground's water layer (snow, ice and ponded water: a pack of one or more
! layers) before and after a step (docs/science/ground_surface_layers.md):
!   * water_layer_stage -- the water that reaches the layer, its free water out to the water
!     network, a film's temperature, and the pack's settling into its layering (pack_settle);
!   * water_layer_cover_of / water_layer_exposed -- the layer's cover and its top as it lies
!     exposed, whose optics the radiation reads;
!   * water_layer_commit / commit_surface_layer_exchange -- the layer after a step: its exchange,
!     its free water back and the condensate, and its ice matrix;
!   * pack_of / put_pack -- the pack's layers as the stage and the stack read them.
! The energy balance of the water layer and the litter over the soil top is ed_surface's.
!---~---
module ed_water_layer
   use ed_kinds,                 only : wp, ik
   use ed_constants,             only : t_3ple
   use ed_therm_lib,             only : internal_energy_liquid, water_specific_energy
   use ed_patch_state_vars,      only : ground_store_t, surface_layer_t, ground_surface_state_t, &
                                        ground_store_present, store_move, set_water_layer_temp, &
                                        water_layer_ice, surface_layer_of, put_surface_layer
   use ed_ground_surface_params, only : water_material_t, snow_tables_t, WATER_LAYER, N_WATER_MAX, &
                                        N_SURFACE_LAYER_MAX
   use ed_snow_physics,          only : fresh_snow_density, pack_compact, pack_grain_growth
   use ed_numerics,              only : within_roundoff
   use ed_soil_hydr_lib,         only : soil_layer_curve_t
   use ed_ground_surface_lib,    only : water_layer_cover, surface_layer_total_depth, &
                                        water_layer_free_water, water_layer_bulk_density, &
                                        matrix_depth_update, film_on_porous_layer, new_snow_radius, &
                                        grain_radius_mix, refrozen_grain_radius
   implicit none
   private

   public :: water_layer_stage, water_layer_commit, commit_surface_layer_exchange, water_layer_cover_of
   public :: pack_of, put_pack, water_layer_exposed, water_stage_out_t

   !---~---
   !   What the pack's stage returns, per unit ground area: whether what it holds over the step is
   ! a layer (from min_depth deep), which exchanges, or a film or a skim, which does not; its
   ! free water and that water's energy, which the water network moves over the step, and its
   ! temperature; the enthalpy the throughfall and the shed water brought across the column's
   ! boundary; the heat a film took from the node it lies on; and the pack's ice at the stage's
   ! start, the snow it took, and the ice each layer holds over the step, top down, which the
   ! update's matrix law and the ice-melt export read.
   !---~---
   type :: water_stage_out_t
      logical  :: is_layer    = .false.
      type(ground_store_t) :: free                      ! [kg/m2], [J/m2]
      real(wp) :: free_temp   = t_3ple                  ! [K]
      real(wp) :: inflow_enth = 0.0_wp                  ! [J/m2]
      real(wp) :: film_heat   = 0.0_wp                  ! [J/m2] from the node it lies on, into the film
      real(wp) :: ice_start   = 0.0_wp                  ! [kg/m2]
      real(wp) :: snowfall    = 0.0_wp                  ! [kg/m2]
      real(wp) :: ice_held(N_WATER_MAX) = 0.0_wp        ! [kg/m2]
   end type water_stage_out_t

contains

   !---~---
   !   The pack as the fast step works on it: its layers top down, n of them, the slots from the
   ! bottom up to the highest that holds anything (ground_store_present), at least one, which may
   ! hold nothing (the slot a pack starts in); a slot below that holds nothing is a layer the
   ! stage's settling fuses away.
   !---~---
   pure subroutine pack_of(gs, pack, n)
      type(ground_surface_state_t), intent(in)  :: gs
      type(surface_layer_t),        intent(out) :: pack(N_WATER_MAX)
      integer(ik),                  intent(out) :: n
      integer(ik) :: j
      n = 1_ik
      do j = 1_ik, N_WATER_MAX
         if (ground_store_present(surface_layer_of(gs, WATER_LAYER + j - 1_ik))) n = j
      end do
      do j = 1_ik, n
         pack(j) = surface_layer_of(gs, WATER_LAYER + n - j)
      end do
   end subroutine pack_of

   !--- The pack's n layers, top down, back into their slots, the slots above its top emptied.
   pure subroutine put_pack(gs, pack, n)
      type(ground_surface_state_t), intent(inout) :: gs
      type(surface_layer_t),        intent(in)    :: pack(N_WATER_MAX)
      integer(ik),                  intent(in)    :: n
      integer(ik) :: j
      do j = 1_ik, n
         call put_surface_layer(gs, WATER_LAYER + n - j, pack(j))
      end do
      do j = WATER_LAYER + n, N_SURFACE_LAYER_MAX
         call put_surface_layer(gs, j, surface_layer_t(temp=t_3ple, fliq=0.0_wp))
      end do
   end subroutine put_pack

   !---~---
   !   water_layer_stage -- the pack before a step (docs/science/ground_surface_layers.md §2), its
   ! n layers top down. Its layers settle (pack_compact) and their grains grow (pack_grain_growth)
   ! over the step, at their state as it starts. The step's snowfall is a new top layer, its
   ! grains new snow's (new_snow_radius) and its depth at new snow's density (fresh_snow_density),
   ! its energy the snow's as the canopy let it through (rain_h, snow_h: the precipitation's, and
   ! what the crowns' surface water let go); the throughfall's rain and the water the tissues shed
   ! join the top layer with their enthalpy, and its matrix and grains follow the ice it then holds (follow_ice: rain that
   ! freezes in cold snow fills its pores, as refrozen grains). The layers
   ! settle into their layering (pack_settle), and each one's liquid beyond what its ice holds
   ! passes down to the layer below (pack_percolate). From min_depth deep the pack is a layer, its
   ! free water the liquid beyond what its bottom layer's ice holds; thinner it is one film, whose
   ! liquid is all free and which comes to the temperature of the node it lies on by a matched
   ! heat move (film_heat, from that node): the top porous layer (below, with its dry heat
   ! capacity, depth and freezing curve) and the film reach one temperature together
   ! (film_on_porous_layer), since a thin litter holds too little heat to melt a dusting alone;
   ! the top soil layer, whose heat capacity a film is far below, gives it its temperature and
   ! phase (t_below, fliq_below). The free water is set apart with its energy at the bottom
   ! layer's temperature (free, free_temp): it is what the water network moves over the step. The
   ! rest is held. A bottom layer all liquid sets all it holds apart, as does one the water
   ! network left a round-off short of empty. A layer (is_layer), the two together, a pond's
   ! water as a snowpack's, exchange with the canopy air over the pack's cover
   ! (ground_surface_exchange); a film does not.
   !---~---
   pure subroutine water_layer_stage(rainfall, snowfall, rain_h, snow_h, t_air, wind, shed, shed_enth, dt,       &
                                     params, tables, min_depth, t_below, fliq_below, below_depth, pack, n, st, &
                                     below, below_dry_cap, below_curve)
      real(wp),                  intent(in)    :: rainfall, snowfall   ! [kg/m2/s] the throughfall's rain and snow
      real(wp),                  intent(in)    :: rain_h, snow_h       ! [J/kg] their specific enthalpies
      real(wp),                  intent(in)    :: t_air                ! [K] the air temperature new snow forms at
      real(wp),                  intent(in)    :: wind                 ! [m/s] the wind at the canopy-air top
      real(wp),                  intent(in)    :: shed, shed_enth      ! [kg/m2/s], [W/m2] water the tissues shed
      real(wp),                  intent(in)    :: dt                   ! [s]
      type(water_material_t),    intent(in)    :: params
      type(snow_tables_t),       intent(in)    :: tables
      real(wp),                  intent(in)    :: min_depth            ! [m] the depth from which it is a layer
      real(wp),                  intent(in)    :: t_below, fliq_below  ! [K], [-] the node it lies on,
      real(wp),                  intent(in)    :: below_depth          ! [m] the litter or the top soil layer
      type(surface_layer_t),     intent(inout) :: pack(N_WATER_MAX)    ! its layers top down in; what they hold out
      integer(ik),               intent(inout) :: n                    ! how many (at least one)
      type(water_stage_out_t),   intent(out)   :: st
      type(ground_store_t), optional, intent(in) :: below              ! a porous layer it lies on: its water and energy
      real(wp),             optional, intent(in) :: below_dry_cap      ! [J/m2/K] that layer's dry heat capacity
      type(soil_layer_curve_t), optional, intent(in) :: below_curve    ! its freezing curve
      type(surface_layer_t) :: work(N_WATER_MAX + 2_ik)   ! the pack, room for a new layer and a split before its cap
      real(wp)    :: ice, ice_top, fl, t_film, e_film, holding, free, depth, snow_enth, rain_enth
      integer(ik) :: j
      st = water_stage_out_t()
      work(1:n) = pack(1:n)
      call set_water_layer_temp(work(1:n))
      do j = 1_ik, n
         st%ice_start = st%ice_start + water_layer_ice(work(j))
      end do
      !---~---
      !   A layer a sublimating pack left with a round-off of its water holds an energy that is
      ! round-off too, and its temperature, energy over water, is meaningless: the laws below
      ! must not read it. Such a layer is no layer: it fuses into its neighbour with its energy
      ! (pack_fuse_pair), and a lone one takes no part in the compaction or the grains' growth;
      ! the film path below hands its energy to the node it lies on. Every other layer goes
      ! through in the order it always does.
      !---~---
      call fuse_negligible_layers(work, n, params, min_depth)
      if (.not. (n == 1_ik .and. layer_negligible(work(1), min_depth))) then
         call pack_compact(work, n, params, wind, dt)
         call pack_grain_growth(work, n, params, tables, t_below, below_depth, dt)
      end if
      st%snowfall    = max(0.0_wp, snowfall) * dt
      snow_enth      = max(0.0_wp, snowfall) * snow_h * dt
      rain_enth      = (max(0.0_wp, rainfall) * rain_h + shed_enth) * dt
      st%inflow_enth = snow_enth + rain_enth
      !--- The snowfall: a new top layer.
      if (st%snowfall > 0.0_wp) then
         work(2:n + 1_ik) = work(1:n)
         n = n + 1_ik
         work(1) = surface_layer_t(water=st%snowfall, energy=snow_enth,                                         &
                                   depth=st%snowfall / fresh_snow_density(t_air, wind, params),               &
                                   grain=new_snow_radius(t_air, params%new_snow_radius_cold,                    &
                                                         params%new_snow_radius_warm, params%new_snow_radius_temp_cold))
         call set_water_layer_temp(work(1))
      end if
      !--- The rain and the shed water: into the top layer.
      ice_top        = water_layer_ice(work(1))
      work(1)%water  = work(1)%water + (max(0.0_wp, rainfall) + shed) * dt
      work(1)%energy = work(1)%energy + rain_enth
      call set_water_layer_temp(work(1))
      call follow_ice(work(1), ice_top, params)
      call pack_settle(work, n, params, min_depth)
      call pack_percolate(work, n, params, min_depth)
      depth = 0.0_wp
      do j = 1_ik, n
         depth = depth + surface_layer_total_depth(work(j)%depth, water_layer_ice(work(j)), work(j)%fliq * work(j)%water)
      end do
      st%is_layer = depth >= min_depth
      holding = params%liquid_holding_frac
      if (.not. st%is_layer) then
         do while (n > 1_ik)
            call pack_fuse_pair(work, n, 1_ik, params)
         end do
         ice = water_layer_ice(work(1))
         if (present(below)) then
            !--- A film on a porous layer: the two at one temperature, the layer on its freezing curve.
            call film_on_porous_layer(below%energy + work(1)%energy, work(1)%water, below%water, below_dry_cap,     &
                                      below_depth, below_curve, t_film, fl, e_film)
         else
            !--- A film on the soil: its temperature, and its phase there; at the triple point, its share of liquid.
            t_film = t_below
            fl = merge(1.0_wp, 0.0_wp, t_below > t_3ple)
            if (t_below == t_3ple) fl = fliq_below
         end if
         if (.not. present(below)) e_film = work(1)%water * water_specific_energy(t_film, fl)
         st%film_heat   = e_film - work(1)%energy
         work(1)%energy = e_film
         call set_water_layer_temp(work(1))
         call follow_ice(work(1), ice, params)
         holding = 0.0_wp
      end if
      associate (bottom => work(n))
         st%free_temp = bottom%temp
         if (bottom%fliq >= 1.0_wp .or. bottom%water <= 0.0_wp) then
            call store_move(bottom, st%free, bottom%water, bottom%energy)
         else
            free = water_layer_free_water(bottom%water, bottom%fliq, holding)
            if (free > 0.0_wp) call store_move(bottom, st%free, free, free * internal_energy_liquid(bottom%temp))
         end if
      end associate
      !--- What each layer holds over the step: read off it once the free water has left.
      call set_water_layer_temp(work(1:n))
      st%ice_held(1:n) = water_layer_ice(work(1:n))
      pack(1:n) = work(1:n)
      pack(n + 1_ik:) = surface_layer_t(temp=t_3ple, fliq=0.0_wp)
   end subroutine water_layer_stage

   !---~---
   !   pack_settle -- the pack's n layers, top down, settle into their layering
   ! (docs/science/ground_surface_layers.md §2): each layer k but the deepest has a target
   ! thickness, the difference between its bottom in layer_bottoms and the one above (the top
   ! layer's its bottom), and the pack holds at most one layer more than layer_bottoms lists. Each
   ! round applies three rules in turn:
   !   1. the top layer thicker than split_ratio times its target splits in place: it keeps its
   !      target, and the rest, alike in all but amount, becomes a layer below it;
   !   2. a pack of more layers than it may hold fuses the adjacent pair whose grains are nearest
   !      in radius (the topmost of equals), among the pairs whose sum is within the upper one's
   !      split point: the deepest pair always is, the deepest layer bounded by none;
   !   3. where neither of those applied, the top layer thinner than its least fuses with its
   !      neighbour of nearer grain radius (the one above of equals): the top layer's least is
   !      min_depth, a lower one's merge_ratio times the target of the layer above.
   ! Snow that falls as a layer of its own thus stays the pack's top, its own grains, until it is
   ! too thin or the pack too full, and a step's snowfall on a storm's joins it, their grains
   ! alike. The rounds end when no rule applies: in a few (no more than 6 in 300 simulated
   ! winters), SETTLE_ROUNDS_MAX bounding a cycle the rules are not known to have.
   !---~---
   pure subroutine pack_settle(pack, n, params, min_depth)
      type(surface_layer_t),  intent(inout) :: pack(:)     ! at least one more than the layers it may hold
      integer(ik),            intent(inout) :: n
      type(water_material_t), intent(in)    :: params
      real(wp),               intent(in)    :: min_depth   ! [m]
      integer(ik), parameter :: SETTLE_ROUNDS_MAX = 4_ik * N_WATER_MAX
      real(wp)    :: thick(size(pack)), best
      integer(ik) :: round, j, k, n_max
      logical     :: changed
      n_max = params%n_layer_bottoms + 1_ik
      do round = 1_ik, SETTLE_ROUNDS_MAX
         changed = .false.
         thick(1:n) = layer_thickness(pack(1:n))
         !--- 1. The top layer over its split point splits in place.
         do j = 1_ik, min(n, params%n_layer_bottoms)
            if (thick(j) > params%split_ratio * target_thickness(params, j)) then
               call pack_split(pack, n, j, target_thickness(params, j) / thick(j))
               changed = .true.
               exit
            end if
         end do
         !--- 2. Too many layers: the pair nearest in grain radius that fits fuses.
         do while (n > n_max)
            thick(1:n) = layer_thickness(pack(1:n))
            k = 0_ik
            best = huge(1.0_wp)
            do j = 1_ik, n - 1_ik
               if (j <= params%n_layer_bottoms) then
                  if (thick(j) + thick(j + 1_ik) > params%split_ratio * target_thickness(params, j)) cycle
               end if
               if (abs(pack(j)%grain - pack(j + 1_ik)%grain) < best) then
                  best = abs(pack(j)%grain - pack(j + 1_ik)%grain)
                  k = j
               end if
            end do
            call pack_fuse_pair(pack, n, k, params)
            changed = .true.
         end do
         !--- 3. Else the top layer thinner than its least fuses with its nearer neighbour.
         if (.not. changed) then
            thick(1:n) = layer_thickness(pack(1:n))
            do j = 1_ik, n
               if (n == 1_ik) exit
               if (.not. (thick(j) < least_thickness(params, j, min_depth))) cycle
               k = j - 1_ik
               if (j == 1_ik) then
                  k = 1_ik
               else if (j < n) then
                  if (abs(pack(j + 1_ik)%grain - pack(j)%grain) < abs(pack(j - 1_ik)%grain - pack(j)%grain)) k = j
               end if
               call pack_fuse_pair(pack, n, k, params)
               changed = .true.
               exit
            end do
         end if
         if (.not. changed) exit
      end do
   end subroutine pack_settle

   !---~---
   !   Whether a layer is thinner than a billionth of the least a layer may be (min_depth): the
   ! round-off a sublimating pack leaves of its water, as the water of a thinner dusting that is
   ! still there is many orders above it.
   !---~---
   elemental logical function layer_negligible(layer, min_depth) result(negligible)
      type(surface_layer_t), intent(in) :: layer
      real(wp),              intent(in) :: min_depth   ! [m]
      !--- [-] of min_depth. A numerical choice with no source: far above round-off, far below any layer that is still there.
      real(wp), parameter :: NEGLIGIBLE_SHARE = 1.0e-9_wp
      negligible = layer_thickness(layer) < NEGLIGIBLE_SHARE * min_depth
   end function layer_negligible

   !--- Each layer of a pack of more than one that layer_negligible names fuses into its neighbour, the one below for the top.
   pure subroutine fuse_negligible_layers(pack, n, params, min_depth)
      type(surface_layer_t),  intent(inout) :: pack(:)
      integer(ik),            intent(inout) :: n
      type(water_material_t), intent(in)    :: params
      real(wp),               intent(in)    :: min_depth   ! [m]
      integer(ik) :: j
      j = 1_ik
      do while (j <= n .and. n > 1_ik)
         if (layer_negligible(pack(j), min_depth)) then
            call pack_fuse_pair(pack, n, max(j - 1_ik, 1_ik), params)
            j = max(j - 1_ik, 1_ik)
         else
            j = j + 1_ik
         end if
      end do
   end subroutine fuse_negligible_layers

   !--- [m] A water layer's thickness: its matrix's, or its water's volume where that is more (surface_layer_total_depth).
   elemental real(wp) function layer_thickness(layer) result(thick)
      type(surface_layer_t), intent(in) :: layer
      thick = surface_layer_total_depth(layer%depth, water_layer_ice(layer), layer%fliq * layer%water)
   end function layer_thickness

   !--- [m] Layer j's target thickness from the top (pack_settle): its bottom less the one above.
   pure real(wp) function target_thickness(params, j) result(t)
      type(water_material_t), intent(in) :: params
      integer(ik),            intent(in) :: j   ! at most n_layer_bottoms
      t = params%layer_bottoms(j)
      if (j > 1_ik) t = t - params%layer_bottoms(j - 1_ik)
   end function target_thickness

   !--- [m] The least thickness of layer j from the top (pack_settle): min_depth for the top, else merge_ratio of the target above.
   pure real(wp) function least_thickness(params, j, min_depth) result(t)
      type(water_material_t), intent(in) :: params
      integer(ik),            intent(in) :: j
      real(wp),               intent(in) :: min_depth
      t = min_depth
      if (j > 1_ik) t = params%merge_ratio * target_thickness(params, min(j - 1_ik, params%n_layer_bottoms))
   end function least_thickness

   !---~---
   !   Layer j of the pack's n splits in place: it keeps the share keep of each amount it holds,
   ! its water, energy and matrix depth, and the rest, at its temperature, phase and grains,
   ! becomes a layer just below it.
   !---~---
   pure subroutine pack_split(pack, n, j, keep)
      type(surface_layer_t), intent(inout) :: pack(:)
      integer(ik),           intent(inout) :: n
      integer(ik),           intent(in)    :: j
      real(wp),              intent(in)    :: keep   ! [-] in (0, 1)
      type(surface_layer_t) :: rest
      rest        = pack(j)
      rest%water  = (1.0_wp - keep) * pack(j)%water
      rest%energy = (1.0_wp - keep) * pack(j)%energy
      rest%depth  = (1.0_wp - keep) * pack(j)%depth
      pack(j)%water  = pack(j)%water  - rest%water
      pack(j)%energy = pack(j)%energy - rest%energy
      pack(j)%depth  = pack(j)%depth  - rest%depth
      pack(j + 2_ik:n + 1_ik) = pack(j + 1_ik:n)
      pack(j + 1_ik) = rest
      n = n + 1_ik
   end subroutine pack_split

   !---~---
   !   Layers k and k + 1 of the pack's n fuse into layer k (store_move): their water and energy
   ! together, their matrix depths added and their grains mixed by their ice (grain_radius_mix);
   ! where the mix melts or freezes some of their ice, its matrix and grains follow (follow_ice).
   !---~---
   pure subroutine pack_fuse_pair(pack, n, k, params)
      type(surface_layer_t),  intent(inout) :: pack(:)
      integer(ik),            intent(inout) :: n
      integer(ik),            intent(in)    :: k
      type(water_material_t), intent(in)    :: params
      real(wp) :: ice_upper, ice_lower
      ice_upper = water_layer_ice(pack(k))
      ice_lower = water_layer_ice(pack(k + 1_ik))
      pack(k)%grain = grain_radius_mix(ice_upper, pack(k)%grain, ice_lower, pack(k + 1_ik)%grain)
      call store_move(pack(k + 1_ik), pack(k), pack(k + 1_ik)%water, pack(k + 1_ik)%energy)
      pack(k)%depth = pack(k)%depth + pack(k + 1_ik)%depth
      pack(k + 1_ik:n - 1_ik) = pack(k + 2_ik:n)
      pack(n) = surface_layer_t(temp=t_3ple, fliq=0.0_wp)
      n = n - 1_ik
      call set_water_layer_temp(pack(k))
      call follow_ice(pack(k), ice_upper + ice_lower, params)
   end subroutine pack_fuse_pair

   !---~---
   !   A water layer whose ice went from ice_old [kg/m2] to the ice it now holds: its matrix
   ! follows it (matrix_depth_update), and the ice that formed in it has refrozen grains
   ! (refrozen_grain_radius), as wherever a water layer's water freezes.
   !---~---
   elemental subroutine follow_ice(layer, ice_old, params)
      type(surface_layer_t),  intent(inout) :: layer
      real(wp),               intent(in)    :: ice_old   ! [kg/m2]
      type(water_material_t), intent(in)    :: params
      real(wp) :: ice
      ice = water_layer_ice(layer)
      layer%grain = refrozen_grain_radius(layer%grain, ice_old, ice, params%refrozen_radius)
      layer%depth = matrix_depth_update(layer%depth, ice_old, ice)
   end subroutine follow_ice

   !---~---
   !   Each of the pack's layers, top down, passes the liquid beyond what its ice holds
   ! (liquid_holding_frac) to the layer below, at its own temperature (store_move): in a colder
   ! layer it freezes, warming it, and that layer's matrix takes the ice it gains, as refrozen
   ! grains (follow_ice). A layer its liquid leaves thinner than its least (pack_settle; a top
   ! of rain or melt, all or nearly all liquid) is no longer a layer: what is left of it joins the
   ! layer its liquid went to (pack_fuse_pair). The bottom layer's liquid beyond what its ice
   ! holds is the free water (water_layer_stage).
   !---~---
   pure subroutine pack_percolate(pack, n, params, min_depth)
      type(surface_layer_t),  intent(inout) :: pack(:)
      integer(ik),            intent(inout) :: n
      type(water_material_t), intent(in)    :: params
      real(wp),               intent(in)    :: min_depth   ! [m]
      real(wp)    :: free, ice_below
      integer(ik) :: j
      j = 1_ik
      do while (j < n)
         free = water_layer_free_water(pack(j)%water, pack(j)%fliq, params%liquid_holding_frac)
         if (free > 0.0_wp) then
            ice_below = water_layer_ice(pack(j + 1_ik))
            call store_move(pack(j), pack(j + 1_ik), free, free * internal_energy_liquid(pack(j)%temp))
            call set_water_layer_temp(pack(j))
            call set_water_layer_temp(pack(j + 1_ik))
            call follow_ice(pack(j + 1_ik), ice_below, params)
            if (layer_thickness(pack(j)) < least_thickness(params, j, min_depth)) then
               call pack_fuse_pair(pack, n, j, params)   ! layer j is now the one below, which passes its own on
               cycle
            end if
         end if
         j = j + 1_ik
      end do
   end subroutine pack_percolate

   !---~---
   !   The water layer as it lies exposed at the stage: what it holds over the step and its free
   ! water together, at their energy, its temperature and liquid fraction read off it, over its
   ! ice matrix: the store whose cover, optics and conductance the ground's radiation and its
   ! stack read.
   !---~---
   pure function water_layer_exposed(held, free) result(layer)
      type(surface_layer_t),     intent(in) :: held
      type(ground_store_t),      intent(in) :: free
      type(surface_layer_t) :: layer
      layer        = held
      layer%water  = held%water + free%water
      layer%energy = held%energy + free%energy
      call set_water_layer_temp(layer)
   end function water_layer_exposed

   !---~---
   !   [-] The pack's cover over a step: Niu & Yang (2007)'s, over the depth and the bulk density
   ! of what its n layers, top down, and its free water hold over the step (water_layer_cover),
   ! each layer as it lies exposed (water_layer_exposed); none for a film, which does not exchange.
   !---~---
   pure real(wp) function water_layer_cover_of(pack, n, free, is_layer, params, ground_rough) result(cover)
      type(surface_layer_t),     intent(in) :: pack(N_WATER_MAX)
      integer(ik),               intent(in) :: n
      type(ground_store_t),      intent(in) :: free
      logical,                   intent(in) :: is_layer
      type(water_material_t),    intent(in) :: params
      real(wp),                  intent(in) :: ground_rough   ! [m] the ground's roughness ([aerodynamics].soil_rough)
      type(surface_layer_t) :: layer
      real(wp)    :: depth, water
      integer(ik) :: j
      cover = 0.0_wp
      depth = 0.0_wp
      water = 0.0_wp
      do j = 1_ik, n
         layer = pack(j)
         if (j == n) layer = water_layer_exposed(pack(j), free)
         depth = depth + surface_layer_total_depth(layer%depth, water_layer_ice(layer), layer%fliq * layer%water)
         water = water + layer%water
      end do
      if (.not. (is_layer .and. depth > 0.0_wp)) return
      cover = water_layer_cover(depth, water_layer_bulk_density(water, depth), params%cover_scale_factor,          &
                                params%cover_density_exponent, params%cover_density_ref, ground_rough)
   end function water_layer_cover_of

   !---~---
   !   water_layer_commit -- the water layer after a step: what it held over the step and its free
   ! water back take its exchange with the canopy air (the energy in, the vapour out, and the heat
   ! the free water's flows carried, all in energy_in) and lose the water the network's flows took
   ! from the free water, with the heat energy_in already holds; then the condensate joins with
   ! the enthalpy the canopy air gave up for it, its matrix and grains follow its ice (follow_ice
   ! from ice_held, the ice it held over the step: ice that melted or sublimated takes its share of
   ! the matrix, ice that formed fills its pores as refrozen grains), and its temperature and
   ! liquid fraction are read off its energy.
   !---~---
   pure subroutine water_layer_commit(layer, energy_in, vapour_out, free, free_end, condensate, ice_held, params)
      type(surface_layer_t),     intent(inout) :: layer
      real(wp),                  intent(in)    :: energy_in, vapour_out   ! [J/m2] in, [kg/m2] out
      type(ground_store_t),      intent(in)    :: free                    ! the free water set apart at the stage
      real(wp),                  intent(in)    :: free_end                ! [kg/m2] the free water at the step's end
      type(ground_store_t),      intent(in)    :: condensate              ! dew and fog, and their enthalpy
      real(wp),                  intent(in)    :: ice_held                ! [kg/m2]
      type(water_material_t),    intent(in)    :: params
      type(ground_store_t) :: giver
      giver = free
      call store_move(giver, layer, giver%water, giver%energy)
      !---~---
      !   The vapour and the water the network took from the free water leave the layer together. The
      ! network can leave an empty pond a round-off past empty, which is no water.
      !---~---
      call commit_surface_layer_exchange(layer, energy_in,                                                   &
                                         vapour_out + (free%water - max(free_end, 0.0_wp)))   ! clamp-ok: round-off
      giver = condensate
      call store_move(giver, layer, giver%water, giver%energy)
      call set_water_layer_temp(layer)
      call follow_ice(layer, ice_held, params)
   end subroutine water_layer_commit

   !---~---
   !   A surface layer takes its exchange over a fast step, as a tissue takes its energy
   ! (commit_tissue_energy): the energy it gained [J/m2], the heat of the water that passed
   ! through it included, and the vapour it gave the canopy air [kg/m2] (deposition, negative,
   ! adds to it). A layer that gave more vapour than it held beyond round-off stops the run;
   ! within round-off it is left with none.
   !---~---
   pure subroutine commit_surface_layer_exchange(layer, energy_in, vapour_out)
      type(surface_layer_t), intent(inout) :: layer
      real(wp),              intent(in)    :: energy_in, vapour_out
      if (.not. (layer%water - vapour_out >= 0.0_wp                                                            &
                 .or. within_roundoff(layer%water - vapour_out, layer%water + abs(vapour_out))))                &
         error stop 'commit_surface_layer_exchange: a layer gave the canopy air more vapour than it held'
      layer%energy = layer%energy + energy_in
      layer%water  = max(0.0_wp, layer%water - vapour_out)   ! clamp-ok: round-off (asserted)
   end subroutine commit_surface_layer_exchange

end module ed_water_layer
