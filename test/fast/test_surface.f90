! SPDX-License-Identifier: Apache-2.0
!---~---
!   test_surface -- the ground's surface and its water layer (ed_surface;
! docs/science/ground_surface_layers.md). The layer steps as the integrator steps it: its stage
! (water_layer_stage: what falls joins it and its free water leaves it), the ground surface's
! exchange at its state (ground_surface_exchange), then it takes the step's amounts
! (water_layer_commit); its energy ledger is what the surroundings give up by the ground
! surface's balance.
!   1. COVER (water_layer_cover_of): 0 without snow or for a film, monotone in [0, 1], and
!      Niu & Yang (2007)'s fraction for 1 cm of snow.
!   2. ACCUMULATION: a cold snap's pack grows below t_3ple, all ice; its mass and energy
!      close against what fell, what it exchanged and what drained.
!   3. MELT: the pack pins at t_3ple, its liquid rises and drains as free water, and it
!      melts out; both ledgers close through the plateau.
!   4. ISOTHERMAL: a pack at the temperature of its surroundings, under canopy air
!      saturated over ice, stays as it is with no heat into the soil; under canopy air
!      saturated over liquid it gains mass.
!   5. RAIN ON SNOW (water_layer_stage): warm rain on a cold pack adds its mass and exactly
!      its enthalpy, and no depth.
!   6. STIFF COUPLING: a thin pack under an open patch's bare-ground conductance relaxes
!      toward its balance without overshooting it, over a step and a day of steps; both
!      ledgers close.
!   7. GROUND SURFACES (ground_exposed_shares, ground_optics_mix, surface_shortwave): a patchy
!      pack over partial litter over the soil, each exposed over its random-overlap share; each
!      absorbs at its own optics, and weighted by their shares they sum to what the mixed ground
!      absorbs; a single exposed surface is the ground exactly.
!   8. BARE GROUND (ground_surface_fluxes): no sensible flux without a temperature
!      difference and no latent flux without evaporation; warm ground heats the canopy
!      air, in proportion to the difference and at the canopy air's specific heat; the
!      ground surface's exchange takes that specific heat from its surroundings.
!   9. THE STAGE (water_layer_stage): light snowfall on frozen ground gathers as a film at the
!      ground's temperature until it is a layer; a dusting on warm ground melts, the ground
!      paying, and drains; a pond with a round-off share of ice is free water and covers nothing,
!      and holds neither ice nor an ice matrix over the step; a cold pack freezes a pond within
!      its pores; a warm pond is all free water.
!  10. THE LITTER (its helpers in ed_patch_state_vars, and surface_node_balance): a layer holds
!      its theta_sat over its depth, and passes what it holds beyond to the water layer at its
!      temperature, to a cold pack as ice in its pores, whose stage then frees no water and keeps
!      its matrix; its temperature from its energy, frozen or not; heat crosses a layer's dried
!      top at its dry conductivity, in series with its wet part. Its curve is its material's at
!      its depth (near what drained litter holds at -10 kPa), whether frozen or empty. Its
!      balance closes on its energy, a thin layer of little heat capacity relaxes over an hour
!      without passing its surroundings, a dry layer does not evaporate, and a wet one gives no
!      more than it holds; held at a given rate of either sign it gives that rate, and
!      takes its root; the soil takes what it conducts down, less the soil's own evaporation's
!      latent heat, and with a pack on it the ground's energy closes on what the pack and the
!      layer keep; under a pack that covers nine tenths of it or all of it, the layer held at the
!      network's evaporation gives that rate, and the ground's energy closes.
!  11. INSULATION: a deep pack colder than the soil, in balance with the air, passes the soil
!      the heat its whole depth and the top soil node conduct in series, since its one
!      temperature is its surface's; twice as deep, it passes less.
!  12. THE STACK (surface_stack_balance): a thin melting pack over a thin litter over warm soil,
!      solved together: what the nodes take is what they absorb less what they give the air and
!      the soil; Newton's root is the Gauss-Seidel sweeps' root; a single node's is its own
!      closed form's.
!  13. THE FREEZING ONSET: a saturated 3.4 mm litter just above the triple point, evaporating at
!      the network's rate, between a thin wet pack over a ninth of the ground and the soil, under
!      canopy air swept across the temperature at which the litter's own ends at the triple point:
!      the ground's latent and sensible heat change continuously, with no jump of the litter's
!      vapour times the latent heat of fusion (3.2 W/m2). The canopy air's balance over such a
!      jump has no root (a tundra's late-summer snowfall on wet litter).
!  14. WHOLE SUBLIMATION: a pack too thin for the step's sublimation gives the canopy air all its
!      water, keeps none of its energy, and its energy change is what its surroundings gave.
!  15. A LAYER'S EXCHANGE (commit_surface_layer_exchange): a layer takes the step's energy and
!      gives its vapour, deposition adds to it, and asked a round-off more than it holds it is
!      left with none.
!  16. PARTIAL LITTER (porous_layer_cover, ground_exposed_shares): over half a litter cover the
!      litter and the bare soil exchange over their shares and the ground's energy closes; a trace
!      of litter at its cover by mass leaves the ground's exchange the bare soil's.
!  17. THE LAYERING (water_layer_stage's settling): a 1 m layer from an older file splits into
!      CLM5's layering, 0.02, 0.05, 0.11, 0.23 m and the rest, each at its grains; snowfall on a
!      pack is a new top layer at new snow's grains, the old top splitting below it at its new
!      place's target; a dusting too thin to stand alone joins the top layer, the grains mixed by
!      their surface; a top layer of liquid alone passes it all down and is gone, what freezes
!      below at refrozen grains; with no bottoms listed the pack is one layer, snowfall joining
!      it; every stage keeps the water and energy.
!  18. THE PACK IN LAYERS (the shipped layering, [ground_surface_layer] layer_bottoms): the pack tests
!      of items 1-5 and 11 run on a pack of one layer and on the layers the stage settles it into;
!      the cover reads the total depth; steady conduction through a layered pack is the temperature
!      difference over the series sum of its layers' resistances; each layer takes what its upper
!      neighbour conducts to it; the water the network moves through the pack, up or down, and a
!      runoff, close the pack's water and energy; and the stage's splits and fuses keep the pack's
!      water, energy and matrix depth.
! The energy datum the pack is held in is test_therm_lib's.
!---~---
program test_surface
   use ed_test_assert,        only : check, check_true, test_report
   use ed_kinds,              only : wp, ik
   use ed_constants,          only : t_3ple, stefan_boltzmann, cp_organic, cp_ice, latent_heat_fusion
   use ed_numerics,           only : supply_limit
   use ed_therm_lib,          only : temp_to_internal_energy, internal_energy_to_temp, internal_energy_ice,      &
                                     internal_energy_liquid, sat_specific_humidity, moist_air_heat_capacity,     &
                                     enthalpy_vapor, sat_specific_humidity_temp_deriv
   use ed_patch_state_vars,   only : ground_store_t, surface_layer_t, ground_surface_state_t, &
                                     ground_store_present, surface_layer_curve, set_surface_layer_temps, &
                                     set_surface_layer_depth, spill_surface_layer_water, surface_layer_of, &
                                     put_surface_layer, surface_layer_energy_at, set_water_layer_temp, &
                                     water_layer_ice
   use ed_ground_surface_lib, only : water_layer_bulk_density, porous_layer_capacity, porous_layer_resistance,  &
                                     porous_layer_temp, porous_layer_cover, new_snow_radius, grain_radius_mix,  &
                                     snow_matrix_conductivity, refrozen_grain_radius
   use ed_ground_surface_params, only : ground_surface_layer_params_t, water_material_t, LITTER_LAYER, WATER_LAYER, &
                                        N_POROUS, N_WATER_MAX, snow_tables_t
   use ed_soil_hydr_lib,      only : soil_layer_curve_t, soil_head_to_theta
   use ed_surface,            only : surface_env_t, porous_node_env_t, surface_node_t, node_flux_t, &
                                     surface_node_balance, surface_stack_balance, ground_surface_exchange, &
                                     store_exchange_t, N_SURFACE_STORE, ground_surface_fluxes, &
                                     conductance_in_series
   use ed_ground_optics,      only : ground_exposed_shares, ground_optics_mix, surface_shortwave, &
                                     snow_albedos
   use ed_water_layer,        only : water_stage_out_t, water_layer_stage, water_layer_commit, &
                                     commit_surface_layer_exchange, water_layer_cover_of, &
                                     water_layer_exposed
   use ed_snow_physics,       only : fresh_snow_density
   use ed_snow_tables,        only : load_snow_tables
   implicit none

   real(wp), parameter :: MIN_DEPTH = 1.0e-4_wp   ! [m] the shipped [ground_surface_layer].min_depth
   real(wp), parameter :: RHO_PACK  = 250.0_wp    ! [kg/m3] the tests' packs' density, a settled pack's
   real(wp), parameter :: NODE_DEPTH  = 0.1_wp    ! [m] the node a pack lies on, its depth
   type(snow_tables_t) :: tables   ! the snow's tables, from ED-MORE's own files
   type(snow_tables_t) :: held     ! the same with dry grains not growing (still)

   call load_snow_tables(water_material_t(), tables)
   held = tables
   held%growth_rate0 = 0.0_wp
   call test_snow_cover()
   call test_accumulate()
   call test_melt_event()
   call test_isothermal()
   call test_rain_on_snow()
   call test_layer_conduction()
   call test_water_flow_through_pack()
   call test_stiff_coupling()
   call test_tile_radiation()
   call test_ground_balance()
   call test_water_layer_stage()
   call test_porous_layers()
   call test_porous_balance()
   call test_insulation()
   call test_stack()
   call test_stack_water()
   call test_freezing_onset()
   call test_whole_sublimation()
   call test_vapour_supply_limit()
   call test_layer_exchange()
   call test_partial_litter()
   call test_pack_layering()
   call test_roundoff_layer()
   call test_pack_split_fuse()

   call test_report('test_surface')

contains

   !---~---
   !   water_layer_stage on a pack of n layers, held still (still) in calm air, which goes in and
   ! comes back out as the stage leaves it: its layers settled into the shipped layering, top down.
   !---~---
   subroutine stage_pack(rainfall, snowfall, t_air, shed, shed_enth, dt, p, min_depth, t_below, fliq_below, pack, n, st, &
                         below, below_dry_cap, below_depth, below_curve)
      real(wp),                  intent(in)    :: rainfall, snowfall, t_air, shed, shed_enth, dt
      type(water_material_t),    intent(in)    :: p
      real(wp),                  intent(in)    :: min_depth, t_below, fliq_below
      type(surface_layer_t),     intent(inout) :: pack(N_WATER_MAX)
      integer(ik),               intent(inout) :: n
      type(water_stage_out_t),   intent(out)   :: st
      type(ground_store_t), optional, intent(in) :: below
      real(wp),             optional, intent(in) :: below_dry_cap, below_depth
      type(soil_layer_curve_t), optional, intent(in) :: below_curve
      real(wp)    :: depth_below
      depth_below = NODE_DEPTH
      if (present(below_depth)) depth_below = below_depth
      call water_layer_stage(rainfall, snowfall, internal_energy_liquid(t_air), internal_energy_ice(min(t_3ple, t_air)), &
                             t_air, 0.0_wp, shed, shed_enth, dt, still(p), held, min_depth, t_below, fliq_below,         &
                             depth_below, pack, n, st, below, below_dry_cap, below_curve)
   end subroutine stage_pack

   !--- The pack's layers summed into one: their water, energy and matrix depth, and the temperature those give.
   function pack_total(pack, n) result(layer)
      type(surface_layer_t), intent(in) :: pack(N_WATER_MAX)
      integer(ik),           intent(in) :: n
      type(surface_layer_t) :: layer
      layer = pack(1)
      layer%water  = sum(pack(1:n)%water)
      layer%energy = sum(pack(1:n)%energy)
      layer%depth  = sum(pack(1:n)%depth)
      call set_water_layer_temp(layer)
   end function pack_total

   !---~---
   !   water_layer_stage on a pack of one layer: stage_pack's, the layers it settles into summed back
   ! into one (their water, energy and matrix depth, and the ice each holds over the step), at the
   ! top layer's grains.
   !---~---
   subroutine stage_one(rainfall, snowfall, t_air, shed, shed_enth, dt, p, min_depth, t_below, fliq_below, layer, st, &
                        below, below_dry_cap, below_depth, below_curve)
      real(wp),                  intent(in)    :: rainfall, snowfall, t_air, shed, shed_enth, dt
      type(water_material_t),    intent(in)    :: p
      real(wp),                  intent(in)    :: min_depth, t_below, fliq_below
      type(surface_layer_t),     intent(inout) :: layer
      type(water_stage_out_t),   intent(out)   :: st
      type(ground_store_t), optional, intent(in) :: below
      real(wp),             optional, intent(in) :: below_dry_cap, below_depth
      type(soil_layer_curve_t), optional, intent(in) :: below_curve
      type(surface_layer_t) :: pack(N_WATER_MAX)
      integer(ik) :: n
      pack(1) = layer
      n = 1_ik
      call stage_pack(rainfall, snowfall, t_air, shed, shed_enth, dt, p, min_depth, t_below, fliq_below, pack, n, st, &
                      below, below_dry_cap, below_depth, below_curve)
      layer = pack_total(pack, n)
      st%ice_held(1) = sum(st%ice_held(1:n))
      st%ice_held(2:) = 0.0_wp
   end subroutine stage_one

   !--- [-] water_layer_cover_of for a pack of one layer, its free water already in it.
   real(wp) function cover_one(layer, is_layer, p, ground_rough) result(cover)
      type(surface_layer_t),  intent(in) :: layer
      logical,                intent(in) :: is_layer
      type(water_material_t), intent(in) :: p
      real(wp),               intent(in) :: ground_rough
      type(surface_layer_t) :: pack(N_WATER_MAX)
      pack(1) = layer
      cover = water_layer_cover_of(pack, 1_ik, ground_store_t(), is_layer, p, ground_rough)
   end function cover_one

   !--- Cold-night forcing (accumulation): no SW, net LW loss, cold dry CAS, warmer soil below.
   subroutine cold_env(env)
      type(surface_env_t), intent(out) :: env
      env%sw_surface(WATER_LAYER)     = 0.0_wp
      env%lw_down     = stefan_boltzmann * 265.0_wp ** 4 - 40.0_wp
      env%can_temp    = 265.0_wp
      env%can_shv     = 1.0e-3_wp
      env%ggnet       = 0.01_wp
      env%rho_air     = 1.3_wp
      env%press       = 101325.0_wp
      env%t_soil_top  = 273.0_wp
      env%r_soil_top  = 0.05_wp / 1.5_wp
   end subroutine cold_env

   !--- A pack of swe [kg/m2], all ice at temp, at RHO_PACK.
   function cold_pack(swe, temp, p) result(snow)
      real(wp),            intent(in) :: swe, temp   ! [kg/m2], [K]
      type(water_material_t), intent(in) :: p
      type(surface_layer_t) :: snow
      snow = surface_layer_t()
      snow%water = swe
      snow%energy = temp_to_internal_energy(0.0_wp, swe, temp, 0.0_wp)
      snow%depth  = swe / RHO_PACK
   end function cold_pack

   !---~---
   !   The water layer's material p with its layers held still: no metamorphism and a viscosity so
   ! large that the weight above settles nothing in a step, so a stage's depths are its other
   ! processes' alone (with no wind, nothing drifts).
   !---~---
   pure function still(p) result(q)
      type(water_material_t), intent(in) :: p
      type(water_material_t) :: q
      q = p
      q%metamorphism_rate    = 0.0_wp
      q%overburden_viscosity = 1.0e30_wp
      q%grain_wet_growth_coef = 0.0_wp
   end function still

   !---~---
   !   The pack's stage with nothing falling (water_layer_stage at the default min_depth, on soil
   ! at t_soil): its free water out, counted into the mass and energy the pack gave up, and the
   ! heat a film took from the soil into what it gained.
   !---~---
   subroutine drain_pack(pack, n, p, t_soil, mass_out, e_out, e_in)
      type(surface_layer_t), intent(inout) :: pack(N_WATER_MAX)
      integer(ik),               intent(inout) :: n
      type(water_material_t),    intent(in)    :: p
      real(wp),                  intent(in)    :: t_soil
      real(wp),                  intent(inout) :: mass_out, e_out, e_in
      type(water_stage_out_t) :: st
      call stage_pack(0.0_wp, 0.0_wp, 273.0_wp, 0.0_wp, 0.0_wp, 900.0_wp, p, MIN_DEPTH, t_soil, 1.0_wp, pack, n, st)
      mass_out = mass_out + st%free%water
      e_out    = e_out    + st%free%energy
      e_in     = e_in     + st%film_heat
   end subroutine drain_pack

   subroutine drain(snow, p, t_soil, mass_out, e_out, e_in)
      type(surface_layer_t), intent(inout) :: snow
      type(water_material_t),    intent(in)    :: p
      real(wp),                  intent(in)    :: t_soil
      real(wp),                  intent(inout) :: mass_out, e_out, e_in
      type(surface_layer_t) :: pack(N_WATER_MAX)
      integer(ik) :: n
      pack(1) = snow
      n = 1_ik
      call drain_pack(pack, n, p, t_soil, mass_out, e_out, e_in)
      snow = pack_total(pack, n)
   end subroutine drain

   !---~---
   !   One step of a pack of n layers as the integrator takes it: the ground surface's exchange at
   ! the pack's state and the given cover (ground_surface_exchange, the call the derivatives make),
   ! then each layer takes the step's amounts of its own store (water_layer_commit, the update's).
   ! Returns the energy the surroundings gave the pack [J/m2], by the ground surface's own balance
   ! -- its net radiation less the sensible and latent heat to the canopy air and the heat into the
   ! soil -- the vapour the pack lost [kg/m2], and the heat flux into the soil top [W/m2]. The pack's
   ! free water is env's (free_start, free_end), the bottom layer's; stores returns each layer's
   ! exchange, the store of layer j being WATER_LAYER + n - j.
   !---~---
   subroutine snow_step_pack(pack, n, env, cover, dt, energy_gain, vapour_loss, g_top, stores)
      type(surface_layer_t),  intent(inout) :: pack(N_WATER_MAX)   ! the pack
      integer(ik),            intent(in)    :: n                   ! its layers
      type(surface_env_t),    intent(in)    :: env           ! its surroundings; the pack and cover are set here
      real(wp),               intent(in)    :: cover, dt     ! [-], [s]
      real(wp),               intent(out)   :: energy_gain, vapour_loss, g_top   ! [J/m2], [kg/m2], [W/m2]
      type(store_exchange_t), intent(out), optional :: stores
      type(surface_env_t) :: e
      real(wp) :: h_ground, le_ground, ground_rad
      type(store_exchange_t) :: ex
      type(ground_store_t)   :: free
      real(wp)    :: free_end
      integer(ik) :: it_stack, fb_stack, j, k
      e = env
      do j = 1_ik, n
         call internal_energy_to_temp(pack(j)%energy, pack(j)%water, 0.0_wp, pack(j)%temp, pack(j)%fliq)
      end do
      e%pack(1:n) = pack(1:n)
      e%n_snow  = n
      e%water_cover = cover
      e%dt      = dt
      call ground_surface_exchange(e, h_ground, le_ground, g_top, ground_rad, ex, it_stack, fb_stack)
      vapour_loss = 0.0_wp
      do j = 1_ik, n
         k = WATER_LAYER + n - j
         free     = ground_store_t()
         free_end = 0.0_wp
         if (j == n) then
            free     = e%free_start
            free_end = e%free_end
         end if
         call water_layer_commit(pack(j), dt * ex%energy_in(k), dt * ex%vapour_out(k), free, free_end,           &
                                 ground_store_t(), water_layer_ice(pack(j)), e%params)
         vapour_loss = vapour_loss + dt * ex%vapour_out(k)
      end do
      energy_gain = dt * (ground_rad - h_ground - le_ground - g_top)
      if (present(stores)) stores = ex
   end subroutine snow_step_pack

   !--- One step of a pack of one layer: snow_step_pack's.
   subroutine snow_step(snow, env, cover, dt, energy_gain, vapour_loss, g_top)
      type(surface_layer_t),  intent(inout) :: snow          ! the pack
      type(surface_env_t), intent(in)    :: env           ! its surroundings; the pack and cover are set here
      real(wp),            intent(in)    :: cover, dt     ! [-], [s]
      real(wp),            intent(out)   :: energy_gain, vapour_loss, g_top   ! [J/m2], [kg/m2], [W/m2]
      type(surface_layer_t) :: pack(N_WATER_MAX)
      pack(1) = snow
      call snow_step_pack(pack, 1_ik, env, cover, dt, energy_gain, vapour_loss, g_top)
      snow = pack(1)
   end subroutine snow_step

   !---~---
   !   A pack of swe [kg/m2], all ice at temp, at RHO_PACK, in the layers the model keeps it in: one
   ! layer where layered is false, else the one layer settled by the stage into the shipped layering
   ! (water_layer_stage with nothing falling).
   !---~---
   subroutine build_pack(swe, temp, layered, p, pack, n)
      real(wp),               intent(in)  :: swe, temp   ! [kg/m2], [K]
      logical,                intent(in)  :: layered
      type(water_material_t), intent(in)  :: p
      type(surface_layer_t),  intent(out) :: pack(N_WATER_MAX)
      integer(ik),            intent(out) :: n
      type(water_stage_out_t) :: st
      pack    = surface_layer_t()
      pack(1) = cold_pack(swe, temp, p)
      n = 1_ik
      if (layered) call stage_pack(0.0_wp, 0.0_wp, temp, 0.0_wp, 0.0_wp, 900.0_wp, p, MIN_DEPTH, temp, 0.0_wp, pack, n, st)
   end subroutine build_pack

   !--- A pack's name for the checks' labels.
   function layering_name(layered) result(nm)
      logical, intent(in) :: layered
      character(len=:), allocatable :: nm
      if (layered) then
         nm = 'layered pack'
      else
         nm = 'one-layer pack'
      end if
   end function layering_name

   subroutine test_snow_cover()
      real(wp), parameter :: GROUND_ROUGH = 0.01_wp   ! [m] the [aerodynamics] soil_rough default
      type(water_material_t) :: p
      type(surface_layer_t) :: pack(N_WATER_MAX)
      real(wp) :: f0, f1, f2
      integer(ik) :: n
      print '(a)', 'test_snow_cover:'
      f0 = cover_one(cold_pack(0.0_wp, 265.0_wp, p), .true., p, GROUND_ROUGH)
      f1 = cover_one(cold_pack(1.0_wp, 265.0_wp, p), .true., p, GROUND_ROUGH)
      f2 = cover_one(cold_pack(50.0_wp, 265.0_wp, p), .true., p, GROUND_ROUGH)
      call check('water_cover(0)=0', f0, 0.0_wp, 1.0e-12_wp)
      call check_true('water_cover monotone 0<f1<f2<=1', f1 > 0.0_wp .and. f1 < f2 .and. f2 <= 1.0_wp, f2)
      call check_true('deep pack fully covered (~1)', f2 > 0.99_wp, f2)
      call check('a film covers nothing', cover_one(cold_pack(1.0_wp, 265.0_wp, p), .false., p,          &
                 GROUND_ROUGH), 0.0_wp, 0.0_wp)
      !--- 1 cm of snow on ground of 1 cm roughness covers about a sixth of it (Niu & Yang 2007).
      f1 = cover_one(cold_pack(2.5_wp, 265.0_wp, p), .true., p, GROUND_ROUGH)
      call check('1 cm of snow covers tanh(0.16) of the ground', f1, tanh(0.16_wp), 1.0e-12_wp)
      !---~---
      !   The shipped layering of a pack covers what its one layer does: the cover reads the total
      ! depth and water. Over rough ground (1 m) a 0.4 m pack covers only part of it.
      !---~---
      call build_pack(100.0_wp, 265.0_wp, .true., p, pack, n)
      f2 = cover_one(cold_pack(100.0_wp, 265.0_wp, p), .true., p, 1.0_wp)
      call check_true('a pack of the shipped layers is layered', n >= 4_ik, real(n, wp))
      call check_true('a 0.4 m pack over 1 m roughness covers part of the ground', f2 > 0.05_wp .and. f2 < 0.95_wp, f2)
      call check('a layered pack covers what its one layer does', water_layer_cover_of(pack, n, ground_store_t(), .true., p, &
                 1.0_wp), f2, 1.0e-12_wp)
   end subroutine test_snow_cover

   !--- Build a cold pack by accumulation, as one layer and in the shipped layers; assert growth, sub-freezing, and closed ledgers.
   subroutine test_accumulate()
      type(surface_layer_t)  :: pack(N_WATER_MAX), snow
      type(surface_env_t) :: env
      type(water_material_t) :: p
      type(water_stage_out_t) :: st
      real(wp) :: dt, snowfall, mass_in, mass_out, e_in, e_out, gain, vapour, g_top, swe(2)
      integer(ik) :: k, il, n
      logical :: layered
      print '(a)', 'test_accumulate:'
      call cold_env(env)
      dt = 900.0_wp
      snowfall = 1.0e-3_wp                                   ! [kg/m2/s] ~ 3.6 mm SWE/hr
      do il = 1_ik, 2_ik
         layered = il == 2_ik
         pack = surface_layer_t()
         n = 1_ik
         mass_in  = 0.0_wp
         mass_out = 0.0_wp
         e_in     = 0.0_wp
         e_out    = 0.0_wp
         do k = 1_ik, 40_ik
            call stage_pack(0.0_wp, snowfall, 264.0_wp, 0.0_wp, 0.0_wp, dt, p, MIN_DEPTH, env%t_soil_top,       &
                            1.0_wp, pack, n, st)
            mass_in  = mass_in + snowfall * dt
            e_in     = e_in + st%inflow_enth + st%film_heat
            mass_out = mass_out + st%free%water
            e_out    = e_out    + st%free%energy
            if (.not. layered) then
               !--- One layer: what the stage settles into is summed back into the one the exchange sees.
               snow = pack_total(pack, n)
               pack = surface_layer_t()
               pack(1) = snow
               n = 1_ik
            end if
            call snow_step_pack(pack, n, env, 1.0_wp, dt, gain, vapour, g_top)
            mass_out = mass_out + vapour
            e_in     = e_in     + gain
         end do
         snow = pack_total(pack, n)
         swe(il) = snow%water
         call check_true(layering_name(layered)//': the pack grew (swe > 30 kg/m2)', snow%water > 30.0_wp, snow%water)
         call check_true(layering_name(layered)//': it is layered as asked', merge(n >= 4_ik, n == 1_ik, layered), real(n, wp))
         call check_true(layering_name(layered)//': every layer is sub-freezing and ice',                              &
                         all(pack(1:n)%temp < t_3ple) .and. all(pack(1:n)%fliq < 1.0e-9_wp), maxval(pack(1:n)%temp))
         call check(layering_name(layered)//': MASS closure: swe = in - out', snow%water, mass_in - mass_out, 1.0e-9_wp)
         call check(layering_name(layered)//': ENERGY closure: energy = in - out', snow%energy, e_in - e_out, 1.0e-4_wp)
      end do
      call check_true('the layered pack and the one-layer pack grow alike (their swe within 1 %)',                      &
                      abs(swe(2) - swe(1)) < 0.01_wp * swe(1), swe(2) - swe(1))
   end subroutine test_accumulate

   !--- Warm a cold pack, as one layer and in the shipped layers: temp pins at t_3ple, fliq rises, melt drains, swe -> melt-out.
   subroutine test_melt_event()
      type(surface_layer_t)  :: pack(N_WATER_MAX)
      type(surface_env_t) :: env
      type(water_material_t) :: p
      real(wp) :: dt, swe0, mass_out, e_in, e_out, plateau_temp, tot_melt, gain, vapour, g_top, w_before, e_start
      integer(ik) :: k, il, n
      logical :: saw_plateau, layered
      character(len=:), allocatable :: tag
      print '(a)', 'test_melt_event:'
      call cold_env(env)
      !--- Strong warm radiative and canopy-air forcing to drive melt.
      env%sw_surface(WATER_LAYER)    = 400.0_wp
      env%lw_down    = stefan_boltzmann * 270.0_wp ** 4 + 20.0_wp
      env%can_temp   = 280.0_wp
      env%can_shv    = 5.0e-3_wp
      env%t_soil_top = 275.0_wp
      dt = 900.0_wp
      do il = 1_ik, 2_ik
         layered = il == 2_ik
         tag = layering_name(layered)//': '
         call build_pack(20.0_wp, 270.0_wp, layered, p, pack, n)   ! a 20 kg/m2 cold pack, all ice at 270 K
         swe0 = sum(pack(1:n)%water)
         mass_out = 0.0_wp
         e_out    = 0.0_wp
         tot_melt = 0.0_wp
         e_start  = sum(pack(1:n)%energy)
         e_in     = e_start                             ! initial store folded into the ledger baseline
         saw_plateau  = .false.
         plateau_temp = 0.0_wp
         do k = 1_ik, 120_ik
            call snow_step_pack(pack, n, env, 1.0_wp, dt, gain, vapour, g_top)
            mass_out = mass_out + vapour
            e_in     = e_in     + gain
            if (ground_store_present(pack_total(pack, n)) .and. any(pack(1:n)%fliq > 0.05_wp .and. pack(1:n)%fliq < 0.95_wp)) then
               saw_plateau  = .true.
               plateau_temp = maxval(pack(1:n)%temp, mask=pack(1:n)%fliq > 0.05_wp .and. pack(1:n)%fliq < 0.95_wp)
            end if
            w_before = mass_out
            call drain_pack(pack, n, p, env%t_soil_top, mass_out, e_out, e_in)
            tot_melt = tot_melt + (mass_out - w_before)
            if (.not. ground_store_present(pack_total(pack, n))) exit
         end do
         call check_true(tag//'melted out (the store is empty)', .not. ground_store_present(pack_total(pack, n)),               &
                         merge(1.0_wp, 0.0_wp, ground_store_present(pack_total(pack, n))))
         call check_true(tag//'saw the plateau at the triple point (0<fliq<1)', saw_plateau, merge(1.0_wp, 0.0_wp, saw_plateau))
         call check(tag//'plateau temperature = t_3ple', plateau_temp, t_3ple, 1.0e-6_wp)
         call check_true(tag//'meltwater drained to soil (> half of swe0)', tot_melt > 0.5_wp * swe0, tot_melt)
         call check(tag//'MASS closure: 0 = swe0 - out', 0.0_wp, swe0 - mass_out, 1.0e-7_wp)
         call check(tag//'ENERGY closure: 0 = in - out', 0.0_wp, e_in - e_out, 1.0e-2_wp)
      end do
   end subroutine test_melt_event

   !---~---
   !   A cold pack at the temperature of its surroundings: the sky emits what it does, the soil
   ! is at its temperature, and the canopy air is saturated over ICE (fliq = 0), as the pack's
   ! surface saturates (docs/science/ground_surface_layers.md eq. (19)); so nothing flows and it
   ! stays as it is. Saturated over LIQUID instead, the canopy air holds more vapour than the
   ! frozen surface, 3-8 % more at 268 K, and the pack gains mass by deposition.
   !---~---
   subroutine test_isothermal()
      type(surface_layer_t)  :: pack(N_WATER_MAX), probe(N_WATER_MAX)
      type(surface_env_t) :: env
      type(water_material_t) :: p
      real(wp) :: swe0, gain, vapour, g_top, m_out, e_out, e_in
      real(wp), parameter :: TSNOW0 = 268.0_wp
      integer(ik) :: k, il, n, np
      logical :: layered
      character(len=:), allocatable :: tag
      print '(a)', 'test_isothermal:'
      env%sw_surface(WATER_LAYER)     = 0.0_wp
      env%lw_down     = stefan_boltzmann * TSNOW0 ** 4      ! the sky emits what the pack does
      env%can_temp    = TSNOW0
      env%ggnet       = 0.01_wp
      env%rho_air     = 1.3_wp
      env%press       = 101325.0_wp
      env%t_soil_top  = TSNOW0
      env%r_soil_top  = 0.05_wp / 1.5_wp
      do il = 1_ik, 2_ik
         layered = il == 2_ik
         tag = layering_name(layered)//': '
         call build_pack(15.0_wp, TSNOW0, layered, p, pack, n)
         env%can_shv = sat_specific_humidity(TSNOW0, env%press, 0.0_wp)
         swe0   = sum(pack(1:n)%water)
         m_out  = 0.0_wp
         e_out  = 0.0_wp
         e_in   = 0.0_wp
         do k = 1_ik, 50_ik
            call snow_step_pack(pack, n, env, 1.0_wp, 900.0_wp, gain, vapour, g_top)
            call drain_pack(pack, n, p, env%t_soil_top, m_out, e_out, e_in)
         end do
         call check_true(tag//'no heat into the soil (no soil gradient)', abs(g_top) < 1.0e-6_wp, g_top)
         call check_true(tag//'swe steady (drift < 0.5 kg/m2)', abs(sum(pack(1:n)%water) - swe0) < 0.5_wp,    &
                         sum(pack(1:n)%water) - swe0)
         call check_true(tag//'every layer''s temperature steady (within 1 K)',                                   &
                         all(abs(pack(1:n)%temp - TSNOW0) < 1.0_wp), maxval(abs(pack(1:n)%temp - TSNOW0)))
         call check_true(tag//'stayed frozen (no spurious melt)', all(pack(1:n)%fliq < 1.0e-6_wp), maxval(pack(1:n)%fliq))
         !--- The same frozen pack under canopy air saturated over liquid: deposition.
         call build_pack(15.0_wp, TSNOW0, layered, p, probe, np)
         env%can_shv = sat_specific_humidity(TSNOW0, env%press)
         call snow_step_pack(probe, np, env, 1.0_wp, 900.0_wp, gain, vapour, g_top)
         call check_true(tag//'a frozen pack under a liquid-saturated CAS gains mass (deposition)', vapour < 0.0_wp, vapour)
      end do
   end subroutine test_isothermal

   !---~---
   !   A deep pack at 255 K on soil at 270 K, the sky and the canopy air in balance with it, so
   ! only the soil exchanges with it. Over one short step its temperature hardly moves, and the
   ! soil loses (T_pack - T_soil) / (depth / k_snow + dz / k_soil): the whole pack and the top
   ! soil node in series. A pack twice as deep passes the soil less.
   !---~---
   subroutine test_insulation()
      type(surface_layer_t)  :: snow, pack(N_WATER_MAX)
      type(surface_env_t) :: env
      type(water_material_t) :: p
      real(wp) :: gain, vapour, g_top, g_deep, g_expect, r_series
      real(wp), parameter :: T_PACK = 255.0_wp, T_SOIL = 270.0_wp, SWE = 100.0_wp   ! [K], [K], [kg/m2]
      real(wp), parameter :: GRADED_RHO(4) = [150.0_wp, 220.0_wp, 300.0_wp, 400.0_wp]   ! [kg/m3] a pack's layers, top down
      real(wp), parameter :: GRADED_DEPTH(4) = [0.02_wp, 0.05_wp, 0.11_wp, 0.23_wp]     ! [m] the shipped layering's targets
      integer(ik) :: il, n, k
      logical :: layered
      character(len=:), allocatable :: tag
      print '(a)', 'test_insulation:'
      env%sw_surface(WATER_LAYER)     = 0.0_wp
      env%lw_down     = stefan_boltzmann * T_PACK ** 4
      env%can_temp    = T_PACK
      env%ggnet       = 0.01_wp
      env%rho_air     = 1.3_wp
      env%press       = 101325.0_wp
      env%can_shv     = sat_specific_humidity(T_PACK, env%press, 0.0_wp)
      env%t_soil_top  = T_SOIL
      env%r_soil_top  = 0.05_wp / 1.5_wp
      !---~---
      !   One layer, over a short step: its temperature hardly moves, and the soil loses
      ! (T_pack - T_soil) over the pack's depth at its conductivity in series with the top soil node.
      !---~---
      snow = cold_pack(SWE, T_PACK, p)
      g_expect = (T_PACK - T_SOIL) / (snow%depth / snow_matrix_conductivity(RHO_PACK, p%conductivity_coeffs)     &
                                      + env%r_soil_top)
      call snow_step(snow, env, 1.0_wp, 60.0_wp, gain, vapour, g_top)
      call check('the soil loses what the whole pack and its top node conduct', g_top, g_expect,           &
                 1.0e-3_wp * abs(g_expect))
      snow = cold_pack(2.0_wp * SWE, T_PACK, p)
      call snow_step(snow, env, 1.0_wp, 60.0_wp, gain, vapour, g_deep)
      call check_true('a pack twice as deep passes the soil less', abs(g_deep) < abs(g_top), g_deep)
      !---~---
      !   A layered pack at one temperature, over a short step: only its bottom layer lies between
      ! its (equal) neighbour and the soil, so the soil loses (T_pack - T_soil) over that layer's
      ! resistance and the top soil node's.
      !---~---
      call build_pack(SWE, T_PACK, .true., p, pack, n)
      r_series = pack(n)%depth / snow_matrix_conductivity(pack(n)%water / pack(n)%depth, p%conductivity_coeffs)   &
                 + env%r_soil_top
      call snow_step_pack(pack, n, env, 1.0_wp, 60.0_wp, gain, vapour, g_top)
      call check('an isothermal layered pack: the soil loses through its bottom layer alone', g_top,         &
                 (T_PACK - T_SOIL) / r_series, 1.0e-3_wp * abs(g_top))
      !---~---
      !   In steady conduction, the sky and the canopy air holding the top at T_PACK and the soil at
      ! T_SOIL, the heat through the pack is the temperature difference from its top layer to the
      ! soil over the SERIES SUM of its layers' resistances and the top soil node's, whatever the
      ! layering: one layer, the shipped layering of a uniform pack, and a graded one.
      !---~---
      env%ggnet = 1.0_wp
      do il = 1_ik, 3_ik
         layered = il >= 2_ik
         call build_pack(SWE, T_PACK + 7.0_wp, layered, p, pack, n)
         if (il == 3_ik) then
            n = 4_ik
            do k = 1_ik, 4_ik
               pack(k)%water  = GRADED_RHO(k) * GRADED_DEPTH(k)
               pack(k)%depth  = GRADED_DEPTH(k)
               pack(k)%energy = temp_to_internal_energy(0.0_wp, pack(k)%water, T_PACK + 7.0_wp, 0.0_wp)
            end do
            tag = 'a graded 4-layer pack: '
         else
            tag = layering_name(layered)//': '
         end if
         do k = 1_ik, 300_ik
            call snow_step_pack(pack, n, env, 1.0_wp, 1800.0_wp, gain, vapour, g_top)
         end do
         r_series = env%r_soil_top
         do k = 1_ik, n
            r_series = r_series + pack(k)%depth / snow_matrix_conductivity(pack(k)%water / pack(k)%depth,          &
                                                                          p%conductivity_coeffs)
         end do
         call check(tag//'steady heat = (top layer - soil) over the series sum of the resistances', g_top,        &
                    (pack(1)%temp - T_SOIL) / r_series, 1.0e-2_wp * abs(g_top))
         call check_true(tag//'its temperature falls monotonically from the soil to the top',                      &
                         all(pack(1:n - 1)%temp < pack(2:n)%temp), pack(1)%temp)
      end do
   end subroutine test_insulation

   !---~---
   !   Rain on a sub-freezing pack, of one layer and in the shipped layers: it adds its mass and
   ! exactly its enthalpy, the pack and the free water it gives together. In one layer what freezes
   ! fills the pores and adds no depth. In layers the rain freezes in the top layer, which warms and
   ! then holds only so much liquid, and the rest passes down, refreezing in the layers below and
   ! warming them in turn, none past the melting point.
   !---~---
   subroutine test_rain_on_snow()
      type(surface_layer_t)  :: pack(N_WATER_MAX), total
      type(water_material_t) :: p
      type(water_stage_out_t) :: st
      real(wp), parameter :: RAIN = 2.0e-3_wp, DT = 900.0_wp, T_PACK = 250.0_wp
      real(wp) :: e0, swe0, d0
      integer(ik) :: il, n
      logical :: layered
      character(len=:), allocatable :: tag
      print '(a)', 'test_rain_on_snow:'
      do il = 1_ik, 2_ik
         layered = il == 2_ik
         tag = layering_name(layered)//': '
         call build_pack(40.0_wp, T_PACK, layered, p, pack, n)
         total = pack_total(pack, n)
         e0   = total%energy
         swe0 = total%water
         d0   = total%depth
         call stage_pack(RAIN, 0.0_wp, 278.0_wp, 0.0_wp, 0.0_wp, DT, p, MIN_DEPTH, 268.0_wp, 0.0_wp, pack, n, st)  ! warm rain
         total = pack_total(pack, n)
         call check(tag//'rain adds mass', total%water + st%free%water, swe0 + RAIN * DT, 1.0e-9_wp)
         call check_true(tag//'rain adds energy (warms/refreezes pack)', total%energy > e0, total%energy - e0)
         call check(tag//'rain enthalpy exact', total%energy + st%free%energy - e0, RAIN * DT * internal_energy_liquid(278.0_wp), &
                    1.0e-6_wp)
         if (.not. layered) then
            call check(tag//'rain adds no depth', total%depth, d0, 1.0e-15_wp)   ! the layers' matrices summed
            call check(tag//'and the pack is denser by it', water_layer_bulk_density(total%water, total%depth),        &
                       total%water / d0, 1.0e-12_wp)
         else
            call check_true(tag//'the stage leaves it layered', n >= 3_ik, real(n, wp))
            call check_true(tag//'rain adds no depth (the matrix does not grow)', total%depth <= d0 * (1.0_wp + 1.0e-12_wp), &
                            total%depth - d0)
            call check_true(tag//'the top layer is warmed by what froze in it', pack(1)%temp > T_PACK, pack(1)%temp)
            call check_true(tag//'the liquid that passed down refroze in the layer below, warming it',            &
                            pack(2)%temp > T_PACK, pack(2)%temp)
            call check_true(tag//'no layer is warmer than the melting point', all(pack(1:n)%temp <= t_3ple + 1.0e-9_wp), &
                            maxval(pack(1:n)%temp))
            call check_true(tag//'the layers are warmer the nearer the rain', all(pack(1:n - 1)%temp >= pack(2:n)%temp), &
                            pack(1)%temp - pack(n)%temp)
         end if
      end do
   end subroutine test_rain_on_snow

   !---~---
   !   Heat between a pack's layers (ground_surface_exchange, the stack's balance): each layer takes
   ! what its upper neighbour conducts to it, over that neighbour's resistance, less what it conducts
   ! on to the layer below (the bottom one's to the soil, in series with the top soil node's), the
   ! top one exchanging with nothing else when the air and the sky are at its temperature. Over a
   ! short step on a pack whose layers fall from 270 K at the top to 258 K, each layer's gain is
   ! that difference, and the layers' gains together are the pack's: what the surroundings gave
   ! less what the soil took.
   !---~---
   subroutine test_layer_conduction()
      real(wp), parameter :: T_LAYER(4) = [270.0_wp, 265.0_wp, 262.0_wp, 258.0_wp]   ! [K] top down
      real(wp), parameter :: RHO_LAYER(4) = [150.0_wp, 220.0_wp, 300.0_wp, 400.0_wp]  ! [kg/m3]
      real(wp), parameter :: DEPTH_LAYER(4) = [0.02_wp, 0.05_wp, 0.11_wp, 0.23_wp]    ! [m] the shipped layering's targets
      real(wp), parameter :: T_SOIL = 255.0_wp, DT = 1.0_wp
      type(surface_layer_t)  :: pack(N_WATER_MAX)
      type(surface_env_t)    :: env
      type(water_material_t) :: p
      type(store_exchange_t) :: stores
      real(wp) :: r(4), t_below(4), f_in, f_out, gain, vapour, g_top, sum_in
      character(len=96) :: label
      integer(ik) :: k
      print '(a)', 'test_layer_conduction:'
      env%sw_surface(WATER_LAYER) = 0.0_wp
      env%lw_down    = stefan_boltzmann * T_LAYER(1) ** 4
      env%can_temp   = T_LAYER(1)
      env%ggnet      = 0.01_wp
      env%rho_air    = 1.3_wp
      env%press      = 101325.0_wp
      env%can_shv    = sat_specific_humidity(T_LAYER(1), env%press, 0.0_wp)
      env%t_soil_top = T_SOIL
      env%r_soil_top = 0.05_wp / 1.5_wp
      pack = surface_layer_t()
      do k = 1_ik, 4_ik
         pack(k)%water  = RHO_LAYER(k) * DEPTH_LAYER(k)
         pack(k)%depth  = DEPTH_LAYER(k)
         pack(k)%energy = temp_to_internal_energy(0.0_wp, pack(k)%water, T_LAYER(k), 0.0_wp)
         r(k) = DEPTH_LAYER(k) / snow_matrix_conductivity(RHO_LAYER(k), p%conductivity_coeffs)
      end do
      r(4) = r(4) + env%r_soil_top
      t_below = [T_LAYER(2:4), T_SOIL]
      call snow_step_pack(pack, 4_ik, env, 1.0_wp, DT, gain, vapour, g_top, stores)
      sum_in = 0.0_wp
      do k = 1_ik, 4_ik
         f_out  = (T_LAYER(k) - t_below(k)) / r(k)
         f_in   = 0.0_wp
         if (k > 1_ik) f_in = (T_LAYER(k - 1_ik) - T_LAYER(k)) / r(k - 1_ik)
         write (label, '(a,i0,a)') 'layer ', k, ' takes what its upper neighbour conducts, less what it passes down'
         call check(trim(label), stores%energy_in(WATER_LAYER + 4_ik - k), f_in - f_out, 1.0e-2_wp * (f_in + f_out))
         sum_in = sum_in + stores%energy_in(WATER_LAYER + 4_ik - k)
      end do
      call check('the layers'' gains together are what the surroundings gave less what the soil took', sum_in * DT, gain, &
                 1.0e-6_wp * abs(gain) + 1.0e-9_wp)
      call check('the soil takes what the bottom layer conducts', g_top, (T_LAYER(4) - T_SOIL) / r(4), &
                 2.0e-3_wp * abs(g_top))
   end subroutine test_layer_conduction

   !---~---
   !   The water the water network moves through a pack (advect_through, advected_heat), as one layer
   ! and in the shipped layers: free water at the pack's bottom, which a net flow takes down into the
   ! soil or which the soil's water rises into, the pack's bottom layer holding the free water and
   ! passing the water's heat at its own temperature (a flow down) or taking the soil's (a flow up).
   ! Over the step the water and the energy of the pack, its free water included, change by what
   ! crossed its faces: the water by the free water's end state less the vapour, the energy by what
   ! the ground's balance gave it (net radiation less the sensible and latent heat and the heat into
   ! the soil top, the carried heat included), whichever way the water moves and with a runoff that
   ! leaves at the free water's temperature.
   !---~---
   subroutine test_water_flow_through_pack()
      real(wp), parameter :: DT = 900.0_wp, FREE0 = 0.5_wp, T_PACK = 268.0_wp
      real(wp), parameter :: FLOW(3) = [3.0e-4_wp, -3.0e-4_wp, 3.0e-4_wp]    ! [kg/m2/s] down, up, down with a runoff
      real(wp), parameter :: RUNOFF(3) = [0.0_wp, 0.0_wp, 1.0e-4_wp]          ! [kg/m2/s]
      type(surface_layer_t)  :: pack(N_WATER_MAX), total
      type(surface_env_t)    :: env
      type(water_material_t) :: p
      real(wp) :: w0, e0, gain, vapour, g_top, e_expect
      integer(ik) :: il, ifl, n
      logical :: layered
      character(len=:), allocatable :: tag
      print '(a)', 'test_water_flow_through_pack:'
      call cold_env(env)
      env%sw_surface(WATER_LAYER) = 100.0_wp
      env%ggnet      = 0.05_wp
      env%t_soil_top = 272.0_wp
      do il = 1_ik, 2_ik
         layered = il == 2_ik
         do ifl = 1_ik, 3_ik
            tag = layering_name(layered)//', flow down: '
            if (FLOW(ifl) < 0.0_wp) tag = layering_name(layered)//', flow up: '
            if (RUNOFF(ifl) > 0.0_wp) tag = layering_name(layered)//', flow down and runoff: '
            call build_pack(40.0_wp, T_PACK, layered, p, pack, n)
            total = pack_total(pack, n)
            env%free_start = ground_store_t(water=FREE0, energy=FREE0 * internal_energy_liquid(t_3ple))
            env%free_temp  = t_3ple
            env%free_down  = FLOW(ifl)
            env%runoff     = RUNOFF(ifl)
            env%free_end   = FREE0 - (FLOW(ifl) + RUNOFF(ifl)) * DT
            w0 = total%water + FREE0
            e0 = total%energy + env%free_start%energy
            call snow_step_pack(pack, n, env, 1.0_wp, DT, gain, vapour, g_top)
            total = pack_total(pack, n)
            call check(tag//'the pack''s water is its water and the free water less what the network took and the vapour', &
                       total%water, w0 - (FREE0 - env%free_end) - vapour, 1.0e-9_wp)
            e_expect = e0 + gain - DT * RUNOFF(ifl) * internal_energy_liquid(t_3ple)
            call check(tag//'the pack''s energy is what the ground''s balance and the runoff left it', total%energy, e_expect, &
                       1.0e-6_wp * abs(e0))
         end do
      end do
   end subroutine test_water_flow_through_pack

   !---~---
   !   A thin pack (0.3 kg/m2, a fifth of the ground) under the bare-ground conductance of an
   ! open patch: an explicit flux at t_3ple, or the nonlinear sublimation at a linearized
   ! temperature, would drive it hundreds of kelvin past its balance.
   !---~---
   subroutine test_stiff_coupling()
      type(surface_layer_t)  :: snow
      type(surface_env_t) :: env
      type(water_material_t) :: p
      real(wp), parameter :: SWE = 0.3_wp, DT = 900.0_wp, AF = 0.2_wp
      real(wp) :: e0, m_in, m_out, e_in, e_out, t_min, gain, vapour, g_top
      integer(ik) :: k
      print '(a)', 'test_stiff_coupling:'
      env%ggnet       = 0.065_wp
      env%rho_air     = 1.19_wp
      env%press       = 101325.0_wp
      env%t_soil_top  = t_3ple
      env%r_soil_top  = 0.025_wp / 1.5_wp

      !--- (a) A cold pack (243 K) under warm, moist canopy air: it warms toward the air, not past it.
      snow = cold_pack(SWE, 243.0_wp, p)
      env%sw_surface(WATER_LAYER)  = 0.0_wp
      env%lw_down  = stefan_boltzmann * 243.0_wp ** 4 + 20.0_wp
      env%can_temp = 268.8_wp
      env%can_shv  = 1.79e-3_wp
      e0 = snow%energy
      call snow_step(snow, env, AF, DT, gain, vapour, g_top)
      call check_true('a cold pack under warm air and on warm soil warms, and stays frozen',             &
                      snow%temp > 243.0_wp .and. snow%temp < t_3ple .and.                &
                      snow%fliq == 0.0_wp, snow%temp)
      call check('its energy change is what its surroundings gave up', snow%energy - e0, gain,       &
                 1.0e-9_wp * abs(e0))

      !---~---
      !   (b) A melting pack (10 % liquid) under cold, dry canopy air: it freezes through the plateau and
      ! cools toward the air; over a day it stays near the air, and both ledgers close.
      !---~---
      snow = surface_layer_t()
      snow%water = SWE
      snow%energy = temp_to_internal_energy(0.0_wp, SWE, t_3ple, 0.1_wp)
      snow%depth  = SWE / RHO_PACK
      env%lw_down  = stefan_boltzmann * t_3ple ** 4 - 60.0_wp
      env%can_temp = 255.0_wp
      env%can_shv  = 3.0e-4_wp
      m_in  = SWE
      m_out = 0.0_wp
      e_in  = snow%energy
      e_out = 0.0_wp
      t_min = t_3ple
      do k = 1_ik, 96_ik
         call snow_step(snow, env, AF, DT, gain, vapour, g_top)
         m_out = m_out + vapour
         e_in  = e_in  + gain
         if (k == 1_ik) call check_true('one step freezes the liquid without passing the air temperature', &
                                        snow%fliq == 0.0_wp .and. snow%temp > env%can_temp - 5.0_wp, &
                                        snow%temp)
         call drain(snow, p, env%t_soil_top, m_out, e_out, e_in)
         if (.not. ground_store_present(snow)) exit
         t_min = min(t_min, snow%temp)
      end do
      call check_true('over a day the pack never falls more than 5 K below the air', t_min > env%can_temp - 5.0_wp, &
                      t_min)
      call check('MASS closure', snow%water, m_in - m_out, 1.0e-12_wp)
      call check('ENERGY closure', snow%energy, e_in - e_out, 1.0e-6_wp * abs(e0))
   end subroutine test_stiff_coupling

   !---~---
   !   7. The ground's surfaces: a patchy pack over a litter of cover 0.6 over the soil. Their
   ! exposed shares are the random-overlap first contacts and sum to one; each surface's radiation
   ! at its own optics, weighted by its share, sums to the mixed ground's (ground_optics_mix), the
   ! lower boundary the two-stream sees; and a single exposed surface is the ground exactly.
   !---~---
   subroutine test_tile_radiation()
      type(surface_layer_t)  :: snow
      type(water_material_t) :: p
      real(wp), parameter :: DN_VIS = 150.0_wp, DN_NIR = 150.0_wp, DN_LW = 280.0_wp   ! [W/m2] reaching the ground
      real(wp), parameter :: SOIL_VIS = 0.10_wp, SOIL_NIR = 0.20_wp, SOIL_EMISS = 0.95_wp, T_SOIL = 275.0_wp
      real(wp), parameter :: LITTER_COVER = 0.6_wp, T_LITTER = 271.0_wp
      real(wp) :: fc, share(1 + N_POROUS), share_soil, g_share(3), g_vis(3), g_nir(3), g_emiss(3), g_temp(3)
      real(wp) :: a_vis, a_nir, emiss, temp, surfaces, blended
      integer(ik) :: k
      print '(a)', 'test_tile_radiation:'
      snow = cold_pack(8.0_wp, 263.0_wp, p)                  ! 3.2 cm deep: cover ~0.47
      call internal_energy_to_temp(snow%energy, snow%water, 0.0_wp, snow%temp, snow%fliq)
      fc = cover_one(snow, .true., p, 0.01_wp)
      call check_true('a patchy pack', fc > 0.05_wp .and. fc < 0.95_wp, fc)
      call ground_exposed_shares(fc, [(.true., k = 1, N_POROUS)], [(LITTER_COVER, k = 1, N_POROUS)], share, share_soil)
      call check('the pack is exposed over its cover', share(WATER_LAYER), fc, 1.0e-15_wp)
      call check('the litter over its cover in the pack''s gaps', share(LITTER_LAYER), LITTER_COVER * (1.0_wp - fc),  &
                 1.0e-15_wp)
      call check('the shares sum to one', share(WATER_LAYER) + share(LITTER_LAYER) + share_soil, 1.0_wp, 1.0e-15_wp)
      !--- The pack at its own albedos, the litter and the soil at the soil's.
      g_share = [share(WATER_LAYER), share(LITTER_LAYER), share_soil]
      call snow_albedos(snow, p, tables, [0.0_wp, 0.0_wp], 1.0_wp, g_vis(1), g_nir(1))
      g_vis(2:3)  = SOIL_VIS
      g_nir(2:3)  = SOIL_NIR
      g_emiss     = [p%emissivity, SOIL_EMISS, SOIL_EMISS]
      g_temp      = [snow%temp, T_LITTER, T_SOIL]
      call ground_optics_mix(3_ik, g_share, g_vis, g_nir, g_emiss, g_temp, a_vis, a_nir, emiss, temp)
      surfaces = 0.0_wp
      do k = 1_ik, 3_ik
         surfaces = surfaces + g_share(k) * (surface_shortwave(DN_VIS, DN_NIR, g_vis(k), g_nir(k))                      &
                                             + g_emiss(k) * (DN_LW - stefan_boltzmann * g_temp(k) ** 4))
      end do
      blended = surface_shortwave(DN_VIS, DN_NIR, a_vis, a_nir) + emiss * DN_LW - emiss * stefan_boltzmann * temp ** 4
      call check('the surfaces sum to the mixed ground', surfaces, blended, 1.0e-9_wp)
      !--- The litter alone exposed: the ground is the litter, its temperature exactly.
      call ground_optics_mix(3_ik, [0.0_wp, 1.0_wp, 0.0_wp], g_vis, g_nir, g_emiss, g_temp, a_vis, a_nir, emiss, temp)
      call check('one exposed surface: its temperature', temp, T_LITTER, 0.0_wp)
      call check('one exposed surface: its albedo', a_vis, SOIL_VIS, 0.0_wp)
   end subroutine test_tile_radiation

   !---~---
   !   8. The bare ground's skin fluxes to the canopy air, at 15 g/kg; and the exchange's bare
   ! ground, with no pack, under canopy air whose specific heat is set.
   !---~---
   subroutine test_ground_balance()
      real(wp), parameter :: GGNET = 0.02_wp, RHO = 1.2_wp, T_GROUND = 300.0_wp, Q_CAS = 0.015_wp
      type(surface_env_t) :: env
      real(wp) :: cp_cas, h_bare, le_soil, h_2k, h_ground, le_ground, g_top, ground_rad
      type(store_exchange_t) :: stores
      integer(ik) :: it_stack, fb_stack
      print '(a)', 'test_ground_balance:'
      cp_cas = moist_air_heat_capacity(Q_CAS)
      call ground_surface_fluxes(T_GROUND, T_GROUND, GGNET, RHO, cp_cas, 0.0_wp, h_bare, le_soil)
      call check_true('H_bare = 0 (no gradient)', abs(h_bare) < 1.0e-9_wp, h_bare)
      call check_true('LE_soil = 0 (no evap)',    abs(le_soil) < 1.0e-30_wp, le_soil)
      call ground_surface_fluxes(T_GROUND, T_GROUND - 1.0_wp, GGNET, RHO, cp_cas, 0.0_wp, h_bare, le_soil)
      call ground_surface_fluxes(T_GROUND, T_GROUND - 2.0_wp, GGNET, RHO, cp_cas, 0.0_wp, h_2k, le_soil)
      call check_true('warm ground over cooler canopy air heats it', h_bare > 0.0_wp, h_bare)
      call check('twice the difference, twice the sensible flux', h_2k, 2.0_wp * h_bare, 1.0e-12_wp * h_2k)
      call check('the bare ground''s sensible flux over g rho dT is the canopy air''s specific heat',          &
                 h_bare / (GGNET * RHO), cp_cas, 1.0e-12_wp * cp_cas)
      env%can_temp   = T_GROUND - 1.0_wp
      env%can_shv    = Q_CAS
      env%ggnet      = GGNET
      env%rho_air    = RHO
      env%cp_cas     = cp_cas
      env%t_soil_top = T_GROUND
      call ground_surface_exchange(env, h_ground, le_ground, g_top, ground_rad, stores, it_stack, fb_stack)
      call check('the ground surface''s exchange takes the canopy air''s specific heat', h_ground, h_bare,        &
                 1.0e-12_wp * h_bare)
   end subroutine test_ground_balance

   !--- 9. The water layer's stage, before a step.
   subroutine test_water_layer_stage()
      real(wp), parameter :: DT = 150.0_wp, LIGHT = 5.0e-6_wp   ! [s], [kg/m2/s] 7.5e-4 kg/m2 a step
      type(water_material_t)    :: p
      type(surface_layer_t) :: layer
      type(water_stage_out_t)   :: st
      type(ground_surface_layer_params_t) :: o
      type(surface_layer_t) :: thin
      real(wp) :: fallen, heat, e_in
      integer(ik) :: k
      logical  :: film_all_along
      print '(a)', 'test_water_layer_stage:'

      !--- (a) Light snowfall on frozen ground: a film at the ground's temperature until it is a layer.
      layer = surface_layer_t()
      fallen = 0.0_wp
      heat   = 0.0_wp
      e_in   = 0.0_wp
      film_all_along = .true.
      do k = 1_ik, 60_ik
         call stage_one(0.0_wp, LIGHT, 268.0_wp, 0.0_wp, 0.0_wp, DT, p, MIN_DEPTH, 265.0_wp, 0.0_wp, layer, st)
         fallen = fallen + LIGHT * DT
         heat   = heat + st%film_heat
         e_in   = e_in + st%inflow_enth
         if (fallen < 0.9_wp * MIN_DEPTH * fresh_snow_density(268.0_wp, 0.0_wp, p))                              &
            film_all_along = film_all_along .and. .not. st%is_layer .and. abs(layer%temp - 265.0_wp) < 1.0e-9_wp
         call check_true('light snow on frozen ground: nothing drains', st%free%water == 0.0_wp, st%free%water)
      end do
      call check_true('light snow on frozen ground: a film at the ground''s temperature', film_all_along)
      call check_true('light snow on frozen ground: then a layer', st%is_layer, layer%depth)
      call check('light snow on frozen ground: it keeps all that fell', layer%water, fallen, 1.0e-12_wp)
      call check('light snow on frozen ground: its energy is what fell and what the ground gave', layer%energy,     &
                 e_in + heat, 1.0e-9_wp * abs(e_in))

      !--- (b) A dusting on warm ground, 0.01 kg/m2 (0.08 mm): the film melts, the ground paying for it, and drains.
      layer = surface_layer_t()
      call stage_one(0.0_wp, 0.01_wp / DT, 270.0_wp, 0.0_wp, 0.0_wp, DT, p, MIN_DEPTH, 280.0_wp, 1.0_wp,      &
                             layer, st)
      call check_true('a dusting on warm ground is a film', .not. st%is_layer)
      call check('it drains whole', st%free%water, 0.01_wp, 1.0e-15_wp)
      call check_true('the ground pays for its melt', st%film_heat > 0.01_wp * latent_heat_fusion, st%film_heat)
      call check('and it leaves at the ground''s temperature', st%free%energy, 0.01_wp * internal_energy_liquid(280.0_wp), &
                 1.0e-9_wp)
      call check_true('nothing is left', .not. ground_store_present(layer))

      !---~---
      !   (c) A 3 mm pond holding a round-off share of ice: its water free, the pond a layer that covers
      ! what a 3 mm layer of its density covers (water_layer_exposed: the free water with the rest).
      !---~---
      layer = surface_layer_t()
      layer%water  = 3.0_wp
      layer%energy = 3.0_wp * internal_energy_liquid(t_3ple) - 1.0e-6_wp
      call stage_one(0.0_wp, 0.0_wp, 280.0_wp, 0.0_wp, 0.0_wp, DT, p, MIN_DEPTH, 275.0_wp, 1.0_wp, layer, st)
      call check_true('a 3 mm pond with a trace of ice is a layer', st%is_layer)
      call check_true('its water is free, but for the trace and what it holds', st%free%water > 3.0_wp - 1.0e-9_wp, &
                      st%free%water)
      call check('and it covers what 3 mm of water does', cover_one(water_layer_exposed(layer, st%free),  &
                 st%is_layer, p, 0.01_wp), tanh(3.0e-3_wp / (p%cover_scale_factor * 0.01_wp * 10.0_wp)), 1.0e-6_wp)
      call check_true('it holds no ice over the step', st%ice_held(1) < 1.0e-9_wp, st%ice_held(1))
      call check_true('and builds no ice matrix', layer%depth < 1.0e-12_wp, layer%depth)

      !--- (d) A cold deep pack and a pond at the triple point, one store: the pack's cold freezes it in its pores.
      layer = cold_pack(40.0_wp, 255.0_wp, p)
      layer%water  = layer%water + 2.0_wp
      layer%energy = layer%energy + 2.0_wp * internal_energy_liquid(t_3ple)
      call stage_one(0.0_wp, 0.0_wp, 255.0_wp, 0.0_wp, 0.0_wp, DT, p, MIN_DEPTH, 268.0_wp, 0.0_wp, layer, st)
      call check('the pack freezes the pond', st%free%water, 0.0_wp, 0.0_wp)
      call check_true('all ice', layer%fliq == 0.0_wp .and. layer%temp < t_3ple, layer%temp)
      call check('within its pores: no deeper', layer%depth, 40.0_wp / RHO_PACK, 1.0e-15_wp)

      !---~---
      !   (d2) A melting pack, 30 kg/m2 a fifth liquid: its ice holds a ninth of its own mass in
      ! liquid (liquid_holding_frac 0.1), so the rest, 6 - 24/9 kg/m2, is free; the layer holds its
      ! 24 kg/m2 of ice over the step, the ice its matrix follows at the commit.
      !---~---
      layer = surface_layer_t()
      layer%water  = 30.0_wp
      layer%energy = temp_to_internal_energy(0.0_wp, 30.0_wp, t_3ple, 0.2_wp)
      layer%depth = 24.0_wp / RHO_PACK
      call stage_one(0.0_wp, 0.0_wp, 275.0_wp, 0.0_wp, 0.0_wp, DT, p, MIN_DEPTH, 272.0_wp, 0.0_wp, layer, st)
      call check('a melting pack: its free water, the liquid its ice does not hold', st%free%water,                &
                 6.0_wp - 24.0_wp * p%liquid_holding_frac / (1.0_wp - p%liquid_holding_frac), 1.0e-12_wp)
      call check('a melting pack: it holds all its ice over the step', st%ice_held(1), 24.0_wp, 1.0e-12_wp)
      call check('a melting pack: the ice it holds is the layer''s', st%ice_held(1), water_layer_ice(layer), 1.0e-12_wp)

      !--- (e) A warm pond: all free water, the layer empty.
      layer = surface_layer_t()
      layer%water  = 2.0_wp
      layer%energy = 2.0_wp * internal_energy_liquid(285.0_wp)
      call stage_one(0.0_wp, 0.0_wp, 285.0_wp, 0.0_wp, 0.0_wp, DT, p, MIN_DEPTH, 285.0_wp, 1.0_wp, layer, st)
      call check_true('a warm pond is all free water', st%free%water == 2.0_wp .and.                              &
                      st%free%energy == 2.0_wp * internal_energy_liquid(285.0_wp) .and.                           &
                      .not. ground_store_present(layer))

      !--- (f) A dusting on a thin litter (40 J/K dry): the two at one temperature, the litter too small to melt it.
      layer = surface_layer_t()
      thin%dry_mass = 40.0_wp / cp_organic
      thin%depth    = thin%dry_mass / o%porous(LITTER_LAYER)%bulk_density
      thin%water    = 0.005_wp
      call stage_one(0.0_wp, 0.01_wp / DT, 270.0_wp, 0.0_wp, 0.0_wp, DT, p, MIN_DEPTH, 275.0_wp, 1.0_wp,      &
                             layer, st, below=ground_store_t(water=0.005_wp,                                          &
                                                             energy=temp_to_internal_energy(40.0_wp, 0.005_wp,        &
                                                                                            275.0_wp, 1.0_wp)),       &
                             below_dry_cap=40.0_wp,                                                                   &
                             below_depth=thin%depth,                                                                  &
                             below_curve=surface_layer_curve(o%porous(LITTER_LAYER), thin))
      call check_true('a dusting on thin litter: a film near the triple point with it, the litter''s water on its curve', &
                      .not. st%is_layer .and. abs(layer%temp - t_3ple) < 0.5_wp, layer%temp)
      call check_true('the litter gave it no more than it held above its all-ice state at the triple point',     &
                      st%film_heat > 0.0_wp .and. st%film_heat < temp_to_internal_energy(40.0_wp, 0.005_wp, 275.0_wp,  &
                      1.0_wp) - temp_to_internal_energy(40.0_wp, 0.005_wp, t_3ple, 0.0_wp), st%film_heat)
   end subroutine test_water_layer_stage

   !--- 10a. The ground's surface layers with the litter alone: 1.35 kg/m2 (3 cm), holding water [kg/m2], at its temperature.
   function ground_with_litter(o, water, temp) result(gs)
      type(ground_surface_layer_params_t), intent(in) :: o
      real(wp),                            intent(in) :: water, temp   ! [kg/m2], [K]
      type(ground_surface_state_t) :: gs
      gs = ground_surface_state_t()
      gs%dry_mass(LITTER_LAYER) = 0.03_wp * o%porous(LITTER_LAYER)%bulk_density
      call set_surface_layer_depth(gs, o)
      gs%water(LITTER_LAYER)  = water
      gs%energy(LITTER_LAYER) = surface_layer_energy_at(surface_layer_of(gs, LITTER_LAYER), o%porous(LITTER_LAYER), temp)
      call set_surface_layer_temps(gs, o)
   end function ground_with_litter

   subroutine test_porous_layers()
      real(wp), parameter :: HEAD_10KPA = -1.0e4_wp / (1000.0_wp * 9.80665_wp)   ! [m]
      type(ground_surface_layer_params_t) :: o
      type(ground_surface_state_t) :: gs
      type(soil_layer_curve_t)     :: c
      type(surface_layer_t)        :: pack
      type(water_stage_out_t)      :: st
      real(wp) :: cap_litter, fill, e0, d0
      print '(a)', 'test_porous_layers:'
      gs = ground_with_litter(o, 0.0_wp, 280.0_wp)
      cap_litter = o%porous(LITTER_LAYER)%theta_sat * 1000.0_wp * 0.03_wp            ! 29.4 kg/m2
      call check('a layer holds its theta_sat over its depth',                                                   &
                 porous_layer_capacity(gs%dry_mass(LITTER_LAYER), o%porous(LITTER_LAYER)%bulk_density,          &
                                       o%porous(LITTER_LAYER)%theta_sat), cap_litter, 1.0e-12_wp)
      call check('a layer''s depth is its matter over its bulk density', gs%depth(LITTER_LAYER), 0.03_wp, 1.0e-15_wp)
      call check('a dry litter: its temperature from its energy', gs%temp(LITTER_LAYER), 280.0_wp, 1.0e-9_wp)
      gs = ground_with_litter(o, cap_litter, 270.0_wp)
      call check('a frozen litter: its temperature from its energy on its curve', gs%temp(LITTER_LAYER),         &
                 270.0_wp, 1.0e-7_wp)
      call check_true('a frozen litter: its water partly liquid on its curve',                                     &
                      gs%fliq(LITTER_LAYER) > 0.0_wp .and. gs%fliq(LITTER_LAYER) < 1.0_wp, gs%fliq(LITTER_LAYER))
      call check('a saturated layer conducts at its wet conductivity',                                           &
                 porous_layer_resistance(0.03_wp, 1.0_wp, o%porous(LITTER_LAYER)%k_dry, o%porous(LITTER_LAYER)%k_wet), &
                 0.03_wp / o%porous(LITTER_LAYER)%k_wet, 1.0e-12_wp)
      fill = 2.0_wp / cap_litter
      call check('a layer''s dried top at its dry conductivity, the wet rest at its wet one',                    &
                 porous_layer_resistance(0.03_wp, fill, o%porous(LITTER_LAYER)%k_dry, o%porous(LITTER_LAYER)%k_wet), &
                 0.03_wp * ((1.0_wp - fill) / o%porous(LITTER_LAYER)%k_dry + fill / o%porous(LITTER_LAYER)%k_wet), &
                 1.0e-12_wp)
      !--- The litter's curve: its material's at its depth, the residual no more than the liquid it holds.
      gs%water(LITTER_LAYER) = 0.0_wp
      c = surface_layer_curve(o%porous(LITTER_LAYER), surface_layer_of(gs, LITTER_LAYER))
      call check('the litter''s curve: its depth', c%dz, 0.03_wp, 1.0e-12_wp)
      call check('an empty litter keeps its material''s residual', c%theta_res, o%porous(LITTER_LAYER)%theta_res, 0.0_wp)
      gs%water(LITTER_LAYER) = cap_litter
      c = surface_layer_curve(o%porous(LITTER_LAYER), surface_layer_of(gs, LITTER_LAYER))
      call check('the litter at -10 kPa holds 0.14, near drained litter''s 0.12 (Putuhena & Cordery 1996)',        &
                 soil_head_to_theta(c%retention, HEAD_10KPA, c%theta_sat, c%theta_res, c%par_a, c%par_n), 0.1415_wp, &
                 1.0e-3_wp)
      gs%fliq(LITTER_LAYER) = 0.0_wp
      c = surface_layer_curve(o%porous(LITTER_LAYER), surface_layer_of(gs, LITTER_LAYER))
      call check('a frozen layer keeps its material''s curve', c%theta_res, o%porous(LITTER_LAYER)%theta_res, 0.0_wp)
      !--- A frozen litter 2 kg beyond its saturation: the excess passes to the water layer, the litter keeps its temperature.
      gs = ground_with_litter(o, cap_litter + 2.0_wp, 265.0_wp)
      e0 = sum(gs%energy)
      call spill_surface_layer_water(gs, o)
      call check('beyond saturation: the excess passes to the water layer', gs%water(WATER_LAYER), 2.0_wp, 1.0e-12_wp)
      call check('beyond saturation: the litter keeps its saturation', gs%water(LITTER_LAYER), cap_litter,        &
                 1.0e-12_wp)
      call check('beyond saturation: the litter keeps its temperature', gs%temp(LITTER_LAYER), 265.0_wp,         &
                 1.0e-7_wp)
      call check('beyond saturation: the energy goes with the water', sum(gs%energy), e0, 1.0e-9_wp * abs(e0))
      gs = ground_with_litter(o, 2.0_wp, 283.0_wp)
      e0 = gs%energy(LITTER_LAYER)
      call spill_surface_layer_water(gs, o)
      call check('within its pores: a layer keeps all it holds', gs%energy(LITTER_LAYER), e0, 0.0_wp)
      call check('within its pores: it passes nothing', gs%water(WATER_LAYER), 0.0_wp, 0.0_wp)
      !---~---
      !   The same litter under a cold pack (30 kg/m2 at 265 K), the water layer it spills into: the
      ! pack takes the excess, as ice at the litter's temperature, and the litter keeps its own; the
      ! pack's stage then frees no water and keeps its ice matrix, the ice that joined it in its pores.
      !---~---
      gs = ground_with_litter(o, cap_litter + 2.0_wp, 265.0_wp)
      call put_surface_layer(gs, WATER_LAYER, cold_pack(30.0_wp, 265.0_wp, o%water))
      e0 = sum(gs%energy)
      call spill_surface_layer_water(gs, o)
      pack = surface_layer_of(gs, WATER_LAYER)
      call check('under a pack: the pack takes the excess', pack%water, 32.0_wp, 1.0e-12_wp)
      call check('under a pack: the energy goes with the water', sum(gs%energy), e0, 1.0e-9_wp * abs(e0))
      call check('under a pack: the litter keeps its temperature', gs%temp(LITTER_LAYER), 265.0_wp, 1.0e-7_wp)
      call stage_one(0.0_wp, 0.0_wp, 265.0_wp, 0.0_wp, 0.0_wp, 900.0_wp, o%water, MIN_DEPTH, 265.0_wp,       &
                             0.0_wp, pack, st)
      call check_true('under a pack: the pack is all ice at the litter''s temperature',                            &
                      pack%fliq == 0.0_wp .and. abs(pack%temp - 265.0_wp) < 1.0e-7_wp, pack%temp)
      call check('under a pack: its stage frees no water', st%free%water, 0.0_wp, 0.0_wp)
      call check('under a pack: and keeps its matrix', pack%depth, 30.0_wp / RHO_PACK, 1.0e-15_wp)
      !---~---
      !   A warm litter's excess (5 kg/m2 at 283 K) into a pack near melting (10 kg/m2 at 272 K): its
      ! heat melts some of the pack, and the pack's matrix shrinks with its ice
      ! (ground_surface_layers.md eq. (3)).
      !---~---
      gs = ground_with_litter(o, cap_litter + 5.0_wp, 283.0_wp)
      call put_surface_layer(gs, WATER_LAYER, cold_pack(10.0_wp, 272.0_wp, o%water))
      d0 = gs%depth(WATER_LAYER)
      call spill_surface_layer_water(gs, o)
      pack = surface_layer_of(gs, WATER_LAYER)
      call check_true('a warm spill: it melts some of the pack', water_layer_ice(pack) < 10.0_wp, water_layer_ice(pack))
      call check('a warm spill: the matrix shrinks with its ice', pack%depth, d0 * water_layer_ice(pack) / 10.0_wp,  &
                 1.0e-15_wp)
   end subroutine test_porous_layers

   !--- A porous layer as the stack reads it: water [kg/m2] at temp, its matter's heat, its resistance.
   function porous_env(o, k, matter, water, temp) result(pe)
      type(ground_surface_layer_params_t), intent(in) :: o
      integer(ik),                         intent(in) :: k
      real(wp),                            intent(in) :: matter, water, temp   ! [kg/m2], [kg/m2], [K]
      type(porous_node_env_t) :: pe
      type(surface_layer_t) :: layer
      real(wp) :: depth
      layer%dry_mass = matter
      layer%depth    = matter / o%porous(k)%bulk_density
      layer%water    = water
      pe%dry_cap = cp_organic * matter
      pe%emiss   = o%porous(k)%emissivity
      pe%water   = water
      pe%energy  = surface_layer_energy_at(layer, o%porous(k), temp)
      depth = matter / o%porous(k)%bulk_density
      pe%depth = depth
      pe%curve = surface_layer_curve(o%porous(k), layer)
      call porous_layer_temp(pe%energy / depth, water / (1000.0_wp * depth), pe%dry_cap / depth, pe%curve,         &
                             pe%temp, pe%fliq)
      pe%resistance = porous_layer_resistance(depth, min(1.0_wp, water / porous_layer_capacity(matter,               &
                                              o%porous(k)%bulk_density, o%porous(k)%theta_sat)),                   &
                                              o%porous(k)%k_dry, o%porous(k)%k_wet)
   end function porous_env

   !---~---
   !   10b. One node's balance (surface_node_balance), and the ground surface with the porous
   ! layers: a node held at a given rate of either sign gives that rate per unit ground area,
   ! even where the pack covers it all; its energy closes and the exchange it takes gives back the
   ! temperature it solved for; a node whose vapour is the canopy air's evaporates no more than it
   ! holds; and a pack on the ice line is the closed form of its own balance.
   !---~---
   subroutine test_porous_balance()
      real(wp), parameter :: DT = 3600.0_wp
      real(wp), parameter :: COVERS(2) = [0.9_wp, 1.0_wp]   ! [-] the pack's covers the held vapour is taken under
      type(ground_surface_layer_params_t) :: o
      type(surface_env_t)    :: env
      type(surface_node_t)   :: node
      type(node_flux_t)      :: ofx
      type(water_material_t)    :: p
      real(wp) :: h_ground, le_ground, g_top, ground_rad, s_in, o_in
      type(store_exchange_t) :: stores
      integer(ik) :: it_stack, fb_stack, i
      character(len=40) :: tag
      print '(a)', 'test_porous_balance:'
      call cold_env(env)
      env%dt           = DT
      env%can_temp     = 270.0_wp
      env%t_soil_top   = 285.0_wp
      env%ggnet        = 0.05_wp
      env%rnet_soil    = 0.0_wp
      env%porous(LITTER_LAYER) = porous_env(o, LITTER_LAYER, 0.03_wp * o%porous(LITTER_LAYER)%bulk_density,      &
                                             1.0_wp, 280.0_wp)   ! litter alone: 1.35 kg/m2, 2.6 kJ/m2/K dry
      !--- Held at a given rate of either sign: the layer gives that rate, its energy closes, it takes its root.
      env%porous(LITTER_LAYER)%vapour = 1.0e-5_wp
      node = porous_node(env, 1.0_wp)
      call surface_node_balance(node, env, ofx)
      call check_true('a thin layer relaxes over an hour without passing its surroundings',                         &
                      ofx%t_surf > 268.0_wp .and. ofx%t_surf < 286.0_wp, ofx%t_surf)
      call check('held: it gives the network''s evaporation', ofx%w_flux, 1.0e-5_wp, 1.0e-18_wp)
      call check('held: its energy, what its surroundings give it', ofx%energy_in,                                 &
                 ofx%rad - ofx%h - ofx%le - ofx%g_below, 1.0e-9_wp)
      call check('held: the exchange it takes gives back its root', committed_temp(node, env%dt, ofx), ofx%t_surf,   &
                 1.0e-6_wp)
      env%porous(LITTER_LAYER)%vapour = -2.0e-6_wp
      node = porous_node(env, 1.0_wp)
      call surface_node_balance(node, env, ofx)
      call check('held: a negative rate (the kernel takes either sign)', ofx%w_flux, -2.0e-6_wp, 1.0e-18_wp)
      call check_true('held: a negative rate gives the layer its latent heat', ofx%le < 0.0_wp, ofx%le)
      call check('held: a negative rate, the exchange it takes gives back its root', committed_temp(node, env%dt, ofx),         &
                 ofx%t_surf, 1.0e-6_wp)
      !--- Under a pack that covers all of it, the held evaporation is still the layer's, per unit ground area.
      env%porous(LITTER_LAYER)%vapour = 1.0e-5_wp
      node = porous_node(env, 0.0_wp)
      call surface_node_balance(node, env, ofx)
      call check('held under a full cover: the network''s rate all the same', ofx%w_flux, 1.0e-5_wp, 1.0e-18_wp)
      call check_true('and its latent heat with it', ofx%le > 0.0_wp, ofx%le)
      call check('held under a full cover: its root', committed_temp(node, env%dt, ofx), ofx%t_surf, 1.0e-6_wp)
      node = porous_node(env, 0.5_wp)
      call surface_node_balance(node, env, ofx)
      call check('held under half a cover: the network''s rate', ofx%w_flux, 1.0e-5_wp, 1.0e-18_wp)
      !--- Its vapour the canopy air's: a trace of water evaporates no more than it holds, and the node takes its root.
      node = porous_node(env, 1.0_wp)
      node%vapour_held = .false.
      node%water  = 1.0e-6_wp
      node%energy = temp_to_internal_energy(node%dry_cap, node%water, 280.0_wp, 1.0_wp)
      call internal_energy_to_temp(node%energy, node%water, node%dry_cap, node%temp, node%fliq)
      call surface_node_balance(node, env, ofx)
      call check_true('a trace of water evaporates no more than it holds',                                         &
                      ofx%w_flux * DT <= node%water * (1.0_wp + 1.0e-12_wp), ofx%w_flux)
      call check('a trace of water: the node still takes its root', committed_temp(node, env%dt, ofx), ofx%t_surf,  &
                 1.0e-6_wp)
      call test_pack_closed_form(env, p)
      !--- The ground with the layer: the soil takes its conduction less the soil's own evaporation's heat.
      env%porous(LITTER_LAYER)%vapour = 0.0_wp
      env%soil_evap = 1.0e-6_wp
      env%water_cover   = 0.0_wp
      call ground_surface_exchange(env, h_ground, le_ground, g_top, ground_rad, stores, it_stack, fb_stack)
      s_in = stores%energy_in(WATER_LAYER)
      o_in = stores%energy_in(LITTER_LAYER)
      node = porous_node(env, 1.0_wp)
      call surface_node_balance(node, env, ofx)
      call check('the soil takes what the layer conducts, less its evaporation''s heat', g_top,                    &
                 ofx%g_below - env%soil_evap * enthalpy_vapor(env%t_soil_top), 1.0e-9_wp)
      !--- The stack and the node's own balance each end within the stack's temperature tolerance of the root.
      call check('the layer is the ground''s surface: its sensible heat, the ground''s', h_ground, ofx%h, 1.0e-7_wp)
      call check('no pack, no pack exchange', s_in, 0.0_wp, 0.0_wp)
      call check('the layer''s own energy', o_in, ofx%energy_in, 1.0e-7_wp)
      !--- A pack on the layer: it conducts into the layer, and what the ground absorbs is what both keep.
      env%params  = p
      env%pack(1) = cold_pack(30.0_wp, 265.0_wp, p)
      env%water_cover = 0.9_wp
      call ground_surface_exchange(env, h_ground, le_ground, g_top, ground_rad, stores, it_stack, fb_stack)
      call check('pack and layer: the ground''s energy closes', ground_rad - h_ground - le_ground - g_top,          &
                 sum(stores%energy_in(1:N_SURFACE_STORE)), 1.0e-9_wp)
      !---~---
      !   The layer's evaporation the network's under a pack that covers nine tenths of it and all of
      ! it: the layer gives that rate whatever the cover, and the ground's energy still closes.
      !---~---
      env%porous(LITTER_LAYER)%vapour = 1.0e-5_wp
      do i = 1_ik, size(COVERS, kind=ik)
         env%water_cover = COVERS(i)
         write(tag, '(a,f4.2)') 'held under a pack of cover ', COVERS(i)
         call ground_surface_exchange(env, h_ground, le_ground, g_top, ground_rad, stores, it_stack, fb_stack)
         call check(trim(tag)//': the layer gives the network''s rate',                                           &
                    stores%vapour_out(LITTER_LAYER), 1.0e-5_wp, 1.0e-18_wp)
         call check(trim(tag)//': the ground''s energy closes', ground_rad - h_ground - le_ground - g_top,         &
                    sum(stores%energy_in(1:N_SURFACE_STORE)), 1.0e-9_wp)
      end do
   end subroutine test_porous_balance

   !---~---
   !   A cold pack on the ice line is its balance's closed form: its energy over the step is
   ! E^n + dt af (r0 + dr/dT (T - T^n)), each term per unit of the pack's own area, at its root
   ! T = (E^n + dt af (r0 - dr/dT T^n)) / (W c_ice - dt af dr/dT). Its vapour is the saturating flux
   ! of the water the pack holds (supply_limit), a share of the pack's 30 kg/m2 just under one, so
   ! the closed form is taken on the tangent of that flux at the root, found by the iteration that
   ! starts from the tangent at the start temperature.
   !---~---
   subroutine test_pack_closed_form(env0, p)
      type(surface_env_t),    intent(in) :: env0
      type(water_material_t), intent(in) :: p
      type(surface_env_t)  :: env
      type(surface_node_t) :: node
      type(node_flux_t)    :: flux
      real(wp), parameter :: AF = 0.7_wp, G_BASE = 0.4_wp
      real(wp) :: dh_dt, w_n, dw_dt, l_vap, r0, drdt, t_root, ratio, dratio, t_tan
      integer(ik) :: k
      env = env0
      env%can_temp = 262.0_wp
      env%can_shv  = 1.0e-3_wp
      node%water   = 30.0_wp
      node%energy  = temp_to_internal_energy(0.0_wp, node%water, 258.0_wp, 0.0_wp)
      call internal_energy_to_temp(node%energy, node%water, 0.0_wp, node%temp, node%fliq)
      node%area    = AF
      node%emiss   = p%emissivity
      node%rad     = 40.0_wp + p%emissivity * (230.0_wp - stefan_boltzmann * node%temp ** 4)
      node%g_below = AF * G_BASE
      node%t_below = 271.0_wp
      call surface_node_balance(node, env, flux)
      dh_dt = env%ggnet * env%rho_air * env%cp_cas
      l_vap = enthalpy_vapor(node%temp) - cp_ice * node%temp
      t_tan = node%temp
      do k = 1_ik, 30_ik
         w_n   = env%ggnet * env%rho_air * (sat_specific_humidity(t_tan, env%press, 0.0_wp) - env%can_shv)
         dw_dt = env%ggnet * env%rho_air * sat_specific_humidity_temp_deriv(t_tan, env%press, 0.0_wp)
         call supply_limit(w_n, node%water / (env%dt * AF), ratio, dratio)
         w_n   = ratio * w_n + dratio * dw_dt * (node%temp - t_tan)   ! the tangent at t_tan, about the start temperature
         dw_dt = dratio * dw_dt
         r0    = node%rad - dh_dt * (node%temp - env%can_temp) - l_vap * w_n - G_BASE * (node%temp - node%t_below)
         drdt  = -(dh_dt + l_vap * dw_dt + G_BASE)   ! its radiation is held over the step
         t_root = (node%energy + env%dt * AF * (r0 - drdt * node%temp)) / (node%water * cp_ice - env%dt * AF * drdt)
         t_tan  = t_root
      end do
      call check_true('a cold pack stays on the ice line', flux%t_surf < t_3ple, flux%t_surf)
      call check('a pack on the ice line: its root is the closed form''s on the supply curve', flux%t_surf, t_root, 1.0e-6_wp)
   end subroutine test_pack_closed_form

   !--- The top porous layer as the ground surface's balance builds its node, at the pack's cover.
   function porous_node(env, open_share) result(node)
      type(surface_env_t), intent(in) :: env
      real(wp),            intent(in) :: open_share   ! [-] the share of the ground the pack leaves open
      type(surface_node_t) :: node
      node%dry_cap = env%porous(LITTER_LAYER)%dry_cap
      node%on_curve = .true.
      node%depth    = env%porous(LITTER_LAYER)%depth
      node%curve    = env%porous(LITTER_LAYER)%curve
      node%water   = env%porous(LITTER_LAYER)%water
      node%energy  = env%porous(LITTER_LAYER)%energy
      node%temp    = env%porous(LITTER_LAYER)%temp
      node%fliq    = env%porous(LITTER_LAYER)%fliq
      node%area        = open_share
      node%emiss       = env%porous(LITTER_LAYER)%emiss
      node%rad         = env%sw_surface(LITTER_LAYER) + node%emiss * (env%lw_down - stefan_boltzmann * node%temp ** 4)
      node%vapour_held = .true.
      node%vapour_rate = env%porous(LITTER_LAYER)%vapour
      node%g_below     = conductance_in_series(env%porous(LITTER_LAYER)%resistance, env%r_soil_top)
      node%t_below     = env%t_soil_top
   end function porous_node

   !---~---
   !   A node's temperature after it takes an exchange over the balance's step: a porous node's
   ! water is what it keeps, its held vapour apart, and its live vapour leaves from it.
   !---~---
   real(wp) function committed_temp(node, dt, flux) result(t)
      type(surface_node_t), intent(in) :: node
      real(wp),             intent(in) :: dt
      type(node_flux_t),    intent(in) :: flux
      real(wp) :: fl, held
      if (node%on_curve) then
         held = 0.0_wp
         if (node%vapour_held) held = node%vapour_rate
         call porous_layer_temp((node%energy + dt * flux%energy_in) / node%depth,                                   &
                                (node%water - dt * (flux%w_flux - held)) / (1000.0_wp * node%depth),                &
                                node%dry_cap / node%depth, node%curve, t, fl)
         return
      end if
      call internal_energy_to_temp(node%energy + dt * flux%energy_in, node%water - dt * flux%w_flux, node%dry_cap,  &
                                   t, fl)
   end function committed_temp

   !--- 12. The stack: a thin melting pack over a 0.3 mm litter over warm soil.
   subroutine test_stack()
      type(surface_env_t)  :: env
      type(water_material_t) :: p
      type(surface_node_t) :: node(2), one(1), base(2)
      type(node_flux_t)    :: flux(2), fl1(1), single
      integer(ik) :: it, fb, capped
      real(wp) :: t_newton(2), gain, given
      print '(a)', 'test_stack:'
      call cold_env(env)
      env%dt      = 900.0_wp
      env%can_temp = 276.0_wp
      env%can_shv  = 4.0e-3_wp
      env%t_soil_top = 280.0_wp
      !--- The pack: 0.5 kg/m2 at the plateau, a tenth liquid, over half the ground.
      node(1)%water  = 0.5_wp
      node(1)%energy = temp_to_internal_energy(0.0_wp, 0.5_wp, t_3ple, 0.1_wp)
      node(1)%area   = 0.5_wp
      node(1)%emiss  = p%emissivity
      !--- The litter: 0.3 mm (13.5 g/m2), half its pores filled, at 278 K, its vapour the network's.
      node(2)%dry_cap     = cp_organic * 0.0135_wp
      node(2)%water       = 0.13_wp
      node(2)%energy      = temp_to_internal_energy(cp_organic * 0.0135_wp, 0.13_wp, 278.0_wp, 1.0_wp)
      node(2)%area        = 0.5_wp
      node(2)%emiss       = 0.95_wp
      node(2)%vapour_held = .true.
      node(2)%vapour_rate = 1.0e-6_wp
      call internal_energy_to_temp(node(1)%energy, node(1)%water, 0.0_wp, node(1)%temp, node(1)%fliq)
      call internal_energy_to_temp(node(2)%energy, node(2)%water, node(2)%dry_cap, node(2)%temp, node(2)%fliq)
      node(1)%rad     = 150.0_wp + node(1)%emiss * (env%lw_down - stefan_boltzmann * node(1)%temp ** 4)
      node(2)%rad     = 100.0_wp + node(2)%emiss * (env%lw_down - stefan_boltzmann * node(2)%temp ** 4)
      node(1)%g_below = 0.5_wp / 0.05_wp
      node(2)%g_above = node(1)%g_below
      node(2)%g_below = conductance_in_series(3.0e-3_wp, env%r_soil_top)
      node(2)%t_below = env%t_soil_top
      base = node
      call surface_stack_balance(node, 2_ik, env, flux, it, fb, sweeps_capped=capped)
      t_newton = flux%t_surf
      call check_true('the stack: no sweeps, none capped', capped == 0_ik, real(capped, wp))
      call check_true('the stack: Newton converges', it > 0_ik .and. fb == 0_ik, real(it, wp))
      gain  = flux(1)%energy_in + flux(2)%energy_in
      given = flux(1)%rad + flux(2)%rad - flux(1)%h - flux(2)%h - flux(1)%le - flux(2)%le - flux(2)%g_below
      call check('the stack: what the nodes take is what they absorb less what they give', gain, given,            &
                 1.0e-9_wp * abs(given))
      call check('the stack: the pack gives the litter what the litter takes', flux(1)%g_below,                     &
                 base(2)%g_above * (flux(1)%t_surf - flux(2)%t_surf), 1.0e-9_wp)
      node = base
      call surface_stack_balance(node, 2_ik, env, flux, it, fb, newton_max=0_ik, sweeps_capped=capped)
      call check_true('the stack: the Gauss-Seidel sweeps take over', fb == 1_ik)
      call check_true('the stack: the sweeps settle inside their cap', capped == 0_ik, real(capped, wp))
      call check('the stack: their root is Newton''s, the pack', flux(1)%t_surf, t_newton(1), 1.0e-6_wp)
      call check('the stack: their root is Newton''s, the litter', flux(2)%t_surf, t_newton(2), 1.0e-6_wp)
      !--- One node: the stack's root is the node's own closed form.
      one(1) = base(2)
      one(1)%g_above = 0.0_wp
      call surface_node_balance(one(1), env, single)
      call surface_stack_balance(one, 1_ik, env, fl1, it, fb)
      call check('the stack of one: its closed form', fl1(1)%t_surf, single%t_surf, 1.0e-9_wp)
      call check('the stack of one: its gain', fl1(1)%energy_in, single%energy_in, 1.0e-7_wp)
   end subroutine test_stack

   !---~---
   !   12b. The litter with the water the network moves: a 0.3 mm litter over cold soil, 2 kg/m2 of
   ! warm free water passing through it into the soil over the step, a little running off. What
   ! the stores and the soil take is what the ground absorbs less what it gives the air and the
   ! runoff carries off; the litter, of little heat capacity, ends between the water reaching it
   ! and the soil below, its energy at its root. A 3 cm litter, no water passing, ends nearer
   ! its own temperature than the soil's.
   !---~---
   subroutine test_stack_water()
      real(wp), parameter :: DT = 900.0_wp, T_FREE = 283.0_wp, RUNOFF = 0.1_wp / 900.0_wp
      type(ground_surface_layer_params_t) :: o
      type(surface_env_t)    :: env
      type(store_exchange_t) :: stores
      type(surface_node_t)   :: node(1), base(1)
      type(node_flux_t)      :: flux(1)
      real(wp) :: h_ground, le_ground, g_top, ground_rad
      integer(ik) :: it, fb
      print '(a)', 'test_stack_water:'
      call cold_env(env)
      env%dt           = DT
      env%can_temp     = 276.0_wp
      env%can_shv      = 4.0e-3_wp
      env%t_soil_top   = 274.0_wp
      env%ggnet        = 0.02_wp
      env%sw_surface(LITTER_LAYER)    = 80.0_wp
      env%porous(LITTER_LAYER) = porous_env(o, LITTER_LAYER, 0.0135_wp, 0.13_wp, 278.0_wp)
      env%free_temp = T_FREE
      env%free_down = 2.0_wp / DT                      ! into the litter
      env%runoff    = RUNOFF
      env%porous(LITTER_LAYER)%down = 2.0_wp / DT     ! all of it on into the soil
      call ground_surface_exchange(env, h_ground, le_ground, g_top, ground_rad, stores, it, fb)
      call check('water passing: what the stores and the soil take is what the ground absorbs less what it gives', &
                 sum(stores%energy_in(1:N_SURFACE_STORE)) + g_top,                                                   &
                 ground_rad - h_ground - le_ground - RUNOFF * internal_energy_liquid(T_FREE), 1.0e-9_wp)
      call check('water passing: the free water gives what it sends at its temperature',                          &
                 stores%energy_in(WATER_LAYER), -(2.0_wp / DT + RUNOFF) * internal_energy_liquid(T_FREE), 1.0e-9_wp)
      !--- The litter's temperature, back from its energy and the water it holds.
      call stack_nodes(env, node)
      base = node
      call surface_stack_balance(node, 1_ik, env, flux, it, fb)
      call check_true('a thin litter passing 2 kg/m2 ends between the water reaching it and the soil below',          &
                      flux(1)%t_surf < T_FREE .and. flux(1)%t_surf >= env%t_soil_top, flux(1)%t_surf)
      call check('the stack: the litter''s gain, its energy at its root', committed_temp(base(1), DT, flux(1)),       &
                 flux(1)%t_surf, 1.0e-6_wp)
      !--- A 3 cm litter, no water passing: nearer its own temperature than the soil's.
      env%porous(LITTER_LAYER) = porous_env(o, LITTER_LAYER, 1.35_wp, 5.0_wp, 278.0_wp)
      env%free_down = 0.0_wp
      env%porous(LITTER_LAYER)%down = 0.0_wp
      call stack_nodes(env, node)
      call surface_stack_balance(node, 1_ik, env, flux, it, fb)
      call check_true('a 3 cm litter keeps near its own temperature', flux(1)%t_surf - env%t_soil_top > 2.0_wp,      &
                      flux(1)%t_surf - env%t_soil_top)
   end subroutine test_stack_water

   !--- The litter as ground_surface_exchange builds it, with the water passing through.
   subroutine stack_nodes(env, node)
      type(surface_env_t),  intent(in)  :: env
      type(surface_node_t), intent(out) :: node(1)
      node(1)%dry_cap     = env%porous(LITTER_LAYER)%dry_cap
      node(1)%on_curve    = .true.
      node(1)%depth       = env%porous(LITTER_LAYER)%depth
      node(1)%curve       = env%porous(LITTER_LAYER)%curve
      node(1)%water       = env%porous(LITTER_LAYER)%water
      node(1)%energy      = env%porous(LITTER_LAYER)%energy
      node(1)%temp        = env%porous(LITTER_LAYER)%temp
      node(1)%fliq        = env%porous(LITTER_LAYER)%fliq
      node(1)%emiss       = env%porous(LITTER_LAYER)%emiss
      node(1)%rad         = env%sw_surface(LITTER_LAYER)                                                     &
                            + node(1)%emiss * (env%lw_down - stefan_boltzmann * node(1)%temp ** 4)
      node(1)%vapour_held = .true.
      node(1)%area        = 1.0_wp
      node(1)%g_below     = conductance_in_series(env%porous(LITTER_LAYER)%resistance, env%r_soil_top)
      node(1)%t_below     = env%t_soil_top
      node(1)%q_in        = env%free_down * internal_energy_liquid(env%free_temp)
      node(1)%m_out       = env%porous(LITTER_LAYER)%down
   end subroutine stack_nodes

   !---~---
   !   13. The ground's exchange across its litter's freezing onset: the state a tundra's late-summer
   ! snowfall left, a thin wet pack over 11 % of the ground on a saturated litter just above the
   ! triple point over the soil, swept from 271 to 275 K in canopy-air temperatures 0.002 K apart,
   ! over which the ground's heat changes by about 0.1 W/m2 a step.
   !---~---
   subroutine test_freezing_onset()
      type(ground_surface_layer_params_t) :: o
      type(surface_env_t)    :: env
      type(store_exchange_t) :: stores
      real(wp) :: h_ground, le_ground, g_top, ground_rad, last, jump
      integer(ik) :: it, fb, i
      print '(a)', 'test_freezing_onset:'
      env%dt          = 900.0_wp
      env%lw_down     = 313.0_wp
      env%rnet_soil   = -3.3_wp
      env%ggnet       = 0.0423_wp
      env%rho_air     = 1.282_wp
      env%cp_cas      = 1008.0_wp
      env%press       = 101325.0_wp
      env%can_shv     = 4.04e-3_wp
      env%t_soil_top  = 276.53_wp
      env%r_soil_top  = 0.042_wp
      env%pack(1)%water        = 1.05_wp
      env%pack(1)%energy       = temp_to_internal_energy(0.0_wp, 1.05_wp, t_3ple, 0.1_wp)
      env%pack(1)%depth = 3.9e-3_wp
      env%water_cover   = 0.113_wp
      env%free_temp = t_3ple
      env%free_down = 9.7e-6_wp
      env%porous(LITTER_LAYER) = porous_env(o, LITTER_LAYER, 292.3_wp / cp_organic, 3.314_wp, 273.33_wp)
      env%porous(LITTER_LAYER)%vapour = 9.49e-6_wp
      env%porous(LITTER_LAYER)%down   = 2.4e-7_wp
      jump = 0.0_wp
      do i = 0, 2000
         env%can_temp = 271.0_wp + 0.002_wp * real(i, wp)
         call ground_surface_exchange(env, h_ground, le_ground, g_top, ground_rad, stores, it, fb)
         if (i > 0) jump = max(jump, abs(h_ground + le_ground - last))
         last = h_ground + le_ground
      end do
      call check_true('the freezing onset: the ground''s heat to the canopy air is continuous', jump < 0.5_wp, jump)
   end subroutine test_freezing_onset

   !---~---
   !   14. A pack of 0.2 g/m2 at 268 K over 0.6 of the ground, under canopy air at 270 K and 30 %
   ! of its saturation through a bare ground's conductance: its live vapour would take its water
   ! many times over within the step, so it is held at what empties the pack.
   !---~---
   subroutine test_whole_sublimation()
      real(wp), parameter :: SWE = 2.0e-4_wp, DT = 900.0_wp, COVER = 0.6_wp   ! [kg/m2], [s], [-]
      type(surface_layer_t) :: snow
      type(surface_env_t)       :: env
      type(water_material_t)    :: p
      real(wp) :: e0, gain, vapour, g_top
      print '(a)', 'test_whole_sublimation:'
      call cold_env(env)
      env%can_temp = 270.0_wp
      env%can_shv  = 0.3_wp * sat_specific_humidity(270.0_wp, env%press)
      env%ggnet    = 0.05_wp
      snow = cold_pack(SWE, 268.0_wp, p)
      e0 = snow%energy
      call snow_step(snow, env, COVER, DT, gain, vapour, g_top)
      call check('whole sublimation: the vapour taken is all the pack held', vapour, SWE, 1.0e-15_wp)
      call check('whole sublimation: the pack holds no water', snow%water, 0.0_wp, 1.0e-18_wp)
      call check('whole sublimation: and none of its energy', snow%energy, 0.0_wp, 1.0e-9_wp * abs(e0))
      call check('whole sublimation: its energy change is what its surroundings gave', snow%energy - e0, gain,     &
                 1.0e-9_wp * abs(e0))
   end subroutine test_whole_sublimation

   !---~---
   !   A node's live vapour is the saturating flux of the water it holds (supply_limit): over the step
   ! it never takes more than the node holds, it rises with the water and is zero for none. The stack
   ! solves onto that curve (Newton retakes the tangent at each iterate), so a trace of water under
   ! 4 kW/m2 of radiation, whose flux the start temperature's tangent would carry far past the water,
   ! gives what it holds or less, with the flux the curve's at the solution's temperature, and the
   ! stack converges without the sweeps.
   !---~---
   subroutine test_vapour_supply_limit()
      real(wp), parameter :: DT = 900.0_wp
      type(surface_env_t)    :: env
      type(water_material_t) :: p
      type(surface_node_t)   :: node(1)
      type(node_flux_t)      :: flux(1)
      real(wp)    :: water(5), taken(5), rad
      integer(ik) :: i, irad, it, fb, nfb
      real(wp)    :: given
      print '(a)', 'test_vapour_supply_limit:'
      call cold_env(env)
      env%dt       = DT
      env%can_temp = 270.0_wp
      env%can_shv  = 0.3_wp * sat_specific_humidity(270.0_wp, env%press)
      env%ggnet    = 0.05_wp
      water = [1.0e-2_wp, 1.0e-4_wp, 1.0e-6_wp, 1.0e-8_wp, 1.0e-10_wp]
      do i = 1_ik, 5_ik
         node(1) = surface_node_t()
         node(1)%water  = water(i)
         node(1)%energy = temp_to_internal_energy(0.0_wp, water(i), 268.0_wp, 0.0_wp)
         node(1)%area   = 0.6_wp
         node(1)%emiss  = p%emissivity
         call internal_energy_to_temp(node(1)%energy, node(1)%water, 0.0_wp, node(1)%temp, node(1)%fliq)
         node(1)%rad    = node(1)%emiss * (env%lw_down - stefan_boltzmann * node(1)%temp ** 4)
         node(1)%g_below = 0.0_wp
         call surface_stack_balance(node, 1_ik, env, flux, it, fb)
         taken(i) = flux(1)%w_flux * DT
         call check_true('supply limit: a node gives no more vapour than it holds', taken(i) <= water(i) * (1.0_wp + 1.0e-9_wp), &
                         taken(i))
      end do
      call check_true('supply limit: the vapour given rises with the water held',                                  &
                      all(taken(1:4) >= taken(2:5)), taken(1))
      call check_true('supply limit: a node with a trace of water gives a trace', taken(5) <= 1.0e-10_wp * (1.0_wp + 1.0e-9_wp), &
                      taken(5))
      nfb = 0_ik
      do i = 1_ik, 5_ik
         do irad = 1_ik, 8_ik
            rad = 500.0_wp * real(irad, wp)
            node(1) = surface_node_t()
            node(1)%water  = water(i)
            node(1)%energy = temp_to_internal_energy(0.0_wp, water(i), 268.0_wp, 0.0_wp)
            node(1)%area   = 0.6_wp
            node(1)%emiss  = p%emissivity
            call internal_energy_to_temp(node(1)%energy, node(1)%water, 0.0_wp, node(1)%temp, node(1)%fliq)
            node(1)%rad    = rad
            node(1)%g_below = 0.0_wp
            call surface_stack_balance(node, 1_ik, env, flux, it, fb)
            nfb = nfb + fb
            given = flux(1)%w_flux * DT
            call check_true('supply limit: a steep tangent still gives no more than the node holds',            &
                            given <= water(i) * (1.0_wp + 1.0e-9_wp), given)
         end do
      end do
      call check_true('supply limit: the stack solves onto the curve without the sweeps', nfb == 0_ik, real(nfb, wp))
   end subroutine test_vapour_supply_limit

   !---~---
   !   15. A layer holding 3 kg/m2 takes a step's exchange, 1 kJ/m2 in and 0.5 kg/m2 of vapour out;
   ! then 0.2 kg/m2 of deposition; then gives all it holds and a round-off more.
   !---~---
   subroutine test_layer_exchange()
      type(surface_layer_t) :: layer
      print '(a)', 'test_layer_exchange:'
      layer = surface_layer_t(water=3.0_wp, energy=1.2e6_wp)
      call commit_surface_layer_exchange(layer, 1.0e3_wp, 0.5_wp)
      call check('layer exchange: it gives its vapour', layer%water, 2.5_wp, 1.0e-15_wp)
      call check('layer exchange: and takes its energy', layer%energy, 1.2e6_wp + 1.0e3_wp, 1.0e-9_wp)
      call commit_surface_layer_exchange(layer, 0.0_wp, -0.2_wp)
      call check('layer exchange: deposition adds to it', layer%water, 2.7_wp, 1.0e-15_wp)
      call commit_surface_layer_exchange(layer, 0.0_wp, layer%water * (1.0_wp + 4.0_wp * epsilon(1.0_wp)))
      call check('layer exchange: a round-off more than it holds leaves none', layer%water, 0.0_wp, 0.0_wp)
   end subroutine test_layer_exchange

   !---~---
   !   The litter's partial cover (porous_layer_cover): over half a cover the litter and the bare
   ! soil each exchange over their exposed shares and the ground's energy closes; a litter whose
   ! matter goes to nothing leaves the ground's exchange as bare soil's, so the layer comes and
   ! goes continuously.
   !---~---
   subroutine test_partial_litter()
      real(wp), parameter :: THIN = 1.0e-6_wp   ! [kg/m2] a trace of litter
      type(ground_surface_layer_params_t) :: o
      type(surface_env_t)    :: env, bare
      real(wp) :: h_ground, le_ground, g_top, ground_rad, h_b, le_b, g_b, rad_b
      type(store_exchange_t) :: stores
      integer(ik) :: it_stack, fb_stack
      print '(a)', 'test_partial_litter:'
      call cold_env(env)
      env%dt         = 900.0_wp
      env%can_temp   = 290.0_wp
      env%t_soil_top = 295.0_wp
      env%ggnet      = 0.03_wp
      env%cp_cas     = 1008.0_wp
      env%rnet_soil  = 150.0_wp
      env%sw_surface(LITTER_LAYER) = 200.0_wp
      env%lw_down    = stefan_boltzmann * 285.0_wp ** 4
      env%water_cover    = 0.0_wp
      bare = env
      call ground_surface_exchange(bare, h_b, le_b, g_b, rad_b, stores, it_stack, fb_stack)
      !--- Half a cover of 200 g/m2 of litter: the ground's energy closes over the two shares.
      env%porous(LITTER_LAYER) = porous_env(o, LITTER_LAYER, 0.2_wp, 0.1_wp, 293.0_wp)
      env%porous_cover(LITTER_LAYER) = 0.5_wp
      call ground_surface_exchange(env, h_ground, le_ground, g_top, ground_rad, stores, it_stack, fb_stack)
      call check('half a litter cover: the ground''s energy closes', ground_rad - h_ground - le_ground - g_top,      &
                 sum(stores%energy_in(1:N_SURFACE_STORE)), 1.0e-9_wp)
      call check_true('half a litter cover: the bare half still takes the soil''s radiation',                       &
                      ground_rad > 0.5_wp * env%rnet_soil, ground_rad)
      !--- A trace of litter, at its cover by the law: the ground is the bare soil's.
      env%porous(LITTER_LAYER) = porous_env(o, LITTER_LAYER, THIN, 0.0_wp, env%t_soil_top)
      env%porous_cover(LITTER_LAYER) = porous_layer_cover(THIN, o%porous(LITTER_LAYER)%area_per_mass,               &
                                                          o%porous(LITTER_LAYER)%clumping)
      call ground_surface_exchange(env, h_ground, le_ground, g_top, ground_rad, stores, it_stack, fb_stack)
      call check('a trace of litter: the bare soil''s radiation', ground_rad, rad_b, 1.0e-2_wp)
      call check('a trace of litter: the bare soil''s sensible heat', h_ground, h_b, 1.0e-2_wp)
      call check('a trace of litter: the bare soil''s heat into the soil', g_top, g_b, 1.0e-2_wp)
   end subroutine test_partial_litter

   !---~---
   !   18. A layer a sublimating pack left with round-off water (1e-13 kg/m2) and an energy residual
   ! of either sign has a meaningless temperature, millions of kelvin either way: the stage must not
   ! read it (a Debug build stops on the overflow it would make), and must keep its water and
   ! energy. Alone it is a film at the node's temperature, its energy handed to the node
   ! (film_heat); under a real layer it fuses into the layer.
   !---~---
   subroutine test_roundoff_layer()
      type(water_material_t)  :: p
      type(water_stage_out_t) :: st
      type(surface_layer_t)   :: pack(N_WATER_MAX)
      real(wp), parameter :: DT = 900.0_wp, W_TINY = 1.0e-13_wp
      real(wp) :: resid(2), w0, e0
      integer(ik) :: n, c, j
      print '(a)', 'test_roundoff_layer:'
      resid = [1.0e-3_wp, -1.0e-3_wp]
      do c = 1, 2
         pack = surface_layer_t()
         pack(1) = cold_pack(W_TINY, 268.0_wp, p)
         pack(1)%energy = pack(1)%energy + resid(c)
         pack(1)%grain = 400.0e-6_wp
         call internal_energy_to_temp(pack(1)%energy, pack(1)%water, 0.0_wp, pack(1)%temp, pack(1)%fliq)
         call check_true('the residual makes the temperature meaningless', abs(pack(1)%temp - 270.0_wp) > 1.0e5_wp, pack(1)%temp)
         w0 = pack(1)%water
         e0 = pack(1)%energy
         n  = 1_ik
         call water_layer_stage(0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 265.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, DT, &
                                p, tables, MIN_DEPTH, 270.0_wp, 0.0_wp, NODE_DEPTH, pack, n, st)
         call check_true('alone it is a film, no layer', n == 1_ik .and. .not. st%is_layer, real(n, wp))
         call check('the film is at the node''s temperature', pack(1)%temp, 270.0_wp, 1.0e-9_wp)
         call check('its water is kept', pack(1)%water + st%free%water, w0, 0.0_wp)
         call check('its energy is kept, less the heat the node gave',                                      &
                    pack(1)%energy + st%free%energy - st%film_heat, e0, 1.0e-12_wp)
         !--- Under a real layer.
         pack = surface_layer_t()
         pack(1) = cold_pack(W_TINY, 268.0_wp, p)
         pack(1)%energy = pack(1)%energy + resid(c)
         pack(1)%grain = 400.0e-6_wp
         pack(2) = cold_pack(20.0_wp, 262.0_wp, p)
         pack(2)%grain = 400.0e-6_wp
         call internal_energy_to_temp(pack(1)%energy, pack(1)%water, 0.0_wp, pack(1)%temp, pack(1)%fliq)
         w0 = sum(pack(1:2)%water)
         e0 = sum(pack(1:2)%energy)
         n  = 2_ik
         call water_layer_stage(0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 265.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, DT, &
                                p, tables, MIN_DEPTH, 270.0_wp, 0.0_wp, NODE_DEPTH, pack, n, st)
         call check('under a real layer the water is kept', sum(pack(1:n)%water) + st%free%water, w0, 1.0e-12_wp)
         call check('and the energy', sum(pack(1:n)%energy) + st%free%energy, e0, 1.0e-9_wp)
         do j = 1_ik, n
            call check_true('no layer is left with round-off water', pack(j)%water > 1.0e-6_wp, pack(j)%water)
         end do
      end do
   end subroutine test_roundoff_layer

   !---~---
   !   17. The layering. A cold pack of 250 kg/m2 at 250 kg/m3, 1 m in one layer as an older file
   ! holds it, settles over a dry step into CLM5's layering; 2 kg/m2 of snow on a 0.1 m layer of
   ! old grains is a new top layer whose grains are new snow's, the old layer splitting below it
   ! at its target; 0.005 kg/m2 of snow on the same pack, 0.02 mm, joins the top layer.
   !---~---
   subroutine test_pack_layering()
      type(water_material_t)  :: p
      type(water_stage_out_t) :: st
      type(surface_layer_t)   :: pack(N_WATER_MAX)
      real(wp), parameter :: R_OLD = 400.0e-6_wp, T_AIR = 263.0_wp, DT = 900.0_wp
      real(wp) :: want(5), r_new, w0, e0, h_rain, h_snow
      integer(ik) :: n, j
      print '(a)', 'test_pack_layering:'
      h_rain = internal_energy_liquid(T_AIR)
      h_snow = internal_energy_ice(T_AIR)
      !--- 1 m in one layer: 0.02, 0.05, 0.11, 0.23 m and the rest, 0.59 m.
      pack    = surface_layer_t()
      pack(1) = cold_pack(250.0_wp, 260.0_wp, p)
      pack(1)%grain = R_OLD
      w0 = pack(1)%water
      e0 = pack(1)%energy
      n  = 1_ik
      call water_layer_stage(0.0_wp, 0.0_wp, h_rain, h_snow, T_AIR, 0.0_wp, 0.0_wp, 0.0_wp, DT, &
                             still(p), held, MIN_DEPTH, 268.0_wp, 0.0_wp, NODE_DEPTH, pack, n, st)
      want = [0.02_wp, 0.05_wp, 0.11_wp, 0.23_wp, 0.59_wp]
      call check_true('a metre settles into five layers', n == 5_ik, real(n, wp))
      do j = 1_ik, min(n, 5_ik)
         call check('the layer''s depth is its target', pack(j)%depth, want(j), 1.0e-12_wp)
         call check('each at the old grains', pack(j)%grain, R_OLD, 0.0_wp)
      end do
      call check('the water kept', sum(pack(1:n)%water) + st%free%water, w0, 1.0e-10_wp)
      call check('the energy kept', sum(pack(1:n)%energy) + st%free%energy, e0, 1.0e-3_wp)
      !--- 2 kg/m2 of snow (8 mm) on 25 kg/m2 (0.1 m): a new top layer; the old one, second, over 0.075 m: 0.05 + 0.05 m.
      pack    = surface_layer_t()
      pack(1) = cold_pack(25.0_wp, 260.0_wp, p)
      pack(1)%grain = R_OLD
      w0 = pack(1)%water + 2.0_wp
      e0 = pack(1)%energy + 2.0_wp * internal_energy_ice(T_AIR)
      n  = 1_ik
      call water_layer_stage(0.0_wp, 2.0_wp / DT, h_rain, h_snow, T_AIR, 0.0_wp, 0.0_wp, 0.0_wp, DT, &
                             still(p), held, MIN_DEPTH, 268.0_wp, 0.0_wp, NODE_DEPTH, &
                             pack, n, st)
      r_new = new_snow_radius(T_AIR, p%new_snow_radius_cold, p%new_snow_radius_warm, p%new_snow_radius_temp_cold)
      call check_true('the snowfall is a layer of its own', n == 3_ik, real(n, wp))
      call check('the new layer''s grains are new snow''s', pack(1)%grain, r_new, 0.0_wp)
      call check('the new layer is the snowfall at its density', pack(1)%depth,                                &
                 2.0_wp / fresh_snow_density(T_AIR, 0.0_wp, p), 1.0e-15_wp)
      call check('the old top at its target', pack(2)%depth, 0.05_wp, 1.0e-12_wp)
      call check('the old grains below', pack(3)%grain, R_OLD, 0.0_wp)
      call check('the water kept', sum(pack(1:n)%water) + st%free%water, w0, 1.0e-10_wp)
      call check('the energy kept', sum(pack(1:n)%energy) + st%free%energy, e0, 1.0e-3_wp)
      !--- A dusting, 0.005 kg/m2, too thin to stand alone: into the top layer, the grains by their surface.
      pack    = surface_layer_t()
      pack(1) = cold_pack(5.0_wp, 260.0_wp, p)
      pack(1)%grain = R_OLD
      n  = 1_ik
      call water_layer_stage(0.0_wp, 0.005_wp / DT, h_rain, h_snow, T_AIR, 0.0_wp, 0.0_wp, 0.0_wp, DT, &
                             still(p), held, MIN_DEPTH, 268.0_wp, 0.0_wp, NODE_DEPTH, &
                             pack, n, st)
      call check_true('a dusting joins the top layer', n == 1_ik, real(n, wp))
      call check('its grains mixed by their surface', pack(1)%grain,                                            &
                 grain_radius_mix(5.0_wp, R_OLD, 0.005_wp, r_new), 1.0e-18_wp)
      call check('the water kept', pack(1)%water + st%free%water, 5.005_wp, 1.0e-12_wp)
      !--- 2 kg/m2 of water over 10 kg/m2 of cold snow (0.04 m): it passes down and freezes there, the top gone.
      pack    = surface_layer_t()
      pack(1)%water  = 2.0_wp
      pack(1)%energy = 2.0_wp * internal_energy_liquid(274.0_wp)
      pack(2) = cold_pack(10.0_wp, 250.0_wp, p)
      pack(2)%grain = R_OLD
      w0 = pack(1)%water + pack(2)%water
      e0 = pack(1)%energy + pack(2)%energy
      n  = 2_ik
      call water_layer_stage(0.0_wp, 0.0_wp, h_rain, h_snow, T_AIR, 0.0_wp, 0.0_wp, 0.0_wp, DT, &
                             still(p), held, MIN_DEPTH, 268.0_wp, 0.0_wp, NODE_DEPTH, pack, n, st)
      call check_true('a top of liquid alone passes it down and is gone', n == 1_ik, real(n, wp))
      call check_true('some of it freezes there', water_layer_ice(pack(1)) > 10.0_wp, water_layer_ice(pack(1)))
      call check('the snow below takes the ice that freezes in it at refrozen grains', pack(1)%grain,               &
                 refrozen_grain_radius(R_OLD, 10.0_wp, water_layer_ice(pack(1)), p%refrozen_radius), 1.0e-17_wp)
      call check('the water kept', pack(1)%water + st%free%water, w0, 1.0e-12_wp)
      call check('the energy kept', pack(1)%energy + st%free%energy, e0, 1.0e-6_wp)
      !--- No bottoms listed (layer_bottoms = []): a metre stays one layer, and snow on it joins it.
      p%n_layer_bottoms = 0_ik
      pack    = surface_layer_t()
      pack(1) = cold_pack(250.0_wp, 260.0_wp, p)
      pack(1)%grain = R_OLD
      n  = 1_ik
      call water_layer_stage(0.0_wp, 2.0_wp / DT, h_rain, h_snow, T_AIR, 0.0_wp, 0.0_wp, 0.0_wp, DT, &
                             still(p), held, MIN_DEPTH, 268.0_wp, 0.0_wp, NODE_DEPTH, &
                             pack, n, st)
      call check_true('no bottoms: one layer', n == 1_ik, real(n, wp))
      call check('the snow joined it', pack(1)%water + st%free%water, 252.0_wp, 1.0e-10_wp)
      call check('its grains mixed by their surface', pack(1)%grain, grain_radius_mix(250.0_wp, R_OLD, 2.0_wp, r_new), &
                 1.0e-15_wp)
   end subroutine test_pack_layering

   !---~---
   !   The layers split and fuse without losing anything (water_layer_stage's settling, with nothing
   ! falling and nothing freed): a pack of 100 kg/m2 in one layer splits into the shipped layering,
   ! each piece at the layer's temperature and grains, and a thin second layer fuses into its nearer
   ! neighbour; in both the pack's water, energy and matrix depth are the sums they
   ! were, to round-off.
   !---~---
   subroutine test_pack_split_fuse()
      real(wp), parameter :: R_OLD = 400.0e-6_wp
      type(water_material_t)  :: p
      type(water_stage_out_t) :: st
      type(surface_layer_t)   :: pack(N_WATER_MAX), before
      real(wp), parameter :: DEPTH5(5) = [0.02_wp, 0.005_wp, 0.05_wp, 0.11_wp, 0.23_wp]   ! [m]
      real(wp) :: w_ref, e_ref, d_ref
      integer(ik) :: n, j
      print '(a)', 'test_pack_split_fuse:'
      !--- 0.4 m in one layer splits into 0.02, 0.05, 0.11 and 0.22 m.
      pack    = surface_layer_t()
      pack(1) = cold_pack(100.0_wp, 258.0_wp, p)
      pack(1)%grain = R_OLD
      before  = pack(1)
      n = 1_ik
      call stage_pack(0.0_wp, 0.0_wp, 258.0_wp, 0.0_wp, 0.0_wp, 900.0_wp, p, MIN_DEPTH, 258.0_wp, 0.0_wp, pack, n, st)
      call check_true('a 0.4 m layer splits into four', n == 4_ik, real(n, wp))
      call check('the split keeps the water', sum(pack(1:n)%water) + st%free%water, before%water, 1.0e-12_wp * before%water)
      call check('the split keeps the energy', sum(pack(1:n)%energy) + st%free%energy, before%energy,           &
                 1.0e-12_wp * abs(before%energy))
      call check('the split keeps the matrix depth', sum(pack(1:n)%depth), before%depth, 1.0e-12_wp)
      do j = 1_ik, n
         call check('each piece is at the layer''s temperature', pack(j)%temp, 258.0_wp, 1.0e-6_wp)
         call check('each piece has the layer''s grains', pack(j)%grain, R_OLD, 0.0_wp)
         call check('each piece has the layer''s density', pack(j)%water / pack(j)%depth, RHO_PACK, 1.0e-9_wp * RHO_PACK)
      end do
      !---~---
      !   Five layers of 0.02, 0.005, 0.05, 0.11 and 0.23 m, the thin second one 7 K warmer than the
      ! top one: it is thinner than half the layer above's target, so it fuses with its neighbour of
      ! the nearer grains (the top layer), and the four that stay are the shipped layering. They hold
      ! all five's water, energy and matrix depth, and the fused layer's temperature lies between
      ! the two it was made of.
      !---~---
      pack = surface_layer_t()
      n = 5_ik
      do j = 1_ik, n
         pack(j) = cold_pack(RHO_PACK * DEPTH5(j), 255.0_wp + merge(7.0_wp, 0.0_wp, j == 2_ik), p)
         pack(j)%grain = R_OLD
         if (j > 2_ik) pack(j)%grain = 2.0_wp * R_OLD
      end do
      before = pack(1)
      w_ref = sum(pack(1:n)%water)
      e_ref = sum(pack(1:n)%energy)
      d_ref = sum(pack(1:n)%depth)
      call stage_pack(0.0_wp, 0.0_wp, 258.0_wp, 0.0_wp, 0.0_wp, 900.0_wp, p, MIN_DEPTH, 258.0_wp, 0.0_wp, pack, n, st)
      call check_true('the thin layer fuses (one layer fewer)', n == 4_ik, real(n, wp))
      call check_true('the fused layer is between the two it was made of', pack(1)%temp > 255.0_wp .and. pack(1)%temp < 262.0_wp, &
                      pack(1)%temp)
      call check('the fuse keeps the water', sum(pack(1:n)%water) + st%free%water, w_ref, 1.0e-12_wp * w_ref)
      call check('the fuse keeps the energy', sum(pack(1:n)%energy) + st%free%energy, e_ref, 1.0e-12_wp * abs(e_ref))
      call check('the fuse keeps the matrix depth', sum(pack(1:n)%depth), d_ref, 1.0e-12_wp)
   end subroutine test_pack_split_fuse

end program test_surface
