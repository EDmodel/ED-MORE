! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_ground_surface_lib -- the laws of the ground's surface layers and of the porous media
! below and among them (docs/science/ground_surface_layers.md,
! docs/science/soil_biophysics.md):
!   * a porous medium's phase (soil, litter): its temperature and liquid share from its
!     energy on its freezing curve, and back;
!   * a porous layer's depth, the water it holds saturated, the matter that makes a layer, and
!     its thermal resistance as it dries from its top;
!   * the water layer (snow, ice and ponded water): the liquid its ice holds and the free water
!     beyond, its depth over its ice matrix, its matrix's depth as snow falls, water freezes and
!     ice leaves, its cover of the ground, its albedo, and its thermal resistance; its ice
!     grains' radius as snow falls, as layers mix and as water freezes in them;
!   * the layers together: the share of the ground each one is exposed over, from their covers;
!   * the bare soil: its albedo, by its colour and its top layer's water.
! Laws only: every routine takes its parameters as numbers, so the configuration, the state,
! the fast loop and the slow operators can all call them.
!---~---
module ed_ground_surface_lib
   use ed_kinds,         only : wp, ik
   use ed_constants,     only : rho_h2o, rho_ice, cp_liq, cp_ice, tsupercool_liq, t_3ple, tiny_num, k_water,     &
                               latent_heat_fusion, t_kelvin
   use ed_therm_lib,     only : internal_energy_liquid
   use ed_soil_hydr_lib, only : soil_layer_curve_t, soil_liquid_capacity, soil_head_to_theta, PSI_AIR_DRY
   use ed_numerics,      only : exp_minus_one
   implicit none
   private

   !--- A porous medium's phase.
   public :: porous_layer_temp, porous_energy_state, porous_layer_energy, porous_energy_at_temp
   public :: film_on_porous_layer
   !--- A porous layer of the ground's surface.
   public :: porous_layer_depth, porous_layer_capacity, porous_layer_fill, porous_layer_resistance
   public :: porous_layer_matter, shared_matric_head
   !--- The water layer.
   public :: water_layer_free_water, surface_layer_total_depth, matrix_depth_update
   public :: water_layer_bulk_density
   public :: water_layer_cover, water_layer_albedo, water_layer_optics_shares, water_layer_resistance
   public :: snow_matrix_conductivity, new_snow_radius, grain_radius_mix, refrozen_grain_radius, new_snow_density
   !--- The layers together.
   public :: exposed_shares, porous_layer_cover
   !--- The bare soil.
   public :: soil_surface_albedo

   !---~---
   !   The inversion of a porous medium's energy on its freezing curve: the most Newton steps,
   ! and the temperature step [K] below which it has converged. Numerical choices: the Newton is
   ! safeguarded by bisection, which alone closes a 300 K bracket to 1e-10 K in 42 halvings, and
   ! 1e-10 K is far inside the stack's own tolerance (STACK_TEMP_TOL, 1e-8 K).
   !---~---
   integer(ik), parameter :: PHASE_TEMP_ITER_MAX = 60_ik
   real(wp),    parameter :: PHASE_TEMP_TOL      = 1.0e-10_wp
   !---~---
   !   The search for the head the top soil layer and new porous matter share (shared_matric_head):
   ! its first step down [m], its most tenfold steps (past the air-dry head, where it stops), and
   ! its most halvings. Numerical choices: the root lies far inside them.
   !---~---
   real(wp),    parameter :: HEAD_STEP_MIN    = 1.0e-3_wp
   integer(ik), parameter :: HEAD_BRACKET_MAX = 12_ik
   integer(ik), parameter :: HEAD_BISECT_MAX  = 60_ik

contains

   !--- A porous medium's phase.

   !---~---
   !   One porous layer's temperature and liquid fraction from its internal energy and water
   ! content, on its freezing curve (soil_liquid_capacity; docs/science/soil_biophysics.md,
   ! "Frozen soil", eq. (15)): all liquid at and above t_3ple, or below it while the curve
   ! holds the layer's water; below that the liquid the curve holds at the temperature, the rest
   ! ice. Water a layer stores beyond saturation freezes at t_3ple itself, where the curve holds
   ! theta_sat, so an energy between the curve's there and the all-liquid one sits at t_3ple.
   ! The energy rises with the temperature, and a partly frozen layer is warmer than its
   ! all-liquid temperature and colder than its all-ice one and t_3ple, so Newton's iterates are
   ! kept inside that bracket. Newton starts at the bracket's top, or at first_temp where that
   ! lies inside it: a temperature near the root, such as the layer's at the step's start, from
   ! which it takes an iteration or two where from the top it takes several.
   !---~---
   elemental pure subroutine porous_layer_temp(energy, theta, dry_heat_capacity, curve, temp, fliq, first_temp)
      real(wp),                 intent(in)  :: energy              ! [J/m3]   internal energy
      real(wp),                 intent(in)  :: theta               ! [m3/m3]  water content
      real(wp),                 intent(in)  :: dry_heat_capacity   ! [J/m3/K] heat capacity of the dry medium
      type(soil_layer_curve_t), intent(in)  :: curve               ! the layer's retention curve
      real(wp),                 intent(out) :: temp                ! [K]      temperature
      real(wp),                 intent(out) :: fliq                ! [-]      liquid fraction of the water
      real(wp), optional,       intent(in)  :: first_temp          ! [K]      where Newton starts, inside the bracket
      real(wp) :: de
      call porous_energy_state(energy, theta, dry_heat_capacity, curve, temp, fliq, de, first_temp)
   end subroutine porous_layer_temp

   !---~---
   !   porous_layer_temp, with the apparent heat capacity de [J/m3/K] at the temperature found
   ! (porous_energy_at_temp's), which a Newton on the energy reads.
   !---~---
   elemental pure subroutine porous_energy_state(energy, theta, dry_heat_capacity, curve, temp, fliq, de, first_temp)
      real(wp),                 intent(in)  :: energy, theta, dry_heat_capacity   ! as porous_layer_temp's
      type(soil_layer_curve_t), intent(in)  :: curve
      real(wp),                 intent(out) :: temp, fliq, de      ! [K], [-], [J/m3/K]
      real(wp), optional,       intent(in)  :: first_temp          ! [K] as porous_layer_temp's
      real(wp)    :: wmass, theta_liq, dtheta, lo, hi, e, step
      integer(ik) :: it
      wmass = theta * rho_h2o
      temp  = (energy + wmass * cp_liq * tsupercool_liq) / (dry_heat_capacity + wmass * cp_liq)
      fliq  = 1.0_wp
      de    = dry_heat_capacity + wmass * cp_liq
      if (wmass <= 0.0_wp .or. temp >= t_3ple) return        ! dry, or liquid at and above t_3ple
      call soil_liquid_capacity(curve, temp, theta_liq, dtheta)
      if (theta_liq >= theta) return                         ! the curve holds all of it: all liquid
      !--- At t_3ple, between the curve's energy there and the all-liquid one.
      call porous_energy_at_temp(t_3ple, theta, dry_heat_capacity, curve, e, de, fliq)
      if (energy >= e) then
         temp = t_3ple
         fliq = (energy - (dry_heat_capacity + wmass * cp_ice) * t_3ple)                                   &
                / (wmass * (internal_energy_liquid(t_3ple) - cp_ice * t_3ple))
         return
      end if
      lo = temp
      hi = min(t_3ple, energy / (dry_heat_capacity + wmass * cp_ice))
      temp = hi
      if (present(first_temp)) then
         if (first_temp > lo .and. first_temp < hi) temp = first_temp
      end if
      do it = 1_ik, PHASE_TEMP_ITER_MAX
         call porous_energy_at_temp(temp, theta, dry_heat_capacity, curve, e, de, fliq)
         if (e > energy) then
            hi = temp
         else
            lo = temp
         end if
         step = (energy - e) / de
         if (temp + step <= lo .or. temp + step >= hi) step = 0.5_wp * (lo + hi) - temp   ! bisect
         temp = temp + step
         if (abs(step) < PHASE_TEMP_TOL) exit
      end do
      call porous_energy_at_temp(temp, theta, dry_heat_capacity, curve, e, de, fliq)
   end subroutine porous_energy_state

   !---~---
   !   The inverse: one porous layer's internal energy [J/m3] at a temperature, with the liquid
   ! its freezing curve holds there.
   !---~---
   elemental pure function porous_layer_energy(temp, theta, dry_heat_capacity, curve) result(energy)
      real(wp),                 intent(in) :: temp, theta, dry_heat_capacity   ! [K], [m3/m3], [J/m3/K]
      type(soil_layer_curve_t), intent(in) :: curve
      real(wp) :: energy, de, fliq
      call porous_energy_at_temp(temp, theta, dry_heat_capacity, curve, energy, de, fliq)
   end function porous_layer_energy

   !---~---
   !   A porous layer's internal energy [J/m3] at a temperature, its slope, the apparent heat
   ! capacity [J/m3/K] (the sensible heat and the latent heat of the liquid the curve frees per
   ! kelvin), and its liquid fraction: all liquid above t_3ple, and at t_3ple the bottom of the
   ! plateau on which water stored beyond saturation freezes.
   !---~---
   elemental pure subroutine porous_energy_at_temp(temp, theta, dry_heat_capacity, curve, e, de, fliq)
      real(wp),                 intent(in)  :: temp, theta, dry_heat_capacity   ! [K], [m3/m3], [J/m3/K]
      type(soil_layer_curve_t), intent(in)  :: curve
      real(wp),                 intent(out) :: e, de, fliq                      ! [J/m3], [J/m3/K], [-]
      real(wp) :: wmass, theta_liq, dtheta, dfliq
      wmass = theta * rho_h2o
      fliq  = 1.0_wp
      dfliq = 0.0_wp
      if (wmass > 0.0_wp .and. temp <= t_3ple) then
         call soil_liquid_capacity(curve, temp, theta_liq, dtheta)
         if (theta_liq < theta) then
            fliq  = theta_liq / theta
            dfliq = dtheta / theta
         end if
      end if
      e  = dry_heat_capacity * temp + wmass * (fliq * internal_energy_liquid(temp)                        &
                                             + (1.0_wp - fliq) * cp_ice * temp)
      de = dry_heat_capacity + wmass * (fliq * cp_liq + (1.0_wp - fliq) * cp_ice                          &
                                       + dfliq * (internal_energy_liquid(temp) - cp_ice * temp))
   end subroutine porous_energy_at_temp

   !---~---
   !   A film of water w_film [kg/m2] on a porous layer, the two at one temperature (the water layer's
   ! film rule on a porous layer): their total energy e_total [J/m2] gives the temperature, the film's
   ! liquid fraction and its energy, the film's water on the pure-water law and the layer's on its
   ! freezing curve (porous_layer_temp, with the layer's dry heat capacity dry_cap [J/m2/K], its water
   ! w_layer [kg/m2], its depth [m] and its curve). Below t_3ple the film is ice, a heat capacity
   ! beside the layer's matter; above it both are liquid; between, the two sit at t_3ple and the film
   ! melts first, the layer's water stored beyond saturation after it.
   !---~---
   pure subroutine film_on_porous_layer(e_total, w_film, w_layer, dry_cap, depth, curve, temp, fliq_film, e_film)
      real(wp),                 intent(in)  :: e_total, w_film, w_layer, dry_cap, depth   ! [J/m2], [kg/m2], [kg/m2], [J/m2/K], [m]
      type(soil_layer_curve_t), intent(in)  :: curve
      real(wp),                 intent(out) :: temp, fliq_film, e_film   ! [K], [-], [J/m2]
      real(wp) :: theta, e_ice3, e_liq3, e_bottom3, fl, de
      theta = w_layer / (rho_h2o * depth)
      !--- At t_3ple: the film all ice with the layer at the bottom of its plateau, and both all liquid.
      call porous_energy_at_temp(t_3ple, theta, dry_cap / depth, curve, e_bottom3, de, fl)
      e_bottom3 = e_bottom3 * depth
      e_ice3 = e_bottom3 + w_film * cp_ice * t_3ple
      e_liq3 = dry_cap * t_3ple + (w_layer + w_film) * internal_energy_liquid(t_3ple)
      if (e_total < e_ice3) then
         call porous_layer_temp(e_total / depth, theta, (dry_cap + w_film * cp_ice) / depth, curve, temp, fl)
         fliq_film = 0.0_wp
         e_film    = w_film * cp_ice * temp
      else if (e_total > e_liq3) then
         temp      = (e_total + (w_layer + w_film) * cp_liq * tsupercool_liq) / (dry_cap + (w_layer + w_film) * cp_liq)
         fliq_film = 1.0_wp
         e_film    = w_film * internal_energy_liquid(temp)
      else
         temp   = t_3ple
         e_film = min(w_film * internal_energy_liquid(t_3ple), max(w_film * cp_ice * t_3ple, e_total - e_bottom3))
         fliq_film = 0.0_wp
         if (w_film > 0.0_wp) fliq_film = (e_film - w_film * cp_ice * t_3ple) / (w_film * latent_heat_fusion)
      end if
   end subroutine film_on_porous_layer

   !--- A porous layer of the ground's surface (docs/science/ground_surface_layers.md §1).

   !--- [m] A porous layer's depth: its dry matter [kg/m2] over its material's bulk density [kg/m3].
   elemental real(wp) function porous_layer_depth(matter, bulk_density) result(depth)
      real(wp), intent(in) :: matter, bulk_density
      depth = matter / bulk_density
   end function porous_layer_depth

   !---~---
   !   [kg/m2] The water a porous layer holds saturated: its material's water at saturation
   ! [m3/m3] over its depth, its dry matter [kg/m2] over its bulk density [kg/m3].
   !---~---
   elemental real(wp) function porous_layer_capacity(matter, bulk_density, theta_sat) result(capacity)
      real(wp), intent(in) :: matter, bulk_density, theta_sat
      capacity = theta_sat * rho_h2o * matter / bulk_density
   end function porous_layer_capacity

   !--- [-] The share of its saturation a porous layer's water [kg/m2] fills, at most 1, of its capacity [kg/m2].
   elemental real(wp) function porous_layer_fill(water, capacity) result(fill)
      real(wp), intent(in) :: water, capacity
      fill = min(1.0_wp, water / capacity)
   end function porous_layer_fill

   !---~---
   !   [m2 K/W] A porous layer's thermal resistance top to bottom. It holds its water in its lower
   ! part and dries from its top: its dried top, its depth times the share of saturation its
   ! water does not fill, conducts at the material's dry conductivity, in series with its wet
   ! part at the saturated one [W/m/K].
   !---~---
   elemental real(wp) function porous_layer_resistance(depth, fill, k_dry, k_wet) result(resistance)
      real(wp), intent(in) :: depth, fill, k_dry, k_wet   ! [m], [-], [W/m/K], [W/m/K]
      resistance = depth * ((1.0_wp - fill) / k_dry + fill / k_wet)
   end function porous_layer_resistance

   !---~---
   !   [kg/m2] The dry matter [kg/m2] a porous layer at its bulk density [kg/m3] holds as a layer:
   ! all of it from min_depth [m], none below. Thinner, a film of a few micrometres holds a
   ! fraction of a joule per kelvin and a trace of water, which no balance can carry; its matter
   ! stays where it came from.
   !---~---
   elemental real(wp) function porous_layer_matter(matter, bulk_density, min_depth) result(registered)
      real(wp), intent(in) :: matter, bulk_density, min_depth
      registered = 0.0_wp
      if (bulk_density > 0.0_wp .and. matter >= min_depth * bulk_density) registered = matter
   end function porous_layer_matter

   !---~---
   !   [m] The matric head the top soil layer (its curve top, its liquid th_liq [m3/m3] over its
   ! thickness dz [m]) and the dry matter arriving in the porous layers (arriving [kg/m2], each
   ! layer's on its material's curve at its bulk density [kg/m3]) share once the water the matter
   ! takes has left the soil layer, at head h1 [m] before: the root of what the matter holds at a
   ! head less what the soil layer gives down to it (excess), which falls as the head falls, so the
   ! soil layer is drawn down only to where the two agree, and never below its air-dry head
   ! (PSI_AIR_DRY), where the search stops. Bracketed by tenfold steps down from h1 and halved
   ! geometrically.
   !---~---
   pure real(wp) function shared_matric_head(h1, top, th_liq, dz, curve, arriving, bulk_density) result(h)
      real(wp),                 intent(in) :: h1, th_liq, dz
      type(soil_layer_curve_t), intent(in) :: top, curve(:)
      real(wp),                 intent(in) :: arriving(:), bulk_density(:)
      real(wp)    :: lo, hi, mid
      integer(ik) :: it
      h = h1
      if (.not. any(arriving > 0.0_wp) .or. excess(h1) <= 0.0_wp .or. h1 <= PSI_AIR_DRY) return
      hi = h1
      lo = min(h1, -HEAD_STEP_MIN)
      do it = 1_ik, HEAD_BRACKET_MAX
         if (excess(lo) <= 0.0_wp .or. lo <= PSI_AIR_DRY) exit
         hi = lo
         lo = max(10.0_wp * lo, PSI_AIR_DRY)
      end do
      if (excess(lo) > 0.0_wp) then
         h = lo
         return
      end if
      do it = 1_ik, HEAD_BISECT_MAX
         mid = -sqrt(lo * min(hi, -HEAD_STEP_MIN))
         if (excess(mid) > 0.0_wp) then
            hi = mid
         else
            lo = mid
         end if
      end do
      h = lo
   contains
      !--- [kg/m2] At head hh, what the arriving matter holds less what the top soil layer gives down to hh.
      pure real(wp) function excess(hh)
         real(wp), intent(in) :: hh
         integer(ik) :: k
         excess = -rho_h2o * dz * (th_liq - soil_head_to_theta(top%retention, hh, top%theta_sat, top%theta_res,     &
                                                               top%par_a, top%par_n))
         do k = 1_ik, size(curve, kind=ik)
            excess = excess + soil_head_to_theta(curve(k)%retention, hh, curve(k)%theta_sat, curve(k)%theta_res,    &
                                                 curve(k)%par_a, curve(k)%par_n) * rho_h2o * arriving(k) / bulk_density(k)
         end do
      end function excess
   end function shared_matric_head

   !--- The water layer: snow, ice and ponded water (docs/science/ground_surface_layers.md §1).

   !---~---
   !   [kg/m2] The free water of a water layer of water [kg/m2] at a liquid fraction [-]: the
   ! liquid beyond what its ice holds, where the ice holds holding_frac of the layer's mass
   ! (LEAF-3's 1:9 at 0.1). That is the liquid L less h/(1-h) of the ice I; all the liquid when
   ! there is no ice; none while the ice holds it all.
   !---~---
   elemental real(wp) function water_layer_free_water(water, fliq, holding_frac) result(free)
      real(wp), intent(in) :: water, fliq, holding_frac   ! [kg/m2], [-], [-]
      free = max(0.0_wp, water * (fliq - holding_frac) / max(1.0_wp - holding_frac, tiny_num))
      free = min(free, water)
   end function water_layer_free_water

   !---~---
   !   [m] A surface layer's whole depth: its frame's, or the volume of its ice and liquid where
   ! that is more. Liquid fills the frame's pores first, so rain on snow adds no depth until the
   ! pores are full, and a pond (no frame) is as deep as its water.
   !---~---
   elemental real(wp) function surface_layer_total_depth(depth, ice, liquid) result(total)
      real(wp), intent(in) :: depth, ice, liquid   ! [m] the frame's, [kg/m2], [kg/m2]
      total = max(depth, ice / rho_ice + liquid / rho_h2o)
   end function surface_layer_total_depth

   !---~---
   !   [m] A water layer's ice matrix's depth once its ice went from ice_old to ice_new [kg/m2]
   ! (snow that falls is a layer of its own). Ice that forms fills the matrix's pores first, so
   ! the matrix grows only once they are full; ice lost to melt or vapour leaves at the matrix's
   ! density, so the matrix shrinks in proportion.
   !---~---
   elemental real(wp) function matrix_depth_update(matrix_depth, ice_old, ice_new) result(depth)
      real(wp), intent(in) :: matrix_depth, ice_old, ice_new   ! [m], [kg/m2], [kg/m2]
      depth = matrix_depth
      if (ice_new >= ice_old) then
         depth = max(depth, ice_new / rho_ice)
      else if (ice_old > 0.0_wp) then
         depth = depth * (ice_new / ice_old)
      end if
   end function matrix_depth_update

   !--- [kg/m3] A water layer's bulk density: its water [kg/m2] over its depth [m]; 0 with no depth.
   elemental real(wp) function water_layer_bulk_density(water, depth) result(rho)
      real(wp), intent(in) :: water, depth
      rho = 0.0_wp
      if (depth > 0.0_wp) rho = water / depth
   end function water_layer_bulk_density

   !---~---
   !   [-] The share of the ground a water layer of a depth [m] and bulk density [kg/m3] covers,
   ! tanh(depth / scale) (Niu & Yang 2007): the scale is the ground's roughness [m], the
   ! micro-relief a thin layer has to fill, times scale_factor, and grows with the density over
   ! density_ref by its exponent, so a dense layer covers less of the ground at the same depth. In
   ! the terms of the
   ! canopy's radiation (exposed_shares) the cover is one less the layer's gap fraction seen from
   ! above: thin snow lies in patches, a strongly clumped layer whose gaps close as it deepens,
   ! and the law gives that gap fraction from the depth directly rather than from an area index
   ! and a clumping index.
   !---~---
   elemental real(wp) function water_layer_cover(depth, bulk_density, scale_factor, density_exponent, density_ref, &
                                                 ground_rough) result(cover)
      real(wp), intent(in) :: depth, bulk_density, scale_factor, density_exponent, density_ref, ground_rough
      real(wp) :: scale
      scale = max(scale_factor * ground_rough * (bulk_density / density_ref) ** density_exponent, tiny_num)
      cover = tanh(depth / scale)
   end function water_layer_cover

   !---~---
   !   [-] A water layer's albedo in one band: the water standing above its ice matrix (its share
   ! standing) at standing water's, the rest at its matrix's: snow's over the matrix's porous
   ! share, solid ice's over the rest.
   !---~---
   elemental real(wp) function water_layer_albedo(standing, porous_share, albedo_snow, albedo_ice, albedo_liquid) &
                                                  result(albedo)
      real(wp), intent(in) :: standing, porous_share                 ! [-] (water_layer_optics_shares)
      real(wp), intent(in) :: albedo_snow, albedo_ice, albedo_liquid
      albedo = standing * albedo_liquid                                                                       &
               + (1.0_wp - standing) * (porous_share * albedo_snow + (1.0_wp - porous_share) * albedo_ice)
   end function water_layer_albedo

   !---~---
   !   The shares a water layer's optics weigh (water_layer_albedo), from its ice matrix's depth
   ! [m], its ice and its liquid [kg/m2]: standing, the share of its depth that its ice and liquid
   ! fill beyond the matrix, water standing over it (none in snow whose pores are not full, all of
   ! a pond); and porous_share, snow's share of the matrix: one up to firn's density [kg/m3], none
   ! from the density at which ice closes its pores, linear between.
   !---~---
   elemental subroutine water_layer_optics_shares(matrix_depth, ice, liquid, rho_firn, rho_closeoff, standing,     &
                                                  porous_share)
      real(wp), intent(in)  :: matrix_depth, ice, liquid    ! [m], [kg/m2], [kg/m2]
      real(wp), intent(in)  :: rho_firn, rho_closeoff       ! [kg/m3]
      real(wp), intent(out) :: standing, porous_share       ! [-]
      real(wp) :: depth, rho_matrix
      depth = surface_layer_total_depth(matrix_depth, ice, liquid)
      standing     = 0.0_wp
      porous_share = 0.0_wp
      if (.not. (depth > 0.0_wp)) return
      standing = min(1.0_wp, max(0.0_wp, ice / rho_ice + liquid / rho_h2o - matrix_depth) / depth)
      if (.not. (matrix_depth > 0.0_wp)) return
      rho_matrix   = ice / matrix_depth
      porous_share = min(1.0_wp, max(0.0_wp, (rho_closeoff - rho_matrix) / (rho_closeoff - rho_firn)))
   end subroutine water_layer_optics_shares

   !---~---
   !   [m] The radius of new snow's grains at the air temperature t_air [K] it falls through: r_cold
   ! at and below t_cold, rising linearly to r_warm at 0 C and above (CLM5's ramp).
   !---~---
   elemental real(wp) function new_snow_radius(t_air, r_cold, r_warm, t_cold) result(r)
      real(wp), intent(in) :: t_air, r_cold, r_warm, t_cold   ! [K], [m], [m], [K]
      real(wp) :: x
      x = min(1.0_wp, max(0.0_wp, (t_air - t_cold) / (t_kelvin - t_cold)))
      r = r_cold + (r_warm - r_cold) * x
   end function new_snow_radius

   !---~---
   !   [kg/m3] The density snow falls at, from the air temperature t_air [K] it falls through and
   ! the wind [m/s]. Between t_low and t_high it is rho_min plus coef times the degrees above
   ! t_low to the power expo, and above t_high what it is there (Anderson 1976). Below t_low it
   ! is a quadratic in the degrees below 0 C, x: b x - curvature x^2, zero at 0 C and rho_min at
   ! t_low, which sets b (van Kampenhout et al. 2017, eq. 3), held at its peak, x = b / (2
   ! curvature), from there down (as CLM5's code holds it, about -57.55 C; with no curvature a
   ! line, rising without a peak). The wind packs it by wind_density ((1 + tanh(wind /
   ! wind_scale)) / 2)^wind_exponent (van Kampenhout et al. 2017, eq. 4).
   !---~---
   elemental real(wp) function new_snow_density(t_air, wind, rho_min, coef, expo, t_low, t_high, curvature,      &
                                                wind_density, wind_exponent, wind_scale) result(rho)
      real(wp), intent(in) :: t_air, wind                        ! [K], [m/s]
      real(wp), intent(in) :: rho_min, coef, expo, t_low, t_high ! [kg/m3], [kg/m3/K^expo], [-], [K], [K]
      real(wp), intent(in) :: curvature                          ! [kg/m3/K2]
      real(wp), intent(in) :: wind_density, wind_exponent, wind_scale   ! [kg/m3], [-], [m/s]
      real(wp) :: x, x_low, b
      if (t_air > t_low) then
         rho = rho_min + coef * (min(t_air, t_high) - t_low) ** expo
      else
         x_low = t_kelvin - t_low
         b     = rho_min / x_low + curvature * x_low
         x     = t_kelvin - t_air
         if (curvature > 0.0_wp) x = min(x, b / (2.0_wp * curvature))
         rho = b * x - curvature * x * x
      end if
      rho = rho + wind_density * (0.5_wp * (1.0_wp + tanh(max(wind, 0.0_wp) / wind_scale))) ** wind_exponent
   end function new_snow_density

   !---~---
   !   [m] The grain radius of two water layers' ice mixed, ice_a [kg/m2] of radius r_a and ice_b of
   ! r_b [m]: the mix keeps both one's surface, so its specific surface area, 3 / (rho_ice r), is
   ! their mean by ice mass, and its radius their ice mass over their summed ice-over-radius. Ice
   ! without grains (radius 0) and grains without ice take no part; with no part at all the
   ! radius is the larger one.
   !---~---
   elemental real(wp) function grain_radius_mix(ice_a, r_a, ice_b, r_b) result(r)
      real(wp), intent(in) :: ice_a, r_a, ice_b, r_b
      real(wp) :: mass, surface   ! [kg/m2], [kg/m2/m]: the ice and its surface over 3/rho_ice
      mass    = 0.0_wp
      surface = 0.0_wp
      if (ice_a > 0.0_wp .and. r_a > 0.0_wp) then
         mass    = mass + ice_a
         surface = surface + ice_a / r_a
      end if
      if (ice_b > 0.0_wp .and. r_b > 0.0_wp) then
         mass    = mass + ice_b
         surface = surface + ice_b / r_b
      end if
      r = max(r_a, r_b)
      if (surface > 0.0_wp) r = mass / surface
   end function grain_radius_mix

   !---~---
   !   [m] A water layer's grain radius, grain [m], once its ice went from ice_old to ice_new
   ! [kg/m2]: ice that forms in it, from its liquid or from vapour, has grains of r_refrozen [m],
   ! which mix with its own (grain_radius_mix); ice that melts or sublimates leaves them as they are.
   !---~---
   elemental real(wp) function refrozen_grain_radius(grain, ice_old, ice_new, r_refrozen) result(r)
      real(wp), intent(in) :: grain, ice_old, ice_new, r_refrozen
      r = grain_radius_mix(ice_old, grain, max(ice_new - ice_old, 0.0_wp), r_refrozen)
   end function refrozen_grain_radius

   !---~---
   !   [W/m/K] The thermal conductivity of a water layer's ice matrix at its density [kg/m3]: a
   ! quadratic law in density, k = c(1) + c(2) rho + c(3) rho^2 (Calonne et al. 2011's by
   ! default, fitted from about 100 to 550 kg/m3, 0.15 W/m/K at 250). A denser matrix, up to solid
   ! ice, takes the law beyond its range: about 2.0 at solid ice's density with Calonne's.
   !---~---
   pure real(wp) function snow_matrix_conductivity(rho_matrix, coeffs) result(k)
      real(wp), intent(in) :: rho_matrix   ! [kg/m3]
      real(wp), intent(in) :: coeffs(3)    ! the law's coefficients, constant term first
      k = (coeffs(3) * rho_matrix + coeffs(2)) * rho_matrix + coeffs(1)
   end function snow_matrix_conductivity

   !---~---
   !   [m2 K/W] A water layer's thermal resistance top to bottom: its ice matrix's depth at the
   ! matrix's conductivity [W/m/K], in series with the water standing above the matrix at
   ! liquid water's.
   !---~---
   elemental real(wp) function water_layer_resistance(depth, matrix_depth, k_matrix) result(resistance)
      real(wp), intent(in) :: depth, matrix_depth, k_matrix   ! [m], [m], [W/m/K]
      resistance = max(matrix_depth, tiny_num) / max(k_matrix, tiny_num) + max(0.0_wp, depth - matrix_depth) / k_water
   end function water_layer_resistance

   !---~---
   !   [-] The bare soil's albedo in a band, by its colour and its top layer's water (CLM5,
   ! Lawrence et al. 2018, eq. 2.3.61, after Lawrence & Chase 2007): the saturated soil's, raised
   ! by offset less slope times the water as it dries, up to the dry soil's,
   !     albedo = min(dry, saturated + max(0, offset - slope theta)).
   ! The colour class gives the dry and saturated albedos. At CLM5's offset and slope the soil is
   ! at its saturated albedo from a water content of 0.275 up and brightens as it dries below it,
   ! reaching its dry albedo only when it holds no water in most classes, whose two albedos are
   ! 0.11 apart.
   !---~---
   elemental real(wp) function soil_surface_albedo(theta, dry, saturated, offset, slope) result(albedo)
      real(wp), intent(in) :: theta               ! [m3/m3] the top soil layer's water, ice included
      real(wp), intent(in) :: dry, saturated      ! [-] the class's albedos
      real(wp), intent(in) :: offset              ! [-]
      real(wp), intent(in) :: slope               ! [-/(m3/m3)]
      albedo = min(dry, saturated + max(0.0_wp, offset - slope * theta))
   end function soil_surface_albedo

   !---~---
   !   [-] The cover of a porous layer of dry matter [kg/m2] made of flat pieces of one-sided
   ! area_per_mass [m2/kg], one less its gap fraction seen from above: the pieces' area index
   ! L = area_per_mass matter, clumped by its clumping index (one where the pieces lie at random,
   ! Gregory 1982's residue cover), gives the gap fraction exp(-G clumping L / mu) of a canopy
   ! layer (docs/science/canopy_radiation_transfer.md §2), and flat pieces project G / mu = 1
   ! whatever the direction, so the cover is the same for the sun's beam and the sky's diffuse
   ! light. It vanishes with the layer's matter, at slope clumping area_per_mass.
   !---~---
   elemental real(wp) function porous_layer_cover(matter, area_per_mass, clumping) result(cover)
      real(wp), intent(in) :: matter          ! [kg/m2] dry
      real(wp), intent(in) :: area_per_mass   ! [m2/kg]
      real(wp), intent(in) :: clumping        ! [-]
      cover = -exp_minus_one(-clumping * area_per_mass * matter)
   end function porous_layer_cover

   !---~---
   !   Each layer's exposed share of the ground [-], top down, and the bare soil's: the share on
   ! which a ray looking straight down first meets that layer, the layers' gaps lying at random
   ! over one another, so their gap fractions multiply as a turbid canopy's layers' do
   ! (docs/science/canopy_radiation_transfer.md §1). A layer k of cover c_k (one less its gap
   ! fraction) under gap_above is exposed over
   !     e_k = c_k gap_above prod_{j above k} (1 - c_j),
   ! and the bare soil over what the gaps leave, gap_above prod_j (1 - c_j); with gap_above one,
   ! the shares sum to one. A layer's exposed share is the share of it that the sky and the canopy
   ! air reach, as a canopy's sunlit fraction is the share of its leaves the beam reaches first.
   !---~---
   pure subroutine exposed_shares(n, cover, share, share_bare, gap_above)
      integer(ik),        intent(in)  :: n
      real(wp),           intent(in)  :: cover(n)     ! [-] each layer's cover of what lies beneath it, top down
      real(wp),           intent(out) :: share(n)     ! [-] each layer's exposed share
      real(wp),           intent(out) :: share_bare   ! [-] the bare soil's
      real(wp), optional, intent(in)  :: gap_above    ! [-] the gap fraction above the first layer (1)
      real(wp)    :: gap
      integer(ik) :: k
      gap = 1.0_wp
      if (present(gap_above)) gap = gap_above
      do k = 1_ik, n
         share(k) = cover(k) * gap
         gap      = gap * (1.0_wp - cover(k))
      end do
      share_bare = gap
   end subroutine exposed_shares

end module ed_ground_surface_lib
