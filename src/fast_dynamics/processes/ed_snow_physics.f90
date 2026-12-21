! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_snow_physics -- the snow pack's own processes, which the water layer's stage applies
! before each step (docs/science/ground_surface_layers.md §2):
!   * fresh_snow_density -- the density snow falls at (new_snow_density, at the config's law);
!   * pack_compact -- each layer's ice matrix settling over a step: its grains' destructive
!     metamorphism, the weight above it, and wind drift;
!   * pack_grain_growth -- each layer's grains growing over a step, dry and wet;
!   * snow_albedo -- snow's albedo in each band, from its grains' radius and the light.
!---~---
module ed_snow_physics
   use ed_kinds,                 only : wp, ik
   use ed_constants,             only : t_3ple, rho_ice, rho_h2o, grav, pi
   use ed_patch_state_vars,      only : surface_layer_t, water_layer_ice
   use ed_ground_surface_params, only : water_material_t, snow_tables_t, N_ALBEDO_Z, ALBEDO_Z_MIN, ALBEDO_Z_MAX,   &
                                        BAND_VIS, BAND_NIR, BEAM_DIRECT, BEAM_DIFFUSE
   use ed_ground_surface_lib,    only : new_snow_density, surface_layer_total_depth
   implicit none
   private

   public :: fresh_snow_density, pack_compact, pack_grain_growth, snow_albedo

contains

   !--- [kg/m3] The density snow falls at through air at t_air [K] in a wind [m/s] (new_snow_density).
   elemental real(wp) function fresh_snow_density(t_air, wind, params) result(rho)
      real(wp),               intent(in) :: t_air, wind
      type(water_material_t), intent(in) :: params
      rho = new_snow_density(t_air, wind, params%new_snow_density_min, params%new_snow_density_coef,             &
                             params%new_snow_density_exponent, params%new_snow_temp_low, params%new_snow_temp_high, &
                             params%new_snow_density_cold_curvature, params%new_snow_wind_density,                &
                             params%new_snow_wind_exponent, params%new_snow_wind_scale)
   end function fresh_snow_density

   !---~---
   !   pack_compact -- the pack's n layers, top down, settle over dt [s] in a wind [m/s]. Each
   ! layer whose ice matrix has pores loses depth at the sum of three rates of its fractional
   ! change (water_material_t), as exp(rate dt), and no further than its ice's own as solid ice
   ! (CLM5's terms, Lawrence et al. 2018):
   !   1. destructive metamorphism, its grains rounding: metamorphism_rate, slower the colder
   !      the layer and above metamorphism_density_limit, faster when it is wet (Anderson 1976);
   !   2. the weight of the layers above and half its own, over the matrix's viscosity, which
   !      grows with its density and the cold and falls as liquid fills its pores (Vionnet et
   !      al. 2012): its weight in pascals, g times its mass, as Vionnet's stress is;
   !   3. wind drift, from the top down while the wind can lift each layer's snow: its density
   !      relaxes towards drift_density_max at drift_time_scale over the drift index, which
   !      fades with the depth below the drifting snow (Vionnet et al. 2012, after Guyomarc'h and
   !      Merindol 1998), a rate of its density, so of its depth over its density. A layer the
   !      wind cannot lift, or without pores, shields those below.
   ! The matrix's density is its ice over its depth; its temperature the layer's.
   !---~---
   pure subroutine pack_compact(pack, n, params, wind, dt)
      type(surface_layer_t),  intent(inout) :: pack(:)   ! top down, their temperatures set
      integer(ik),            intent(in)    :: n
      type(water_material_t), intent(in)    :: params
      real(wp),               intent(in)    :: wind      ! [m/s]
      real(wp),               intent(in)    :: dt        ! [s]
      real(wp)    :: load, z_drift, ice, liquid, rho, cold, rate, viscosity, mobility, drift_index, z_mid
      logical     :: drifting
      integer(ik) :: j
      load     = 0.0_wp   ! [kg/m2] the layers above
      z_drift  = 0.0_wp   ! [m] the drifting snow above, each layer's depth times its index's shortfall
      drifting = .true.
      do j = 1_ik, n
         ice    = water_layer_ice(pack(j))
         liquid = pack(j)%water - ice
         if (ice > 0.0_wp .and. pack(j)%depth > ice / rho_ice) then
            rho  = ice / pack(j)%depth
            cold = t_3ple - pack(j)%temp
            !--- 1. Destructive metamorphism.
            rate = -params%metamorphism_rate * exp(-params%metamorphism_temp_coef * cold                            &
                   - params%metamorphism_density_decay * max(rho - params%metamorphism_density_limit, 0.0_wp))
            if (liquid > 0.0_wp) rate = rate * params%metamorphism_wet_factor
            !--- 2. The weight above it and half its own.
            viscosity = params%overburden_viscosity * (rho / params%overburden_density_scale)                       &
                        * exp(params%overburden_temp_coef * cold + params%overburden_density_coef * rho)          &
                        / (1.0_wp + params%overburden_liquid_coef * liquid / (rho_h2o * pack(j)%depth))
            rate = rate - grav * (load + 0.5_wp * pack(j)%water) / viscosity
            !--- 3. Wind drift.
            if (drifting) then
               mobility = params%drift_mobility_const - params%drift_grain_coef * 2.0_wp * pack(j)%grain           &
                          - params%drift_density_coef * max(rho - params%new_snow_density_min, 0.0_wp)
               drift_index = 1.0_wp + mobility - params%drift_wind_coef * exp(-params%drift_wind_decay * wind)
               drifting = drift_index > 0.0_wp
               if (drifting) then
                  z_mid   = z_drift + 0.5_wp * pack(j)%depth * (params%drift_index_max - drift_index)
                  z_drift = z_drift + pack(j)%depth * (params%drift_index_max - drift_index)
                  rate = rate - drift_index * exp(-z_mid / params%drift_decay_depth) / params%drift_time_scale       &
                                * max(params%drift_density_max - rho, 0.0_wp) / rho
               end if
            end if
            pack(j)%depth = max(pack(j)%depth * exp(rate * dt), ice / rho_ice)
         else
            drifting = .false.
         end if
         load = load + pack(j)%water
      end do
   end subroutine pack_compact

   !---~---
   !   pack_grain_growth -- the grains of the pack's n layers, top down, grow over dt [s], each
   ! layer's as CLM5's do (Lawrence et al. 2018, §2.3.2.3):
   !   1. dry, at the rate Flanner and Zender (2006) fitted, dr/dt = rate0 (tau / (r - r0 +
   !      tau))^(1 / kappa) from the radius r0 (tables), which the step solves exactly at each of
   !      the eight points of the fit's grid around the layer's temperature, the size of its
   !      temperature gradient and its matrix's density, and weighs linearly between them (each
   !      held at the grid's ends): the fitted parameters vary too wildly across the grid to
   !      weigh themselves. Grains finer than r0 grow as grains of r0 do;
   !   2. wet, by Brun (1989)'s law, dr/dt = grain_wet_growth_coef f^3 / (4 pi r^2), f the
   !      liquid's share of the layer's water up to grain_wet_liquid_max: r^3 grows by 3 coef f^3
   !      dt / (4 pi).
   ! A layer's temperature gradient is across its thickness, from its top's temperature to its
   ! bottom's, each the mean of the temperatures either side weighted by the other side's
   ! thickness (a linear profile between the middles): the top layer's top is its own, and the
   ! bottom layer's bottom is shared with the node below, t_below [K] over below_depth [m].
   ! Layers without ice have no grains.
   !---~---
   pure subroutine pack_grain_growth(pack, n, params, tables, t_below, below_depth, dt)
      type(surface_layer_t),  intent(inout) :: pack(:)    ! top down, their temperatures set
      integer(ik),            intent(in)    :: n
      type(water_material_t), intent(in)    :: params
      type(snow_tables_t),    intent(in)    :: tables
      real(wp),               intent(in)    :: t_below, below_depth   ! [K], [m]
      real(wp),               intent(in)    :: dt                     ! [s]
      real(wp)    :: thick(n), t_top, t_bottom, t_next, d_next, ice, f
      integer(ik) :: j
      do j = 1_ik, n
         ice = water_layer_ice(pack(j))
         thick(j) = surface_layer_total_depth(pack(j)%depth, ice, pack(j)%water - ice)
      end do
      t_top = pack(1)%temp
      do j = 1_ik, n
         if (j < n) then
            t_next = pack(j + 1_ik)%temp
            d_next = thick(j + 1_ik)
         else
            t_next = t_below
            d_next = below_depth
         end if
         t_bottom = pack(j)%temp
         if (thick(j) + d_next > 0.0_wp) t_bottom = (pack(j)%temp * d_next + t_next * thick(j)) / (thick(j) + d_next)
         ice = water_layer_ice(pack(j))
         if (ice > 0.0_wp .and. pack(j)%depth > 0.0_wp) then
            !--- 1. Dry growth.
            pack(j)%grain = pack(j)%grain + dry_growth(tables, pack(j)%temp, abs(t_top - t_bottom) / thick(j),     &
                                                       ice / pack(j)%depth, max(pack(j)%grain - tables%growth_r0, 0.0_wp), dt)
            !--- 2. Wet growth.
            f = min(pack(j)%fliq, params%grain_wet_liquid_max)
            if (f > 0.0_wp) pack(j)%grain = (pack(j)%grain ** 3                                                 &
                                             + 3.0_wp * params%grain_wet_growth_coef * f ** 3 * dt / (4.0_wp * pi)) &
                                            ** (1.0_wp / 3.0_wp)
         end if
         t_top = t_bottom
      end do
   end subroutine pack_grain_growth

   !---~---
   !   [m] Dry grains' growth over dt [s] from x [m] beyond the fit's start (pack_grain_growth), at
   ! a temperature [K], gradient [K/m] and density [kg/m3]: the growth at each of the eight grid
   ! points around them, weighed linearly between, each held at the grid's ends.
   !---~---
   pure real(wp) function dry_growth(tables, temp, grad, rho, x, dt) result(growth)
      type(snow_tables_t), intent(in) :: tables
      real(wp),            intent(in) :: temp, grad, rho, x, dt
      real(wp)    :: wt(0:1), wg(0:1), wd(0:1), w
      integer(ik) :: it, ig, id, a, b, c
      call grid_cell(tables%growth_temp, temp, it, wt)
      call grid_cell(tables%growth_grad, grad, ig, wg)
      call grid_cell(tables%growth_density, rho, id, wd)
      growth = 0.0_wp
      do a = 0_ik, 1_ik
         do b = 0_ik, 1_ik
            do c = 0_ik, 1_ik
               w = wt(a) * wg(b) * wd(c)
               if (.not. (w > 0.0_wp)) cycle
               growth = growth + w * fit_growth(tables%growth_tau(it + a, ig + b, id + c),                         &
                                                tables%growth_kappa(it + a, ig + b, id + c),                       &
                                                tables%growth_rate0(it + a, ig + b, id + c), x, dt)
            end do
         end do
      end do
   end function dry_growth

   !---~---
   !   [m] The growth over dt [s] from x [m] of dx/dt = rate0 (tau / (x + tau))^(1 / kappa): in
   ! y = 1 + x / tau, y^p grows by p rate0 dt / tau, p = 1 + 1 / kappa, so y = y0 (1 + a)^(1/p)
   ! with a = p rate0 dt / tau / y0^p, which holds for parameters as large or small as the fit's.
   !---~---
   pure real(wp) function fit_growth(tau, kappa, rate0, x, dt) result(growth)
      real(wp), intent(in) :: tau, kappa, rate0, x, dt
      real(wp) :: p, y0, a
      p  = 1.0_wp + 1.0_wp / kappa
      y0 = 1.0_wp + x / tau
      a  = p * rate0 * dt / tau * exp(-p * log(y0))
      growth = tau * y0 * (exp(log(1.0_wp + a) / p) - 1.0_wp)
   end function fit_growth

   !--- The cell of a rising axis that holds v, held at the axis's ends: its first point i and the weights of i and i + 1.
   pure subroutine grid_cell(axis, v, i, w)
      real(wp),    intent(in)  :: axis(:), v
      integer(ik), intent(out) :: i
      real(wp),    intent(out) :: w(0:1)
      integer(ik) :: n
      n = size(axis, kind=ik)
      i = 1_ik + count(axis(2:n - 1_ik) <= v, kind=ik)
      w(1) = (min(max(v, axis(1)), axis(n)) - axis(i)) / (axis(i + 1_ik) - axis(i))
      w(0) = 1.0_wp - w(1)
   end subroutine grid_cell

   !---~---
   !   [-] Snow's albedo in each band (BAND_VIS, BAND_NIR) for grains of radius r [m] in light of
   ! which beam_share comes as a direct beam, the sun's cosine cosz, and the rest diffuse:
   ! asymptotic radiative transfer's (Kokhanovsky and Zege 2004; Libois et al. 2013, eq. 15), the
   ! tables' integral over the spectrum at the grains' optical size z = sqrt(shape_ratio r) u,
   ! where u, the light's escape factor, is 3 (1 + 2 cosz) / 7 for the beam and one for diffuse light.
   !---~---
   pure function snow_albedo(tables, shape_ratio, r, beam_share, cosz) result(albedo)
      type(snow_tables_t), intent(in) :: tables
      real(wp),            intent(in) :: shape_ratio, r   ! [-], [m]
      real(wp),            intent(in) :: beam_share(2)    ! [-] in each band
      real(wp),            intent(in) :: cosz             ! [-]
      real(wp) :: albedo(2)
      real(wp)    :: z
      integer(ik) :: band
      z = sqrt(shape_ratio * max(r, 0.0_wp))
      do band = BAND_VIS, BAND_NIR
         albedo(band) = beam_share(band) * table_albedo(tables, band, BEAM_DIRECT,                               &
                                                        z * 3.0_wp * (1.0_wp + 2.0_wp * max(cosz, 0.0_wp)) / 7.0_wp) &
                        + (1.0_wp - beam_share(band)) * table_albedo(tables, band, BEAM_DIFFUSE, z)
      end do
   end function snow_albedo

   !--- [-] The tables' albedo in a band and beam at the optical size z [m^0.5]: linear between its points, evenly spaced in log z.
   pure real(wp) function table_albedo(tables, band, beam, z) result(albedo)
      type(snow_tables_t), intent(in) :: tables
      integer(ik),         intent(in) :: band, beam
      real(wp),            intent(in) :: z
      real(wp)    :: s
      integer(ik) :: i
      s = real(N_ALBEDO_Z - 1_ik, wp) * log(max(z, ALBEDO_Z_MIN) / ALBEDO_Z_MIN) / log(ALBEDO_Z_MAX / ALBEDO_Z_MIN)
      s = min(s, real(N_ALBEDO_Z - 1_ik, wp))
      i = min(int(s, ik), N_ALBEDO_Z - 2_ik)
      s = s - real(i, wp)
      albedo = (1.0_wp - s) * tables%albedo(i + 1_ik, band, beam) + s * tables%albedo(i + 2_ik, band, beam)
   end function table_albedo

end module ed_snow_physics
