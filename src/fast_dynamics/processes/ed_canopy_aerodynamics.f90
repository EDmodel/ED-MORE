! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_canopy_aerodynamics -- the canopy's turbulent exchange
! (docs/science/canopy_aerodynamics.md), a function of the canopy-air and vegetation state
! with no state of its own: the canopy's roughness, displacement and wind profile from its
! drag (§1, with ed_canopy_flow_lib), the CLM5 Monin-Obukhov surface layer and the canopy-air
! <-> atmosphere conductances for the canopy air's enthalpy, humidity and CO2 (§2), the ground
! <-> canopy-air conductance (§3), and the in-canopy wind and the Nusselt leaf and wood
! boundary layers (§4). Main routines: canopy_aerodynamics, canopy_flow_geometry,
! mo_surface_layer, cas_atm_conductances, canopy_air_conductances. All pure; per-cohort
! outputs go into caller-owned arrays (docs/building.md, "Compilers").
!---~---
module ed_canopy_aerodynamics
   use ed_kinds,              only : wp, ik
   use ed_numerics_diagnostics, only : solver_counts_t, tally, SC_MO_SOLVE, SC_MO_SWEEP, SC_MO_CAP
   use ed_constants,          only : grav, pi, tiny_num, von_karman, safe_exp, virtual_temp_factor, mmdry
   use ed_biophysics_params, only : aero_params_t
   use ed_numerics,           only : cbrt
   use ed_canopy_flow_lib,    only : drag_profile, flow_roughness, crown_wind_ratio, canopy_height_floor, ground_eddy_resistance
   implicit none
   private

   !---~---
   !   The sweeps stop when the canopy air's coupling to the atmosphere, u* times the scalar
   ! profile factor, moves by less than this share of itself from one sweep to the next.
   !---~---
   real(wp), parameter :: MO_TOL = 1.0e-4_wp       ! [-]
   !---~---
   !   Bounds of the Monin-Obukhov stability, from CLM5 (Zeng et al. 1998, J. Climate 11,
   ! 2628-2644): the first guess uses Ri_b <= 0.19, where 1 - 5 Ri_b stays positive, and
   ! starts at least 0.01 from neutral; the guess and every sweep stay at least -100.
   !---~---
   real(wp), parameter :: RIB_GUESS_MAX      = 0.19_wp      ! [-]
   real(wp), parameter :: ZETA_GUESS_NEUTRAL = 0.01_wp      ! [-]
   real(wp), parameter :: ZETA_UNSTABLE_MIN  = -100.0_wp    ! [-]
   !---~---
   !   Each Monin-Obukhov sweep's convective velocity (CLM5): w_c = beta w_*, with w_* the
   ! convective velocity scale of a mixed layer MIXED_LAYER_DEPTH deep, from the sweep's own
   ! buoyancy flux (docs/science/canopy_aerodynamics.md eq. (4)).
   !---~---
   real(wp), parameter :: CONVECTIVE_BETA   = 1.0_wp      ! [-]
   real(wp), parameter :: MIXED_LAYER_DEPTH = 1000.0_wp   ! [m]
   !---~---
   !   Cap on the under-canopy stability parameter stab of the ground conductance (Sakaguchi
   ! & Zeng 2009's, as CLM caps it; its gamma_g is a key): at 10, its factor 1/(1+gamma_g*stab)
   ! is 1/6.
   !---~---
   real(wp), parameter :: GROUND_STAB_MAX = 10.0_wp               ! [-]
   !---~---
   !   The bare soil's transfer coefficient from the ground to its roughness height, a (z0 u*/nu)^b
   ! (Zeng & Dickinson 1998, J. Climate 11, 2628-2644; CLM5's soil coefficient).
   !---~---
   real(wp), parameter :: SOIL_TRANSFER_A   = 0.13_wp       ! [-]
   real(wp), parameter :: SOIL_TRANSFER_EXP = 0.45_wp       ! [-]

   public :: canopy_aerodynamics             ! the per-patch entry point: winds, conductances, boundary layers
   public :: canopy_flow_geometry            ! roughness, displacement, stress ratio and cohort winds from the drag
   public :: mo_surface_layer                ! the Monin-Obukhov surface-layer solve (CLM5)
   public :: cas_atm_conductances            ! CAS<->atmosphere bulk conductances from ustar + profile factors
   public :: canopy_air_conductances         ! the same, the surface layer re-solved at a canopy-air state
   public :: momentum_profile_slope          ! phi_m, the momentum profile's slope in stability (eddy diffusivity at the canopy top)
   public :: aero_env_t, aero_args_t, aero_out_t, ensure_aero_out_capacity
   public :: set_aero_env_atm, set_aero_env_canopy
   public :: alloc_aero_out                  ! used only by the tests

   !--- One patch's reference-level forcing and its canopy-air and ground state.
   type :: aero_env_t
      real(wp) :: u_ref       = 2.0_wp              ! [m/s]   wind at zref_wind
      real(wp) :: zref_wind   = 30.0_wp             ! [m]     height of the wind: the canopy-air top, where the forcing is sampled
      real(wp) :: zref_scalar = 30.0_wp             ! [m]     height of the temperature and humidity: the same top
      real(wp) :: theta_atm   = 298.15_wp           ! [K]     potential temp, at zref_scalar (= the air temperature there)
      real(wp) :: shv_atm     = 0.010_wp            ! [kg/kg] specific humidity at zref_scalar
      real(wp) :: can_temp    = 298.15_wp           ! [K]     CAS temperature, at zref_scalar also its potential temperature
      real(wp) :: can_shv     = 0.010_wp            ! [kg/kg] CAS specific humidity
      real(wp) :: t_ground    = 298.15_wp           ! [K]     the ground surface the canopy air meets (its stability)
      !--- The ground's exposed shares for the step (ground_exposed_shares): the bare soil has what they leave.
      real(wp) :: share_pack   = 0.0_wp             ! [-]     the pack's
      real(wp) :: share_litter = 0.0_wp             ! [-]     the litter's
   end type aero_env_t

   !---~---
   !   Per-patch canopy geometry (canopy_flow_geometry), fixed for the window: the canopy's top and
   ! the surface it stands on, and the flow they and the drag fix (docs/science/canopy_aerodynamics.md
   ! §1).
   !---~---
   type :: aero_args_t
      real(wp) :: veg_height   = 20.0_wp            ! [m]  canopy top height above the ground
      real(wp) :: bed_height   = 0.0_wp             ! [m]  the surface the canopy stands on: the pack's top, 0 with none
      real(wp) :: beta         = 0.32_wp            ! [-]  u*/u_h, the stress ratio of the canopy top
      real(wp) :: displace     = 0.0_wp             ! [m]  zero-plane displacement height
      real(wp) :: rough        = 0.1_wp             ! [m]  roughness length
      real(wp) :: ground_rough = 0.01_wp            ! [m]  the roughness length of the ground the canopy stands on
      !--- The cumulative drag profile (drag_profile), for the ground's eddy resistance.
      integer(ik) :: n_prof = 0_ik                  ! [-]  points of the profile
      real(wp), allocatable :: prof_z(:)            ! [m]  their heights
      real(wp), allocatable :: prof_zeta(:)         ! [-]  the drag below each
   end type aero_args_t

   !--- Outputs: per-patch scalars + per-cohort arrays (caller-owned; written in place).
   type :: aero_out_t
      integer(ik) :: n_coh = 0_ik                   ! number of cohorts
      real(wp) :: ustar = 0.0_wp, tstar = 0.0_wp   ! [m/s],[K] friction velocity, temperature scale
      real(wp) :: heat_transfer_factor   = 0.0_wp   ! [-] scalar profile factor for heat (CLM's temp1): g_atm_heat = rho ustar this
      real(wp) :: vapour_transfer_factor = 0.0_wp   ! [-] the same for vapour and CO2 (CLM's temp2)
      real(wp) :: zeta = 0.0_wp, rib = 0.0_wp, obu = 0.0_wp   ! [-],[-],[m] stability, bulk Richardson number, Obukhov length
      real(wp) :: ggsub = 0.0_wp, rturb = 0.0_wp    ! [m/s],[s/m] the ground's sublayer conductance, the air's resistance above it
      real(wp) :: ggnet = 0.0_wp                    ! [m/s] the ground conductance (r_aero = 1/ggnet), eq. (7)
      real(wp) :: rough = 0.0_wp, displace = 0.0_wp   ! [m]
      real(wp) :: uh = 0.0_wp                        ! [m/s] canopy-top wind (diagnostic)
      real(wp), allocatable :: wind(:)               ! [m/s] per-cohort in-canopy wind
      real(wp), allocatable :: leaf_gbh(:), leaf_gbw(:)   ! [m/s] leaf boundary-layer heat/vapour conductance
      real(wp), allocatable :: wood_gbh(:), wood_gbw(:)   ! [m/s] wood boundary-layer heat/vapour conductance
      !---~---
      !   How often this evaluation's floors and caps bound a result (docs/science/diagnostics.md):
      ! 1 if friction velocity sat at its floor (ustmin), 1 if a sweep's stability was held at a
      ! bound (zeta_max_stable or the unstable bound), 1 if the reference wind was raised to its floor
      ! (ubmin), 1 if the ground's stability was held at its cap, and the cohorts whose in-canopy wind
      ! was raised to its floor (ugbmin) or whose boundary-layer conductance (leaf or wood) sat at
      ! its floor (gbhmos_min).
      !---~---
      integer(ik) :: n_ustar_floor = 0_ik, n_zeta_held = 0_ik, n_wind_ref_floor = 0_ik, n_ground_stab_cap = 0_ik
      integer(ik) :: n_wind_cohort_floor = 0_ik, n_gbh_floor = 0_ik
   end type aero_out_t

contains

   !---~---
   !   The canopy-air <-> atmosphere bulk conductances (docs/science/canopy_aerodynamics.md
   ! eq. (6)): the dry air the turbulence exchanges across the canopy-air top, for enthalpy and
   ! vapour [kg dry air/m2/s], and its moles for CO2 [mol/m2/s].
   !---~---
   pure subroutine cas_atm_conductances(rho_dry, ustar, temp_heat, temp_vapour, g_atm_heat, g_atm_vapour, g_atm_co2)
      real(wp), intent(in)  :: rho_dry      ! [kg dry air/m3] the canopy air's dry-air density
      real(wp), intent(in)  :: ustar        ! [m/s]    friction velocity
      real(wp), intent(in)  :: temp_heat    ! [-]      scalar profile factor for heat (heat_transfer_factor)
      real(wp), intent(in)  :: temp_vapour  ! [-]      scalar profile factor for vapour / CO2 (vapour_transfer_factor)
      real(wp), intent(out) :: g_atm_heat, g_atm_vapour, g_atm_co2   ! [kg dry air/m2/s] (two), [mol/m2/s]
      g_atm_heat   = rho_dry * ustar * temp_heat
      g_atm_vapour = rho_dry * ustar * temp_vapour
      g_atm_co2    = g_atm_vapour / mmdry
   end subroutine cas_atm_conductances

   !---~---
   !   The canopy's flow geometry from its drag (docs/science/canopy_aerodynamics.md §1,
   ! eqs. (12)-(15)): cohort i spreads its drag area drag(i) over its crown from base(i) to top(i),
   ! above the bed (the pack's top, or 0), over a ground of roughness length ground_rough. Fills
   ! the stress ratio, the displacement height and the roughness length, and each cohort's mean
   ! wind over the canopy top's (wind_ratio). The canopy's height is its tallest drag-bearing
   ! crown's top, at least the height at which the ground's own log law sets the stress ratio
   ! (canopy_height_floor), so a patch with no plants has the ground's roughness, 1.21 of it. The
   ! drag profile is kept for the ground's eddy resistance.
   !---~---
   pure subroutine canopy_flow_geometry(cfg, n, base, top, drag, bed, ground_rough, geom, wind_ratio)
      type(aero_params_t), intent(in)    :: cfg            ! aerodynamic parameters
      integer(ik),         intent(in)    :: n              ! number of cohorts
      real(wp),            intent(in)    :: base(n)        ! [m]     each crown's base
      real(wp),            intent(in)    :: top(n)         ! [m]     each crown's top
      real(wp),            intent(in)    :: drag(n)        ! [m2/m2] drag coefficient x exposed leaf and wood area
      real(wp),            intent(in)    :: bed            ! [m]     the surface the canopy stands on
      real(wp),            intent(in)    :: ground_rough   ! [m]     the ground's roughness length
      type(aero_args_t),   intent(inout) :: geom           ! the canopy geometry: its top, stress ratio, displacement, roughness
      real(wp),            intent(out)   :: wind_ratio(n)  ! [-]     each cohort's mean wind over the canopy top's
      real(wp)    :: z(2 * n + 1), zeta(2 * n + 1), h
      integer(ik) :: nb, i
      call drag_profile(n, base, top, drag, bed, z, zeta, nb)
      h = max(z(nb), bed + canopy_height_floor(ground_rough, cfg%stress_ratio_dense))
      call flow_roughness(z, zeta, nb, h, ground_rough, cfg%stress_ratio_dense, cfg%stress_ratio_rate,      &
                          cfg%roughness_sublayer, geom%beta, geom%displace, geom%rough)
      geom%veg_height = h
      geom%bed_height = bed
      geom%ground_rough = ground_rough
      geom%n_prof    = nb
      geom%prof_z    = z(1:nb)
      geom%prof_zeta = zeta(1:nb)
      do i = 1_ik, n
         wind_ratio(i) = crown_wind_ratio(z, zeta, nb, geom%beta, max(base(i), bed), max(top(i), bed))
      end do
   end subroutine canopy_flow_geometry

   !---~---
   !   Fill an aero_out_t for one patch (docs/science/canopy_aerodynamics.md): the surface layer
   ! over the canopy's roughness and displacement, the ground conductance, the canopy top's wind
   ! u_h = u*/beta, each cohort's wind as its share of it (wind_ratio, from canopy_flow_geometry) and
   ! the leaf and wood boundary layers. The cohorts are in any order.
   !---~---
   pure subroutine canopy_aerodynamics(cfg, env, geom, n, wind_ratio, leaf_temp, wood_temp, leaf_width, branch_diam, out, &
                                       counts)
      type(aero_params_t), intent(in)    :: cfg               ! aerodynamic parameters
      type(aero_env_t),    intent(in)    :: env               ! reference-level forcing, canopy-air and ground state
      type(aero_args_t),   intent(in)    :: geom              ! the canopy's geometry and flow
      integer(ik),         intent(in)    :: n                 ! number of cohorts
      real(wp),            intent(in)    :: wind_ratio(:)     ! [-]  each cohort's mean wind over the canopy top's
      real(wp),            intent(in)    :: leaf_temp(:)      ! [K]  leaf temperature
      !--- Wood has its own temperature, which lags the leaves', for its free convection.
      real(wp),            intent(in)    :: wood_temp(:)      ! [K]  wood temperature
      real(wp),            intent(in)    :: leaf_width(:)     ! [m]  leaf width (boundary layer)
      real(wp),            intent(in)    :: branch_diam(:)    ! [m]  branch diameter (wood boundary layer)
      type(aero_out_t),    intent(inout) :: out               ! the patch's winds, conductances and boundary layers
      type(solver_counts_t), optional, intent(inout) :: counts ! the surface layer's solve and sweeps (ed_numerics_diagnostics)
      real(wp)    :: stab, denom, stab_raw
      integer(ik) :: ico, held(2), n_sweep
      logical     :: capped

      !--- 1. Roughness and displacement: the canopy's, fixed for the window.
      out%rough    = geom%rough
      out%displace = geom%displace
      out%n_coh    = n
      out%n_ground_stab_cap = 0_ik

      !--- 2. CLM Monin-Obukhov surface layer (canopy z0h = z0m).
      call mo_surface_layer(cfg, env%u_ref, env%zref_wind, env%zref_scalar, geom%displace, geom%rough,        &
                            env%theta_atm, env%shv_atm, env%can_temp, env%can_shv, out%ustar,                 &
                            out%heat_transfer_factor, out%zeta, out%rib, out%obu, held=held, n_sweep=n_sweep,  &
                            capped=capped)
      if (present(counts)) then
         call tally(counts, SC_MO_SOLVE)
         call tally(counts, SC_MO_SWEEP, n_sweep)
         if (capped) call tally(counts, SC_MO_CAP)
      end if
      out%n_ustar_floor     = held(1)
      out%n_zeta_held       = held(2)
      out%n_wind_ref_floor  = merge(1_ik, 0_ik, env%u_ref < cfg%ubmin)
      out%vapour_transfer_factor = out%heat_transfer_factor   ! z0q = z0h => scalar factors equal
      out%tstar = out%heat_transfer_factor * (env%theta_atm - env%can_temp)

      !---~---
      !   3. Ground <-> canopy-air conductance, in series (docs/science/canopy_aerodynamics.md eq. (7)):
      ! the sublayer between the ground and its roughness height, the sum of the pack's, the litter's
      ! and the soil's, each over its exposed share and by its own roughness, then the air above it,
      ! from the ground's roughness to the canopy air's level d + z0, under an eddy diffusivity that
      ! follows the canopy's wind and has a floor, K(z) = K_h u(z)/u_h + a_K u* h + k_K. It is lowered
      ! by the stability of the air between the ground and the canopy top, stab = g h_a (T_cas -
      ! T_ground) / (T_mean ustar^2), kept in [0, GROUND_STAB_MAX], when the ground is colder than the
      ! canopy air: a factor on that air's resistance. The layer h_a is the canopy's height above
      ! the bed it stands on, the pack's top: a canopy the pack buries leaves no layer between.
      !---~---
      out%ggsub = ground_sublayer_conductance(cfg, env, out%ustar)
      denom     = (env%can_temp + env%t_ground) * out%ustar ** 2
      stab      = 0.0_wp
      if (denom > tiny_num) then
         stab_raw = 2.0_wp * grav * (geom%veg_height - geom%bed_height) * (env%can_temp - env%t_ground) / denom
         stab     = max(0.0_wp, min(GROUND_STAB_MAX, stab_raw))
         if (stab_raw > GROUND_STAB_MAX) out%n_ground_stab_cap = 1_ik
      end if
      out%rturb = ground_air_resistance(cfg, env, geom, out)
      out%ggnet = 1.0_wp / (1.0_wp / max(out%ggsub, tiny_num) + (1.0_wp + cfg%gamma_g * stab) * out%rturb)

      !---~---
      !   4. The wind: u_h = u*/beta at the canopy top, and each cohort's share of it, the mean over
      ! its crown of the profile the drag fixes (docs/science/canopy_aerodynamics.md eq. (14)).
      !---~---
      out%uh = out%ustar / geom%beta
      do ico = 1_ik, n
         out%wind(ico) = max(cfg%ugbmin, out%uh * wind_ratio(ico))
      end do
      out%n_wind_cohort_floor = count(out%uh * wind_ratio(1:n) < cfg%ugbmin)

      !--- 5. Per-cohort leaf (flat plate) + wood (cylinder) boundary layers [m/s].
      do ico = 1_ik, n
         out%leaf_gbh(ico) = boundary_layer_conductance(cfg, out%wind(ico), leaf_temp(ico), env%can_temp, &
                                              leaf_width(ico), .true.)
         out%leaf_gbw(ico) = cfg%gbh_2_gbw * out%leaf_gbh(ico)
         out%wood_gbh(ico) = boundary_layer_conductance(cfg, out%wind(ico), wood_temp(ico), env%can_temp, &
                                              branch_diam(ico), .false.)
         out%wood_gbw(ico) = cfg%gbh_2_gbw * out%wood_gbh(ico)
      end do
      out%n_gbh_floor = count(out%leaf_gbh(1:n) <= cfg%gbhmos_min) + count(out%wood_gbh(1:n) <= cfg%gbhmos_min)
   end subroutine canopy_aerodynamics

   !---~---
   !   CLM5 Monin-Obukhov surface layer (docs/science/canopy_aerodynamics.md eqs. (2)-(5)):
   ! sweeps of the four-range denominators from the bulk-Richardson guess until the
   ! coupling settles to MO_TOL, at most n_iter_mo of them.
   ! Returns ustar, the scalar profile factor heat_transfer_factor = vonk/D_h (CLM's
   ! temp1) and the stability diagnostics. Every sweep's zeta is held in
   ! [-100, zeta_max_stable], as CLM5 holds it. zeta divides only in the very-unstable
   ! and very-stable branches, so the solve is safe under -fpe0.
   !---~---
   pure subroutine mo_surface_layer(cfg, u_ref, zref_wind, zref_scalar, displace, rough, theta_atm, shv_atm,     &
                                    can_theta, can_shv, ustar, heat_transfer_factor, zeta, rib, obu, held, n_sweep,  &
                                    capped)
      type(aero_params_t), intent(in)  :: cfg   ! aerodynamic parameters
      real(wp),            intent(in)  :: u_ref                    ! [m/s] the wind at zref_wind
      real(wp),            intent(in)  :: zref_wind, zref_scalar   ! [m] the heights of the wind and of the scalars
      real(wp),            intent(in)  :: displace, rough, theta_atm, shv_atm   ! [m],[m],[K],[kg/kg]
      real(wp),            intent(in)  :: can_theta, can_shv   ! [K], [kg/kg] canopy-air temperature and humidity
      real(wp),            intent(out) :: ustar, heat_transfer_factor, zeta, rib, obu   ! [m/s], [-], [-], [-], [m]
      !--- 1 where the result's friction velocity was raised to ustmin, and where a sweep's zeta was held at a bound.
      integer(ik), optional, intent(out) :: held(2)
      !--- The sweeps taken, and whether the coupling had not settled by the last (the work counts).
      integer(ik), optional, intent(out) :: n_sweep
      logical,     optional, intent(out) :: capped
      real(wp)    :: ustar_raw, zeta_raw
      logical     :: zeta_held
      real(wp)    :: uref, zldis, zldis_t, height_ratio, z0m, thv_atm, thv_can, dthv, dth, dqh, um, thvstar, wc, coupling_prev
      integer(ik) :: it

      uref    = max(u_ref, cfg%ubmin)
      z0m     = rough
      zldis   = max(zref_wind - displace, 2.0_wp * z0m)
      zldis_t = max(zref_scalar - displace, 2.0_wp * z0m)
      height_ratio = zldis_t / zldis   ! [-] the scalars' height over the wind's, above the displacement: zeta scales with it
      thv_atm = theta_atm * (1.0_wp + virtual_temp_factor * shv_atm)
      thv_can = can_theta * (1.0_wp + virtual_temp_factor * can_shv)
      dthv    = thv_atm - thv_can
      dth     = theta_atm - can_theta
      dqh     = shv_atm   - can_shv

      !---~---
      !   MoninObukIni: a first convective velocity if unstable, then the analytic Rib -> zeta
      ! guess, bounded.
      !---~---
      if (dthv >= 0.0_wp) then
         um = uref                                    ! already at least cfg%ubmin
      else
         um = sqrt(uref * uref + cfg%wc * cfg%wc)
      end if
      rib = grav * zldis * dthv / (thv_atm * um * um)
      if (rib >= 0.0_wp) then
         zeta = rib * log(zldis / z0m) / (1.0_wp - 5.0_wp * min(rib, RIB_GUESS_MAX))
         zeta = min(cfg%zeta_max_stable, max(zeta, ZETA_GUESS_NEUTRAL))
      else
         zeta = rib * log(zldis / z0m)
         zeta = max(ZETA_UNSTABLE_MIN, min(zeta, -ZETA_GUESS_NEUTRAL))
      end if

      !---~---
      !   Sweep until the coupling u* x heat_transfer_factor settles to MO_TOL of itself, at
      ! most n_iter_mo sweeps. Under hot canopy air and a weak wind the sweeps swing about
      ! the root, and a few of them can miss it by a fifth; near neutral two suffice.
      !---~---
      ustar = cfg%ustmin
      heat_transfer_factor = von_karman / log(zldis_t / z0m)
      coupling_prev = -1.0_wp
      zeta_held = .false.
      do it = 1_ik, cfg%n_iter_mo
         ustar_raw = von_karman * um / d_mom(zeta, zldis, z0m, cfg)
         ustar     = max(cfg%ustmin, ustar_raw)
         heat_transfer_factor   = von_karman / d_heat(zeta * height_ratio, zldis_t, z0m, cfg)
         if (abs(ustar * heat_transfer_factor - coupling_prev) <= MO_TOL * ustar * heat_transfer_factor) exit
         coupling_prev = ustar * heat_transfer_factor
         thvstar = (heat_transfer_factor * dth) * (1.0_wp + virtual_temp_factor * shv_atm)                         &
                 + virtual_temp_factor * theta_atm * (heat_transfer_factor * dqh)
         zeta    = zldis * von_karman * grav * thvstar / (ustar * ustar * thv_atm)
         !---~---
         !   CLM5's bounds on each sweep. Unbounded, a stable night runs past zeta = 1, where
         ! u* falls to ustmin and the canopy air loses its coupling to the air above,
         ! whatever the wind. CLM5 also holds |zeta| >= 0.01; that bound is left out, since
         ! nothing here divides by zeta near neutral and it would put a jump in u* there.
         !---~---
         zeta_raw = zeta
         zeta     = min(cfg%zeta_max_stable, max(zeta, ZETA_UNSTABLE_MIN))
         if (zeta /= zeta_raw) zeta_held = .true.
         !---~---
         !   The convective velocity follows this sweep's buoyancy flux, so it fades to zero as
         ! the air turns neutral and the wind has no jump there.
         !---~---
         if (zeta >= 0.0_wp) then
            um = uref
         else
            wc = CONVECTIVE_BETA * (-grav * ustar * thvstar * MIXED_LAYER_DEPTH / thv_atm) ** (1.0_wp / 3.0_wp)
            um = sqrt(uref * uref + wc * wc)
         end if
      end do
      if (present(n_sweep)) n_sweep = min(it, cfg%n_iter_mo)
      if (present(capped))  capped  = it > cfg%n_iter_mo
      !---~---
      !   ustar and heat_transfer_factor at the last sweep's zeta: a settled coupling exits with
      ! them, its sweep's; sweeps that ran out moved zeta after the last, so they are taken again.
      !---~---
      if (it > cfg%n_iter_mo) then
         ustar_raw = von_karman * um / d_mom(zeta, zldis, z0m, cfg)
         ustar = max(cfg%ustmin, ustar_raw)
         heat_transfer_factor = von_karman / d_heat(zeta * height_ratio, zldis_t, z0m, cfg)
      end if
      if (present(held)) then
         held(1) = merge(1_ik, 0_ik, ustar_raw < cfg%ustmin)
         held(2) = merge(1_ik, 0_ik, zeta_held)
      end if
      obu   = zldis / sign(max(abs(zeta), 1.0e-6_wp), zeta)   ! clamp-ok: a finite Obukhov length near neutral
   end subroutine mo_surface_layer

   !--- Momentum profile denominator D_m (ustar = vonk*um/D_m), four CLM5 ranges.
   pure function d_mom(zeta, zldis, z0m, cfg) result(dm)
      real(wp),            intent(in) :: zeta, zldis, z0m   ! [-], [m], [m] stability, height above displacement, roughness
      type(aero_params_t), intent(in) :: cfg                ! aerodynamic parameters
      real(wp) :: dm, zeta0m                                ! [-] D_m (the result), z0m / L
      zeta0m = z0m * zeta / zldis                                  ! = z0m / L  (no division by zeta)
      if (zeta < -cfg%zeta_m) then                                 ! very unstable
         dm = log(-cfg%zeta_m * zldis / (zeta * z0m)) - stabfunc1(-cfg%zeta_m) + stabfunc1(zeta0m) &
              + 1.14_wp * ((-zeta) ** 0.333_wp - cfg%zeta_m ** 0.333_wp)
      else if (zeta < 0.0_wp) then                                 ! unstable
         dm = log(zldis / z0m) - stabfunc1(zeta) + stabfunc1(zeta0m)
      else if (zeta <= 1.0_wp) then                                ! stable (Businger-Dyer)
         dm = log(zldis / z0m) + 5.0_wp * zeta - 5.0_wp * zeta0m
      else                                                         ! very stable (log cap)
         dm = log(zldis / (zeta * z0m)) + 5.0_wp - 5.0_wp * zeta0m + (5.0_wp * log(zeta) + zeta - 1.0_wp)
      end if
   end function d_mom

   !--- Scalar profile denominator D_h (heat_transfer_factor = vonk/D_h), four CLM5 ranges.
   pure function d_heat(zeta, zldis, z0h, cfg) result(dh)
      real(wp),            intent(in) :: zeta, zldis, z0h   ! [-], [m], [m] stability, height above displacement, roughness
      type(aero_params_t), intent(in) :: cfg                ! aerodynamic parameters
      real(wp) :: dh, zeta0h                                ! [-] D_h (the result), z0h / L
      zeta0h = z0h * zeta / zldis
      if (zeta < -cfg%zeta_t) then                                 ! very unstable
         dh = log(-cfg%zeta_t * zldis / (zeta * z0h)) - stabfunc2(-cfg%zeta_t) + stabfunc2(zeta0h) &
              + 0.8_wp * (cfg%zeta_t ** (-0.333_wp) - (-zeta) ** (-0.333_wp))
      else if (zeta < 0.0_wp) then                                 ! unstable
         dh = log(zldis / z0h) - stabfunc2(zeta) + stabfunc2(zeta0h)
      else if (zeta <= 1.0_wp) then                                ! stable
         dh = log(zldis / z0h) + 5.0_wp * zeta - 5.0_wp * zeta0h
      else                                                         ! very stable
         dh = log(zldis / (zeta * z0h)) + 5.0_wp - 5.0_wp * zeta0h + (5.0_wp * log(zeta) + zeta - 1.0_wp)
      end if
   end function d_heat

   !--- CLM StabilityFunc1 (psi_m of eq. (5), unstable branch: call only with zeta < 0)
   pure function stabfunc1(zeta) result(psi)
      real(wp), intent(in) :: zeta     ! [-] stability, negative
      real(wp) :: psi, x               ! [-] psi_m (the result), (1 - 16 zeta)^(1/4)
      x   = (1.0_wp - 16.0_wp * zeta) ** 0.25_wp
      psi = 2.0_wp * log((1.0_wp + x) * 0.5_wp) + log((1.0_wp + x * x) * 0.5_wp)                &
            - 2.0_wp * atan(x) + pi * 0.5_wp
   end function stabfunc1

   !--- CLM StabilityFunc2 (psi_h of eq. (5), unstable branch: call only with zeta < 0)
   pure function stabfunc2(zeta) result(psi)
      real(wp), intent(in) :: zeta     ! [-] stability, negative
      real(wp) :: psi, x2              ! [-] psi_h (the result), (1 - 16 zeta)^(1/2)
      x2  = sqrt(1.0_wp - 16.0_wp * zeta)
      psi = 2.0_wp * log((1.0_wp + x2) * 0.5_wp)
   end function stabfunc2

   !---~---
   !   Leaf (flat-plate) or wood (cylinder) boundary-layer heat conductance gbh_mos [m/s],
   ! from the forced (Reynolds) and free (Grashof) convection Nusselt numbers, combined as the
   ! cube root of the sum of their cubes (Churchill 1977, AIChE J. 23, 10-16;
   ! docs/science/canopy_aerodynamics.md eqs. (10)-(11)). Each is the larger of a laminar and a
   ! turbulent law, and only the one that holds at the element's number is evaluated (larger_law).
   !---~---
   pure function boundary_layer_conductance(cfg, wind, elem_temp, can_temp, lchar, is_leaf) result(gbh_mos)
      type(aero_params_t), intent(in) :: cfg     ! aerodynamic parameters
      real(wp),            intent(in) :: wind, elem_temp, can_temp, lchar   ! [m/s], [K], [K], [m]
      logical,             intent(in) :: is_leaf ! true: a leaf (flat plate); false: wood (cylinder)
      real(wp) :: gbh_mos, nu_v, al_th, re, gr, nu_forced, nu_free, nu_mixed   ! [m/s] the result; [m2/s] nu_v, al_th
      nu_v  = air_kinematic_viscosity(cfg, can_temp)
      al_th = cfg%th_diff0  * (1.0_wp + cfg%dth_diff  * (can_temp - cfg%t_ref_air))
      re    = max(wind * lchar / nu_v, tiny_num)
      gr    = max(grav / (can_temp * nu_v * nu_v) * abs(elem_temp - can_temp) * lchar ** 3, 0.0_wp)
      if (is_leaf) then                                            ! flat plate
         nu_forced = larger_law(re, cfg%re_cross_flat, 0.0_wp, cfg%aflat_lami, cfg%nflat_lami,             &
                                0.0_wp, cfg%aflat_turb, cfg%nflat_turb)
         nu_free   = larger_law(gr, cfg%gr_cross_flat, 0.0_wp, cfg%bflat_lami, cfg%mflat_lami,             &
                                0.0_wp, cfg%bflat_turb, cfg%mflat_turb)
      else                                                         ! cylinder
         nu_forced = larger_law(re, cfg%re_cross_cyli, cfg%ocyli_lami, cfg%acyli_lami, cfg%ncyli_lami,     &
                                cfg%ocyli_turb, cfg%acyli_turb, cfg%ncyli_turb)
         nu_free   = larger_law(gr, cfg%gr_cross_cyli, 0.0_wp, cfg%bcyli_lami, cfg%mcyli_lami,             &
                                0.0_wp, cfg%bcyli_turb, cfg%mcyli_turb)
      end if
      nu_mixed = cbrt(nu_forced ** 3 + nu_free ** 3)
      gbh_mos  = max(cfg%gbhmos_min, nu_mixed * al_th / lchar)
   end function boundary_layer_conductance

   !---~---
   !   The larger of a laminar law o1 + a1 x**n1 and a turbulent one o2 + a2 x**n2: below the
   ! crossover x_cross (derive_aero) the laminar, at and above it the turbulent; with none
   ! (x_cross < 0) both are evaluated.
   !---~---
   pure real(wp) function larger_law(x, x_cross, o1, a1, n1, o2, a2, n2) result(nu)
      real(wp), intent(in) :: x, x_cross             ! [-] the Reynolds or Grashof number, the crossover
      real(wp), intent(in) :: o1, a1, n1, o2, a2, n2 ! [-] the two laws' coefficients
      if (x_cross < 0.0_wp) then
         nu = max(o1 + a1 * x ** n1, o2 + a2 * x ** n2)
      else if (x < x_cross) then
         nu = o1 + a1 * x ** n1
      else
         nu = o2 + a2 * x ** n2
      end if
   end function larger_law

   !--- The air's kinematic viscosity [m2/s], linear in temperature about t_ref_air.
   elemental real(wp) function air_kinematic_viscosity(cfg, temp) result(nu)
      type(aero_params_t), intent(in) :: cfg    ! aerodynamic parameters
      real(wp),            intent(in) :: temp   ! [K] the air's temperature
      nu = cfg%kin_visc0 * (1.0_wp + cfg%dkin_visc * (temp - cfg%t_ref_air))
   end function air_kinematic_viscosity

   !---~---
   !   The conductance of the thin layer between a ground surface and its roughness height [m/s]
   ! (docs/science/canopy_aerodynamics.md eq. (7)): u* times CLM5's soil coefficient,
   ! kappa / (a (z0 u*/nu)^b), for a surface of roughness length rough.
   !---~---
   pure real(wp) function soil_conductance(cfg, ustar, air_temp, rough) result(g)
      type(aero_params_t), intent(in) :: cfg        ! aerodynamic parameters
      real(wp),            intent(in) :: ustar      ! [m/s] friction velocity
      real(wp),            intent(in) :: air_temp   ! [K] canopy-air temperature, for the viscosity
      real(wp),            intent(in) :: rough      ! [m] the surface's roughness length
      real(wp) :: roughness_re   ! [-] the surface's roughness Reynolds number
      roughness_re = rough * ustar / air_kinematic_viscosity(cfg, air_temp)
      g = von_karman * ustar / (SOIL_TRANSFER_A * roughness_re ** SOIL_TRANSFER_EXP)
   end function soil_conductance

   !---~---
   !   The ground's sublayer conductance [m/s]: the pack's, the litter's and the soil's, side by
   ! side, so their conductances add by the share of the ground each exposes (env), each by its own
   ! roughness (snow_rough, litter_roughness, soil_rough).
   !---~---
   pure real(wp) function ground_sublayer_conductance(cfg, env, ustar) result(g)
      type(aero_params_t), intent(in) :: cfg
      type(aero_env_t),    intent(in) :: env
      real(wp),            intent(in) :: ustar   ! [m/s]
      real(wp) :: share_soil
      share_soil = 1.0_wp - env%share_pack - env%share_litter
      g = env%share_pack   * soil_conductance(cfg, ustar, env%can_temp, cfg%snow_rough)      &
        + env%share_litter * soil_conductance(cfg, ustar, env%can_temp, cfg%litter_roughness) &
        + share_soil       * soil_conductance(cfg, ustar, env%can_temp, cfg%soil_rough)
   end function ground_sublayer_conductance

   !---~---
   !   The resistance [s/m] of the air from the ground's roughness height up to the canopy air's
   ! level, d + z0 without the roughness sublayer's lift (so that bare ground has none): the
   ! integral of 1/K, K(z) = K_h u(z)/u_h + a_K u* h_a + k_K, with the wind of eq. (14) and
   ! K_h = kappa u* (h - d) / (Pr phi_m(zeta_h)), the diffusivity of the surface layer at the
   ! canopy top (Pr, the turbulent Prandtl number; ED2's and Sellers et al. 1986's form).
   !---~---
   pure real(wp) function ground_air_resistance(cfg, env, geom, out) result(r)
      type(aero_params_t), intent(in) :: cfg
      type(aero_env_t),    intent(in) :: env
      type(aero_args_t),   intent(in) :: geom
      type(aero_out_t),    intent(in) :: out
      real(wp) :: zldis, zeta_h, k_top, k_floor, z_lo, z_hi, h_above
      zldis   = max(env%zref_wind - geom%displace, 2.0_wp * geom%rough)
      zeta_h  = out%zeta * (geom%veg_height - geom%displace) / zldis
      k_top   = von_karman * out%ustar * (geom%veg_height - geom%displace)                                  &
                / (cfg%prandtl_turbulent * momentum_profile_slope(zeta_h, cfg))
      h_above = geom%veg_height - geom%bed_height
      k_floor = cfg%ground_eddy_scale * out%ustar * h_above + cfg%ground_eddy_floor
      z_lo    = geom%bed_height + geom%ground_rough
      z_hi    = geom%displace + geom%rough * exp(-cfg%roughness_sublayer)
      r = ground_eddy_resistance(geom%prof_z, geom%prof_zeta, geom%n_prof, geom%beta, z_lo, z_hi, k_top, k_floor)
   end function ground_air_resistance

   !---~---
   !   phi_m, the slope of the momentum profile's denominator D_m in the logarithm of the height
   ! at a fixed Obukhov length, over the four ranges of d_mom: (1 - 16 zeta)^(-1/4) unstable, 0.38
   ! (-zeta)^(1/3) very unstable, 1 + 5 zeta stable and 5 + zeta very stable. It is 1 at neutral,
   ! and the diffusivity kappa u* z / phi_m rises or falls with it.
   !---~---
   pure real(wp) function momentum_profile_slope(zeta, cfg) result(phi)
      real(wp),            intent(in) :: zeta   ! [-] stability at the height
      type(aero_params_t), intent(in) :: cfg
      if (zeta < -cfg%zeta_m) then
         phi = 1.14_wp * 0.333_wp * (-zeta) ** 0.333_wp
      else if (zeta < 0.0_wp) then
         phi = (1.0_wp - 16.0_wp * zeta) ** (-0.25_wp)
      else if (zeta <= 1.0_wp) then
         phi = 1.0_wp + 5.0_wp * zeta
      else
         phi = 5.0_wp + zeta
      end if
   end function momentum_profile_slope

   !--- Allocate the per-cohort output arrays of an aero_out_t (the kernel writes in place).
   subroutine alloc_aero_out(out, n_coh)
      type(aero_out_t), intent(out) :: out     ! the record to allocate
      integer(ik),      intent(in)  :: n_coh   ! number of cohorts
      out%n_coh = n_coh
      allocate(out%wind(n_coh), out%leaf_gbh(n_coh), out%leaf_gbw(n_coh),                      &
               out%wood_gbh(n_coh), out%wood_gbw(n_coh))
      out%wind = 0.0_wp
      out%leaf_gbh = 0.0_wp
      out%leaf_gbw = 0.0_wp
      out%wood_gbh = 0.0_wp
      out%wood_gbw = 0.0_wp
   end subroutine alloc_aero_out

   !--- Grow-only capacity of aero_out_t: canopy_aerodynamics overwrites every active element.
   subroutine ensure_aero_out_capacity(out, n_coh)
      type(aero_out_t), intent(inout) :: out     ! the record to grow
      integer(ik),       intent(in)    :: n_coh  ! number of cohorts
      if (.not. allocated(out%wind)) then
         call alloc_aero_out(out, n_coh)
      else if (size(out%wind) < n_coh) then
         call alloc_aero_out(out, n_coh)
      else
         out%n_coh = n_coh
      end if
   end subroutine ensure_aero_out_capacity

   !---~---
   !   Fill aero_env_t's reference level from the forcing at zref, the canopy-air top, where
   ! potential temperature equals the actual air temperature
   ! (docs/science/canopy_aerodynamics.md §2, "The reference level"). Set all four fields
   ! here: a theta_atm left at its 298.15 K default gives the Monin-Obukhov solve a false
   ! stratification.
   !---~---
   pure subroutine set_aero_env_atm(aenv, u_ref, zref_wind, zref_scalar, air_temp, shv_atm)
      type(aero_env_t), intent(inout) :: aenv       ! the environment to fill
      real(wp),         intent(in)    :: u_ref        ! [m/s]   wind at zref_wind
      real(wp),         intent(in)    :: zref_wind    ! [m]     the wind's height, the canopy-air top
      real(wp),         intent(in)    :: zref_scalar  ! [m]     the temperature's and humidity's height, the same top
      real(wp),         intent(in)    :: air_temp     ! [K]     actual air temperature at zref_scalar
      real(wp),         intent(in)    :: shv_atm      ! [kg/kg] specific humidity at zref_scalar
      aenv%u_ref       = u_ref
      aenv%zref_wind   = zref_wind
      aenv%zref_scalar = zref_scalar
      aenv%theta_atm = air_temp
      aenv%shv_atm   = shv_atm
   end subroutine set_aero_env_atm

   !---~---
   !   Fill aero_env_t's canopy-air and ground fields from the model state; a stale canopy-air
   ! temperature biases the stability solve as a stale theta_atm does.
   !---~---
   pure subroutine set_aero_env_canopy(aenv, can_temp, can_shv, t_ground)
      type(aero_env_t), intent(inout) :: aenv   ! the environment to fill
      real(wp),         intent(in)    :: can_temp, can_shv, t_ground   ! [K], [kg/kg], [K]
      aenv%can_temp  = can_temp
      aenv%can_shv   = can_shv
      aenv%t_ground  = t_ground
   end subroutine set_aero_env_canopy

   !---~---
   !   The canopy-air <-> atmosphere conductances at a given canopy-air temperature and
   ! humidity (docs/science/canopy_aerodynamics.md eq. (6)): the surface layer solved again
   ! against that state, with the reference level in env and the canopy's displacement height
   ! and roughness length (flow_geom's), so the conductances follow the canopy air's own stability. Vapour and CO2 take the heat
   ! factor (z0q = z0h); all three are of the same dry air, whose density is the caller's.
   !---~---
   pure subroutine canopy_air_conductances(cfg, env, displace, rough, rho_dry, can_temp, can_shv, g_atm_heat,   &
                                           g_atm_vapour, g_atm_co2, n_sweep, capped)
      type(aero_params_t), intent(in)  :: cfg        ! aerodynamic parameters
      type(aero_env_t),    intent(in)  :: env        ! the reference level (its canopy-air fields are not read)
      real(wp),            intent(in)  :: displace, rough   ! [m] the canopy's displacement height, roughness length
      real(wp),            intent(in)  :: rho_dry    ! [kg dry air/m3] the canopy air's dry-air density
      real(wp),            intent(in)  :: can_temp   ! [K]      canopy-air temperature
      real(wp),            intent(in)  :: can_shv    ! [kg/kg]  canopy-air specific humidity
      real(wp),            intent(out) :: g_atm_heat, g_atm_vapour, g_atm_co2   ! [kg dry air/m2/s] (two), [mol/m2/s]
      integer(ik), optional, intent(out) :: n_sweep   ! the surface layer's sweeps (mo_surface_layer)
      logical,     optional, intent(out) :: capped    ! whether they reached their cap
      real(wp) :: ustar, heat_factor, zeta, rib, obu
      call mo_surface_layer(cfg, env%u_ref, env%zref_wind, env%zref_scalar, displace, rough,                  &
                            env%theta_atm, env%shv_atm, can_temp, can_shv, ustar, heat_factor, zeta, rib, obu,   &
                            n_sweep=n_sweep, capped=capped)
      call cas_atm_conductances(rho_dry, ustar, heat_factor, heat_factor, g_atm_heat, g_atm_vapour, g_atm_co2)
   end subroutine canopy_air_conductances

end module ed_canopy_aerodynamics
