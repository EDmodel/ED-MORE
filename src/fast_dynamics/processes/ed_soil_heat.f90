! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_soil_heat -- the soil thermal column, prognostic in each layer's internal energy,
! with temperature and liquid fraction diagnosed from it (docs/science/soil_biophysics.md,
! "The soil thermal column"). Two forms share the conductive and water-enthalpy faces:
!   * soil_energy_time_deriv    -- the explicit tendency dE_k/dt [W/m3], faces at T^n;
!   * soil_energy_step_implicit -- the backward-Euler advance over dt, faces at T^{n+1}.
! set_soil_heat_env assembles their forcing from the ground heat flux and the water
! network's flows. A layer's temperature from its energy is the porous phase law
! (ed_ground_surface_lib).
!---~---
module ed_soil_heat
   use ed_kinds,              only : wp, ik
   use ed_constants,          only : rho_h2o, n_soil_layer_max, cp_liq
   use ed_soil_params,        only : soil_profile_t, soil_params_t,                                    &
                                     ENERGY_BC_DIRICHLET
   use ed_patch_state_vars,     only : soil_state_t
   use ed_therm_lib,          only : internal_energy_liquid, layer_thermal_conductivity,                        &
                                     soil_volumetric_heat_capacity
   use ed_ground_surface_lib, only : porous_layer_temp, porous_energy_state
   use ed_linear_algebra,     only : thomas_solve
   implicit none
   private

   public :: soil_energy_step_implicit, soil_energy_time_deriv, set_soil_heat_env

   !---~---
   !   The step's Newton on the layers' energies: the most iterations, the halvings of a step
   ! that does not lower the worst residual, and the residual [K, as the temperature change
   ! it would need] at which it has converged.
   !---~---
   integer(ik), parameter :: SOIL_STEP_ITER_MAX = 30_ik
   integer(ik), parameter :: SOIL_STEP_HALVINGS = 5_ik
   real(wp),    parameter :: SOIL_STEP_TOL      = 1.0e-8_wp
   public :: soil_heat_env_t, soil_heat_out_t

   !---~---
   !   The soil column's thermal forcing: the heat crossing its top, the heat of the water that
   ! crosses it included (the ground surface's, which values that water at its giver's
   ! temperature), the heat and water crossing its bottom and faces, and the soil moisture its
   ! thermal properties depend on.
   !---~---
   type :: soil_heat_env_t
      real(wp) :: g_top      = 0.0_wp                       ! [W/m2] net energy into the top, top Neumann
      real(wp) :: geothermal = 0.0_wp                       ! [W/m2] prescribed bottom flux, positive up (held at 0)
      real(wp) :: soil_water(n_soil_layer_max) = 0.0_wp     ! [m3/m3] soil moisture, for kappa and C_eff
      real(wp) :: w_flux(n_soil_layer_max)     = 0.0_wp     ! [m/s]  inter-layer water flux, upward-positive like hf
                                                            ! (set_soil_heat_env flips the network's)
      real(wp) :: water_heat_out(n_soil_layer_max) = 0.0_wp ! [W/m2] enthalpy leaving each layer with water other
                                                            ! than across a face (root uptake, drainage)
   end type soil_heat_env_t

   !--- The soil column's energy outputs and diagnostics.
   type :: soil_heat_out_t
      real(wp) :: bottom_heat  = 0.0_wp                     ! [W/m2] heat conducted out through the bottom face
      real(wp) :: energy_resid = 0.0_wp                     ! [J/m2] closed-budget residual (~0)
      real(wp) :: heat_capacity = 0.0_wp                    ! [J/m2/K] the column's, at the step's start
      integer(ik) :: iterations = 0_ik                      ! Newton iterations the step took
      logical     :: converged  = .true.                    ! the column's balance is solved to its tolerance
   end type soil_heat_out_t

   !---~---
   !   The soil column at one set of energies (soil_energy_step_implicit): each layer's
   ! temperature, apparent heat capacity and balance residual, the faces, and the worst
   ! residual as a temperature change.
   !---~---
   type :: soil_column_eval_t
      real(wp) :: temp(n_soil_layer_max) = 0.0_wp      ! [K]
      real(wp) :: de(n_soil_layer_max)   = 0.0_wp      ! [J/m3/K] dE/dT on the freezing curve
      real(wp) :: res(n_soil_layer_max)  = 0.0_wp      ! [W/m2]
      real(wp) :: hf(0:n_soil_layer_max)  = 0.0_wp     ! [W/m2] conduction, positive up
      real(wp) :: qwf(0:n_soil_layer_max) = 0.0_wp     ! [W/m2] the water's enthalpy, positive up
      real(wp) :: norm = 0.0_wp                        ! [K]
   end type soil_column_eval_t

contains

   !---~---
   !   set_soil_heat_env -- the soil column's thermal forcing from the energy into its top and
   ! the water network's flows (docs/science/soil_biophysics.md, "Water-thermal coupling"):
   ! the enthalpy leaving each layer other than across a face (root uptake, and the drainage
   ! through the bottom layer), and the face flows turned from down-positive to the column's
   ! up-positive. The water crossing the top is the ground surface's, in g_top. water_heat and
   ! e_drain return the two parts of what leaves.
   !---~---
   pure subroutine set_soil_heat_env(nsl, g_top, theta, root_heat, face_flux, drainage, t_drain, env, water_heat, &
                                     e_drain)
      integer(ik),           intent(in)  :: nsl            !           number of active layers
      real(wp),              intent(in)  :: g_top          ! [W/m2]    net energy into the soil top
      real(wp),              intent(in)  :: theta(:)       ! [m3/m3]   soil moisture (thermal properties)
      real(wp),              intent(in)  :: root_heat(:)   ! [W/m2]    enthalpy leaving each layer with root uptake
      real(wp),              intent(in)  :: face_flux(:)   ! [m/s]     down-positive water flux at the layer faces
      real(wp),              intent(in)  :: drainage       ! [kg/m2/s] out of the bottom layer
      real(wp),              intent(in)  :: t_drain        ! [K]       temperature it leaves at
      type(soil_heat_env_t), intent(out) :: env            !           the column's thermal forcing
      real(wp),              intent(out) :: water_heat(:)  ! [W/m2]    root uptake, by layer
      real(wp),              intent(out) :: e_drain        ! [W/m2]    the drainage's
      integer(ik) :: k
      water_heat(1:nsl) = root_heat(1:nsl)
      e_drain = drainage * internal_energy_liquid(t_drain)
      env%g_top = g_top
      do k = 1_ik, nsl
         env%soil_water(k)     = theta(k)
         env%water_heat_out(k) = water_heat(k)
         env%w_flux(k)         = -face_flux(k)
      end do
      env%water_heat_out(nsl) = env%water_heat_out(nsl) + e_drain
   end subroutine set_soil_heat_env

   !---~---
   !   Each layer's temperature, liquid fraction and ice-aware conductivity at its current
   ! energy, for the step and the tendency alike; each layer's inversion starts from col%temp.
   !---~---
   pure subroutine layer_thermal_state(col, forcing, profile, n, temp, fliq, kappa)
      type(soil_state_t), intent(in)  :: col
      type(soil_heat_env_t),     intent(in)  :: forcing
      type(soil_profile_t),      intent(in)  :: profile
      integer(ik),               intent(in)  :: n                  ! number of active layers
      real(wp),                  intent(out) :: temp(:), fliq(:)   ! [K], [-]
      real(wp),                  intent(out) :: kappa(:)           ! [W/m/K]
      integer(ik) :: k
      do k = 1_ik, n
         call porous_layer_temp(col%energy(k), forcing%soil_water(k), profile%dry_heat_capacity(k),          &
                              profile%layer_curve(k), temp(k), fliq(k), first_temp=col%temp(k))
         kappa(k) = layer_thermal_conductivity(forcing%soil_water(k), fliq(k), profile%theta_sat(k),           &
                                               profile%solid_conductivity(k), profile%dry_conductivity(k),       &
                                               profile%sat_conductivity_liq(k), profile%sat_conductivity_ice(k))
      end do
   end subroutine layer_thermal_state

   !---~---
   !   Each interior face's conductivity [W/m/K]: the two half-layers in series, the
   ! dz-weighted harmonic mean of the layers' conductivities.
   !---~---
   pure subroutine face_conductivity(dz, kappa, n, kf)
      real(wp),    intent(in)  :: dz(:), kappa(:)   ! [m] layer thicknesses, [W/m/K] conductivities
      integer(ik), intent(in)  :: n                 ! number of active layers
      real(wp),    intent(out) :: kf(:)   ! [W/m/K] face k, between layers k and k+1 (k < n)
      integer(ik) :: k
      do k = 1_ik, n - 1_ik
         kf(k) = (dz(k) + dz(k+1)) / (dz(k) / kappa(k) + dz(k+1) / kappa(k+1))
      end do
   end subroutine face_conductivity

   !---~---
   !   water_enthalpy_faces -- the liquid enthalpy moving water carries across each soil
   ! face [W/m2, positive up], upwind on the given layer temperatures (the qwf terms of
   ! docs/science/soil_biophysics.md eq. (10)): one rule for the step and the tendency. The top
   ! face's is in g_top, the ground surface's.
   !---~---
   pure subroutine water_enthalpy_faces(forcing, temp, n, qwf)
      type(soil_heat_env_t), intent(in)  :: forcing
      real(wp),               intent(in)  :: temp(:)   ! [K] layer temperatures to upwind on (T^n or T^{n+1})
      integer(ik),            intent(in)  :: n         ! number of active layers
      real(wp),               intent(out) :: qwf(0:)   ! [W/m2] face 0 = top ... face n = bottom
      integer(ik) :: k
      qwf(0) = 0.0_wp
      do k = 1_ik, n - 1_ik
         if (forcing%w_flux(k) <= 0.0_wp) then
            qwf(k) = forcing%w_flux(k) * rho_h2o * internal_energy_liquid(temp(k))
         else
            qwf(k) = forcing%w_flux(k) * rho_h2o * internal_energy_liquid(temp(k+1))
         end if
      end do
      !---~---
      !   Bottom face: no advective term; drainage enthalpy leaves through the bottom layer's
      ! water_heat_out (set_soil_heat_env).
      !---~---
      qwf(n) = 0.0_wp
   end subroutine water_enthalpy_faces

   !---~---
   !   deep_conductance -- the deep-temperature anchor's conductance [W/m2/K]: the bottom
   ! layer's conductivity over the distance from the bottom node down to deep_depth; zero
   ! for the geothermal (Neumann) boundary (docs/science/soil_biophysics.md eq. (12)).
   !---~---
   pure function deep_conductance(soil, profile, kappa_bot, n) result(g_deep)
      type(soil_params_t),  intent(in) :: soil
      type(soil_profile_t), intent(in) :: profile
      real(wp),             intent(in) :: kappa_bot       ! [W/m/K] bottom-layer conductivity
      integer(ik),          intent(in) :: n               ! number of active layers
      real(wp) :: g_deep, l_deep
      if (soil%thermal_bottom_bc == ENERGY_BC_DIRICHLET) then
         l_deep = soil%deep_depth - abs(profile%z_node(n))
         g_deep = kappa_bot / l_deep
      else
         g_deep = 0.0_wp
      end if
   end function deep_conductance

   !---~---
   !   bottom_heat_face -- the bottom face's heat flux [W/m2, positive up], one expression
   ! for the step, the tendency and the solve's matrix: the prescribed geothermal flux
   ! plus conduction to the deep anchor, whose conductance is zero for the geothermal
   ! boundary (docs/science/soil_biophysics.md eq. (12)).
   !---~---
   pure function bottom_heat_face(soil, forcing, g_deep, t_bot) result(hf_bot)
      type(soil_params_t),    intent(in) :: soil
      type(soil_heat_env_t), intent(in) :: forcing
      real(wp),               intent(in) :: g_deep      ! [W/m2/K] from deep_conductance
      real(wp),               intent(in) :: t_bot       ! [K] bottom-layer temperature
      real(wp) :: hf_bot
      hf_bot = forcing%geothermal - g_deep * (t_bot - soil%deep_temp)
   end function bottom_heat_face

   !---~---
   !   soil_energy_step_implicit -- one patch's soil thermal column advanced over dt by
   ! backward Euler in the layers' energies (docs/science/soil_biophysics.md eq. (10)):
   ! Newton on each layer's balance dz (E - E^n)/dt = face divergence + source, with the
   ! faces at the temperatures the new energies give on the freezing curve and the
   ! conductivities held at the step's start. The energies are then committed from the
   ! faces at the solution, so the column's budget closes to round-off whatever Newton's
   ! residual, and the temperatures diagnosed from them.
   !---~---
   subroutine soil_energy_step_implicit(col, forcing, profile, soil, dt, flux, n_eval, n_inversion)
      !---~---
      !   The layers' energy, temperature and liquid fraction; on entry, the temperatures are where
      ! the layers' phase inversions start (porous_layer_temp): those at the step's start.
      !---~---
      type(soil_state_t),   intent(inout) :: col
      type(soil_heat_env_t),      intent(in)    :: forcing
      type(soil_profile_t),        intent(in)    :: profile
      type(soil_params_t),         intent(in)    :: soil
      real(wp),                    intent(in)    :: dt        ! [s]
      type(soil_heat_out_t),         intent(out)   :: flux    ! bottom heat flux, budget residual, heat capacity
      !---~---
      !   For the work counts: the column's balance evaluations, and its layers' energy-to-
      ! temperature inversions on their freezing curves (the start's, each evaluation's, the end's).
      !---~---
      integer(ik), optional,       intent(out)   :: n_eval, n_inversion

      integer(ik) :: n, k, it, ib
      logical     :: singular, pivot_floored
      real(wp), dimension(n_soil_layer_max) :: fl_n, kappa, kf, q_src, e_n, e_new, e_try, step
      real(wp), dimension(n_soil_layer_max) :: lo_t, di_t, up_t, a, b, c, rhs
      real(wp) :: g_deep, g_face, w_cp, lam, norm_try, e0, e1
      type(soil_column_eval_t) :: now, try
      integer(ik) :: evals   ! the column's balance evaluations

      n = profile%n_active
      evals = 0_ik

      !---~---
      !   Each layer's temperature, liquid fraction and apparent heat capacity at the step's
      ! start, and its ice-aware conductivity, held over the step.
      !---~---
      e_n(1:n) = col%energy(1:n)
      call porous_energy_state(e_n(1:n), forcing%soil_water(1:n), profile%dry_heat_capacity(1:n),                &
                            profile%layer_curve(1:n), now%temp(1:n), fl_n(1:n), now%de(1:n), first_temp=col%temp(1:n))
      do k = 1_ik, n
         kappa(k) = layer_thermal_conductivity(forcing%soil_water(k), fl_n(k), profile%theta_sat(k),           &
                                               profile%solid_conductivity(k), profile%dry_conductivity(k),       &
                                               profile%sat_conductivity_liq(k), profile%sat_conductivity_ice(k))
      end do
      call face_conductivity(profile%dz, kappa, n, kf)
      g_deep = deep_conductance(soil, profile, kappa(n), n)
      do k = 1_ik, n
         q_src(k) = -forcing%water_heat_out(k) / profile%dz(k)               ! [W/m3] source (sink is negative)
      end do

      !---~---
      !   The balance's slopes in the temperatures [W/m2/K], fixed over the step: conduction
      ! across each face and to the deep anchor, and the water's enthalpy, whose upwind
      ! donor's temperature sets it. lo_t, di_t and up_t are row k's slopes in T(k-1), T(k)
      ! and T(k+1).
      !---~---
      lo_t(1:n) = 0.0_wp
      di_t(1:n) = 0.0_wp
      up_t(1:n) = 0.0_wp
      do k = 1_ik, n - 1_ik
         g_face = kf(k) / profile%dz_node(k)
         di_t(k)      = di_t(k) + g_face
         up_t(k)      = up_t(k) - g_face
         di_t(k+1)    = di_t(k+1) + g_face
         lo_t(k+1)    = lo_t(k+1) - g_face
         w_cp = forcing%w_flux(k) * rho_h2o * cp_liq
         if (forcing%w_flux(k) <= 0.0_wp) then                               ! down: layer k gives
            di_t(k)   = di_t(k) - w_cp
            lo_t(k+1) = lo_t(k+1) + w_cp
         else                                                                ! up: layer k+1 gives
            up_t(k)   = up_t(k) - w_cp
            di_t(k+1) = di_t(k+1) + w_cp
         end if
      end do
      di_t(n) = di_t(n) + g_deep

      !---~---
      !   Newton on the energies. Each step's Jacobian is the slopes above over each layer's
      ! apparent heat capacity, plus dz/dt on the diagonal; a step that does not lower the
      ! worst residual is halved, up to SOIL_STEP_HALVINGS times.
      !---~---
      e_new(1:n) = e_n(1:n)
      call column_balance(e_new, now)
      evals = 1_ik
      flux%iterations = 0_ik
      pivot_floored = .false.
      do it = 1_ik, SOIL_STEP_ITER_MAX
         if (now%norm <= SOIL_STEP_TOL) exit
         do k = 1_ik, n
            b(k) = profile%dz(k) / dt + di_t(k) / now%de(k)
            a(k) = 0.0_wp
            c(k) = 0.0_wp
            if (k > 1_ik) a(k) = lo_t(k) / now%de(k-1)
            if (k < n)    c(k) = up_t(k) / now%de(k+1)
            rhs(k) = -now%res(k)          ! a named array: an expression here is copied to a temporary
         end do
         call thomas_solve(a, b, c, rhs, step, n, singular)
         if (singular) then
            pivot_floored = .true.     ! the step is no Newton step: the iterate stays as it is, and the solve is unconverged
            exit
         end if
         lam = 1.0_wp
         do ib = 0_ik, SOIL_STEP_HALVINGS
            e_try(1:n) = e_new(1:n) + lam * step(1:n)
            call eval_column(e_try, try)
            evals    = evals + 1_ik
            norm_try = try%norm
            if (norm_try < now%norm) exit
            lam = 0.5_wp * lam
         end do
         e_new(1:n) = e_try(1:n)
         now = try
         flux%iterations = it
      end do
      !--- Out of iterations or of halvings, the iterate is committed as it stands; the flag says so.
      flux%converged = now%norm <= SOIL_STEP_TOL .and. .not. pivot_floored

      !--- Conservative commit: each layer's energy from the faces at the solution.
      e0 = 0.0_wp
      e1 = 0.0_wp
      do k = 1_ik, n
         e0  = e0 + e_n(k) * profile%dz(k)
         col%energy(k) = e_n(k) + dt / profile%dz(k) * ((now%hf(k) - now%hf(k-1)) + (now%qwf(k) - now%qwf(k-1))) &
                              + dt * q_src(k)
         e1  = e1 + col%energy(k) * profile%dz(k)
      end do

      !--- Temperature and liquid fraction from the new energy.
      call porous_layer_temp(col%energy(1:n), forcing%soil_water(1:n), profile%dry_heat_capacity(1:n),        &
                           profile%layer_curve(1:n), col%temp(1:n), col%fliq(1:n), first_temp=now%temp(1:n))

      !--- Diagnostics and the column's energy budget.
      flux%bottom_heat  = -now%hf(n)
      !---~---
      !   The column budget carries the boundary water enthalpy too; the interior faces
      ! telescope out of the sum exactly, as they must.
      !---~---
      flux%energy_resid = (e1 - e0) - dt * (forcing%g_top - flux%bottom_heat                   &
                          - sum(forcing%water_heat_out(1:n)) + (now%qwf(n) - now%qwf(0)))
      flux%heat_capacity = sum(soil_volumetric_heat_capacity(forcing%soil_water(1:n), fl_n(1:n),              &
                                                             profile%dry_heat_capacity(1:n)) * profile%dz(1:n))
      if (present(n_eval))      n_eval      = evals
      if (present(n_inversion)) n_inversion = n * (evals + 1_ik)

   contains

      !---~---
      !   The column at energies e: each layer's temperature and apparent heat capacity on its
      ! freezing curve, the faces at those temperatures, each layer's balance residual
      ! [W/m2], and the worst residual as the temperature change [K] it would need.
      !---~---
      subroutine eval_column(e, ev)
         real(wp),                 intent(in)    :: e(:)
         type(soil_column_eval_t), intent(inout) :: ev
         real(wp)    :: fliq
         integer(ik) :: k
         do k = 1_ik, n
            call porous_energy_state(e(k), forcing%soil_water(k), profile%dry_heat_capacity(k), profile%layer_curve(k),&
                                  ev%temp(k), fliq, ev%de(k), first_temp=now%temp(k))
         end do
         call column_balance(e, ev)
      end subroutine eval_column

      !--- The faces and each layer's residual at ev's temperatures and apparent heat capacities.
      subroutine column_balance(e, ev)
         real(wp),                 intent(in)    :: e(:)
         type(soil_column_eval_t), intent(inout) :: ev
         integer(ik) :: k
         ev%hf(0) = -forcing%g_top
         do k = 1_ik, n - 1_ik
            ev%hf(k) = -kf(k) * (ev%temp(k) - ev%temp(k+1)) / profile%dz_node(k)
         end do
         ev%hf(n) = bottom_heat_face(soil, forcing, g_deep, ev%temp(n))
         call water_enthalpy_faces(forcing, ev%temp, n, ev%qwf)
         ev%norm = 0.0_wp
         do k = 1_ik, n
            ev%res(k) = profile%dz(k) * ((e(k) - e_n(k)) / dt - q_src(k))                                      &
                        - ((ev%hf(k) - ev%hf(k-1)) + (ev%qwf(k) - ev%qwf(k-1)))
            ev%norm = max(ev%norm, abs(ev%res(k)) * dt / (profile%dz(k) * ev%de(k)))
         end do
      end subroutine column_balance

   end subroutine soil_energy_step_implicit

   !---~---
   !   soil_energy_time_deriv -- the soil column's tendency dE_k/dt [W/m3]:
   ! soil_energy_step_implicit's flux divergence and sources with the faces at the current
   ! temperatures (docs/science/soil_biophysics.md eq. (10)). It changes no state;
   ! bottom_face is the bottom face's heat flux.
   !---~---
   pure subroutine soil_energy_time_deriv(col, forcing, profile, soil, dedt, bottom_face)
      type(soil_state_t),   intent(in)  :: col
      type(soil_heat_env_t),      intent(in)  :: forcing
      type(soil_profile_t),        intent(in)  :: profile
      type(soil_params_t),         intent(in)  :: soil
      real(wp),                    intent(out) :: dedt(n_soil_layer_max)   ! [W/m3] dE/dt per layer (0 for k>n)
      real(wp), optional,          intent(out) :: bottom_face   ! [W/m2] bottom-face heat flux, positive up

      integer(ik) :: n, k
      real(wp), dimension(n_soil_layer_max)   :: t_n, fl_n, kappa, kf
      real(wp), dimension(0:n_soil_layer_max) :: hf, qwf
      real(wp) :: g_deep

      dedt = 0.0_wp
      n = profile%n_active

      !--- Each layer's temperature, liquid fraction and conductivity at its current energy.
      call layer_thermal_state(col, forcing, profile, n, t_n, fl_n, kappa)
      call face_conductivity(profile%dz, kappa, n, kf)

      !--- Conductive faces at the current temperatures (explicit).
      hf(0)  = -forcing%g_top
      do k = 1_ik, n - 1_ik
         hf(k) = -kf(k) * (t_n(k) - t_n(k+1)) / profile%dz_node(k)
      end do
      g_deep = deep_conductance(soil, profile, kappa(n), n)
      hf(n)  = bottom_heat_face(soil, forcing, g_deep, t_n(n))
      if (present(bottom_face)) bottom_face = hf(n)
      !--- Water-enthalpy faces at T^n, the same rule the implicit step applies at T^{n+1}.
      call water_enthalpy_faces(forcing, t_n, n, qwf)

      !--- dE_k/dt = flux divergence + source (q_src = -water_heat_out/dz).
      do k = 1_ik, n
         dedt(k) = ((hf(k) - hf(k-1)) + (qwf(k) - qwf(k-1))) / profile%dz(k)                        &
                   - forcing%water_heat_out(k) / profile%dz(k)
      end do
   end subroutine soil_energy_time_deriv

end module ed_soil_heat
