! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_fast_integ_water_derivs -- the soil-plant water network's flows, inflows and Jacobian at
! one state, free of side effects (docs/science/soil_plant_water.md §1-§2):
!   * set_water_state / unknowns_from_water -- the network's state from the model's, and the
!     unknowns it solves for;
!   * water_derivs -- the flows, inflows and Jacobian at one state, in three parts: the core's
!     (core_derivs), each cohort's at the core's state (cohort_derivs), and each cohort's uptake
!     out of the core (cohort_into_core);
!   * node_balance / core_node_relations / wood_potentials / pond_slack_head -- one node's
!     balance, the water relations of the core nodes, and the wood's potentials;
!   * kirchhoff_face -- a face's head between two materials.
! The march's right-hand sides are ed_fast_integ_derivs'.
!---~---
module ed_fast_integ_water_derivs
   use ed_kinds,                 only : wp, ik
   use ed_constants,             only : tiny_num, rho_h2o, grav_head
   use ed_ground_surface_lib,    only : exposed_shares
   use ed_fast_integ_types,      only : fast_static_state_t
   use ed_fast_integ_water_types, only : water_drive_t, water_tend_t, water_work_t, ensure_water_capacity, &
                                        POND, WOOD, LEAF, water_porous_t, water_state_t
   use ed_soil_hydr_lib,         only : soil_water_relations, soil_theta_to_unknown, pond_water_relations, &
                                        pond_water_to_head, soil_ice_t, soil_layer_curve_t, kirchhoff_state
   use ed_plant_hydr_lib,        only : tissue_water_relations, tissue_water_to_rwc, tissue_rwc_to_unknown, &
                                        tissue_psi_to_rwc
   use ed_plant_hydraulics,      only : supply_limited_transpiration, root_water_uptake_profile, &
                                        xylem_sapflow, root_water_uptake
   use ed_soil_water,            only : bottom_flux, dry_layer_resistance, ground_vapour, &
                                        store_vapour_path, vapour_path_t
   use ed_linear_algebra,        only : arrowhead_system_t
   use ed_numerics,              only : smooth_max0
   use ed_soil_params,           only : soil_profile_t, soil_params_t
   use ed_pft_params,            only : hydraulics_table_t
   use ed_ground_surface_params, only : N_POROUS
   implicit none
   private

   public :: set_water_state, unknowns_from_water, water_derivs, node_balance, core_node_relations
   public :: core_derivs, cohort_derivs, cohort_into_core
   public :: wood_potentials, pond_slack_head, kirchhoff_face, same_material

   !---~---
   !   [-] A path's gravity term is the mean conductivity over the heads from its upper end's up to
   ! its lower end's (half_gravity), the rise taken as a smooth positive part over this share of
   ! the path's length: one tenth, so K at the upper end where the lower end is drier and the
   ! span's mean where it is wetter join without a corner. The path is a half-cell, or both halves
   ! of a face between two nodes of one material (kirchhoff_face). A numerical choice.
   !---~---
   real(wp), parameter :: GRAV_BLEND = 0.1_wp
   !--- [m] A head on the pond face's line below zero head, where an empty pond's slack is read (pond_slack_head).
   real(wp), parameter :: SLACK_PROBE_HEAD = -1.0e-6_wp
   !---~---
   !   A face's head between two materials (kirchhoff_face): the most iterations; the share of the
   ! two halves' flows within which they count as one; and the step, relative to the head or to a
   ! millimetre near zero head, below which it stops moving. Newton, kept in a bracket that always
   ! holds the face's head, takes 4-6 iterations from the halves' conductances, fewer from the head
   ! the last evaluation found; the cap is a backstop. The share's consumer is the network's
   ! balance, which reads the face's flow: that flow folds one more Newton step in, so its error is
   ! second order in the halves' mismatch, a millionth of the flow leaving it far below any balance
   ! the network's Newton resolves.
   !---~---
   integer(ik), parameter :: FACE_HEAD_ITER_MAX  = 80_ik
   real(wp),    parameter :: FACE_HEAD_RTOL      = 1.0e-6_wp
   real(wp),    parameter :: FACE_HEAD_STEP_RTOL = 1.0e-14_wp
   real(wp),    parameter :: FACE_HEAD_SCALE     = 1.0e-3_wp     ! [m]
   !--- The most stores that evaporate: every porous layer and the top soil layer.
   integer(ik), parameter :: N_EVAP_MAX = N_POROUS + 1_ik

   !---~---
   !   A core node's Kirchhoff state at its own head (node_kirchhoff): Phi [m2/s], dPhi/dh [m/s],
   ! K [m/s] and dK/dh [1/s]. A network's evaluation reads each node's once and hands it to the
   ! face above the node and the face below it (kirchhoff_face).
   !---~---
   type :: kirchhoff_point_t
      real(wp) :: phi, dphi, k, dk
   end type kirchhoff_point_t

contains

   !---~---
   !   set_water_state -- the network's state from the model's: each porous layer's water and
   ! each soil layer's water content and ice, the pond's water, and each cohort's leaf and wood
   ! water [kg per plant]; each store's unknown is read from its water (unknowns_from_water).
   !---~---
   subroutine set_water_state(static, profile, hyd, theta, ice, w_pond, leaf_water, wood_water, water, porous)
      type(fast_static_state_t), intent(in)    :: static
      type(soil_profile_t),      intent(in)    :: profile
      type(hydraulics_table_t),  intent(in)    :: hyd
      real(wp),                  intent(in)    :: theta(:)                       ! (nsl) [m3/m3] liquid and ice
      type(soil_ice_t),          intent(in)    :: ice(:)                         ! (nsl) each layer's ice
      real(wp),                  intent(in)    :: w_pond                         ! [kg/m2]
      real(wp),                  intent(in)    :: leaf_water(:), wood_water(:)   ! (ncoh) [kg/plant]
      type(water_work_t),        intent(inout) :: water
      type(water_porous_t), optional, intent(in) :: porous                       ! the porous layers, if any
      type(water_porous_t) :: none
      integer(ik) :: k, i, j, n_porous, soff
      n_porous = 0_ik
      if (present(porous)) n_porous = porous%n
      soff = 1_ik + n_porous
      call ensure_water_capacity(water, profile%n_active, n_porous, static%n)
      associate (st => water%state)
         st%water_soil(POND) = w_pond
         do j = 1_ik, n_porous
            st%water_soil(1_ik + j) = porous%water(j)
         end do
         do k = 1_ik, profile%n_active
            st%water_soil(soff + k) = rho_h2o * profile%dz(k) * theta(k)
         end do
         do i = 1_ik, static%n
            st%water_coh(WOOD, i) = wood_water(i) * static%nplant(i)
            st%water_coh(LEAF, i) = leaf_water(i) * static%nplant(i)
         end do
      end associate
      if (present(porous)) then
         call unknowns_from_water(static, profile, hyd, ice, porous, water%state)
      else
         call unknowns_from_water(static, profile, hyd, ice, none, water%state)
      end if
   end subroutine set_water_state

   !---~---
   !   unknowns_from_water -- each store's unknown read from the water it holds, the inverse of its
   ! curve: a porous or soil layer's with its ice held, and below its residual at its curve's dry
   ! end, the water it lacks carried as the offset (soil_ice_t), each cohort's tissues from their water per
   ! plant. A store that can hold no water -- a leafless cohort's leaves, a moss's wood, which has no
   ! sapwood or roots -- comes to rest at the other store's potential across the head to the crown, so
   ! that is its unknown, and its water is nil; with neither able to hold any, the wood starts at its
   ! curve's dry end. The pond's is its water's head, zero when it is empty; the step puts an empty
   ! pond at its slack (pond_slack_head, water_step).
   !---~---
   subroutine unknowns_from_water(static, profile, hyd, ice, porous, st)
      type(fast_static_state_t), intent(in)    :: static
      type(soil_profile_t),      intent(in)    :: profile
      type(hydraulics_table_t),  intent(in)    :: hyd
      type(soil_ice_t),          intent(in)    :: ice(:)     ! (nsl) each soil layer's ice
      type(water_porous_t),      intent(in)    :: porous     ! the porous layers in the network
      type(water_state_t),       intent(inout) :: st
      integer(ik) :: k, i, j, soff
      real(wp)    :: psi, dpsi, w, dw
      logical     :: leaf_holds, wood_holds   ! the cohort's leaves, its wood, can hold water
      soff = 1_ik + porous%n
      do j = 1_ik, porous%n
         st%tau_soil(1_ik + j) = soil_theta_to_unknown(porous%curve(j), porous%ice(j),                               &
                                                       st%water_soil(1_ik + j) / (rho_h2o * porous%depth(j)))
      end do
      do k = 1_ik, profile%n_active
         st%tau_soil(soff + k) = soil_theta_to_unknown(profile%layer_curve(k), ice(k),                             &
                                                       st%water_soil(soff + k) / (rho_h2o * profile%dz(k)))
      end do
      st%tau_soil(POND) = pond_water_to_head(st%water_soil(POND))
      do i = 1_ik, static%n
         associate (hp => hyd%pft(static%pft(i)))
            leaf_holds = hp%leaf_curve%water_sat * static%bleaf(i) > tiny_num
            wood_holds = hp%wood_curve%water_sat * static%bwood_water(i) > tiny_num
            if (wood_holds) then
               st%tau_coh(WOOD, i) = tissue_rwc_to_unknown(tissue_water_to_rwc(hp%wood_curve, static%bwood_water(i),   &
                                                                               st%water_coh(WOOD, i)                    &
                                                                               / max(static%nplant(i), tiny_num)))
            else
               st%tau_coh(WOOD, i) = tissue_rwc_to_unknown(0.0_wp)
            end if
            if (leaf_holds) then
               st%tau_coh(LEAF, i) = tissue_rwc_to_unknown(tissue_water_to_rwc(hp%leaf_curve, static%bleaf(i),      &
                                                                               st%water_coh(LEAF, i)                 &
                                                                               / max(static%nplant(i), tiny_num)))
            else
               call tissue_water_relations(hp%wood_curve, static%bwood_water(i), static%nplant(i),                &
                                           st%tau_coh(WOOD, i), psi, dpsi, w, dw)
               st%tau_coh(LEAF, i)   = tissue_rwc_to_unknown(tissue_psi_to_rwc(psi - static%crown_head(i),         &
                                                             hp%leaf_curve%pi0, hp%leaf_curve%elastic_mod))
               st%water_coh(LEAF, i) = 0.0_wp
            end if
            if (leaf_holds .and. .not. wood_holds) then
               call tissue_water_relations(hp%leaf_curve, static%bleaf(i), static%nplant(i),                      &
                                           st%tau_coh(LEAF, i), psi, dpsi, w, dw)
               st%tau_coh(WOOD, i)   = tissue_rwc_to_unknown(tissue_psi_to_rwc(psi + static%crown_head(i),         &
                                                             hp%wood_curve%pi0, hp%wood_curve%elastic_mod))
               st%water_coh(WOOD, i) = 0.0_wp
            end if
         end associate
      end do
   end subroutine unknowns_from_water

   !---~---
   !   water_derivs -- the network at one state: each store's potential and water from its
   ! curve; the flow along every path (pond to the top node, down the chain of porous layers and
   ! soil layers, the top porous and soil layers' evaporation, drainage, each cohort's uptake,
   ! sapflow and transpiration); the net inflow into each store; and, when asked, the flows'
   ! Jacobian in the stores' unknowns (sys). The core is a chain, face c joining node c to node
   ! c + 1. A node detached from the solve (cut) exchanges nothing with its neighbours: every
   ! face it touches and its roots carry nothing, though each face's slopes are still kept (in
   ! ev's face_dqa and face_dqb, and root_link), so the solve can see when its links return. A
   ! two-material face's head starts from face_head's, where given, which then keeps the one found.
   !   Its three parts are the core's flows (core_derivs), each cohort's at the core's state
   ! (cohort_derivs) and each cohort's uptake out of the core (cohort_into_core); the water step's
   ! Newton calls them apart to balance each cohort in between.
   !---~---
   subroutine water_derivs(static, profile, soil, hyd, drive, tau_soil, tau_coh, ev, sys, with_jacobian, cut,     &
                           face_head)
      type(fast_static_state_t), intent(in)    :: static
      type(soil_profile_t),      intent(in)    :: profile
      type(soil_params_t),       intent(in)    :: soil
      type(hydraulics_table_t),  intent(in)    :: hyd
      type(water_drive_t),       intent(in)    :: drive
      real(wp),                  intent(in)    :: tau_soil(:), tau_coh(:,:)
      type(water_tend_t),        intent(inout) :: ev
      type(arrowhead_system_t),  intent(inout) :: sys   ! the flows' Jacobian, written when with_jacobian
      logical,                   intent(in)    :: with_jacobian
      logical,         optional, intent(in)    :: cut(:) ! (nsoil) nodes detached from the solve
      real(wp),        optional, intent(inout) :: face_head(:)   ! (nsoil) [m] (water_work_t's)
      real(wp)    :: link(profile%n_active)   ! each rooted layer's link to the cohort (cohort_derivs)
      logical     :: is_cut(size(tau_soil))
      integer(ik) :: i
      is_cut = .false.
      if (present(cut)) is_cut = cut(1:size(tau_soil))
      call core_derivs(profile, soil, drive, tau_soil, is_cut, ev, sys, with_jacobian, face_head)
      do i = 1_ik, static%n
         call cohort_derivs(static, profile, hyd, drive, i, tau_coh(:, i), is_cut, ev, sys, with_jacobian, link)
         call cohort_into_core(static, profile, drive, i, is_cut, link, ev, sys, with_jacobian)
      end do
   end subroutine water_derivs

   !---~---
   !   core_derivs -- water_derivs's first part: the core's stores (the pond, the porous layers, the
   ! soil layers) at their unknowns and every flow between them and out of them -- the faces down
   ! the chain, the water reaching the pond, the drainage and the vapour -- into ev's core inflows
   ! and, when asked, the core block of sys, the root links cleared. The cohorts' uptake is added
   ! after (cohort_into_core).
   !---~---
   subroutine core_derivs(profile, soil, drive, tau_soil, is_cut, ev, sys, with_jacobian, face_head)
      type(soil_profile_t),      intent(in)    :: profile
      type(soil_params_t),       intent(in)    :: soil
      type(water_drive_t),       intent(in)    :: drive
      real(wp),                  intent(in)    :: tau_soil(:)
      logical,                   intent(in)    :: is_cut(:)        ! (nsoil) nodes detached from the solve
      type(water_tend_t),        intent(inout) :: ev
      type(arrowhead_system_t),  intent(inout) :: sys
      logical,                   intent(in)    :: with_jacobian
      real(wp),        optional, intent(inout) :: face_head(:)    ! (nsoil) [m] (water_work_t's)
      integer(ik) :: ca, cb, c, nsl, nsoil, n_porous, soff, m
      real(wp) :: q, dq_pa, dq_pb, dqa, dqb, qbot, dsrc, e_vap(N_EVAP_MAX), de_vap(N_EVAP_MAX, N_EVAP_MAX)
      type(kirchhoff_point_t) :: own(size(tau_soil))   ! each core node's at its own head; the pond's unread

      nsl   = profile%n_active
      n_porous = drive%porous%n
      soff  = 1_ik + n_porous
      nsoil = soff + nsl

      ev%inflow_soil = 0.0_wp
      ev%root_link   = 0.0_wp
      !---~---
      !   The Jacobian's entries are written afresh: the core's band and the evaporating stores'
      ! block (nodes 2 .. soff + 1), which the flows add into, are cleared; every other entry an
      ! evaluation touches is set outright below, and the rest stay zero from arrowhead_allocate.
      !---~---
      m = n_porous + 1_ik
      if (with_jacobian) then
         do c = 1_ik, nsoil
            sys%a(c, c) = 0.0_wp
            if (c < nsoil) then
               sys%a(c, c + 1_ik) = 0.0_wp
               sys%a(c + 1_ik, c) = 0.0_wp
            end if
         end do
         sys%a(2:soff + 1_ik, 2:soff + 1_ik) = 0.0_wp
      end if

      !--- Storage.
      do c = 1_ik, nsoil
         call core_node_relations(profile, drive, c, tau_soil(c), ev%psi_soil(c), ev%dpsi_soil(c), ev%water_soil(c), &
                                  ev%dwater_soil(c), ev%k_soil(c), ev%dk_soil(c))
      end do

      !---~---
      !   Down the chain: the pond to the top node, through the porous layers, between soil layers.
      ! Each porous and soil node's Kirchhoff state at its own head is read once, for the face above
      ! it and the face below it; the pond has none.
      !---~---
      own(POND) = kirchhoff_point_t(0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp)
      do c = POND + 1_ik, nsoil
         call node_kirchhoff(profile, drive, c, ev%psi_soil(c) / grav_head, own(c)%phi, own(c)%dphi, own(c)%k,      &
                             own(c)%dk)
      end do
      ev%face = 0.0_wp
      do c = 1_ik, nsoil - 1_ik
         ca = c
         cb = c + 1_ik
         if (present(face_head)) then
            call kirchhoff_face(profile, drive, c, ev%psi_soil(ca), ev%psi_soil(cb), q, dq_pa, dq_pb, own(ca),      &
                                own(cb), face_head(c))
         else
            call kirchhoff_face(profile, drive, c, ev%psi_soil(ca), ev%psi_soil(cb), q, dq_pa, dq_pb, own(ca), own(cb))
         end if
         dqa = dq_pa * ev%dpsi_soil(ca)
         dqb = dq_pb * ev%dpsi_soil(cb)
         ev%face_dqa(c) = dqa
         ev%face_dqb(c) = dqb
         if (is_cut(ca) .or. is_cut(cb)) then
            q   = 0.0_wp
            dqa = 0.0_wp
            dqb = 0.0_wp
         end if
         ev%face(c) = q
         call add_soil_flow(ca, cb, q, dqa, dqb)
      end do

      !--- Each node's own sources: the water reaching the pond, and the drainage.
      do c = 1_ik, nsoil
         dsrc = 0.0_wp
         call node_sources(profile, soil, drive, c, ev%psi_soil(c), ev%dpsi_soil(c), ev%k_soil(c), ev%dk_soil(c),     &
                           ev%inflow_soil(c), dsrc, qbot)
         if (with_jacobian) sys%a(c, c) = sys%a(c, c) + dsrc
         if (c == nsoil) ev%drain = qbot
      end do

      !--- The porous layers' and the top soil layer's vapour, through the one leg to the canopy air.
      call network_vapour(profile, soil, drive, ev%psi_soil(2:soff + 1_ik), ev%dpsi_soil(2:soff + 1_ik),             &
                          ev%water_soil(2:soff + 1_ik), ev%dwater_soil(2:soff + 1_ik), e_vap, de_vap)
      ev%porous_evap = 0.0_wp
      ev%porous_evap(1:n_porous) = e_vap(1:n_porous)
      ev%evap = e_vap(m)
      ev%inflow_soil(2:soff + 1_ik) = ev%inflow_soil(2:soff + 1_ik) - e_vap(1:m)
      if (with_jacobian) sys%a(2:soff + 1_ik, 2:soff + 1_ik) = sys%a(2:soff + 1_ik, 2:soff + 1_ik) + de_vap(1:m, 1:m)

   contains

      !---~---
      !   A flow q from soil node a to soil node b, with dq/dtau_a and dq/dtau_b: the inflows
      ! and, when wanted, the Jacobian of the residual (W - W0)/h - inflow.
      !---~---
      subroutine add_soil_flow(a, b, q, dqa, dqb)
         integer(ik), intent(in) :: a, b
         real(wp),    intent(in) :: q, dqa, dqb
         ev%inflow_soil(a) = ev%inflow_soil(a) - q
         ev%inflow_soil(b) = ev%inflow_soil(b) + q
         if (.not. with_jacobian) return
         sys%a(a, a) = sys%a(a, a) + dqa
         sys%a(a, b) = sys%a(a, b) + dqb
         sys%a(b, a) = sys%a(b, a) - dqa
         sys%a(b, b) = sys%a(b, b) - dqb
      end subroutine add_soil_flow

   end subroutine core_derivs

   !---~---
   !   cohort_derivs -- cohort i's two stores at its unknowns tau (its wood's and its leaves'
   ! relative water content), the core held at ev's state: each store's potential and water from
   ! its curve, its uptake from its layers, its sapflow to its leaves and its transpiration, its
   ! stores' net inflows, and, when asked, its block of sys (its rows and columns: the uptake's
   ! slopes in each rooted layer's unknown and its wood's, the 2x2 block of its stores). It writes
   ! cohort i's columns of ev and sys alone, and link, each rooted layer's link to it (the largest
   ! slope of its uptake from that layer, in either end's unknown, whether or not the layer is
   ! detached), so it can be evaluated again and again at one core state (the water step's own
   ! solve of the cohort); cohort_into_core then takes its uptake out of the core.
   !   The uptake comes from the cohort's whole root profile at once, each layer's conductance
   ! times its roots' contact with it (none once it freezes), down to its deepest rooted layer
   ! (n_rooted): the layers below take nothing and carry no slopes. The roots take nothing from
   ! the porous layers, nor from a layer detached from the solve (is_cut).
   !---~---
   subroutine cohort_derivs(static, profile, hyd, drive, i, tau, is_cut, ev, sys, with_jacobian, link)
      type(fast_static_state_t), intent(in)    :: static
      type(soil_profile_t),      intent(in)    :: profile
      type(hydraulics_table_t),  intent(in)    :: hyd
      type(water_drive_t),       intent(in)    :: drive
      integer(ik),               intent(in)    :: i
      real(wp),                  intent(in)    :: tau(:)      ! (2) its wood's and leaves' unknowns
      logical,                   intent(in)    :: is_cut(:)   ! (nsoil) nodes detached from the solve
      type(water_tend_t),        intent(inout) :: ev
      type(arrowhead_system_t),  intent(inout) :: sys
      logical,                   intent(in)    :: with_jacobian
      real(wp),                  intent(out)   :: link(:)     ! (nsl) [kg/m2/s per unit unknown]
      integer(ik) :: k, c, nr, nsl, nsoil, soff
      real(wp)    :: psi_w, dpsi_w, u_sum, du_wood, dqa, dqb, s, ds_w, ds_l, e, de
      real(wp)    :: du_dpsi(profile%n_active), du_dk(profile%n_active)
      nsl   = profile%n_active
      soff  = 1_ik + drive%porous%n
      nsoil = soff + nsl
      nr    = min(static%n_rooted(i), nsl)
      associate (hp => hyd%pft(static%pft(i)))
         call tissue_water_relations(hp%wood_curve, static%bwood_water(i), static%nplant(i), tau(WOOD),           &
                                     ev%psi_coh(WOOD, i), ev%dpsi_coh(WOOD, i), ev%water_coh(WOOD, i),           &
                                     ev%dwater_coh(WOOD, i))
         call tissue_water_relations(hp%leaf_curve, static%bleaf(i), static%nplant(i), tau(LEAF),                 &
                                     ev%psi_coh(LEAF, i), ev%dpsi_coh(LEAF, i), ev%water_coh(LEAF, i),           &
                                     ev%dwater_coh(LEAF, i))
         psi_w  = ev%psi_coh(WOOD, i)
         dpsi_w = ev%dpsi_coh(WOOD, i)
         !--- Uptake from its layers; its sums kept in scalars over its layers and written once.
         call root_water_uptake_profile(nr, static%g_rhizo(1:nr, i), drive%root_contact(1:nr),                       &
                                        ev%k_soil(soff+1:soff+nr), ev%psi_soil(soff+1:soff+nr), profile%z_node(1:nr), &
                                        psi_w, ev%uptake(1:nr, i), du_dpsi(1:nr), du_dk(1:nr))
         ev%uptake(nr+1:nsl, i) = 0.0_wp
         link(nr+1:nsl) = 0.0_wp
         if (with_jacobian) then
            sys%b(soff+nr+1:nsoil, i) = 0.0_wp
            sys%c(soff+nr+1:nsoil, i) = 0.0_wp
         end if
         u_sum   = 0.0_wp
         du_wood = 0.0_wp
         do k = 1_ik, nr
            c = soff + k
            link(k) = max(abs(du_dpsi(k) * ev%dpsi_soil(c) + du_dk(k) * ev%dk_soil(c)), abs(du_dpsi(k) * dpsi_w))
            if (is_cut(c)) ev%uptake(k, i) = 0.0_wp
            if (static%g_rhizo(k, i) <= 0.0_wp .or. is_cut(c)) then
               if (with_jacobian) then
                  sys%b(c, i) = 0.0_wp
                  sys%c(c, i) = 0.0_wp
               end if
               cycle
            end if
            u_sum = u_sum + ev%uptake(k, i)
            if (with_jacobian) then
               dqa = du_dpsi(k) * ev%dpsi_soil(c) + du_dk(k) * ev%dk_soil(c)
               dqb = -du_dpsi(k) * dpsi_w
               sys%b(c, i) = dqb
               sys%c(c, i) = -dqa
               du_wood = du_wood - dqb
            end if
         end do
         !--- Sapflow to its leaves, and their transpiration.
         call xylem_sapflow(static%k_plant(i), psi_w, ev%psi_coh(LEAF, i), static%crown_head(i), hp%wood_psi50,       &
                            hp%wood_kexp, hp%vuln_table, s, ds_w, ds_l)
         call supply_limited_transpiration(drive%e_demand(i), tau(LEAF), hp%rwc_close, e, de)
      end associate
      ev%sapflow(i) = s
      ev%transp(i)  = e
      ev%inflow_coh(WOOD, i) = u_sum - s
      ev%inflow_coh(LEAF, i) = s - e
      if (with_jacobian) then
         dqa = ds_w * ev%dpsi_coh(WOOD, i)
         dqb = ds_l * ev%dpsi_coh(LEAF, i)
         sys%d(WOOD, WOOD, i) = du_wood + dqa
         sys%d(WOOD, LEAF, i) = dqb
         sys%d(LEAF, WOOD, i) = -dqa
         sys%d(LEAF, LEAF, i) = -dqb + de
      end if
   end subroutine cohort_derivs

   !---~---
   !   cohort_into_core -- water_derivs's last part, for cohort i as cohort_derivs left it: its uptake
   ! out of each layer it roots in, with the uptake's slope in that layer's own unknown, and each
   ! layer's root link, the largest over its cohorts (link).
   !---~---
   subroutine cohort_into_core(static, profile, drive, i, is_cut, link, ev, sys, with_jacobian)
      type(fast_static_state_t), intent(in)    :: static
      type(soil_profile_t),      intent(in)    :: profile
      type(water_drive_t),       intent(in)    :: drive
      integer(ik),               intent(in)    :: i
      logical,                   intent(in)    :: is_cut(:)   ! (nsoil)
      real(wp),                  intent(in)    :: link(:)     ! (nsl) cohort_derivs's
      type(water_tend_t),        intent(inout) :: ev
      type(arrowhead_system_t),  intent(inout) :: sys
      logical,                   intent(in)    :: with_jacobian
      integer(ik) :: k, c, soff
      soff = 1_ik + drive%porous%n
      do k = 1_ik, min(static%n_rooted(i), profile%n_active)
         c = soff + k
         ev%root_link(c) = max(ev%root_link(c), link(k))
         if (static%g_rhizo(k, i) <= 0.0_wp .or. is_cut(c)) cycle
         ev%inflow_soil(c) = ev%inflow_soil(c) - ev%uptake(k, i)
         if (with_jacobian) sys%a(c, c) = sys%a(c, c) - sys%c(c, i)
      end do
   end subroutine cohort_into_core

   !---~---
   !   Core node c's potential, water and conductivity at its unknown, with their slopes: the
   ! pond (its conductivity the node below's, saturated, at that node's ice impedance, since its
   ! path lies in it), a porous layer, or a soil layer.
   !---~---
   pure subroutine core_node_relations(profile, drive, c, tau, psi, dpsi, w, dw, kc, dkc)
      type(soil_profile_t), intent(in)  :: profile
      type(water_drive_t),  intent(in)  :: drive
      integer(ik),          intent(in)  :: c
      real(wp),             intent(in)  :: tau
      real(wp),             intent(out) :: psi, dpsi, w, dw, kc, dkc
      integer(ik) :: soff
      soff = 1_ik + drive%porous%n
      if (c == POND) then
         call pond_water_relations(tau, psi, dpsi, w, dw)
         if (drive%porous%n > 0_ik) then
            kc = drive%porous%curve(1)%ksat * drive%porous%ice(1)%impedance
         else
            kc = profile%ksat(1) * drive%ice(1)%impedance
         end if
         dkc = 0.0_wp
      else if (c <= soff) then
         call soil_water_relations(drive%porous%curve(c - 1_ik), drive%porous%ice(c - 1_ik), tau, psi, dpsi, w, dw,   &
                                   kc, dkc)
      else
         call soil_water_relations(profile%layer_curve(c - soff), drive%ice(c - soff), tau, psi, dpsi, w, dw, kc, dkc)
      end if
   end subroutine core_node_relations

   !---~---
   !   The flow down face c of the chain [kg/m2/s], from node c to node c + 1, and its slopes in the
   ! two nodes' potentials [per MPa] (docs/science/soil_biophysics.md eqs. (3)-(4)). Each side of the face is
   ! a half-cell of its node's material, from the node to the face, which carries
   !     q = (Phi(h_upper) - Phi(h_lower)) / l + G,
   ! Phi the material's Kirchhoff potential (kirchhoff_state) times its node's ice impedance, l the
   ! half-cell's length and G its gravity term (half_gravity). The flow rises with the upper head
   ! and falls with the lower one at every state. Without gravity it is exact for steady flow
   ! through a uniform half-cell however dry or steep it is; with it, exact at uniform head and at
   ! hydrostatic equilibrium, and up to 10 % high where a wet half-cell drains into a drier one.
   ! Three kinds of face:
   !   * the pond's: the face sits at the pond's head, the whole path the top node's half-cell.
   !     Below zero head (an empty pond's slack) the face follows the line it has at zero head, so
   !     an empty pond's head measures the surface's spare capacity (pond_slack_head);
   !   * one material on both sides (same_material): one path, Phi over the whole length;
   !   * two materials: the face's head is where the two halves carry one flow, found by Newton
   !     kept within a bracket that always holds it, from the caller's guess (the head the last
   !     evaluation found) where the bracket holds that; the flow's slopes are the halves' in series.
   !     The flow is the halves' at the face's head with one more Newton step folded in, which
   !     weighs each half by the other's slope: the half that limits the flow sets it. Where one
   !     half conducts 1e16 times the other (a frozen litter over a thawed soil), the face's head
   !     to round-off still leaves the conducting half's flow off by more than the whole flow.
   !---~---
   pure subroutine kirchhoff_face(profile, drive, c, psi_a, psi_b, q, dq_pa, dq_pb, own_a, own_b, head)
      type(soil_profile_t), intent(in)  :: profile
      type(water_drive_t),  intent(in)  :: drive
      integer(ik),          intent(in)  :: c
      real(wp),             intent(in)  :: psi_a, psi_b            ! [MPa] the upper and lower nodes'
      real(wp),             intent(out) :: q, dq_pa, dq_pb
      !---~---
      !   The upper and lower nodes' Kirchhoff states at their own heads, if the caller has them (a
      ! network's evaluation reads each node's once for both of its faces); else they are read
      ! here. The pond's is not used.
      !---~---
      type(kirchhoff_point_t), optional, intent(in) :: own_a, own_b
      !--- [m] A two-material face's head: in, a first guess, taken where the bracket holds it; out, the head found.
      real(wp),                optional, intent(inout) :: head
      real(wp)    :: ha, hb, hp, l_a, l_b, ll, f, fn, lo, hi, g, dg, ga, gb, qa, qb, aa, af, bf, bb, dq_ha, dq_hb
      real(wp)    :: pa, dpa, ka, dka, pb, dpb, kb, dkb, paf, dpaf, kaf, dkaf, pbf, dpbf, kbf, dkbf
      real(wp)    :: gr, gr_u, gr_l, gra, gra_u, gra_l, grb, grb_u, grb_l
      integer(ik) :: it
      ha = psi_a / grav_head
      hb = psi_b / grav_head
      call half_cells(profile, drive, c, l_a, l_b)
      if (c == POND) then
         !--- The pond: the top node's half-cell from the pond's head, at zero head below it (the slack).
         call own_state(c + 1_ik, hb, own_b, pb, dpb, kb, dkb)
         hp = ha
         if (ha < 0.0_wp) hp = 0.0_wp
         call node_kirchhoff(profile, drive, c + 1_ik, hp, pa, dpa, ka, dka)
         call half_gravity(profile, drive, c + 1_ik, hp, hb, l_b, pa, dpa, dka, gr, gr_u, gr_l)
         q     = (pa - pb) / l_b + gr
         dq_ha = dpa / l_b + gr_u
         dq_hb = -dpb / l_b + gr_l
         if (hp /= ha) q = q + dq_ha * ha                     ! the line at zero head, carried on below it
      else if (same_material(profile, drive, c)) then
         !--- One material: one path over both halves, so the lower node's state at its head is this material's.
         call own_state(c, ha, own_a, pa, dpa, ka, dka)
         if (present(own_b)) then
            call own_state(c + 1_ik, hb, own_b, pb, dpb, kb, dkb)
         else
            call node_kirchhoff(profile, drive, c, hb, pb, dpb, kb, dkb)
         end if
         ll = l_a + l_b
         call half_gravity(profile, drive, c, ha, hb, ll, pa, dpa, dka, gr, gr_u, gr_l)
         q     = (pa - pb) / ll + gr
         dq_ha = dpa / ll + gr_u
         dq_hb = -dpb / ll + gr_l
      else
         !---~---
         !   Two materials: the face's head f, where the upper half's flow qa equals the lower half's
         ! qb. g = qa - qb falls as f rises. Above hi the upper half carries water up and the lower
         ! one down, below lo the reverse (each half carries at least its conductivity at the head
         ! nearer the face), so [lo, hi] holds the root. Newton from both halves at their nodes'
         ! conductivities, kept in the bracket, which each evaluation narrows; a step that leaves it
         ! halves it, geometrically in |h| where the heads are far below zero.
         !---~---
         call own_state(c, ha, own_a, pa, dpa, ka, dka)
         call own_state(c + 1_ik, hb, own_b, pb, dpb, kb, dkb)
         lo = min(ha, hb - l_b)
         hi = max(ha + l_a, hb)
         ga = ka / l_a
         gb = max(kb, tiny_num) / l_b
         f  = (ga * (ha + l_a) + gb * (hb - l_b)) / (ga + gb)
         f  = min(max(f, lo), hi)
         if (present(head)) then
            if (head > lo .and. head < hi) f = head
         end if
         do it = 1_ik, FACE_HEAD_ITER_MAX
            call node_kirchhoff(profile, drive, c, f, paf, dpaf, kaf, dkaf)
            call node_kirchhoff(profile, drive, c + 1_ik, f, pbf, dpbf, kbf, dkbf)
            call half_gravity(profile, drive, c, ha, f, l_a, pa, dpa, dka, gra, gra_u, gra_l)
            call half_gravity(profile, drive, c + 1_ik, f, hb, l_b, pbf, dpbf, dkbf, grb, grb_u, grb_l)
            qa = (pa - paf) / l_a + gra
            qb = (pbf - pb) / l_b + grb
            g  = qa - qb
            if (abs(g) <= FACE_HEAD_RTOL * (abs(qa) + abs(qb)) + 1.0e-30_wp) exit   ! clamp-ok: no flow at all
            if (g > 0.0_wp) then
               lo = f
            else
               hi = f
            end if
            dg = (-dpaf / l_a + gra_l) - (dpbf / l_b + grb_u)
            fn = f - g / min(dg, -tiny_num)
            if (.not. (fn > lo .and. fn < hi)) then
               if (hi < 0.0_wp .and. lo < 4.0_wp * hi) then
                  fn = -sqrt(lo * hi)
               else
                  fn = 0.5_wp * (lo + hi)
               end if
            end if
            if (abs(fn - f) <= FACE_HEAD_STEP_RTOL * max(FACE_HEAD_SCALE, abs(f))) exit
            f = fn
         end do
         if (present(head)) head = f
         aa = dpa / l_a + gra_u                               ! the upper half's slope in its node's head
         af = -dpaf / l_a + gra_l                             ! ... in the face's head
         bf = dpbf / l_b + grb_u                              ! the lower half's slope in the face's head
         bb = -dpb / l_b + grb_l                              ! ... in its node's head
         q  = (bf * qa - af * qb) / (bf - af)                 ! the limiting half's flow
         dq_ha = aa * bf / (bf - af)                          ! the two halves in series
         dq_hb = bb * (-af) / (bf - af)
      end if
      q     = rho_h2o * q
      dq_pa = rho_h2o * dq_ha / grav_head
      dq_pb = rho_h2o * dq_hb / grav_head
   contains
      !--- Node n's Kirchhoff state at its own head h: the caller's (own), if given, else read here.
      pure subroutine own_state(n, h, own, phi, dphi, k, dk)
         integer(ik),                       intent(in)  :: n
         real(wp),                          intent(in)  :: h
         type(kirchhoff_point_t), optional, intent(in)  :: own
         real(wp),                          intent(out) :: phi, dphi, k, dk
         if (present(own)) then
            phi  = own%phi
            dphi = own%dphi
            k    = own%k
            dk   = own%dk
         else
            call node_kirchhoff(profile, drive, n, h, phi, dphi, k, dk)
         end if
      end subroutine own_state
   end subroutine kirchhoff_face

   !---~---
   !   A path's gravity term G [m/s] and its slopes in its upper and lower ends' heads: the path
   ! (a half-cell, or both halves of a one-material face) of node n's material from head hu at its
   ! upper end to hl at its lower end, length l; phi_u, k_u and dk_u its Phi, K and dK/dh at hu.
   ! G is the mean conductivity over the heads from
   ! hu up to hu + s, s the lower end's rise above the upper one (a smooth positive part over
   ! GRAV_BLEND l): K(hu) where the lower end is drier, which keeps the flow rising with the upper
   ! head where water enters a dry layer, and the span's mean where it is wetter, so a column at
   ! hydrostatic equilibrium carries nothing.
   !---~---
   pure subroutine half_gravity(profile, drive, n, hu, hl, l, phi_u, k_u, dk_u, g, dg_hu, dg_hl)
      type(soil_profile_t), intent(in)  :: profile
      type(water_drive_t),  intent(in)  :: drive
      integer(ik),          intent(in)  :: n
      real(wp),             intent(in)  :: hu, hl, l, phi_u, k_u, dk_u
      real(wp),             intent(out) :: g, dg_hu, dg_hl
      real(wp) :: s, ds, phi_s, k_s, kk, dk_s, dgds
      call smooth_max0(hl - hu, GRAV_BLEND * l, s, ds)
      if (s <= 1.0e-9_wp * max(1.0_wp, abs(hu))) then         ! the span's limit: K(hu) + K'(hu) s / 2
         g = k_u + 0.5_wp * dk_u * s
         dgds = 0.5_wp * dk_u
         dg_hu = dk_u - ds * dgds
         dg_hl = ds * dgds
         return
      end if
      call node_kirchhoff(profile, drive, n, hu + s, phi_s, k_s, kk, dk_s)
      g = (phi_s - phi_u) / s
      dgds = (k_s - g) / s
      dg_hu = (k_s - k_u) / s - ds * dgds
      dg_hl = ds * dgds
   end subroutine half_gravity

   !--- Face c's half-cell lengths [m]: above it (none for the pond's face) and below it.
   pure subroutine half_cells(profile, drive, c, l_a, l_b)
      type(soil_profile_t), intent(in)  :: profile
      type(water_drive_t),  intent(in)  :: drive
      integer(ik),          intent(in)  :: c
      real(wp),             intent(out) :: l_a, l_b
      integer(ik) :: n_porous, j
      n_porous = drive%porous%n
      if (c == POND) then
         l_a = 0.0_wp
      else if (c <= n_porous + 1_ik) then
         l_a = 0.5_wp * drive%porous%depth(c - 1_ik)
      else
         j = c - 1_ik - n_porous
         l_a = profile%z_node(j) - profile%soil_layer_z(j + 1_ik)
      end if
      if (c < n_porous + 1_ik) then
         l_b = 0.5_wp * drive%porous%depth(c)
      else
         j = c - n_porous
         l_b = profile%soil_layer_z(j) - profile%z_node(j)
      end if
   end subroutine half_cells

   !---~---
   !   Whether face c joins two nodes of one material: the same conductivity curve and the same ice
   ! (impedance and the head its pores fill at). Never a porous layer and a soil layer.
   !---~---
   pure logical function same_material(profile, drive, c)
      type(soil_profile_t), intent(in) :: profile
      type(water_drive_t),  intent(in) :: drive
      integer(ik),          intent(in) :: c
      integer(ik) :: n_porous, j
      n_porous = drive%porous%n
      same_material = .false.
      if (c <= n_porous + 1_ik) then
         if (c >= n_porous + 1_ik) return
         j = c - 1_ik
         same_material = same_curve(drive%porous%curve(j), drive%porous%curve(j + 1_ik))                    &
                         .and. same_ice(drive%porous%ice(j), drive%porous%ice(j + 1_ik))
      else
         j = c - 1_ik - n_porous
         same_material = same_curve(profile%layer_curve(j), profile%layer_curve(j + 1_ik))                  &
                         .and. same_ice(drive%ice(j), drive%ice(j + 1_ik))
      end if
   contains
      pure logical function same_curve(u, v)
         type(soil_layer_curve_t), intent(in) :: u, v
         same_curve = u%retention == v%retention .and. u%par_a == v%par_a .and. u%par_n == v%par_n            &
                      .and. u%ksat == v%ksat
      end function same_curve
      pure logical function same_ice(u, v)
         type(soil_ice_t), intent(in) :: u, v
         same_ice = u%impedance == v%impedance .and. u%head_full == v%head_full
      end function same_ice
   end function same_material

   !---~---
   !   Node n's Phi [m2/s], dPhi/dh [m/s], K [m/s] and dK/dh [1/s] at head h, its material's
   ! (kirchhoff_state) times its ice impedance. Ice in its pores holds the liquid at the head that
   ! fills the pores the ice leaves (soil_ice_t's head_full), where the node's own conductivity
   ! stays (soil_water_relations): above that head Phi rises at that conductivity, so a frozen
   ! half-cell conducts as its node does.
   !---~---
   pure subroutine node_kirchhoff(profile, drive, n, h, phi, dphi, k, dk)
      type(soil_profile_t), intent(in)  :: profile
      type(water_drive_t),  intent(in)  :: drive
      integer(ik),          intent(in)  :: n
      real(wp),             intent(in)  :: h
      real(wp),             intent(out) :: phi, dphi, k, dk
      integer(ik) :: soff, j
      real(wp)    :: imp, h_cap
      soff  = 1_ik + drive%porous%n
      h_cap = h
      if (n <= soff) then
         j = n - 1_ik
         if (drive%porous%ice(j)%theta_ice > 0.0_wp) h_cap = min(h, drive%porous%ice(j)%head_full)
         call kirchhoff_state(drive%porous%curve(j), drive%porous_kirchhoff(drive%porous%slot(j)), h_cap, phi, dphi, k, dk)
         imp = drive%porous%ice(j)%impedance
      else
         j = n - soff
         if (drive%ice(j)%theta_ice > 0.0_wp) h_cap = min(h, drive%ice(j)%head_full)
         call kirchhoff_state(profile%layer_curve(j), profile%kirchhoff(j), h_cap, phi, dphi, k, dk)
         imp = drive%ice(j)%impedance
      end if
      if (h > h_cap) then
         phi  = phi + k * (h - h_cap)
         dphi = k
         dk   = 0.0_wp
      end if
      phi  = phi * imp
      dphi = dphi * imp
      k    = k * imp
      dk   = dk * imp
   end subroutine node_kirchhoff

   !---~---
   !   pond_slack_head -- the head [m] at which an empty pond's face carries what reaches the ground,
   ! the top node at potential psi_top [MPa]: on the line the face follows below zero head
   ! (kirchhoff_face), read at SLACK_PROBE_HEAD; zero when the ground cannot take it all, so the
   ! pond fills. An empty pond starts each step there (water_step): the face then carries the
   ! water as it arrives, and the pond's balance starts near zero instead of at a suction in the
   ! node below it.
   !---~---
   pure function pond_slack_head(profile, drive, psi_top) result(h)
      type(soil_profile_t), intent(in) :: profile
      type(water_drive_t),  intent(in) :: drive
      real(wp),             intent(in) :: psi_top
      real(wp) :: h, q, dqa, dqb
      call kirchhoff_face(profile, drive, POND, SLACK_PROBE_HEAD * grav_head, psi_top, q, dqa, dqb)
      h = 0.0_wp
      if (dqa > 0.0_wp) h = min(0.0_wp, SLACK_PROBE_HEAD + (drive%rain - q) / (dqa * grav_head))
   end function pond_slack_head

   !---~---
   !   Core node c's own sources, besides its faces, its roots and its vapour, added to its net
   ! inflow [kg/m2/s], and their slope in its unknown added to dout, the slope of its outflow: the
   ! water reaching the pond, and the drainage from the bottom layer, which drain returns.
   !---~---
   pure subroutine node_sources(profile, soil, drive, c, psi, dpsi, kc, dkc, inflow, dout, drain)
      type(soil_profile_t), intent(in)    :: profile
      type(soil_params_t),  intent(in)    :: soil
      type(water_drive_t),  intent(in)    :: drive
      integer(ik),          intent(in)    :: c
      real(wp),             intent(in)    :: psi, dpsi, kc, dkc               ! its potential, conductivity, slopes
      real(wp),             intent(inout) :: inflow, dout                     ! [kg/m2/s], its slope in the unknown
      real(wp),             intent(out)   :: drain                            ! [kg/m2/s]
      real(wp)    :: qbot, dqbot_dpsi, dqbot_dk
      integer(ik) :: nsl
      nsl   = profile%n_active
      drain = 0.0_wp
      if (c == POND) inflow = inflow + drive%rain
      if (c == 1_ik + drive%porous%n + nsl) then
         call bottom_flux(profile, soil, nsl, psi, kc, drive%ice(nsl)%impedance, qbot, dqbot_dpsi, dqbot_dk)
         drain  = rho_h2o * qbot
         inflow = inflow - drain
         dout   = dout + rho_h2o * (dqbot_dpsi * dpsi + dqbot_dk * dkc)
      end if
   end subroutine node_sources

   !---~---
   !   network_vapour -- the vapour of the network's evaporating stores at one state, the porous
   ! layers (nodes 2 .. soff) and the top soil layer (node soff + 1), top down, given each one's
   ! potential and water with their slopes in its unknown, and their slopes in every evaporating
   ! store's unknown, de(i, k) store i's in store k's. The ground beneath the water layer's gaps is
   ! columns, one under each porous layer's exposed share and one under the bare soil's
   ! (exposed_shares, the shares the ground's radiation and heat take): in each, the stores from
   ! its top surface down evaporate through one leg to the canopy air (ground_vapour), each
   ! store's vapour crossing its own dry surface layer (dry_layer_resistance), which its own water
   ! sets, and the open pores of the porous layers above it in that column (store_vapour_path). A
   ! store's evaporation is its columns' sum. A store's dry surface layer reads its liquid and
   ! dsl_theta_init of its ice (a porous layer's dsl_theta_init being one), so its onset is
   ! dsl_theta_init of the pores the ice leaves (CLM5's effective porosity).
   !---~---
   pure subroutine network_vapour(profile, soil, drive, psi, dpsi, w, dw, e, de)
      type(soil_profile_t), intent(in)  :: profile
      type(soil_params_t),  intent(in)  :: soil
      type(water_drive_t),  intent(in)  :: drive
      real(wp),             intent(in)  :: psi(:), dpsi(:), w(:), dw(:)   ! (porous%n + 1) [MPa], [kg/m2] and slopes
      real(wp),             intent(out) :: e(:), de(:,:)                  ! [kg/m2/s], its slopes
      type(vapour_path_t) :: path(N_EVAP_MAX)
      real(wp)    :: r_dry(N_EVAP_MAX), dr_dry(N_EVAP_MAX)   ! each store's dry surface layer
      real(wp)    :: cover_path(N_EVAP_MAX)                  ! [m] the porous layers' path above each store
      real(wp)    :: diffusivity(N_EVAP_MAX)                 ! [m2/s] vapour's in free air, at each store's temperature
      real(wp)    :: share(N_EVAP_MAX)                       ! [-] each column's share of the ground, by its top store
      real(wp)    :: r_cover(N_EVAP_MAX)                     ! [s/m] through the porous layers each store crosses in a column
      real(wp)    :: e_col(N_EVAP_MAX), de_col(N_EVAP_MAX, N_EVAP_MAX)
      integer(ik) :: j, m, c, i
      m = drive%porous%n + 1_ik
      do j = 1_ik, drive%porous%n
         call dry_layer_resistance(w(j) / (rho_h2o * drive%porous%depth(j)), drive%porous%depth(j),                  &
                                   drive%porous%air(j), r_dry(j), dr_dry(j))
         cover_path(j)  = drive%porous%air(j)%cover_path
         diffusivity(j) = drive%porous%air(j)%air_diffusivity
      end do
      call dry_layer_resistance(w(m) / (rho_h2o * profile%dz(1)) - (1.0_wp - soil%dsl_theta_init) * drive%ice(1)%theta_ice, &
                                soil%dsl_dmax, drive%ground, r_dry(m), dr_dry(m))
      cover_path(m)  = drive%ground%cover_path
      diffusivity(m) = drive%ground%air_diffusivity
      !--- The columns' shares: each porous layer's exposed share in the water layer's gaps, then the bare soil's.
      call exposed_shares(drive%porous%n, drive%porous%cover(1:m - 1_ik), share(1:m - 1_ik), share(m),                &
                          gap_above=drive%ground%snow_free_frac)
      e(1:m)       = 0.0_wp
      de(1:m, 1:m) = 0.0_wp
      do c = 1_ik, m
         if (.not. (share(c) > 0.0_wp)) cycle
         !--- Store i's vapour crosses the porous layers between the column's top and it, none for the top's own.
         r_cover(c:m) = 0.0_wp
         do i = c + 1_ik, m
            r_cover(i) = (cover_path(i) - cover_path(c)) / diffusivity(i)
         end do
         do i = c, m - 1_ik
            path(i) = store_vapour_path(drive%porous%air(i), psi(i), dpsi(i), w(i), dw(i), drive%porous%depth(i),    &
                                        drive%porous%curve(i)%theta_res, drive%porous%curve(i)%theta_sat, r_dry(i),   &
                                        dr_dry(i), r_cover(i))
         end do
         path(m) = store_vapour_path(drive%ground, psi(m), dpsi(m), w(m), dw(m), profile%dz(1), profile%theta_res(1), &
                                     profile%theta_sat(1), r_dry(m), dr_dry(m), r_cover(m))
         call ground_vapour(m - c + 1_ik, path(c:m), drive%ground, share(c), e_col(c:m), de_col(c:m, c:m))
         e(c:m)       = e(c:m)       + e_col(c:m)
         de(c:m, c:m) = de(c:m, c:m) + de_col(c:m, c:m)
      end do
   end subroutine network_vapour

   !--- Each cohort's wood potential [MPa] at its unknown, which a soil node's uptake reads.
   subroutine wood_potentials(static, hyd, tau_coh, psi_wood)
      type(fast_static_state_t), intent(in)  :: static
      type(hydraulics_table_t),  intent(in)  :: hyd
      real(wp),                  intent(in)  :: tau_coh(:,:)
      real(wp),                  intent(out) :: psi_wood(:)
      real(wp)    :: dpsi, w, dw
      integer(ik) :: i
      do i = 1_ik, static%n
         call tissue_water_relations(hyd%pft(static%pft(i))%wood_curve, static%bwood_water(i), static%nplant(i),   &
                                     tau_coh(WOOD, i), psi_wood(i), dpsi, w, dw)
      end do
   end subroutine wood_potentials

   !---~---
   !   node_balance -- core node c's own backward-Euler balance over a sub-step of h, R = (W -
   ! W0)/h - inflow [kg/m2/s], and dR/dtau_c, at its unknown tau with every other store held at
   ! its state in tau_soil and its neighbours' relations given: the faces to the nodes above and
   ! below (none to or from a detached node, as water_derivs cuts them), and its own sources --
   ! the water reaching the pond, the evaporation of a porous layer or the top soil layer, the
   ! other evaporating stores held (network_vapour), the bottom's drainage and each cohort's uptake
   ! at its wood's potential; and, when
   ! asked, dR/dtau of the node above (dr_up) and below (dr_down), which a block of eliminated
   ! nodes solves with. The nonlinear elimination of a fast node or block and the closed form of a
   ! detached one solve R = 0 on it. Its two-material faces start from face_head's heads, where
   ! given, and keep the ones they find (water_work_t's).
   !---~---
   subroutine node_balance(static, profile, soil, drive, c, tau_soil, w0, h, cut, psi_wood, r, dr, dr_up, dr_down,  &
                           face_head)
      type(fast_static_state_t), intent(in)  :: static
      type(soil_profile_t),      intent(in)  :: profile
      type(soil_params_t),       intent(in)  :: soil
      type(water_drive_t),       intent(in)  :: drive
      integer(ik),               intent(in)  :: c
      real(wp),                  intent(in)  :: tau_soil(:)  ! (nsoil) the node's trial unknown among the others'
      real(wp),                  intent(in)  :: w0, h        ! [kg/m2] its water at the sub-step's start; [s]
      logical,                   intent(in)  :: cut(:)       ! (nsoil) the detached nodes: no faces, no roots
      real(wp),                  intent(in)  :: psi_wood(:)  ! (ncoh) [MPa]
      real(wp),                  intent(out) :: r, dr
      real(wp), optional,        intent(out) :: dr_up, dr_down
      real(wp), optional,        intent(inout) :: face_head(:)   ! (nsoil) [m]
      real(wp) :: psi, dpsi, w, dw, kc, dkc, q, dq_pa, dq_pb, inflow, dinflow
      real(wp) :: qbot, dsrc, d_up, d_down
      real(wp) :: u, du_ds, du_dw, du_dk, above(6), below(6)
      real(wp) :: vp(N_EVAP_MAX), vdp(N_EVAP_MAX), vw(N_EVAP_MAX), vdw(N_EVAP_MAX), kdum, dkdum
      real(wp) :: e_vap(N_EVAP_MAX), de_vap(N_EVAP_MAX, N_EVAP_MAX)
      integer(ik) :: nsl, soff, nsoil, k, i, m, j
      type(kirchhoff_point_t) :: own_c, own_n   ! node c's and a neighbour's Kirchhoff state at its own head
      logical  :: above_on, below_on            ! the faces to the node above and below carry flow
      nsl   = profile%n_active
      soff  = 1_ik + drive%porous%n
      nsoil = soff + nsl
      call core_node_relations(profile, drive, c, tau_soil(c), psi, dpsi, w, dw, kc, dkc)
      inflow  = 0.0_wp
      dinflow = 0.0_wp
      d_up    = 0.0_wp
      d_down  = 0.0_wp
      !---~---
      !   The faces to the neighbours, held at their unknowns: (potential, its slope, water, its
      ! slope, K, its slope), and each node's Kirchhoff state at its own head, node c's read once
      ! for both of its faces (the pond has none).
      !---~---
      above_on = .false.
      below_on = .false.
      if (c > 1_ik) above_on = .not. (cut(c) .or. cut(c - 1_ik))
      if (c < nsoil) below_on = .not. (cut(c) .or. cut(c + 1_ik))
      own_c = kirchhoff_point_t(0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp)
      own_n = own_c
      if (c > POND .and. (above_on .or. below_on))                                                               &
         call node_kirchhoff(profile, drive, c, psi / grav_head, own_c%phi, own_c%dphi, own_c%k, own_c%dk)
      if (above_on) then
         call core_node_relations(profile, drive, c - 1_ik, tau_soil(c - 1_ik), above(1), above(2), above(3),        &
                                  above(4), above(5), above(6))
         if (c - 1_ik > POND)                                                                                      &
            call node_kirchhoff(profile, drive, c - 1_ik, above(1) / grav_head, own_n%phi, own_n%dphi, own_n%k,     &
                                own_n%dk)
         if (present(face_head)) then
            call kirchhoff_face(profile, drive, c - 1_ik, above(1), psi, q, dq_pa, dq_pb, own_n, own_c,              &
                                face_head(c - 1_ik))
         else
            call kirchhoff_face(profile, drive, c - 1_ik, above(1), psi, q, dq_pa, dq_pb, own_n, own_c)
         end if
         inflow  = inflow + q
         dinflow = dinflow + dq_pb * dpsi
         d_up    = -dq_pa * above(2)
      end if
      if (below_on) then
         call core_node_relations(profile, drive, c + 1_ik, tau_soil(c + 1_ik), below(1), below(2), below(3),        &
                                  below(4), below(5), below(6))
         call node_kirchhoff(profile, drive, c + 1_ik, below(1) / grav_head, own_n%phi, own_n%dphi, own_n%k,         &
                             own_n%dk)
         if (present(face_head)) then
            call kirchhoff_face(profile, drive, c, psi, below(1), q, dq_pa, dq_pb, own_c, own_n, face_head(c))
         else
            call kirchhoff_face(profile, drive, c, psi, below(1), q, dq_pa, dq_pb, own_c, own_n)
         end if
         inflow  = inflow - q
         dinflow = dinflow - dq_pa * dpsi
         d_down  = dq_pb * below(2)
      end if
      dsrc = 0.0_wp
      call node_sources(profile, soil, drive, c, psi, dpsi, kc, dkc, inflow, dsrc, qbot)
      !--- An evaporating store's vapour, the others held: its slopes in its neighbours' unknowns join theirs.
      if (c > 1_ik .and. c <= soff + 1_ik) then
         m = soff
         do j = 1_ik, m
            if (j + 1_ik == c) then
               vp(j)  = psi
               vdp(j) = dpsi
               vw(j)  = w
               vdw(j) = dw
            else
               call core_node_relations(profile, drive, j + 1_ik, tau_soil(j + 1_ik), vp(j), vdp(j), vw(j), vdw(j),    &
                                        kdum, dkdum)
            end if
         end do
         call network_vapour(profile, soil, drive, vp(1:m), vdp(1:m), vw(1:m), vdw(1:m), e_vap, de_vap)
         j = c - 1_ik
         inflow = inflow - e_vap(j)
         dsrc   = dsrc + de_vap(j, j)
         if (j > 1_ik) d_up   = d_up + de_vap(j, j - 1_ik)
         if (j < m)    d_down = d_down + de_vap(j, j + 1_ik)
      end if
      dinflow = dinflow - dsrc
      if (c > soff .and. .not. cut(c)) then
         k = c - soff
         do i = 1_ik, static%n
            if (static%g_rhizo(k, i) <= 0.0_wp) cycle
            call root_water_uptake(static%g_rhizo(k, i) * drive%root_contact(k), kc, psi, profile%z_node(k),        &
                                   psi_wood(i), u, du_ds, du_dw, du_dk)
            inflow  = inflow - u
            dinflow = dinflow - (du_ds * dpsi + du_dk * dkc)
         end do
      end if
      r  = (w - w0) / h - inflow
      dr = dw / h - dinflow
      if (present(dr_up))   dr_up   = d_up
      if (present(dr_down)) dr_down = d_down
   end subroutine node_balance

end module ed_fast_integ_water_derivs
