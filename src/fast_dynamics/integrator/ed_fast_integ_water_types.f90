! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_fast_integ_water_types -- the soil-plant water network's records
! (docs/science/soil_plant_water.md §1): the nodes (the pond, the porous layers, the soil layers,
! and each cohort's wood and leaf stores), the step's drive (water_drive_t), the network's state,
! tendency and flows (water_state_t, water_tend_t, water_flows_t), the soil, the roots and the
! plants it reads (soil_hydrology_t, root_zone_t, plant_water_t, water_porous_t), and its
! workspace (water_work_t, ensure_water_capacity).
!---~---
module ed_fast_integ_water_types
   use ed_kinds,                 only : wp, ik
   use ed_correction_register,   only : correction_register_t
   use ed_constants,             only : n_soil_layer_max
   use ed_ground_surface_params, only : N_POROUS
   use ed_linear_algebra,        only : arrowhead_system_t
   use ed_soil_water,            only : ground_evap_env_t
   use ed_soil_hydr_lib,         only : soil_ice_t, soil_layer_curve_t, kirchhoff_curve_t
   implicit none
   private

   public :: soil_hydrology_t, root_zone_t, plant_water_t, POND, WOOD, LEAF, COHORT_STORES, water_porous_t
   public :: water_drive_t, water_tend_t, water_state_t, water_flows_t, water_work_t, ensure_water_capacity
   public :: ensure_plant_water, reset_water_drive, reset_soil_hydrology, reset_root_zone, FACE_HEAD_UNSET

   !---~---
   !   The soil-plant water network's nodes (docs/science/soil_plant_water.md §1): the pond is
   ! soil node POND, the porous layers in the network are nodes 2 .. 1 + n_porous top down, and
   ! soil layer k is node 1 + n_porous + k; each cohort has two stores, its wood and its leaves.
   !---~---
   integer(ik), parameter :: POND = 1_ik
   integer(ik), parameter :: WOOD = 1_ik
   integer(ik), parameter :: LEAF = 2_ik
   integer(ik), parameter :: COHORT_STORES = 2_ik
   !--- [m] A face's head not yet found (water_work_t's face_head): above every bracket, so never a guess.
   real(wp),    parameter :: FACE_HEAD_UNSET = huge(1.0_wp)

   !---~---
   !   Soil water over this dt_fast, from the soil-plant water network's step (water_step, run by
   ! fast_step after build_frozen): its boundary flows, end-of-step stores, the temperatures that value
   ! the water crossing each boundary, and its interior faces. Every scheme commits its theta and
   ! advects soil enthalpy on these same faces (docs/science/numerical_scheme.md §5b).
   !---~---
   type :: soil_hydrology_t
      real(wp) :: q_top         = 0.0_wp          ! [m/s]     net top-face water flux (in from above - evaporation)
      real(wp) :: pond_infil    = 0.0_wp          ! [kg/m2/s] the free water's into the ground: the top porous layer or soil layer
      real(wp) :: drainage      = 0.0_wp          ! [kg/m2/s] bottom-face drainage
      real(wp) :: runoff_surf   = 0.0_wp          ! [kg/m2/s] surface runoff
      real(wp) :: runoff_enth   = 0.0_wp          ! [W/m2]    enthalpy leaving with surface runoff, at the free water's temperature
      !---~---
      !   [K] Each soil layer's temperature @ state^n: the drainage's leaving the bottom layer, and
      ! where the march's phase inversions of each layer start (porous_energy_state).
      !---~---
      real(wp) :: soil_temp0(n_soil_layer_max) = 0.0_wp
      real(wp) :: free_water1   = 0.0_wp          ! [kg/m2]   the water layer's free water at the step's end
      real(wp) :: w_flux_frozen(n_soil_layer_max) = 0.0_wp  ! [m/s]   DOWNWARD interior face flux, k=1..nsl-1
      !--- The network's end-of-step soil moisture, which every scheme commits.
      real(wp), allocatable :: theta1(:)          ! [m3/m3]   committed post-step soil moisture (per layer)
      !---~---
      !   (theta1 - theta^n) / dt_fast: the steady rate at which the stages move soil water, so the
      ! water a layer holds keeps pace with the enthalpy its faces carry in (see
      ! backward_euler_stage).
      !---~---
      real(wp) :: theta_rate(n_soil_layer_max) = 0.0_wp   ! [1/s]
   end type soil_hydrology_t

   !---~---
   !   Root zone over this dt_fast, from the water network: the patch's root uptake, its shares by
   ! layer (sum 1; the root profile when the roots took nothing), and the liquid enthalpy it
   ! carries out of the soil by layer, at each layer's start-of-step temperature.
   !---~---
   type :: root_zone_t
      real(wp) :: uptake        = 0.0_wp          ! [kg/m2/s] the patch's root uptake
      real(wp), allocatable :: root_share(:)      ! [-]       per-layer root-sink shares (sum = 1)
      !--- By layer [W/m2], so the soil loses heat where it loses water (docs/science/soil_plant_water.md §5).
      real(wp), allocatable :: root_heat(:)       ! (nsl)
   end type root_zone_t

   !---~---
   !   Plant water over this dt_fast, from the water network, per plant and constant across the
   ! stages (sapflow wood -> leaf, uptake soil -> wood). With the held transpiration (transp_net)
   ! they move each cohort's water exactly to the network's end-of-step values.
   !---~---
   type :: plant_water_t
      real(wp), allocatable :: nplant(:)                            ! [plants/m2] (ncoh)
      real(wp), allocatable :: sapflow_frozen(:), uptake_frozen(:)   ! [kg/plant/s] (ncoh)
   end type plant_water_t

   !---~---
   !   The porous layers in the network, top down (docs/science/ground_surface_layers.md §4):
   ! each node's layer (LITTER_LAYER), its retention curve and ice, held over the step (its
   ! Kirchhoff table is its material's, in water_drive_t), its depth and its water at the step's
   ! start, the water it lacks of its residual, and the boundary it evaporates to, by the soil's
   ! law, through the porous layers above it. n = 0 without a porous layer: the network is the
   ! pond and the soil.
   !---~---
   type :: water_porous_t
      integer(ik) :: n = 0_ik                            ! porous layers in the network
      integer(ik) :: slot(N_POROUS) = 0_ik               ! node j's layer (LITTER_LAYER)
      type(soil_layer_curve_t) :: curve(N_POROUS)        ! node j's retention and conductivity
      type(soil_ice_t)         :: ice(N_POROUS)          ! its ice, held over the step
      real(wp) :: depth(N_POROUS) = 0.0_wp               ! [m]
      real(wp) :: water(N_POROUS) = 0.0_wp               ! [kg/m2] at the step's start, liquid and ice
      type(ground_evap_env_t) :: air(N_POROUS)           ! node j's evaporation boundary (slot_evaporation_setup)
      real(wp) :: cover(N_POROUS) = 1.0_wp               ! [-] node j's cover of what lies beneath it (a whole sheet unless set)
   end type water_porous_t

   !---~---
   !   What drives the soil-plant water network over the step, held fixed across it: the water
   ! reaching the pond, each layer's temperature and ice, each cohort's transpiration demand, the
   ! ground evaporation's boundary and the porous layers (docs/science/soil_plant_water.md §4-§5).
   ! The network moves water only: the heat the water carries is the energy solves' (the ground
   ! surface's stack and the soil's heat column).
   !---~---
   type :: water_drive_t
      real(wp) :: rain   = 0.0_wp                          ! [kg/m2/s] water reaching the pond: the free water, over the step
      real(wp) :: pond_capacity = 0.0_wp                   ! [kg/m2] the pond above which it runs off
      type(soil_ice_t) :: ice(n_soil_layer_max)              ! each layer's ice, held over the step
      real(wp) :: root_contact(n_soil_layer_max) = 1.0_wp ! [-] each layer's root-soil contact, held over the step
      real(wp), allocatable :: e_demand(:)                 ! (ncoh) [kg/m2/s] the stomata's transpiration demand
      type(ground_evap_env_t) :: ground                    ! the ground evaporation's boundary
      type(water_porous_t)    :: porous                    ! the porous layers in the network
      !---~---
      !   Each porous material's Kirchhoff table (by its layer, LITTER_LAYER), a van Genuchten
      ! material's: the run's tables, which a thread's record copies at its first step and keeps
      ! (reset_water_drive), so a node reads its material's table in place.
      !---~---
      type(kirchhoff_curve_t), allocatable :: porous_kirchhoff(:)
   end type water_drive_t

   !---~---
   !   The water network at one state (water_derivs): each store's potential [MPa] and water
   ! [kg/m2] with their slopes in its unknown, each soil node's conductivity [m/s], the net
   ! inflow into each store [kg/m2/s], and the flow along each path [kg/m2/s].
   !---~---
   type :: water_tend_t
      real(wp), allocatable :: psi_soil(:), dpsi_soil(:), water_soil(:), dwater_soil(:)   ! (nsoil)
      real(wp), allocatable :: k_soil(:), dk_soil(:), inflow_soil(:)                       ! (nsoil)
      real(wp), allocatable :: psi_coh(:,:), dpsi_coh(:,:), water_coh(:,:), dwater_coh(:,:) ! (2, ncoh)
      real(wp), allocatable :: inflow_coh(:,:)                                             ! (2, ncoh)
      real(wp), allocatable :: face(:)             ! (nsoil) down through face c, from node c to node c + 1
      real(wp), allocatable :: uptake(:,:)         ! (nsl, ncoh) from each layer into each cohort
      real(wp), allocatable :: sapflow(:), transp(:)   ! (ncoh)
      real(wp) :: drain = 0.0_wp, evap = 0.0_wp    ! out of the bottom; out of the top layer to the air
      real(wp) :: porous_evap(N_POROUS) = 0.0_wp   ! out of porous node j to the air
      !---~---
      !   What the solve can see of each link, whether or not the node is detached: face c's flow's
      ! slopes in its upper node's unknown and its lower one's, and the largest slope of a soil
      ! node's root uptake in its own or a wood's unknown.
      !---~---
      real(wp), allocatable :: face_dqa(:), face_dqb(:)   ! (nsoil) face c joins node c to c + 1
      real(wp), allocatable :: root_link(:)               ! (nsoil)
   end type water_tend_t

   !---~---
   !   The water network's state: each store's unknown and the water it holds [kg/m2], and each
   ! store's potential at the end of the step.
   !---~---
   type :: water_state_t
      real(wp), allocatable :: tau_soil(:), tau_coh(:,:)       ! (nsoil), (2, ncoh)
      real(wp), allocatable :: water_soil(:), water_coh(:,:)   ! (nsoil), (2, ncoh)
      real(wp), allocatable :: psi_soil(:), psi_coh(:,:)       ! (nsoil), (2, ncoh) [MPa]
   end type water_state_t

   !---~---
   !   What each of the network's paths moved over the step [kg/m2]: each face of the chain, net
   ! (face c from node c to node c + 1: the pond's into the top porous layer or soil layer, the
   ! porous layers', the soil's); the pond's face both ways, gross; the pond's runoff; and the
   ! evaporation, drainage, uptake, sapflow and transpiration.
   !---~---
   type :: water_flows_t
      real(wp), allocatable :: face(:)          ! (nsoil) down through face c, net
      real(wp), allocatable :: uptake(:,:)      ! (nsl, ncoh) from each layer into each cohort
      real(wp), allocatable :: sapflow(:), transp(:)   ! (ncoh)
      real(wp) :: infil = 0.0_wp, exfil = 0.0_wp       ! the pond's face, down and up
      real(wp) :: drain = 0.0_wp, evap = 0.0_wp        ! out of the bottom; out of the top layer to the air
      real(wp) :: spill = 0.0_wp                       ! pond runoff over its capacity
      real(wp) :: porous_evap(N_POROUS) = 0.0_wp       ! out of porous node j to the air
   end type water_flows_t

   !---~---
   !   One thread's water network, kept from step to step so its arrays are allocated again only
   ! when the shape changes: its size, its state and flows, and the Newton scratch. ev(i_start)
   ! is the network at a sub-step's start; Newton evaluates its iterates into the other. sys
   ! holds the flows' Jacobian of the latest evaluation (its factorisation is kept apart);
   ! sys_start keeps the sub-step's first factorisation, at its start, for the error filter, the
   ! two exchanged (arrowhead_swap) rather than copied. A
   ! sub-step starts where the last accepted one ended, so while start_ready holds, its start's
   ! evaluation and Jacobian are already there.
   !---~---
   type :: water_work_t
      integer(ik)              :: nsl   = 0_ik      ! soil layers
      integer(ik)              :: n_porous = 0_ik   ! porous layers in the network
      integer(ik)              :: ncoh  = 0_ik      ! cohorts
      integer(ik)              :: nsoil = 0_ik      ! core nodes: the pond, the n_porous layers and the nsl soil layers
      type(water_state_t)      :: state
      type(water_flows_t)      :: flows
      type(arrowhead_system_t) :: sys
      type(arrowhead_system_t) :: sys_start
      type(water_tend_t)       :: ev(2)
      integer(ik)              :: i_start = 1_ik
      logical                  :: start_ready = .false.
      !---~---
      !   [m] Each two-material face's head at the latest evaluation that found it (kirchhoff_face),
      ! the next one's first guess; FACE_HEAD_UNSET at a step's start, which no bracket holds.
      !---~---
      real(wp), allocatable    :: face_head(:)   ! (nsoil) face c joins node c to c + 1
      !---~---
      !   The corrections the step's sub-step commits made (ed_correction_register): the slack the
      ! nodes and leaves set to their curves passed on, the pond's drain cut, and the transpiration
      ! the leaves' water cut. Cleared by water_step; reporting only.
      !---~---
      type(correction_register_t) :: register
   end type water_work_t

contains

   !--- The plant water of n cohorts, its arrays kept when they already hold n.
   pure subroutine ensure_plant_water(plant, n)
      type(plant_water_t), intent(inout) :: plant
      integer(ik),         intent(in)    :: n
      call ensure_length(plant%nplant, n)
      call ensure_length(plant%sapflow_frozen, n)
      call ensure_length(plant%uptake_frozen, n)
   end subroutine ensure_plant_water

   !---~---
   !   The drive of n cohorts as a step starts: every value back at its default, as a fresh record
   ! has it, the demand's array kept when it already holds n, and the porous materials' tables kept.
   !---~---
   pure subroutine reset_water_drive(drive, n)
      type(water_drive_t), intent(inout) :: drive
      integer(ik),         intent(in)    :: n
      real(wp),                allocatable :: e_demand(:)
      type(kirchhoff_curve_t), allocatable :: porous_kirchhoff(:)
      call move_alloc(drive%e_demand, e_demand)
      call move_alloc(drive%porous_kirchhoff, porous_kirchhoff)
      call reset_defaults(drive)
      call move_alloc(e_demand, drive%e_demand)
      call move_alloc(porous_kirchhoff, drive%porous_kirchhoff)
      call ensure_length(drive%e_demand, n)
   contains
      !--- Every value at its default, by intent(out) (an empty constructor is a docs/building.md trap).
      pure subroutine reset_defaults(d)
         type(water_drive_t), intent(out) :: d
      end subroutine reset_defaults
   end subroutine reset_water_drive

   !---~---
   !   The soil water and the root zone of nsl layers as a step starts: every value back at its
   ! default, as a fresh record has it, the per-layer arrays kept when they already hold nsl.
   ! They stay allocatable: the network's flows fill them layer by layer, and their readers'
   ! code, so their round-off, is the same as before they were kept.
   !---~---
   pure subroutine reset_soil_hydrology(hydrology, nsl)
      type(soil_hydrology_t), intent(inout) :: hydrology
      integer(ik),            intent(in)    :: nsl
      real(wp), allocatable :: theta1(:)
      call move_alloc(hydrology%theta1, theta1)
      call reset_defaults(hydrology)
      call move_alloc(theta1, hydrology%theta1)
      call ensure_length(hydrology%theta1, nsl)
   contains
      pure subroutine reset_defaults(h)
         type(soil_hydrology_t), intent(out) :: h
      end subroutine reset_defaults
   end subroutine reset_soil_hydrology

   pure subroutine reset_root_zone(roots, nsl)
      type(root_zone_t), intent(inout) :: roots
      integer(ik),       intent(in)    :: nsl
      real(wp), allocatable :: root_share(:), root_heat(:)
      call move_alloc(roots%root_share, root_share)
      call move_alloc(roots%root_heat, root_heat)
      call reset_defaults(roots)
      call move_alloc(root_share, roots%root_share)
      call move_alloc(root_heat, roots%root_heat)
      call ensure_length(roots%root_share, nsl)
      call ensure_length(roots%root_heat, nsl)
   contains
      pure subroutine reset_defaults(r)
         type(root_zone_t), intent(out) :: r
      end subroutine reset_defaults
   end subroutine reset_root_zone

   !--- An array of n elements, kept when it already is one.
   pure subroutine ensure_length(a, n)
      real(wp), allocatable, intent(inout) :: a(:)
      integer(ik),           intent(in)    :: n
      if (allocated(a)) then
         if (size(a, kind=ik) == n) return
         deallocate(a)
      end if
      allocate(a(n))
   end subroutine ensure_length

   !---~---
   !   Size the water network for nsl soil layers, n_porous porous layers and ncoh cohorts, keeping
   ! the storage when the shape is unchanged. Any other shape is reallocated to its exact size,
   ! smaller as well as larger, since the solve works on the arrays whole (water_step). Nothing
   ! is seeded beyond the slopes' zeros: its caller, set_water_state, writes every store's water
   ! and unknown right after.
   !---~---
   subroutine ensure_water_capacity(water, nsl, n_porous, ncoh)
      type(water_work_t), intent(inout) :: water
      integer(ik),        intent(in)    :: nsl, n_porous, ncoh
      integer(ik) :: ns
      if (allocated(water%state%tau_soil) .and. water%nsl == nsl .and. water%n_porous == n_porous                &
          .and. water%ncoh == ncoh) return
      water%nsl      = nsl
      water%n_porous = n_porous
      water%ncoh     = ncoh
      water%nsoil    = 1_ik + n_porous + nsl
      ns = water%nsoil
      associate (st => water%state, fl => water%flows)
         if (allocated(st%tau_soil)) deallocate(st%tau_soil, st%tau_coh, st%water_soil, st%water_coh,          &
                                                st%psi_soil, st%psi_coh)
         allocate(st%tau_soil(ns), st%tau_coh(COHORT_STORES, ncoh), st%water_soil(ns),                      &
                  st%water_coh(COHORT_STORES, ncoh), st%psi_soil(ns), st%psi_coh(COHORT_STORES, ncoh))
         if (allocated(fl%face)) deallocate(fl%face, fl%uptake, fl%sapflow, fl%transp)
         allocate(fl%face(ns), fl%uptake(nsl, ncoh), fl%sapflow(ncoh), fl%transp(ncoh))
      end associate
      call ensure_length(water%face_head, ns)
      water%face_head = FACE_HEAD_UNSET
      call tend_allocate(water%ev(1))
      call tend_allocate(water%ev(2))
   contains
      subroutine tend_allocate(ev)
         type(water_tend_t), intent(inout) :: ev
         if (allocated(ev%psi_soil)) deallocate(ev%psi_soil, ev%dpsi_soil, ev%water_soil, ev%dwater_soil,       &
                                                ev%k_soil, ev%dk_soil, ev%inflow_soil, ev%psi_coh, ev%dpsi_coh, &
                                                ev%water_coh, ev%dwater_coh, ev%inflow_coh, ev%face,            &
                                                ev%uptake, ev%sapflow, ev%transp, ev%face_dqa, ev%face_dqb,     &
                                                ev%root_link)
         allocate(ev%psi_soil(ns), ev%dpsi_soil(ns), ev%water_soil(ns), ev%dwater_soil(ns), ev%k_soil(ns),     &
                  ev%dk_soil(ns), ev%inflow_soil(ns), ev%face_dqa(ns), ev%face_dqb(ns), ev%root_link(ns))
         ev%face_dqa  = 0.0_wp
         ev%face_dqb  = 0.0_wp
         ev%root_link = 0.0_wp
         allocate(ev%psi_coh(COHORT_STORES, ncoh), ev%dpsi_coh(COHORT_STORES, ncoh),                           &
                  ev%water_coh(COHORT_STORES, ncoh), ev%dwater_coh(COHORT_STORES, ncoh),                       &
                  ev%inflow_coh(COHORT_STORES, ncoh))
         allocate(ev%face(ns), ev%uptake(nsl, ncoh), ev%sapflow(ncoh), ev%transp(ncoh))
         ev%face = 0.0_wp
      end subroutine tend_allocate
   end subroutine ensure_water_capacity

end module ed_fast_integ_water_types
