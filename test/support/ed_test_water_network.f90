! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_test_water_network -- the stands and soils the water-network tests share: the fixture
! PFTs (make_pft), the BCI clay (make_soil), a stand of cohorts started from given water
! (make_stand), the thin litter and its evaporation boundary (thin_layers), a column with no
! cohorts (make_column), one fast step (advance) and the water bookkeeping. water_fixture_init
! sets the module's PFT table (hyd), soil (soil) and ground forcing (forc) that every call reads.
!---~---
module ed_test_water_network
   use ed_kinds, only : wp, ik
   use ed_constants, only : rho_h2o, tiny_num, n_soil_layer_max
   use ed_fast_integ_types, only : fast_static_state_t, ensure_static_capacity, N_WORK
   use ed_fast_integ_march, only : tol_set_t, GRP_THETA
   use ed_fast_integ_water_types, only : water_drive_t, water_work_t, water_porous_t
   use ed_fast_state, only : derive_cohort_terms
   use ed_fast_integ_water_derivs, only : set_water_state
   use ed_fast_integ_water, only : water_step
   use ed_plant_hydr_lib, only : water_curve_t, tissue_psi_to_rwc, tissue_psi_tlp
   use ed_pft_derive, only : build_kirchhoff_table
   use ed_soil_hydr_lib, only : SOIL_RETENTION_VG, SOIL_RETENTION_CAMPBELL, soil_ice_state, &
                                soil_liquid_capacity, build_soil_layer_curve, soil_layer_curve_t
   use ed_pft_params, only : hydraulics_table_t
   use ed_soil_params, only : soil_profile_t, soil_params_t
   use ed_soil_derive, only : build_profile_hydraulics
   use ed_test_soil_grid, only : geometric_layer_bottoms
   use ed_soil_water, only : ground_evap_env_t, slot_evaporation_setup, porous_cover_path
   use ed_ground_surface_params, only : LITTER_LAYER, N_POROUS
   implicit none

   !---~---
   !   A stand on the fixture soil: its cohorts (the static state the gather would build), what
   ! drives the network, the network itself, its tolerances and the work it last reported.
   !---~---
   type :: stand_t
      type(fast_static_state_t) :: static
      type(water_drive_t)       :: drive
      type(water_work_t)        :: water
      type(tol_set_t)           :: tols
      integer(ik)               :: work(N_WORK) = 0_ik
   end type stand_t

   type(hydraulics_table_t)   :: hyd
   type(soil_profile_t)       :: soil
   type(soil_params_t)        :: sopts
   type(ground_evap_env_t)    :: forc
   !--- The water network's tolerances: [fast].rtol and water_atol at their defaults.
   real(wp), parameter :: WATER_RTOL = 1.0e-3_wp, WATER_ATOL = 1.0e-4_wp

contains

   !--- The fixture PFTs, the BCI clay on ten layers and the ground's forcing every stand starts from.
   subroutine water_fixture_init()
      call make_pft(hyd)
      call make_soil(soil, 10_ik, 1.44_wp, 3.0_wp)
      forc%t_ground = 299.0_wp
      forc%q_air = 0.016_wp
      forc%rho_air = 1.15_wp
      forc%r_aero = 80.0_wp
   end subroutine water_fixture_init

   !---~---
   !   One PFT with the shipped [hydraulics] values and a tropical wood conductivity; the
   ! stomata shut at twice the leaf's turgor-loss potential. PFT 2 is a moss: its cells' curve.
   !---~---
   subroutine make_pft(h)
      type(hydraulics_table_t),   intent(out) :: h
      h%n_pft = 2_ik
      allocate(h%pft(2))
      h%pft(1)%leaf_curve = water_curve_t(pi0=-1.5_wp, elastic_mod=12.0_wp, apoplast_frac=0.30_wp, water_sat=2.0_wp)
      h%pft(1)%wood_curve = water_curve_t(pi0=-1.0_wp, elastic_mod=8.0_wp,  apoplast_frac=0.20_wp, water_sat=1.0_wp)
      h%pft(1)%wood_psi50  = -2.0_wp
      h%pft(1)%wood_kexp = 2.0_wp
      h%pft(1)%wood_kmax   = 3.3_wp
      h%pft(1)%leaf_kmax = 10.0_wp
      h%pft(1)%root_beta = 0.1_wp
      h%pft(1)%root_depth_b1 = 1.1140580_wp
      h%pft(1)%root_depth_b2 = 0.4223014_wp
      h%pft(1)%specific_root_length = 2.0e4_wp
      h%pft(1)%fine_root_radius = 2.5e-4_wp
      h%pft(1)%rwc_close = tissue_psi_to_rwc(2.0_wp * tissue_psi_tlp(h%pft(1)%leaf_curve%pi0,                    &
                                             h%pft(1)%leaf_curve%elastic_mod), h%pft(1)%leaf_curve%pi0,           &
                                             h%pft(1)%leaf_curve%elastic_mod)
      call build_kirchhoff_table(h%pft(1)%vuln_table, h%pft(1)%wood_kexp)
      h%pft(2) = h%pft(1)
      h%pft(2)%leaf_curve = water_curve_t(pi0=-1.8_wp, elastic_mod=5.0_wp, apoplast_frac=0.10_wp, water_sat=3.0_wp)
   end subroutine make_pft

   !--- BCI's clay (example 04), on a grid whose top layer is 2.6 cm.
   subroutine make_soil(s, nsl, depth, growth)
      type(soil_profile_t), intent(out) :: s
      integer(ik),          intent(in)  :: nsl
      real(wp),             intent(in)  :: depth, growth
      real(wp) :: bottoms(n_soil_layer_max)
      call geometric_layer_bottoms(depth, nsl, growth, bottoms)
      call build_profile_hydraulics(nsl, SOIL_RETENTION_VG, bottoms, 0.4314_wp, 0.0981_wp, 4.54e-6_wp,        &
                                  0.7607_wp, 1.3554_wp, -3.37_wp, s)
   end subroutine make_soil

   !---~---
   !   A stand of n cohorts on the fixture soil, a canopy tree first and smaller ones after,
   ! with the roots and water paths the gather derives for them, each cohort's demand its
   ! share of e_total by leaf, and the network started from the given water. With grass, the
   ! last cohort is a 0.3 m grass sward of 2000 tillers per m2 at LAI 3.2: no stem, its fine
   ! roots its only store. With moss, it is a 4 cm moss carpet of 5000 shoots per m2 at LAI 2
   ! (PFT 2): no stem and no roots, so no wood store, its cells its only store.
   !---~---
   subroutine make_stand(st, n, theta, w_pond, leaf_rwc, wood_rwc, e_total, leafless, grass, org, moss)
      type(stand_t),     intent(out) :: st
      integer(ik),       intent(in)  :: n
      real(wp),          intent(in)  :: theta(:), w_pond, leaf_rwc, wood_rwc, e_total
      logical, optional, intent(in)  :: leafless, grass, moss
      type(water_porous_t), optional, intent(in) :: org   ! thin layers between the pond and the soil
      real(wp)    :: leaf_w(n), wood_w(n), lai_share(n)
      integer(ik) :: i
      call ensure_static_capacity(st%static, n)
      do i = 1_ik, n
         st%static%pft(i)      = 1_ik
         st%static%height(i)   = 28.0_wp / real(i, wp)
         st%static%nplant(i)   = 0.02_wp * real(i, wp) ** 1.5_wp
         st%static%bleaf(i)    = 4.0_wp / real(i, wp) ** 2
         st%static%bsap(i)     = 30.0_wp / real(i, wp) ** 2.5_wp
         st%static%broot(i)    = 2.0_wp / real(i, wp) ** 2
         st%static%sap_area(i) = 0.05_wp / real(i, wp) ** 2
      end do
      if (present(leafless)) then
         if (leafless) st%static%bleaf(n) = 0.0_wp
      end if
      if (present(grass)) then
         if (grass) then
            st%static%is_woody(n) = .false.
            st%static%height(n)   = 0.3_wp
            st%static%nplant(n)   = 2000.0_wp
            st%static%bleaf(n)    = 1.0e-4_wp
            st%static%broot(n)    = 1.0e-4_wp
            st%static%bsap(n)     = 0.0_wp
            st%static%sap_area(n) = 0.0_wp
         end if
      end if
      if (present(moss)) then
         if (moss) then
            st%static%pft(n)      = 2_ik
            st%static%is_woody(n) = .false.
            st%static%is_moss(n)  = .true.
            st%static%height(n)   = 0.04_wp
            st%static%nplant(n)   = 5000.0_wp
            st%static%bleaf(n)    = 2.5e-5_wp
            st%static%broot(n)    = 0.0_wp
            st%static%bsap(n)     = 0.0_wp
            st%static%sap_area(n) = 0.0_wp
         end if
      end if
      !--- Each cohort's leaf area at 16 m2/kgC, which the leaves' conductance scales with.
      st%static%leaf_area(1:n) = 16.0_wp * st%static%bleaf(1:n)
      call derive_cohort_terms(st%static, hyd, soil)
      associate (s => st%static)
         lai_share = s%nplant * s%bleaf / max(sum(s%nplant * s%bleaf), tiny_num)
         do i = 1_ik, n
            associate (lc => hyd%pft(s%pft(i))%leaf_curve, wc => hyd%pft(s%pft(i))%wood_curve)
               leaf_w(i) = s%bleaf(i) * lc%water_sat * ((1.0_wp - lc%apoplast_frac) * leaf_rwc + lc%apoplast_frac)
               wood_w(i) = s%bwood_water(i) * wc%water_sat * ((1.0_wp - wc%apoplast_frac) * wood_rwc + wc%apoplast_frac)
            end associate
         end do
      end associate
      allocate(st%drive%e_demand(n))
      allocate(st%drive%porous_kirchhoff(N_POROUS))   ! Campbell layers: their curves need no table
      st%drive%e_demand = e_total * lai_share
      st%drive%rain = 0.0_wp
      st%drive%pond_capacity = 5.0_wp          ! [kg/m2] the shipped [ground_surface_layer.water].pond_capacity
      st%drive%ground = forc
      st%tols%rtol(GRP_THETA) = WATER_RTOL
      st%tols%atol(GRP_THETA) = WATER_ATOL
      if (present(org)) st%drive%porous = org
      call set_water_state(st%static, soil, hyd, theta, st%drive%ice, w_pond, leaf_w, wood_w, st%water,              &
                           st%drive%porous)
   end subroutine make_stand

   !---~---
   !   A thin litter over the soil, as the porous layers are built: d_lit deep at theta_lit on
   ! Letts et al. (2000)'s Campbell curve (none if d_lit is 0), frozen (all but the residual,
   ! which stays liquid) or not.
   !---~---
   function thin_layers(d_lit, theta_lit, frozen) result(o)
      real(wp), intent(in) :: d_lit, theta_lit
      logical,  intent(in) :: frozen
      type(water_porous_t) :: o
      real(wp) :: liq
      if (d_lit > 0.0_wp) then
         o%n = o%n + 1_ik
         o%slot(o%n) = LITTER_LAYER
         call build_soil_layer_curve(SOIL_RETENTION_CAMPBELL, 0.98_wp, 0.01_wp, -0.0103_wp, 2.3_wp, 1.83e-3_wp,        &
                                     d_lit, o%curve(o%n))
         o%depth(o%n) = d_lit
         o%water(o%n) = theta_lit * rho_h2o * d_lit
         liq = theta_lit
         if (frozen) liq = min(theta_lit, frozen_liquid(o%curve(o%n)))
         o%ice(o%n) = soil_ice_state(o%curve(o%n), theta_lit - liq, liq)
      end if
      call porous_air(o, forc, 285.0_wp)
   end function thin_layers

   !---~---
   !   Each thin layer's evaporation boundary at a temperature, the ground's air over it: through
   ! its own dried top and the open pores of the layers above it, as the model builds it.
   !---~---
   subroutine porous_air(o, ground, temp)
      type(water_porous_t),    intent(inout) :: o
      type(ground_evap_env_t), intent(in)    :: ground
      real(wp),                intent(in)    :: temp
      real(wp)    :: path, theta
      integer(ik) :: j
      path = 0.0_wp
      do j = 1_ik, o%n
         o%air(j) = slot_evaporation_setup(ground, temp, path, o%curve(j)%theta_sat)
         theta = o%water(j) / (rho_h2o * o%depth(j))
         path  = path + porous_cover_path(o%depth(j), theta, o%curve(j)%theta_sat)
      end do
   end subroutine porous_air

   !--- The liquid a frozen layer holds at 268 K, on its freezing curve, as a frozen soil layer's.
   real(wp) function frozen_liquid(cv)
      type(soil_layer_curve_t), intent(in) :: cv
      real(wp) :: dtheta
      call soil_liquid_capacity(cv, 268.0_wp, frozen_liquid, dtheta)
   end function frozen_liquid

   !--- One fast step of the stand's network on the fixture soil, with the column's options.
   subroutine advance(st, opts, dt)
      type(stand_t),       intent(inout) :: st
      type(soil_params_t), intent(in)    :: opts
      real(wp),            intent(in)    :: dt
      call water_step(dt, st%static, soil, opts, hyd, st%drive, st%tols, st%water, st%work)
   end subroutine advance

   !--- All the water the network holds [kg/m2].
   real(wp) function total_water(st)
      type(stand_t), intent(in) :: st
      total_water = sum(st%water%state%water_soil) + sum(st%water%state%water_coh)
   end function total_water

   !--- The water that crossed the network's boundary over its last step [kg/m2].
   real(wp) function boundary_water(st, dt)
      type(stand_t), intent(in) :: st
      real(wp),      intent(in) :: dt
      associate (f => st%water%flows)
         boundary_water = st%drive%rain * dt - f%drain - f%evap - f%spill - sum(f%transp)
      end associate
   end function boundary_water

   !---~---
   !   No cohorts on the current soil at water content theta, an empty pond, the water it gives up
   ! and its rain at 290 K, under air wetter than any surface, so nothing evaporates.
   !---~---
   subroutine make_column(st, theta)
      type(stand_t), intent(out) :: st
      real(wp),      intent(in)  :: theta(:)
      call make_stand(st, 0_ik, theta, 0.0_wp, 0.9_wp, 0.9_wp, 0.0_wp)
      st%drive%ground%t_ground = 290.0_wp
      st%drive%ground%q_air    = 0.05_wp
      st%drive%ground%rho_air  = 1.2_wp
      st%drive%ground%r_aero   = 100.0_wp
   end subroutine make_column

   !---~---
   !   A litter as thin_layers builds it, holding the ice its freezing curve leaves it at its own
   ! temperature t_lit, the rest liquid, as the porous layer's energy gives it.
   !---~---
   function layers_at(d_lit, theta_lit, t_lit) result(o)
      real(wp), intent(in) :: d_lit, theta_lit, t_lit
      type(water_porous_t) :: o
      real(wp) :: liq, dliq
      o = thin_layers(d_lit, theta_lit, .false.)
      call soil_liquid_capacity(o%curve(1), t_lit, liq, dliq)
      liq = min(theta_lit, liq)
      o%ice(1) = soil_ice_state(o%curve(1), theta_lit - liq, liq)
   end function layers_at
end module ed_test_water_network
