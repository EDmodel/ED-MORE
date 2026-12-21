! SPDX-License-Identifier: Apache-2.0
!---~---
!   test_fast_integ_derivs -- the soil-plant water network's flows (ed_fast_integ_derivs):
! water_derivs, node_balance, kirchhoff_face and pond_slack_head, on the fixture stands of
! ed_test_water_network.
!
!  34. SMOOTH FACE     : the flow between a thawed litter and the soil has no corner as it
!                        reverses (one law both ways); a frozen litter whose pores are full
!                        passes no more than its own ice-impeded conductivity lets through.
!  37. NODE BALANCE    : a core node's own balance (node_balance), the other stores held, is the
!                        network's (water_derivs) at the same state on a stand over a litter
!                        under a pond: its residual, its slope in its own unknown and in its neighbours';
!                        with a node detached, the faces it touches carry nothing in either.
!  40. STEADY FLUX     : every kind of face, one material, two, and the pond's, against the exact
!                        steady flow between its nodes' heads, from equilibrium to decades apart;
!                        a two-material face started from the head it found at nearby heads finds
!                        the flow it finds from the halves' conductances.
!  41. MONOTONE FACES  : every face's flow rises with its upper head and falls with its lower one,
!                        thawed or frozen, near equilibrium and far from it.
!  42. POND SLACK      : an empty pond's head is the ground's spare capacity: below zero under
!                        light rain, which all enters the soil; a downpour ponds.
!---~---
program test_fast_integ_derivs
   use ed_test_assert, only : check_true, check_close, check_int, test_report
   use ed_kinds, only : wp, ik
   use ed_constants, only : grav_head, rho_h2o, tiny_num
   use ed_linear_algebra, only : arrowhead_allocate
   use ed_fast_integ_types, only : WORK_WATER_NFAIL
   use ed_fast_integ_water_types, only : POND, water_tend_t, COHORT_STORES, FACE_HEAD_UNSET
   use ed_fast_integ_water_derivs, only : water_derivs, node_balance, wood_potentials, kirchhoff_face, &
                                         pond_slack_head
   use ed_soil_hydr_lib, only : soil_ice_t, soil_layer_curve_t, soil_theta_to_unknown, &
                                soil_head_to_theta, kirchhoff_curve_t, kirchhoff_state
   use ed_soil_water, only : ground_evaporation_setup
   use ed_test_water_network, only : stand_t, hyd, soil, sopts, water_fixture_init, make_stand, &
                                     thin_layers, advance, total_water, boundary_water, layers_at
   implicit none

   call water_fixture_init()
   call test_smooth_face()
   call test_node_balance()
   call test_faces_steady_flux()
   call test_faces_monotone()
   call test_pond_slack()
   call test_report('test_fast_integ_derivs')

contains

   !---~---
   !   34. A 1 cm litter over a saturated top soil layer: the flow down their face (water_derivs) at
   ! litter heads either side of the head at which it reverses, hydrostatic with the soil's.
   ! Thawed (280 K): the slopes either side of the reversal differ less and less as the heads close
   ! in on it, as a smooth law's do; a corner would keep them apart. At 272.5 K, its pores full of
   ! ice and liquid, its conductivity fixed at its ice-impeded value many decades below the soil's:
   ! the flow still reverses there, and is never more than that conductivity times the drive over
   ! the litter's half-cell, as its node passes (a frozen half-cell conducts as its node does).
   !---~---
   subroutine test_smooth_face()
      type(stand_t) :: st
      type(water_tend_t) :: ev
      type(soil_ice_t) :: no_ice
      real(wp) :: theta(soil%n_active), tau(soil%n_active + 2), q(4), heads(4), h_rev, l_a, l_b, mismatch(2), bound
      real(wp) :: worst, theta_h
      integer(ik) :: k, ip
      print '(a)', 'test_smooth_face:'
      theta = 0.40_wp
      l_b = -soil%z_node(1)
      !--- Thawed.
      call make_stand(st, 0_ik, theta, 0.0_wp, 0.95_wp, 0.9_wp, 0.0_wp, org=layers_at(1.0e-2_wp, 0.95_wp, 280.0_wp))
      call ground_evaporation_setup(soil, sopts, st%drive%ground)   ! as the solve sets it before water_derivs
      ev  = st%water%ev(1)
      tau = st%water%state%tau_soil
      l_a = 0.5_wp * 1.0e-2_wp
      associate (cm => soil%layer_curve(1), cv => st%drive%porous%curve(1))
         tau(3) = cm%se_switch + cm%slope_switch * (0.0_wp - cm%head_switch)
         call water_derivs(st%static, soil, sopts, hyd, st%drive, tau, st%water%state%tau_coh, ev, st%water%sys, .false.)
         h_rev = ev%psi_soil(3) / grav_head - (l_a + l_b)
         do ip = 1_ik, 2_ik
            heads = h_rev + 10.0_wp ** (-1 - 2 * ip) * [-2.0_wp, -1.0_wp, 1.0_wp, 2.0_wp]   ! 1 mm, then 10 um apart
            do k = 1_ik, 4_ik
               theta_h = soil_head_to_theta(cv%retention, heads(k), cv%theta_sat, cv%theta_res, cv%par_a, cv%par_n)
               tau(2)  = soil_theta_to_unknown(cv, no_ice, theta_h)
               call water_derivs(st%static, soil, sopts, hyd, st%drive, tau, st%water%state%tau_coh, ev,             &
                                 st%water%sys, .false.)
               q(k) = ev%face(2)
            end do
            mismatch(ip) = abs((q(4) - q(3)) / (q(2) - q(1)) - 1.0_wp)
            if (ip == 1_ik) call check_true('smooth face, thawed: the flow reverses between the heads',            &
                                            q(1) < 0.0_wp .and. q(4) > 0.0_wp, q(1))
         end do
      end associate
      print '(a,es12.4,a,2es11.3)', '  info : smooth face, thawed: reversal head', h_rev,                          &
         ', slope mismatch at 1 mm and 10 um', mismatch
      call check_true('smooth face, thawed: no corner at the reversal (the slopes'' mismatch shrinks with the spacing)', &
                      mismatch(2) <= 0.1_wp * mismatch(1) + 1.0e-6_wp, mismatch(2))
      !--- Frozen, its pores full.
      call make_stand(st, 0_ik, theta, 0.0_wp, 0.95_wp, 0.9_wp, 0.0_wp, org=layers_at(1.0e-2_wp, 0.98_wp, 272.5_wp))
      call ground_evaporation_setup(soil, sopts, st%drive%ground)
      ev  = st%water%ev(1)
      tau = st%water%state%tau_soil
      worst = 0.0_wp
      associate (cm => soil%layer_curve(1), ice => st%drive%porous%ice(1))
         tau(3) = cm%se_switch + cm%slope_switch * (0.0_wp - cm%head_switch)
         heads = h_rev + [-4.0e-3_wp, -2.0e-3_wp, 2.0e-3_wp, 4.0e-3_wp]
         call check_true('smooth face, frozen: the heads lie where the litter''s pores are full',                    &
                         ice%head_full < heads(1), ice%head_full)
         do k = 1_ik, 4_ik
            tau(2) = ice%tau_full + (heads(k) - ice%head_full) / ice%dhead_full
            call water_derivs(st%static, soil, sopts, hyd, st%drive, tau, st%water%state%tau_coh, ev, st%water%sys,    &
                              .false.)
            q(k)  = ev%face(2)
            bound = rho_h2o * ev%k_soil(2) * abs(heads(k) - ev%psi_soil(3) / grav_head + l_a + l_b) / l_a
            worst = max(worst, abs(q(k)) / bound)
         end do
      end associate
      print '(a,5es12.4)', '  info : smooth face, frozen: flows, |q| / (K_litter drive / l)', q, worst
      call check_true('smooth face, frozen: the flow reverses between the heads', q(1) < 0.0_wp .and. q(4) > 0.0_wp, q(1))
      call check_true('smooth face, frozen: the face passes no more than the litter''s own conductivity',              &
                      worst <= 1.0_wp + 1.0e-6_wp, worst)
   end subroutine test_smooth_face

   !---~---
   !   37. A stand over a drying litter under a 2 kg/m2 pond, each core node's balance over 300 s
   ! from a start 0.1 kg/m2 above its water: node_balance's residual and slopes against
   ! water_derivs' net inflow and Jacobian at the same state, each to round-off of the flows it
   ! sums. Then the litter detached: the pond's, the litter's and the top soil layer's residuals.
   !---~---
   subroutine test_node_balance()
      real(wp), parameter :: H = 300.0_wp   ! [s]
      type(stand_t)      :: st
      type(water_tend_t) :: ev
      real(wp) :: theta(soil%n_active), r, dr, dr_up, dr_down, scale_r, scale_dr
      real(wp), allocatable :: w0(:), psi_wood(:)
      logical,  allocatable :: cut(:)
      integer(ik) :: c, nsoil
      print '(a)', 'test_node_balance:'
      theta = 0.3_wp
      call make_stand(st, 2_ik, theta, 2.0_wp, 0.9_wp, 0.85_wp, 1.0e-5_wp,                                        &
                      org=thin_layers(1.0e-2_wp, 0.40_wp, .false.))
      nsoil = st%water%nsoil
      call ground_evaporation_setup(soil, sopts, st%drive%ground)
      call arrowhead_allocate(st%water%sys, nsoil, st%water%ncoh, COHORT_STORES)
      ev = st%water%ev(1)
      call water_derivs(st%static, soil, sopts, hyd, st%drive, st%water%state%tau_soil, st%water%state%tau_coh, ev,  &
                        st%water%sys, .true.)
      allocate(psi_wood(st%static%n), cut(nsoil))
      call wood_potentials(st%static, hyd, st%water%state%tau_coh, psi_wood)
      w0  = ev%water_soil + 0.1_wp
      cut = .false.
      associate (a => st%water%sys%a)
         do c = 1_ik, nsoil
            call node_balance(st%static, soil, sopts, st%drive, c, st%water%state%tau_soil, w0(c), H, cut, psi_wood, &
                              r, dr, dr_up, dr_down)
            scale_r  = abs(ev%water_soil(c) - w0(c)) / H + abs(ev%inflow_soil(c)) + abs(ev%face(c))
            scale_dr = abs(ev%dwater_soil(c)) / H + abs(a(c, c)) + abs(ev%face_dqa(c)) + abs(ev%face_dqb(c))            &
                       + ev%root_link(c)
            if (c > 1_ik) then
               scale_r  = scale_r + abs(ev%face(c - 1_ik))
               scale_dr = scale_dr + abs(ev%face_dqa(c - 1_ik)) + abs(ev%face_dqb(c - 1_ik))
            end if
            call check_close('node balance: its residual, the network''s', r,                                     &
                             (ev%water_soil(c) - w0(c)) / H - ev%inflow_soil(c), 1.0e-12_wp * scale_r)
            call check_close('node balance: its slope, the network''s storage and diagonal', dr,                   &
                             ev%dwater_soil(c) / H + a(c, c), 1.0e-12_wp * scale_dr)
            if (c > 1_ik) call check_close('node balance: its slope in the node above''s unknown, the network''s',  &
                                           dr_up, a(c, c - 1_ik), 1.0e-12_wp * scale_dr)
            if (c < nsoil) call check_close('node balance: its slope in the node below''s unknown, the network''s', &
                                            dr_down, a(c, c + 1_ik), 1.0e-12_wp * scale_dr)
         end do
      end associate
      !--- The litter detached: no face to or from it, in either.
      cut(2) = .true.
      call water_derivs(st%static, soil, sopts, hyd, st%drive, st%water%state%tau_soil, st%water%state%tau_coh, ev,  &
                        st%water%sys, .false., cut)
      do c = 1_ik, 3_ik
         call node_balance(st%static, soil, sopts, st%drive, c, st%water%state%tau_soil, w0(c), H, cut, psi_wood,    &
                           r, dr)
         scale_r = abs(ev%water_soil(c) - w0(c)) / H + abs(ev%inflow_soil(c))
         call check_close('node balance: with the litter detached, the network''s residual', r,                     &
                          (ev%water_soil(c) - w0(c)) / H - ev%inflow_soil(c), 1.0e-12_wp * scale_r)
      end do
   end subroutine test_node_balance

   !---~---
   !   40. The faces (kirchhoff_face) against the exact steady flow between their two nodes' heads
   ! (steady_flux; Warrick 1991): a face within one material (soil layers 1 and 2), the face
   ! between a 1 cm litter and soil layer 1, and the pond's face onto soil layer 1 and onto the
   ! litter, at heads from near hydrostatic equilibrium to five decades apart, with water entering
   ! a dry node and rising into one. A half-cell is exact for steady flow but for its gravity term,
   ! which is exact at uniform head and at equilibrium; taken at the upper end's conductivity where
   ! the lower end is drier, it overstates a wet half-cell draining into a drier one, by up to 10 %
   ! (a wet litter over a dry clay).
   !---~---
   subroutine test_faces_steady_flux()
      real(wp), parameter :: SAME(2, 8) = reshape([-0.5_wp, -50.0_wp, -50.0_wp, -0.5_wp, -3.0_wp, -3.0_wp,         &
         -0.01_wp, -10.0_wp, -10.0_wp, -0.01_wp, -200.0_wp, -2000.0_wp, -1.0_wp, -1.5_wp, -1.5_wp, -1.0_wp], [2, 8])
      real(wp), parameter :: TWO(2, 6) = reshape([-0.05_wp, -10.0_wp, -100.0_wp, -1.0_wp, -0.02_wp, -0.5_wp,       &
         -1.0_wp, -1.0_wp, -5.0_wp, -0.2_wp, -0.3_wp, -3.0_wp], [2, 6])
      real(wp), parameter :: POND_SOIL(2, 4) = reshape([0.0_wp, -10.0_wp, 1.0e-3_wp, -0.5_wp, 1.0e-2_wp, -0.01_wp, &
         0.0_wp, -1.0e3_wp], [2, 4])
      real(wp), parameter :: POND_LIT(2, 2) = reshape([0.0_wp, -100.0_wp, 2.0e-3_wp, -0.05_wp], [2, 2])
      type(stand_t) :: st
      character(len=*), parameter :: KINDS(4) = [character(len=24) :: 'one material', 'the pond onto the soil', &
                                                'two materials', 'the pond onto the litter']
      real(wp) :: theta(soil%n_active), q, dqa, dqb, qx, r_lo(4), r_hi(4), ll, l_a, l_b, d_lit
      real(wp) :: head, q_warm, dqa_warm, dqb_warm, worst_warm
      integer(ik) :: k
      logical :: signs
      print '(a)', 'test_faces_steady_flux:'
      theta = 0.30_wp
      d_lit = 1.0e-2_wp
      r_lo  = huge(1.0_wp)
      r_hi  = -huge(1.0_wp)
      signs = .true.
      !--- One material: soil layers 1 and 2 (face 2 with no litter).
      call make_stand(st, 0_ik, theta, 0.0_wp, 0.95_wp, 0.9_wp, 0.0_wp)
      ll = soil%z_node(1) - soil%z_node(2)
      do k = 1_ik, size(SAME, 2, kind=ik)
         call kirchhoff_face(soil, st%drive, 2_ik, SAME(1, k) * grav_head, SAME(2, k) * grav_head, q, dqa, dqb)
         qx = rho_h2o * steady_flux(soil%layer_curve(1), soil%kirchhoff(1), SAME(1, k), SAME(2, k), ll)
         call tally_ratio(q, qx, r_lo(1), r_hi(1), signs)
      end do
      call kirchhoff_face(soil, st%drive, 2_ik, -1.0_wp * grav_head, (-1.0_wp + ll) * grav_head, q, dqa, dqb)
      call check_true('faces, one material: nothing flows at hydrostatic equilibrium',                              &
                      abs(q) <= 1.0e-12_wp * rho_h2o * soil%ksat(1), q)
      !--- The pond onto soil layer 1.
      do k = 1_ik, size(POND_SOIL, 2, kind=ik)
         call kirchhoff_face(soil, st%drive, POND, POND_SOIL(1, k) * grav_head, POND_SOIL(2, k) * grav_head, q, dqa, dqb)
         qx = rho_h2o * steady_flux(soil%layer_curve(1), soil%kirchhoff(1), POND_SOIL(1, k), POND_SOIL(2, k),       &
                                    -soil%z_node(1))
         call tally_ratio(q, qx, r_lo(2), r_hi(2), signs)
      end do
      !--- Two materials: a 1 cm litter over soil layer 1 (face 2), and the pond onto the litter.
      call make_stand(st, 0_ik, theta, 0.0_wp, 0.95_wp, 0.9_wp, 0.0_wp, org=thin_layers(d_lit, 0.40_wp, .false.))
      l_a = 0.5_wp * d_lit
      l_b = -soil%z_node(1)
      do k = 1_ik, size(TWO, 2, kind=ik)
         call kirchhoff_face(soil, st%drive, 2_ik, TWO(1, k) * grav_head, TWO(2, k) * grav_head, q, dqa, dqb)
         qx = rho_h2o * steady_flux_series(st%drive%porous%curve(1), st%drive%porous_kirchhoff(1),               &
                                           soil%layer_curve(1), soil%kirchhoff(1), TWO(1, k), TWO(2, k), l_a, l_b)
         call tally_ratio(q, qx, r_lo(3), r_hi(3), signs)
      end do
      !--- The same faces from the head each found at heads 2 % apart: the flows and slopes of a cold start.
      worst_warm = 0.0_wp
      do k = 1_ik, size(TWO, 2, kind=ik)
         head = FACE_HEAD_UNSET
         call kirchhoff_face(soil, st%drive, 2_ik, 1.02_wp * TWO(1, k) * grav_head, 0.98_wp * TWO(2, k) * grav_head,   &
                             q, dqa, dqb, head=head)
         call kirchhoff_face(soil, st%drive, 2_ik, TWO(1, k) * grav_head, TWO(2, k) * grav_head, q, dqa, dqb)
         call kirchhoff_face(soil, st%drive, 2_ik, TWO(1, k) * grav_head, TWO(2, k) * grav_head, q_warm, dqa_warm,     &
                             dqb_warm, head=head)
         worst_warm = max(worst_warm, abs(q_warm - q) / abs(q), abs(dqa_warm - dqa) / abs(dqa),                      &
                          abs(dqb_warm - dqb) / abs(dqb))
      end do
      call check_true('faces, two materials: started from a nearby head, the flow and slopes of a cold start',      &
                      worst_warm <= 1.0e-5_wp, worst_warm)
      do k = 1_ik, size(POND_LIT, 2, kind=ik)
         call kirchhoff_face(soil, st%drive, POND, POND_LIT(1, k) * grav_head, POND_LIT(2, k) * grav_head, q, dqa, dqb)
         qx = rho_h2o * steady_flux(st%drive%porous%curve(1), st%drive%porous_kirchhoff(1), POND_LIT(1, k),       &
                                    POND_LIT(2, k), l_a)
         call tally_ratio(q, qx, r_lo(4), r_hi(4), signs)
      end do
      do k = 1_ik, 4_ik
         print '(3a,2f9.5)', '  info : faces against the exact steady flow, ', KINDS(k), ': the ratio''s range', &
            r_lo(k), r_hi(k)
      end do
      call check_true('faces: every flow has the exact flow''s direction', signs)
      call check_true('faces: every flow within 1 % below and 11 % above the exact steady flow',                    &
                      all(r_lo >= 0.99_wp .and. r_hi <= 1.11_wp), max(1.0_wp - minval(r_lo), maxval(r_hi) - 1.0_wp))
   end subroutine test_faces_steady_flux

   !--- A face's flow q against the exact qx: their directions, and the ratio's range so far.
   subroutine tally_ratio(q, qx, r_lo, r_hi, signs)
      real(wp), intent(in)    :: q, qx
      real(wp), intent(inout) :: r_lo, r_hi
      logical,  intent(inout) :: signs
      if (q * qx <= 0.0_wp) then
         signs = .false.
         print '(a,2es12.4)', '  info : faces: the flow and the exact one differ in sign', q, qx
         return
      end if
      r_lo = min(r_lo, q / qx)
      r_hi = max(r_hi, q / qx)
   end subroutine tally_ratio

   !--- A material's conductivity [m/s] at head h [m], as its Kirchhoff table has it.
   real(wp) function k_at(cv, tb, h)
      type(soil_layer_curve_t), intent(in) :: cv
      type(kirchhoff_curve_t),  intent(in) :: tb
      real(wp),                 intent(in) :: h
      real(wp) :: phi, dphi, dk
      call kirchhoff_state(cv, tb, h, phi, dphi, k_at, dk)
   end function k_at

   !---~---
   !   The length [m] of a uniform column of one material that steady flow q [m/s, down] takes from
   ! head hu at its top to hl at its bottom: the integral of dh / (1 - q/K(h)) from hu to hl,
   ! Gauss-Legendre over panels even in ln|h| below the table's wet end and even in h above it.
   !---~---
   real(wp) function steady_length(cv, tb, q, hu, hl) result(length)
      type(soil_layer_curve_t), intent(in) :: cv
      type(kirchhoff_curve_t),  intent(in) :: tb
      real(wp),                 intent(in) :: q, hu, hl
      real(wp), parameter :: X(4) = [-0.8611363115940526_wp, -0.3399810435848563_wp, 0.3399810435848563_wp,       &
                                     0.8611363115940526_wp]
      real(wp), parameter :: WG(4) = [0.3478548451374539_wp, 0.6521451548625461_wp, 0.6521451548625461_wp,        &
                                      0.3478548451374539_wp]
      integer(ik), parameter :: N_LOG = 100_ik, N_LIN = 20_ik
      real(wp) :: brk(4), p, r, va, vb, dv, v, h
      integer(ik) :: j, i, g
      brk(1) = min(hu, hl)
      brk(4) = max(hu, hl)
      brk(2) = max(brk(1), min(brk(4), -1.0e-6_wp))
      brk(3) = max(brk(1), min(brk(4), 0.0_wp))
      length = 0.0_wp
      do j = 1_ik, 3_ik
         p = brk(j)
         r = brk(j + 1_ik)
         if (r <= p) cycle
         if (r <= -1.0e-6_wp) then
            va = log(-r)
            vb = log(-p)
            dv = (vb - va) / real(N_LOG, wp)
            do i = 1_ik, N_LOG
               do g = 1_ik, 4_ik
                  v = va + dv * (real(i, wp) - 0.5_wp + 0.5_wp * X(g))
                  h = -exp(v)
                  length = length + 0.5_wp * dv * WG(g) * exp(v) / (1.0_wp - q / k_at(cv, tb, h))
               end do
            end do
         else
            dv = (r - p) / real(N_LIN, wp)
            do i = 1_ik, N_LIN
               do g = 1_ik, 4_ik
                  h = p + dv * (real(i, wp) - 0.5_wp + 0.5_wp * X(g))
                  length = length + 0.5_wp * dv * WG(g) / (1.0_wp - q / k_at(cv, tb, h))
               end do
            end do
         end if
      end do
      if (hl < hu) length = -length
   end function steady_length

   !---~---
   !   The exact steady flow [m/s, down] through a uniform column of one material, l long, from head
   ! hu at its top to hl at its bottom (Warrick 1991): the q at which steady_length is l. Where the
   ! lower end is wetter the length rises with q, below the top's conductivity; where it is drier
   ! it falls, above it; so q is bisected.
   !---~---
   real(wp) function steady_flux(cv, tb, hu, hl, l) result(q)
      type(soil_layer_curve_t), intent(in) :: cv
      type(kirchhoff_curve_t),  intent(in) :: tb
      real(wp),                 intent(in) :: hu, hl, l
      real(wp)    :: lo, hi, ku
      integer(ik) :: it
      ku = k_at(cv, tb, hu)
      q  = ku
      if (hl == hu) return
      if (hl > hu .and. l > hl - hu) then
         lo = 0.0_wp
         hi = ku
      else if (hl > hu) then
         hi = 0.0_wp
         lo = -ku
         do while (steady_length(cv, tb, lo, hu, hl) > l)
            lo = 4.0_wp * lo
         end do
      else
         lo = ku
         hi = 2.0_wp * ku
         do while (steady_length(cv, tb, hi, hu, hl) > l)
            hi = 4.0_wp * hi
         end do
      end if
      do it = 1_ik, 200_ik
         q = 0.5_wp * (lo + hi)
         if (hi - lo <= 1.0e-12_wp * max(abs(lo), abs(hi))) exit
         if ((steady_length(cv, tb, q, hu, hl) > l) .eqv. (hl > hu)) then
            hi = q
         else
            lo = q
         end if
      end do
   end function steady_flux

   !---~---
   !   The exact steady flow [m/s, down] through two half-cells in series, material a l_a long from
   ! head hu to the face and material b l_b long from the face to hl: the face's head at which
   ! both carry one flow, bisected (geometrically where the bracket spans decades of suction).
   !---~---
   real(wp) function steady_flux_series(ca, ta, cb, tb, hu, hl, l_a, l_b) result(q)
      type(soil_layer_curve_t), intent(in) :: ca, cb
      type(kirchhoff_curve_t),  intent(in) :: ta, tb
      real(wp),                 intent(in) :: hu, hl, l_a, l_b
      real(wp)    :: lo, hi, f, qa, qb
      integer(ik) :: it
      lo = min(hu, hl - l_b)
      hi = max(hu + l_a, hl)
      do it = 1_ik, 200_ik
         if (hi < 0.0_wp .and. lo < 4.0_wp * hi) then
            f = -sqrt(lo * hi)
         else
            f = 0.5_wp * (lo + hi)
         end if
         qa = steady_flux(ca, ta, hu, f, l_a)
         qb = steady_flux(cb, tb, f, hl, l_b)
         if (qa > qb) then
            lo = f
         else
            hi = f
         end if
         if (hi - lo <= 1.0e-12_wp * max(abs(lo), abs(hi), 1.0e-6_wp)) exit
      end do
      q = 0.5_wp * (qa + qb)
   end function steady_flux_series

   !---~---
   !   41. Every face's flow rises with its upper node's head and falls with its lower node's, at
   ! every pair of heads from a kilometre of suction to a positive head, near hydrostatic
   ! equilibrium, and for a frozen litter over a thawed soil: the slopes kirchhoff_face gives,
   ! which Newton takes, have those signs, so the network's flow matrix is an M-matrix and the
   ! backward-Euler balance has one solution; and finite differences agree.
   !---~---
   subroutine test_faces_monotone()
      real(wp), parameter :: HEADS(8) = [-1.0e3_wp, -30.0_wp, -1.0_wp, -0.1_wp, -1.0e-2_wp, -1.0e-4_wp, 0.0_wp,   &
                                         1.0e-3_wp]
      real(wp), parameter :: NEAR_EQ(5) = [0.5_wp, 0.9_wp, 1.0_wp, 1.1_wp, 1.5_wp]
      type(stand_t) :: st
      real(wp) :: theta(soil%n_active), ll
      integer(ik) :: i, j, nbad, ncase
      print '(a)', 'test_faces_monotone:'
      theta = 0.30_wp
      nbad  = 0_ik
      ncase = 0_ik
      !--- One material, and the pond onto the soil (its head below zero too: an empty pond's slack).
      call make_stand(st, 0_ik, theta, 0.0_wp, 0.95_wp, 0.9_wp, 0.0_wp)
      ll = soil%z_node(1) - soil%z_node(2)
      do i = 1_ik, size(HEADS, kind=ik)
         do j = 1_ik, size(HEADS, kind=ik)
            call probe_face(st, 2_ik, HEADS(i), HEADS(j), ncase, nbad)
            call probe_face(st, POND, HEADS(i), HEADS(j), ncase, nbad)
         end do
      end do
      do i = 3_ik, 6_ik
         do j = 1_ik, size(NEAR_EQ, kind=ik)
            call probe_face(st, 2_ik, HEADS(i), HEADS(i) + NEAR_EQ(j) * ll, ncase, nbad)
         end do
      end do
      !--- Two materials: a thawed 1 cm litter over the soil, then a frozen one, its pores full above -1.5 cm.
      call make_stand(st, 0_ik, theta, 0.0_wp, 0.95_wp, 0.9_wp, 0.0_wp, org=thin_layers(1.0e-2_wp, 0.40_wp, .false.))
      do i = 1_ik, size(HEADS, kind=ik)
         do j = 1_ik, size(HEADS, kind=ik)
            call probe_face(st, 2_ik, HEADS(i), HEADS(j), ncase, nbad)
            call probe_face(st, POND, HEADS(i), HEADS(j), ncase, nbad)
         end do
      end do
      call make_stand(st, 0_ik, theta, 0.0_wp, 0.95_wp, 0.9_wp, 0.0_wp, org=layers_at(1.0e-2_wp, 0.98_wp, 272.5_wp))
      do i = 1_ik, size(HEADS, kind=ik)
         do j = 1_ik, size(HEADS, kind=ik)
            call probe_face(st, 2_ik, HEADS(i), HEADS(j), ncase, nbad)
         end do
      end do
      print '(a,i6,a)', '  info : faces checked at', ncase, ' pairs of heads'
      call check_int('faces: every flow rises with its upper head and falls with its lower one', nbad, 0_ik)
   end subroutine test_faces_monotone

   !--- Whether face c's flow at heads hu over hl [m] rises with hu and falls with hl, by its slopes and by differences.
   subroutine probe_face(st, c, hu, hl, ncase, nbad)
      type(stand_t), intent(in)    :: st
      integer(ik),   intent(in)    :: c
      real(wp),      intent(in)    :: hu, hl
      integer(ik),   intent(inout) :: ncase, nbad
      real(wp) :: q, dqa, dqb, qu, ql, dum1, dum2, du, dl, tol
      call kirchhoff_face(soil, st%drive, c, hu * grav_head, hl * grav_head, q, dqa, dqb)
      du = 1.0e-6_wp * max(abs(hu), 1.0e-3_wp)
      dl = 1.0e-6_wp * max(abs(hl), 1.0e-3_wp)
      call kirchhoff_face(soil, st%drive, c, (hu + du) * grav_head, hl * grav_head, qu, dum1, dum2)
      call kirchhoff_face(soil, st%drive, c, hu * grav_head, (hl + dl) * grav_head, ql, dum1, dum2)
      tol = 1.0e-12_wp * max(abs(q), tiny_num)
      ncase = ncase + 1_ik
      if (dqa >= 0.0_wp .and. dqb <= 0.0_wp .and. qu >= q - tol .and. ql <= q + tol) return
      nbad = nbad + 1_ik
      if (nbad <= 3_ik) print '(a,i3,a,2es11.3,a,5es11.3)', '  info : face', c, ' not monotone at heads', hu, hl,   &
         ': q dq_up dq_low q(up+) q(low+)', q, dqa, dqb, qu, ql
   end subroutine probe_face

   !---~---
   !   42. An empty pond's slack (pond_slack_head; soil_biophysics.md eq. (4)): under rain the ground
   ! can take, its head lies below zero, where its face carries just the rain; under rain the ground
   ! cannot take, it is zero. Over an hour, light rain on an empty pond over the moist fixture soil
   ! leaves the pond empty and all enters the soil; a downpour on the wet clay ponds within the
   ! first step. No sub-step is forced, and every step closes.
   !---~---
   subroutine test_pond_slack()
      type(stand_t) :: st
      real(wp) :: theta(soil%n_active), psi_top, h, q, dqa, dqb, q_cap, w0, worst, infil, w_pond_max
      integer(ik) :: step, nfail
      print '(a)', 'test_pond_slack:'
      theta = 0.30_wp
      call make_stand(st, 0_ik, theta, 0.0_wp, 0.95_wp, 0.9_wp, 0.0_wp)
      psi_top = st%water%state%psi_soil(2)
      st%drive%rain = 1.0e-4_wp
      h = pond_slack_head(soil, st%drive, psi_top)
      call kirchhoff_face(soil, st%drive, POND, h * grav_head, psi_top, q, dqa, dqb)
      call kirchhoff_face(soil, st%drive, POND, 0.0_wp, psi_top, q_cap, dqa, dqb)
      print '(a,3es12.4)', '  info : slack head [m], the face''s flow there and its capacity [kg/m2/s]', h, q, q_cap
      call check_true('slack: under rain the ground can take, the empty pond''s head is below zero', h < 0.0_wp, h)
      call check_close('slack: there its face carries the rain', q, st%drive%rain, 1.0e-15_wp)
      st%drive%rain = 2.0_wp * q_cap
      h = pond_slack_head(soil, st%drive, psi_top)
      call check_true('slack: under rain the ground cannot take, the head is zero', h == 0.0_wp, h)
      !--- An hour of light rain.
      st%drive%rain = 1.0e-4_wp
      nfail = 0_ik
      worst = 0.0_wp
      infil = 0.0_wp
      w_pond_max = 0.0_wp
      do step = 1_ik, 4_ik
         w0 = total_water(st)
         call advance(st, sopts, 900.0_wp)
         nfail = nfail + st%work(WORK_WATER_NFAIL)
         worst = max(worst, abs((total_water(st) - w0) - boundary_water(st, 900.0_wp)) / max(w0, 1.0_wp))
         infil = infil + st%water%flows%infil - st%water%flows%exfil
         w_pond_max = max(w_pond_max, st%water%state%water_soil(POND))
      end do
      call check_true('slack, light rain: the pond stays empty', w_pond_max <= 0.0_wp, w_pond_max)
      call check_close('slack, light rain: all of it enters the soil', infil, 1.0e-4_wp * 3600.0_wp, 1.0e-9_wp)
      !--- A downpour, 72 mm/h, on the wet clay (16 mm/h saturated).
      theta = 0.43_wp
      call make_stand(st, 0_ik, theta, 0.0_wp, 0.95_wp, 0.9_wp, 0.0_wp)
      st%drive%rain = 2.0e-2_wp
      w0 = total_water(st)
      call advance(st, sopts, 900.0_wp)
      nfail = nfail + st%work(WORK_WATER_NFAIL)
      worst = max(worst, abs((total_water(st) - w0) - boundary_water(st, 900.0_wp)) / max(w0, 1.0_wp))
      call check_true('slack, downpour: the pond fills within the first step', st%water%state%water_soil(POND) > 0.0_wp, &
                      st%water%state%water_soil(POND))
      call check_int('slack: no sub-step forced through', nfail, 0_ik)
      call check_true('slack: every step closes to round-off', worst < 1.0e-13_wp, worst)
   end subroutine test_pond_slack
end program test_fast_integ_derivs
