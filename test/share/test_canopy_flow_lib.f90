! SPDX-License-Identifier: Apache-2.0
!---~---
!   test_canopy_flow_lib -- the wind through a canopy of arbitrary structure (ed_canopy_flow_lib;
! docs/science/canopy_aerodynamics.md §5, eqs. (12)-(16)).
!   1. THE UNIFORM CANOPY: its displacement height and roughness length are the closed forms
!      beta**2/zeta_h (1 - exp(-zeta_h/beta**2)) of the integral, and the table of the page.
!   2. THE LIMITS: a canopy with no drag, or one buried under the bed, is the ground's own
!      (displacement at the bed, roughness length z0g exp(psi_h)); a carpet lower than the ground's
!      log law reaches takes the dense canopy's stress ratio.
!   3. THE PROFILE: ascending, starting at zero drag, summing to the cohorts' drag; a cohort split in
!      two of half the drag gives the same displacement, roughness and winds; the order of the
!      cohorts does not matter.
!   4. THE INTEGRALS: the analytic integral of the wind's exponent, and the resistance of the air
!      under a diffusivity that follows the wind, against a fine quadrature of a profile built from
!      the cohorts directly, for limits inside, below and above the canopy.
!   5. THE RESISTANCE'S LIMITS: no wind term is the depth over the floor; no floor is the integral of
!      the inverse of the wind's share; no canopy is the layer's depth over the diffusivity.
!---~---
program test_canopy_flow_lib
   use ed_test_assert,      only : check, check_true, test_report
   use ed_kinds,            only : wp, ik
   use ed_constants,        only : von_karman
   use ed_canopy_flow_lib,  only : drag_profile, profile_integral, profile_drag_at, stress_ratio,            &
                                   ground_stress_ratio, canopy_height_floor, flow_roughness, crown_wind_ratio, &
                                   ground_eddy_resistance
   implicit none

   !--- Massman (1997) as ED2 holds it (ed_params.f90), and the page's defaults.
   real(wp), parameter :: C1 = 0.320_wp, C3 = 15.1_wp, PSI_H = 0.193_wp   ! [-]
   real(wp), parameter :: Z0G = 0.01_wp                                    ! [m] the ground's roughness length
   real(wp), parameter :: CD = 0.2_wp                                      ! [-] the drag coefficient
   !--- Three crowns of the integral test: their bases, tops and drag [m2/m2].
   real(wp), parameter :: CROWNS_BASE(3) = [0.0_wp, 5.0_wp, 11.0_wp], CROWNS_TOP(3) = [8.0_wp, 16.0_wp, 19.0_wp]
   real(wp), parameter :: CROWNS_DRAG(3) = [0.15_wp, 0.45_wp, 0.3_wp]
   real(wp), parameter :: CROWNS_DRAG_TOTAL = 0.9_wp

   call test_uniform_canopy()
   call test_limits()
   call test_profile()
   call test_split_cohort()
   call test_integrals()
   call test_resistance_limits()

   call test_report('test_canopy_flow_lib')

contains

   !--- The roughness and displacement of one uniform canopy of plant area index pai, 0 to h.
   subroutine uniform(pai, h, bed, beta, d, z0)
      real(wp), intent(in)  :: pai, h, bed
      real(wp), intent(out) :: beta, d, z0
      real(wp) :: z(3), zeta(3)
      integer(ik) :: nb
      call drag_profile(1_ik, [bed], [h], [CD * pai], bed, z, zeta, nb)
      call flow_roughness(z, zeta, nb, h, Z0G, C1, C3, PSI_H, beta, d, z0)
   end subroutine uniform

   !--- 1. The closed forms of a uniform canopy, and the table.
   subroutine test_uniform_canopy()
      real(wp), parameter :: H = 20.0_wp
      real(wp), parameter :: PAI(3) = [0.5_wp, 2.0_wp, 6.0_wp]
      real(wp), parameter :: TABLE_BETA(3) = [0.26_wp, 0.32_wp, 0.32_wp]
      real(wp), parameter :: TABLE_D(3)  = [0.48_wp, 0.75_wp, 0.91_wp]
      real(wp), parameter :: TABLE_Z0(3) = [0.137_wp, 0.087_wp, 0.030_wp]
      real(wp) :: beta, d, z0, zeta_h, beta0, wind_int
      integer(ik) :: k
      do k = 1_ik, 3_ik
         call uniform(PAI(k), H, 0.0_wp, beta, d, z0)
         zeta_h = CD * PAI(k)
         beta0  = von_karman / log(H / Z0G)
         call check('uniform: beta from the stress closure', beta, C1 - (C1 - beta0) * exp(-C3 * zeta_h), 1.0e-14_wp)
         wind_int = beta * beta / zeta_h * (1.0_wp - exp(-zeta_h / (beta * beta))) * H
         call check('uniform: displacement is h less the closed form of the integral', d, H - wind_int, 1.0e-12_wp)
         call check('uniform: roughness is (h - d) exp(-kappa/beta + psi_h)', z0,                         &
                    (H - d) * exp(-von_karman / beta + PSI_H), 1.0e-14_wp)
         call check('the page''s table: beta', beta, TABLE_BETA(k), 0.005_wp)
         call check('the page''s table: d/h', d / H, TABLE_D(k), 0.0051_wp)
         call check('the page''s table: z0/h', z0 / H, TABLE_Z0(k), 0.0005_wp)
      end do
   end subroutine test_uniform_canopy

   !--- 2. The sparse, buried and carpet limits.
   subroutine test_limits()
      real(wp) :: beta, d, z0, z(5), zeta(5)
      real(wp), parameter :: H = 20.0_wp, BED = 1.5_wp
      integer(ik) :: nb
      !--- Sparse: no drag at all, and a vanishing one.
      call uniform(0.0_wp, H, 0.0_wp, beta, d, z0)
      call check('no canopy: the displacement is the ground''s', d, 0.0_wp, 1.0e-14_wp)
      call check('no canopy: the roughness is z0g exp(psi_h), 1.21 z0g', z0, Z0G * exp(PSI_H), 1.0e-14_wp)
      call check('no canopy: beta is the ground''s log law', beta, von_karman / log(H / Z0G), 1.0e-14_wp)
      call uniform(1.0e-9_wp, H, 0.0_wp, beta, d, z0)
      call check('a vanishing canopy: roughness tends to z0g exp(psi_h)', z0, Z0G * exp(PSI_H), 1.0e-7_wp * Z0G)
      !--- Buried: the whole canopy under the bed's surface is the bed's own roughness, from the bed.
      call drag_profile(1_ik, [0.5_wp], [1.0_wp], [CD * 3.0_wp], BED, z, zeta, nb)
      call check_true('buried canopy: the profile is the bed alone', nb == 1_ik, real(nb, wp))
      call flow_roughness(z, zeta, nb, BED + H, Z0G, C1, C3, PSI_H, beta, d, z0)
      call check('buried canopy: the displacement is the bed''s height', d, BED, 1.0e-14_wp)
      call check('buried canopy: the roughness is the ground''s', z0, Z0G * exp(PSI_H), 1.0e-14_wp)
      !--- Carpet: lower than the ground's log law reaches, the dense canopy's stress ratio, z0 = 0.35 (h - d).
      call uniform(0.0_wp, 2.0_wp * Z0G, 0.0_wp, beta, d, z0)
      call check('carpet: beta is the dense canopy''s', beta, C1, 1.0e-14_wp)
      call check('carpet: z0 is (h - d) exp(-kappa/c1 + psi_h)', z0, (2.0_wp * Z0G - d) * exp(-von_karman / C1 + PSI_H), &
                 1.0e-14_wp)
      call check('the ground''s log law is the dense canopy''s at the height floor',                         &
                 ground_stress_ratio(canopy_height_floor(Z0G, C1), Z0G, C1), C1, 1.0e-14_wp)
      call check('above the height floor beta0 is the log law''s', ground_stress_ratio(10.0_wp, Z0G, C1),    &
                 von_karman / log(10.0_wp / Z0G), 1.0e-14_wp)
      call check('stress ratio: the ground''s at no drag', stress_ratio(0.0_wp, 0.1_wp, C1, C3), 0.1_wp, 1.0e-15_wp)
      call check('stress ratio: the dense canopy''s at much drag', stress_ratio(10.0_wp, 0.1_wp, C1, C3), C1, 1.0e-15_wp)
   end subroutine test_limits

   !--- 3. The profile: its shape, the cohort split and the order of the cohorts.
   subroutine test_profile()
      integer(ik), parameter :: N = 3_ik
      real(wp) :: base(N), top(N), drag(N), z(2 * N + 1), zeta(2 * N + 1)
      real(wp) :: z_b(2 * N + 1), zeta_b(2 * N + 1), beta, d, z0, beta_b, d_b, z0_b
      integer(ik) :: nb, nb_b, p
      logical :: ascending
      base = [1.0_wp, 6.0_wp, 14.0_wp]
      top  = [9.0_wp, 17.0_wp, 21.0_wp]
      drag = [0.1_wp, 0.25_wp, 0.15_wp]
      call drag_profile(N, base, top, drag, 0.0_wp, z, zeta, nb)
      ascending = .true.
      do p = 2_ik, nb
         if (z(p) < z(p - 1_ik) .or. zeta(p) < zeta(p - 1_ik)) ascending = .false.
      end do
      call check_true('the profile ascends in height and in drag', ascending, real(nb, wp))
      call check('the profile starts at the bed with no drag', zeta(1) + z(1), 0.0_wp, 0.0_wp)
      call check('the profile ends with all the drag', zeta(nb), sum(drag), 1.0e-14_wp)
      call check('the drag at a crown''s middle is half of it, among the lower ones', profile_drag_at(z, zeta, nb, 5.0_wp), &
                 0.1_wp * 0.5_wp, 1.0e-14_wp)
      !--- The cohorts in the other order give the same canopy.
      call drag_profile(N, base(N:1:-1), top(N:1:-1), drag(N:1:-1), 0.0_wp, z_b, zeta_b, nb_b)
      call flow_roughness(z, zeta, nb, 21.0_wp, Z0G, C1, C3, PSI_H, beta, d, z0)
      call flow_roughness(z_b, zeta_b, nb_b, 21.0_wp, Z0G, C1, C3, PSI_H, beta_b, d_b, z0_b)
      call check('the cohorts'' order: the displacement', d_b, d, 1.0e-13_wp)
      call check('the cohorts'' order: the roughness', z0_b, z0, 1.0e-13_wp)
      !--- A bed through a crown keeps all of its drag, over the part above; a crown under the bed drops out.
      call drag_profile(N, base, top, drag, 7.0_wp, z, zeta, nb)
      call check('a bed through a crown: all the drag stays', zeta(nb), sum(drag), 1.0e-14_wp)
      call drag_profile(N, base, top, drag, 10.0_wp, z, zeta, nb)
      call check('a bed above a crown: its drag drops out', zeta(nb), drag(2) + drag(3), 1.0e-14_wp)
   end subroutine test_profile

   !--- 3b. A cohort split in two of half the drag, over the same crown, is the same canopy.
   subroutine test_split_cohort()
      real(wp) :: z1(3), zeta1(3), z2(5), zeta2(5), beta1, d1, z01, beta2, d2, z02, w1, w2
      integer(ik) :: nb1, nb2
      call drag_profile(1_ik, [4.0_wp], [18.0_wp], [0.5_wp], 0.0_wp, z1, zeta1, nb1)
      call drag_profile(2_ik, [4.0_wp, 4.0_wp], [18.0_wp, 18.0_wp], [0.25_wp, 0.25_wp], 0.0_wp, z2, zeta2, nb2)
      call flow_roughness(z1, zeta1, nb1, 18.0_wp, Z0G, C1, C3, PSI_H, beta1, d1, z01)
      call flow_roughness(z2, zeta2, nb2, 18.0_wp, Z0G, C1, C3, PSI_H, beta2, d2, z02)
      call check('a cohort split in two: beta', beta2, beta1, 1.0e-14_wp)
      call check('a cohort split in two: the displacement', d2, d1, 1.0e-13_wp)
      call check('a cohort split in two: the roughness', z02, z01, 1.0e-13_wp)
      w1 = crown_wind_ratio(z1, zeta1, nb1, beta1, 4.0_wp, 18.0_wp)
      w2 = crown_wind_ratio(z2, zeta2, nb2, beta2, 4.0_wp, 18.0_wp)
      call check('a cohort split in two: the crown''s wind', w2, w1, 1.0e-14_wp)
      !--- The crown's mean wind is below the top's and above the ground's, and a thin crown takes its height's.
      call check_true('the crown''s wind is below the canopy top''s', w1 < 1.0_wp .and. w1 > 0.0_wp, w1)
      call check('a crown with no depth takes the wind at its height', crown_wind_ratio(z1, zeta1, nb1, beta1, 18.0_wp, 18.0_wp), &
                 1.0_wp, 1.0e-14_wp)
   end subroutine test_split_cohort

   !--- Simpson's rule over [a, b] in m panels of the function f(x) = integrand(kind, x).
   real(wp) function simpson(a, b, rate, k_wind, k_floor, resistance)
      real(wp), intent(in) :: a, b, rate, k_wind, k_floor
      logical,  intent(in) :: resistance   ! the inverse diffusivity, otherwise the exponent itself
      integer(ik), parameter :: M = 40000_ik
      real(wp) :: step, x, f, wgt, e
      integer(ik) :: i
      step   = (b - a) / real(M, wp)
      simpson = 0.0_wp
      do i = 0_ik, M
         x   = a + real(i, wp) * step
         wgt = 2.0_wp
         if (i == 0_ik .or. i == M) wgt = 1.0_wp
         if (mod(i, 2_ik) == 1_ik) wgt = 4.0_wp
         e = exp(-rate * (CROWNS_DRAG_TOTAL - direct_zeta(x)))
         f = e
         if (resistance) f = 1.0_wp / (k_wind * e + k_floor)
         simpson = simpson + wgt * f
      end do
      simpson = simpson * step / 3.0_wp
   end function simpson

   !--- The cumulative drag of the integral test's three crowns at z, from their definitions (no profile).
   real(wp) function direct_zeta(z)
      real(wp), intent(in) :: z
      integer(ik) :: i
      direct_zeta = 0.0_wp
      do i = 1_ik, 3_ik
         direct_zeta = direct_zeta + CROWNS_DRAG(i) / (CROWNS_TOP(i) - CROWNS_BASE(i))                          &
                                     * min(max(z - CROWNS_BASE(i), 0.0_wp), CROWNS_TOP(i) - CROWNS_BASE(i))
      end do
   end function direct_zeta

   !--- 4. The analytic integrals against Simpson's rule on the cohorts' own drag.
   subroutine test_integrals()
      integer(ik), parameter :: N = 3_ik
      real(wp), parameter :: LIMITS(2, 4) = reshape([0.0_wp, 19.0_wp, 3.0_wp, 14.0_wp, 0.0_wp, 30.0_wp, 17.0_wp, 25.0_wp], [2, 4])
      real(wp), parameter :: K_WIND = 0.8_wp, K_FLOOR = 0.002_wp   ! [m2/s]
      real(wp), parameter :: BETA = 0.3_wp                          ! [-]
      real(wp) :: z(2 * N + 1), zeta(2 * N + 1), za, zb, k, ref
      integer(ik) :: nb, c, i
      call drag_profile(N, CROWNS_BASE, CROWNS_TOP, CROWNS_DRAG, 0.0_wp, z, zeta, nb)
      call check('the three crowns'' drag is their sum', zeta(nb), CROWNS_DRAG_TOTAL, 1.0e-14_wp)
      do c = 1_ik, 4_ik
         za = LIMITS(1, c)
         zb = LIMITS(2, c)
         do i = 1_ik, 2_ik
            k   = merge(1.0_wp, 0.5_wp, i == 1_ik) / (BETA * BETA)
            ref = simpson(za, zb, k, 0.0_wp, 0.0_wp, .false.)
            call check('the exponent''s integral against Simpson', profile_integral(z, zeta, nb, k, za, zb), ref,    &
                       1.0e-7_wp * ref)
         end do
         ref = simpson(za, zb, 0.5_wp / (BETA * BETA), K_WIND, K_FLOOR, .true.)
         call check('the resistance against Simpson', ground_eddy_resistance(z, zeta, nb, BETA, za, zb, K_WIND, K_FLOOR),  &
                    ref, 1.0e-7_wp * ref)
         ref = simpson(za, zb, 0.5_wp / (BETA * BETA), K_WIND, 0.0_wp, .true.)
         call check('the resistance with no floor against Simpson',                                              &
                    ground_eddy_resistance(z, zeta, nb, BETA, za, zb, K_WIND, 0.0_wp), ref, 1.0e-7_wp * ref)
      end do
   end subroutine test_integrals

   !--- 5. The resistance's limits.
   subroutine test_resistance_limits()
      real(wp) :: z(3), zeta(3), beta, r, depth, k
      integer(ik) :: nb
      real(wp), parameter :: K_WIND = 0.6_wp, K_FLOOR = 0.001_wp
      call drag_profile(1_ik, [0.0_wp], [12.0_wp], [0.6_wp], 0.0_wp, z, zeta, nb)
      beta  = 0.25_wp
      depth = 11.0_wp
      r = ground_eddy_resistance(z, zeta, nb, beta, 0.5_wp, 11.5_wp, 0.0_wp, K_FLOOR)
      call check('no wind term: the depth over the floor', r, depth / K_FLOOR, 1.0e-9_wp * depth / K_FLOOR)
      !--- With no floor: the uniform canopy's integral of exp(+(zeta_h - zeta)/(2 beta**2)) / k_wind is closed.
      k = 0.5_wp / (beta * beta)
      r = ground_eddy_resistance(z, zeta, nb, beta, 0.0_wp, 12.0_wp, K_WIND, 0.0_wp)
      call check('no floor: the integral of the inverse of the wind''s share', r,                              &
                 (exp(k * 0.6_wp) - 1.0_wp) / (k * 0.6_wp / 12.0_wp) / K_WIND, 1.0e-9_wp * r)
      !--- No canopy at all: the layer's depth over the diffusivity at the ground's wind share, which is 1.
      call drag_profile(1_ik, [0.0_wp], [12.0_wp], [0.0_wp], 0.0_wp, z, zeta, nb)
      r = ground_eddy_resistance(z, zeta, nb, beta, 0.0_wp, 3.0_wp, K_WIND, K_FLOOR)
      call check('no canopy: the depth over the diffusivity', r, 3.0_wp / (K_WIND + K_FLOOR), 1.0e-14_wp)
      call check('an empty layer has no resistance', ground_eddy_resistance(z, zeta, nb, beta, 2.0_wp, 2.0_wp, K_WIND,  &
                 K_FLOOR), 0.0_wp, 0.0_wp)
   end subroutine test_resistance_limits

end program test_canopy_flow_lib
