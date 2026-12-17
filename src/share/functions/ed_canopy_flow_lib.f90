! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_canopy_flow_lib -- the laws of the wind through a canopy of arbitrary vertical structure
! (docs/science/canopy_aerodynamics.md §5, eqs. (12)-(16)), after Massman (1997, Boundary-Layer Meteorol. 83,
! 407-421), whose closure ED2 uses (icanturb = 2, canopy_struct_dynamics.f90):
!   * the cumulative drag profile zeta(z), piecewise linear between the crowns' bases and tops, so
!     that every integral below is analytic and no layer grid is needed;
!   * the stress ratio beta = u*/u_h of the canopy top, its roughness length and displacement
!     height, and the wind at any height as a share of the top's;
!   * the integral of the inverse of an eddy diffusivity that follows that wind, which is the
!     resistance of the air between the ground and the canopy.
! Laws only: every routine takes its parameters as numbers, and a profile as the two arrays
! zeta(1:nb) at the heights z(1:nb) that drag_profile fills. Heights are above the ground.
!---~---
module ed_canopy_flow_lib
   use ed_kinds,     only : wp, ik
   use ed_constants, only : von_karman, tiny_num
   use ed_numerics,  only : exp_minus_one, ascending_order
   implicit none
   private

   public :: drag_profile, profile_integral, profile_drag_at
   public :: stress_ratio, ground_stress_ratio, canopy_height_floor
   public :: flow_roughness, crown_wind_ratio, ground_eddy_resistance

   !---~---
   !   Below this change of the exponent across a segment, the integrals of an exponential take
   ! their value at the segment's middle: the exact form divides two numbers that both vanish with
   ! the change, and the middle's value is exact to second order in it.
   !---~---
   real(wp), parameter :: EXPONENT_CHANGE_SMALL = 1.0e-6_wp   ! [-]
   !---~---
   !   Below this argument, log(1 + x) is the Taylor series to x**5, whose next term is under
   ! 1e-16 of it; above it, log(1 + x) loses at most three digits.
   !---~---
   real(wp), parameter :: LOG_ONE_PLUS_SERIES = 1.0e-3_wp     ! [-]

contains

   !---~---
   !   The cumulative drag profile. Cohort i spreads its drag area drag(i) [m2 per m2 of ground:
   ! the drag coefficient times its leaf and wood area index] evenly over its crown, from
   ! base(i) to top(i); a crown with no drag, no depth or entirely below the bed drops out, and
   ! one that reaches below it has its drag over the part above. zeta(p) is the drag per unit ground area
   ! below z(p), the heights ascending from the bed, the lowest height the profile has, so
   ! zeta(1) = 0 and zeta(nb) is the whole canopy's drag. nb is at most 2 n + 1; the arrays are
   ! sized so, and the caller reads only 1:nb.
   !---~---
   pure subroutine drag_profile(n, base, top, drag, bed, z, zeta, nb)
      integer(ik), intent(in)  :: n          ! number of cohorts
      real(wp),    intent(in)  :: base(n)    ! [m]     the crown's base
      real(wp),    intent(in)  :: top(n)     ! [m]     the crown's top
      real(wp),    intent(in)  :: drag(n)    ! [m2/m2] drag coefficient x leaf and wood area index
      real(wp),    intent(in)  :: bed        ! [m]     the surface the profile starts from (the pack's top)
      real(wp),    intent(out) :: z(2 * n + 1)      ! [m]     the heights, ascending
      real(wp),    intent(out) :: zeta(2 * n + 1)   ! [m2/m2] the cumulative drag below each
      integer(ik), intent(out) :: nb         ! number of points
      real(wp)    :: zraw(2 * n + 1), lo(n), hi(n), dens(n)
      integer(ik) :: ord(2 * n + 1), i, p, nraw
      logical     :: live(n)
      do i = 1_ik, n
         lo(i)   = max(base(i), bed)
         hi(i)   = top(i)
         live(i) = drag(i) > 0.0_wp .and. hi(i) > lo(i)
         dens(i) = 0.0_wp
         if (live(i)) dens(i) = drag(i) / (hi(i) - lo(i))
      end do
      nraw = 1_ik
      zraw(1) = bed
      do i = 1_ik, n
         if (.not. live(i)) cycle
         zraw(nraw + 1_ik) = lo(i)
         zraw(nraw + 2_ik) = hi(i)
         nraw = nraw + 2_ik
      end do
      nb = nraw
      call ascending_order(zraw, nb, ord)
      do p = 1_ik, nb
         z(p)    = zraw(ord(p))
         zeta(p) = 0.0_wp
         do i = 1_ik, n
            if (.not. live(i)) cycle
            zeta(p) = zeta(p) + dens(i) * min(max(z(p) - lo(i), 0.0_wp), hi(i) - lo(i))
         end do
      end do
   end subroutine drag_profile

   !--- The cumulative drag at height zz [m2/m2]: the profile's, by linear interpolation; 0 below it, all of it above.
   pure real(wp) function profile_drag_at(z, zeta, nb, zz) result(zt)
      real(wp),    intent(in) :: z(:), zeta(:)   ! [m], [m2/m2] the profile
      integer(ik), intent(in) :: nb              ! number of points
      real(wp),    intent(in) :: zz              ! [m] the height
      integer(ik) :: p
      if (zz <= z(1)) then
         zt = 0.0_wp
      else if (zz >= z(nb)) then
         zt = zeta(nb)
      else
         p = 1_ik
         do while (z(p + 1_ik) < zz)
            p = p + 1_ik
         end do
         zt = zeta(p) + (zeta(p + 1_ik) - zeta(p)) * (zz - z(p)) / (z(p + 1_ik) - z(p))
      end if
   end function profile_drag_at

   !---~---
   !   The integral of exp(-k (zeta_h - zeta(z))) over z from za to zb [m], the profile's whole
   ! drag being zeta_h: 1 above the canopy, exp(-k zeta_h) below the bed. The exponent is linear
   ! in z on each segment, so each piece is exact. k = 1/beta**2 gives the integral of the
   ! displacement height, and half of that the wind's.
   !---~---
   pure real(wp) function profile_integral(z, zeta, nb, k, za, zb) result(total)
      real(wp),    intent(in) :: z(:), zeta(:)   ! [m], [m2/m2] the profile
      integer(ik), intent(in) :: nb              ! number of points
      real(wp),    intent(in) :: k               ! [m2/m2]^-1 the exponent's rate
      real(wp),    intent(in) :: za, zb          ! [m] the limits
      real(wp)    :: zeta_h, lo, hi, a, b, za_zeta, zb_zeta
      integer(ik) :: s
      total  = 0.0_wp
      zeta_h = zeta(nb)
      do s = 0_ik, nb
         if (s == 0_ik) then
            lo = za
            hi = z(1)
         else if (s == nb) then
            lo = z(nb)
            hi = zb
         else
            lo = z(s)
            hi = z(s + 1_ik)
         end if
         a = max(lo, za)
         b = min(hi, zb)
         if (b <= a) cycle
         if (s == 0_ik) then
            za_zeta = 0.0_wp
            zb_zeta = 0.0_wp
         else if (s == nb) then
            za_zeta = zeta_h
            zb_zeta = zeta_h
         else
            za_zeta = zeta(s) + (zeta(s + 1_ik) - zeta(s)) * (a - z(s)) / (z(s + 1_ik) - z(s))
            zb_zeta = zeta(s) + (zeta(s + 1_ik) - zeta(s)) * (b - z(s)) / (z(s + 1_ik) - z(s))
         end if
         total = total + (b - a) * exp(-k * (zeta_h - za_zeta)) * exp_over_change(k * (zb_zeta - za_zeta))
      end do
   end function profile_integral

   !--- (exp(x) - 1) / x, which is 1 at x = 0.
   elemental pure real(wp) function exp_over_change(x) result(y)
      real(wp), intent(in) :: x
      if (abs(x) < tiny_num) then
         y = 1.0_wp
      else
         y = exp_minus_one(x) / x
      end if
   end function exp_over_change

   !--- log(1 + x) for x >= 0, exact to round-off however small x is.
   elemental pure real(wp) function log_one_plus(x) result(y)
      real(wp), intent(in) :: x
      if (x < LOG_ONE_PLUS_SERIES) then
         y = x * (1.0_wp - x * (0.5_wp - x * (1.0_wp / 3.0_wp - x * (0.25_wp - x * 0.2_wp))))
      else
         y = log(1.0_wp + x)
      end if
   end function log_one_plus

   !---~---
   !   The stress ratio beta = u*/u_h of a canopy with cumulative drag zeta_h [-]: the bare
   ! ground's beta0 at zeta_h = 0 and the dense canopy's c1 as zeta_h grows, over the scale
   ! 1/c3 (Massman 1997 eq. 6, whose c1 - c2 is beta0; ED2's c1_m97, c3_m97).
   !---~---
   elemental pure real(wp) function stress_ratio(zeta_h, beta0, c1, c3) result(beta)
      real(wp), intent(in) :: zeta_h   ! [-] the canopy's cumulative drag
      real(wp), intent(in) :: beta0    ! [-] the stress ratio with no canopy
      real(wp), intent(in) :: c1       ! [-] the dense canopy's stress ratio
      real(wp), intent(in) :: c3       ! [-] how fast it is reached with the drag
      beta = c1 - (c1 - beta0) * exp(-c3 * zeta_h)
   end function stress_ratio

   !---~---
   !   The bare ground's stress ratio at the canopy's height h above it: the log law's
   ! u*/u(h) = kappa / ln(h / z0g) over a ground of roughness length z0g, at most the dense
   ! canopy's c1. Taller than z0g exp(kappa / c1) it is the log law's, below that c1.
   !---~---
   elemental pure real(wp) function ground_stress_ratio(h, z0g, c1) result(beta0)
      real(wp), intent(in) :: h     ! [m] the canopy's height above the ground's surface
      real(wp), intent(in) :: z0g   ! [m] the ground's roughness length
      real(wp), intent(in) :: c1    ! [-] the dense canopy's stress ratio
      if (h <= z0g * exp(von_karman / c1)) then
         beta0 = c1
      else
         beta0 = von_karman / log(h / z0g)
      end if
   end function ground_stress_ratio

   !--- The least canopy height [m] at which the ground's own log law sets beta0 (ground_stress_ratio's c1 below it).
   elemental pure real(wp) function canopy_height_floor(z0g, c1) result(h)
      real(wp), intent(in) :: z0g   ! [m] the ground's roughness length
      real(wp), intent(in) :: c1    ! [-] the dense canopy's stress ratio
      h = z0g * exp(von_karman / c1)
   end function canopy_height_floor

   !---~---
   !   The canopy's stress ratio, displacement height and roughness length from its drag
   ! profile (docs/science/canopy_aerodynamics.md eqs. (13)-(15)). With u(z) = u_h exp(-n (1 -
   ! zeta/zeta_h)) inside, n = zeta_h / (2 beta**2), the momentum's sink is spread by the drag, the
   ! displacement is the canopy's height less the wind profile's integral, d = h - the integral of
   ! exp(-2n (1 - zeta/zeta_h)) from the bed to h (Massman 1997 eq. 10), and the roughness length
   ! is (h - d) exp(-kappa/beta + psi_h), psi_h the roughness sublayer's influence function
   ! (ED2's infunc, after Raupach 1994). With no canopy, d is the bed's height and the roughness
   ! length is z0g exp(psi_h).
   !---~---
   pure subroutine flow_roughness(z, zeta, nb, h, z0g, c1, c3, psi_h, beta, displace, rough)
      real(wp),    intent(in)  :: z(:), zeta(:)   ! [m], [m2/m2] the drag profile, from the bed
      integer(ik), intent(in)  :: nb              ! number of points
      real(wp),    intent(in)  :: h               ! [m] the canopy's top, at least canopy_height_floor above the bed
      real(wp),    intent(in)  :: z0g             ! [m] the ground's roughness length
      real(wp),    intent(in)  :: c1, c3          ! [-] the stress ratio's constants
      real(wp),    intent(in)  :: psi_h           ! [-] the roughness sublayer's influence function
      real(wp),    intent(out) :: beta            ! [-] u*/u_h
      real(wp),    intent(out) :: displace        ! [m] the displacement height
      real(wp),    intent(out) :: rough           ! [m] the roughness length
      real(wp) :: beta0, wind_integral
      beta0         = ground_stress_ratio(h - z(1), z0g, c1)
      beta          = stress_ratio(zeta(nb), beta0, c1, c3)
      wind_integral = profile_integral(z, zeta, nb, 1.0_wp / (beta * beta), z(1), h)
      displace      = h - wind_integral
      rough         = wind_integral * exp(-von_karman / beta + psi_h)
   end subroutine flow_roughness

   !---~---
   !   A crown's mean wind over the wind at the canopy's top, u/u_h = exp(-n (1 - zeta/zeta_h))
   ! averaged over its depth; at one height where it has none. A crown below the bed takes the
   ! bed's wind.
   !---~---
   pure real(wp) function crown_wind_ratio(z, zeta, nb, beta, base, top) result(ratio)
      real(wp),    intent(in) :: z(:), zeta(:)   ! [m], [m2/m2] the drag profile
      integer(ik), intent(in) :: nb              ! number of points
      real(wp),    intent(in) :: beta            ! [-] u*/u_h
      real(wp),    intent(in) :: base, top       ! [m] the crown's base and top
      real(wp) :: k
      k = 0.5_wp / (beta * beta)
      if (top - base > tiny_num) then
         ratio = profile_integral(z, zeta, nb, k, base, top) / (top - base)
      else
         ratio = exp(-k * (zeta(nb) - profile_drag_at(z, zeta, nb, top)))
      end if
   end function crown_wind_ratio

   !---~---
   !   The resistance of the air between z_lo and z_hi [s/m]: the integral of dz / K(z), the eddy
   ! diffusivity K(z) = k_wind u(z)/u_h + k_floor (docs/science/canopy_aerodynamics.md eq. (16)), a
   ! diffusivity that follows the wind, k_wind = K at the canopy top, and a floor. The wind is
   ! exponential in the drag, so each segment of the profile is exact; with no floor the integral
   ! is that of 1 / (k_wind u/u_h), and with no wind term it is the layer's depth over the floor.
   !---~---
   pure real(wp) function ground_eddy_resistance(z, zeta, nb, beta, z_lo, z_hi, k_wind, k_floor) result(r)
      real(wp),    intent(in) :: z(:), zeta(:)   ! [m], [m2/m2] the drag profile
      integer(ik), intent(in) :: nb              ! number of points
      real(wp),    intent(in) :: beta            ! [-] u*/u_h
      real(wp),    intent(in) :: z_lo, z_hi      ! [m] the layer
      real(wp),    intent(in) :: k_wind          ! [m2/s] the wind-following diffusivity at the canopy top
      real(wp),    intent(in) :: k_floor         ! [m2/s] the diffusivity that does not follow it
      real(wp)    :: k, zeta_h, lo, hi, a, b, za_zeta, zb_zeta, w1, w2, change, ratio
      integer(ik) :: s
      r = 0.0_wp
      if (z_hi <= z_lo) return
      k      = 0.5_wp / (beta * beta)
      zeta_h = zeta(nb)
      do s = 0_ik, nb
         if (s == 0_ik) then
            lo = z_lo
            hi = z(1)
         else if (s == nb) then
            lo = z(nb)
            hi = z_hi
         else
            lo = z(s)
            hi = z(s + 1_ik)
         end if
         a = max(lo, z_lo)
         b = min(hi, z_hi)
         if (b <= a) cycle
         if (s == 0_ik) then
            za_zeta = 0.0_wp
            zb_zeta = 0.0_wp
         else if (s == nb) then
            za_zeta = zeta_h
            zb_zeta = zeta_h
         else
            za_zeta = zeta(s) + (zeta(s + 1_ik) - zeta(s)) * (a - z(s)) / (z(s + 1_ik) - z(s))
            zb_zeta = zeta(s) + (zeta(s + 1_ik) - zeta(s)) * (b - z(s)) / (z(s + 1_ik) - z(s))
         end if
         w1     = exp(-k * (zeta_h - za_zeta))
         w2     = exp(-k * (zeta_h - zb_zeta))
         change = k * (zb_zeta - za_zeta)
         if (k_wind <= tiny_num * k_floor) then
            r = r + (b - a) / k_floor
         else if (abs(change) < EXPONENT_CHANGE_SMALL) then
            r = r + (b - a) / (k_wind * 0.5_wp * (w1 + w2) + k_floor)
         else if (k_floor <= tiny_num * k_wind) then
            r = r + (b - a) / (k_wind * change) * (1.0_wp / w1 - 1.0_wp / w2)
         else
            ratio = k_floor / k_wind
            r = r + (b - a) / (k_floor * change) * (log_one_plus(ratio / w1) - log_one_plus(ratio / w2))
         end if
      end do
   end function ground_eddy_resistance

end module ed_canopy_flow_lib
