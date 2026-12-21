! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_numerics -- small numerical helpers every layer shares: clamps, a smooth step, the
! real cube root, the smooth minimum of two limits, a rounded max(x, 0), the step-size
! factor, the Newton solvers' step safeguards, the Illinois steps of a bracketed root and the steps of
! a bracketed Newton (the record its solves share), linear interpolation,
! weighted means, an ordering and the canopy layers it gives, the slots a permutation moves,
! and the test that an operator kept what it only moves. The linear solvers are in ed_linear_algebra.
!---~---
module ed_numerics
   use ed_kinds,       only : wp, ik, lk
   use ed_constants,   only : safe_exp, lnexp_max
   use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
   implicit none
   private

   public :: quadratic_smaller_root, adaptive_step_update, smooth_max0, smooth_step, supply_limit
   public :: sufficient_decrease, fraction_to_boundary
   public :: root_bracket_t, regula_falsi_point, illinois_narrow
   public :: newton_bracket_t, newton_in_bracket, bracket_middle
   public :: logistic, clamp01, clamp, cbrt, linear_interpolate, weighted_mean, exp_minus_one
   public :: ascending_order, equal_height_layers, moved_window
   public :: conserved, pair_mean, within_roundoff, is_finite

   !---~---
   !   A line-search step is accepted when the merit falls by at least this share of
   ! the step taken (Armijo's sufficient-decrease condition).
   !---~---
   real(wp), parameter :: ARMIJO_C = 1.0e-4_wp
   !---~---
   !   [-] How far, in epsilons of the magnitudes it touched, a quantity that should be zero may
   ! be from round-off alone (within_roundoff): it has passed through a few roundings, a
   ! temperature's inversion and back at most, so 64 leaves a wide margin above round-off and
   ! lies far below any real leak.
   !---~---
   real(wp), parameter :: ROUNDOFF_EPSILONS = 64.0_wp

   !---~---
   !   A bracket [a, b] on a root of a continuous function, with residuals fa and fb of
   ! opposite signs, for the Illinois method: regula falsi that halves the kept end's
   ! residual when the same end is kept twice, so both ends close in. The caller
   ! evaluates the function: regula_falsi_point gives the next point to try, and
   ! illinois_narrow narrows the bracket with that point's residual.
   !---~---
   type :: root_bracket_t
      real(wp)    :: a  = 0.0_wp      ! the left end
      real(wp)    :: fa = 0.0_wp      ! the residual at a (the Illinois step may have halved it)
      real(wp)    :: b  = 0.0_wp      ! the right end
      real(wp)    :: fb = 0.0_wp      ! the residual at b (likewise)
      integer(ik) :: kept = 0_ik      ! the end kept last time: -1 left, +1 right, 0 none
   end type root_bracket_t

   !---~---
   !   One scalar root solve by Newton kept inside a bracket, the record every such solve shares
   ! (newton_in_bracket): the bracket [lo, hi] the root is known to lie in, whose ends need not
   ! have been evaluated; tol, the step in the unknown below which the root counts as found, set
   ! by what reads the root; and the residuals evaluated. The residual rises with the unknown (a
   ! falling one is passed negated). The caller evaluates the residual and its slope at each
   ! point, from its own first guess, and the record gives the next point.
   !---~---
   type :: newton_bracket_t
      real(wp)    :: lo  = -huge(1.0_wp)   ! the bracket's ends
      real(wp)    :: hi  =  huge(1.0_wp)
      real(wp)    :: tol = 0.0_wp          ! [the unknown's unit] a step below which the root is found
      integer(ik) :: steps = 0_ik          ! the residuals evaluated
      logical     :: converged = .false.   ! the last step was within tol, or its residual zero
   end type newton_bracket_t

contains

   !---~---
   !   The slots a permutation moves: perm(k) = k for k = 1..m outside lo..hi, so a reorder that
   ! places old slot perm(k) at slot k copies lo..hi only. lo > hi when perm(1:m) is the identity.
   !---~---
   pure subroutine moved_window(perm, m, lo, hi)
      integer(ik), intent(in)  :: perm(:)
      integer(ik), intent(in)  :: m
      integer(ik), intent(out) :: lo, hi
      lo = 1_ik
      do while (lo <= m)
         if (perm(lo) /= lo) exit
         lo = lo + 1_ik
      end do
      hi = m
      do while (hi > lo)
         if (perm(hi) /= hi) exit
         hi = hi - 1_ik
      end do
   end subroutine moved_window

   !---~---
   !   ord(k) is the index of the k-th smallest of x(1:n), the larger index first among
   ! equals (the cohorts from the canopy bottom up). The cohorts are kept tallest
   ! first, so the model's input is reversed in O(n); any other input takes a
   ! selection sort, which gives the same order on a non-increasing x.
   !---~---
   pure subroutine ascending_order(x, n, ord)
      integer(ik), intent(in)  :: n
      real(wp),    intent(in)  :: x(n)
      integer(ik), intent(out) :: ord(n)
      logical     :: used(n)
      real(wp)    :: xmin
      integer(ik) :: j, k, imin
      if (.not. any(x(1:n-1) < x(2:n))) then
         ord = [(n - k + 1_ik, k = 1_ik, n)]
         return
      end if
      used = .false.
      do k = 1_ik, n
         imin = 0_ik
         xmin = huge(1.0_wp)
         do j = 1_ik, n
            if (.not. used(j) .and. x(j) <= xmin) then
               xmin = x(j)
               imin = j
            end if
         end do
         ord(k) = imin
         used(imin) = .true.
      end do
   end subroutine ascending_order

   !---~---
   !   The canopy layers of cohorts in height order, either way up. Cohorts of exactly
   ! equal height are co-dominant and share one layer: layer(k) numbers the run of
   ! equal heights that height(k) is in, from 1 at height(1), and n_layer counts the
   ! runs. The radiation, the wind and the overtopping LAI all group cohorts by it.
   ! Exact equality is the right test: every PFT recruits at one shared size, so
   ! recruits tie bit for bit.
   !---~---
   pure subroutine equal_height_layers(height, n, layer, n_layer)
      integer(ik), intent(in)  :: n            ! number of cohorts
      real(wp),    intent(in)  :: height(n)    ! [m] ascending or descending
      integer(ik), intent(out) :: layer(n)     ! each cohort's layer, 1 at height(1)
      integer(ik), intent(out) :: n_layer      ! number of layers, 0 when n = 0
      integer(ik) :: k
      n_layer = 0_ik
      do k = 1_ik, n
         if (k == 1_ik) then
            n_layer = 1_ik
         else if (height(k) /= height(k-1_ik)) then
            n_layer = n_layer + 1_ik
         end if
         layer(k) = n_layer
      end do
   end subroutine equal_height_layers

   !---~---
   !   The smaller root of theta x^2 - (a + b) x + a b = 0: a smooth min(a, b), equal
   ! to it at theta = 1 (docs/science/leaf_gas_exchange.md §2).
   !---~---
   elemental pure function quadratic_smaller_root(theta, a, b) result(x)
      real(wp), intent(in) :: theta, a, b
      real(wp)             :: x, s, disc
      s    = a + b
      disc = max(s * s - 4.0_wp * theta * a * b, 0.0_wp)
      x    = (s - sqrt(disc)) / (2.0_wp * max(theta, tiny(theta)))    ! theta in (0,1]; floor guards /0
   end function quadratic_smaller_root

   !---~---
   !   The factor a step size is multiplied by: safety * err^(-1/(p_order + 1)),
   ! clamped to [fmin, fmax] (docs/science/numerical_scheme.md eq. (4)).
   !---~---
   elemental pure function adaptive_step_update(err, safety, fmin, fmax, p_order) result(factor)
      real(wp),    intent(in)           :: err, safety, fmin, fmax
      integer(ik), intent(in), optional :: p_order   ! order of the embedded error estimate (default 1)
      real(wp)             :: factor, expo
      integer(ik) :: p
      p = 1_ik
      if (present(p_order)) p = p_order
      expo = -1.0_wp / real(p + 1_ik, wp)
      factor = min(fmax, max(fmin, safety * max(err, tiny(err)) ** expo))   ! err = 0 gives fmax
   end function adaptive_step_update

   !---~---
   !   max(x, 0) with its corner rounded over [0, width] by the cubic 2x^2/w - x^3/w^2,
   ! which matches both sides in value and slope, so Newton never meets a corner.
   ! Every one-way water flow uses it: root uptake, the leaves' supply limit, ground
   ! evaporation and the pond's wetting face (docs/science/soil_plant_water.md eq. (1)).
   !---~---
   elemental subroutine smooth_max0(x, width, f, df)
      real(wp), intent(in)  :: x, width
      real(wp), intent(out) :: f, df    ! the rounded max and its slope
      real(wp) :: t
      if (x <= 0.0_wp) then
         f = 0.0_wp
         df = 0.0_wp
      else if (x < width) then
         t  = x / width
         f  = x * t * (2.0_wp - t)
         df = t * (4.0_wp - 3.0_wp * t)
      else
         f = x
         df = 1.0_wp
      end if
   end subroutine smooth_max0

   !---~---
   !   The cubic smooth step from 0 to 1, 3x^2 - 2x^3 with x held to [0, 1], and its slope in x:
   ! flat at both ends, so a switch made through it has no corner for Newton to meet. The ground's
   ! evaporation tapers through it as its water runs out, and roots lose their contact with
   ! freezing soil.
   !---~---
   elemental subroutine smooth_step(x, f, df)
      real(wp), intent(in)  :: x
      real(wp), intent(out) :: f, df    ! [-] the step and its slope
      real(wp) :: u
      u  = min(1.0_wp, max(0.0_wp, x))
      f  = u * u * (3.0_wp - 2.0_wp * u)
      df = 6.0_wp * u * (1.0_wp - u)
   end subroutine smooth_step

   !---~---
   !   A one-way flux limited by the supply behind it, continuously: the demand d (> 0) the supply
   ! s could meet in a step, x = d / s, passes as s (1 - exp(-x)). It equals d for a small demand,
   ! stays below both d and s whatever the demand is, and goes to zero with the supply, so a
   ! store that supplies it cannot be drawn below empty. Returns the share of the demand that
   ! passes, ratio = (1 - exp(-x)) / x, and the limited flux's slope in the demand, exp(-x), so
   ! a balance linearized in the demand takes both (limited = ratio d at the demand, slope
   ! dratio). A demand of zero or less is not limited: ratio = dratio = 1.
   !---~---
   elemental subroutine supply_limit(demand, supply, ratio, dratio)
      real(wp), intent(in)  :: demand   ! [flux] what the flux would be without a limit
      real(wp), intent(in)  :: supply   ! [flux] the most the store can give over the step, as a rate
      real(wp), intent(out) :: ratio    ! [-] the share of the demand that passes
      real(wp), intent(out) :: dratio   ! [-] d (limited flux) / d demand
      real(wp) :: x, em
      if (demand <= 0.0_wp) then
         ratio  = 1.0_wp
         dratio = 1.0_wp
      else if (supply <= 0.0_wp) then
         ratio  = 0.0_wp
         dratio = 0.0_wp
      else
         x      = demand / supply
         if (x > lnexp_max) then
            ratio  = 1.0_wp / x         ! exp(-x) is below round-off of one
            dratio = safe_exp(-x)
         else if (x < 1.0e-4_wp) then
            ratio  = 1.0_wp - 0.5_wp * x * (1.0_wp - x / 3.0_wp)   ! the series; the quotient below is 0/0 at x = 0
            dratio = exp(-x)
         else if (x < 0.1_wp) then
            !--- exp_minus_one's series, where exp(-x) - 1 would cancel; exp(-x) is one plus it.
            em     = exp_minus_one(-x)
            ratio  = -em / x
            dratio = 1.0_wp + em
         else
            !--- One exponential for both: exp(-x) - 1 is what exp_minus_one takes here.
            dratio = exp(-x)
            ratio  = -(dratio - 1.0_wp) / x
         end if
      end if
   end subroutine supply_limit

   !--- Whether x, which should be zero, is round-off of the magnitudes it was made from (scale).
   elemental logical function within_roundoff(x, scale) result(ok)
      real(wp), intent(in) :: x, scale
      ok = abs(x) <= ROUNDOFF_EPSILONS * epsilon(1.0_wp) * abs(scale) + tiny(1.0_wp)
   end function within_roundoff

   !---~---
   !   Whether x is a finite number: ieee_is_finite's answer, read off x's exponent bits (all ones
   ! for a NaN and an infinity in IEEE double precision, the working precision) so the compiler
   ! tests a loop's numbers inline where ieee_is_finite is a library call for each one. No
   ! floating-point comparison is made, so a NaN raises no exception that a Debug build traps.
   !---~---
   elemental logical function is_finite(x) result(ok)
      real(wp), intent(in) :: x
      integer(lk), parameter :: EXPONENT_BITS = int(z'7FF0000000000000', lk)
      ok = iand(transfer(x, 0_lk), EXPONENT_BITS) /= EXPONENT_BITS
   end function is_finite

   !---~---
   !   Regula falsi's point on a bracket: where the line through its two ends crosses
   ! zero, or the midpoint when rounding puts that outside (a, b).
   !---~---
   elemental pure real(wp) function regula_falsi_point(br) result(c)
      type(root_bracket_t), intent(in) :: br
      c = (br%a * br%fb - br%b * br%fa) / (br%fb - br%fa)
      if (.not. (c > br%a .and. c < br%b)) c = 0.5_wp * (br%a + br%b)
   end function regula_falsi_point

   !---~---
   !   The bracket narrowed to the side of c, with fc the residual at c, by the Illinois
   ! rule: the end kept a second time in a row has its residual halved, which pulls the
   ! next point towards it so that end moves too.
   !---~---
   elemental pure subroutine illinois_narrow(br, c, fc)
      type(root_bracket_t), intent(inout) :: br
      real(wp),             intent(in)    :: c, fc
      if (br%fa * fc < 0.0_wp) then           ! the root is in (a, c): the left end is kept
         br%b  = c
         br%fb = fc
         if (br%kept == -1_ik) br%fa = 0.5_wp * br%fa
         br%kept = -1_ik
      else                                    ! the root is in (c, b): the right end is kept
         br%a  = c
         br%fa = fc
         if (br%kept == 1_ik) br%fb = 0.5_wp * br%fb
         br%kept = 1_ik
      end if
   end subroutine illinois_narrow

   !---~---
   !   newton_in_bracket -- the next point of a bracketed Newton solve (newton_bracket_t): the
   ! bracket narrowed by the sign of the residual f at x, then x moved to Newton's point x - f/df
   ! where that lies inside the bracket, else to the bracket's middle (bracket_middle). It has
   ! converged once the move is within tol, or f is zero, where x stays.
   !---~---
   elemental pure subroutine newton_in_bracket(s, x, f, df)
      type(newton_bracket_t), intent(inout) :: s
      real(wp),               intent(inout) :: x       ! the point evaluated in; the next point out
      real(wp),               intent(in)    :: f, df   ! the residual at x and its slope there
      real(wp) :: xn
      s%steps = s%steps + 1_ik
      if (f == 0.0_wp) then
         s%converged = .true.
         return
      end if
      if (f < 0.0_wp) then
         s%lo = max(s%lo, x)
      else
         s%hi = min(s%hi, x)
      end if
      xn = s%lo
      if (df > 0.0_wp) xn = x - f / df
      if (.not. (xn > s%lo .and. xn < s%hi)) xn = bracket_middle(s%lo, s%hi)
      s%converged = abs(xn - x) <= s%tol
      x = xn
   end subroutine newton_in_bracket

   !---~---
   !   The middle of a bracket [lo, hi]: geometric where both ends lie on one side of zero and
   ! four times apart or more, so a bracket that spans decades (a head, a saturation) is halved in
   ! decades; else arithmetic.
   !---~---
   elemental pure real(wp) function bracket_middle(lo, hi) result(x)
      real(wp), intent(in) :: lo, hi
      if (lo > 0.0_wp .and. hi > 4.0_wp * lo) then
         x = sqrt(lo * hi)
      else if (hi < 0.0_wp .and. lo < 4.0_wp * hi) then
         x = -sqrt(lo * hi)
      else
         x = 0.5_wp * (lo + hi)
      end if
   end function bracket_middle

   !---~---
   !   Armijo's test for a backtracking line search: true when the merit at a trial
   ! step of `step_share` of the Newton step has fallen to (1 - ARMIJO_C step_share)
   ! of the merit at the start.
   !---~---
   elemental pure logical function sufficient_decrease(merit_trial, merit, step_share) result(ok)
      real(wp), intent(in) :: merit_trial, merit, step_share
      ok = merit_trial <= (1.0_wp - ARMIJO_C * step_share) * merit
   end function sufficient_decrease

   !---~---
   !   The largest share of a Newton step dx that keeps x, a quantity that is zero at
   ! its boundary, from covering more than `share` of its way there (the
   ! fraction-to-the-boundary rule); a step away from the boundary is not limited.
   !---~---
   elemental pure real(wp) function fraction_to_boundary(x, dx, share) result(lam)
      real(wp), intent(in) :: x, dx, share
      if (dx < 0.0_wp) then
         lam = share * x / (-dx)
      else
         lam = huge(x)
      end if
   end function fraction_to_boundary

   !---~---
   !   The logistic 1 / (1 + exp(-z)), a smooth step from 0 to 1
   ! (docs/science/plant_phenology.md eq. (2)).
   !---~---
   elemental pure function logistic(z) result(f)
      real(wp), intent(in) :: z
      real(wp)             :: f
      f = 1.0_wp / (1.0_wp + safe_exp(-z))
   end function logistic

   !--- x clamped to [0, 1].
   elemental pure function clamp01(x) result(y)
      real(wp), intent(in) :: x
      real(wp)             :: y
      y = min(1.0_wp, max(0.0_wp, x))
   end function clamp01

   !---~---
   !   exp(x) - 1, without the cancellation that loses all of it as x goes to 0 (Fortran has no
   ! expm1). Below |x| = 0.1 it is the Taylor series to x**10, whose next term is under 3e-18
   ! of it; beyond, exp(x) - 1 loses at most one digit. A quantity that vanishes with a layer's
   ! depth, 1 - exp(-k L), is -exp_minus_one(-k L), exact to round-off however thin the layer.
   !---~---
   elemental pure function exp_minus_one(x) result(y)
      real(wp), intent(in) :: x
      real(wp)             :: y
      !--- 1/n! for n = 2..10, the series' coefficients, so it takes multiplications only.
      real(wp), parameter :: INV_FACTORIAL(2:10) = 1.0_wp / [2.0_wp, 6.0_wp, 24.0_wp, 120.0_wp, 720.0_wp,   &
                                                             5040.0_wp, 40320.0_wp, 362880.0_wp, 3628800.0_wp]
      integer(ik)          :: n
      if (abs(x) < 0.1_wp) then
         y = INV_FACTORIAL(10)
         do n = 9_ik, 2_ik, -1_ik
            y = INV_FACTORIAL(n) + x * y
         end do
         y = x * (1.0_wp + x * y)
      else
         y = exp(x) - 1.0_wp
      end if
   end function exp_minus_one

   !--- The real cube root of x, with the sign of x (x ** (1/3) is undefined for x < 0).
   elemental pure function cbrt(x) result(y)
      real(wp), intent(in) :: x
      real(wp)             :: y
      y = sign(abs(x) ** (1.0_wp / 3.0_wp), x)
   end function cbrt

   !--- x clamped to [lo, hi], with lo <= hi.
   elemental pure function clamp(x, lo, hi) result(y)
      real(wp), intent(in) :: x, lo, hi
      real(wp)             :: y
      y = min(hi, max(lo, x))
   end function clamp

   !--- The value a fraction w of the way from a to b: (1 - w) a + w b.
   elemental pure real(wp) function linear_interpolate(a, b, w) result(x)
      real(wp), intent(in) :: a, b, w
      x = (1.0_wp - w) * a + w * b
   end function linear_interpolate

   !---~---
   !   The sum of x(k) w(k) over k = 1..n, in that order: a weighted mean when the
   ! weights sum to one.
   !---~---
   pure function weighted_mean(x, w, n) result(xbar)
      real(wp),    intent(in) :: x(:), w(:)
      integer(ik), intent(in) :: n
      real(wp) :: xbar
      integer(ik) :: k
      xbar = 0.0_wp
      do k = 1_ik, n
         xbar = xbar + x(k) * w(k)
      end do
   end function weighted_mean

   !---~---
   !   True when an amount an operator only moves is unchanged to round-off: |after
   ! before| <= rtol * magnitude, plus the smallest difference the number format
   ! resolves. A NaN fails (docs/science/numerical_scheme.md §9).
   !---~---
   elemental pure logical function conserved(before, after, magnitude, rtol) result(ok)
      real(wp), intent(in) :: before, after   ! the amount before and after the operator
      real(wp), intent(in) :: magnitude       ! sum of the absolute values of its terms
      real(wp), intent(in) :: rtol            ! relative tolerance
      ok = .not. (ieee_is_nan(before) .or. ieee_is_nan(after) .or. ieee_is_nan(magnitude))
      if (ok) ok = abs(after - before) <= rtol * magnitude + tiny(magnitude) / epsilon(magnitude)
   end function conserved

   !---~---
   !   The weighted mean of two values, written so it stays between them for any
   ! weights however small; with no weight at all it keeps a. There is no size
   ! threshold: a leafless cohort's tiny leaf carbon still weighs its traits in a
   ! fusion.
   !---~---
   elemental pure real(wp) function pair_mean(a, wa, b, wb) result(m)
      real(wp), intent(in) :: a, wa   ! the first value and its weight (>= 0)
      real(wp), intent(in) :: b, wb   ! the second value and its weight (>= 0)
      if (wa + wb > 0.0_wp) then
         m = a + (b - a) * (wb / (wa + wb))
      else
         m = a
      end if
   end function pair_mean

end module ed_numerics
