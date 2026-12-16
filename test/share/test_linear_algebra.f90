! SPDX-License-Identifier: Apache-2.0
!---~---
!   test_linear_algebra -- ed_linear_algebra: the arrowhead solve (arrowhead_factor, arrowhead_solve)
! equals dense elimination on a random arrowhead system, and factoring leaves the blocks as they were.
!---~---
program test_linear_algebra
   use ed_test_assert, only : check_true, test_report
   use, intrinsic :: iso_fortran_env, only : int64
   use ed_kinds, only : wp, ik
   use ed_linear_algebra, only : arrowhead_system_t, arrowhead_allocate, arrowhead_factor, &
                                 arrowhead_solve
   implicit none

   call test_arrowhead_solve()
   call test_report('test_linear_algebra')

contains

   subroutine test_arrowhead_solve()
      type(arrowhead_system_t) :: s
      integer(ik), parameter :: NC = 7, NG = 5, MG = 2, NT = NC + NG*MG
      real(wp) :: full(NT, NT), rhs(NT), x_ref(NT), r_c(NC), r_g(MG, NG), x_c(NC), x_g(MG, NG), v
      real(wp) :: add_c(NC), add_g(MG, NG), a_kept(NC, NC)
      integer(ik) :: i, j, g, l, seed
      logical :: ok
      call arrowhead_allocate(s, NC, NG, MG)
      seed = 12345_ik
      full = 0.0_wp
      do j = 1_ik, NC
         do i = 1_ik, NC
            v = pseudo(seed)
            s%a(i, j) = v
            full(i, j) = v
         end do
         s%a(j, j) = s%a(j, j) + 8.0_wp
         full(j, j) = full(j, j) + 8.0_wp
      end do
      do g = 1_ik, NG
         do i = 1_ik, NC            ! each group meets the core through its first unknown
            v = pseudo(seed)
            s%b(i, g) = v
            full(i, NC + (g-1)*MG + 1) = v
            v = pseudo(seed)
            s%c(i, g) = v
            full(NC + (g-1)*MG + 1, i) = v
         end do
         do l = 1_ik, MG
            do j = 1_ik, MG
               v = pseudo(seed) + merge(5.0_wp, 0.0_wp, j == l)
               s%d(l, j, g) = v
               full(NC + (g-1)*MG + l, NC + (g-1)*MG + j) = v
            end do
         end do
      end do
      !--- Additions to the blocks' diagonals, as a Newton matrix's storage terms are added.
      do i = 1_ik, NC
         add_c(i) = 1.5_wp + 0.1_wp * real(i, wp)
         full(i, i) = full(i, i) + add_c(i)
      end do
      do g = 1_ik, NG
         do l = 1_ik, MG
            add_g(l, g) = 0.7_wp
            full(NC + (g-1)*MG + l, NC + (g-1)*MG + l) = full(NC + (g-1)*MG + l, NC + (g-1)*MG + l) + 0.7_wp
         end do
      end do
      do i = 1_ik, NT
         rhs(i) = pseudo(seed)
      end do
      r_c = rhs(1:NC)
      r_g = reshape(rhs(NC+1:NT), [MG, NG])
      call dense_solve(full, rhs, x_ref, NT)
      a_kept = s%a
      call arrowhead_factor(s, add_c, add_g, ok)
      call check_true('arrowhead solve: factorisation succeeds', ok)
      call check_true('arrowhead solve: factoring leaves the blocks as they were', all(s%a == a_kept))
      call arrowhead_solve(s, r_c, r_g, x_c, x_g)
      call check_true('arrowhead solve: equals dense elimination',                                             &
                      maxval(abs([x_c, reshape(x_g, [NG*MG])] - x_ref)) < 1.0e-12_wp * maxval(abs(x_ref)))
   end subroutine test_arrowhead_solve

   !--- A linear congruential generator, in 64-bit arithmetic so the product cannot overflow.
   real(wp) function pseudo(seed)
      integer(ik), intent(inout) :: seed
      integer(int64) :: s
      s = mod(1103515245_int64 * int(seed, int64) + 12345_int64, 2147483648_int64)
      seed = int(s, ik)
      pseudo = real(s, wp) / 2147483648.0_wp - 0.5_wp
   end function pseudo

   subroutine dense_solve(a_in, b, x, n)
      integer(ik), intent(in)  :: n
      real(wp),    intent(in)  :: a_in(n, n), b(n)
      real(wp),    intent(out) :: x(n)
      real(wp) :: a(n, n+1), row(n+1), f
      integer(ik) :: i, j, p
      a(:, 1:n) = a_in
      a(:, n+1) = b
      do j = 1_ik, n
         p = j
         do i = j + 1_ik, n
            if (abs(a(i, j)) > abs(a(p, j))) p = i
         end do
         row = a(j, :)
         a(j, :) = a(p, :)
         a(p, :) = row
         do i = j + 1_ik, n
            f = a(i, j) / a(j, j)
            a(i, :) = a(i, :) - f * a(j, :)
         end do
      end do
      do i = n, 1_ik, -1_ik
         x(i) = (a(i, n+1) - sum(a(i, i+1:n) * x(i+1:n))) / a(i, i)
      end do
   end subroutine dense_solve
end program test_linear_algebra
