! SPDX-License-Identifier: Apache-2.0
!---~---
!   test_float_mode -- the model's floating-point mode (ed_float_mode).
!   1. use_abrupt_underflow makes a product that would be a denormal number exactly zero, where
!      gradual underflow keeps it, on the main thread.
!   2. The same on every thread of an OpenMP parallel region, as the model's parallel loops set it
!      at the start of each unit of work.
!   3. A caller that is not the model gets its own mode back from leave_model_float_mode, whether
!      it was gradual or abrupt.
!---~---
program test_float_mode
   use ed_test_assert, only : check_true, check_int, test_report
   use ed_kinds,       only : wp, ik
   use ed_float_mode,  only : float_mode_t, use_abrupt_underflow, enter_model_float_mode, leave_model_float_mode
   use, intrinsic :: ieee_arithmetic, only : ieee_set_underflow_mode, ieee_get_underflow_mode,       &
                                             ieee_support_underflow_control
   !$ use omp_lib, only : omp_get_num_threads, omp_get_thread_num
   implicit none

   !--- Volatile, so no compiler folds the products below at compile time (a folded one is exact).
   real(wp), volatile :: half = 0.5_wp

   if (.not. ieee_support_underflow_control(1.0_wp)) then
      print '(a)', 'test_float_mode: this compiler and machine cannot control underflow; nothing to test'
      call test_report('test_float_mode')
      stop
   end if

   call test_main_thread()
   call test_threads()
   call test_caller_mode_restored()
   call test_report('test_float_mode')

contains

   !--- The smallest normal number halved: a denormal under gradual underflow, zero under abrupt.
   function halved_smallest() result(x)
      real(wp) :: x
      x = tiny(1.0_wp) * half
   end function halved_smallest

   subroutine test_main_thread()
      call ieee_set_underflow_mode(.true.)
      call check_true('gradual underflow keeps the number (the test can see a difference)', halved_smallest() /= 0.0_wp)
      call use_abrupt_underflow()
      call check_true('abrupt underflow makes it zero', halved_smallest() == 0.0_wp)
   end subroutine test_main_thread

   subroutine test_threads()
      integer(ik) :: n_zero, n_seen
      n_zero = 0_ik
      n_seen = 0_ik
      !$omp parallel num_threads(4) default(shared)
      !--- A thread begins in whatever mode its runtime gave it; the model sets its own at each unit of work.
      call ieee_set_underflow_mode(.true.)
      call use_abrupt_underflow()
      !$omp critical
      n_seen = n_seen + 1_ik
      if (halved_smallest() == 0.0_wp) n_zero = n_zero + 1_ik
      !$omp end critical
      !$omp end parallel
      call check_true('at least one thread ran', n_seen >= 1_ik)
      call check_int('every thread of the region computes with abrupt underflow', n_zero, n_seen)
   end subroutine test_threads

   subroutine test_caller_mode_restored()
      type(float_mode_t) :: saved
      logical :: gradual
      call ieee_set_underflow_mode(.true.)
      call enter_model_float_mode(saved)
      call check_true('inside the model the arithmetic is abrupt', halved_smallest() == 0.0_wp)
      call leave_model_float_mode(saved)
      call ieee_get_underflow_mode(gradual)
      call check_true('a gradual caller gets gradual underflow back', gradual)
      call check_true('and its denormal numbers with it', halved_smallest() /= 0.0_wp)
      call ieee_set_underflow_mode(.false.)
      call enter_model_float_mode(saved)
      call leave_model_float_mode(saved)
      call ieee_get_underflow_mode(gradual)
      call check_true('an abrupt caller keeps abrupt underflow', .not. gradual)
   end subroutine test_caller_mode_restored

end program test_float_mode
