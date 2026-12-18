! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_float_mode -- how the model's floating-point arithmetic treats a number too small to
! represent at full precision.
!
!   A number below the smallest normal real is either kept, with fewer and fewer digits (gradual
! underflow), or turned into zero (abrupt underflow). The two are the machine's default and
! the Intel compiler's start-up default for an executable, and which one a run gets used to
! depend on how it was started: a Python process loading the library computes with gradual
! underflow, the executable built by ifx with abrupt. A vanishing number then divided into
! another made a result in one and a NaN in the other. The model therefore sets the mode itself,
! where every run enters: a number too small to matter is zero, on every compiler and through
! every entry point.
!
!   The mode belongs to a thread, so each thread that computes sets it: use_abrupt_underflow is
! cheap enough to call at the start of each unit of parallel work. A caller that is not the model
! (the Python interpreter) gets its own mode back with leave_model_float_mode.
!---~---
module ed_float_mode
   use ed_kinds, only : wp
   use, intrinsic :: ieee_arithmetic, only : ieee_status_type, ieee_get_status, ieee_set_status, &
                                             ieee_set_underflow_mode, ieee_support_underflow_control
   implicit none
   private

   public :: float_mode_t, use_abrupt_underflow, enter_model_float_mode, leave_model_float_mode

   !--- The caller's floating-point state, kept to hand back.
   type :: float_mode_t
      type(ieee_status_type) :: status
   end type float_mode_t

contains

   !---~---
   !   Make a number too small for full precision zero, on this thread. A compiler or machine that
   ! cannot control it keeps its own mode, and the model still builds and runs.
   !---~---
   subroutine use_abrupt_underflow()
      if (ieee_support_underflow_control(1.0_wp)) call ieee_set_underflow_mode(.false.)
   end subroutine use_abrupt_underflow

   !--- Remember the caller's mode, then set the model's.
   subroutine enter_model_float_mode(saved)
      type(float_mode_t), intent(out) :: saved
      call ieee_get_status(saved%status)
      call use_abrupt_underflow()
   end subroutine enter_model_float_mode

   !--- Give the caller its mode back.
   subroutine leave_model_float_mode(saved)
      type(float_mode_t), intent(in) :: saved
      call ieee_set_status(saved%status)
   end subroutine leave_model_float_mode

end module ed_float_mode
