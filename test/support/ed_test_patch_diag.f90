! SPDX-License-Identifier: Apache-2.0
!---~---
!   The per-patch diagnostic block as the slow-loop tests read it: armed the way a real run
! does, and a row summed over the site.
!---~---
module ed_test_patch_diag
   use ed_kinds,              only : wp, ik
   use ed_constants,          only : yr_sec
   use ed_config,             only : ed_config_t
   use ed_polygon_state_vars, only : polygon_t
   use ed_diag_vars,          only : alloc_patch_diag, patch_diag_value
   implicit none
   private

   public :: arm_patch_diag, site_amount

contains

   !---~---
   !   Arm the per-patch diagnostic block the way a real run does, minus the registry: active,
   ! sized, `n` set to the patch count, and carrying the weight ONE SLOW STEP of fast
   ! sub-steps accumulates. The weight is what patch_diag_value divides out, so a fixture
   ! that leaves it at zero reads every slot as 0 and passes nothing.
   !---~---
   subroutine arm_patch_diag(poly, cfg)
      type(polygon_t),     intent(inout) :: poly
      type(ed_config_t), intent(in)      :: cfg
      call alloc_patch_diag(poly%patch%diag, poly%patch%n + 2_ik, .true.)
      poly%patch%diag%n = poly%patch%n
      poly%patch%diag%w(1:poly%patch%diag%cap) = cfg%dt_slow
   end subroutine arm_patch_diag

   !---~---
   !   Site total of a patch diagnostic: Sum(area * value), the aggregation the output layer
   ! performs, times the elapsed years to turn the declared [kgC/m2/yr] rate back into the
   ! amount that flowed.
   !---~---
   real(wp) function site_amount(poly, cfg, slot) result(a)
      type(polygon_t),   intent(in) :: poly
      type(ed_config_t), intent(in) :: cfg
      integer(ik),       intent(in) :: slot
      real(wp)    :: x(16)
      integer(ik) :: n, p
      call patch_diag_value(poly%patch%diag, slot, x, n, 0.0_wp)
      a = 0.0_wp
      do p = 1_ik, n
         a = a + poly%patch%area(p) * x(p)
      end do
      a = a * (cfg%dt_slow / yr_sec)
   end function site_amount

end module ed_test_patch_diag
