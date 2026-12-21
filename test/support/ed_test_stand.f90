! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_test_stand -- the smallest stand the slow-loop tests start from: one patch holding one
! cohort of a given PFT, density and diameter, set up as a run sets one up.
!---~---
module ed_test_stand
   use ed_kinds,              only : wp, ik
   use ed_config,             only : ed_config_t
   use ed_polygon_state_vars, only : polygon_t
   use ed_init_bare_ground,   only : init_bare_ground, add_cohort, finalize_init
   implicit none
   private

   public :: one_stand

contains

   !--- A bare polygon of one patch with one cohort (PFT ipft, nplant per m2, diameter), its map and order built.
   subroutine one_stand(poly, cfg, ipft, nplant, diameter)
      type(polygon_t),   intent(out) :: poly
      type(ed_config_t), intent(in)  :: cfg
      integer(ik),       intent(in)  :: ipft
      real(wp),          intent(in)  :: nplant, diameter
      call init_bare_ground(poly, cfg, 1_ik)
      call add_cohort(poly, cfg, 1_ik, ipft, nplant, diameter)
      call finalize_init(poly)
   end subroutine one_stand

end module ed_test_stand
