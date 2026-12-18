! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_config_inert -- the keys a run reads and gives nothing to do, for the start-up log.
!
!   Every key the reference configs list is required (or read at its default) in every run, even
! when a chosen option never uses it: the deactivation keys of the peaked temperature response
! under "arrhenius", the Katul stomatal keys under the Medlyn law, the recruitment settings with
! recruitment off. They are kept, so one file serves every option; this module names them, for the
! configuration in force, so a reader does not tune a key that changes nothing.
!
!   INERT_KEYS is the one list: a switch (a key of the main file), the value that makes keys
! inert, and the keys it makes inert. An entry holds only keys whose code is behind the switch:
! nothing outside that branch reads them, and the run's results do not depend on them. A pair that
! is not that clear is left out. A key can sit under more than one switch. The list is a message,
! not a check: no key is refused or becomes optional, and results never depend on it.
!---~---
module ed_config_inert
   use ed_kinds, only : ik
   use ed_toml,  only : toml_table_t
   implicit none
   private

   public :: inert_pair_t, INERT_KEYS, inert_key_notes, INERT_NOTE_LEN

   integer, parameter :: INERT_NOTE_LEN = 320   ! the longest note, one switch's line

   type :: inert_pair_t
      character(len=40)  :: switch   ! a key of the main file, as "section.key"
      character(len=16)  :: value    ! the switch's value that leaves `keys` unused, without quotes
      character(len=200) :: keys     ! the keys it leaves unused, as "section.key", separated by ", "
   end type inert_pair_t

   type(inert_pair_t), parameter :: INERT_KEYS(11) = [                                                       &
      !--- Leaf physiology: the deactivation terms belong to the peaked response alone.
      inert_pair_t('leaf_physiology.temp_response_form', 'arrhenius',                                       &
                   'leaf_physiology.hd_vcmax, leaf_physiology.hd_jmax, leaf_physiology.hd_rd, '//          &
                   'leaf_physiology.ds_vcmax, leaf_physiology.ds_jmax, leaf_physiology.ds_rd'),            &
      !--- Stomatal laws: Katul's optimum has its own water cost; the explicit laws do not read it.
      inert_pair_t('leaf_physiology.stomatal_model', 'katul', 'pft.stomatal_g1, pft.stomatal_d0'),          &
      inert_pair_t('leaf_physiology.stomatal_model', 'medlyn',                                              &
                   'pft.stomatal_d0, pft.katul_lambda25, pft.wstress_lambda_exp'),                         &
      inert_pair_t('leaf_physiology.stomatal_model', 'leuning', 'pft.katul_lambda25, pft.wstress_lambda_exp'), &
      !--- The smoothing curvatures belong to the quadratic co-limitation; "min" has none.
      inert_pair_t('leaf_physiology.colimitation', 'min',                                                   &
                   'pft.theta_cj_c3, pft.theta_ip_c3, pft.theta_cj_c4, pft.theta_ic_c4'),                  &
      !--- Demography: an operator's settings are read only where its switch calls the operator.
      inert_pair_t('demography.demography_on', 'false',                                                     &
                   'demography.recruitment_on, demography.patch_disturbance_on, '//                        &
                   'demography.min_recruit_size, demography.patch_disturbance_rate, '//                    &
                   'demography.disturbance_survive_height'),                                               &
      inert_pair_t('demography.recruitment_on', 'false', 'demography.min_recruit_size'),                    &
      inert_pair_t('demography.patch_disturbance_on', 'false',                                              &
                   'demography.patch_disturbance_rate, demography.disturbance_survive_height'),            &
      inert_pair_t('demography.cohort_fusion_on', 'false',                                                  &
                   'demography.max_cohort, demography.cohort_size_tol_min, demography.cohort_size_tol_max'), &
      inert_pair_t('demography.cohort_fission_on', 'false', 'demography.split_eps'),                        &
      inert_pair_t('demography.patch_fusion_on', 'false',                                                   &
                   'demography.max_patch, demography.n_patch_fusion_iter, demography.patch_light_tol, '//  &
                   'demography.patch_light_tol_max, demography.patch_light_maxdev_factor, '//              &
                   'demography.n_height_layers')]

contains

   !---~---
   !   The notes for the main file `tm`: one line per entry of INERT_KEYS whose switch the file
   ! sets to the entry's value, "<switch> = <value>: <keys>". `notes` has no element when none
   ! applies. The table's raw text is read, not a getter, so no parameter record is touched.
   !---~---
   subroutine inert_key_notes(tm, notes)
      type(toml_table_t),                          intent(in)  :: tm
      character(len=INERT_NOTE_LEN), allocatable,  intent(out) :: notes(:)
      character(len=INERT_NOTE_LEN) :: line(size(INERT_KEYS))
      integer :: i, n
      n = 0
      do i = 1, size(INERT_KEYS)
         if (raw_value(tm, trim(INERT_KEYS(i)%switch)) /= trim(INERT_KEYS(i)%value)) cycle
         n = n + 1
         line(n) = trim(INERT_KEYS(i)%switch)//' = '//trim(INERT_KEYS(i)%value)//': '//trim(INERT_KEYS(i)%keys)
      end do
      allocate(notes(n))
      notes = line(1:n)
   end subroutine inert_key_notes

   !--- A key's value as written, without its quotes; blank where the file does not set it.
   function raw_value(tm, key) result(v)
      type(toml_table_t), intent(in) :: tm
      character(len=*),   intent(in) :: key
      character(len=16) :: v
      integer(ik) :: i
      integer     :: close_quote
      v = ''
      do i = 1_ik, tm%n
         if (trim(tm%key(i)) /= key) cycle
         v = adjustl(tm%val(i))
         if (v(1:1) == '"') v = v(2:)
         close_quote = index(v, '"')
         if (close_quote > 0) v(close_quote:) = ''
         return
      end do
   end function raw_value

end module ed_config_inert
