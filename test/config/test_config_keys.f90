! SPDX-License-Identifier: Apache-2.0
!---~---
!   test_config_keys -- a config may hold only the keys its reference lists, and only the
! keys its settings use.
!
!   check_config_keys reports an unknown key with the listed key it most likely meant: a
! misspelling, or a key that moved section; a key whose block was replaced, the [snow] block's,
! with the key that holds it now. A key
! the reference lists only commented out, at its default, is a listed key. check_key_use
! reports a listed key the loaded settings give nothing to do. A block is present by any of
! its keys, and its name matches a whole segment, not a prefix: an optional block gated on
! one chosen key is skipped in silence when it is written without that key. The list of keys a
! switch leaves unused (ed_config_inert) names only keys the references list, and a config that
! sets a switch gets its line.
!---~---
program test_config_keys
   use ed_kinds,            only : ik
   use ed_toml,             only : toml_table_t, toml_parse_file, toml_has_section
   use ed_config,           only : ed_config_t
   use ed_forcing_params,   only : MET_BACKEND_ERA5LAND
   use ed_config_inert,     only : INERT_KEYS, INERT_NOTE_LEN, inert_key_notes
   use ed_config_check,     only : key_report_t, check_config_keys, check_key_use, nearest_key,     &
                                   MAIN_KEYS, PFT_KEYS
   use ed_test_support,     only : banner, check, build_test_config
   implicit none
   type(toml_table_t)  :: t, tp
   type(key_report_t)  :: report
   type(ed_config_t)   :: cfg
   logical :: ok
   integer :: u, i, j, k
   character(len=INERT_NOTE_LEN), allocatable :: notes(:)

   call banner('config_keys')

   !--- The suggestion: the same name in another section first, then the closest spelling.
   call check(nearest_key('state.cohort_max', MAIN_KEYS) == 'output.cohort_max',                    &
              'a key that moved section is matched by its name')
   call check(nearest_key('forcing.timestpe', MAIN_KEYS) == 'forcing.timestep',                    &
              'a misspelt key is matched by its spelling')
   call check(len_trim(nearest_key('zzzz.qqqq', MAIN_KEYS)) == 0,                                   &
              'nothing close gives no suggestion')

   !--- A config with one key of each kind.
   open(newunit=u, file='test_config_keys.toml', status='replace', action='write')
   write(u,'(a)') '[run]'
   write(u,'(a)') 'dt_slow   = "1d"'                ! set in the reference
   write(u,'(a)') 'n_threads = 4'                   ! listed there commented out, at its default
   write(u,'(a)') '[forcing]'
   write(u,'(a)') 'timestpe  = "3600s"'             ! misspelt
   write(u,'(a)') '[init]'
   write(u,'(a)') 'cohort_max = 2048'               ! an [output] key, in another table
   write(u,'(a)') '[output]'
   write(u,'(a)') 'strict_caps = true'              ! not a key
   write(u,'(a)') '[snow]'
   write(u,'(a)') 'k_snow = 0.2'                    ! a key the loader maps to another
   close(u)
   call toml_parse_file('test_config_keys.toml', t, ok)
   call check(ok, 'the test config parses')
   call check_config_keys(t, MAIN_KEYS, report)
   call check(report%n == 4_ik, 'four keys are reported, and the two listed ones are not')
   call check(index(report%line(1), 'forcing.timestpe') > 0 .and.                                  &
              index(report%line(1), 'did you mean forcing.timestep?') > 0, 'the misspelling is named')
   call check(index(report%line(2), 'did you mean output.cohort_max?') > 0, 'the moved key is named')
   call check(index(report%line(3), 'output.strict_caps') > 0 .and.                                &
              index(report%line(3), 'is not a key ED-MORE reads') > 0, 'an unknown key is named')
   call check(index(report%line(4), 'snow.k_snow') > 0 .and.                                       &
              index(report%line(4), 'it is now ground_surface_layer.water.conductivity_coeffs') > 0,       &
              'a key that moved block is named with the key that holds it now')

   !--- The PFT file is checked against its own list: a main-file key is unknown there.
   report = key_report_t()
   call check_config_keys(t, PFT_KEYS, report)
   call check(report%n == 6_ik, 'every main-file key is unknown to the PFT reference')

   !---~---
   !   A listed key the settings give nothing to do: the forcing file's name with the archive,
   ! and a [region] block in a site run.
   !---~---
   open(newunit=u, file='test_config_keys.toml', status='replace', action='write')
   write(u,'(a)') '[forcing]'
   write(u,'(a)') 'path = "met.nc"'
   write(u,'(a)') '[region]'
   write(u,'(a)') 'land_fraction_min = 0.5'
   close(u)
   call toml_parse_file('test_config_keys.toml', t, ok)
   open(newunit=u, file='test_config_keys_pft.toml', status='replace', action='write')
   write(u,'(a)') '[pft]'
   close(u)
   call toml_parse_file('test_config_keys_pft.toml', tp, ok)
   cfg = build_test_config()
   cfg%forcing%forcing_on = .true.
   cfg%forcing%format    = MET_BACKEND_ERA5LAND
   report = key_report_t()
   call check_key_use(t, tp, cfg, report)
   call check(report%n == 2_ik, 'both inapplicable keys are reported')
   call check(index(report%line(1), '[region]') > 0 .and. index(report%line(1), 'mode = "region"') > 0, &
              'a [region] block in a site run is named')
   call check(index(report%line(2), 'forcing.path') > 0 .and. index(report%line(2), 'ED_ERA5land') > 0, &
              'the file key under the archive is named')

   !--- A block is present by any of its keys, on a whole segment of its name.
   call check(toml_has_section(t, 'region'), 'a block is present by any key it holds')
   call check(.not. toml_has_section(t, 'reg'), 'a block name matches a whole segment, not a prefix')
   call check(.not. toml_has_section(t, 'run'), 'an absent block is not present')

   !---~---
   !   The keys a switch leaves unused: each is a key of the references (the switch of the main
   ! file's), so a renamed key breaks this list at once.
   !---~---
   do i = 1, size(INERT_KEYS)
      call check(any(MAIN_KEYS == trim(INERT_KEYS(i)%switch)), 'the switch '//trim(INERT_KEYS(i)%switch)//' is a main key')
      j = 1
      do while (j <= len_trim(INERT_KEYS(i)%keys))
         k = index(INERT_KEYS(i)%keys(j:), ',')
         k = merge(j + k - 2, len_trim(INERT_KEYS(i)%keys), k > 0)
         call check(any(MAIN_KEYS == INERT_KEYS(i)%keys(j:k)) .or. any(PFT_KEYS == INERT_KEYS(i)%keys(j:k)), &
                    'the inert key '//INERT_KEYS(i)%keys(j:k)//' is a listed key')
         j = k + 3
      end do
   end do

   !--- A config that sets three of the switches gets one line each, and the others none.
   open(newunit=u, file='test_config_keys.toml', status='replace', action='write')
   write(u,'(a)') '[leaf_physiology]'
   write(u,'(a)') 'temp_response_form = "arrhenius"'
   write(u,'(a)') 'stomatal_model = "medlyn"   # the same value under another entry'
   write(u,'(a)') 'colimitation = "quadratic"'
   write(u,'(a)') '[demography]'
   write(u,'(a)') 'recruitment_on = false'
   write(u,'(a)') 'patch_fusion_on = true'
   close(u)
   call toml_parse_file('test_config_keys.toml', t, ok)
   call inert_key_notes(t, notes)
   call check(size(notes) == 3, 'three switches leave keys unused')
   call check(index(notes(1), 'leaf_physiology.temp_response_form = arrhenius: leaf_physiology.hd_vcmax') == 1, &
              'the temperature response names the deactivation keys')
   call check(index(notes(2), 'leaf_physiology.stomatal_model = medlyn: pft.stomatal_d0') == 1,        &
              'the stomatal law names its unused keys')
   call check(index(notes(3), 'demography.recruitment_on = false: demography.min_recruit_size') == 1,   &
              'an operator switched off names its settings')
   open(newunit=u, file='test_config_keys.toml', status='replace', action='write')
   write(u,'(a)') '[leaf_physiology]'
   write(u,'(a)') 'temp_response_form = "peaked"'
   close(u)
   call toml_parse_file('test_config_keys.toml', t, ok)
   call inert_key_notes(t, notes)
   call check(size(notes) == 0, 'no switch at a value that leaves keys unused gives no line')

   open(newunit=u, file='test_config_keys.toml', status='old')
   close(u, status='delete')
   open(newunit=u, file='test_config_keys_pft.toml', status='old')
   close(u, status='delete')
   write(*,'(a)') 'test_config_keys: ALL PASSED'
end program test_config_keys
