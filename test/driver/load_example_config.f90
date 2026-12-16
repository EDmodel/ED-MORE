! SPDX-License-Identifier: Apache-2.0
!---~---
!   load_example_config -- reads one model configuration as edmore does, and stops there.
!
!   The argument is the config's path, relative to the directory the program runs in (the
! directory the example runs edmore from). load_ed_config parses the main file, refuses an
! unknown, moved or inapplicable key and a value out of range, and parses the PFT file the
! config names; build_output_registry applies the config's io_config. No forcing, census or
! state file is opened. A refusal stops the program with the reader's own message.
!---~---
program load_example_config
   use ed_config,          only : ed_config_t
   use ed_config_io,       only : load_ed_config
   use ed_output_types,    only : output_registry_t
   use ed_output_registry, only : build_output_registry
   implicit none

   character(len=512)      :: path
   type(ed_config_t)       :: cfg
   type(output_registry_t) :: reg

   call get_command_argument(1, path)
   if (len_trim(path) == 0) error stop 'load_example_config: pass the config path'
   call load_ed_config(trim(path), cfg)
   call build_output_registry(reg, cfg)
   if (cfg%pft%n < 1) error stop 'load_example_config: the config carries no PFT'
   write(*,'(2a)') ' loaded: ', trim(path)
end program load_example_config
