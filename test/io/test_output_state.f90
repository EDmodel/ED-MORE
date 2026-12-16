! SPDX-License-Identifier: Apache-2.0
!---~---
!   test_output_state -- the diagnostic output's running state in the state file
! (ed_output_state; docs/science/diagnostics.md §4, Restarting):
!   1. the buffers of a run with a period open on two tiers, a period closed and queued on
!      two, the month's cohort order and the fast steps counted, are written to a state file and
!      read into the buffers of an identical run: every sum, weight, count, slot, queued record
!      and clock comes back bit for bit, and so does the time origin;
!   2. a run whose daily tier differs by a variable restores the tiers that match, drops the
!      daily tier's open period and queued records, and says so;
!   3. a state file written for a run's last step holds the time origin and no period;
!   4. a tier with nothing open and nothing queued stores nothing.
!---~---
program test_output_state
   use iso_c_binding,         only : c_int
   use ed_kinds,              only : wp, ik
   use ed_constants,          only : n_soil_layer_max
   use ed_config,             only : ed_config_t
   use ed_time,               only : ed_time_t, time_eq
   use ed_output_params,      only : FC_DAY, FC_MONTH, FC_YEAR, FC_ALL, SYNC_FLUSH, FREQ_NONE, FREQ_FAST, FREQ_DAILY,   &
                                     FREQ_MONTHLY, TIER_FAST, TIER_DAILY, TIER_MONTHLY
   use ed_output_types,       only : output_files_t, output_buffers_t, slab_col, slab_var, record_length,                &
                                     DIM_SCALAR, DIM_COHORT, DIM_PATCH
   use ed_output_setup,       only : alloc_output_set
   use ed_output_registry,    only : selection_t, OVR_FALSE, OVR_MASK
   use ed_output_integrate,   only : integrate_scalar, integrate_slab, close_tier
   use ed_output_state,       only : output_state_write, output_state_read
   use ed_netcdf_c,           only : nc_check, nc_close, nc_create_f, nc_enddef, nc_open_f, nc_inq_varid_f,             &
                                     NC_CLOBBER, NC_NETCDF4, NC_NOERR, NC_NOWRITE
   use ed_netcdf_write,       only : define_polygon_axis, write_polygon_axis
   use ed_test_assert,        only : check, banner
   implicit none

   character(len=*), parameter :: FILE_A = './test_os_a.nc'
   character(len=*), parameter :: FILE_T = './test_os_t.nc'
   character(len=*), parameter :: FILE_E = './test_os_e.nc'
   real(wp),    parameter :: DT = 86400.0_wp

   type(ed_config_t)      :: cfg
   type(output_files_t)   :: files, back, other
   type(output_buffers_t) :: bufs(1), read_bufs(1), other_bufs(1)
   type(ed_time_t)        :: origin, start

   call banner('output_state')
   call execute_command_line('rm -f test_os_*.nc')
   cfg = build_cfg()
   origin = ed_time_t(year=2001_ik, month=6_ik, day=1_ik)
   start = ed_time_t(year=2001_ik, month=7_ik, day=17_ik)

   call set_up(files, bufs(1), extra=.false.)
   files%t_ref = origin
   call fill(files, bufs(1))

   call test_round_trip()
   call test_other_layout()
   call test_last_step()
   call test_nothing_open()
   write(*,'(a)') ' test_output_state: ok'

contains

   function build_cfg() result(c)
      type(ed_config_t) :: c
      c%output%enabled    = .true.
      c%output%dir        = '.'
      c%output%prefix     = 'test_os'
      c%output%cohort_max = 16_ik
      c%output%patch_max  = 4_ik
      c%output%sync_every = SYNC_FLUSH
      c%output%freq_on    = [.true., .true., .true., .true.]
      c%output%file_chunk = [FC_DAY, FC_MONTH, FC_YEAR, FC_ALL]
      c%start_time = ed_time_t(year=2000_ik, month=1_ik, day=1_ik)
   end function build_cfg

   !--- A file set and one polygon's buffers: a polygon, a cohort, a patch and a soil variable on D and M, one on F.
   subroutine set_up(f, b, extra)
      type(output_files_t),   intent(out) :: f
      type(output_buffers_t), intent(out) :: b
      logical,                intent(in)  :: extra     ! one more daily variable
      type(selection_t) :: sel(6)
      integer(ik)       :: n
      sel(1) = selection_t('*', OVR_FALSE, FREQ_NONE)
      sel(2) = selection_t('mean_gpp_py', OVR_MASK, ior(FREQ_FAST, ior(FREQ_DAILY, FREQ_MONTHLY)))
      sel(3) = selection_t('mean_agb_co', OVR_MASK, ior(FREQ_DAILY, FREQ_MONTHLY))
      sel(4) = selection_t('mean_gpp_pa', OVR_MASK, ior(FREQ_DAILY, FREQ_MONTHLY))
      sel(5) = selection_t('mean_soil_temp_layer_si', OVR_MASK, ior(FREQ_DAILY, FREQ_MONTHLY))
      n = 5_ik
      if (extra) then
         n = 6_ik
         sel(6) = selection_t('mean_le_py', OVR_MASK, FREQ_DAILY)
      end if
      call alloc_output_set(f, b, cfg, sel(1:n))
      f%t_ref = cfg%start_time
   end subroutine set_up

   !---~---
   !   A run on 17 July: the monthly period open since 1 July and the annual since 1 June (both
   ! folded 16 daily steps' worth), the daily tier with 16 closed and one open, the sub-daily tier
   ! with two closed and none open, and the month's cohort order.
   !---~---
   subroutine fill(f, b)
      type(output_files_t),   intent(in)    :: f
      type(output_buffers_t), intent(inout) :: b
      integer(ik) :: step, t
      b%n_month = 3_ik
      b%month_id(1:3) = [41_ik, 17_ik, 23_ik]
      b%fast_step_total = 37_ik
      b%end_id(1:3) = b%month_id(1:3)
      b%n_end = 3_ik
      do step = 1_ik, 3_ik
         do t = TIER_DAILY, TIER_MONTHLY
            call fold(f, b, t, real(step, wp))
            if (.not. b%has_data(t)) b%t_open(t) = ed_time_t(year=2001_ik, month=7_ik, day=1_ik)
            b%has_data(t) = .true.
            b%t_last(t) = ed_time_t(year=2001_ik, month=7_ik, day=1_ik + step)
         end do
         if (step <= 2_ik) then
            !--- the daily period closes after steps 1 and 2: two records queued; the sub-daily one the same.
            call close_tier(f, b, TIER_DAILY)
            call fold(f, b, TIER_FAST, real(step, wp))
            b%has_data(TIER_FAST) = .true.
            b%t_open(TIER_FAST) = ed_time_t(year=2001_ik, month=7_ik, day=step)
            b%t_last(TIER_FAST) = ed_time_t(year=2001_ik, month=7_ik, day=step, hour=6_ik)
            call close_tier(f, b, TIER_FAST)
         end if
      end do
      b%t_open(TIER_DAILY) = ed_time_t(year=2001_ik, month=7_ik, day=3_ik)
   end subroutine fill

   !--- Fold one sample of every live variable of tier t, each its own numbers.
   subroutine fold(f, b, t, scale)
      type(output_files_t),   intent(in)    :: f
      type(output_buffers_t), intent(inout) :: b
      integer(ik),            intent(in)    :: t
      real(wp),               intent(in)    :: scale
      real(wp)    :: x(n_soil_layer_max)
      logical     :: valid(n_soil_layer_max)
      integer(ik) :: j, k, i, n
      do j = 1_ik, f%reg%nidx(t)
         k = f%reg%idx_freq(j, t)
         if (f%reg%var(k)%dim == DIM_SCALAR) then
            call integrate_scalar(b%buf(k,t), scale * (1.0_wp + 0.37_wp * real(k, wp)), DT)
         else
            select case (f%reg%var(k)%dim)
            case (DIM_COHORT)
               n = 3_ik
            case (DIM_PATCH)
               n = 2_ik
            case default
               n = n_soil_layer_max
            end select
            do i = 1_ik, n
               x(i) = scale * (real(k, wp) + 0.37_wp * real(i, wp))
               valid(i) = mod(i, 4_ik) /= 3_ik
            end do
            call integrate_slab(b%buf(k,t), x, n, DT, valid)
         end if
      end do
   end subroutine fold

   !--- Write polygon 1's buffers into a bare state file with a polygon axis.
   subroutine write_file(path, f, b, open_periods)
      character(len=*),       intent(in) :: path
      type(output_files_t),   intent(in) :: f
      type(output_buffers_t), intent(in) :: b(:)
      logical,                intent(in) :: open_periods
      integer(c_int) :: ncid, d
      call nc_check(nc_create_f(path, ior(NC_NETCDF4, NC_CLOBBER), ncid), 'create the state file')
      call define_polygon_axis(ncid, 1_ik, d)
      call nc_check(nc_enddef(ncid), 'enddef')
      call write_polygon_axis(ncid, [0_ik], [0.0_wp], [0.0_wp])
      call nc_check(nc_close(ncid), 'close')
      call output_state_write(path, f, b, open_periods)
   end subroutine write_file

   !--- 1. Everything a run holds in its output comes back from the file.
   subroutine test_round_trip()
      call write_file(FILE_A, files, bufs, .true.)
      call set_up(back, read_bufs(1), extra=.false.)
      call output_state_read(FILE_A, back, read_bufs, [1_ik], start)
      call check(time_eq(back%t_ref, origin), 'the time origin is carried')
      call check(read_bufs(1)%n_month == 3_ik .and. all(read_bufs(1)%month_id(1:3) == [41_ik, 17_ik, 23_ik]),        &
                 'the month''s cohort order is restored')
      call check(read_bufs(1)%fast_step_total == 37_ik, 'the fast steps counted are restored')
      call same_tier(files, bufs(1), read_bufs(1), TIER_FAST)
      call same_tier(files, bufs(1), read_bufs(1), TIER_DAILY)
      call same_tier(files, bufs(1), read_bufs(1), TIER_MONTHLY)
      call check(bufs(1)%queue(TIER_DAILY)%n == 2_ik .and. read_bufs(1)%queue(TIER_DAILY)%n == 2_ik, 'two daily records queued')
      call check(bufs(1)%queue(TIER_FAST)%n == 2_ik .and. read_bufs(1)%queue(TIER_FAST)%n == 2_ik, 'two sub-daily records queued')
      call check(.not. read_bufs(1)%has_data(TIER_FAST) .and. read_bufs(1)%has_data(TIER_DAILY) .and.                &
                 read_bufs(1)%has_data(TIER_MONTHLY), 'the open periods are the ones that were open')
   end subroutine test_round_trip

   !--- 2. Another daily layout: that tier starts afresh, the matching ones continue.
   subroutine test_other_layout()
      call set_up(other, other_bufs(1), extra=.true.)
      call output_state_read(FILE_A, other, other_bufs, [1_ik], start)
      call check(.not. other_bufs(1)%has_data(TIER_DAILY) .and. other_bufs(1)%queue(TIER_DAILY)%n == 0_ik,          &
                 'a daily tier of another layout restores nothing')
      call same_tier(files, bufs(1), other_bufs(1), TIER_MONTHLY)
      call same_tier(files, bufs(1), other_bufs(1), TIER_FAST)
   end subroutine test_other_layout

   !--- 3. The file of a run's last step: the origin only.
   subroutine test_last_step()
      type(output_files_t)   :: f
      type(output_buffers_t) :: b(1)
      integer(c_int)         :: ncid, vid
      call write_file(FILE_T, files, bufs, .false.)
      call set_up(f, b(1), extra=.false.)
      call output_state_read(FILE_T, f, b, [1_ik], start)
      call check(time_eq(f%t_ref, origin), 'the last step''s file carries the time origin')
      call check(.not. any(b(1)%has_data) .and. all(b(1)%queue(:)%n == 0_ik) .and. b(1)%n_month == 0_ik,           &
                 'the last step''s file restores no period')
      call nc_check(nc_open_f(FILE_T, NC_NOWRITE, ncid), 'open')
      call check(nc_inq_varid_f(ncid, 'output_D_open', vid) /= NC_NOERR, 'it has no output group')
      call nc_check(nc_close(ncid), 'close')
   end subroutine test_last_step

   !--- 4. A tier with nothing open and nothing queued stores nothing.
   subroutine test_nothing_open()
      type(output_files_t)   :: f
      type(output_buffers_t) :: b(1)
      integer(c_int)         :: ncid, vid
      call set_up(f, b(1), extra=.false.)
      f%t_ref = origin
      call fold(f, b(1), TIER_MONTHLY, 2.0_wp)
      b(1)%has_data(TIER_MONTHLY) = .true.
      b(1)%t_open(TIER_MONTHLY) = start
      b(1)%t_last(TIER_MONTHLY) = start
      call write_file(FILE_E, f, b, .true.)
      call nc_check(nc_open_f(FILE_E, NC_NOWRITE, ncid), 'open')
      call check(nc_inq_varid_f(ncid, 'output_M_open', vid) == NC_NOERR, 'the monthly period is stored')
      call check(nc_inq_varid_f(ncid, 'output_D_open', vid) /= NC_NOERR, 'the daily tier, with nothing, is not')
      call check(nc_inq_varid_f(ncid, 'output_F_open', vid) /= NC_NOERR, 'the sub-daily tier, with nothing, is not')
      call nc_check(nc_close(ncid), 'close')
   end subroutine test_nothing_open

   !--- A tier of the restored buffers is the written ones': its open period and its queued records.
   subroutine same_tier(f, a, b, t)
      type(output_files_t),   intent(in) :: f
      type(output_buffers_t), intent(in) :: a, b
      integer(ik),            intent(in) :: t
      integer(ik) :: j, k, r, n, c
      call check((a%has_data(t) .eqv. b%has_data(t)), 'has_data agrees')
      if (a%has_data(t)) then
         call check(time_eq(a%t_open(t), b%t_open(t)) .and. time_eq(a%t_last(t), b%t_last(t)), 'the period''s clocks agree')
         do j = 1_ik, f%reg%nidx(t)
            k = f%reg%idx_freq(j, t)
            call check(a%buf(k,t)%scal == b%buf(k,t)%scal .and. a%buf(k,t)%wsum == b%buf(k,t)%wsum .and.            &
                       a%buf(k,t)%nsamp == b%buf(k,t)%nsamp .and. a%buf(k,t)%n_slab == b%buf(k,t)%n_slab,           &
                       'a variable''s sums, weights and counts agree: '//trim(f%reg%var(k)%name))
            n = a%buf(k,t)%n_slab
            if (slab_var(f%reg%var(k))) then
               call check(all(a%buf(k,t)%slab(1:n) == b%buf(k,t)%slab(1:n)) .and.                                   &
                          all(a%buf(k,t)%wsum_slab(1:n) == b%buf(k,t)%wsum_slab(1:n)) .and.                         &
                          all(a%buf(k,t)%hits(1:n) == b%buf(k,t)%hits(1:n)), 'a slab agrees: '//trim(f%reg%var(k)%name))
            end if
         end do
      end if
      call check(a%queue(t)%n == b%queue(t)%n, 'the queues are as long')
      do r = 1_ik, a%queue(t)%n
         associate (ra => a%queue(t)%rec(r), rb => b%queue(t)%rec(r))
            call check(time_eq(ra%t_open, rb%t_open) .and. time_eq(ra%t_close, rb%t_close), 'a record''s clocks agree')
            call check(ra%n_cohort == rb%n_cohort .and. ra%n_patch == rb%n_patch, 'a record''s counts agree')
            if (ra%n_cohort > 0_ik) call check(all(ra%cohort_id(1:ra%n_cohort) == rb%cohort_id(1:ra%n_cohort)),    &
                                              'a record''s cohort ids agree')
            do j = 1_ik, f%reg%nidx(t)
               k = f%reg%idx_freq(j, t)
               if (slab_var(f%reg%var(k))) then
                  n = record_length(ra, f%reg%var(k), k, f%n_diel)
                  c = slab_col(ra, k)
                  call check(record_length(rb, f%reg%var(k), k, f%n_diel) == n, 'a record''s slab is as long')
                  call check(all(ra%slab(1:n, c) == rb%slab(1:n, slab_col(rb, k))) .and.                             &
                             all(ra%slabvalid(1:n, c) .eqv. rb%slabvalid(1:n, slab_col(rb, k))),                    &
                             'a record''s slab agrees: '//trim(f%reg%var(k)%name))
               else
                  call check(ra%sval(k) == rb%sval(k) .and. (ra%svalid(k) .eqv. rb%svalid(k)),                      &
                             'a record''s scalar agrees: '//trim(f%reg%var(k)%name))
               end if
            end do
         end associate
      end do
   end subroutine same_tier

end program test_output_state
