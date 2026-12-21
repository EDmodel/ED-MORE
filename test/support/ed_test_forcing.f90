! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_test_forcing -- a synthetic ED-MORE forcing file for the tests, written to disk.
!
!   write_forcing_one_grid: one grid cell (42.44 N, 76.50 W), nt records a fixed step apart from
! a start date, the seven forcing variables (Tair, Qair, PSurf, Wind, Rainf, SWdown, LWdown) at
! the values the caller gives, time zone UTC. The caller chooses the step, the start and the
! values; the file's layout is the contract's (docs/science/forcing.md).
!---~---
module ed_test_forcing
   use ed_kinds,      only : wp
   use ed_netcdf_c
   use iso_c_binding, only : c_int, c_size_t, c_double
   implicit none
   private

   public :: write_forcing_one_grid, put_forcing_units

contains

   !---~---
   !   The units attribute a forcing variable carries, as the file contract names them
   ! (docs/science/forcing.md §1); a file without it is refused, so every writer sets it.
   !---~---
   subroutine put_forcing_units(ncid, vid, name, units)
      integer(c_int),   intent(in) :: ncid, vid
      character(len=*), intent(in) :: name
      character(len=*), intent(in), optional :: units   ! another spelling, to test the refusal of it
      character(len=24) :: u
      integer(c_int)    :: st
      select case (trim(name))
      case ('Tair', 'Tdew')
         u = 'K'
      case ('Qair')
         u = 'kg kg-1'
      case ('RHair')
         u = '1'
      case ('PSurf')
         u = 'Pa'
      case ('Wind', 'u10', 'v10')
         u = 'm s-1'
      case ('Rainf')
         u = 'kg m-2 s-1'
      case default
         u = 'W m-2'
      end select
      if (present(units)) u = units
      st = nc_put_att_text_f(ncid, vid, 'units', int(len_trim(u), c_size_t), trim(u))
      call nc_check(st, 'forcing: variable units')
   end subroutine put_forcing_units

   !---~---
   !   Write path with nt records step_seconds apart, counted from time_units (for example
   ! 'seconds since 2020-07-01 00:00:00'); values(it, k) is variable k (in the order above)
   ! at record it.
   !---~---
   subroutine write_forcing_one_grid(path, nt, step_seconds, time_units, values)
      character(len=*), intent(in) :: path, time_units
      integer,          intent(in) :: nt
      real(wp),         intent(in) :: step_seconds, values(nt, 7)
      integer(c_int)    :: st, ncid, td, gd, vt, vla, vlo, vv(7), dims2(2), dims1(1)
      integer(c_size_t) :: start1(1), count1(1), start2(2), count2(2)
      real(c_double)    :: tsec(nt), lat(1), lon(1), dat(1, nt)
      integer :: it, k
      character(len=8), parameter :: VNAMES(7) = ['Tair    ','Qair    ','PSurf   ','Wind    ',        &
                                                  'Rainf   ','SWdown  ','LWdown  ']
      st = nc_create_f(path, NC_NETCDF4, ncid)
      call nc_check(st, 'forcing: create')
      st = nc_def_dim_f(ncid, 'time', int(nt, c_size_t), td)
      call nc_check(st, 'forcing: time dim')
      st = nc_def_dim_f(ncid, 'grid', 1_c_size_t, gd)
      call nc_check(st, 'forcing: grid dim')
      dims1(1) = td
      st = nc_def_var_f(ncid, 'time', NC_DOUBLE, 1, dims1, vt)
      call nc_check(st, 'forcing: time var')
      st = nc_put_att_text_f(ncid, vt, 'units', int(len_trim(time_units), c_size_t), trim(time_units))
      call nc_check(st, 'forcing: units')
      dims1(1) = gd
      st = nc_def_var_f(ncid, 'latitude', NC_DOUBLE, 1, dims1, vla)
      call nc_check(st, 'forcing: lat var')
      st = nc_def_var_f(ncid, 'longitude', NC_DOUBLE, 1, dims1, vlo)
      call nc_check(st, 'forcing: lon var')
      dims2(1) = td
      dims2(2) = gd
      do k = 1, 7
         st = nc_def_var_f(ncid, trim(VNAMES(k)), NC_DOUBLE, 2, dims2, vv(k))
         call nc_check(st, 'forcing: var')
         call put_forcing_units(ncid, vv(k), VNAMES(k))
      end do
      st = nc_put_att_text_f(ncid, NC_GLOBAL, 'time_zone', 3_c_size_t, 'UTC')
      call nc_check(st, 'forcing: time_zone')
      st = nc_enddef(ncid)
      call nc_check(st, 'forcing: enddef')
      do it = 1, nt
         tsec(it) = real(it - 1, c_double) * real(step_seconds, c_double)
      end do
      lat = 42.44_c_double
      lon = -76.50_c_double
      start1 = 0_c_size_t
      count1 = int(nt, c_size_t)
      st = nc_put_vara_double(ncid, vt, start1, count1, tsec)
      call nc_check(st, 'forcing: time vals')
      count1 = 1_c_size_t
      st = nc_put_vara_double(ncid, vla, start1, count1, lat)
      call nc_check(st, 'forcing: lat vals')
      st = nc_put_vara_double(ncid, vlo, start1, count1, lon)
      call nc_check(st, 'forcing: lon vals')
      start2 = 0_c_size_t
      count2 = [int(nt, c_size_t), 1_c_size_t]
      do k = 1, 7
         dat(1, :) = values(:, k)
         st = nc_put_vara_double(ncid, vv(k), start2, count2, dat)
         call nc_check(st, 'forcing: vals')
      end do
      st = nc_close(ncid)
      call nc_check(st, 'forcing: close')
   end subroutine write_forcing_one_grid

end module ed_test_forcing
