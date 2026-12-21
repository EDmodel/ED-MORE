! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_output_stream -- stage [5] of the diagnostic output, the netCDF writer: open a per-tier,
! per-time-chunk file (dims, coordinates, the tier's variables, CF metadata), append a record,
! and roll to a new file at a chunk boundary (write_records). Every file has a polygon axis
! after time; a record is packed over the polygons, with the fill value for a polygon without
! it (one that failed earlier in the month) and past a polygon's live cohort and patch counts.
! The cohort and patch axes grow to the largest live count in the file
! (docs/science/diagnostics.md §1, §3). output_serialize drains the queued records in the
! run's I/O phase, and output_close writes the final partial periods and closes the files. The
! only diagnostic module that calls netCDF.
!---~---
module ed_output_stream
   use iso_c_binding, only : c_int, c_size_t, c_double, c_char, c_null_char
   use ed_kinds,      only : wp, ik
   use ed_calendar,   only : ed_time_t, time_eq, seconds_between, time_to_string, time_units_base, time_advance_seconds
   use ed_constants,     only : n_soil_layer_max
   use ed_soil_params,       only : SOIL_BC_DRAIN, SOIL_BC_AQUIFER
   use ed_netcdf_c,   only : nc_check, nc_close, nc_create_f, nc_def_dim_f, nc_enddef, nc_put_att_double_f,       &
                             nc_put_att_int_f, nc_put_var1_double, nc_put_vara_double, nc_put_vara_int,           &
                             nc_sync, nc_open_f, nc_inq_varid_f, nc_inq_dimlen_f, nc_get_att_text_f,              &
                             nc_get_vara_double, nc_get_vara_int, nc_inq_nvars, nc_inq_var, nc_inq_dimid, cstr,   &
                             NC_CLOBBER, NC_NOCLOBBER, NC_NOERR, NC_DOUBLE, NC_INT, NC_NETCDF4, NC_UNLIMITED,     &
                             NC_NOWRITE, NC_WRITE
   use ed_netcdf_write,    only : define_var, put_text_att, put_global_text, define_polygon_axis,               &
                                  write_polygon_axis, define_site_statics, write_site_statics, OUTPUT_DEFLATE
   use ed_output_params,   only : FC_DAY, FC_MONTH, FC_YEAR, SYNC_FLUSH, freq_letter, TIER_FAST, N_FREQ
   use ed_output_integrate, only : close_tier, write_order
   use ed_output_types,    only : stream_file_t, pending_record_t, var_desc_t, output_registry_t, slab_col, slab_var, &
                                  record_length, &
                                  output_files_t, output_buffers_t,                                  &
                                  DIM_SCALAR, DIM_COHORT, DIM_PATCH, DIM_SOIL, DIM_PFT,            &
                                  DIM_SIZE, DIM_SOIL_PATCH, DIM_SITE, diag_setup_t,               &
                                  XTYPE_DOUBLE, XTYPE_INT, AGG_MEAN, AGG_RATE, AGG_TMEAN,          &
                                  MISSING_INT
   use ed_state_reduce,    only : MISSING_VALUE
   implicit none
   private

   public :: output_serialize, output_close, output_file_path, continuation_problem

   character(len=*), parameter :: TITLE = 'ED-MORE diagnostic aggregation output'

   !---~---
   !   A variable's chunk spans up to TIME_CHUNK_RECORDS records along time, fewer where a record
   ! is wide, so that a chunk holds at most CHUNK_VALUES values (1 MiB of doubles). A chunk is
   ! compressed as one block: a long one compresses a variable's time series well and keeps the
   ! file's chunk index short, where a one-record chunk of a site's scalar is a single number that
   ! compression makes larger.
   !---~---
   integer(ik), parameter :: TIME_CHUNK_RECORDS = 512_ik
   integer(ik), parameter :: CHUNK_VALUES       = 131072_ik

contains

   !---~---
   !   Write records i..j of tier t -- closed periods of one file, with the same cohort and patch
   ! extents (record_run) -- opening or rolling the tier's file as record i needs. `bufs` holds
   ! every polygon's buffers. Every polygon that holds a record holds the same period.
   !---~---
   subroutine write_records(files, bufs, t, i, j)
      type(output_files_t),   intent(inout) :: files
      type(output_buffers_t), intent(in)    :: bufs(:)
      integer(ik),            intent(in)    :: t, i, j
      integer(ik) :: bucket, np, p, p1, fc, n_cohort, n_patch, r
      np = size(bufs, kind=ik)
      if (np /= files%n_polygon)                                                                    &
         error stop 'write_records: one set of buffers per polygon of the file set'
      do r = i, j
         p1 = first_holder(bufs, t, r)
         associate (r1 => bufs(p1)%queue(t)%rec(r))
            do p = p1 + 1_ik, np
               if (bufs(p)%queue(t)%n < r) cycle
               if (.not. time_eq(bufs(p)%queue(t)%rec(r)%t_open, r1%t_open))                      &
                  error stop 'write_records: the polygons'' records are not the same period'
            end do
         end associate
      end do
      p1 = first_holder(bufs, t, i)
      associate (r1 => bufs(p1)%queue(t)%rec(i))
         !---~---
         !   A file spans what its tier's file_chunk says. Its cohort and patch axes grow with the
         ! stand, which the calendar restructures at a month's turn (docs/science/diagnostics.md §3).
         !---~---
         fc = files%file_chunk(t)
         bucket = bucket_key(r1%t_open, fc)
         if (files%stream(t)%ncid < 0_ik .or. bucket /= files%stream(t)%chunk_bucket) then
            !--- The opening record's cohort and patch counts, the largest among the polygons: the chunk sizes.
            call record_extents(bufs, t, i, n_cohort, n_patch)
            call stream_close_file(files%stream(t))
            call open_file(files, t, r1, fc, bucket, n_cohort, n_patch)
         end if
      end associate
      call write_block(files, bufs, t, i, j)
      !---~---
      !   The coarse tiers honour sync, once per run of records, so a month's records reach the
      ! disk together. The FAST tier never syncs: its file's closing at the end of its span still
      ! flushes it.
      !---~---
      if (files%sync_every == SYNC_FLUSH .and. t /= TIER_FAST)                                            &
         call nc_check(nc_sync(int(files%stream(t)%ncid, c_int)), 'nc_sync')
   end subroutine write_records

   !--- The first polygon that holds record i of tier t.
   integer(ik) function first_holder(bufs, t, i) result(p1)
      type(output_buffers_t), intent(in) :: bufs(:)
      integer(ik),            intent(in) :: t, i
      p1 = 1_ik
      do while (bufs(p1)%queue(t)%n < i)
         p1 = p1 + 1_ik
         if (p1 > size(bufs, kind=ik)) error stop 'write_records: no polygon holds the record'
      end do
   end function first_holder

   !--- Record i's cohort and patch extent: the largest live count among the polygons that hold it.
   pure subroutine record_extents(bufs, t, i, n_cohort, n_patch)
      type(output_buffers_t), intent(in)  :: bufs(:)
      integer(ik),            intent(in)  :: t, i
      integer(ik),            intent(out) :: n_cohort, n_patch
      integer(ik) :: p
      n_cohort = 0_ik
      n_patch = 0_ik
      do p = 1_ik, size(bufs, kind=ik)
         if (bufs(p)%queue(t)%n < i) cycle
         n_cohort = max(n_cohort, bufs(p)%queue(t)%rec(i)%n_cohort)
         n_patch  = max(n_patch,  bufs(p)%queue(t)%rec(i)%n_patch)
      end do
   end subroutine record_extents

   !---~---
   !   The last record of the run from record i that write_records writes in one go: the tier's
   ! records of one file with the same cohort and patch extents, up to RUN_VALUES values of a
   ! variable's block. Every tier is written this way, so a file takes one call per variable for
   ! a month's records and, where it syncs, one sync.
   !---~---
   integer(ik) function record_run(files, bufs, t, i, nrec) result(j)
      type(output_files_t),   intent(in) :: files
      type(output_buffers_t), intent(in) :: bufs(:)
      integer(ik),            intent(in) :: t, i, nrec
      integer(ik), parameter :: RUN_VALUES = 4194304_ik   ! [-] 32 MB of doubles
      integer(ik) :: bucket, nc0, np0, nc1, np1, per_record, jj, k
      j = i
      bucket = bucket_key(bufs(first_holder(bufs, t, i))%queue(t)%rec(i)%t_open, files%file_chunk(t))
      call record_extents(bufs, t, i, nc0, np0)
      per_record = 1_ik
      do jj = 1_ik, files%reg%nidx(t)
         k = files%reg%idx_freq(jj, t)
         per_record = max(per_record, axis_length(files, files%reg%var(k), nc0, np0))
      end do
      per_record = per_record * size(bufs, kind=ik)
      do while (j < nrec)
         if ((j + 1_ik - i + 1_ik) * per_record > RUN_VALUES) exit
         if (bucket_key(bufs(first_holder(bufs, t, j + 1_ik))%queue(t)%rec(j + 1_ik)%t_open,                &
                        files%file_chunk(t)) /= bucket) exit
         call record_extents(bufs, t, j + 1_ik, nc1, np1)
         if (nc1 /= nc0 .or. np1 /= np0) exit
         j = j + 1_ik
      end do
   end function record_run

   !---~---
   !   A variable's values per polygon in a record of the file: its axis length at the record's
   ! cohort and patch extents, times the diel bins for a mean diel cycle.
   !---~---
   pure integer(ik) function axis_length(files, v, n_cohort, n_patch) result(n)
      type(output_files_t), intent(in) :: files
      type(var_desc_t),     intent(in) :: v
      integer(ik),          intent(in) :: n_cohort, n_patch
      select case (v%dim)
      case (DIM_SCALAR)
         n = 1_ik
      case (DIM_COHORT)
         n = n_cohort
      case (DIM_PATCH)
         n = n_patch
      case (DIM_SOIL)
         n = files%site_max * n_soil_layer_max
      case (DIM_PFT)
         n = max(files%diag%n_pft, 1_ik)
      case (DIM_SIZE)
         n = max(files%diag%n_diameter_class, 1_ik)
      case (DIM_SOIL_PATCH)
         n = n_patch * n_soil_layer_max
      case (DIM_SITE)
         n = files%site_max
      case default
         n = 1_ik
      end select
      if (v%diel) n = n * files%n_diel   ! each slot's bins, the bin varying fastest
   end function axis_length

   subroutine stream_close_file(stream)
      type(stream_file_t), intent(inout) :: stream
      if (stream%ncid >= 0_ik) call nc_check(nc_close(int(stream%ncid, c_int)), 'nc_close stream')
      stream%ncid = -1_ik
      stream%nrec = 0_ik
      stream%chunk_bucket = -1_ik
      stream%cohort_dim = 0_ik
      stream%patch_dim = 0_ik
   end subroutine stream_close_file

   !--- Integer bucket key identifying the time-chunk a period belongs to.
   pure integer(ik) function bucket_key(t, file_chunk) result(b)
      type(ed_time_t),   intent(in) :: t
      integer(ik),       intent(in) :: file_chunk
      select case (file_chunk)
      case (FC_DAY)
         b = t%year*10000_ik + t%month*100_ik + t%day
      case (FC_MONTH)
         b = t%year*100_ik + t%month
      case (FC_YEAR)
         b = t%year
      case default
         b = 0_ik                    ! FC_ALL: single bucket
      end select
   end function bucket_key

   !--- Filename stamp for the time-chunk (empty for FC_ALL -> stampless -Y.nc).
   pure function chunk_stamp(t, file_chunk) result(s)
      type(ed_time_t),   intent(in) :: t
      integer(ik),       intent(in) :: file_chunk
      character(len=16) :: s
      s = ''
      select case (file_chunk)
      case (FC_DAY)
         write(s,'(i4.4,i2.2,i2.2)') t%year, t%month, t%day
      case (FC_MONTH)
         write(s,'(i4.4,i2.2)')      t%year, t%month
      case (FC_YEAR)
         write(s,'(i4.4)')           t%year
      end select
   end function chunk_stamp

   !---~---
   !   The path of tier `tier`'s file that holds a record stamped `t_open`:
   ! <dir>/<prefix>-<letter>[-<stamp>].nc, the stamp the record's day, month or year as the
   ! tier's file_chunk says, none for one file of all the run's records.
   !---~---
   pure function output_file_path(files, tier, t_open) result(path)
      type(output_files_t), intent(in) :: files
      integer(ik),          intent(in) :: tier
      type(ed_time_t),      intent(in) :: t_open
      character(len=512) :: path
      character(len=16)  :: stamp
      stamp = chunk_stamp(t_open, files%file_chunk(tier))
      if (len_trim(stamp) > 0) then
         path = trim(files%dir)//'/'//trim(files%prefix)//'-'//freq_letter(files%stream(tier)%freq)//'-'//  &
                trim(stamp)//'.nc'
      else
         path = trim(files%dir)//'/'//trim(files%prefix)//'-'//freq_letter(files%stream(tier)%freq)//'.nc'
      end if
   end function output_file_path

   pure function cell_methods_of(agg) result(cm)
      integer(ik), intent(in) :: agg
      character(len=16) :: cm
      select case (agg)
      case (AGG_MEAN, AGG_TMEAN, AGG_RATE)
         cm = 'time: mean'
      case default
         cm = 'time: point'   ! AGG_LAST
      end select
   end function cell_methods_of

   !---~---
   !   Create a file: dims, the polygon and site axes and their coordinates, the tier's
   ! variables and CF metadata. The cohort and patch axes are unlimited, so they grow to the
   ! largest live count of the file's records; the opening record's counts, the largest among
   ! a region's polygons, set their chunk sizes. A file that already exists is never
   ! overwritten: the run checked before it started (ed_region), and creating one stops it.
   !---~---
   subroutine open_file(files, tier, pr, file_chunk, bucket, n_cohort, n_patch)
      type(output_files_t),   intent(inout) :: files
      integer(ik),            intent(in)    :: tier, file_chunk, bucket
      type(pending_record_t), intent(in)    :: pr
      integer(ik),            intent(in)    :: n_cohort, n_patch   ! the opening record's live counts
      character(len=512) :: path
      integer(c_int)     :: ncid, dt, dpo, dsi, dc, dp, ds, dpf, dsz, dnv, vid, dims1(1), dims2(2), dims3(3), st
      integer(c_int)     :: dims4(4), dd
      integer(c_int)     :: v_row, v_col, v_nsite, v_chave, v_bnds, v_dh, v_dhb
      integer(c_size_t)  :: st1(1), cn1(1)
      integer(ik)        :: j, k, np, cohort_dim, patch_dim
      logical            :: hasc, hasp, hass, haspf, hassz, hasd
      associate (stream => files%stream(tier), reg => files%reg, setup => files%diag)
      np   = files%n_polygon

      call tier_axes(reg, tier, hasc, hasp, hass, haspf, hassz, hasd)

      !--- The chunk sizes along the growing axes; max(.,1) for bare ground.
      cohort_dim = max(n_cohort, 1_ik)
      patch_dim  = max(n_patch,  1_ik)

      path = output_file_path(files, tier, pr%t_open)

      !--- A restarted run continues the file the run it restarts left, where it ended.
      if (files%restarted .and. .not. files%overwrite .and. file_exists(path)) then
         call reopen_file(files, tier, pr%t_open, bucket)
         return
      end if

      st = nc_create_f(trim(path), ior(NC_NETCDF4, merge(NC_CLOBBER, NC_NOCLOBBER, files%overwrite)), ncid)
      if (st /= NC_NOERR) then
         write(*,'(3a)') ' output: cannot create ', trim(path), ' (a file of that name exists, or the folder '// &
                         'cannot be written); an existing output file is overwritten only with [output].overwrite'
         call nc_check(st, 'stream nc_create')
      end if
      call nc_check(nc_def_dim_f(ncid, 'time', NC_UNLIMITED, dt), 'dim time')
      call nc_check(nc_def_dim_f(ncid, 'nv', 2_c_size_t, dnv), 'dim nv')
      dpo = -1_c_int
      dc = -1_c_int
      dp = -1_c_int
      ds = -1_c_int
      dpf = -1_c_int
      dsz = -1_c_int
      dd = -1_c_int
      call define_polygon_axis(ncid, np, dpo)
      call nc_check(nc_def_dim_f(ncid, 'site', int(files%site_max, c_size_t), dsi), 'dim site')
      if (hasc) call nc_check(nc_def_dim_f(ncid, 'cohort', NC_UNLIMITED, dc), 'dim cohort')
      if (hasp) call nc_check(nc_def_dim_f(ncid, 'patch',  NC_UNLIMITED, dp), 'dim patch')
      if (hass) call nc_check(nc_def_dim_f(ncid, 'soil',   int(n_soil_layer_max, c_size_t), ds), 'dim soil')
      if (haspf) call nc_check(nc_def_dim_f(ncid, 'pft',   int(max(setup%n_pft,1_ik), c_size_t), dpf), 'dim pft')
      if (hassz) call nc_check(nc_def_dim_f(ncid, 'diameter_class',                                       &
                               int(max(setup%n_diameter_class,1_ik), c_size_t), dsz), 'dim diameter_class')
      if (hasd) call nc_check(nc_def_dim_f(ncid, 'diel', int(files%n_diel, c_size_t), dd), 'dim diel')

      !--- time coordinate + calendar companions (period-start stamp).
      !---~---
      !   CF time: days since the run's start on the proleptic Gregorian calendar, the period's
      ! start, with its start and end as the bounds, so a partial period carries its true span.
      !---~---
      stream%v_time  = int(def_scalar_var(ncid, dt, 'time',  NC_DOUBLE, 'days since '//time_to_string(files%t_ref), &
                                          'period start'), ik)
      call put_text_att(ncid, int(stream%v_time, c_int), 'standard_name', 'time')
      call put_text_att(ncid, int(stream%v_time, c_int), 'calendar', 'proleptic_gregorian')
      call put_text_att(ncid, int(stream%v_time, c_int), 'bounds', 'time_bnds')
      dims2 = [dt, dnv]
      call define_var(ncid, 'time_bnds', NC_DOUBLE, dims2, vid, units='days since '//time_to_string(files%t_ref), &
                      long_name='period start and end (the end of its last step)',                              &
                      chunk=[time_chunk(2_c_size_t), 2_c_size_t])
      stream%v_time_bnds = int(vid, ik)
      stream%v_year  = int(def_scalar_var(ncid, dt, 'year',  NC_INT,    '1', 'calendar year (period start)'), ik)
      stream%v_month = int(def_scalar_var(ncid, dt, 'month', NC_INT,    '1', 'calendar month (period start)'), ik)
      stream%v_day   = int(def_scalar_var(ncid, dt, 'day',   NC_INT,    '1', 'calendar day (period start)'), ik)
      !---~---
      !   The FAST tier: clock companions, so a reader can group by hour without decoding the
      ! decimal `time`; the period-start stamp, as the calendar companions above.
      !---~---
      stream%v_hour = -1_ik
      stream%v_minute = -1_ik
      stream%v_second = -1_ik
      if (tier == TIER_FAST) then
         stream%v_hour   = int(def_scalar_var(ncid, dt, 'hour',   NC_INT, '1', 'clock hour (period start)'), ik)
         stream%v_minute = int(def_scalar_var(ncid, dt, 'minute', NC_INT, '1', 'clock minute (period start)'), ik)
         stream%v_second = int(def_scalar_var(ncid, dt, 'second', NC_INT, '1', 'clock second (period start)'), ik)
      end if
      !--- The live counts, per record and polygon.
      if (hasc .or. hasp) then
         dims2 = [dt, dpo]
         if (hasc) then
            call define_var(ncid, 'n_cohort', NC_INT, dims2, vid,                                              &
                            long_name='the polygon''s live cohorts this record (the rest is fill)',             &
                            chunk=[time_chunk(int(np, c_size_t)), int(np, c_size_t)])
            call nc_check(nc_put_att_int_f(ncid, vid, '_FillValue', NC_INT, int(MISSING_INT, c_int)), 'fill')
            stream%v_ncohort = int(vid, ik)
         end if
         if (hasp) then
            call define_var(ncid, 'n_patch', NC_INT, dims2, vid,                                               &
                            long_name='the polygon''s live patches this record (the rest is fill)',             &
                            chunk=[time_chunk(int(np, c_size_t)), int(np, c_size_t)])
            call nc_check(nc_put_att_int_f(ncid, vid, '_FillValue', NC_INT, int(MISSING_INT, c_int)), 'fill')
            stream%v_npatch = int(vid, ik)
         end if
      end if

      !---~---
      !   The polygon axis (define_polygon_axis: its id and cell centre) and its grid indices, so a
      ! region maps back onto the lat/lon grid in one step.
      !---~---
      dims1 = [dpo]
      call define_var(ncid, 'row', NC_INT, dims1, v_row, long_name='0-based latitude index on the forcing grid')
      call define_var(ncid, 'col', NC_INT, dims1, v_col, long_name='0-based longitude index on the forcing grid')
      call define_var(ncid, 'n_site', NC_INT, dims1, v_nsite,                                         &
                      long_name='the polygon''s sites (the rest of the site axis is fill)')
      !--- Each polygon's sites, as it runs them: area, terrain and soil column.
      call define_site_statics(ncid, dpo, dsi, [SOIL_BC_DRAIN, SOIL_BC_AQUIFER], 'drain aquifer', by_row=.false.)
      if (allocated(files%polygon_chave_e)) then
         call define_var(ncid, 'chave_e_py', NC_DOUBLE, dims1, v_chave, units='1',                       &
                         long_name='Chave et al. (2014) environmental stress index E')
      end if

      !---~---
      !   Axis coordinates: the pft and diameter_class axes have run-dependent lengths, so each file
      ! carries its own coordinates and stands on its own (docs/science/diagnostics.md §3).
      !---~---
      stream%v_pft = -1_ik
      stream%v_diameter_lower = -1_ik
      stream%v_diameter_upper = -1_ik
      stream%v_soil_z = -1_ik
      if (haspf) then
         dims1 = [dpf]
         call define_var(ncid, 'pft', NC_INT, dims1, vid, long_name='plant functional type index')
         stream%v_pft = int(vid, ik)
      end if
      !---~---
      !   Each site has its own layers: the coordinate is per site, with each layer's top and
      ! bottom as its CF bounds, and the fill value below the site's bottom.
      !---~---
      if (hass) then
         dims3 = [dpo, dsi, ds]
         call define_var(ncid, 'soil_z', NC_DOUBLE, dims3, vid, units='m',                             &
                         long_name='the site''s soil layer node depths (negative downward)')
         call put_text_att(ncid, vid, 'bounds', 'soil_z_bnds')
         call nc_check(nc_put_att_double_f(ncid, vid, '_FillValue', NC_DOUBLE, real(MISSING_VALUE, c_double)), 'fill')
         stream%v_soil_z = int(vid, ik)
         dims4 = [dpo, dsi, ds, dnv]
         call define_var(ncid, 'soil_z_bnds', NC_DOUBLE, dims4, v_bnds, units='m',                     &
                         long_name='the site''s soil layer tops and bottoms (negative downward)')
         call nc_check(nc_put_att_double_f(ncid, v_bnds, '_FillValue', NC_DOUBLE, real(MISSING_VALUE, c_double)), &
                       'fill')
      end if
      if (hassz) then
         dims1 = [dsz]
         call define_var(ncid, 'diameter_lower', NC_DOUBLE, dims1, vid, units='cm',                                                &
                         long_name='diameter class lower edge (inclusive)')
         stream%v_diameter_lower = int(vid, ik)
         call define_var(ncid, 'diameter_upper', NC_DOUBLE, dims1, vid, units='cm',                         &
                         long_name='diameter class upper edge (exclusive; the last class also holds every larger plant)')
         stream%v_diameter_upper = int(vid, ik)
      end if
      !--- The mean diel cycles' bins, by the hour of the day each starts at.
      if (hasd) then
         dims1 = [dd]
         call define_var(ncid, 'diel_hour', NC_DOUBLE, dims1, v_dh, units='h',                        &
                         long_name='hour of the day each bin of the mean diel cycle starts at (model clock)')
         call put_text_att(ncid, v_dh, 'bounds', 'diel_hour_bnds')
         dims2 = [dd, dnv]
         call define_var(ncid, 'diel_hour_bnds', NC_DOUBLE, dims2, v_dhb, units='h',                  &
                         long_name='hours of the day each bin of the mean diel cycle starts and ends at')
      end if

      !--- registry-driven variable definitions (dims per DIM_*, chunk+deflate + CF attrs).
      stream%vid = -1_ik
      do j = 1_ik, reg%nidx(tier)
         k = reg%idx_freq(j, tier)
         vid = def_registry_var(ncid, dt, dpo, dsi, dc, dp, ds, dpf, dsz, dd, reg%var(k), np, files%site_max, &
                                cohort_dim, patch_dim, setup, files%n_diel)
         stream%vid(k) = int(vid, ik)
      end do

      call put_global_text(ncid, 'title', TITLE)
      call put_global_text(ncid, 'Conventions', 'CF-1.10')
      if (len_trim(files%forcing_qair) > 0) call put_global_text(ncid, 'forcing_qair', trim(files%forcing_qair))
      call nc_check(nc_enddef(ncid), 'stream enddef')

      !--- Write the axis coordinates once, right after enddef (they do not vary by record).
      st1 = [0_c_size_t]
      cn1 = [int(np, c_size_t)]
      call write_polygon_axis(ncid, files%polygon_id, files%polygon_lat, files%polygon_lon)
      call nc_check(nc_put_vara_int(ncid, v_row, st1, cn1, int(files%polygon_row, c_int)), 'put row')
      call nc_check(nc_put_vara_int(ncid, v_col, st1, cn1, int(files%polygon_col, c_int)), 'put col')
      call nc_check(nc_put_vara_int(ncid, v_nsite, st1, cn1, int(files%polygon_n_site, c_int)), 'put n_site')
      call write_site_statics(ncid, 0_ik, files%site_area, files%site_elevation, files%site_slope,              &
                              files%site_aspect, files%site_n_soil, files%site_soil_depth, files%site_bottom_bc, &
                              files%site_drain_factor, files%site_deep_temp)
      if (allocated(files%polygon_chave_e))                                                       &
         call nc_check(nc_put_vara_double(ncid, v_chave, st1, cn1, real(files%polygon_chave_e, c_double)), &
                       'put chave_e_py')
      if (hass) call write_site_soil_coord(ncid, int(stream%v_soil_z, c_int), v_bnds, files)
      if (haspf) call write_pft_coord(ncid, stream%v_pft, setup%n_pft)
      if (hassz) call write_size_coord(ncid, stream%v_diameter_lower, stream%v_diameter_upper, setup)
      if (hasd) call write_diel_coord(ncid, v_dh, v_dhb, files%n_diel)

      stream%ncid = int(ncid, ik)
      stream%nrec = 0_ik
      stream%chunk_bucket = bucket
      stream%t_ref = files%t_ref
      stream%has_cohort = hasc
      stream%has_patch = hasp
      stream%has_soil = hass
      stream%has_pft = haspf
      stream%has_size = hassz
      stream%cohort_dim = 0_ik
      stream%patch_dim = 0_ik
      stream%d_time = int(dt, ik)
      stream%d_polygon = int(dpo, ik)
      stream%d_cohort = int(dc, ik)
      stream%d_patch = int(dp, ik)
      stream%d_soil = int(ds, ik)
      stream%d_pft = int(dpf, ik)
      stream%d_size = int(dsz, ik)
      stream%d_site = int(dsi, ik)
      write(*,'(2a)') ' output: ', trim(path)
      end associate
   end subroutine open_file

   !---~---
   !   Which axes a tier's file needs: one for each axis of a live variable, and a soil-by-patch
   ! variable needs both the patch and soil axes.
   !---~---
   subroutine tier_axes(reg, tier, hasc, hasp, hass, haspf, hassz, hasd)
      type(output_registry_t), intent(in)  :: reg
      integer(ik),             intent(in)  :: tier
      logical,                 intent(out) :: hasc, hasp, hass, haspf, hassz, hasd
      integer(ik) :: j, k
      hasc = .false.
      hasp = .false.
      hass = .false.
      haspf = .false.
      hassz = .false.
      hasd = .false.
      do j = 1_ik, reg%nidx(tier)
         k = reg%idx_freq(j, tier)
         if (reg%var(k)%diel) hasd = .true.
         select case (reg%var(k)%dim)
         case (DIM_COHORT)
            hasc = .true.
         case (DIM_PATCH)
            hasp = .true.
         case (DIM_SOIL)
            hass = .true.
         case (DIM_PFT)
            haspf = .true.
         case (DIM_SIZE)
            hassz = .true.
         case (DIM_SOIL_PATCH)
            hasp = .true.
            hass = .true.
         end select
      end do
   end subroutine tier_axes

   logical function file_exists(path) result(there)
      character(len=*), intent(in) :: path
      inquire(file=trim(path), exist=there)
   end function file_exists

   !---~---
   !   Why the file that would hold a restarted run's first record of `tier`, stamped `first`,
   ! cannot be continued: '' when it can. It can when it is a netCDF file of this tier's
   ! layout (the same variables, polygons, sites and axes) whose last record ends exactly where
   ! this run's first begins. The run refuses a file that fails any of these, and says which.
   !---~---
   function continuation_problem(files, tier, first) result(why)
      type(output_files_t), intent(in) :: files
      integer(ik),          intent(in) :: tier
      type(ed_time_t),      intent(in) :: first
      character(len=:), allocatable :: why
      type(ed_time_t) :: base
      integer(c_int)  :: ncid
      integer(ik)     :: nrec
      call open_continuation(files, tier, first, NC_NOWRITE, ncid, nrec, base, why)
      if (len(why) == 0) call nc_check(nc_close(ncid), 'nc_close continuation check')
   end function continuation_problem

   !---~---
   !   Open the file of `tier` that holds a record stamped `first` and check it is the file a
   ! restarted run continues: its layout, then its time axis. On success the file stays open
   ! (`ncid`) with its record count and time origin; otherwise it is closed and `why` says what
   ! failed.
   !---~---
   subroutine open_continuation(files, tier, first, mode, ncid, nrec, base, why)
      type(output_files_t),          intent(in)  :: files
      integer(ik),                   intent(in)  :: tier
      type(ed_time_t),               intent(in)  :: first
      integer(c_int),                intent(in)  :: mode      ! NC_NOWRITE to check, NC_WRITE to continue
      integer(c_int),                intent(out) :: ncid
      integer(ik),                   intent(out) :: nrec
      type(ed_time_t),               intent(out) :: base
      character(len=:), allocatable, intent(out) :: why
      character(len=512) :: path
      character(len=80)  :: units
      character(len=19)  :: end_text
      integer(c_int)     :: vid, st
      integer(c_size_t)  :: n
      real(c_double)     :: bnds(1)
      logical            :: ok
      path = output_file_path(files, tier, first)
      nrec = 0_ik
      base = ed_time_t()
      ncid = -1_c_int
      if (nc_open_f(trim(path), mode, ncid) /= NC_NOERR) then
         why = 'it cannot be opened as a netCDF file'
         ncid = -1_c_int
         return
      end if
      why = layout_problem(ncid, files, tier)
      if (len(why) == 0) then
         call nc_check(nc_inq_dimlen_f(ncid, 'time', n), 'time length')
         nrec = int(n, ik)
         if (nrec == 0_ik) why = 'it holds no record'
      end if
      if (len(why) == 0) then
         call nc_check(nc_inq_varid_f(ncid, 'time', vid), 'inq time')
         units = ''
         st = nc_get_att_text_f(ncid, vid, 'units', units)
         call time_units_base(units, base, ok)
         if (st /= NC_NOERR .or. .not. ok) why = 'its time axis has no readable origin'
      end if
      if (len(why) == 0) then
         call nc_check(nc_inq_varid_f(ncid, 'time_bnds', vid), 'inq time_bnds')
         call nc_check(nc_get_vara_double(ncid, vid, [n - 1_c_size_t, 1_c_size_t], [1_c_size_t, 1_c_size_t], bnds), &
                       'get last time_bnds')
         if (abs(bnds(1) - days_since(base, first)) > 1.0e-9_c_double) then
            end_text = time_to_string(time_advance_seconds(base, real(nint(bnds(1) * 86400.0_c_double), wp)))
            why = 'its last record ends '//end_text//', but the first record this run writes to it starts '// &
                  time_to_string(first)
         end if
      end if
      if (len(why) > 0) then
         if (ncid >= 0_c_int) call nc_check(nc_close(ncid), 'nc_close continuation')
         ncid = -1_c_int
      end if
   end subroutine open_continuation

   !---~---
   !   Whether an existing file has the layout this run writes for `tier`: the same polygons
   ! (by id), sites and axis lengths, every variable of the tier, and no record variable it
   ! does not write. '' when it does.
   !---~---
   function layout_problem(ncid, files, tier) result(why)
      integer(c_int),       intent(in) :: ncid
      type(output_files_t), intent(in) :: files
      integer(ik),          intent(in) :: tier
      character(len=:), allocatable :: why
      character(len=*), parameter :: FIXED(*) = [character(len=9) :: 'time', 'time_bnds', 'year', 'month', 'day',  &
                                                 'hour', 'minute', 'second', 'n_cohort', 'n_patch']
      character(kind=c_char) :: cname(256)
      character(len=256) :: name
      integer(c_int)     :: nvars, id, xt, ndims, dimids(32), natts, vid, d_time
      integer(c_size_t)  :: n, st1(1), ct1(1)
      integer(ik)        :: j, k, i, ipol(files%n_polygon)
      logical            :: hasc, hasp, hass, haspf, hassz, hasd, known
      why = ''
      call tier_axes(files%reg, tier, hasc, hasp, hass, haspf, hassz, hasd)
      call check_dim('polygon', files%n_polygon, why)
      if (len(why) == 0) call check_dim('site', files%site_max, why)
      if (len(why) == 0 .and. hass) call check_dim('soil', n_soil_layer_max, why)
      if (len(why) == 0 .and. haspf) call check_dim('pft', max(files%diag%n_pft, 1_ik), why)
      if (len(why) == 0 .and. hassz) call check_dim('diameter_class', max(files%diag%n_diameter_class, 1_ik), why)
      if (len(why) == 0 .and. hasd) call check_dim('diel', files%n_diel, why)
      if (len(why) > 0) return
      !--- The same polygons, by id.
      call nc_check(nc_inq_varid_f(ncid, 'polygon_id', vid), 'inq polygon_id')
      st1 = 0_c_size_t
      ct1 = int(files%n_polygon, c_size_t)
      call nc_check(nc_get_vara_int(ncid, vid, st1, ct1, ipol), 'get polygon_id')
      if (any(ipol /= files%polygon_id)) then
         why = 'it holds other polygons than this run'
         return
      end if
      !--- Every variable of the tier is there ...
      do j = 1_ik, files%reg%nidx(tier)
         k = files%reg%idx_freq(j, tier)
         if (nc_inq_varid_f(ncid, trim(files%reg%var(k)%name), vid) /= NC_NOERR) then
            why = 'it lacks variable '//trim(files%reg%var(k)%name)
            return
         end if
      end do
      !--- ... and no other record variable.
      call nc_check(nc_inq_dimid(ncid, cstr('time'), d_time), 'inq time dim')
      call nc_check(nc_inq_nvars(ncid, nvars), 'inq nvars')
      do id = 0_c_int, nvars - 1_c_int
         call nc_check(nc_inq_var(ncid, id, cname, xt, ndims, dimids, natts), 'inq var')
         if (ndims < 1_c_int) cycle
         if (dimids(1) /= d_time) cycle
         name = ''
         do i = 1_ik, 256_ik
            if (cname(i) == c_null_char) exit
            name(i:i) = cname(i)
         end do
         known = any(FIXED == trim(name))
         do j = 1_ik, files%reg%nidx(tier)
            if (trim(files%reg%var(files%reg%idx_freq(j, tier))%name) == trim(name)) known = .true.
         end do
         if (.not. known) then
            why = 'it holds variable '//trim(name)//', which this run does not write to it'
            return
         end if
      end do
   contains
      subroutine check_dim(dim_name, want, msg)
         character(len=*),              intent(in)    :: dim_name
         integer(ik),                   intent(in)    :: want
         character(len=:), allocatable, intent(inout) :: msg
         character(len=24) :: a, b
         if (nc_inq_dimlen_f(ncid, dim_name, n) /= NC_NOERR) then
            msg = 'it has no dimension '//dim_name
         else if (int(n, ik) /= want) then
            write(a, '(i0)') int(n, ik)
            write(b, '(i0)') want
            msg = 'its dimension '//dim_name//' is '//trim(a)//' long, and this run needs '//trim(b)
         end if
      end subroutine check_dim
   end function layout_problem

   !---~---
   !   Continue the file of `tier` that holds a record stamped `first`: open it and take up the
   ! stream handle where the file ends. The run checked the file before its first step
   ! (continuation_problem), so a problem here is a file that appeared since.
   !---~---
   subroutine reopen_file(files, tier, first, bucket)
      type(output_files_t), intent(inout) :: files
      integer(ik),          intent(in)    :: tier, bucket
      type(ed_time_t),      intent(in)    :: first
      character(len=:), allocatable :: why
      character(len=512) :: path
      type(ed_time_t)    :: base
      integer(c_int)     :: ncid, vid
      integer(ik)        :: j, k, nrec
      logical            :: hasc, hasp, hass, haspf, hassz, hasd
      path = output_file_path(files, tier, first)
      call open_continuation(files, tier, first, NC_WRITE, ncid, nrec, base, why)
      if (len(why) > 0) then
         write(*,'(4a)') ' output: ', trim(path), ' exists and cannot be continued: ', why
         error stop 'ed_output_stream: an existing output file cannot be continued (see the message above)'
      end if
      call tier_axes(files%reg, tier, hasc, hasp, hass, haspf, hassz, hasd)
      associate (stream => files%stream(tier), reg => files%reg)
         stream%ncid = int(ncid, ik)
         stream%nrec = nrec
         stream%chunk_bucket = bucket
         stream%t_ref = base
         stream%has_cohort = hasc
         stream%has_patch = hasp
         stream%has_soil = hass
         stream%has_pft = haspf
         stream%has_size = hassz
         stream%cohort_dim = 0_ik
         stream%patch_dim = 0_ik
         stream%v_time      = var_of('time')
         stream%v_time_bnds = var_of('time_bnds')
         stream%v_year      = var_of('year')
         stream%v_month     = var_of('month')
         stream%v_day       = var_of('day')
         stream%v_hour = -1_ik
         stream%v_minute = -1_ik
         stream%v_second = -1_ik
         if (tier == TIER_FAST) then
            stream%v_hour   = var_of('hour')
            stream%v_minute = var_of('minute')
            stream%v_second = var_of('second')
         end if
         stream%v_ncohort = -1_ik
         stream%v_npatch  = -1_ik
         if (hasc) stream%v_ncohort = var_of('n_cohort')
         if (hasp) stream%v_npatch  = var_of('n_patch')
         stream%vid = -1_ik
         do j = 1_ik, reg%nidx(tier)
            k = reg%idx_freq(j, tier)
            call nc_check(nc_inq_varid_f(ncid, trim(reg%var(k)%name), vid), 'inq '//trim(reg%var(k)%name))
            stream%vid(k) = int(vid, ik)
         end do
      end associate
      write(*,'(3a,i0,a)') ' output: ', trim(path), ' continued after its ', nrec, ' records'
   contains
      integer(ik) function var_of(name) result(id)
         character(len=*), intent(in) :: name
         integer(c_int) :: v
         call nc_check(nc_inq_varid_f(ncid, name, v), 'inq '//name)
         id = int(v, ik)
      end function var_of
   end subroutine reopen_file

   !---~---
   !   The soil coordinate: each site's own layer node depths and, as their bounds, each
   ! layer's top and bottom [m], negative downward, so its bottom layer ends at its own soil
   ! depth. Below a site's bottom layer, and for a polygon's missing sites, both are the fill
   ! value, as its data are.
   !---~---
   subroutine write_site_soil_coord(ncid, v_z, v_bnds, files)
      integer(c_int),       intent(in) :: ncid, v_z, v_bnds
      type(output_files_t), intent(in) :: files
      real(c_double), allocatable :: z(:,:,:), b(:,:,:,:)
      integer(c_size_t) :: st3(3), cn3(3), st4(4), cn4(4)
      integer(ik)       :: p, is, k, ns
      ns = files%site_max
      allocate(z(n_soil_layer_max, ns, files%n_polygon), b(2, n_soil_layer_max, ns, files%n_polygon))
      z = real(MISSING_VALUE, c_double)
      b = real(MISSING_VALUE, c_double)
      do p = 1_ik, files%n_polygon
         do is = 1_ik, files%polygon_n_site(p)
            do k = 1_ik, files%site_n_soil(is, p)
               z(k, is, p)    = real(files%site_soil_z(k, is, p), c_double)
               b(1, k, is, p) = real(files%site_soil_face(k, is, p), c_double)
               b(2, k, is, p) = real(files%site_soil_face(k + 1_ik, is, p), c_double)
            end do
         end do
      end do
      st3 = 0_c_size_t
      cn3 = [int(files%n_polygon, c_size_t), int(ns, c_size_t), int(n_soil_layer_max, c_size_t)]
      call nc_check(nc_put_vara_double(ncid, v_z, st3, cn3, z), 'put soil_z')
      st4 = 0_c_size_t
      cn4 = [cn3(1), cn3(2), cn3(3), 2_c_size_t]
      call nc_check(nc_put_vara_double(ncid, v_bnds, st4, cn4, b), 'put soil_z_bnds')
   end subroutine write_site_soil_coord

   !--- Days from ref to t, the files' time unit.
   pure real(c_double) function days_since(ref, t) result(d)
      type(ed_time_t), intent(in) :: ref, t
      d = real(seconds_between(ref, t) / 86400.0_wp, c_double)
   end function days_since

   !--- The diel coordinate: each bin's start hour, and its start and end as the bounds.
   subroutine write_diel_coord(ncid, v_dh, v_dhb, nd)
      integer(c_int), intent(in) :: ncid, v_dh, v_dhb
      integer(ik),    intent(in) :: nd
      real(c_double)    :: b(2, nd)
      integer(c_size_t) :: st2(2), cn2(2)
      integer(ik)       :: j
      do j = 1_ik, nd
         b(1, j) = real((j - 1_ik) * (24_ik / nd), c_double)
         b(2, j) = real(j * (24_ik / nd), c_double)
      end do
      call nc_check(nc_put_vara_double(ncid, v_dh, [0_c_size_t], [int(nd, c_size_t)], b(1, :)), 'put diel_hour')
      st2 = 0_c_size_t
      cn2 = [int(nd, c_size_t), 2_c_size_t]
      call nc_check(nc_put_vara_double(ncid, v_dhb, st2, cn2, b), 'put diel_hour_bnds')
   end subroutine write_diel_coord

   !--- The pft coordinate: the 1-based PFT indices this run carries.
   subroutine write_pft_coord(ncid, vid_ik, n_pft)
      integer(c_int), intent(in) :: ncid
      integer(ik),    intent(in) :: vid_ik, n_pft
      integer(c_int)    :: iarr(max(n_pft,1_ik))
      integer(c_size_t) :: st(1), cn(1)
      integer(ik)       :: i
      do i = 1_ik, max(n_pft, 1_ik)
         iarr(i) = int(i, c_int)
      end do
      st = [0_c_size_t]
      cn = [int(max(n_pft,1_ik), c_size_t)]
      call nc_check(nc_put_vara_int(ncid, int(vid_ik, c_int), st, cn, iarr), 'put pft coord')
   end subroutine write_pft_coord

   !---~---
   !   The diameter_class coordinates: the lower and upper edge of each class, so a reader can
   ! label the axis without knowing the run's TOML.
   !---~---
   subroutine write_size_coord(ncid, vlo_ik, vhi_ik, setup)
      integer(c_int),      intent(in) :: ncid
      integer(ik),         intent(in) :: vlo_ik, vhi_ik
      type(diag_setup_t),  intent(in) :: setup
      real(c_double)    :: lo(max(setup%n_diameter_class,1_ik)), hi(max(setup%n_diameter_class,1_ik))
      integer(c_size_t) :: st(1), cn(1)
      integer(ik)       :: i, nc
      nc = max(setup%n_diameter_class, 1_ik)
      do i = 1_ik, nc
         lo(i) = real(setup%diameter_edges(i),        c_double)
         hi(i) = real(setup%diameter_edges(i + 1_ik), c_double)
      end do
      st = [0_c_size_t]
      cn = [int(nc, c_size_t)]
      call nc_check(nc_put_vara_double(ncid, int(vlo_ik, c_int), st, cn, lo), 'put diameter_lower')
      call nc_check(nc_put_vara_double(ncid, int(vhi_ik, c_int), st, cn, hi), 'put diameter_upper')
   end subroutine write_size_coord

   !--- Define a 1-D record variable (time) + units/long_name; returns its varid.
   integer(c_int) function def_scalar_var(ncid, dt, name, xtype, units, lname) result(vid)
      integer(c_int),   intent(in) :: ncid, dt, xtype
      character(len=*), intent(in) :: name, units, lname
      call define_var(ncid, name, xtype, [dt], vid, units=units, long_name=lname)
   end function def_scalar_var

   !--- The records per chunk along time of a variable whose record holds per_record values.
   pure integer(c_size_t) function time_chunk(per_record) result(n)
      integer(c_size_t), intent(in) :: per_record
      n = int(max(1_ik, min(TIME_CHUNK_RECORDS, CHUNK_VALUES / max(int(per_record, ik), 1_ik))), c_size_t)
   end function time_chunk

   !---~---
   !   Define one registry variable: (time, polygon[, axis...]), chunked along time (time_chunk)
   ! and deflated, with CF attributes and _FillValue. A soil-by-patch variable is (time,
   ! polygon, patch, soil) and a site soil column (time, polygon, site, soil): the slab is
   ! patch- or site-major and strided by n_soil_layer_max, netCDF's row-major order. A mean diel
   ! cycle has the diel axis last, its bins varying fastest.
   !---~---
   integer(c_int) function def_registry_var(ncid, dt, dpo, dsi, dc, dp, ds, dpf, dsz, dd, v, np, ns, &
                                            cohort_dim, patch_dim, setup, nd) result(vid)
      integer(c_int),      intent(in) :: ncid, dt, dpo, dsi, dc, dp, ds, dpf, dsz, dd
      type(var_desc_t),    intent(in) :: v
      integer(ik),         intent(in) :: np                     ! polygons
      integer(ik),         intent(in) :: ns                     ! the site axis's length
      integer(ik),         intent(in) :: cohort_dim, patch_dim  ! the chunk sizes along the growing axes
      type(diag_setup_t),  intent(in) :: setup
      integer(ik),         intent(in) :: nd                     ! the diel axis's length
      integer(c_int)    :: xt, dims(5), rank
      integer(c_size_t) :: chunk(5)
      character(len=48) :: cm
      xt = merge(NC_INT, NC_DOUBLE, v%xtype == XTYPE_INT)
      rank = 2_c_int
      dims(1:2)  = [dt, dpo]
      chunk(1:2) = [1_c_size_t, int(np, c_size_t)]
      select case (v%dim)
      case (DIM_COHORT)
         rank = rank + 1_c_int
         dims(rank) = dc
         chunk(rank) = int(cohort_dim, c_size_t)
      case (DIM_PATCH)
         rank = rank + 1_c_int
         dims(rank) = dp
         chunk(rank) = int(patch_dim, c_size_t)
      case (DIM_SOIL)
         rank = rank + 1_c_int
         dims(rank) = dsi
         chunk(rank) = int(ns, c_size_t)
         rank = rank + 1_c_int
         dims(rank) = ds
         chunk(rank) = int(n_soil_layer_max, c_size_t)
      case (DIM_PFT)
         rank = rank + 1_c_int
         dims(rank) = dpf
         chunk(rank) = int(max(setup%n_pft, 1_ik), c_size_t)
      case (DIM_SIZE)
         rank = rank + 1_c_int
         dims(rank) = dsz
         chunk(rank) = int(max(setup%n_diameter_class, 1_ik), c_size_t)
      case (DIM_SOIL_PATCH)
         rank = rank + 1_c_int
         dims(rank) = dp
         chunk(rank) = int(patch_dim, c_size_t)
         rank = rank + 1_c_int
         dims(rank) = ds
         chunk(rank) = int(n_soil_layer_max, c_size_t)
      case (DIM_SITE)
         rank = rank + 1_c_int
         dims(rank) = dsi
         chunk(rank) = int(ns, c_size_t)
      end select
      if (v%diel) then
         rank = rank + 1_c_int
         dims(rank) = dd
         chunk(rank) = int(nd, c_size_t)
      end if
      chunk(1) = time_chunk(product(chunk(2:rank)))
      call define_var(ncid, trim(v%name), xt, dims(1:rank), vid, units=trim(v%units), long_name=trim(v%long_name), &
                      chunk=chunk(1:rank), deflate=OUTPUT_DEFLATE)
      cm = cell_methods_of(v%agg)
      if (v%diel) cm = 'time: mean within days time: mean over days'
      call put_text_att(ncid, vid, 'cell_methods', trim(cm))
      if (v%xtype == XTYPE_INT) then
         call nc_check(nc_put_att_int_f(ncid, vid, '_FillValue', NC_INT, int(MISSING_INT, c_int)), 'fill')
      else
         call nc_check(nc_put_att_double_f(ncid, vid, '_FillValue', NC_DOUBLE, real(MISSING_VALUE, c_double)), 'fill')
      end if
   end function def_registry_var

   !---~---
   !   Append records i..j (record_run): the calendar and the live counts, then each variable in
   ! one call, packed over the records and the polygons into one array, record outer, polygon,
   ! then the variable's axis, the fill value past a polygon's live length and for a polygon
   ! without the record. The records share their cohort and patch extents.
   !---~---
   subroutine write_block(files, bufs, t, i, j)
      type(output_files_t),   intent(inout) :: files
      type(output_buffers_t), intent(in)    :: bufs(:)
      integer(ik),            intent(in)    :: t, i, j
      integer(c_int)    :: ncid, rank
      integer(c_size_t) :: t0, st(5), cn(5)
      integer(ik)       :: jj, k, np, p, n, ns, c, m, n_cohort, n_patch, nbase, off, nr, r
      real(c_double), allocatable :: days(:), bnds(:)
      integer(c_int), allocatable :: cal(:,:)   ! (record, year .. second)
      associate (stream => files%stream(t), reg => files%reg)
      ncid = int(stream%ncid, c_int)
      t0 = int(stream%nrec, c_size_t)
      np = size(bufs, kind=ik)
      nr = j - i + 1_ik
      !---~---
      !   The records' cohort and patch extent: the largest live count among the polygons. Past
      ! it, and past a polygon's own count, the growing axes read as the fill value.
      !---~---
      call record_extents(bufs, t, i, n_cohort, n_patch)
      stream%cohort_dim = max(stream%cohort_dim, n_cohort)
      stream%patch_dim  = max(stream%patch_dim,  n_patch)
      !--- calendar (each period's start) + live counts.
      allocate(days(nr), bnds(2_ik * nr), cal(nr, 6))
      do r = 1_ik, nr
         associate (r1 => bufs(first_holder(bufs, t, i + r - 1_ik))%queue(t)%rec(i + r - 1_ik))
            days(r) = days_since(stream%t_ref, r1%t_open)
            bnds(2_ik * r - 1_ik) = days(r)
            bnds(2_ik * r)        = days_since(stream%t_ref, r1%t_close)
            cal(r, :) = int([r1%t_open%year, r1%t_open%month, r1%t_open%day, r1%t_open%hour,              &
                             r1%t_open%minute, r1%t_open%second], c_int)
         end associate
      end do
      call nc_check(nc_put_vara_double(ncid, int(stream%v_time, c_int), [t0], [int(nr, c_size_t)], days),     &
                    'put time')
      call nc_check(nc_put_vara_double(ncid, int(stream%v_time_bnds, c_int), [t0, 0_c_size_t],               &
                                       [int(nr, c_size_t), 2_c_size_t], bnds), 'put time_bnds')
      call put_int_recs(ncid, stream%v_year,  t0, cal(:, 1))
      call put_int_recs(ncid, stream%v_month, t0, cal(:, 2))
      call put_int_recs(ncid, stream%v_day,   t0, cal(:, 3))
      if (stream%v_hour   >= 0_ik) call put_int_recs(ncid, stream%v_hour,   t0, cal(:, 4))
      if (stream%v_minute >= 0_ik) call put_int_recs(ncid, stream%v_minute, t0, cal(:, 5))
      if (stream%v_second >= 0_ik) call put_int_recs(ncid, stream%v_second, t0, cal(:, 6))
      if (stream%has_cohort) call put_count_recs(stream%v_ncohort, .true.)
      if (stream%has_patch)  call put_count_recs(stream%v_npatch,  .false.)

      do jj = 1_ik, reg%nidx(t)
         k = reg%idx_freq(jj, t)
         !--- The variable's values per polygon and record, and the hyperslab: (time, polygon[, axis]).
         n = axis_length(files, reg%var(k), n_cohort, n_patch)
         nbase = n
         if (reg%var(k)%diel) nbase = n / max(files%n_diel, 1_ik)
         if (n <= 0_ik) cycle                       ! no cohort or patch in these records: all fill
         rank = 2_c_int
         st(1:2) = [t0, 0_c_size_t]
         cn(1:2) = [int(nr, c_size_t), int(np, c_size_t)]
         if (reg%var(k)%dim == DIM_SOIL_PATCH) then
            rank = rank + 2_c_int
            st(rank-1:rank) = 0_c_size_t
            cn(rank-1:rank) = [int(n_patch, c_size_t), int(n_soil_layer_max, c_size_t)]
         else if (reg%var(k)%dim == DIM_SOIL) then
            rank = rank + 2_c_int
            st(rank-1:rank) = 0_c_size_t
            cn(rank-1:rank) = [int(files%site_max, c_size_t), int(n_soil_layer_max, c_size_t)]
         else if (reg%var(k)%dim /= DIM_SCALAR) then
            rank = rank + 1_c_int
            st(rank) = 0_c_size_t
            cn(rank) = int(nbase, c_size_t)
         end if
         if (reg%var(k)%diel) then
            rank = rank + 1_c_int
            st(rank) = 0_c_size_t
            cn(rank) = int(files%n_diel, c_size_t)
         end if
         !---~---
         !   The block, record r's polygon p's n values at off = ((r - 1) np + p - 1) n, in the
         ! stream's buffer, which grows to the longest block and is kept: netCDF reads the first
         ! n np nr values.
         !---~---
         if (reg%var(k)%xtype == XTYPE_INT) then
            call reserve_int(stream%kbuf, n * np * nr)
            stream%kbuf(1:n*np*nr) = int(MISSING_INT, c_int)
            do r = 1_ik, nr
               do p = 1_ik, np
                  if (bufs(p)%queue(t)%n < i + r - 1_ik) cycle
                  off = ((r - 1_ik) * np + p - 1_ik) * n
                  associate (rec => bufs(p)%queue(t)%rec(i + r - 1_ik))
                     if (.not. slab_var(reg%var(k))) then
                        stream%kbuf(off + 1_ik) = real_to_int(rec%sval(k), rec%svalid(k))
                     else
                        ns = min(record_length(rec, reg%var(k), k, files%n_diel), n)
                        c = slab_col(rec, k)
                        do m = 1_ik, ns
                           stream%kbuf(off + m) = real_to_int(rec%slab(m, c), rec%slabvalid(m, c))
                        end do
                     end if
                  end associate
               end do
            end do
            call nc_check(nc_put_vara_int(ncid, int(stream%vid(k), c_int), st(1:rank), cn(1:rank), stream%kbuf), &
                          'put '//trim(reg%var(k)%name))
         else
            call reserve_real(stream%xbuf, n * np * nr)
            stream%xbuf(1:n*np*nr) = real(MISSING_VALUE, c_double)
            do r = 1_ik, nr
               do p = 1_ik, np
                  if (bufs(p)%queue(t)%n < i + r - 1_ik) cycle
                  off = ((r - 1_ik) * np + p - 1_ik) * n
                  associate (rec => bufs(p)%queue(t)%rec(i + r - 1_ik))
                     if (.not. slab_var(reg%var(k))) then
                        stream%xbuf(off + 1_ik) = rec%sval(k)
                     else
                        ns = min(record_length(rec, reg%var(k), k, files%n_diel), n)
                        c = slab_col(rec, k)
                        if (ns > 0_ik) stream%xbuf(off + 1_ik:off + ns) = rec%slab(1:ns, c)
                     end if
                  end associate
               end do
            end do
            call nc_check(nc_put_vara_double(ncid, int(stream%vid(k), c_int), st(1:rank), cn(1:rank), stream%xbuf), &
                          'put '//trim(reg%var(k)%name))
         end if
      end do
      stream%nrec = stream%nrec + nr
      end associate

   contains
      !--- The records' live counts, one per polygon; the fill value for a polygon without a record.
      subroutine put_count_recs(vid_ik, cohorts)
         integer(ik), intent(in) :: vid_ik
         logical,     intent(in) :: cohorts
         integer(c_int)    :: counts(np * nr)
         integer(c_size_t) :: st2(2), cn2(2)
         integer(ik)       :: q, rr
         counts = int(MISSING_INT, c_int)
         do rr = 1_ik, nr
            do q = 1_ik, np
               if (bufs(q)%queue(t)%n < i + rr - 1_ik) cycle
               if (cohorts) then
                  counts((rr - 1_ik) * np + q) = int(bufs(q)%queue(t)%rec(i + rr - 1_ik)%n_cohort, c_int)
               else
                  counts((rr - 1_ik) * np + q) = int(bufs(q)%queue(t)%rec(i + rr - 1_ik)%n_patch, c_int)
               end if
            end do
         end do
         st2 = [t0, 0_c_size_t]
         cn2 = [int(nr, c_size_t), int(np, c_size_t)]
         call nc_check(nc_put_vara_int(ncid, int(vid_ik, c_int), st2, cn2, counts), 'put live counts')
      end subroutine put_count_recs
   end subroutine write_block



   !--- Grow a packing buffer to hold at least n values; it keeps what it held only in size.
   subroutine reserve_real(buf, n)
      real(c_double), allocatable, intent(inout) :: buf(:)
      integer(ik),                 intent(in)    :: n
      if (allocated(buf)) then
         if (size(buf, kind=ik) >= n) return
         deallocate(buf)
      end if
      allocate(buf(n))
   end subroutine reserve_real

   subroutine reserve_int(buf, n)
      integer(c_int), allocatable, intent(inout) :: buf(:)
      integer(ik),                 intent(in)    :: n
      if (allocated(buf)) then
         if (size(buf, kind=ik) >= n) return
         deallocate(buf)
      end if
      allocate(buf(n))
   end subroutine reserve_int

   !--- Map a normalized real (with validity) to an int record value (MISSING_INT if invalid).
   pure integer(c_int) function real_to_int(x, valid) result(iv)
      real(wp), intent(in) :: x
      logical,  intent(in) :: valid
      if (valid) then
         iv = int(nint(x, ik), c_int)
      else
         iv = int(MISSING_INT, c_int)
      end if
   end function real_to_int

   !--- One integer calendar variable over records from t0 on.
   subroutine put_int_recs(ncid, vid_ik, t0, vals)
      integer(c_int),    intent(in) :: ncid
      integer(ik),       intent(in) :: vid_ik
      integer(c_size_t), intent(in) :: t0
      integer(c_int),    intent(in) :: vals(:)
      call nc_check(nc_put_vara_int(ncid, int(vid_ik, c_int), [t0], [size(vals, kind=c_size_t)], vals), 'put int rec')
   end subroutine put_int_recs


   !---~---
   !   Drain every polygon's queued records to the per-tier files, in closing order, then empty
   ! the queues; called from the I/O phase at month boundaries, after a failed step and at the
   ! end of the run, so the queues hold one month. Each tier's records go out in runs, one call
   ! per variable for a run (record_run), not one per record.
   ! Record i of tier t is one period across the polygons. A polygon that failed earlier in
   ! the month closed fewer, so the longest queue sets the count and the others get the fill
   ! value: a failure loses no other polygon's month.
   !---~---
   subroutine output_serialize(files, bufs)
      type(output_files_t),   intent(inout) :: files
      type(output_buffers_t), intent(inout) :: bufs(:)
      integer(ik) :: t, i, j, p, nrec
      if (.not. files%enabled) return
      call write_order(files, bufs)                 ! each cohort record in its month's end order
      do t = 1_ik, N_FREQ
         nrec = 0_ik
         do p = 1_ik, size(bufs, kind=ik)
            nrec = max(nrec, bufs(p)%queue(t)%n)
         end do
         i = 1_ik
         do while (i <= nrec)
            j = record_run(files, bufs, t, i, nrec)
            call write_records(files, bufs, t, i, j)
            i = j + 1_ik
         end do
         do p = 1_ik, size(bufs, kind=ik)
            bufs(p)%queue(t)%n = 0_ik
         end do
      end do
   end subroutine output_serialize

   !---~---
   !   End of run: optionally close every polygon's final partial windows (the FAST tier's too)
   ! and write them, then close the files.
   !---~---
   subroutine output_close(files, bufs, flush_partial)
      type(output_files_t),   intent(inout) :: files
      type(output_buffers_t), intent(inout) :: bufs(:)
      logical, optional,      intent(in)    :: flush_partial
      logical     :: fp
      integer(ik) :: t, p
      if (.not. files%enabled) return
      fp = .true.
      if (present(flush_partial)) fp = flush_partial
      if (fp) then
         do p = 1_ik, size(bufs, kind=ik)
            do t = 1_ik, N_FREQ
               if (bufs(p)%has_data(t)) call close_tier(files, bufs(p), t)
            end do
         end do
         call output_serialize(files, bufs)
      end if
      do t = 1_ik, N_FREQ
         call stream_close_file(files%stream(t))
      end do
   end subroutine output_close

end module ed_output_stream
