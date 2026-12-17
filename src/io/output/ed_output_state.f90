! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_output_state -- the diagnostic output's running state, in the state file. A diagnostic
! period (a day, a month, a year) is reduced as the run goes and written when it closes, so a
! state file written inside one needs the period's sums, and the periods already closed but not
! yet written, for a restarted run to write the files the run that wrote the state would have
! (docs/science/diagnostics.md §4, Restarting). The groups are added to a state file after the
! model's own state (ed_init_restart) and are named by tier, `output_<F|D|M|Y>_*`:
!   - `output_<tier>_layout` (a global attribute): the tier's variables, their axes and
!     reductions, and the settings the reductions depend on, so a restart recognises the
!     configuration that wrote them;
!   - the tier's open period, if one is open: when it opened and when its last step ended, and,
!     per variable, its sums, weights and sample counts, the slab ones packed variable after
!     variable (`open`, `clock`, `scalar`, `nsamp`, `n_slab`, `slab`, `wsum_slab`, `hits`);
!   - the tier's closed records awaiting the writer (`nrec`, `rec_*`);
!   - the month's cohort order (`output_month_id`), which every cohort slot of the open
!     periods and the queued records refers to, and the fast steps counted, which sets where
!     the sub-daily tier closes (`output_fast_step_total`);
!   - `output_time_origin` (a global attribute): the start of the run whose files these are.
! A tier with nothing open and nothing queued stores nothing; a state file whose run is about
! to write its partial periods (the run's last) stores only the origin. The sub-daily tier's
! staging, which belongs to one slow step, is not stored. The unit of a group is a polygon's
! row, as in the rest of the file.
!---~---
module ed_output_state
   use iso_c_binding,       only : c_int, c_size_t, c_char
   use ed_kinds,            only : wp, ik
   use ed_time,             only : ed_time_t, time_to_string, string_to_time
   use ed_constants,        only : n_soil_layer_max
   use ed_netcdf_c,         only : cstr, nc_check, nc_close, nc_enddef, nc_get_att_text_f, nc_get_vara_double,         &
                                   nc_get_vara_int, nc_inq_attlen, nc_inq_dimid, nc_inq_dimlen, nc_inq_varid_f,       &
                                   nc_open_f, nc_put_vara_double, nc_put_vara_int, nc_redef, NC_DOUBLE, NC_GLOBAL,   &
                                   NC_INT, NC_NOERR, NC_NOWRITE, NC_WRITE, nc_def_dim_f
   use ed_netcdf_write,     only : define_var, put_global_text, RESTART_DEFLATE
   use ed_output_params,    only : N_FREQ, TIER_FAST, freq_letter
   use ed_output_types,     only : output_files_t, output_buffers_t, slab_col, slab_var, record_length
   use ed_state_reduce,     only : MISSING_VALUE
   use ed_output_integrate, only : queue_pending
   implicit none
   private

   public :: output_state_write, output_state_read, tier_layout

   !--- The two clocks a group holds (year, month, day, hour, minute, second, twice) and a pair of values.
   integer(ik), parameter :: N_CLOCK = 12_ik, N_PAIR = 2_ik

   !--- How much of a tier a state file holds: the sizes of its dimensions.
   type :: tier_plan_t
      logical     :: store = .false.   ! a polygon has an open period or a queued record
      integer(ik) :: nvar  = 0_ik      ! the tier's live variables
      integer(ik) :: pool  = 1_ik      ! the longest packed run of open slabs of any polygon
      integer(ik) :: nrec  = 1_ik      ! the most records any polygon has queued
      integer(ik) :: ncoh  = 1_ik      ! the most cohorts a queued record has
      integer(ik) :: vals  = 1_ik      ! the longest packed run of slabs of any queued record
   end type tier_plan_t

contains

   !---~---
   !   0. WHAT A TIER IS: its layout text, the same in the file that wrote it and in a run that
   !    reads it only if the reductions would be the same
   !---~---

   !---~---
   !   A tier's layout: the settings its reductions and files depend on, then each live
   ! variable as name/axis/reduction/diel. Two runs fold and close a tier's periods alike when
   ! these are equal.
   !---~---
   function tier_layout(files, t) result(s)
      type(output_files_t), intent(in) :: files
      integer(ik),          intent(in) :: t
      character(len=:), allocatable :: s
      integer(ik) :: j, k
      s = 'diel_bins='//itext(files%n_diel)//';file_chunk='//itext(files%file_chunk(t))//';pft='//             &
          itext(files%diag%n_pft)//';size_classes='//itext(files%diag%n_diameter_class)//';cohort_max='//       &
          itext(files%cohort_max)//';patch_max='//itext(files%patch_max)//';sites='//itext(files%site_max)//';'
      if (t == TIER_FAST) s = s//'fast_interval_steps='//itext(files%fast_interval_steps)//';'
      do j = 1_ik, files%reg%nidx(t)
         k = files%reg%idx_freq(j, t)
         associate (v => files%reg%var(k))
            s = s//trim(v%name)//'/'//itext(v%dim)//'/'//itext(v%agg)//'/'//itext(merge(1_ik, 0_ik, v%diel))//';'
         end associate
      end do
   end function tier_layout

   pure function itext(n) result(s)
      integer(ik), intent(in) :: n
      character(len=:), allocatable :: s
      character(len=24) :: buf
      write(buf, '(i0)') n
      s = trim(buf)
   end function itext

   !--- The first place two layouts differ, in words (an item is what lies between semicolons).
   function first_difference(from_file, from_run) result(why)
      character(len=*), intent(in) :: from_file, from_run
      character(len=:), allocatable :: why
      integer(ik) :: a, b, ea, eb
      a = 1_ik
      b = 1_ik
      do while (a <= len(from_file) .or. b <= len(from_run))
         ea = int(index(from_file(min(a, len(from_file) + 1_ik):), ';'), ik)
         eb = int(index(from_run(min(b, len(from_run) + 1_ik):), ';'), ik)
         ea = merge(a + ea - 1_ik, len(from_file), ea > 0_ik)
         eb = merge(b + eb - 1_ik, len(from_run), eb > 0_ik)
         if (from_file(min(a, len(from_file) + 1_ik):ea) /= from_run(min(b, len(from_run) + 1_ik):eb)) then
            why = 'the file has "'//from_file(min(a, len(from_file) + 1_ik):ea)//'" where this run has "'//       &
                  from_run(min(b, len(from_run) + 1_ik):eb)//'"'
            return
         end if
         a = ea + 1_ik
         b = eb + 1_ik
      end do
      why = 'the layouts are the same'
   end function first_difference

   !--- The tier's dimension names and the sizes a file needs for what the polygons hold.
   function plan_tier(files, bufs, t) result(plan)
      type(output_files_t),   intent(in) :: files
      type(output_buffers_t), intent(in) :: bufs(:)
      integer(ik),            intent(in) :: t
      type(tier_plan_t) :: plan
      integer(ik) :: p, j, k, r, pool, vals
      plan%nvar = files%reg%nidx(t)
      do p = 1_ik, size(bufs, kind=ik)
         if (bufs(p)%has_data(t)) then
            plan%store = .true.
            pool = 0_ik
            do j = 1_ik, plan%nvar
               k = files%reg%idx_freq(j, t)
               if (slab_var(files%reg%var(k))) pool = pool + bufs(p)%buf(k,t)%n_slab
            end do
            plan%pool = max(plan%pool, pool)
         end if
         if (bufs(p)%queue(t)%n > 0_ik) plan%store = .true.
         plan%nrec = max(plan%nrec, bufs(p)%queue(t)%n)
         do r = 1_ik, bufs(p)%queue(t)%n
            associate (rec => bufs(p)%queue(t)%rec(r))
               plan%ncoh = max(plan%ncoh, rec%n_cohort)
               vals = 0_ik
               do j = 1_ik, plan%nvar
                  k = files%reg%idx_freq(j, t)
                  if (slab_var(files%reg%var(k))) vals = vals + record_length(rec, files%reg%var(k), k, files%n_diel)
               end do
               plan%vals = max(plan%vals, vals)
            end associate
         end do
      end do
   end function plan_tier

   !---~---
   !   1. WRITING
   !---~---

   !---~---
   !   Add the output's groups to the state file `path`, once its model state is written
   ! (restart_file_close). `open_periods` is .false. for the file a run ends with: it writes the
   ! partial periods itself, so a restart from the file starts new ones.
   !---~---
   subroutine output_state_write(path, files, bufs, open_periods)
      character(len=*),       intent(in) :: path
      type(output_files_t),   intent(in) :: files
      type(output_buffers_t), intent(in) :: bufs(:)
      logical,                intent(in) :: open_periods
      type(tier_plan_t) :: plan(N_FREQ)
      integer(c_int)    :: ncid
      integer(ik)       :: t, p, month_slots
      if (.not. files%enabled) return
      call nc_check(nc_open_f(path, NC_WRITE, ncid), 'output state open '//trim(path))
      call nc_check(nc_redef(ncid), 'output state redef')
      call put_global_text(ncid, 'output_time_origin', time_to_string(files%t_ref))
      if (open_periods) then
         do t = 1_ik, N_FREQ
            if (files%reg%nidx(t) > 0_ik) plan(t) = plan_tier(files, bufs, t)
         end do
      end if
      if (any(plan%store)) then
         month_slots = 1_ik
         do p = 1_ik, size(bufs, kind=ik)
            month_slots = max(month_slots, bufs(p)%n_month)
         end do
         call define_group(ncid, files, plan, month_slots)
      end if
      call nc_check(nc_enddef(ncid), 'output state enddef')
      if (any(plan%store)) then
         do p = 1_ik, size(bufs, kind=ik)
            call put_polygon(ncid, files, bufs(p), plan, p)
         end do
      end if
      call nc_check(nc_close(ncid), 'output state close')
   end subroutine output_state_write

   !--- Define the groups: the dimensions and variables of every tier that stores something.
   subroutine define_group(ncid, files, plan, month_slots)
      integer(c_int),       intent(in) :: ncid
      type(output_files_t), intent(in) :: files
      type(tier_plan_t),    intent(in) :: plan(:)
      integer(ik),          intent(in) :: month_slots
      integer(c_int) :: d_pol, d_clock, d_pair, d_slot
      integer(ik)    :: t
      d_pol = dim_id(ncid, 'polygon')
      call nc_check(nc_def_dim_f(ncid, 'output_clock', int(N_CLOCK, c_size_t), d_clock), 'output dim clock')
      call nc_check(nc_def_dim_f(ncid, 'output_pair', int(N_PAIR, c_size_t), d_pair), 'output dim pair')
      call nc_check(nc_def_dim_f(ncid, 'output_month_slot', int(month_slots, c_size_t), d_slot), 'output dim slot')
      call def_out(ncid, 'output_n_month', [d_pol], [1_c_size_t], NC_INT,                                         &
                   'cohorts in the month''s order (the output''s slots of the open periods)')
      call def_out(ncid, 'output_month_id', [d_pol, d_slot], [1_c_size_t, int(month_slots, c_size_t)], NC_INT,    &
                   'the month''s cohort ids, in the order the open periods hold them')
      call def_out(ncid, 'output_fast_step_total', [d_pol], [1_c_size_t], NC_INT,                                 &
                   'fast sub-steps the output has folded (where the sub-daily tier closes)')
      do t = 1_ik, N_FREQ
         if (plan(t)%store) call define_tier(ncid, files, plan(t), t, d_pol, d_clock, d_pair)
      end do
   end subroutine define_group

   subroutine define_tier(ncid, files, plan, t, d_pol, d_clock, d_pair)
      integer(c_int),       intent(in) :: ncid, d_pol, d_clock, d_pair
      type(output_files_t), intent(in) :: files
      type(tier_plan_t),    intent(in) :: plan
      integer(ik),          intent(in) :: t
      character(len=:), allocatable :: pre
      integer(c_int) :: d_var, d_pool, d_rec, d_coh, d_vals
      pre = 'output_'//freq_letter(files%stream(t)%freq)//'_'
      call put_global_text(ncid, pre//'layout', tier_layout(files, t))
      call nc_check(nc_def_dim_f(ncid, pre//'var', int(max(plan%nvar, 1_ik), c_size_t), d_var), 'output dim var')
      call nc_check(nc_def_dim_f(ncid, pre//'pool', int(plan%pool, c_size_t), d_pool), 'output dim pool')
      call nc_check(nc_def_dim_f(ncid, pre//'rec', int(plan%nrec, c_size_t), d_rec), 'output dim rec')
      call nc_check(nc_def_dim_f(ncid, pre//'cohort', int(plan%ncoh, c_size_t), d_coh), 'output dim cohort')
      call nc_check(nc_def_dim_f(ncid, pre//'vals', int(plan%vals, c_size_t), d_vals), 'output dim vals')
      !--- The open period.
      call def_out(ncid, pre//'open', [d_pol], [1_c_size_t], NC_INT, 'the tier has an open period (1) or not (0)')
      call def_out(ncid, pre//'clock', [d_pol, d_clock], [1_c_size_t, int(N_CLOCK, c_size_t)], NC_INT,                  &
                   'the open period''s start and the end of its last step: year, month, day, hour, minute, second')
      call def_out(ncid, pre//'scalar', [d_pol, d_var, d_pair], [1_c_size_t, int(max(plan%nvar, 1_ik), c_size_t), &
                   int(N_PAIR, c_size_t)], NC_DOUBLE, 'each variable''s running sum and weight')
      call def_out(ncid, pre//'nsamp', [d_pol, d_var], [1_c_size_t, int(max(plan%nvar, 1_ik), c_size_t)], NC_INT,          &
                   'each variable''s equal-weight sample count')
      call def_out(ncid, pre//'n_slab', [d_pol, d_var], [1_c_size_t, int(max(plan%nvar, 1_ik), c_size_t)], NC_INT,         &
                   'each variable''s live slots (the slab variables'' entries of the packed slabs)')
      call def_out(ncid, pre//'slab', [d_pol, d_pool], [1_c_size_t, int(plan%pool, c_size_t)], NC_DOUBLE,                 &
                   'the open period''s slab sums, variable after variable')
      call def_out(ncid, pre//'wsum_slab', [d_pol, d_pool], [1_c_size_t, int(plan%pool, c_size_t)], NC_DOUBLE,            &
                   'the open period''s slab weights')
      call def_out(ncid, pre//'hits', [d_pol, d_pool], [1_c_size_t, int(plan%pool, c_size_t)], NC_INT,                    &
                   'the open period''s slab sample counts')
      !--- The closed records awaiting the writer.
      call def_out(ncid, pre//'nrec', [d_pol], [1_c_size_t], NC_INT, 'closed records awaiting the writer')
      call def_out(ncid, pre//'rec_clock', [d_pol, d_rec, d_clock], [1_c_size_t, 1_c_size_t, int(N_CLOCK, c_size_t)],     &
                   NC_INT, 'each queued record''s start and the end of its last step')
      call def_out(ncid, pre//'rec_count', [d_pol, d_rec, d_pair], [1_c_size_t, 1_c_size_t, int(N_PAIR, c_size_t)],       &
                   NC_INT, 'each queued record''s live cohorts and patches')
      call def_out(ncid, pre//'rec_cohort_id', [d_pol, d_rec, d_coh], [1_c_size_t, 1_c_size_t, int(plan%ncoh, c_size_t)], &
                   NC_INT, 'each queued record''s cohort ids, in its own order')
      call def_out(ncid, pre//'rec_sval', [d_pol, d_rec, d_var], [1_c_size_t, 1_c_size_t, int(max(plan%nvar, 1_ik), c_size_t)], &
                   NC_DOUBLE, 'each queued record''s scalar values')
      call def_out(ncid, pre//'rec_svalid', [d_pol, d_rec, d_var], [1_c_size_t, 1_c_size_t, int(max(plan%nvar, 1_ik), c_size_t)], &
                   NC_INT, 'whether each scalar value is one (1) or a gap (0)')
      call def_out(ncid, pre//'rec_len', [d_pol, d_rec, d_var], [1_c_size_t, 1_c_size_t, int(max(plan%nvar, 1_ik), c_size_t)], &
                   NC_INT, 'each queued record''s length of each slab variable''s entries')
      call def_out(ncid, pre//'rec_slab', [d_pol, d_rec, d_vals], [1_c_size_t, 1_c_size_t, int(plan%vals, c_size_t)],     &
                   NC_DOUBLE, 'each queued record''s slab values, variable after variable')
      call def_out(ncid, pre//'rec_slabvalid', [d_pol, d_rec, d_vals], [1_c_size_t, 1_c_size_t, int(plan%vals, c_size_t)], &
                   NC_INT, 'whether each slab value is one (1) or a gap (0)')
   end subroutine define_tier

   !--- One variable of the output groups: deflated, a polygon's row to a chunk like the rest of the file.
   subroutine def_out(ncid, name, dims, chunk, xtype, lname)
      integer(c_int),    intent(in) :: ncid, xtype, dims(:)
      integer(c_size_t), intent(in) :: chunk(:)
      character(len=*),  intent(in) :: name, lname
      integer(c_int) :: v
      call define_var(ncid, name, xtype, dims, v, long_name=lname, chunk=chunk, deflate=RESTART_DEFLATE)
   end subroutine def_out

   !--- One polygon's row of every group.
   subroutine put_polygon(ncid, files, bufs, plan, p)
      integer(c_int),         intent(in) :: ncid
      type(output_files_t),   intent(in) :: files
      type(output_buffers_t), intent(in) :: bufs
      type(tier_plan_t),      intent(in) :: plan(:)
      integer(ik),            intent(in) :: p
      integer(ik) :: t
      call put_ints(ncid, 'output_n_month', p, [bufs%n_month])
      if (bufs%n_month > 0_ik) call put_ints(ncid, 'output_month_id', p, bufs%month_id(1:bufs%n_month))
      call put_ints(ncid, 'output_fast_step_total', p, [bufs%fast_step_total])
      do t = 1_ik, N_FREQ
         if (plan(t)%store) call put_tier(ncid, files, bufs, plan(t), t, p)
      end do
   end subroutine put_polygon

   subroutine put_tier(ncid, files, bufs, plan, t, p)
      integer(c_int),         intent(in) :: ncid
      type(output_files_t),   intent(in) :: files
      type(output_buffers_t), intent(in) :: bufs
      type(tier_plan_t),      intent(in) :: plan
      integer(ik),            intent(in) :: t, p
      character(len=:), allocatable :: pre
      real(wp)    :: scalar(N_PAIR, max(plan%nvar, 1_ik))
      integer(ik) :: nsamp(max(plan%nvar, 1_ik)), n_slab(max(plan%nvar, 1_ik))
      real(wp), allocatable    :: slab(:), wsum(:)
      integer(ik), allocatable :: hits(:)
      integer(ik) :: j, k, off, n
      pre = 'output_'//freq_letter(files%stream(t)%freq)//'_'
      call put_ints(ncid, pre//'open', p, [merge(1_ik, 0_ik, bufs%has_data(t))])
      if (bufs%has_data(t)) then
         allocate(slab(plan%pool), wsum(plan%pool), hits(plan%pool))
         slab = 0.0_wp
         wsum = 0.0_wp
         hits = 0_ik
         scalar = 0.0_wp
         nsamp = 0_ik
         n_slab = 0_ik
         off = 0_ik
         do j = 1_ik, plan%nvar
            k = files%reg%idx_freq(j, t)
            associate (buf => bufs%buf(k,t))
               scalar(:, j) = [buf%scal, buf%wsum]
               nsamp(j) = buf%nsamp
               if (slab_var(files%reg%var(k))) then
                  n = buf%n_slab
                  n_slab(j) = n
                  slab(off + 1_ik:off + n) = buf%slab(1:n)
                  wsum(off + 1_ik:off + n) = buf%wsum_slab(1:n)
                  hits(off + 1_ik:off + n) = buf%hits(1:n)
                  off = off + n
               end if
            end associate
         end do
         call put_ints(ncid, pre//'clock', p, [clock_of(bufs%t_open(t)), clock_of(bufs%t_last(t))])
         call put_reals(ncid, pre//'scalar', p, reshape(scalar, [size(scalar)]), [1_ik, plan%nvar, N_PAIR])
         call put_ints(ncid, pre//'nsamp', p, nsamp(1:plan%nvar))
         call put_ints(ncid, pre//'n_slab', p, n_slab(1:plan%nvar))
         call put_reals(ncid, pre//'slab', p, slab)
         call put_reals(ncid, pre//'wsum_slab', p, wsum)
         call put_ints(ncid, pre//'hits', p, hits)
      end if
      call put_ints(ncid, pre//'nrec', p, [bufs%queue(t)%n])
      call put_records(ncid, files, bufs, plan, t, p, pre)
   end subroutine put_tier

   !--- The queued records of a polygon, one record at a time.
   subroutine put_records(ncid, files, bufs, plan, t, p, pre)
      integer(c_int),         intent(in) :: ncid
      type(output_files_t),   intent(in) :: files
      type(output_buffers_t), intent(in) :: bufs
      type(tier_plan_t),      intent(in) :: plan
      integer(ik),            intent(in) :: t, p
      character(len=*),       intent(in) :: pre
      real(wp)    :: sval(max(plan%nvar, 1_ik)), vals(plan%vals)
      integer(ik) :: svalid(max(plan%nvar, 1_ik)), rlen(max(plan%nvar, 1_ik)), vvalid(plan%vals), cid(plan%ncoh)
      integer(ik) :: r, j, k, c, n, off
      do r = 1_ik, bufs%queue(t)%n
         associate (rec => bufs%queue(t)%rec(r))
            sval = MISSING_VALUE
            svalid = 0_ik
            rlen = 0_ik
            vals = MISSING_VALUE
            vvalid = 0_ik
            cid = 0_ik
            if (rec%n_cohort > 0_ik) cid(1:rec%n_cohort) = rec%cohort_id(1:rec%n_cohort)
            off = 0_ik
            do j = 1_ik, plan%nvar
               k = files%reg%idx_freq(j, t)
               if (slab_var(files%reg%var(k))) then
                  n = record_length(rec, files%reg%var(k), k, files%n_diel)
                  c = slab_col(rec, k)
                  rlen(j) = n
                  if (n > 0_ik) then
                     vals(off + 1_ik:off + n) = rec%slab(1:n, c)
                     vvalid(off + 1_ik:off + n) = merge(1_ik, 0_ik, rec%slabvalid(1:n, c))
                  end if
                  off = off + n
               else
                  sval(j) = rec%sval(k)
                  svalid(j) = merge(1_ik, 0_ik, rec%svalid(k))
               end if
            end do
            call put_ints(ncid, pre//'rec_clock', p, [clock_of(rec%t_open), clock_of(rec%t_close)], item=r)
            call put_ints(ncid, pre//'rec_count', p, [rec%n_cohort, rec%n_patch], item=r)
            call put_ints(ncid, pre//'rec_cohort_id', p, cid, item=r)
            call put_reals(ncid, pre//'rec_sval', p, sval(1:plan%nvar), item=r)
            call put_ints(ncid, pre//'rec_svalid', p, svalid(1:plan%nvar), item=r)
            call put_ints(ncid, pre//'rec_len', p, rlen(1:plan%nvar), item=r)
            call put_reals(ncid, pre//'rec_slab', p, vals, item=r)
            call put_ints(ncid, pre//'rec_slabvalid', p, vvalid, item=r)
         end associate
      end do
   end subroutine put_records

   !---~---
   !   2. READING
   !---~---

   !---~---
   !   Restore the output's running state from the state file `path`, polygon p from row slot(p),
   ! into the buffers attach_output made. A tier whose layout in the file is the run's gets its
   ! open period and queued records back; one whose layout differs gets nothing, and one message
   ! names it and the difference. The run's time origin becomes the file's, when it has one.
   ! `start` is where the run begins, for the message.
   !---~---
   subroutine output_state_read(path, files, bufs, slot, start)
      character(len=*),       intent(in)    :: path
      type(output_files_t),   intent(inout) :: files
      type(output_buffers_t), intent(inout) :: bufs(:)
      integer(ik),            intent(in)    :: slot(:)
      type(ed_time_t),        intent(in)    :: start
      character(len=:), allocatable :: from_file, from_run, msg, origin, reason
      logical        :: matched(N_FREQ), any_match, ok
      type(ed_time_t) :: base
      integer(c_int) :: ncid
      integer(ik)    :: t, p
      if (.not. files%enabled) return
      if (nc_open_f(path, NC_NOWRITE, ncid) /= NC_NOERR) return
      origin = text_attribute(ncid, 'output_time_origin')
      if (len(origin) > 0) then
         call string_to_time(origin, base, ok)
         if (ok) files%t_ref = base
      end if
      matched = .false.
      msg = ''
      do t = 1_ik, N_FREQ
         from_file = text_attribute(ncid, 'output_'//freq_letter(files%stream(t)%freq)//'_layout')
         if (len(from_file) == 0) cycle
         from_run = ''
         if (files%reg%nidx(t) > 0_ik) from_run = tier_layout(files, t)
         if (from_file == from_run) then
            matched(t) = .true.
         else
            reason = 'this run does not write it'
            if (len(from_run) > 0) reason = first_difference(from_file, from_run)
            msg = msg//' '//tier_name(t)//' ('//reason//');'
         end if
      end do
      any_match = any(matched)
      if (any_match) then
         do p = 1_ik, size(bufs, kind=ik)
            call get_polygon(ncid, files, bufs(p), matched, slot(p))
         end do
      end if
      if (len(msg) > 0) write(*,'(5a)') ' output: the state file holds open output periods that do not match this '//   &
            'run''s [output] settings:', msg(1:len(msg) - 1), '. The tiers it names drop them and start a partial '//     &
            'record at ', time_to_string(start), '; the other tiers continue their periods.'
      call nc_check(nc_close(ncid), 'output state close (read)')
   end subroutine output_state_read

   !--- One polygon's row, into its buffers, for the tiers whose layouts match.
   subroutine get_polygon(ncid, files, bufs, matched, row)
      integer(c_int),         intent(in)    :: ncid
      type(output_files_t),   intent(in)    :: files
      type(output_buffers_t), intent(inout) :: bufs
      logical,                intent(in)    :: matched(:)
      integer(ik),            intent(in)    :: row
      integer(ik) :: n(1), t, slots
      call get_ints(ncid, 'output_n_month', row, n)
      bufs%n_month = n(1)
      if (bufs%n_month > 0_ik) then
         slots = 0_ik
         if (allocated(bufs%month_id)) slots = size(bufs%month_id, kind=ik)
         if (bufs%n_month > slots) error stop 'ed_output_state: the state file''s month order is longer than the run''s cohort_max'
         call get_ints(ncid, 'output_month_id', row, bufs%month_id(1:bufs%n_month))
      end if
      call get_ints(ncid, 'output_fast_step_total', row, n)
      bufs%fast_step_total = n(1)
      do t = 1_ik, N_FREQ
         if (matched(t)) call get_tier(ncid, files, bufs, t, row)
      end do
   end subroutine get_polygon

   subroutine get_tier(ncid, files, bufs, t, row)
      integer(c_int),         intent(in)    :: ncid
      type(output_files_t),   intent(in)    :: files
      type(output_buffers_t), intent(inout) :: bufs
      integer(ik),            intent(in)    :: t, row
      character(len=:), allocatable :: pre
      integer(ik) :: nvar, pool, j, k, off, n, nopen(1), clock(N_CLOCK)
      real(wp),    allocatable :: scalar(:), slab(:), wsum(:)
      integer(ik), allocatable :: nsamp(:), n_slab(:), hits(:)
      pre = 'output_'//freq_letter(files%stream(t)%freq)//'_'
      nvar = files%reg%nidx(t)
      call get_ints(ncid, pre//'open', row, nopen)
      if (nopen(1) == 1_ik) then
         pool = dim_length(ncid, pre//'pool')
         allocate(scalar(N_PAIR * nvar), nsamp(nvar), n_slab(nvar), slab(pool), wsum(pool), hits(pool))
         call get_ints(ncid, pre//'clock', row, clock)
         bufs%t_open(t) = time_of(clock(1:6))
         bufs%t_last(t) = time_of(clock(7:12))
         call get_reals(ncid, pre//'scalar', row, scalar, shape=[1_ik, nvar, N_PAIR])
         call get_ints(ncid, pre//'nsamp', row, nsamp)
         call get_ints(ncid, pre//'n_slab', row, n_slab)
         call get_reals(ncid, pre//'slab', row, slab)
         call get_reals(ncid, pre//'wsum_slab', row, wsum)
         call get_ints(ncid, pre//'hits', row, hits)
         off = 0_ik
         do j = 1_ik, nvar
            k = files%reg%idx_freq(j, t)
            associate (buf => bufs%buf(k,t))
               buf%scal = scalar(N_PAIR * (j - 1_ik) + 1_ik)
               buf%wsum = scalar(N_PAIR * (j - 1_ik) + 2_ik)
               buf%nsamp = nsamp(j)
               if (slab_var(files%reg%var(k))) then
                  n = n_slab(j)
                  if (n > size(buf%slab, kind=ik)) error stop 'ed_output_state: a stored slab is longer than the run''s'
                  buf%n_slab = n
                  buf%slab(1:n) = slab(off + 1_ik:off + n)
                  buf%wsum_slab(1:n) = wsum(off + 1_ik:off + n)
                  buf%hits(1:n) = hits(off + 1_ik:off + n)
                  off = off + n
               end if
            end associate
         end do
         bufs%has_data(t) = .true.
      end if
      call get_records(ncid, files, bufs, t, row, pre)
   end subroutine get_tier

   !--- The queued records of a polygon, each rebuilt in the tier's scratch record and queued as close_tier queues one.
   subroutine get_records(ncid, files, bufs, t, row, pre)
      integer(c_int),         intent(in)    :: ncid
      type(output_files_t),   intent(in)    :: files
      type(output_buffers_t), intent(inout) :: bufs
      integer(ik),            intent(in)    :: t, row
      character(len=*),       intent(in)    :: pre
      integer(ik) :: nrec(1), nvar, ncoh, vals, r, j, k, c, n, off, rows, clock(N_CLOCK), count(N_PAIR)
      real(wp),    allocatable :: sval(:), slab(:)
      integer(ik), allocatable :: svalid(:), rlen(:), slabvalid(:), cid(:)
      call get_ints(ncid, pre//'nrec', row, nrec)
      if (nrec(1) <= 0_ik) return
      nvar = files%reg%nidx(t)
      ncoh = dim_length(ncid, pre//'cohort')
      vals = dim_length(ncid, pre//'vals')
      allocate(sval(nvar), svalid(nvar), rlen(nvar), slab(vals), slabvalid(vals), cid(ncoh))
      associate (pr => bufs%pending(t))
         do r = 1_ik, nrec(1)
            call get_ints(ncid, pre//'rec_clock', row, clock, item=r)
            call get_ints(ncid, pre//'rec_count', row, count, item=r)
            call get_ints(ncid, pre//'rec_cohort_id', row, cid, item=r)
            call get_reals(ncid, pre//'rec_sval', row, sval, item=r)
            call get_ints(ncid, pre//'rec_svalid', row, svalid, item=r)
            call get_ints(ncid, pre//'rec_len', row, rlen, item=r)
            call get_reals(ncid, pre//'rec_slab', row, slab, item=r)
            call get_ints(ncid, pre//'rec_slabvalid', row, slabvalid, item=r)
            pr%used = .true.
            pr%freq = ishft(1_ik, t - 1_ik)
            pr%t_open = time_of(clock(1:6))
            pr%t_close = time_of(clock(7:12))
            pr%n_cohort = count(1)
            pr%n_patch = count(2)
            if (pr%n_cohort > 0_ik) then
               if (.not. allocated(pr%cohort_id)) allocate(pr%cohort_id(files%cohort_max))
               pr%cohort_id(1:pr%n_cohort) = cid(1:pr%n_cohort)
            end if
            pr%sval = MISSING_VALUE
            pr%svalid = .false.
            pr%nslab = 0_ik
            !--- The rows a record copies: what the longest variable holds, or a patch's soil layers.
            rows = min(size(pr%slab, 1, kind=ik), max(maxval(rlen), pr%n_patch * n_soil_layer_max * files%n_diel))
            pr%slab(1:rows, :) = MISSING_VALUE
            pr%slabvalid(1:rows, :) = .false.
            off = 0_ik
            do j = 1_ik, nvar
               k = files%reg%idx_freq(j, t)
               if (slab_var(files%reg%var(k))) then
                  n = rlen(j)
                  c = slab_col(pr, k)
                  pr%nslab(k) = n
                  if (n > size(pr%slab, 1, kind=ik)) error stop 'ed_output_state: a stored record is longer than the run''s'
                  pr%slab(1:n, c) = slab(off + 1_ik:off + n)
                  pr%slabvalid(1:n, c) = slabvalid(off + 1_ik:off + n) == 1_ik
                  off = off + n
               else
                  pr%sval(k) = sval(j)
                  pr%svalid(k) = svalid(j) == 1_ik
               end if
            end do
            call queue_pending(files, bufs, t)
            pr%used = .false.
         end do
      end associate
   end subroutine get_records

   !---~---
   !   3. SMALL PIECES: clocks, names, and a polygon's row of a variable
   !---~---

   pure function clock_of(t) result(c)
      type(ed_time_t), intent(in) :: t
      integer(ik) :: c(6)
      c = [t%year, t%month, t%day, t%hour, t%minute, t%second]
   end function clock_of

   pure function time_of(c) result(t)
      integer(ik), intent(in) :: c(6)
      type(ed_time_t) :: t
      t = ed_time_t(year=c(1), month=c(2), day=c(3), hour=c(4), minute=c(5), second=c(6))
   end function time_of

   function tier_name(t) result(s)
      integer(ik), intent(in) :: t
      character(len=:), allocatable :: s
      select case (t)
      case (1_ik)
         s = 'sub-daily'
      case (2_ik)
         s = 'daily'
      case (3_ik)
         s = 'monthly'
      case default
         s = 'annual'
      end select
   end function tier_name

   integer(c_int) function dim_id(ncid, name) result(id)
      integer(c_int),   intent(in) :: ncid
      character(len=*), intent(in) :: name
      character(kind=c_char) :: cname(len_trim(name) + 1)
      cname = cstr(name)
      call nc_check(nc_inq_dimid(ncid, cname, id), 'output dim '//name)
   end function dim_id

   integer(ik) function dim_length(ncid, name) result(n)
      integer(c_int),   intent(in) :: ncid
      character(len=*), intent(in) :: name
      integer(c_size_t) :: length
      call nc_check(nc_inq_dimlen(ncid, dim_id(ncid, name), length), 'output dimlen '//name)
      n = int(length, ik)
   end function dim_length

   !--- A global text attribute, '' when the file has none.
   function text_attribute(ncid, name) result(text)
      integer(c_int),   intent(in) :: ncid
      character(len=*), intent(in) :: name
      character(len=:), allocatable :: text
      character(kind=c_char) :: cname(len_trim(name) + 1)
      integer(c_size_t) :: alen
      cname = cstr(name)
      text = ''
      if (nc_inq_attlen(ncid, NC_GLOBAL, cname, alen) /= NC_NOERR) return
      text = repeat(' ', int(alen, ik))
      call nc_check(nc_get_att_text_f(ncid, NC_GLOBAL, name, text), 'output attribute '//name)
   end function text_attribute

   !--- Where polygon `row`'s values of a variable sit: its row, then record `item` if given, then n values.
   subroutine row_window(row, n, item, st, ct, nd)
      integer(ik),           intent(in)  :: row, n
      integer(ik), optional, intent(in)  :: item
      integer(c_size_t),     intent(out) :: st(4), ct(4)
      integer,               intent(out) :: nd
      nd = 1
      st(1) = int(row - 1_ik, c_size_t)
      ct(1) = 1_c_size_t
      if (present(item)) then
         nd = nd + 1
         st(nd) = int(item - 1_ik, c_size_t)
         ct(nd) = 1_c_size_t
      end if
      nd = nd + 1
      st(nd) = 0_c_size_t
      ct(nd) = int(max(n, 1_ik), c_size_t)
   end subroutine row_window

   subroutine put_ints(ncid, name, row, x, item)
      integer(c_int),        intent(in) :: ncid
      character(len=*),      intent(in) :: name
      integer(ik),           intent(in) :: row, x(:)
      integer(ik), optional, intent(in) :: item
      integer(c_size_t) :: st(4), ct(4)
      integer           :: nd
      integer(c_int)    :: v
      if (size(x) == 0) return
      call row_window(row, size(x, kind=ik), item, st, ct, nd)
      call nc_check(nc_inq_varid_f(ncid, name, v), 'output inq '//name)
      call nc_check(nc_put_vara_int(ncid, v, st(1:nd), ct(1:nd), x), 'output put '//name)
   end subroutine put_ints

   subroutine put_reals(ncid, name, row, x, shape, item)
      integer(c_int),        intent(in) :: ncid
      character(len=*),      intent(in) :: name
      integer(ik),           intent(in) :: row
      real(wp),              intent(in) :: x(:)
      integer(ik), optional, intent(in) :: shape(3)    ! (1, n, m) for a variable of two trailing axes
      integer(ik), optional, intent(in) :: item
      integer(c_size_t) :: st(4), ct(4)
      integer           :: nd
      integer(c_int)    :: v
      if (size(x) == 0) return
      if (present(shape)) then
         nd = 3
         st(1:3) = [int(row - 1_ik, c_size_t), 0_c_size_t, 0_c_size_t]
         ct(1:3) = [1_c_size_t, int(shape(2), c_size_t), int(shape(3), c_size_t)]
      else
         call row_window(row, size(x, kind=ik), item, st, ct, nd)
      end if
      call nc_check(nc_inq_varid_f(ncid, name, v), 'output inq '//name)
      call nc_check(nc_put_vara_double(ncid, v, st(1:nd), ct(1:nd), x), 'output put '//name)
   end subroutine put_reals

   subroutine get_ints(ncid, name, row, x, item)
      integer(c_int),        intent(in)  :: ncid
      character(len=*),      intent(in)  :: name
      integer(ik),           intent(in)  :: row
      integer(ik),           intent(out) :: x(:)
      integer(ik), optional, intent(in)  :: item
      integer(c_size_t) :: st(4), ct(4)
      integer           :: nd
      integer(c_int)    :: v
      if (size(x) == 0) return
      call row_window(row, size(x, kind=ik), item, st, ct, nd)
      call nc_check(nc_inq_varid_f(ncid, name, v), 'output inq '//name)
      call nc_check(nc_get_vara_int(ncid, v, st(1:nd), ct(1:nd), x), 'output get '//name)
   end subroutine get_ints

   subroutine get_reals(ncid, name, row, x, shape, item)
      integer(c_int),        intent(in)  :: ncid
      character(len=*),      intent(in)  :: name
      integer(ik),           intent(in)  :: row
      real(wp),              intent(out) :: x(:)
      integer(ik), optional, intent(in)  :: shape(3)    ! (1, n, m) for a variable of two trailing axes
      integer(ik), optional, intent(in)  :: item
      integer(c_size_t) :: st(4), ct(4)
      integer           :: nd
      integer(c_int)    :: v
      if (size(x) == 0) return
      if (present(shape)) then
         nd = 3
         st(1:3) = [int(row - 1_ik, c_size_t), 0_c_size_t, 0_c_size_t]
         ct(1:3) = [1_c_size_t, int(shape(2), c_size_t), int(shape(3), c_size_t)]
      else
         call row_window(row, size(x, kind=ik), item, st, ct, nd)
      end if
      call nc_check(nc_inq_varid_f(ncid, name, v), 'output inq '//name)
      call nc_check(nc_get_vara_double(ncid, v, st(1:nd), ct(1:nd), x), 'output get '//name)
   end subroutine get_reals

end module ed_output_state
