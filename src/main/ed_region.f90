! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_region -- a run: one polygon or many, in one process
! (docs/science/order_of_processes.md §1; the configuration is docs/configuration.md).
! Every run goes through here: ed_main steps it a month at a time, and the C-API shim
! ed_c_api_run (Python's edmore.model) one slow step at a time.
!
!   [run].mode chooses the polygons: "site" (the default) is one polygon at the [site]
! location, on either forcing format; "region" is every selected cell of a box of the
! ED_ERA5land archive. The forcing loads a month for every cell at once; then each polygon
! runs through it, reading its own cell; then the I/O phase writes every polygon's queued
! records. No polygon touches a file, so the polygons of a month run side by side on
! [run].n_threads threads, each with a one-thread patch loop, while one thread reads the
! archive's next month into a spare buffer before it joins them; a run of one polygon gives
! its patch loop the threads instead.
!
!   Output and state files carry a polygon axis, the cohort and patch axes padded to the
! largest polygon's. A failed step is returned as a status, not an `error stop`: this
! module is in the shared library Python loads, where an `error stop` ends the
! interpreter. ed_main makes the status fatal.
!---~---
module ed_region
   use, intrinsic :: ieee_arithmetic, only : ieee_is_finite
   use ed_kinds,                    only : wp, ik, lk
   use ed_float_mode,               only : use_abrupt_underflow
   use ed_constants,                only : day_sec, yr_day, tiny_num
   use ed_numerics,                 only : ascending_order
   use ed_config,                   only : ed_config_t, INIT_RESTART,                                &
                                           RUN_MODE_REGION, soil_maps_on, site_configs, apply_map_inputs
   use ed_config_check,             only : validate_config
   use ed_config_io,                only : load_ed_config, write_pft_params_csv
   use ed_calendar,                 only : ed_time_t, calendar_step_t, calendar_step, time_lt,       &
                                           time_to_string, years_between, time_advance_days
   use ed_polygon_state_vars,       only : polygon_t, free_polygon
   use ed_state_coupling,           only : deferred_t, raise_restructure
   use ed_init_restart,             only : restart_file_t, restart_file_open, restart_file_write, restart_file_close, &
                                           restart_file_slots, restart_reader_t, restart_reader_open,           &
                                           restart_reader_close
   use ed_init,                     only : init_polygon
   use ed_met_types,                only : met_source_t, met_grid_t, met_cells_t, met_month_t
   use ed_forcing_params,           only : MET_BACKEND_ERA5LAND
   use ed_met,                      only : met_open, met_check_span, met_open_co2, met_close, met_prefetch, met_read_ahead
   use ed_met_share,                only : MET_OK
   use ed_maps,                     only : apply_cell_mask, map_status_message, MAP_OK, read_map_inputs
   use ed_maps_params,              only : map_inputs_t
   use ed_met_grid,                 only : select_box_cells, select_site_cell, GRID_OK, GRID_ERR_NO_CELL
   use ed_met_era5land,             only : era5land_grid
   use ed_slow_ledger,              only : slow_ledger_total_failures
   use ed_state_reduce,            only : reduce_cohort_to_polygon, W_BASAL_AREA, total_area, total_agb, total_lai,         &
                                           total_nplant
   use ed_fast_dynamics,            only : fast_threads_t, fast_threads_open, fast_threads_busy
   use ed_polygon,                  only : polygon_run_t, polygon_prepare, polygon_step, polygon_report,  &
                                           RUN_OK, RUN_FINISHED, RUN_ERR_NAN, RUN_ERR_AREA, RUN_ERR_BOUNDS
   use ed_output_types,             only : output_files_t, output_buffers_t
   use ed_output_params,            only : output_params_t, STATE_DAYS, STATE_MONTHS, STATE_YEARS, N_FREQ
   use ed_output_stream,            only : output_serialize, output_close, output_file_path, continuation_problem
   use ed_output_state,             only : output_state_write, output_state_read
   use ed_output_setup,             only : open_output_files, attach_output
   use ed_toml,                     only : toml_write_record
   use ed_timer,                    only : timer_t, clock_now, add_time_since, timer_merge, timer_seconds,         &
                                           timer_report, TM_CONFIG, TM_PLACES, TM_OPEN_FORCING,               &
                                           TM_START_POLYGONS, TM_OPEN_FILES, TM_FORCING_WAIT, TM_READ_AHEAD,  &
                                           TM_COMPUTE, TM_OUTPUT_WRITE, TM_STATE_WRITE, TM_RUN_FIRST,         &
                                           TM_RUN_LAST, TM_POLY_FIRST, TM_POLY_LAST, TM_PATCH_FIRST,          &
                                           TM_PATCH_LAST, TM_POLY_STEP, TM_GATHER, TM_PATCH_FORCING,          &
                                           TM_FAST_STEP, TM_RECORD, TM_SCATTER, TM_PATCH_LOOP
   use ed_numerics_diagnostics, only : solver_counts_t, solver_counts_merge, solver_counts_report, &
                                       adjustments_t, adjustments_merge, adjustments_report
   !$ use omp_lib,                  only : omp_get_thread_num
   implicit none
   private

   public :: ed_region_t, region_open, region_step, region_step_month, region_done, region_finalize
   public :: region_free
   !---~---
   !   The status codes live with the step (ed_polygon); re-exported for the run's
   ! callers.
   !---~---
   public :: RUN_OK, RUN_FINISHED, RUN_ERR_NAN, RUN_ERR_AREA, RUN_ERR_BOUNDS

   !---~---
   !   How far a polygon's patch areas may sum from one at the end of a run
   ! (RUN_ERR_AREA).
   !---~---
   real(wp), parameter :: AREA_TOL = 1.0e-5_wp

   !---~---
   !   Everything a run needs between steps. No state hides in module scope, so two runs can be
   ! open at once (the C API's handles).
   !---~---
   type :: ed_region_t
      type(ed_config_t)     :: cfg
      type(met_source_t)    :: met_src          ! one reader for every polygon (opened only if forcing_on)
      type(met_month_t)     :: met_ahead        ! the archive's next month, read while the polygons step
      type(output_files_t)  :: out_files           ! the run's files (built only if output.enabled)
      !---~---
      !   Each polygon as its state (the stand) and what the run keeps to step and check it
      ! (ed_polygon).
      !---~---
      type(polygon_t),     allocatable :: poly(:)
      type(polygon_run_t), allocatable :: run(:)
      !---~---
      !   Each polygon's share of the files, one per polygon. A contiguous array of its own, so
      ! the I/O phase passes it whole: a section run(:)%bufs of a type with allocatable
      ! components makes gfortran copy it through a temporary whose copy-out dangles
      ! them.
      !---~---
      type(output_buffers_t), allocatable :: out_bufs(:)
      type(ed_time_t)       :: now
      integer(ik)           :: step_days = 1_ik
      integer(ik)           :: istep = 0_ik       ! slow steps taken
      integer(ik)           :: iyear = 0_ik       ! year boundaries stepped across, for the state files
      integer(ik)           :: imonth = 0_ik      ! month boundaries stepped across, likewise
      !---~---
      !   For the summaries, over the run and this year: the time the polygons waited for their
      ! forcing (met_prefetch), and the time one thread spent reading the next month while
      ! they stepped (met_read_ahead); and the archive month files read before this year.
      !---~---
      real(wp)              :: read_seconds = 0.0_wp, year_read_seconds = 0.0_wp
      real(wp)              :: ahead_seconds = 0.0_wp, year_ahead_seconds = 0.0_wp
      integer(ik)           :: year_loads0 = 0_ik
      !--- Last month's wall time per polygon: the next month starts the costliest first.
      real(wp),    allocatable :: cost(:)
      !---~---
      !   The restructuring the calendar owes after the last step, the same for every polygon
      ! still running: a state file takes it from here, not from a polygon that has
      ! failed.
      !---~---
      type(deferred_t)      :: deferred   ! the restructuring the run's last step owes (the state file's)
      logical               :: verbose = .true.
      !---~---
      !   The numerics report's run level ([run].numerics_report; docs/science/numerical_scheme.md
      ! §6b): the run's times from the clock at its open, each polygon's and each thread's
      ! compute seconds over the run.
      !---~---
      type(timer_t)         :: times
      integer(lk)           :: tick_open = 0_lk
      real(wp),    allocatable :: poly_seconds(:), thread_seconds(:)
      !---~---
      !   The fast loop's records, one of each per thread, kept over the run (ed_fast_dynamics): the
      ! step data of the thread that runs a patch, whichever polygon's, and the window staging of
      ! the thread that steps a polygon.
      !---~---
      type(fast_threads_t)  :: threads
   end type ed_region_t

contains

   pure logical function region_done(reg)
      type(ed_region_t), intent(in) :: reg
      region_done = .not. time_lt(reg%now, reg%cfg%end_time)
   end function region_done

   !---~---
   !   region_open -- everything before the first step: the configuration, the polygons (one
   ! at the [site], or the box's cells), the forcing, each polygon's start and
   ! preparation, and the files. A run that cannot open is freed, so the variable (a C-API
   ! handle's slot) can open another.
   !---~---
   subroutine region_open(path, reg, ok, verbose)
      character(len=*),    intent(in)    :: path
      type(ed_region_t),   intent(inout) :: reg
      logical,             intent(out)   :: ok
      logical, optional,   intent(in)    :: verbose
      if (present(verbose)) reg%verbose = verbose
      call open_run(path, reg, ok)
      if (.not. ok) call region_free(reg)
   end subroutine region_open

   !---~---
   !   Everything region_open does, in order; ok = .false. (after saying why) when the run
   ! cannot start.
   !---~---
   subroutine open_run(path, reg, ok)
      character(len=*),    intent(in)    :: path
      type(ed_region_t),   intent(inout) :: reg
      logical,             intent(out)   :: ok
      type(met_cells_t)          :: cells, places
      type(map_inputs_t)         :: inputs
      integer(ik), allocatable   :: ids(:), slot(:)
      real(wp)                   :: distance_km
      character(len=:), allocatable :: msg
      logical                    :: have_maps
      integer(lk)                :: tick

      ok = .false.
      call system_clock(reg%tick_open)
      tick = reg%tick_open
      call load_ed_config(trim(path), reg%cfg)
      reg%times%on = reg%cfg%numerics_report
      call add_time_since(reg%times, TM_CONFIG, tick)
      if (reg%verbose) write(*,'(2a)') ' config: ', trim(path)
      if (reg%verbose .and. allocated(reg%cfg%inert_note)) call print_inert_keys(reg%cfg%inert_note)
      associate (cfg => reg%cfg)
      !---~---
      !   A region steps each polygon on an OpenMP worker thread, whose stack is OMP_STACKSIZE
      ! (4 MB by default with ifx): a grown stand's automatic arrays overflow it within a few
      ! decades, a SIGSEGV. Say so when neither variable sets it.
      !---~---
      if (cfg%mode == RUN_MODE_REGION .and. cfg%n_threads > 1_ik .and.                              &
          .not. (env_set('OMP_STACKSIZE') .or. env_set('KMP_STACKSIZE')))                           &
         write(*,'(2a)') ' WARNING: region: OMP_STACKSIZE is not set, and a grown stand overflows a ', &
                         'worker thread''s default stack (4 MB with ifx); set it, e.g. OMP_STACKSIZE=512M'

      tick = clock_now(reg%times)
      if (.not. choose_polygons(cfg, reg%verbose, cells, places, distance_km, inputs, have_maps)) return
      allocate(ids(places%ncell), source=0_ik)
      if (cfg%mode == RUN_MODE_REGION) ids = places%row * places%nlon + places%col   ! the cells' row-major index

      !---~---
      !   A restart (init_mode = 2): each polygon's row of the state file, by its id. A file
      ! may hold more polygons than the run: a region whose cell failed resumes with that
      ! cell masked out.
      !---~---
      allocate(slot(places%ncell), source=0_ik)
      if (cfg%init%init_mode == INIT_RESTART) then
         call restart_file_slots(trim(cfg%init%restart_file), ids, slot, msg)
         if (len(msg) > 0) then
            write(*,'(4a)') ' init  : restart (mode 2): the state file ', trim(cfg%init%restart_file), ' ', msg
            return
         end if
      end if

      call add_time_since(reg%times, TM_PLACES, tick)
      if (.not. open_forcing(reg, cells, distance_km)) return
      call add_time_since(reg%times, TM_OPEN_FORCING, tick)
      if (.not. start_polygons(reg, places, ids, slot, inputs, have_maps)) return
      call add_time_since(reg%times, TM_START_POLYGONS, tick)
      reg%step_days = max(1_ik, nint(cfg%dt_slow / day_sec, ik))
      allocate(reg%cost(places%ncell), source=0.0_wp)
      allocate(reg%poly_seconds(places%ncell), source=0.0_wp)
      allocate(reg%thread_seconds(cfg%n_threads), source=0.0_wp)
      call fast_threads_open(reg%threads, cfg%n_threads)

      if (reg%verbose) then
         write(*,'(a)') '==================== ED-MORE run ===================='
         if (cfg%mode == RUN_MODE_REGION)                                                          &
            write(*,'(a,4(1x,f0.3),a,i0,a,f0.2,a)') ' region: box_nwse =', cfg%region%box_nwse, ', ',    &
               places%ncell, ' polygons (land fraction >= ', cfg%region%land_fraction_min, ')'
         write(*,'(5a)') ' run   : ', time_to_string(cfg%start_time), ' -> ', time_to_string(cfg%end_time)
         write(*,'(a,f0.2,a,i0)') ' span  : ', years_between(reg%now, cfg%end_time), ' yr  steps/yr~',    &
               max(1_ik, nint(yr_day / real(reg%step_days, wp), ik))
      end if
      tick = clock_now(reg%times)
      call open_files(reg, ids, places, slot)
      call add_time_since(reg%times, TM_OPEN_FILES, tick)
      if (reg%verbose .and. places%ncell == 1_ik) then
         write(*,'(a)') '-----------------------------------------------------------------------------'
         call print_summary(reg%poly(1), 'start')
      end if
      end associate
      ok = .true.
   end subroutine open_run

   !---~---
   !   The keys the run reads and the chosen options leave unused, one line per switch
   ! (ed_config_inert): nothing is printed when every key has a use.
   !---~---
   subroutine print_inert_keys(notes)
      character(len=*), intent(in) :: notes(:)
      integer :: i
      if (size(notes) == 0) return
      write(*,'(a)') ' config: read, and without effect under the options chosen:'
      do i = 1, size(notes)
         write(*,'(2a)') '   ', trim(notes(i))
      end do
   end subroutine print_inert_keys

   !---~---
   !   The polygons, and the archive cells they read. A region's are its box's cells, each
   ! polygon at its cell's centre; a site run's is one polygon at the [site] location,
   ! reading the archive cell nearest it when the run reads the archive's forcing or maps
   ! (distance_km away), and none on a point forcing file. With [maps], each cell's map
   ! inputs. .false. (after saying why) when the cells or the maps cannot be had.
   !---~---
   logical function choose_polygons(cfg, verbose, cells, places, distance_km, inputs, have_maps) result(ok)
      type(ed_config_t),   intent(in)  :: cfg
      logical,             intent(in)  :: verbose
      type(met_cells_t),   intent(out) :: cells        ! the archive cells the run reads (none: ncell = 0)
      type(met_cells_t),   intent(out) :: places       ! each polygon's location and grid indices
      real(wp),            intent(out) :: distance_km  ! a site's distance to its cell
      type(map_inputs_t),  intent(out) :: inputs
      logical,             intent(out) :: have_maps
      type(met_grid_t)              :: grid
      character(len=:), allocatable :: msg
      integer(ik)                   :: st
      logical                       :: region, archive
      ok = .false.
      distance_km = 0.0_wp
      region    = cfg%mode == RUN_MODE_REGION
      have_maps = soil_maps_on(cfg%maps) .or. len_trim(cfg%maps%chave_e_map) > 0
      archive   = cfg%fast_biophysics_on .and. cfg%forcing%forcing_on .and.                          &
                  cfg%forcing%format == MET_BACKEND_ERA5LAND
      if (region .or. have_maps .or. archive) grid = era5land_grid(cfg%forcing)
      if (region) then
         if (.not. select_cells(cfg, grid, cells, verbose)) return
         places = cells
      else
         if (have_maps .or. archive) then
            call select_site_cell(grid, cfg%forcing%latitude, cfg%forcing%longitude,                 &
                                  cfg%forcing%max_distance_km, cells, distance_km, st)
            if (st == GRID_ERR_NO_CELL) then
               write(*,'(a,f0.1,a,f0.4,a,f0.4,a)') ' force : no valid ED_ERA5land cell within ',        &
                     cfg%forcing%max_distance_km, ' km of the site (', cfg%forcing%latitude, ', ',        &
                     cfg%forcing%longitude, ')'
               return
            else if (st /= GRID_OK) then
               write(*,'(2a)') ' force : cannot read the ED_ERA5land static file ', trim(grid%static_file)
               return
            end if
         end if
         call site_place(cfg, cells, places)
      end if
      if (have_maps) then
         call read_map_inputs(cfg%maps, grid, cells, inputs, msg)
         if (len(msg) > 0) then
            write(*,'(2a)') merge(' region: ', ' maps  : ', region), msg
            return
         end if
         if (verbose .and. .not. region) write(*,'(a)') ' maps  : soil and site index from the [maps] files'
      end if
      ok = .true.
   end function choose_polygons

   !---~---
   !   A one-polygon run's place: the [site] location, which the polygon runs at, with the grid
   ! indices of the archive cell it reads (0 when it reads none).
   !---~---
   subroutine site_place(cfg, cells, place)
      type(ed_config_t),   intent(in)  :: cfg
      type(met_cells_t),   intent(in)  :: cells
      type(met_cells_t),   intent(out) :: place
      place%ncell = 1_ik
      allocate(place%row(1), place%col(1), source=0_ik)
      allocate(place%lat(1), source=cfg%forcing%latitude)
      allocate(place%lon(1), source=cfg%forcing%longitude)
      allocate(place%elevation(1), source=cfg%forcing%elevation)
      if (cells%ncell == 1_ik) then
         place%nlat = cells%nlat
         place%nlon = cells%nlon
         place%row  = cells%row
         place%col  = cells%col
      end if
   end subroutine site_place

   !---~---
   !   The forcing: the archive at the run's cells, or a point forcing file; without forcing,
   ! the CO2 series alone, at whose CO2 the fast loop reads the reference climate
   ! (docs/science/forcing.md §12). .false. when it cannot be opened (met_open says why).
   !---~---
   logical function open_forcing(reg, cells, distance_km) result(ok)
      type(ed_region_t),   intent(inout) :: reg
      type(met_cells_t),   intent(in)    :: cells
      real(wp),            intent(in)    :: distance_km
      integer(ik) :: st
      ok = .true.
      associate (cfg => reg%cfg)
      if (.not. cfg%fast_biophysics_on) return
      if (cfg%forcing%forcing_on) then
         if (cells%ncell > 0_ik) then
            call met_open(reg%met_src, cfg%forcing, stat=st, run_start=cfg%start_time,              &
                          run_end=cfg%end_time, cells=cells)
         else
            call met_open(reg%met_src, cfg%forcing, stat=st, run_start=cfg%start_time,              &
                          run_end=cfg%end_time)
         end if
         ok = st == MET_OK
         if (.not. ok) return
         call met_check_span(reg%met_src, cfg%end_time, stat=st)
         ok = st == MET_OK
         if (.not. ok) return
         if (cells%ncell > 0_ik) then
            if (cfg%mode == RUN_MODE_REGION) then
               write(*,'(a,i0,a)') ' force : ED_ERA5land region, ', cells%ncell, ' cells'
            else
               write(*,'(a,f0.3,a,f0.3,a,f7.2,a,f0.1,a)') ' force : ED_ERA5land cell (', cells%lat(1), ', ',  &
                     cells%lon(1), '), ', distance_km, ' km from the site; orography ', cells%elevation(1), ' m'
            end if
         end if
         if (reg%verbose) then
            if (cfg%forcing%format == MET_BACKEND_ERA5LAND) then
               write(*,'(3a)') ' force : met forcing ON (ED_ERA5land archive ', trim(cfg%forcing%data_path), ')'
            else
               write(*,'(3a)') ' force : met forcing ON (', trim(cfg%forcing%path), ')'
            end if
         end if
      else
         call met_open_co2(reg%met_src, cfg%forcing, cfg%start_time, cfg%end_time, stat=st)
         ok = st == MET_OK
      end if
      end associate
   end function open_forcing

   !---~---
   !   Each polygon at its place, from its start, on its own configuration: the run's, with its
   ! cell's map inputs. Then what follows the start (polygon_prepare). .false. when a start's
   ! file cannot serve it.
   !---~---
   logical function start_polygons(reg, places, ids, slot, inputs, have_maps) result(ok)
      type(ed_region_t),   intent(inout) :: reg
      type(met_cells_t),   intent(in)    :: places
      integer(ik),         intent(in)    :: ids(:), slot(:)
      type(map_inputs_t),  intent(in)    :: inputs
      logical,             intent(in)    :: have_maps
      type(ed_config_t)                :: pcfg
      type(restart_reader_t)           :: state           ! a restart's state file, opened once for every polygon
      type(ed_config_t),   allocatable :: site_cfg(:)     ! [[sites]]: each site's configuration ...
      real(wp),            allocatable :: site_area(:)    ! ... and share of the polygon
      integer(ik) :: p, n
      ok = .false.
      n = places%ncell
      associate (cfg => reg%cfg)
      allocate(reg%poly(n), reg%run(n), reg%out_bufs(n))
      reg%now = cfg%start_time
      !--- A file that does not open stays closed: each polygon then tries it and says why it cannot.
      if (cfg%init%init_mode == INIT_RESTART) call restart_reader_open(trim(cfg%init%restart_file), state)
      do p = 1_ik, n
         associate (run => reg%run(p))
            if (cfg%mode == RUN_MODE_REGION)                                                        &
               write(run%label,'(a,i0,a,f0.2,a,f0.2,a)') 'polygon ', ids(p), ' (', places%lat(p), ', ',  &
                                                       places%lon(p), ')'
         end associate
         !---~---
         !   A polygon starts from the run's configuration, read in place; with map inputs, from
         ! its own copy with its cell's.
         !---~---
         if (have_maps) then
            pcfg = cfg
            call apply_map_inputs(inputs, p, pcfg)
            call validate_config(pcfg)
            ok = start_polygon(pcfg, p)
         else
            ok = start_polygon(cfg, p)
         end if
         if (.not. ok) exit
      end do
      call restart_reader_close(state)
      if (.not. ok) return
      !---~---
      !   A restart's polygons all read the restructuring their file owes; a new stand owes
      ! none.
      !---~---
      reg%deferred%restructure = reg%poly(1)%deferred%restructure
      end associate

   contains

      !--- Polygon p's start from the configuration pcfg, its sites' made from it, and its preparation.
      logical function start_polygon(pcfg, p) result(started)
         type(ed_config_t), intent(in) :: pcfg
         integer(ik),       intent(in) :: p
         if (allocated(site_cfg)) deallocate(site_cfg, site_area)
         if (allocated(pcfg%sites)) call site_configs(pcfg, site_cfg, site_area)
         call init_polygon(reg%poly(p), pcfg, polygon_name(reg%run(p)), reg%verbose .and. n == 1_ik, slot(p),     &
                           reg%now, started, ids(p), places%lat(p), places%lon(p), places%elevation(p),           &
                           site_cfg=site_cfg, site_area=site_area, restart=state)
         if (.not. started) return
         call polygon_prepare(reg%cfg, reg%met_src, p, reg%poly(p), reg%run(p), verbose=reg%verbose .and. n == 1_ik)
      end function start_polygon
   end function start_polygons

   !---~---
   !   The run's files: the state files' directory and the run's PFT table; the diagnostic
   ! output ([output].enabled), behind the polygon axis, each polygon writing its own layers,
   ! cohorts and patches; and the parameter record beside the output and the state, every
   ! setting the loader read, from which file, set or defaulted, and its value, so a caller
   ! can tell whether a key was read.
   !---~---
   subroutine open_files(reg, ids, places, slot)
      type(ed_region_t),   intent(inout) :: reg
      integer(ik),         intent(in)    :: ids(:)
      type(met_cells_t),   intent(in)    :: places
      integer(ik),         intent(in)    :: slot(:)   ! each polygon's row of the state file it restarts from
      integer(ik) :: p
      associate (cfg => reg%cfg, out => reg%cfg%output)
      if (out%state_write) then
         call ensure_output_dir(trim(out%state_file_dir))
         call write_pft_params_csv(cfg, trim(out%state_file_dir)//'/'//trim(out%state_file_prefix)//     &
                                   '_pft_parameters.csv')
      end if
      if (out%enabled) then
         call ensure_output_dir(trim(out%dir))
         call open_output_files(cfg, reg%out_files, reg%verbose, ids, reg%poly(:)%site%n, places%lat,    &
                                places%lon, places%row, places%col)
         do p = 1_ik, size(reg%poly, kind=ik)
            call attach_output(cfg, reg%out_files, reg%out_bufs(p), reg%poly(p), p)
         end do
         !---~---
         !   A restart takes the output's open periods and closed records from the state file, so
         ! the files it writes are the run's it continues (diagnostics.md §4, Restarting), and
         ! decides before the first step which existing files it may continue.
         !---~---
         if (cfg%init%init_mode == INIT_RESTART) then
            reg%out_files%restarted = .true.
            call output_state_read(trim(cfg%init%restart_file), reg%out_files, reg%out_bufs, slot, cfg%start_time)
         end if
         call refuse_existing_output(reg%out_files, reg%out_bufs(1), cfg%start_time, cfg%end_time)
         if (reg%verbose) write(*,'(a)') ' output: diagnostic aggregation ON ([output])'
      end if
      if (out%enabled) call toml_write_record(trim(out%dir)//'/'//trim(out%prefix)//'_parameters.csv')
      if (out%state_write)                                                                         &
         call toml_write_record(trim(out%state_file_dir)//'/'//trim(out%state_file_prefix)//'_parameters.csv')
      end associate
   end subroutine open_files

   !---~---
   !   Stop before the first step if a diagnostic file this run would write already exists: a
   ! run never overwrites output unless [output].overwrite says so. A run resubmitted from a
   ! state file into the folder of the run it continues would otherwise replace that run's
   ! files that share a name with its own, losing their earlier records (docs/configuration.md,
   ! [output]). Each day from a tier's first record to the run's end is the stamp of some record
   ! of it, so walking the days lists every file.
   !   A run that starts from a state file may continue one file of each tier, the one that holds
   ! the tier's first record (the first record queued, else the open period's, else the run's
   ! start), if it is the tier's file where that record belongs and ends where the record begins
   ! (continuation_problem). Any other existing file is refused, with the condition that failed.
   !---~---
   subroutine refuse_existing_output(files, bufs, start, end)
      type(output_files_t),   intent(in) :: files
      type(output_buffers_t), intent(in) :: bufs     ! a polygon's: every polygon closes its periods together
      type(ed_time_t),        intent(in) :: start, end
      type(ed_time_t)     :: day, first
      character(len=512)  :: path, last, first_path
      character(len=:), allocatable :: why
      integer(ik)         :: t
      logical             :: there
      if (files%overwrite) return
      do t = 1_ik, N_FREQ
         if (files%reg%nidx(t) == 0_ik) cycle
         first = first_record_start(bufs, t, start)
         first_path = output_file_path(files, t, first)
         last = ''
         day = ed_time_t(year=first%year, month=first%month, day=first%day)
         do while (time_lt(day, end))
            path = output_file_path(files, t, day)
            if (path /= last) then
               last = path
               inquire(file=trim(path), exist=there)
               if (there) then
                  if (.not. files%restarted) then
                     why = ''
                  else if (path == first_path) then
                     why = continuation_problem(files, t, first)
                     if (len(why) == 0) then
                        day = time_advance_days(day, 1_ik)
                        cycle
                     end if
                  else
                     why = 'a restarted run continues only '//trim(first_path)//', the file of its first record'
                  end if
                  if (files%restarted) then
                     write(*,'(5a)') ' output: ', trim(path), ' exists and cannot be continued: ', why,        &
                                     '. Move or remove it, give [output].dir or prefix another value, or set [output].overwrite.'
                  else
                     write(*,'(3a)') ' output: ', trim(path), ' exists; a run never overwrites output. Move or '//  &
                                     'remove it, give [output].dir or prefix another value, or set [output].overwrite.'
                  end if
                  error stop 'ed_region: an output file this run would write exists (see the message above)'
               end if
            end if
            day = time_advance_days(day, 1_ik)
         end do
      end do
   end subroutine refuse_existing_output

   !--- Where the tier's first record of this run starts: its first queued record, else its open period, else the run.
   pure function first_record_start(bufs, t, start) result(first)
      type(output_buffers_t), intent(in) :: bufs
      integer(ik),            intent(in) :: t
      type(ed_time_t),        intent(in) :: start
      type(ed_time_t) :: first
      first = start
      if (bufs%queue(t)%n > 0_ik) then
         first = bufs%queue(t)%rec(1)%t_open
      else if (bufs%has_data(t)) then
         first = bufs%t_open(t)
      end if
   end function first_record_start

   !---~---
   !   Create an output directory that does not exist yet. The model's libraries never touch
   ! the file system; the run does.
   !---~---
   subroutine ensure_output_dir(dir)
      character(len=*), intent(in) :: dir
      integer :: stat
      if (len_trim(dir) == 0 .or. trim(dir) == '.') return
      call execute_command_line('mkdir -p "'//trim(dir)//'"', wait=.true., exitstat=stat)
      if (stat /= 0) write(*,'(3a)') ' warning: could not create output dir "', trim(dir), '"'
   end subroutine ensure_output_dir

   !---~---
   !   A region's cells: the box's valid cells with enough land, in row-major order, less those
   ! the cell mask drops. .false. (after saying why) when none is left or a file cannot be read.
   !---~---
   logical function select_cells(cfg, grid, cells, verbose) result(ok)
      type(ed_config_t),   intent(in)  :: cfg
      type(met_grid_t),    intent(in)  :: grid
      type(met_cells_t),   intent(out) :: cells
      logical,             intent(in)  :: verbose
      integer(ik) :: st, n, j
      ok = .false.
      call select_box_cells(grid, cfg%region%box_nwse, cells, st, cfg%region%land_fraction_min)
      if (st == GRID_ERR_NO_CELL) then
         write(*,'(a,4(f0.3,1x),a,f0.2)') ' region: no valid cell in box_nwse = ', cfg%region%box_nwse, &
               'with land fraction >= ', cfg%region%land_fraction_min
         return
      else if (st /= GRID_OK) then
         write(*,'(2a)') ' region: cannot read valid, elevation and land_fraction from ', trim(grid%static_file)
         return
      end if
      if (len_trim(cfg%region%cell_mask) > 0) then
         n = cells%ncell
         call apply_cell_mask(cells, trim(cfg%region%cell_mask), trim(cfg%region%cell_mask_var),       &
                              cfg%region%cell_mask_min, grid, j, st)
         if (st /= MAP_OK) then
            write(*,'(4a)') ' region: the cell mask ', trim(cfg%region%cell_mask), ' ', map_status_message(st)
            return
         end if
         if (verbose) write(*,'(a,i0,a,i0,3a)') ' region: the cell mask keeps ', cells%ncell, ' of ', n, &
               ' cells (', trim(cfg%region%cell_mask_var), ')'
         if (cells%ncell == 0_ik) then
            write(*,'(2a)') ' region: the cell mask keeps no cell of the box: ', trim(cfg%region%cell_mask)
            return
         end if
      end if
      ok = .true.
   end function select_cells

   !--- How messages name a polygon: its label, or "the site" for a one-polygon run.
   function polygon_name(run) result(name)
      type(polygon_run_t), intent(in) :: run
      character(len=:), allocatable :: name
      if (len_trim(run%label) > 0) then
         name = trim(run%label)
      else
         name = 'the site'
      end if
   end function polygon_name

   !--- Is the environment variable set?
   logical function env_set(name) result(yes)
      character(len=*), intent(in) :: name
      integer :: n, st
      call get_environment_variable(name, length=n, status=st)
      yes = st == 0 .and. n > 0
   end function env_set

   !---~---
   !   region_step -- one slow step of every polygon, as the C API steps a run: the step's
   ! forcing (loaded when a month starts), the polygons, and after a month's last step the
   ! I/O phase.
   !---~---
   subroutine region_step(reg, status)
      type(ed_region_t),   intent(inout) :: reg
      integer(ik),         intent(out)   :: status
      if (region_done(reg)) then
         status = RUN_FINISHED
         return
      end if
      call step_polygons(reg, list_steps(reg, 1_ik), status)
   end subroutine region_step

   !---~---
   !   region_step_month -- every polygon through a month: to the next month boundary, to
   ! end_time, or to a state file that falls inside the month.
   !---~---
   subroutine region_step_month(reg, status)
      type(ed_region_t),   intent(inout) :: reg
      integer(ik),         intent(out)   :: status
      if (region_done(reg)) then
         status = RUN_FINISHED
         return
      end if
      call step_polygons(reg, list_steps(reg, huge(1_ik)), status)
   end subroutine region_step_month

   !---~---
   !   The steps from the run's date, at most max_steps of them, ending at the first month
   ! boundary, at end_time, or where a state file every N days falls due. A step's forcing
   ! lies in the month its start date belongs to (daily steps from midnight, and
   ! validate_config puts the recycle seam on a month boundary), so one prefetch at the first
   ! step's start loads every step's forcing.
   !---~---
   function list_steps(reg, max_steps) result(steps)
      type(ed_region_t),   intent(in) :: reg
      integer(ik),         intent(in) :: max_steps
      type(calendar_step_t), allocatable :: steps(:)
      type(calendar_step_t) :: step
      integer(ik)           :: n
      allocate(steps(0))
      step%end = reg%now
      do
         step  = calendar_step(step%end, reg%step_days)
         steps = [steps, step]
         n = size(steps, kind=ik)
         if (n >= max_steps .or. step%new_month) exit
         if (.not. time_lt(step%end, reg%cfg%end_time)) exit
         if (state_file_due(reg%cfg%output, reg%istep + n, step, reg%imonth, reg%iyear)) exit
      end do
   end function list_steps

   !---~---
   !   step_polygons -- the listed steps of every polygon, then the I/O phase. The polygons
   ! run side by side on [run].n_threads threads, costliest first, and each polygon's patches
   ! are tasks of the same threads (ed_fast_dynamics): a thread with no polygon left takes a
   ! patch of one still running, so one polygon or many run on one code path. They share only
   ! what they read, so the results do not depend on the thread count. A polygon that fails
   ! stops; the others finish, the output is written, and the status returned is the first
   ! failure's.
   !---~---
   subroutine step_polygons(reg, steps, status)
      type(ed_region_t),     intent(inout) :: reg
      type(calendar_step_t), intent(in)    :: steps(:)
      integer(ik),           intent(out)   :: status
      logical,     allocatable :: was_running(:)
      integer(ik), allocatable :: order(:), failed_step(:)
      real(wp),    allocatable :: neg_cost(:)
      real(wp),    allocatable :: task_seconds(:)   ! (thread) [s] patch windows run (fast_threads_busy)
      real(wp)    :: loop_seconds                   ! [s] the polygon's patch loops' wall time, waits included
      integer(ik) :: nstep, s, p, k, st, npoly
      integer(ik) :: tick0, tick1, tick_rate, ahead0, ahead1, ahead_rate, ith
      integer(lk) :: lap, ahead_lap   ! [clock ticks] the timers' laps (0 with the report off)
      logical     :: read_ahead

      status = RUN_OK
      lap = clock_now(reg%times)
      associate (cfg => reg%cfg, last => steps(size(steps)))
      npoly = size(reg%poly, kind=ik)
      nstep = size(steps, kind=ik)
      if (cfg%fast_biophysics_on .and. cfg%forcing%forcing_on) then
         call system_clock(tick0, tick_rate)
         call met_prefetch(reg%met_src, steps(1)%start, reg%met_ahead)
         call system_clock(tick1)
         reg%year_read_seconds = reg%year_read_seconds + real(tick1 - tick0, wp) / real(max(tick_rate, 1_ik), wp)
         call add_time_since(reg%times, TM_FORCING_WAIT, lap)
      end if

      !---~---
      !   The compute phase: no polygon touches a file; each writes only its own state and
      ! buffers. The threads take the polygons one at a time in the order given, costliest
      ! first. That needs `monotonic`: without it OpenMP lets the runtime hand each thread a block
      ! of the order up front (ifx's runtime does), and the costliest polygons can then queue on
      ! one thread while the others finish early.
      !
      !   A thread that has taken its last polygon waits at the loop's closing barrier, and there
      ! runs the patch tasks of the polygons still stepping (ed_fast_dynamics); a thread stepping
      ! a polygon runs that polygon's own while it waits for them.
      !
      !   Meanwhile, when the run goes on past these steps, one thread reads the archive month
      ! the next steps read into the run's spare buffer (met_read_ahead), then joins the
      ! polygons; the next prefetch moves the month in. The read changes nothing the polygons
      ! read, and it ends before the loop's closing barrier, ahead of the I/O phase, so the
      ! netCDF library is never called from two threads at once.
      !
      !   Before any month is measured (a start or a restart) the polygons with the most cohorts
      ! go first. The order decides only which thread steps a polygon and when.
      !---~---
      read_ahead = cfg%fast_biophysics_on .and. cfg%forcing%forcing_on .and.                         &
                   cfg%forcing%format == MET_BACKEND_ERA5LAND .and. cfg%n_threads > 1_ik .and.      &
                   time_lt(last%end, cfg%end_time)
      allocate(order(npoly), failed_step(npoly), was_running(npoly), neg_cost(npoly))
      if (any(reg%cost > 0.0_wp)) then
         neg_cost = -reg%cost
      else
         do p = 1_ik, npoly
            neg_cost(p) = -real(reg%poly(p)%cohort%n, wp)
         end do
      end if
      call ascending_order(neg_cost, npoly, order)
      was_running = reg%run(:)%status == RUN_OK
      failed_step = 0_ik
      lap = clock_now(reg%times)
      !$omp parallel num_threads(cfg%n_threads) default(shared)                                      &
      !$omp    private(k, p, s, st, tick0, tick1, tick_rate, ith, loop_seconds)
      if (read_ahead) then
         !$omp single
         ahead_lap = clock_now(reg%times)
         call system_clock(ahead0, ahead_rate)
         call met_read_ahead(reg%met_src, last%end, reg%met_ahead)
         call system_clock(ahead1)
         reg%year_ahead_seconds = reg%year_ahead_seconds + real(ahead1 - ahead0, wp) / real(max(ahead_rate, 1_ik), wp)
         call add_time_since(reg%times, TM_READ_AHEAD, ahead_lap)
         !$omp end single nowait
      end if
      !$omp do schedule(monotonic: dynamic, 1)
      do k = 1_ik, npoly
         p = order(k)
         if (.not. was_running(p)) cycle
         call use_abrupt_underflow()   ! the mode belongs to the thread (ed_float_mode)
         call system_clock(tick0, tick_rate)
         ith = 1_ik
         !$ ith = int(omp_get_thread_num(), ik) + 1_ik
         loop_seconds = timer_seconds(reg%run(p)%ledgers%times, TM_PATCH_LOOP)
         do s = 1_ik, nstep
            call polygon_step(cfg, reg%met_src, reg%out_files, reg%out_bufs(p), reg%poly(p), reg%run(p),  &
                              reg%threads, steps(s), st)
            if (st /= RUN_OK) then
               failed_step(p) = s
               exit
            end if
         end do
         call system_clock(tick1)
         reg%cost(p) = real(tick1 - tick0, wp) / real(max(tick_rate, 1_ik), wp)
         !---~---
         !   The run's compute seconds by polygon, and by thread (each thread its own slot): with the
         ! numerics report, what the polygon's step did outside its patch loops; the patch windows
         ! each thread ran are added after the loop.
         !---~---
         reg%poly_seconds(p) = reg%poly_seconds(p) + reg%cost(p)
         loop_seconds = timer_seconds(reg%run(p)%ledgers%times, TM_PATCH_LOOP) - loop_seconds
         reg%thread_seconds(ith) = reg%thread_seconds(ith) + reg%cost(p) - loop_seconds
      end do
      !$omp end do
      !$omp end parallel
      call add_time_since(reg%times, TM_COMPUTE, lap)
      allocate(task_seconds(size(reg%thread_seconds)))
      call fast_threads_busy(reg%threads, task_seconds)
      reg%thread_seconds = reg%thread_seconds + task_seconds

      do p = 1_ik, npoly
         if (failed_step(p) == 0_ik) cycle
         if (npoly > 1_ik) write(*,'(4a)') ' region: ', trim(reg%run(p)%label), ' failed on ',       &
                                           time_to_string(steps(failed_step(p))%end)
         if (status == RUN_OK) status = reg%run(p)%status
      end do
      reg%now   = last%end
      reg%istep = reg%istep + nstep
      if (last%new_month) reg%imonth = reg%imonth + 1_ik
      call raise_restructure(reg%deferred, last%new_month, last%new_year, reg%cfg%slow_on)

      !--- A year's end: the summary line(s), and the forcing-read accounting.
      if (last%new_year) then
         reg%iyear = reg%iyear + 1_ik
         if (reg%verbose) call year_summary(reg)
         reg%read_seconds = reg%read_seconds + reg%year_read_seconds
         reg%year_read_seconds = 0.0_wp
         reg%ahead_seconds = reg%ahead_seconds + reg%year_ahead_seconds
         reg%year_ahead_seconds = 0.0_wp
         reg%year_loads0 = reg%met_src%n_loads
      end if

      !---~---
      !   The I/O phase: the records the steps closed, after a month's last step, a failure or
      ! the run's last step, and the state file when one is due.
      !---~---
      lap = clock_now(reg%times)
      if (cfg%output%enabled .and. (last%new_month .or. status /= RUN_OK .or. region_done(reg)))  &
         call output_serialize(reg%out_files, reg%out_bufs)
      call add_time_since(reg%times, TM_OUTPUT_WRITE, lap)
      if (state_file_due(cfg%output, reg%istep, last, reg%imonth, reg%iyear)) then
         call write_state_file(reg, terminal=.false.)
         call add_time_since(reg%times, TM_STATE_WRITE, lap)
      end if
      end associate
   end subroutine step_polygons

   !---~---
   !   Is a state file due after `step`, the step that brings the run to `istep` steps, the run
   ! having crossed imonth months and iyear years by then? Every state_every days from the
   ! start, or at every state_every-th month or year boundary ([output].state_interval).
   !---~---
   pure logical function state_file_due(out, istep, step, imonth, iyear) result(due)
      type(output_params_t), intent(in) :: out
      integer(ik),           intent(in) :: istep, imonth, iyear
      type(calendar_step_t), intent(in) :: step
      due = .false.
      if (.not. out%state_write) return
      select case (out%state_unit)
      case (STATE_DAYS)
         due = mod(istep * step%days, out%state_every) == 0_ik
      case (STATE_MONTHS)
         due = step%new_month .and. mod(imonth, out%state_every) == 0_ik
      case (STATE_YEARS)
         due = step%new_year .and. mod(iyear, out%state_every) == 0_ik
      end select
   end function state_file_due

   !---~---
   !   The state file: every polygon's row, at the current date (ed_init_restart). The
   ! cohort, patch and site axes are the largest polygon's. The restructuring it owes is the
   ! calendar's (the run's), which a polygon that has failed no longer tracks. With the
   ! diagnostic output on, the file also holds the output's open periods and its closed records
   ! not yet written (ed_output_state), unless it is the run's last: that run writes its
   ! partial periods itself.
   !---~---
   subroutine write_state_file(reg, terminal)
      type(ed_region_t), intent(in) :: reg
      logical,           intent(in) :: terminal   ! the run's last: its open output periods are written as partial records
      type(restart_file_t)       :: sf
      integer(ik), allocatable :: ids(:)
      real(wp),    allocatable :: lat(:), lon(:)
      integer(ik)              :: p, n_cohort, n_patch, n_site
      n_cohort = 0_ik
      n_patch = 0_ik
      n_site = 0_ik
      allocate(ids(size(reg%poly)), lat(size(reg%poly)), lon(size(reg%poly)))
      do p = 1_ik, size(reg%poly, kind=ik)
         ids(p)   = reg%poly(p)%id
         lat(p)   = reg%poly(p)%latitude_deg
         lon(p)   = reg%poly(p)%longitude_deg
         n_cohort = max(n_cohort, reg%poly(p)%cohort%n)
         n_patch  = max(n_patch, reg%poly(p)%patch%n)
         n_site   = max(n_site, reg%poly(p)%site%n)
      end do
      call restart_file_open(sf, trim(reg%cfg%output%state_file_dir), trim(reg%cfg%output%state_file_prefix), reg%now, &
                           reg%cfg%pft%n, int(size(reg%poly(1)%cohort%growth_hist, 1), ik), n_cohort,       &
                           n_patch, n_site, polygon_id=ids, polygon_lat=lat, polygon_lon=lon,              &
                           restructure=reg%deferred%restructure)
      do p = 1_ik, size(reg%poly, kind=ik)
         call restart_file_write(sf, reg%poly(p), reg%now, p)
      end do
      call restart_file_close(sf)
      !--- The diagnostic output's open periods and closed records, for a restart that continues the files.
      if (reg%cfg%output%enabled)                                                                  &
         call output_state_write(sf%path, reg%out_files, reg%out_bufs, open_periods=.not. terminal)
   end subroutine write_state_file

   !---~---
   !   A year's summary: one polygon's stand every 5 years, or a line for the polygons' mean
   ! and range of AGB and LAI every year, with what the forcing reads cost: the time the
   ! polygons waited for them, and the time spent reading ahead while they stepped.
   !---~---
   subroutine year_summary(reg)
      type(ed_region_t), intent(in) :: reg
      character(len=19) :: when
      real(wp)    :: agb(size(reg%poly)), lai(size(reg%poly))
      integer(ik) :: p
      when = time_to_string(reg%now)
      if (size(reg%poly) == 1) then
         if (mod(reg%iyear, 5_ik) == 0_ik .or. reg%iyear == 1_ik) call print_summary(reg%poly(1), when(1:10))
         return
      end if
      do p = 1_ik, size(reg%poly, kind=ik)
         agb(p) = total_agb(reg%poly(p))
         lai(p) = total_lai(reg%poly(p))
      end do
      write(*,'(a,a10,a,3(1x,f0.3),a,3(1x,f0.3))') ' ', when(1:10), '  AGB kgC/m2 min/mean/max:',     &
            minval(agb), sum(agb) / size(agb), maxval(agb), '   LAI:', minval(lai),                  &
            sum(lai) / size(lai), maxval(lai)
      write(*,'(a,f0.2,a,f0.2,a,i0,a)') '             forcing: ', reg%year_read_seconds, ' s waiting, ',     &
            reg%year_ahead_seconds, ' s reading ahead, ', reg%met_src%n_loads - reg%year_loads0,            &
            ' archive month(s) read from file'
   end subroutine year_summary

   !---~---
   !   region_finalize -- the terminal state file, the end-of-run report, and every file and
   ! the forcing closed; RUN_ERR_AREA if a polygon's patch areas do not sum to 1. After
   ! a failure the run writes nothing more, so a closed chunk file is never made again
   ! from scratch.
   !---~---
   subroutine region_finalize(reg, status)
      type(ed_region_t),     intent(inout) :: reg
      integer(ik), optional, intent(out)   :: status
      integer(ik) :: p, st, n_bad
      integer(lk) :: lap
      real(wp)    :: a1
      logical     :: failed

      st = RUN_OK
      n_bad = 0_ik
      failed = any(reg%run(:)%status /= RUN_OK)
      !--- The true terminal state, so a restart resumes exactly here.
      lap = clock_now(reg%times)
      if (reg%cfg%output%state_write .and. .not. failed) then
         call write_state_file(reg, terminal=.true.)
         call add_time_since(reg%times, TM_STATE_WRITE, lap)
      end if
      if (size(reg%poly) == 1) then
         associate (poly => reg%poly(1), run => reg%run(1))
            if (reg%verbose) call print_summary(poly, 'final')
            a1 = total_area(poly)
            if (reg%verbose) then
               write(*,'(a)') '-----------------------------------------------------------------------------'
               write(*,'(a,f12.9,a,f12.9)') ' site area start=', run%area_start, '  end=', a1
            end if
            if (.not. ieee_is_finite(a1) .or. abs(a1 - 1.0_wp) > AREA_TOL) st = RUN_ERR_AREA
            if (reg%verbose) call polygon_report(reg%cfg, run)
         end associate
      else
         if (reg%verbose) then
            write(*,'(a)') '-----------------------------------------------------------------------------'
            write(*,'(a)') '  polygon      lat      lon  AGB kgC/m2    LAI  cohorts  area error  energy/water/split/slow fails'
         end if
         do p = 1_ik, size(reg%poly, kind=ik)
            associate (poly => reg%poly(p), run => reg%run(p))
               a1 = total_area(poly)
               if (.not. ieee_is_finite(a1) .or. abs(a1 - 1.0_wp) > AREA_TOL) then
                  st = RUN_ERR_AREA
                  n_bad = n_bad + 1_ik
               end if
               !---~---
               !   The whole-column checks, as polygon_report counts them for a single polygon: the
               ! energy and water budgets and the splits of a diagnostic into the flows that make it;
               ! then the slow ledger's.
               !---~---
               if (reg%verbose)                                                                    &
                  write(*,'(i9,2f9.2,f12.4,f7.3,i9,es12.2,4(1x,i0))') poly%id,                      &
                        poly%latitude_deg, poly%longitude_deg, total_agb(poly),                     &
                        total_lai(poly), poly%cohort%n, a1 - 1.0_wp,                          &
                        run%ledgers%energy%n_fail, run%ledgers%water%n_fail,                        &
                        run%ledgers%split_fail, slow_ledger_total_failures(run%ledgers%slow)
               associate (n_fail => run%ledgers%energy%n_fail + run%ledgers%water%n_fail + run%ledgers%split_fail)
                  if (n_fail > 0_ik)                                                                &
                     write(*,'(a,i0,a,i0,a)') ' WARNING: polygon ', poly%id, ': ', n_fail,            &
                        ' whole-column budget checks breached tolerance (see [fast].debug_error to make this fatal)'
               end associate
               if (slow_ledger_total_failures(run%ledgers%slow) > 0_ik)                              &
                  write(*,'(a,i0,a,i0,a)') ' WARNING: polygon ', poly%id, ': ',                       &
                        slow_ledger_total_failures(run%ledgers%slow),                                  &
                        ' slow-ledger phase/currency residual(s) exceed tolerance'
            end associate
         end do
         if (n_bad > 0_ik) write(*,'(a,i0,a)') ' ERROR: ', n_bad, ' polygon(s) did not conserve area'
         if (reg%verbose) write(*,'(a,f0.2,a,f0.2,a,i0,a)') ' forcing: ',                           &
               reg%read_seconds + reg%year_read_seconds, ' s waiting in all, ',                        &
               reg%ahead_seconds + reg%year_ahead_seconds, ' s reading ahead, ', reg%met_src%n_loads,  &
               ' archive month(s) read from file'
      end if

      lap = clock_now(reg%times)
      if (reg%cfg%output%enabled) call output_close(reg%out_files, reg%out_bufs, flush_partial=.not. failed)
      call add_time_since(reg%times, TM_OUTPUT_WRITE, lap)
      if (reg%cfg%fast_biophysics_on) call met_close(reg%met_src)
      if (reg%verbose .and. reg%cfg%numerics_report) call numerics_report(reg)
      if (present(status)) status = st
   end subroutine region_finalize

   !---~---
   !   The numerics report ([run].numerics_report; docs/science/numerical_scheme.md §5c, §6b):
   ! where the run's wall time went, how the compute phase's polygons and threads shared it,
   ! the polygons' and patches' timed sections, the solves' work and the post-hoc adjustments. The
   ! adjustments are per m2 of ground, the polygons' mean.
   !---~---
   subroutine numerics_report(reg)
      type(ed_region_t), intent(in) :: reg
      type(timer_t)               :: poly_times
      type(solver_counts_t)       :: counts
      type(adjustments_t)         :: adjustments
      integer(lk) :: now, rate
      integer(ik) :: p, npoly, heaviest
      real(wp)    :: wall, compute, busy, patch_total
      npoly = size(reg%poly, kind=ik)
      poly_times%on = .true.
      do p = 1_ik, npoly
         call timer_merge(poly_times, reg%run(p)%ledgers%times)
         call timer_merge(poly_times, reg%run(p)%ledgers%slow%times)
         call solver_counts_merge(counts, reg%run(p)%ledgers%counts)
         call adjustments_merge(adjustments, reg%run(p)%ledgers%adjustments, 1.0_wp / real(npoly, wp))
      end do
      call system_clock(now, rate)
      wall = real(now - reg%tick_open, wp) / real(max(rate, 1_lk), wp)
      compute = timer_seconds(reg%times, TM_COMPUTE)
      busy = sum(reg%thread_seconds)
      heaviest = maxloc(reg%poly_seconds, dim=1, kind=ik)
      write(*,'(a)') '==================== numerics report ([run].numerics_report) ===================='
      write(*,'(a,f0.3,a)') ' run wall time from the configuration''s read: ', wall, ' s'
      call timer_report(reg%times, 'run sections: wall seconds, calls, share of the run', TM_RUN_FIRST, TM_RUN_LAST, wall)
      call timer_report(poly_times, 'polygon sections, summed over the polygons: share of their steps',            &
                        TM_POLY_FIRST, TM_POLY_LAST, timer_seconds(poly_times, TM_POLY_STEP))
      patch_total = timer_seconds(poly_times, TM_GATHER) + timer_seconds(poly_times, TM_PATCH_FORCING)          &
                    + timer_seconds(poly_times, TM_FAST_STEP) + timer_seconds(poly_times, TM_RECORD)             &
                    + timer_seconds(poly_times, TM_SCATTER)
      call timer_report(poly_times, 'patch sections, thread-seconds summed over the threads: share of them',       &
                        TM_PATCH_FIRST, TM_PATCH_LAST, patch_total)
      !---~---
      !   The polygons and their patches share the threads: how busy they were (a thread is busy
      ! stepping a polygon outside its patch loops, or running a patch's window, any polygon's),
      ! and the heaviest polygon.
      !---~---
      write(*,'(a,i0,a,f0.3,a,f0.2,a)') ' compute phase: ', size(reg%thread_seconds), ' threads busy ', busy,      &
            ' thread-s, ', 100.0_wp * busy / max(compute * real(size(reg%thread_seconds), wp), tiny_num),        &
            ' % of threads x its wall'
      write(*,'(a,3(f0.3,a))') '   busy seconds per thread min / mean / max: ', minval(reg%thread_seconds),       &
            ' / ', busy / real(size(reg%thread_seconds), wp), ' / ', maxval(reg%thread_seconds), ' s'
      write(*,'(a,f0.3,a,f0.3,a)') '   patch windows ', patch_total, ' thread-s, in patch loops of ',             &
            timer_seconds(poly_times, TM_PATCH_LOOP), ' s wall summed over the polygons'
      if (npoly > 1_ik)                                                                                         &
         write(*,'(a,i0,a,f0.3,a,f0.2,a)') '   heaviest polygon ', reg%poly(heaviest)%id, ': ',                    &
               reg%poly_seconds(heaviest), ' s, ', 100.0_wp * reg%poly_seconds(heaviest) / max(compute, tiny_num), &
               ' % of the compute wall'
      call solver_counts_report(counts)
      call adjustments_report(adjustments)
      write(*,'(a)') '=================================================================================='
   end subroutine numerics_report

   !---~---
   !   region_free -- close a run's files (an open period is not written) and its forcing,
   ! free its polygons, and leave the variable as a run never opened. Apart from finalize,
   ! so a caller can read the final state after the files are closed.
   !---~---
   subroutine region_free(reg)
      type(ed_region_t), intent(inout) :: reg
      type(ed_region_t) :: never_opened     ! default-initialised, not built by a constructor (nvfortran)
      integer(ik) :: p
      if (allocated(reg%out_bufs)) call output_close(reg%out_files, reg%out_bufs, flush_partial=.false.)
      call met_close(reg%met_src)
      if (allocated(reg%poly)) then
         do p = 1_ik, size(reg%poly, kind=ik)
            call free_polygon(reg%poly(p))
         end do
      end if
      reg = never_opened
   end subroutine region_free

   !--- Basal-area-weighted mean diameter [cm] (a simple structural index).
   pure real(wp) function mean_diameter(poly) result(dm)
      type(polygon_t), intent(in) :: poly
      logical :: ok
      call reduce_cohort_to_polygon(poly, poly%cohort%diameter, W_BASAL_AREA, .true., dm, ok)
   end function mean_diameter

   !--- Human-readable one-line summary.
   subroutine print_summary(poly, label)
      type(polygon_t), intent(in) :: poly
      character(len=*), intent(in) :: label
      write(*,'(a,t18,a,i6,a,i4,a,f9.4,a,f8.4,a,f8.3,a,f7.2)')                             &
         trim(label), 'cohorts=', poly%cohort%n, '  patches=', poly%patch%n,                    &
         '  N=', total_nplant(poly), '  LAI=', total_lai(poly),                            &
         '  AGB=', total_agb(poly), '  Dmean=', mean_diameter(poly)
   end subroutine print_summary

end module ed_region
