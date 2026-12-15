! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_snow_tables -- the snow pack's tables (snow_tables_t), read from the two files
! [ground_surface_layer.water] names (docs/science/ground_surface_layers.md §2):
!   * the grain growth file: Flanner and Zender (2006)'s fit of dry grain growth over its grid
!     of temperature, temperature gradient and density;
!   * the snow optics file: ice's absorption index and the sunlight's share, direct and diffuse,
!     at each wavelength, from which snow's albedo per band and beam is tabled at each of the
!     grains' optical sizes: asymptotic radiative transfer's (Kokhanovsky and Zege 2004;
!     Libois et al. 2013, eq. 15), exp(-(8/3) sqrt(gamma) z) at the absorption coefficient
!     gamma = 4 pi index / wavelength, averaged over the band by the sunlight's shares.
! A file key left empty names ED-MORE's own file in its data directory, ED_DATA_DIR, which the
! build writes. Each file's header gives its format (scripts/prepare_input/snow/make_snow_files.py).
!---~---
module ed_snow_tables
   use ed_kinds,                 only : wp, ik
   use ed_constants,             only : pi
   use ed_ground_surface_params, only : water_material_t, snow_tables_t, SNOW_PATH_LEN, N_ALBEDO_Z,         &
                                        ALBEDO_Z_MIN, ALBEDO_Z_MAX, BAND_VIS, BAND_NIR, BEAM_DIRECT, BEAM_DIFFUSE
   implicit none
   private

   public :: load_snow_tables, snow_file_path

   include 'ed_data_dir.inc'                    ! ED_DATA_DIR, from the build

   !--- ED-MORE's own snow files, in its data directory.
   character(len=*), parameter :: GROWTH_FILE_DEFAULT = 'snow/snow_grain_growth_fz06.txt'
   character(len=*), parameter :: OPTICS_FILE_DEFAULT = 'snow/snow_optics_wb08.txt'
   !--- [m] The visible band's end, where the forcing splits sunlight (PAR, 400-700 nm).
   real(wp), parameter :: VISIBLE_EDGE = 0.7e-6_wp
   character(len=*), parameter :: TAG = 'ed_snow_tables: '

contains

   !--- The path a snow file key names: its own, or, empty, ED-MORE's file `default` in its data directory.
   function snow_file_path(key, default) result(path)
      character(len=*), intent(in) :: key, default
      character(len=SNOW_PATH_LEN) :: path
      path = key
      if (len_trim(key) == 0) path = ED_DATA_DIR//'/'//default
   end function snow_file_path

   !---~---
   !   load_snow_tables -- the tables from the files w names, each read again only when it names
   ! another file than the one the tables were read from.
   !---~---
   subroutine load_snow_tables(w, tables)
      type(water_material_t), intent(in)    :: w
      type(snow_tables_t),    intent(inout) :: tables
      character(len=SNOW_PATH_LEN) :: path
      path = snow_file_path(w%grain_growth_file, GROWTH_FILE_DEFAULT)
      if (path /= tables%growth_path) then
         call read_grain_growth(path, tables)
         tables%growth_path = path
      end if
      path = snow_file_path(w%snow_optics_file, OPTICS_FILE_DEFAULT)
      if (path /= tables%optics_path) then
         call read_snow_optics(path, tables)
         tables%optics_path = path
      end if
   end subroutine load_snow_tables

   !---~---
   !   The grain growth file (format 1): the counts of its temperatures, gradients and densities;
   ! the radius its fit starts from [m]; the three axes, each rising; then "tau kappa rate0" at
   ! each point, density fastest, temperature slowest.
   !---~---
   subroutine read_grain_growth(path, tables)
      character(len=*),    intent(in)    :: path
      type(snow_tables_t), intent(inout) :: tables
      integer     :: unit, ios
      integer(ik) :: nt, ng, nd, i, j, k
      call open_past_header(path, unit)
      read(unit, *, iostat=ios) nt, ng, nd
      if (ios /= 0 .or. min(nt, ng, nd) < 2_ik) call fail(path, 'needs at least two points on each axis')
      if (allocated(tables%growth_temp)) deallocate(tables%growth_temp, tables%growth_grad, tables%growth_density, &
                                                    tables%growth_tau, tables%growth_kappa, tables%growth_rate0)
      allocate(tables%growth_temp(nt), tables%growth_grad(ng), tables%growth_density(nd))
      allocate(tables%growth_tau(nt, ng, nd), tables%growth_kappa(nt, ng, nd), tables%growth_rate0(nt, ng, nd))
      read(unit, *, iostat=ios) tables%growth_r0
      if (ios == 0) read(unit, *, iostat=ios) tables%growth_temp
      if (ios == 0) read(unit, *, iostat=ios) tables%growth_grad
      if (ios == 0) read(unit, *, iostat=ios) tables%growth_density
      do i = 1_ik, nt
         do j = 1_ik, ng
            do k = 1_ik, nd
               if (ios == 0) read(unit, *, iostat=ios) tables%growth_tau(i, j, k), tables%growth_kappa(i, j, k),  &
                                                       tables%growth_rate0(i, j, k)
            end do
         end do
      end do
      close(unit)
      if (ios /= 0) call fail(path, 'ends early or holds a value that is not a number')
      if (.not. (rising(tables%growth_temp) .and. rising(tables%growth_grad) .and. rising(tables%growth_density))) &
         call fail(path, 'needs each axis rising')
      if (.not. (tables%growth_r0 > 0.0_wp .and. all(tables%growth_tau > 0.0_wp)                              &
                 .and. all(tables%growth_kappa > 0.0_wp) .and. all(tables%growth_rate0 >= 0.0_wp)))          &
         call fail(path, 'needs its radius, tau and kappa > 0 and its rates >= 0')
   end subroutine read_grain_growth

   !---~---
   !   The snow optics file (format 1): the count of its wavelengths, then "wavelength [m] index
   ! [-] direct [-] diffuse [-]" each, rising. Each band's albedo at each optical size z is the
   ! mean of exp(-(8/3) sqrt(4 pi index / wavelength) z) over the band's wavelengths, weighted by
   ! the beam's share at each.
   !---~---
   subroutine read_snow_optics(path, tables)
      character(len=*),    intent(in)    :: path
      type(snow_tables_t), intent(inout) :: tables
      real(wp), allocatable :: wavelength(:), index_im(:), weight(:, :), root_gamma(:)
      logical,  allocatable :: in_band(:)
      real(wp)    :: z, total
      integer     :: unit, ios
      integer(ik) :: n, i, iz, band, beam
      call open_past_header(path, unit)
      read(unit, *, iostat=ios) n
      if (ios /= 0 .or. n < 2_ik) call fail(path, 'needs at least two wavelengths')
      allocate(wavelength(n), index_im(n), weight(n, 2), root_gamma(n), in_band(n))
      do i = 1_ik, n
         if (ios == 0) read(unit, *, iostat=ios) wavelength(i), index_im(i), weight(i, BEAM_DIRECT),            &
                                                 weight(i, BEAM_DIFFUSE)
      end do
      close(unit)
      if (ios /= 0) call fail(path, 'ends early or holds a value that is not a number')
      if (.not. (wavelength(1) > 0.0_wp .and. rising(wavelength))) call fail(path, 'needs its wavelengths > 0 and rising')
      if (.not. (all(index_im >= 0.0_wp) .and. all(weight >= 0.0_wp))) call fail(path, 'needs its values >= 0')
      root_gamma = sqrt(4.0_wp * pi * index_im / wavelength)
      do band = BAND_VIS, BAND_NIR
         in_band = (wavelength < VISIBLE_EDGE .eqv. band == BAND_VIS)
         do beam = BEAM_DIRECT, BEAM_DIFFUSE
            total = sum(weight(:, beam), mask=in_band)
            if (.not. (total > 0.0_wp)) call fail(path, 'needs sunlight in each band, direct and diffuse')
            do iz = 1_ik, N_ALBEDO_Z
               z = albedo_table_z(iz)
               tables%albedo(iz, band, beam) = sum(weight(:, beam) * exp(-(8.0_wp / 3.0_wp) * root_gamma * z),  &
                                                   mask=in_band) / total
            end do
         end do
      end do
   end subroutine read_snow_optics

   !--- [m^0.5] The table's optical size at point iz: evenly spaced in log from ALBEDO_Z_MIN to ALBEDO_Z_MAX.
   pure real(wp) function albedo_table_z(iz) result(z)
      integer(ik), intent(in) :: iz
      z = ALBEDO_Z_MIN * (ALBEDO_Z_MAX / ALBEDO_Z_MIN) ** (real(iz - 1_ik, wp) / real(N_ALBEDO_Z - 1_ik, wp))
   end function albedo_table_z

   !--- A data file opened past its header: its lines that are blank or start with '#'.
   subroutine open_past_header(path, unit)
      character(len=*), intent(in)  :: path
      integer,          intent(out) :: unit
      character(len=512) :: line
      integer :: ios
      open(newunit=unit, file=trim(path), status='old', action='read', iostat=ios)
      if (ios /= 0) call fail(path, 'cannot be opened')
      do
         read(unit, '(a)', iostat=ios) line
         if (ios /= 0) call fail(path, 'holds nothing after its header')
         line = adjustl(line)
         if (len_trim(line) > 0 .and. line(1:1) /= '#') exit
      end do
      backspace(unit)
   end subroutine open_past_header

   pure logical function rising(x)
      real(wp), intent(in) :: x(:)
      rising = all(x(2:) > x(:size(x) - 1))
   end function rising

   subroutine fail(path, what)
      character(len=*), intent(in) :: path, what
      error stop TAG//trim(path)//' '//what
   end subroutine fail

end module ed_snow_tables
