! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_solar_geometry -- where the sun is: its declination and the Earth-Sun distance factor on a
! day of the year, the cosine of its zenith angle at local apparent solar time or at a UTC instant
! (through the equation of time), that cosine's mean over a window, its incidence on a slope, and
! the length of the day (docs/science/forcing.md §4, §6 and §8). Stateless laws of the date and the
! clock; the dates themselves are the calendar's (ed_calendar).
!---~---
module ed_solar_geometry
   use ed_kinds,       only : wp, ik
   use ed_constants,   only : pi, day_sec, deg_to_rad, tiny_num
   use ed_calendar,    only : ed_time_t, day_of_year, time_advance_days
   implicit none
   private

   public :: solar_declination, earth_sun_distance_factor, solar_cosz, solar_cosz_utc
   public :: utc_to_solar_seconds, mean_solar_cosz, slope_incidence_cosz, daylength

contains

   !---~---
   !   The solar declination [rad], Spencer's (1971) Fourier series in the day angle
   ! b = 2 pi (doy - 1)/365, the source of the equation of time below
   ! (docs/science/forcing.md eq. (4)). It is the model's only declination:
   ! solar_cosz and daylength both use it.
   !---~---
   elemental real(wp) function solar_declination(doy) result(decl)
      integer(ik), intent(in) :: doy          ! day of year (1 = 1 January)
      real(wp) :: b
      b = 2.0_wp * pi * real(doy - 1_ik, wp) / 365.0_wp
      decl = 0.006918_wp - 0.399912_wp * cos(b)          + 0.070257_wp * sin(b)                     &
                         - 0.006758_wp * cos(2.0_wp * b) + 0.000907_wp * sin(2.0_wp * b)            &
                         - 0.002697_wp * cos(3.0_wp * b) + 0.001480_wp * sin(3.0_wp * b)
   end function solar_declination

   !---~---
   !   The Earth-Sun distance factor (r0/r)^2 = 1 + 0.033 cos(2 pi doy/365), Duffie & Beckman
   ! (2013), Solar Engineering of Thermal Processes, 4th ed., Wiley, §1.4
   ! (doi:10.1002/9781118671603). The irradiance above the atmosphere is the solar constant
   ! times it: +3.3 % in early January, -3.3 % in early July (docs/science/forcing.md §6).
   !---~---
   elemental real(wp) function earth_sun_distance_factor(doy) result(f)
      integer(ik), intent(in) :: doy          ! day of year (1 = 1 January)
      f = 1.0_wp + 0.033_wp * cos(2.0_wp * pi * real(doy, wp) / 365.0_wp)
   end function earth_sun_distance_factor

   !---~---
   !   The cosine of the solar zenith angle, 0 at night (docs/science/forcing.md
   ! eq. (4)). t_sec is local apparent solar time, which the forcing makes from UTC,
   ! the longitude and the equation of time (eqs. (2)-(3)).
   !---~---
   pure real(wp) function solar_cosz(t, t_sec, latitude_deg) result(cosz)
      type(ed_time_t),   intent(in) :: t
      real(wp),          intent(in) :: t_sec          ! [s] local solar seconds into the day (0 = midnight)
      real(wp),          intent(in) :: latitude_deg   ! [deg] site latitude (+N)
      real(wp) :: deg2rad, lat, decl, hourangle, frac_day
      deg2rad   = pi / 180.0_wp
      lat       = latitude_deg * deg2rad
      decl      = solar_declination(day_of_year(t))
      frac_day  = t_sec / day_sec                  ! 0 at midnight, 0.5 at solar noon
      hourangle = 2.0_wp * pi * (frac_day - 0.5_wp)   ! -pi (midnight) .. 0 (noon) .. +pi
      cosz      = sin(lat) * sin(decl) + cos(lat) * cos(decl) * cos(hourangle)
      cosz      = max(cosz, 0.0_wp)
   end function solar_cosz

   !--- The equation of time [s], Spencer (1971) (docs/science/forcing.md eq. (3)).
   pure function equation_of_time(t) result(eot_sec)
      type(ed_time_t), intent(in) :: t
      real(wp) :: eot_sec, b
      b = 2.0_wp * pi * real(day_of_year(t) - 1_ik, wp) / 365.0_wp        ! Spencer 1971
      eot_sec = 229.18_wp * ( 0.000075_wp + 0.001868_wp*cos(b) - 0.032077_wp*sin(b)             &
                            - 0.014615_wp*cos(2.0_wp*b) - 0.040849_wp*sin(2.0_wp*b) ) * 60.0_wp
   end function equation_of_time

   !---~---
   !   Local apparent solar seconds into the day at a UTC instant: the UTC seconds, plus
   ! 240 s per degree of longitude, plus the equation of time (docs/science/forcing.md
   ! eqs. (2)-(3)). Every forcing clock is UTC.
   !---~---
   pure function utc_to_solar_seconds(t, sec_utc, longitude_deg) result(s)
      type(ed_time_t),   intent(in) :: t              ! record/model time (for declination + EoT via doy)
      real(wp),          intent(in) :: sec_utc        ! [s] seconds into the UTC day
      real(wp),          intent(in) :: longitude_deg
      real(wp) :: s
      s = sec_utc + longitude_deg * 240.0_wp + equation_of_time(t)
   end function utc_to_solar_seconds

   !--- cos(solar zenith) at a UTC instant, through its apparent solar time.
   pure function solar_cosz_utc(t, sec_utc, latitude_deg, longitude_deg) result(cosz)
      type(ed_time_t),   intent(in) :: t
      real(wp),          intent(in) :: sec_utc, latitude_deg, longitude_deg
      real(wp) :: cosz, sec_solar
      sec_solar = utc_to_solar_seconds(t, sec_utc, longitude_deg)
      cosz = solar_cosz(t, sec_solar, latitude_deg)
   end function solar_cosz_utc

   !---~---
   !   The mean of max(cos z, 0) over a window of UTC seconds [win_start_sec, win_start_sec +
   ! dt_win) from the midnight that starts t's date, by the midpoint rule on about
   ! dt_win / dt_sub sub-samples: night counts as 0 (docs/science/forcing.md eq. (6)). Each
   ! sub-sample takes the declination and the equation of time of its own UTC date, so a
   ! window that crosses midnight, or starts before t's date, changes day where the clock does.
   !---~---
   pure real(wp) function mean_solar_cosz(t, win_start_sec, dt_sub, dt_win, latitude_deg, longitude_deg)  &
                                          result(cosz_bar)
      type(ed_time_t),   intent(in) :: t
      real(wp),          intent(in) :: win_start_sec, dt_sub, dt_win
      real(wp),          intent(in) :: latitude_deg, longitude_deg
      type(ed_time_t) :: t_day          ! the sub-sample's UTC date
      real(wp)        :: cosz_sum, sec, ci
      integer(ik)     :: nsub, i, day_shift, shift_now
      nsub = max(1_ik, nint(dt_win / max(dt_sub, tiny_num), ik))
      cosz_sum = 0.0_wp
      t_day = t
      shift_now = 0_ik
      do i = 1_ik, nsub                                   ! midpoint rule over the FULL window
         sec = win_start_sec + (real(i, wp) - 0.5_wp) * (dt_win / real(nsub, wp))
         day_shift = floor(sec / day_sec, ik)             ! whole days from t's date
         if (day_shift /= shift_now) then
            t_day = time_advance_days(t, day_shift)
            shift_now = day_shift
         end if
         ci  = solar_cosz_utc(t_day, sec - real(day_shift, wp) * day_sec, latitude_deg, longitude_deg)
         cosz_sum = cosz_sum + max(ci, 0.0_wp)            ! night sub-samples contribute exactly 0
      end do
      cosz_bar = cosz_sum / real(nsub, wp)
   end function mean_solar_cosz

   !---~---
   !   The sun on a slope (docs/science/forcing.md §8): the cosine of its incidence on a
   ! surface tilted `slope_deg` from horizontal and facing `aspect_deg` (clockwise from north),
   ! cos i = cos z cos s + sin z sin s cos(A - aspect), with A the sun's azimuth, also clockwise
   ! from north. 0 with the sun below the horizon or behind the slope.
   !---~---
   pure real(wp) function slope_incidence_cosz(t, sec_utc, latitude_deg, longitude_deg, slope_deg,     &
                                               aspect_deg) result(cosi)
      type(ed_time_t),   intent(in) :: t
      real(wp),          intent(in) :: sec_utc, latitude_deg, longitude_deg, slope_deg, aspect_deg
      real(wp) :: lat, decl, hour_angle, cosz, sinz, azimuth, slope
      lat        = latitude_deg * deg_to_rad
      decl       = solar_declination(day_of_year(t))
      hour_angle = 2.0_wp * pi * (utc_to_solar_seconds(t, sec_utc, longitude_deg) / day_sec - 0.5_wp)
      cosz       = sin(lat) * sin(decl) + cos(lat) * cos(decl) * cos(hour_angle)
      cosi       = 0.0_wp
      if (cosz <= 0.0_wp) return
      sinz    = sqrt(max(0.0_wp, 1.0_wp - cosz * cosz))
      azimuth = atan2(-cos(decl) * sin(hour_angle), sin(decl) * cos(lat) - cos(decl) * sin(lat) * cos(hour_angle))
      slope   = slope_deg * deg_to_rad
      cosi    = max(0.0_wp, cosz * cos(slope) + sinz * sin(slope) * cos(azimuth - aspect_deg * deg_to_rad))
   end function slope_incidence_cosz

   !---~---
   !   Daylength [h], 24/pi acos(-tan(lat) tan(decl)): 0 in the polar night, 24 in the
   ! polar day.
   !---~---
   elemental real(wp) function daylength(lat_deg, doy) result(dl)
      real(wp),    intent(in) :: lat_deg
      integer(ik), intent(in) :: doy
      real(wp) :: latr, decl, arg
      latr = lat_deg * pi / 180.0_wp
      decl = solar_declination(doy)
      arg  = -tan(latr) * tan(decl)
      if (arg >= 1.0_wp) then
         dl = 0.0_wp                 ! polar night
      else if (arg <= -1.0_wp) then
         dl = 24.0_wp                ! polar day
      else
         dl = 24.0_wp / pi * acos(arg)
      end if
   end function daylength

end module ed_solar_geometry
