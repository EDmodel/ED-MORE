! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_biophysics_params -- the [aerodynamics] block: the canopy aerodynamics' parameters. A
! config leaf (ed_kinds only), so the device-eligible kernels import it without ed_config. The
! ground's are in ed_soil_params, its surface layers' in ed_ground_surface_params.
!---~---
module ed_biophysics_params
   use ed_kinds, only : wp, ik
   implicit none
   private

   public :: aero_params_t

   !---~---
   !   The [aerodynamics] block (docs/science/canopy_aerodynamics.md); the von Karman
   ! constant is in ed_constants.
   !---~---
   type :: aero_params_t
      !---~---
      !   The canopy's roughness and displacement from its drag (docs/science/canopy_aerodynamics.md
      ! §1, §5; Massman 1997, as ED2 holds it): the stress ratio u*/u_h of a canopy of dense drag
      ! (ED2's c1_m97), how fast it is reached with the drag (c3_m97), and the roughness sublayer's
      ! influence function (infunc). The drag coefficient is a PFT's ([pft].drag_coefficient).
      !---~---
      real(wp) :: stress_ratio_dense = 0.320_wp     ! [-]   u*/u_h of a dense canopy
      real(wp) :: stress_ratio_rate  = 15.1_wp      ! [-]   how fast the stress ratio reaches it, per unit of drag
      real(wp) :: roughness_sublayer = 0.193_wp     ! [-]   the roughness sublayer's influence function
      real(wp) :: snow_rough = 0.001_wp             ! [m] snow-surface roughness
      real(wp) :: soil_rough = 0.01_wp              ! [m] bare soil's roughness length (CLM's zlnd)
      real(wp) :: litter_roughness = 0.01_wp        ! [m] the litter's roughness length: the soil's unless set
      !--- Monin-Obukhov (CLM5).
      real(wp)    :: zeta_m = 1.574_wp, zeta_t = 0.465_wp   ! momentum / scalar range transitions
      real(wp)    :: zeta_max_stable = 0.5_wp       ! cap on the stable zeta, the first guess's and each sweep's
      integer(ik) :: n_iter_mo = 20_ik              ! the most MO sweeps; they stop once the coupling settles
      real(wp)    :: wc = 0.5_wp                     ! [m/s] convective velocity of the first stability guess
      !--- Floors.
      real(wp) :: ustmin = 0.10_wp, ubmin = 0.65_wp, ugbmin = 0.25_wp   ! [m/s] u*, bulk-wind and in-canopy wind
      real(wp) :: gbhmos_min = 1.0e-9_wp            ! [m/s] min boundary-layer conductance
      real(wp) :: min_canopy_depth = 5.0_wp         ! [m] CAS depth floor
      real(wp) :: canopy_freeboard  = 5.0_wp        ! [m] CAS depth above the tallest cohort
      !---~---
      !   The air between the ground and the canopy air (docs/science/canopy_aerodynamics.md eq. (16)):
      ! its eddy diffusivity K(z) = K_h u(z)/u_h + a_K u* h + k_K. a_K, ground_eddy_scale, stands for
      ! the canopy-scale eddies a local diffusivity misses (CLM4's dense-canopy 0.004 of u*, so a
      ! dense canopy's conductance is CLM4's); k_K, ground_eddy_floor [m2/s], for ED2's `kvwake`,
      ! 0.001, the eddies of the wakes of the plants. The Prandtl number is ED2's `tprandtl`.
      ! gamma_g is the stability factor of that air (Sakaguchi & Zeng 2009).
      !---~---
      real(wp) :: ground_eddy_scale = 0.004_wp      ! [-]    a_K, the share of u* h
      real(wp) :: ground_eddy_floor = 0.0_wp        ! [m2/s] k_K, the diffusivity that does not follow the wind
      real(wp) :: prandtl_turbulent = 0.74_wp       ! [-]    the turbulent Prandtl number
      real(wp) :: gamma_g = 0.5_wp
      !--- Boundary-layer heat:vapour ratio + air properties (linear-in-T).
      real(wp) :: gbh_2_gbw = 1.075_wp
      real(wp) :: kin_visc0 = 1.33e-5_wp, dkin_visc = 0.007_wp   ! kinematic viscosity [m2/s] @ t_ref_air
      real(wp) :: th_diff0  = 1.89e-5_wp, dth_diff  = 0.007_wp   ! thermal diffusivity [m2/s] @ t_ref_air
      real(wp) :: t_ref_air = 273.15_wp             ! [K] 0 C reference for the linear-in-T props
      !--- Nusselt coefficients -- flat plate (leaf).
      real(wp) :: aflat_lami = 0.60_wp, nflat_lami = 0.50_wp
      real(wp) :: aflat_turb = 0.032_wp, nflat_turb = 0.80_wp
      real(wp) :: bflat_lami = 0.50_wp, mflat_lami = 0.25_wp
      real(wp) :: bflat_turb = 0.19_wp, mflat_turb = 1.0_wp/3.0_wp
      !--- Nusselt coefficients -- cylinder (wood).
      real(wp) :: ocyli_lami = 0.32_wp, acyli_lami = 0.51_wp, ncyli_lami = 0.52_wp
      real(wp) :: ocyli_turb = 0.0_wp,  acyli_turb = 0.24_wp, ncyli_turb = 0.60_wp
      real(wp) :: bcyli_lami = 0.48_wp, mcyli_lami = 0.25_wp
      real(wp) :: bcyli_turb = 0.09_wp, mcyli_turb = 1.0_wp/3.0_wp
   end type aero_params_t

end module ed_biophysics_params
