! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_ground_surface_params -- the [ground_surface_layer] block: the layers on the soil, the
! litter and over it the water layer (snow, ice and ponded water), each a material with its own
! table (docs/science/ground_surface_layers.md).
! Types and codes only: a config leaf the kernels import without ed_config.
!---~---
module ed_ground_surface_params
   use ed_kinds,         only : wp, ik
   use ed_soil_hydr_lib, only : SOIL_RETENTION_VG, SOIL_RETENTION_CAMPBELL, kirchhoff_curve_t
   implicit none
   private

   public :: water_material_t, porous_material_t, ground_surface_layer_params_t
   public :: LITTER_LAYER, WATER_LAYER, N_POROUS, N_WATER_MAX, N_SURFACE, N_SURFACE_LAYER_MAX
   public :: SURFACE_LAYER_KINDS, MASS_FROM_NONE, MASS_FROM_METABOLIC_LITTER

   !---~---
   !   The surface layers' slots, counted up from the soil: the porous layers (1 to N_POROUS), the
   ! litter alone for now, and over them the water layer's layers, the pack, bottom first from
   ! WATER_LAYER, at most N_WATER_MAX of them (a storage bound; the config sets how many a run
   ! holds). The ground's surfaces, each exposed over its share of the ground, are the porous
   ! layers and the pack, whose surface is its top layer's: N_SURFACE of them, the pack's at
   ! WATER_LAYER.
   !---~---
   integer(ik), parameter :: LITTER_LAYER = 1_ik, N_POROUS = 1_ik, N_WATER_MAX = 12_ik
   integer(ik), parameter :: WATER_LAYER = N_POROUS + 1_ik, N_SURFACE = WATER_LAYER
   integer(ik), parameter :: N_SURFACE_LAYER_MAX = N_POROUS + N_WATER_MAX
   !--- Each slot's kind in slot order, which the state file records and checks (ed_init_restart).
   character(len=*), parameter :: SURFACE_LAYER_KINDS = 'litter' // repeat(' water', N_WATER_MAX)

   !---~---
   !   Where a porous layer's dry matter comes from (its mass_source): nowhere (no layer), or the
   ! above-ground metabolic litter pool.
   !---~---
   integer(ik), parameter :: MASS_FROM_NONE = 0_ik, MASS_FROM_METABOLIC_LITTER = 1_ik

   !---~---
   !   [ground_surface_layer.water]: the water layer, snow, ice and the liquid they hold, one
   ! layer. Its ice matrix conducts at conductivity_at_fresh at the fresh density, scaled to its own
   ! density by a quadratic law in density (conductivity_coeffs, Calonne et al. 2011's); its albedo
   ! blends snow's, solid ice's and standing water's (CLM5's lake ice and open water). Its free
   ! water beyond what its ice holds is the pond, which runs off above pond_capacity.
   !---~---
   type :: water_material_t
      !---~---
      !   The pack's layers (docs/science/ground_surface_layers.md §2): each one's target bottom
      ! below the pack's top [m], n_layer_bottoms of them, the pack holding one layer more than the
      ! list, the deepest bounded by none; a layer thicker than split_ratio times its target splits
      ! in place, one thinner than merge_ratio times the target of the layer above merges with a
      ! neighbour (the top one from below min_depth). CLM5's bounds by default.
      !---~---
      integer(ik) :: n_layer_bottoms = 4_ik
      real(wp)    :: layer_bottoms(N_WATER_MAX - 1) = reshape([0.02_wp, 0.07_wp, 0.18_wp, 0.41_wp],         &
                                                              [N_WATER_MAX - 1], pad=[0.0_wp])
      real(wp)    :: split_ratio = 1.5_wp                   ! [-]
      real(wp)    :: merge_ratio = 0.5_wp                   ! [-]
      !---~---
      !   The new snow's grain radius: new_snow_radius_cold below new_snow_radius_temp_cold, rising
      ! in the air temperature to new_snow_radius_warm at the freezing point (CLM5's ramp).
      !---~---
      real(wp) :: new_snow_radius_cold      = 54.526e-6_wp    ! [m]
      real(wp) :: new_snow_radius_warm      = 204.526e-6_wp   ! [m]
      real(wp) :: new_snow_radius_temp_cold = 243.15_wp       ! [K]
      real(wp) :: fresh_density          = 250.0_wp    ! [kg/m3] the bulk density snowfall adds depth at
      real(wp) :: conductivity_at_fresh  = 0.15_wp     ! [W/m/K] the matrix's thermal conductivity at fresh_density
      !--- k = c(1) + c(2) rho + c(3) rho^2 [W/m/K], rho [kg/m3]: the conductivity law's shape.
      real(wp) :: conductivity_coeffs(3) = [0.024_wp, -1.23e-4_wp, 2.5e-6_wp]
      real(wp) :: albedo_vis_fresh       = 0.95_wp     ! [-] fresh snow, visible (BATS)
      real(wp) :: albedo_nir_fresh       = 0.65_wp     ! [-] fresh snow, near infrared
      real(wp) :: albedo_vis_aged        = 0.518_wp    ! [-] wet (aged) snow, visible
      real(wp) :: albedo_nir_aged        = 0.435_wp    ! [-] wet (aged) snow, near infrared
      real(wp) :: albedo_vis_ice         = 0.60_wp     ! [-] solid ice, visible
      real(wp) :: albedo_nir_ice         = 0.40_wp     ! [-] solid ice, near infrared
      real(wp) :: albedo_vis_liquid      = 0.10_wp     ! [-] standing water, visible
      real(wp) :: albedo_nir_liquid      = 0.10_wp     ! [-] standing water, near infrared
      real(wp) :: emissivity             = 0.97_wp     ! [-] longwave emissivity
      real(wp) :: liquid_holding_frac    = 0.10_wp     ! [-] the layer's mass share its ice holds as liquid
      real(wp) :: cover_scale_factor     = 2.5_wp      ! [-] Niu & Yang (2007)'s cover scale over the roughness
      real(wp) :: cover_density_exponent = 1.0_wp      ! [-] its growth with the layer's density
      real(wp) :: cover_density_ref      = 100.0_wp    ! [kg/m3] the density the scale is referenced to
      real(wp) :: pond_capacity          = 5.0_wp      ! [kg/m2] the free water above which it runs off
      real(wp) :: initial_mass           = 0.0_wp      ! [kg/m2] the layer at a fresh start
      real(wp) :: initial_temp           = 270.0_wp    ! [K]     its temperature
   end type water_material_t

   !---~---
   !   [ground_surface_layer.litter]: a porous layer's material, its dry mass per volume, its
   ! thermal conductivity dry and saturated, and its water retention and conductivity as a soil
   ! layer's (ed_soil_hydr_lib): the curve's form, the water at saturation and at residual, its two
   ! parameters and the saturated conductivity; and where its matter comes from. Its cover of the
   ! ground is that of flat pieces: their one-sided area per dry mass, which with the layer's
   ! matter makes its area index, and their clumping index, one where they lie at random
   ! (porous_layer_cover). Its optics are its own: a shortwave albedo per band, the pieces being
   ! opaque, and a thermal emissivity.
   !---~---
   type :: porous_material_t
      integer(ik) :: mass_source  = MASS_FROM_NONE     ! MASS_FROM_*
      real(wp)    :: bulk_density = 0.0_wp             ! [kg/m3] dry mass per volume
      real(wp)    :: k_dry        = 0.0_wp             ! [W/m/K] thermal conductivity, dry
      real(wp)    :: k_wet        = 0.0_wp             ! [W/m/K] thermal conductivity, saturated
      integer(ik) :: retention    = SOIL_RETENTION_VG  ! SOIL_RETENTION_VG or SOIL_RETENTION_CAMPBELL
      real(wp)    :: theta_sat    = 0.0_wp             ! [m3/m3] water at saturation
      real(wp)    :: theta_res    = 0.0_wp             ! [m3/m3] residual water
      real(wp)    :: curve_par_a  = 0.0_wp             ! vG alpha [1/m], or Campbell's air-entry head [m, < 0]
      real(wp)    :: curve_par_n  = 0.0_wp             ! vG n [-], or Campbell's b [-]
      real(wp)    :: ksat         = 0.0_wp             ! [m/s] saturated conductivity
      real(wp)    :: area_per_mass = 0.0_wp            ! [m2/kg] its pieces' one-sided area per dry mass
      real(wp)    :: clumping     = 1.0_wp             ! [-] their clumping index (1: at random)
      real(wp)    :: albedo_vis   = 0.0_wp             ! [-] shortwave albedo, visible
      real(wp)    :: albedo_nir   = 0.0_wp             ! [-] shortwave albedo, near-infrared
      real(wp)    :: emissivity   = 1.0_wp             ! [-] thermal emissivity
   end type porous_material_t

   !---~---
   !   The [ground_surface_layer] block. A layer is a layer of the ground from min_depth: thinner
   ! matter stays where it came from. The litter is the above-ground metabolic litter pool's dry
   ! matter (Napoly et al. 2017's forest-floor values), retaining and conducting water as Letts et
   ! al. (2000)'s surface moss, the curve CLASS gives its litter and moss (Wu et al. 2016). Its
   ! pieces are fallen leaves at random, of a broadleaf litter's area per mass; its albedos are
   ! CLM5's for dead tree material (Dorman & Sellers 1989), and its emissivity CLM5's soil's.
   !---~---
   type :: ground_surface_layer_params_t
      real(wp) :: min_depth = 1.0e-4_wp                ! [m]
      type(water_material_t)  :: water
      type(porous_material_t) :: porous(N_POROUS) = [                                                      &
         porous_material_t(mass_source=MASS_FROM_METABOLIC_LITTER, bulk_density=45.0_wp, k_dry=0.10_wp,        &
                           k_wet=0.1294_wp, retention=SOIL_RETENTION_CAMPBELL, theta_sat=0.98_wp,              &
                           theta_res=0.01_wp, curve_par_a=-0.0103_wp, curve_par_n=2.3_wp, ksat=1.83e-3_wp,      &
                           area_per_mass=10.0_wp, clumping=1.0_wp, albedo_vis=0.16_wp, albedo_nir=0.39_wp,      &
                           emissivity=0.96_wp)]
      !--- DERIVED: each porous material's Kirchhoff table, a van Genuchten one's (build_kirchhoff_curve).
      type(kirchhoff_curve_t) :: porous_kirchhoff(N_POROUS)
   end type ground_surface_layer_params_t

end module ed_ground_surface_params
