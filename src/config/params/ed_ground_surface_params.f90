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

   public :: water_material_t, porous_material_t, ground_surface_layer_params_t, snow_tables_t
   public :: LITTER_LAYER, WATER_LAYER, N_POROUS, N_WATER_MAX, N_SURFACE, N_SURFACE_LAYER_MAX
   public :: SNOW_PATH_LEN, N_ALBEDO_Z, ALBEDO_Z_MIN, ALBEDO_Z_MAX, BAND_VIS, BAND_NIR, BEAM_DIRECT, BEAM_DIFFUSE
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

   integer, parameter :: SNOW_PATH_LEN = 1024   ! the snow data files' paths

   !---~---
   !   The snow albedo's table (snow_tables_t), by the grains' optical size z = sqrt(grain_shape_ratio
   ! r) u [m^0.5], r their radius and u the light's escape factor (snow_albedo): N_ALBEDO_Z
   ! points spaced evenly in log z from ALBEDO_Z_MIN, below grains of 1 um in grazing light, to
   ! ALBEDO_Z_MAX, above grains of 2 cm in light from straight above; a size beyond takes the
   ! end's. Numerical choices: 40 a decade keep linear interpolation within 1e-4 of the integral.
   ! Its bands and beams, its second and third indices.
   !---~---
   integer(ik), parameter :: N_ALBEDO_Z = 161_ik
   real(wp),    parameter :: ALBEDO_Z_MIN = 1.0e-4_wp, ALBEDO_Z_MAX = 1.0_wp
   integer(ik), parameter :: BAND_VIS = 1_ik, BAND_NIR = 2_ik, BEAM_DIRECT = 1_ik, BEAM_DIFFUSE = 2_ik

   !---~---
   !   [ground_surface_layer.water]: the water layer, snow, ice and the liquid they hold, a pack of
   ! layers. Snow falls at a density set by the air's temperature and the wind, and each layer's
   ! ice matrix settles (docs/science/ground_surface_layers.md §2). Its ice matrix conducts by a
   ! quadratic law in its density (conductivity_coeffs, Calonne et al. 2011's); its albedo blends
   ! snow's, solid ice's and standing water's (CLM5's lake ice and open water). Its free water
   ! beyond what its ice holds is the pond, which runs off above pond_capacity.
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
      !---~---
      !   New snow's density (new_snow_density): new_snow_density_min at and below new_snow_temp_low,
      ! rising as new_snow_density_coef times the degrees above it to new_snow_density_exponent up
      ! to new_snow_temp_high (Anderson 1976); colder, a quadratic in the degrees below 0 C of
      ! curvature new_snow_density_cold_curvature, through new_snow_density_min at
      ! new_snow_temp_low and held from its peak down (CLM5's); and wind packs it, by
      ! new_snow_wind_density times ((1 + tanh(wind / new_snow_wind_scale)) / 2) to
      ! new_snow_wind_exponent (van Kampenhout et al. 2017).
      !---~---
      real(wp) :: new_snow_density_min            = 50.0_wp      ! [kg/m3]
      real(wp) :: new_snow_density_coef           = 1.7_wp       ! [kg/m3/K^exponent]
      real(wp) :: new_snow_density_exponent       = 1.5_wp       ! [-]
      real(wp) :: new_snow_temp_low               = 258.15_wp    ! [K]
      real(wp) :: new_snow_temp_high              = 275.15_wp    ! [K]
      real(wp) :: new_snow_density_cold_curvature = 0.0333_wp    ! [kg/m3/K2]
      real(wp) :: new_snow_wind_density           = 266.861_wp   ! [kg/m3]
      real(wp) :: new_snow_wind_exponent          = 8.8_wp       ! [-]
      real(wp) :: new_snow_wind_scale             = 5.0_wp       ! [m/s]
      !---~---
      !   The matrix's settling (pack_compact), each a rate of its depth's fractional change:
      ! destructive metamorphism, metamorphism_rate times exp(-metamorphism_temp_coef (T0 - T)),
      ! slowed by exp(-metamorphism_density_decay (rho - metamorphism_density_limit)) above that
      ! density and quickened metamorphism_wet_factor times in a wet layer (Anderson 1976, CLM5's);
      ! the weight above it and half its own, over a viscosity overburden_viscosity
      ! f_liq (rho / overburden_density_scale) exp(overburden_temp_coef (T0 - T) +
      ! overburden_density_coef rho), f_liq = 1 / (1 + overburden_liquid_coef times its liquid's
      ! volume share) (Vionnet et al. 2012, the grain-shape factor at its largest, 4, folded in);
      ! and wind drift, the density relaxing to drift_density_max over drift_time_scale divided by
      ! the drift index the wind and the layer's mobility give, fading with depth (Vionnet et al.
      ! 2012, after Guyomarc'h and Merindol 1998): the mobility drift_mobility_const less
      ! drift_grain_coef times the grains' diameter less drift_density_coef times the density
      ! above new_snow_density_min (sphericity one); the index one plus the mobility less
      ! drift_wind_coef exp(-drift_wind_decay wind), at most drift_index_max, drifting where
      ! positive; its fading exp(-z / drift_decay_depth), z each drifting layer above and half
      ! its own, each counted as its thickness times drift_index_max less its index.
      !---~---
      real(wp) :: metamorphism_rate          = 2.777e-6_wp   ! [1/s]
      real(wp) :: metamorphism_temp_coef     = 0.04_wp       ! [1/K]
      real(wp) :: metamorphism_density_limit = 175.0_wp      ! [kg/m3]
      real(wp) :: metamorphism_density_decay = 0.046_wp      ! [m3/kg]
      real(wp) :: metamorphism_wet_factor    = 2.0_wp        ! [-]
      real(wp) :: overburden_viscosity       = 3.048948e7_wp ! [Pa s]
      real(wp) :: overburden_density_scale   = 250.0_wp      ! [kg/m3]
      real(wp) :: overburden_temp_coef       = 0.1_wp        ! [1/K]
      real(wp) :: overburden_density_coef    = 0.023_wp      ! [m3/kg]
      real(wp) :: overburden_liquid_coef     = 60.0_wp       ! [-]
      real(wp) :: drift_mobility_const       = 0.825_wp      ! [-]
      real(wp) :: drift_grain_coef           = 198.22_wp     ! [1/m] per metre of grain diameter
      real(wp) :: drift_density_coef         = 2.772e-3_wp   ! [m3/kg]
      real(wp) :: drift_wind_coef            = 2.868_wp      ! [-]
      real(wp) :: drift_wind_decay           = 0.085_wp      ! [s/m]
      real(wp) :: drift_index_max            = 3.25_wp       ! [-]
      real(wp) :: drift_decay_depth          = 0.1_wp        ! [m]
      real(wp) :: drift_time_scale           = 172800.0_wp   ! [s]
      real(wp) :: drift_density_max          = 350.0_wp      ! [kg/m3]
      !--- k = c(1) + c(2) rho + c(3) rho^2 [W/m/K], rho [kg/m3]: the conductivity law's shape.
      real(wp) :: conductivity_coeffs(3) = [0.024_wp, -1.23e-4_wp, 2.5e-6_wp]
      !---~---
      !   The grains (pack_grain_growth): dry, they grow by Flanner and Zender (2006)'s fit, read from
      ! grain_growth_file; wet, by Brun (1989)'s law, grain_wet_growth_coef times the liquid's mass
      ! share, to grain_wet_liquid_max, cubed over 4 pi r^2; ice that freezes in a layer has
      ! refrozen_radius. Snow's albedo per band is asymptotic radiative transfer's (Kokhanovsky and
      ! Zege 2004) over the spectrum of snow_optics_file, for grains whose absorption enhancement
      ! over one less their geometric asymmetry is grain_shape_ratio (Libois et al. 2013, 2014). The
      ! two file keys are the tables' (snow_tables_t), so this record, which the fast step copies,
      ! holds numbers only.
      !---~---
      real(wp) :: grain_wet_growth_coef  = 4.22e-13_wp  ! [m3/s]
      real(wp) :: grain_wet_liquid_max   = 0.1_wp       ! [-] the liquid's mass share the wet law holds to
      real(wp) :: refrozen_radius        = 1.0e-3_wp    ! [m]
      real(wp) :: grain_shape_ratio      = 5.714_wp     ! [-]
      real(wp) :: firn_density           = 550.0_wp    ! [kg/m3] a matrix up to this density has snow's optics
      real(wp) :: ice_closeoff_density   = 830.0_wp    ! [kg/m3] from this one solid ice's, linear between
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
   !   The snow pack's tables, from the files [ground_surface_layer.water] names (load_snow_tables):
   ! Flanner and Zender (2006)'s fit of dry grain growth, its parameters tau [m], kappa [-] and
   ! rate0 [m/s] at each temperature [K], temperature gradient [K/m] and density [kg/m3] of its
   ! grid, from the radius growth_r0 [m]; and snow's albedo per band and beam at each optical size
   ! (N_ALBEDO_Z), the spectrum's integral. The two keys, grain_growth_file and snow_optics_file, a
   ! key left empty naming ED-MORE's own file in its data directory; the files the tables were
   ! read from, '' before.
   !---~---
   type :: snow_tables_t
      character(len=SNOW_PATH_LEN) :: grain_growth_file = '', snow_optics_file = ''
      character(len=SNOW_PATH_LEN) :: growth_path = '', optics_path = ''
      real(wp) :: growth_r0 = 0.0_wp
      real(wp), allocatable :: growth_temp(:), growth_grad(:), growth_density(:)
      real(wp), allocatable :: growth_tau(:, :, :), growth_kappa(:, :, :), growth_rate0(:, :, :)   ! (temp, grad, density)
      real(wp) :: albedo(N_ALBEDO_Z, 2, 2) = 0.0_wp   ! (z, band, beam)
   end type snow_tables_t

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
      !--- The snow's tables: the [ground_surface_layer.water] file keys, and DERIVED, the tables read from them.
      type(snow_tables_t) :: snow_tables
   end type ground_surface_layer_params_t

end module ed_ground_surface_params
