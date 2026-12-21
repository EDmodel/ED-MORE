! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_canopy_radiation -- the canopy two-stream radiative transfer
! (docs/science/canopy_radiation_transfer.md), on plain arrays with no state of its own:
! cohorts run bottom (1) to top (ncoh) and every flux is absolute W/m2. ground_optics sets
! the ground's reflectance and emission, the lower boundary (§4). canopy_radiation blends
! each cohort's leaf and wood optics (§2), solves each band by the adding method
! (solve_band, layer_modes; §3) and splits each cohort's absorbed radiation into leaves and
! wood, each tissue emitting at its own temperature (§4). What the day fixes, the cohorts'
! areas and layers and each band's diffuse optics without snow in the crowns, a caller that
! keeps it builds once (build_radiation_structure). The per-PFT optics table is
! built at load (ed_pft_derive).
!---~---
module ed_canopy_radiation
   use ed_kinds,          only : wp, ik
   use ed_constants,      only : stefan_boltzmann, tiny_num, lnexp_max
   use ed_pft_params,     only : rad_pft_optics_t
   use ed_optics_lib,     only : gfun_direct
   use ed_numerics,       only : equal_height_layers, exp_minus_one
   implicit none
   private

   public :: ground_optics
   public :: canopy_radiation
   public :: rad_env_t, rad_out_t, ground_optics_env_t, ensure_rad_env, ensure_ground_optics_env
   public :: rad_structure_t, build_radiation_structure
   public :: layer_beam_sources   ! used only by the tests

   !---~---
   !   The largest single-scatter albedo a layer takes, off conservative scattering (omega
   ! 1), where the two-stream's diffuse rate m vanishes.
   !---~---
   real(wp), parameter :: OMEGA_MAX = 1.0_wp - 1.0e-6_wp     ! [-]
   !---~---
   !   The relative distance the beam's extinction is moved off the diffuse rate m, where the
   ! in-layer beam solution has a removable singularity.
   !---~---
   real(wp), parameter :: RESONANCE_REL = 1.0e-6_wp          ! [-]

   !---~---
   !   Per-band incident forcing and the ground boundary. In the thermal band the diffuse is
   ! the sky's longwave and grnd_emiss the ground's emission; in a shortwave band grnd_emiss
   ! is 0.
   !---~---
   type :: rad_env_t
      integer(ik) :: n_band = 0_ik                 ! number of bands
      real(wp)    :: cosz   = 1.0_wp               ! [-] cosine of the solar zenith angle (the beam extinction guards cosz -> 0)
      real(wp), allocatable :: incid_beam(:)       ! (band) [W/m2] direct-beam incident at canopy top
      real(wp), allocatable :: incid_diff(:)       ! (band) [W/m2] diffuse incident at canopy top
      real(wp), allocatable :: grnd_refl(:)        ! (band) [-] ground reflectance (albedo, or 1 - emissivity)
      real(wp), allocatable :: grnd_emiss(:)       ! (band) [W/m2] ground thermal emission (0 for SW)
   end type rad_env_t

   !---~---
   !   Returned fluxes: per band and cohort, the radiation absorbed by leaves and by wood [W/m2
   ! of ground]; per band, the albedo and the fluxes below the canopy.
   !---~---
   type :: rad_out_t
      integer(ik) :: n_band = 0_ik, n_coh = 0_ik   ! number of bands, number of cohorts
      real(wp), allocatable :: abs_leaf(:,:)       ! (band,cohort) [W/m2] absorbed by leaves
      real(wp), allocatable :: abs_wood(:,:)       ! (band,cohort) [W/m2] absorbed by wood
      real(wp), allocatable :: incid_top(:,:)      ! (band,cohort) [W/m2] beam + downward diffuse at its layer's top
      real(wp), allocatable :: albedo(:)           ! (band) [-] upward over incident at top; LW's includes emission (can be > 1)
      real(wp), allocatable :: dn_ground(:)        ! (band) [W/m2] downwelling below canopy (to ground)
      real(wp), allocatable :: up_ground(:)        ! (band) [W/m2] upwelling from ground into canopy
   end type rad_out_t

   !---~---
   !   The ground's optical state, the two-stream's lower boundary: bare soil, blended toward
   ! the snowpack's optics (docs/science/canopy_radiation_transfer.md §4).
   !---~---
   type :: ground_optics_env_t
      integer(ik)           :: n_band = 0_ik     ! number of bands
      real(wp), allocatable :: soil_albedo(:)    ! (band) [-] shortwave ground albedo; unused for emission bands
      real(wp)              :: soil_emiss = 0.95_wp   ! [-] thermal emissivity of the ground
      real(wp)              :: soil_temp  = 298.0_wp  ! [K] ground (skin) temperature
   end type ground_optics_env_t

   !---~---
   !   One layer's diffuse two-stream modes (docs/science/canopy_radiation_transfer.md eqs.
   ! (8)-(9a)), which the layer's diffuse transfer and its beam's sources share (layer_modes,
   ! beam_sources): its attenuation att and backscatter sigb, the diffuse rate m and the
   ! semi-infinite reflectance rinf, e = exp(-m etai), 1 - e**2 and the denominator
   ! d = 1 - rinf**2 e**2; and its diffuse reflectance rdd, transmittance tdd and absorptance adiff.
   !---~---
   type :: layer_modes_t
      real(wp) :: att = 1.0_wp, sigb = 0.0_wp, m = 0.0_wp, rinf = 0.0_wp   ! [-], [-], [1/(m2/m2)], [-]
      real(wp) :: e = 1.0_wp, one_e2 = 0.0_wp, d = 1.0_wp                   ! [-]
      real(wp) :: rdd = 0.0_wp, tdd = 1.0_wp, adiff = 0.0_wp                ! [-]
   end type layer_modes_t

   !---~---
   !   One band's diffuse optics over the canopy, which neither the sun nor the tissues'
   ! temperatures change (band_diffuse_optics): each cohort's leaf and wood single-scatter albedos
   ! ol and ow (under its crown's snow), its blended omega, asymmetry gc and backscatter beta, its
   ! leaves' share of the diffuse light it absorbs and its absorptivity-weighted area
   ! wabs = (1 - omega) etai; and each layer's omega, gc, beta, summed wabs and modes.
   !---~---
   type :: band_diffuse_t
      real(wp), allocatable :: ol(:), ow(:), omega(:), gc(:), beta(:), leaf_frac(:), wabs(:)   ! (cohort) [-], wabs [m2/m2]
      real(wp), allocatable :: omega_l(:), gc_l(:), beta_l(:), wsum_l(:)                        ! (layer) [-], wsum_l [m2/m2]
      type(layer_modes_t), allocatable :: modes(:)                                              ! (layer)
   end type band_diffuse_t

   !---~---
   !   The canopy as the two-stream sees it apart from the sun, the tissues' temperatures and the
   ! crowns' snow: what changes only when the cohorts do, once a day (build_radiation_structure).
   ! Cohorts bottom (1) to top: each one's clumped leaf, wood and total area index, its leaves' and
   ! wood's shares of that area and its layer (cohorts of exactly equal height share one,
   ! equal_height_layers); each layer's members and area; and each band's diffuse optics of the
   ! crowns without snow (band_diffuse_t). A step with snow in the crowns blends its shortwave
   ! bands afresh.
   !---~---
   type :: rad_structure_t
      integer(ik) :: ncoh = -1_ik, nlayer = 0_ik, n_band = 0_ik    ! cohorts (-1: not built), layers, bands
      integer(ik), allocatable :: lyr(:), nmemb(:)                 ! each cohort's layer; each layer's members
      real(wp),    allocatable :: elai(:), ewai(:), etai(:)        ! (cohort) [m2/m2] clumped leaf, wood and total area index
      real(wp),    allocatable :: wl(:), ww(:)                     ! (cohort) [-] the leaves' and wood's shares of etai
      real(wp),    allocatable :: etai_l(:)                        ! (layer) [m2/m2] each layer's area index
      type(band_diffuse_t), allocatable :: band(:)                 ! (band) the snow-free crowns' diffuse optics
   end type rad_structure_t

contains

   !---~---
   !   One band's diffuse optics over the canopy (docs/science/canopy_radiation_transfer.md eqs.
   ! (5)-(7)): each cohort's leaf and wood optics blended by its clumped areas, and each layer's from
   ! its cohorts', with the layer's diffuse modes (layer_modes). The diffuse light meets leaves and
   ! wood in proportion to their areas. A cohort with no leaf or wood area takes the leaf optics, and
   ! one that absorbs nothing has its leaf share 1. Where snow lies in a crown (snow_cover, a
   ! shortwave band), its leaves and wood scatter as their own surface and the snow's mixed by the
   ! share it covers (snow_on_surface). The layers aggregate their cohorts by area index etai; gc is
   ! recovered from beta = 0.5*(1+gc) and averaged. A one-member layer takes its cohort's values, so
   ! a tie-free canopy is its cohorts bit for bit.
   !---~---
   subroutine band_diffuse_optics(optics, band, pft, rs, bd, snow_cover, snow_reflect, snow_transmit)
      type(rad_pft_optics_t), intent(in)    :: optics     ! the per-PFT optics table
      integer(ik),            intent(in)    :: band       ! band index
      integer(ik),            intent(in)    :: pft(:)     ! each cohort's PFT, bottom to top
      type(rad_structure_t),  intent(in)    :: rs         ! the cohorts' areas and layers
      type(band_diffuse_t),   intent(inout) :: bd
      real(wp), optional,     intent(in)    :: snow_cover(:)                     ! [-] the share of its leaves and wood snow covers
      real(wp), optional,     intent(in)    :: snow_reflect(:), snow_transmit(:) ! (band) [-] the snow's
      integer(ik) :: i, ip, il, ncoh, nlayer
      real(wp)    :: aleaf, awood, gl, gw
      ncoh   = rs%ncoh
      nlayer = rs%nlayer
      call ensure_band_diffuse(bd, max(ncoh, 1_ik))
      do i = 1_ik, ncoh
         ip = pft(i)
         !--- The leaves' and wood's single-scatter albedo and asymmetry, under the crown's snow.
         bd%ol(i) = optics%omega_leaf(band,ip)
         gl       = optics%g_leaf(band,ip)
         bd%ow(i) = optics%omega_wood(band,ip)
         gw       = optics%g_wood(band,ip)
         if (present(snow_cover)) then
            if (snow_cover(i) > 0.0_wp .and. .not. optics%has_emission(band)) then
               call snow_on_surface(snow_cover(i), snow_reflect(band), snow_transmit(band), optics%bf(ip), bd%ol(i), gl)
               call snow_on_surface(snow_cover(i), snow_reflect(band), snow_transmit(band), optics%bf_wood(ip), bd%ow(i), &
                                    gw)
            end if
         end if
         !--- Area-weighted single-scatter albedo and leaf-angle asymmetry.
         bd%omega(i) = rs%wl(i) * bd%ol(i) + rs%ww(i) * bd%ow(i)
         bd%gc(i)    = rs%wl(i) * gl + rs%ww(i) * gw
         bd%beta(i)  = 0.5_wp * (1.0_wp + bd%gc(i))
         !--- Leaf share of absorbed diffuse radiation (absorptivity 1-omega, clumping-weighted).
         aleaf = (1.0_wp - bd%ol(i)) * rs%elai(i)
         awood = (1.0_wp - bd%ow(i)) * rs%ewai(i)
         if (aleaf + awood > tiny_num) then
            bd%leaf_frac(i) = aleaf / (aleaf + awood)
         else
            bd%leaf_frac(i) = 1.0_wp
         end if
         !--- The absorptivity-weighted area, the weight leaf_frac is built from and a layer's members share its light by.
         bd%wabs(i) = (1.0_wp - bd%omega(i)) * rs%etai(i)
      end do
      bd%omega_l(1:nlayer) = 0.0_wp
      bd%beta_l(1:nlayer)  = 0.0_wp
      bd%wsum_l(1:nlayer)  = 0.0_wp
      do i = 1_ik, ncoh
         il = rs%lyr(i)
         bd%omega_l(il) = bd%omega_l(il) + bd%omega(i) * rs%etai(i)
         bd%beta_l(il)  = bd%beta_l(il)  + (2.0_wp*bd%beta(i) - 1.0_wp) * rs%etai(i)    ! accumulate gc*etai
         bd%wsum_l(il)  = bd%wsum_l(il)  + bd%wabs(i)
      end do
      do il = 1_ik, nlayer
         if (rs%nmemb(il) == 1_ik) cycle       ! single member: filled verbatim below, bit-identical
         if (rs%etai_l(il) > tiny_num) then
            bd%omega_l(il) = bd%omega_l(il) / rs%etai_l(il)
            bd%gc_l(il)    = bd%beta_l(il)  / rs%etai_l(il)
         else
            bd%omega_l(il) = 0.0_wp
            bd%gc_l(il)    = 0.0_wp
         end if
         bd%beta_l(il) = 0.5_wp * (1.0_wp + bd%gc_l(il))
      end do
      do i = 1_ik, ncoh
         if (rs%nmemb(rs%lyr(i)) /= 1_ik) cycle
         il = rs%lyr(i)
         bd%omega_l(il) = bd%omega(i)
         bd%beta_l(il)  = bd%beta(i)
         bd%gc_l(il)    = bd%gc(i)
      end do
      do il = 1_ik, nlayer
         call layer_modes(bd%omega_l(il), bd%beta_l(il), rs%etai_l(il), bd%modes(il))
      end do
   end subroutine band_diffuse_optics

   !---~---
   !   The beam's optics of each cohort in one band (docs/science/canopy_radiation_transfer.md
   ! eqs. (5)-(7)), from its diffuse optics (bd) and the sun's angle. The beam meets leaves and
   ! wood in proportion to the area each shows the sun, area times its extinction; so the beam's
   ! albedo omega_beam and the leaves' share of the beam they absorb, beam_leaf_frac, weight the two
   ! by interception. Its extinction is the area-weighted mean of the tissues', written so that
   ! equal tissue extinctions give exactly kleaf. hleaf and hwood are the areas the sun sees;
   ! beta0 = (1 + gc/k)/2 is the mean of the tissues' upscatter (1 + g/k)/2 weighted by them.
   ! Without a beam in the band (has_beam) the beam's optics multiply nothing, and take their
   ! no-beam values.
   !---~---
   pure subroutine blend_beam(has_beam, rs, bd, kleaf, kwood, kdir, beta0, omega_beam, beam_leaf_frac)
      logical,               intent(in)  :: has_beam    ! a direct beam arrives in the band
      type(rad_structure_t), intent(in)  :: rs          ! the cohorts' areas
      type(band_diffuse_t),  intent(in)  :: bd          ! the band's diffuse optics
      real(wp),              intent(in)  :: kleaf(:), kwood(:)   ! [-] beam extinction per unit leaf, wood area
      real(wp),              intent(out) :: kdir(:), beta0(:), omega_beam(:), beam_leaf_frac(:)   ! [-]
      real(wp)    :: hleaf, hwood, sw, aleaf, awood
      integer(ik) :: i
      do i = 1_ik, rs%ncoh
         if (has_beam) then
            kdir(i)  = kleaf(i) + rs%ww(i) * (kwood(i) - kleaf(i))
            beta0(i) = 0.5_wp * (1.0_wp + bd%gc(i) / max(kdir(i), tiny_num))
            hleaf    = rs%elai(i) * kleaf(i)
            hwood    = rs%ewai(i) * kwood(i)
            sw       = 0.0_wp                                 ! wood's share of the intercepted beam
            if (hleaf + hwood > tiny_num) sw = hwood / (hleaf + hwood)
            omega_beam(i) = bd%ol(i) + sw * (bd%ow(i) - bd%ol(i))
            aleaf = (1.0_wp - bd%ol(i)) * hleaf
            awood = (1.0_wp - bd%ow(i)) * hwood
            if (aleaf + awood > tiny_num) then
               beam_leaf_frac(i) = aleaf / (aleaf + awood)
            else
               beam_leaf_frac(i) = 1.0_wp
            end if
         else
            kdir(i)  = 0.0_wp
            beta0(i) = 0.0_wp
            omega_beam(i) = bd%omega(i)
            beam_leaf_frac(i) = bd%leaf_frac(i)
         end if
      end do
   end subroutine blend_beam

   !---~---
   !   A surface a share s of which snow covers (docs/science/canopy_radiation_transfer.md §2): its
   ! reflectance and transmittance are its own and the snow's mixed by area, so its single-scatter
   ! albedo omega = rho + tau and omega g = bf (rho - tau), the snow lying at the surface's angles
   ! (its bf), mix the same way (CLM5 mixes omega and omega beta by the snow's cover; Lawrence et
   ! al. 2018, eqs. 2.3.5-2.3.7). omega and g in: the bare surface's; out: the covered surface's.
   !---~---
   pure subroutine snow_on_surface(s, snow_rho, snow_tau, bf, omega, g)
      real(wp), intent(in)    :: s                    ! [-] the share snow covers
      real(wp), intent(in)    :: snow_rho, snow_tau   ! [-] the snow's reflectance and transmittance
      real(wp), intent(in)    :: bf                   ! [-] the surface's <cos^2 theta>
      real(wp), intent(inout) :: omega, g             ! [-]
      real(wp) :: omega_g
      omega_g = (1.0_wp - s) * omega * g + s * bf * (snow_rho - snow_tau)
      omega   = (1.0_wp - s) * omega + s * (snow_rho + snow_tau)
      g       = 0.0_wp
      if (omega > tiny_num) g = omega_g / omega
   end subroutine snow_on_surface

   !---~---
   !   Ground optics: the two-stream's lower boundary, bare soil blended toward the snowpack
   ! (docs/science/canopy_radiation_transfer.md §4).
   !---~---

   !---~---
   !   Per-band ground reflectance and emission: the ground albedo and 0 for a shortwave band,
   ! 1 - emissivity and emissivity * sigma * T_soil^4 for a thermal band.
   !---~---
   subroutine ground_optics(surf, n_band, has_emission, grnd_refl, grnd_emiss)
      type(ground_optics_env_t), intent(in)  :: surf   ! the ground's albedo, emissivity and temperature
      integer(ik),           intent(in)  :: n_band     ! number of bands
      logical,               intent(in)  :: has_emission(n_band)   ! true for a thermal (emitting) band
      real(wp),              intent(out) :: grnd_refl(n_band)      ! [-] ground reflectance
      real(wp),              intent(out) :: grnd_emiss(n_band)     ! [W/m2] ground emission
      integer(ik) :: b
      do b = 1_ik, n_band
         if (has_emission(b)) then
            grnd_refl(b)  = 1.0_wp - surf%soil_emiss
            grnd_emiss(b) = surf%soil_emiss * stefan_boltzmann * surf%soil_temp ** 4
         else
            grnd_refl(b)  = surf%soil_albedo(b)
            grnd_emiss(b) = 0.0_wp
         end if
      end do
   end subroutine ground_optics

   !--- Two-stream solver: the single-band adding-method solve over the layer stack.

   !---~---
   !   Solve one band over the layers, bottom to top, by the adding method
   ! (docs/science/canopy_radiation_transfer.md §3), each layer's diffuse transfer its modes'
   ! (layer_modes_t). Returns each layer's absorbed flux
   ! and the beam + downward diffuse at its top, the ground's downward and upward fluxes,
   ! and the albedo (upward over incident at the top; 0 when nothing is incident). A layer's
   ! absorption is what its own absorptances take of the light reaching it, less its emission,
   ! not the difference of the fluxes around it: those are the column's, and their difference
   ! is their round-off, ~1e-13 W/m2, whatever the layer's area (eq. (13)).
   !---~---
   subroutine solve_band(ncoh, etai, modes, omega_beam, beta0, kdir, emission, incid_beam, &
                         incid_diff, grnd_refl, grnd_emiss, has_beam, has_emission,           &
                         absorbed, beam_hit, incident, dn_ground, up_ground, albedo)
      integer(ik), intent(in)  :: ncoh   ! number of layers (one cohort, or a group of equally tall cohorts)
      real(wp),    intent(in)  :: etai(ncoh)                   ! [m2/m2] area index
      type(layer_modes_t), intent(in) :: modes(ncoh)           ! each layer's diffuse modes and transfer
      real(wp),    intent(in)  :: omega_beam(ncoh), beta0(ncoh), kdir(ncoh) ! [-] the beam's scattering and extinction
      real(wp),    intent(in)  :: emission(ncoh)   ! [W/m2] blackbody emission sigma T^4 (thermal band)
      real(wp),    intent(in)  :: incid_beam, incid_diff, grnd_refl, grnd_emiss   ! [W/m2], [W/m2], [-], [W/m2]
      logical,     intent(in)  :: has_beam, has_emission   ! the band carries a direct beam; it carries emission
      real(wp),    intent(out) :: absorbed(ncoh), incident(ncoh)   ! [W/m2] absorbed; beam + down diffuse at the top
      real(wp),    intent(out) :: beam_hit(ncoh)                   ! [W/m2] beam the layer intercepts
      real(wp),    intent(out) :: dn_ground, up_ground, albedo     ! [W/m2], [W/m2], [-]

      real(wp), dimension(ncoh)   :: sup, sdn                    ! layer up/down sources
      real(wp), dimension(ncoh)   :: beam_up, beam_dn, emit_face ! its scattered beam, emission per face
      real(wp), dimension(ncoh+1) :: down0                       ! direct-beam profile (interfaces)
      real(wp), dimension(0:ncoh) :: rbel, sbel                  ! reflectance & up-source of stack below
      real(wp), dimension(ncoh)   :: din, dbot, uup, utop        ! diffuse fluxes per layer
      real(wp) :: denom, incid_tot
      integer(ik) :: i

      !--- Direct-beam profile: Beer's law from the top down (each layer covers the ground).
      if (has_beam) then
         down0(ncoh+1) = incid_beam
         do i = ncoh, 1_ik, -1_ik
            down0(i) = down0(i+1) * exp(-min(kdir(i) * etai(i), lnexp_max))
         end do
      else
         down0(1:ncoh+1) = 0.0_wp                    ! no beam: zero the whole profile, incl. top face
      end if

      !--- The sources at each layer's faces: the beam it scatters, as it leaves the layer, and its emission.
      do i = 1_ik, ncoh
         beam_up(i) = 0.0_wp
         beam_dn(i) = 0.0_wp
         if (has_beam) call beam_sources(modes(i), omega_beam(i), beta0(i), kdir(i), etai(i), down0(i+1),         &
                                         beam_up(i), beam_dn(i))
         emit_face(i) = 0.0_wp
         if (has_emission) emit_face(i) = modes(i)%adiff * emission(i)
         sup(i) = beam_up(i) + emit_face(i)                       ! up-source (top of layer)
         sdn(i) = beam_dn(i) + emit_face(i)                       ! down-source (bottom of layer)
      end do

      !---~---
      !   Bottom-up sweep: reflectance and upward source of {ground + layers 1..i}. The
      ! ground's source is its emission plus its reflected direct beam; rbel(0) reflects the
      ! diffuse.
      !---~---
      rbel(0) = grnd_refl
      sbel(0) = grnd_emiss + grnd_refl * down0(1)
      do i = 1_ik, ncoh
         denom   = 1.0_wp - rbel(i-1) * modes(i)%rdd
         rbel(i) = modes(i)%rdd + modes(i)%tdd * modes(i)%tdd * rbel(i-1) / denom
         sbel(i) = sup(i) + modes(i)%tdd * (sbel(i-1) + rbel(i-1) * sdn(i)) / denom
      end do

      !--- Top-down sweep: recover diffuse fluxes at every interface.
      din(ncoh) = incid_diff
      do i = ncoh, 1_ik, -1_ik
         denom   = 1.0_wp - modes(i)%rdd * rbel(i-1)
         dbot(i) = (modes(i)%tdd * din(i) + sdn(i) + modes(i)%rdd * sbel(i-1)) / denom
         uup(i)  = sbel(i-1) + rbel(i-1) * dbot(i)                         ! up flux at bottom of layer i
         utop(i) = modes(i)%rdd * din(i) + modes(i)%tdd * uup(i) + sup(i)  ! up flux at top of layer i
         if (i > 1_ik) din(i-1) = dbot(i)
      end do

      !---~---
      !   Absorbed per layer (eq. (13)): the beam it intercepts less the part it scatters, its
      ! diffuse absorptance's share of the diffuse reaching its two faces, less its emission from
      ! both. Every term is proportional to the layer's area as it thins. incident = the beam and
      ! downward diffuse reaching the layer's top (the light a cohort sees).
      !---~---
      do i = 1_ik, ncoh
         beam_hit(i) = 0.0_wp
         if (has_beam) beam_hit(i) = -down0(i+1) * exp_minus_one(-min(kdir(i) * etai(i), lnexp_max))
         absorbed(i) = (beam_hit(i) - beam_up(i) - beam_dn(i)) + modes(i)%adiff * (din(i) + uup(i))   &
                       - 2.0_wp * emit_face(i)
         incident(i) = down0(i+1) + din(i)
      end do

      !--- Ground and top-of-canopy diagnostics.
      dn_ground = dbot(1) + down0(1)                              ! diffuse + beam reaching the ground
      up_ground = uup(1)                                          ! upwelling leaving the ground
      albedo    = 0.0_wp
      incid_tot = incid_beam + incid_diff
      if (incid_tot > tiny_num) albedo = utop(ncoh) / incid_tot
   end subroutine solve_band

   !---~---
   !   A homogeneous layer's diffuse modes (layer_modes_t) and its diffuse reflectance rdd,
   ! transmittance tdd and absorptance adiff = 1 - rdd - tdd, the Stokes formulas
   ! (docs/science/canopy_radiation_transfer.md eqs. (8)-(9) and (9a)). The two that vanish as the
   ! layer thins, rdd and adiff, are written with exp_minus_one, so they stay proportional to its
   ! area however thin it is: 1 - e**2 and 1 - rdd - tdd computed as differences are 0, or
   ! round-off, below an area of 1e-16. A layer without backscatter reflects nothing. The beam's
   ! sources (beam_sources) read the same modes.
   !---~---
   pure subroutine layer_modes(omega, beta, etai, md)
      real(wp),            intent(in)  :: omega, beta, etai   ! [-] single-scatter albedo, [-] backscatter, [m2/m2] area index
      type(layer_modes_t), intent(out) :: md
      real(wp) :: w, x, em2
      w       = min(omega, OMEGA_MAX)                 ! guard the conservative-scattering singularity
      md%sigb = w * beta                              ! backward diffuse scattering
      md%att  = 1.0_wp - w * (1.0_wp - beta)          ! diffuse attenuation, 1 less the forward scattering
      md%m    = sqrt(max(md%att * md%att - md%sigb * md%sigb, 0.0_wp))
      if (md%sigb < tiny_num) then                    ! no backscatter -> no diffuse reflectance
         x        = min(md%att * etai, lnexp_max)
         md%rdd   = 0.0_wp
         md%tdd   = exp(-x)
         md%adiff = -exp_minus_one(-x)
         md%rinf  = 0.0_wp
         md%e     = exp(-min(md%m * etai, lnexp_max))
         md%d     = 1.0_wp - md%rinf * md%rinf * md%e * md%e
         md%one_e2 = -exp_minus_one(-min(2.0_wp * md%m * etai, lnexp_max))
         return
      end if
      md%rinf = (md%att - md%m) / md%sigb
      x       = min(md%m * etai, lnexp_max)
      md%e    = exp(-x)
      md%d    = 1.0_wp - md%rinf * md%rinf * md%e * md%e
      !--- 1 - e**2, the transfer's and the beam's sources' (past lnexp_max/2 it is 1, however it is clipped).
      em2       = exp_minus_one(-2.0_wp * x)
      md%one_e2 = -em2
      md%tdd    = (1.0_wp - md%rinf * md%rinf) * md%e / md%d
      md%rdd    = -md%rinf * em2 / md%d
      md%adiff  = -(1.0_wp - md%rinf) * exp_minus_one(-x) / (1.0_wp + md%rinf * md%e)   ! (1 - rinf)(1 - e)/(1 + rinf e)
   end subroutine layer_modes

   !---~---
   !   The diffuse light a homogeneous layer scatters out of the beam entering its top, as it
   ! leaves the layer's two faces (docs/science/canopy_radiation_transfer.md eqs.
   ! (10)-(11)): the two-stream equations with the beam's source omega_beam k S0 exp(-k x)
   ! through the layer's depth, split up by beta0 and down by 1 - beta0, solved exactly with
   ! no diffuse entering either face. Their solution is a particular part in exp(-k x) plus
   ! the layer's two diffuse modes (md, layer_modes). The adding method then combines the layers exactly,
   ! so the light does not depend on how a canopy is cut into cohorts. omega_beam is the
   ! albedo of what the beam hits, which differs from the diffuse omega when leaves and wood
   ! catch the beam in other proportions than their areas. Both sources vanish with the
   ! layer's depth; they are written in the factors that do, 1 - e**2, 1 - e ek and ek - e,
   ! each by exp_minus_one, so a thin layer scatters in proportion to its area (eqs.
   ! (11a)-(11b)). Summed as the solution's terms, which cancel at e = ek = 1, a layer below
   ! an area of 1e-16 scatters round-off of the beam's size instead.
   !---~---
   pure subroutine beam_sources(md, omega_beam, beta0, kdir, etai, beam_top, src_up, src_dn)
      type(layer_modes_t), intent(in) :: md          ! the layer's diffuse modes
      real(wp), intent(in)  :: omega_beam, beta0     ! [-] the beam's single-scatter albedo and upscatter
      real(wp), intent(in)  :: kdir, etai            ! [-] beam extinction per unit area; [m2/m2] area index
      real(wp), intent(in)  :: beam_top              ! [W/m2] beam entering the layer's top
      real(wp), intent(out) :: src_up, src_dn        ! [W/m2] scattered beam leaving the top and the bottom
      real(wp) :: m, rinf, k, det, a_up, b_dn, e, ek, one_eek, ek_e
      m    = md%m
      rinf = md%rinf
      e    = md%e
      k = kdir
      if (abs(m - k) < RESONANCE_REL * m) k = m * (1.0_wp + RESONANCE_REL)
      !--- The particular solution, up a_up e^(-k x) and down b_dn e^(-k x).
      det  = m * m - k * k
      a_up = omega_beam * k * beam_top * (beta0 * (md%att - k) + md%sigb * (1.0_wp - beta0)) / det
      b_dn = omega_beam * k * beam_top * ((1.0_wp - beta0) * (md%att + k) + md%sigb * beta0) / det
      !---~---
      !   With the diffuse modes' weights set so that no diffuse enters the top or the bottom,
      ! the sources in the factors that vanish with the depth: 1 - e**2, 1 - e ek, and ek - e
      ! taken from the smaller exponential, so nothing overflows.
      !---~---
      ek = exp(-min(k * etai, lnexp_max))
      one_eek = -exp_minus_one(-min((m + k) * etai, lnexp_max))
      if (m >= k) then
         ek_e = -ek * exp_minus_one(-min((m - k) * etai, lnexp_max))
      else
         ek_e = e * exp_minus_one(-min((k - m) * etai, lnexp_max))
      end if
      src_up = rinf * md%one_e2 * (rinf * e * ek * a_up - b_dn) / md%d + a_up * one_eek
      src_dn = (b_dn * (ek_e + rinf * rinf * e * one_eek) - rinf * a_up * ek * md%one_e2) / md%d
   end subroutine beam_sources

   !--- beam_sources of a layer of diffuse optics omega and beta and area index etai (the tests').
   pure subroutine layer_beam_sources(omega, beta, omega_beam, beta0, kdir, etai, beam_top, src_up, src_dn)
      real(wp), intent(in)  :: omega, beta, omega_beam, beta0, kdir, etai, beam_top   ! as beam_sources'
      real(wp), intent(out) :: src_up, src_dn                                         ! [W/m2]
      type(layer_modes_t) :: md
      call layer_modes(omega, beta, etai, md)
      call beam_sources(md, omega_beam, beta0, kdir, etai, beam_top, src_up, src_dn)
   end subroutine layer_beam_sources

   !--- The patch's radiation: every band for one patch, the module's entry point.

   !---~---
   !   build_radiation_structure -- the canopy's part the day fixes (rad_structure_t), cohorts
   ! bottom (1) to top: their clumped areas (lai and wai are unclumped), their layers and each
   ! band's diffuse optics without snow in the crowns. Its arrays are kept when they still fit.
   !---~---
   subroutine build_radiation_structure(optics, n_band, ncoh, pft, height, lai, wai, rs)
      type(rad_pft_optics_t), intent(in)    :: optics     ! the per-PFT optics table
      integer(ik),            intent(in)    :: n_band     ! number of bands
      integer(ik),            intent(in)    :: ncoh       ! number of cohorts
      integer(ik),            intent(in)    :: pft(:)     ! each cohort's PFT
      real(wp),               intent(in)    :: height(:)  ! [m] ascending; exact ties are co-dominant
      real(wp),               intent(in)    :: lai(:), wai(:)   ! [m2/m2]
      type(rad_structure_t),  intent(inout) :: rs
      integer(ik) :: i, ip, b
      call ensure_rad_structure(rs, n_band, max(ncoh, 1_ik))
      rs%ncoh   = ncoh
      rs%n_band = n_band
      rs%nlayer = 0_ik
      if (ncoh < 1_ik) return
      !--- Clumping-corrected leaf & wood area indices (per cohort); total etai, and the leaves' and wood's shares.
      do i = 1_ik, ncoh
         ip         = pft(i)
         rs%elai(i) = optics%clumping_leaf(ip) * lai(i)
         rs%ewai(i) = optics%clumping_wood(ip) * wai(i)
         rs%etai(i) = rs%elai(i) + rs%ewai(i)
         if (rs%etai(i) > tiny_num) then
            rs%wl(i) = rs%elai(i) / rs%etai(i)
            rs%ww(i) = rs%ewai(i) / rs%etai(i)
         else
            rs%wl(i) = 1.0_wp
            rs%ww(i) = 0.0_wp
         end if
      end do
      !---~---
      !   Cohorts of exactly equal height share one layer (equal_height_layers), as the
      ! demography's update_overtopping_lai treats them; a one-member layer is its cohort,
      ! bit for bit.
      !---~---
      call equal_height_layers(height, ncoh, rs%lyr(1:ncoh), rs%nlayer)
      rs%nmemb(1:rs%nlayer)  = 0_ik
      rs%etai_l(1:rs%nlayer) = 0.0_wp
      do i = 1_ik, ncoh
         rs%nmemb(rs%lyr(i))  = rs%nmemb(rs%lyr(i)) + 1_ik
         rs%etai_l(rs%lyr(i)) = rs%etai_l(rs%lyr(i)) + rs%etai(i)
      end do
      do b = 1_ik, n_band
         call band_diffuse_optics(optics, b, pft, rs, rs%band(b))
      end do
   end subroutine build_radiation_structure

   !--- The structure's arrays for n cohorts and n_band bands, kept when they already hold them.
   pure subroutine ensure_rad_structure(rs, n_band, n)
      type(rad_structure_t), intent(inout) :: rs
      integer(ik),           intent(in)    :: n_band, n
      if (allocated(rs%elai)) then
         if (size(rs%elai, kind=ik) /= n) deallocate(rs%lyr, rs%nmemb, rs%elai, rs%ewai, rs%etai, rs%wl, rs%ww,  &
                                                       rs%etai_l)
      end if
      if (.not. allocated(rs%elai)) allocate(rs%lyr(n), rs%nmemb(n), rs%elai(n), rs%ewai(n), rs%etai(n), rs%wl(n),  &
                                              rs%ww(n), rs%etai_l(n))
      if (allocated(rs%band)) then
         if (size(rs%band, kind=ik) /= n_band) deallocate(rs%band)
      end if
      if (.not. allocated(rs%band)) allocate(rs%band(n_band))
   end subroutine ensure_rad_structure

   !---~---
   !   Solve every band for one patch (docs/science/canopy_radiation_transfer.md §4), cohorts
   ! bottom (1) to top (ncoh), and split each cohort's absorbed radiation into leaves and
   ! wood. lai and wai are unclumped (clumping is applied here); leaf_temp and wood_temp
   ! drive the thermal emission. snow_cover, with the snow's reflectance and transmittance per
   ! band, is the share of each cohort's leaves and wood the crowns' snow covers. structure is
   ! the canopy's part the day fixes, built for these cohorts (build_radiation_structure); without
   ! it the solve builds its own.
   !---~---
   subroutine canopy_radiation(optics, forcing, ncoh, pft, height, lai, wai, leaf_temp, wood_temp, flux,      &
                               snow_cover, snow_reflect, snow_transmit, n_dark, exact_skips, structure)
      type(rad_pft_optics_t), intent(in)  :: optics     ! the per-PFT optics table
      type(rad_env_t),    intent(in)  :: forcing        ! per-band incident radiation and ground boundary
      integer(ik),            intent(in)  :: ncoh       ! number of cohorts
      integer(ik),            intent(in)  :: pft(ncoh)  ! each cohort's PFT
      real(wp),               intent(in)  :: height(ncoh)   ! [m] ascending; exact ties are co-dominant
      real(wp),               intent(in)  :: lai(ncoh), wai(ncoh)               ! [m2/m2]
      real(wp),               intent(in)  :: leaf_temp(ncoh), wood_temp(ncoh)   ! [K]
      type(rad_out_t),       intent(inout) :: flux      ! absorbed, incident and ground fluxes, and the albedo
      real(wp), optional,     intent(in)  :: snow_cover(ncoh)   ! [-] the crowns' snow's cover of each cohort
      real(wp), optional,     intent(in)  :: snow_reflect(:), snow_transmit(:)   ! (band) [-] the snow's optics
      integer(ik), optional,  intent(out) :: n_dark     ! the bands skipped as dark (the work counts)
      logical,     optional,  intent(in)  :: exact_skips   ! solve a beam band with no beam as one (default); off only to test it
      type(rad_structure_t), optional, intent(in) :: structure   ! the day's part (build_radiation_structure)
      type(rad_structure_t) :: own
      real(wp)    :: incid_tot
      integer(ik) :: b

      call ensure_rad_out(flux, forcing%n_band, ncoh)
      if (present(n_dark)) n_dark = 0_ik

      !--- No resolvable cohorts: all radiation reaches the ground.
      if (ncoh < 1_ik) then
         do b = 1_ik, forcing%n_band
            incid_tot = forcing%incid_beam(b) + forcing%incid_diff(b)
            flux%dn_ground(b) = incid_tot
            flux%up_ground(b) = forcing%grnd_emiss(b) + forcing%grnd_refl(b) * incid_tot
            if (incid_tot > tiny_num) flux%albedo(b) = flux%up_ground(b) / incid_tot
         end do
         return
      end if
      if (present(structure)) then
         if (structure%ncoh /= ncoh) error stop 'canopy_radiation: the structure was built for other cohorts'
         call radiation_on(structure)
      else
         call build_radiation_structure(optics, forcing%n_band, ncoh, pft, height, lai, wai, own)
         call radiation_on(own)
      end if

   contains

      !--- Every band over the canopy rs, with the crowns' snow where it lies.
      subroutine radiation_on(rs)
         type(rad_structure_t), intent(in) :: rs
         type(band_diffuse_t) :: snowy   ! a shortwave band's diffuse optics under the crowns' snow
         !--- Each PFT's beam extinction coefficients, leaves and wood, computed once for its cohorts.
         real(wp)    :: kleaf_pft(size(optics%lidf, 2)), kwood_pft(size(optics%lidf, 2))
         logical     :: kdir_done(size(optics%lidf, 2))
         real(wp), dimension(ncoh) :: kleaf_coh, kwood_coh
         !---~---
         !   Whether a direct beam arrives in each band: a beam band whose beam is zero (night,
         ! twilight, an overcast sky) is solved as a diffuse band, as every beam term multiplies the
         ! zero beam, and the sun's angle is not needed at all when no band has a beam.
         !---~---
         logical     :: beam_on(forcing%n_band)
         logical     :: crown_snow   ! snow lies in some crown
         integer(ik) :: i, ip

         do b = 1_ik, forcing%n_band
            beam_on(b) = optics%has_beam(b) .and. forcing%incid_beam(b) /= 0.0_wp
         end do
         if (present(exact_skips)) then
            if (.not. exact_skips) beam_on(1:forcing%n_band) = optics%has_beam(1:forcing%n_band)
         end if
         crown_snow = .false.
         if (present(snow_cover)) crown_snow = any(snow_cover(1:ncoh) > 0.0_wp)

         !---~---
         !   Ross-G beam extinction depends only on the angles of the PFT's leaves and of its
         ! wood surface, and the sun, not the band: once per PFT present, shared by its cohorts
         ! and every band. blend_beam weights the two by the cohort's clumped areas, so
         ! the beam crosses its layer as exp(-(k_leaf ELAI + k_wood EWAI)).
         !---~---
         kleaf_coh(1:ncoh) = 0.0_wp
         kwood_coh(1:ncoh) = 0.0_wp
         if (any(beam_on)) then
            kdir_done = .false.
            do i = 1_ik, ncoh
               ip = pft(i)
               if (.not. kdir_done(ip)) then
                  kleaf_pft(ip) = gfun_direct(optics%lidf(:, ip), forcing%cosz) / max(forcing%cosz, tiny_num)
                  kwood_pft(ip) = gfun_direct(optics%lidf_wood(:, ip), forcing%cosz) / max(forcing%cosz, tiny_num)
                  kdir_done(ip) = .true.
               end if
               kleaf_coh(i) = kleaf_pft(ip)
               kwood_coh(i) = kwood_pft(ip)
            end do
         end if

         !---~---
         !   Loop the configured bands. A band with no light and no emission (VIS and NIR at
         ! night) absorbs, reflects and passes nothing: its fluxes keep the zeros ensure_rad_out
         ! set, which are what the solve would return. Snow in the crowns changes the shortwave
         ! bands' diffuse optics, which are then blended afresh.
         !---~---
         do b = 1_ik, forcing%n_band
            if (.not. optics%has_emission(b) .and. forcing%incid_beam(b) == 0.0_wp .and.                    &
                forcing%incid_diff(b) == 0.0_wp .and. forcing%grnd_emiss(b) == 0.0_wp) then
               if (present(n_dark)) n_dark = n_dark + 1_ik
               cycle
            end if
            if (crown_snow .and. .not. optics%has_emission(b)) then
               call band_diffuse_optics(optics, b, pft, rs, snowy, snow_cover, snow_reflect, snow_transmit)
               call one_band(rs, snowy, beam_on(b), kleaf_coh, kwood_coh)
            else
               call one_band(rs, rs%band(b), beam_on(b), kleaf_coh, kwood_coh)
            end if
         end do
      end subroutine radiation_on

      !--- Band b over the canopy rs, at its diffuse optics bd.
      subroutine one_band(rs, bd, has_beam, kleaf_coh, kwood_coh)
         type(rad_structure_t), intent(in) :: rs
         type(band_diffuse_t),  intent(in) :: bd
         logical,               intent(in) :: has_beam
         real(wp),              intent(in) :: kleaf_coh(:), kwood_coh(:)
         real(wp), dimension(ncoh) :: beta0, kdir, omega_beam, beam_leaf_frac, emission, absorbed, beam_abs
         !--- Each tissue's thermal emission from both faces, and their sum.
         real(wp), dimension(ncoh) :: emit_leaf, emit_wood, emit_coh
         !--- Layer arrays: one entry per layer, a group of exactly tied cohorts.
         real(wp), dimension(ncoh) :: omega_beam_l, beta0_l, kdir_l, emis_l
         real(wp), dimension(ncoh) :: abs_l, hit_l, inc_l, emit_l
         real(wp), dimension(ncoh) :: wbeam, wbeam_l
         real(wp)    :: dn_ground, up_ground, albedo, beam_abs_l, t4_leaf, t4_wood   ! [K4] the tissues' T^4
         integer(ik) :: i, ip, il, nlayer
         nlayer = rs%nlayer

         call blend_beam(has_beam, rs, bd, kleaf_coh, kwood_coh, kdir, beta0, omega_beam, beam_leaf_frac)

         !---~---
         !   The beam's first hit's absorptivity-weighted area, (1-omega_beam)*k*etai, the area the
         ! sun sees weighted as the diffuse light's wabs is, by which a layer's members share it.
         !---~---
         wbeam_l(1:nlayer) = 0.0_wp
         do i = 1_ik, ncoh
            wbeam(i) = (1.0_wp - omega_beam(i)) * kdir(i) * rs%etai(i)
            wbeam_l(rs%lyr(i)) = wbeam_l(rs%lyr(i)) + wbeam(i)
         end do

         !---~---
         !   Thermal emission (§3): each tissue emits from both faces of its area at its
         ! absorptivity (Kirchhoff), 2*(1-omega)*AI*sigma*T^4, and the cohort emits as one
         ! blackbody at the mean of its tissues' sigma*T^4, weighted as their emission is
         ! (leaf_frac).
         !---~---
         if (optics%has_emission(b)) then
            do i = 1_ik, ncoh
               ip = pft(i)
               t4_leaf = leaf_temp(i) ** 4
               t4_wood = wood_temp(i) ** 4
               emit_leaf(i) = 2.0_wp * (1.0_wp - optics%omega_leaf(b,ip)) * rs%elai(i)                     &
                              * stefan_boltzmann * t4_leaf
               emit_wood(i) = 2.0_wp * (1.0_wp - optics%omega_wood(b,ip)) * rs%ewai(i)                     &
                              * stefan_boltzmann * t4_wood
               emission(i)  = stefan_boltzmann * (bd%leaf_frac(i) * t4_leaf + (1.0_wp - bd%leaf_frac(i)) * t4_wood)
            end do
         else
            emit_leaf(1:ncoh) = 0.0_wp
            emit_wood(1:ncoh) = 0.0_wp
            emission(1:ncoh)  = 0.0_wp
         end if
         emit_coh(1:ncoh) = emit_leaf(1:ncoh) + emit_wood(1:ncoh)

         !---~---
         !   Aggregate cohorts onto their layer, as band_diffuse_optics does the diffuse optics:
         ! the beam's extinction by area index etai, its albedo by the beam each intercepts,
         ! k*etai; the emission, like a cohort's, by absorptivity-weighted area. beta0 is the
         ! layer's gc over its kdir, consistent with its beta.
         !---~---
         omega_beam_l(1:nlayer) = 0.0_wp
         beta0_l(1:nlayer) = 0.0_wp
         kdir_l(1:nlayer) = 0.0_wp
         emis_l(1:nlayer) = 0.0_wp
         emit_l(1:nlayer) = 0.0_wp
         do i = 1_ik, ncoh
            il = rs%lyr(i)
            kdir_l(il)  = kdir_l(il)  + kdir(i)  * rs%etai(i)
            omega_beam_l(il) = omega_beam_l(il) + omega_beam(i) * kdir(i) * rs%etai(i)
            emis_l(il)  = emis_l(il)  + emission(i) * bd%wabs(i)
            emit_l(il)  = emit_l(il)  + emit_coh(i)
         end do
         do il = 1_ik, nlayer
            if (rs%nmemb(il) == 1_ik) cycle       ! single member: filled verbatim below, bit-identical
            if (kdir_l(il) > tiny_num) then
               omega_beam_l(il) = omega_beam_l(il) / kdir_l(il)     ! kdir_l still holds sum(k*etai)
            else
               omega_beam_l(il) = 0.0_wp
            end if
            if (rs%etai_l(il) > tiny_num) then
               kdir_l(il)  = kdir_l(il)  / rs%etai_l(il)
            else
               kdir_l(il) = 0.0_wp
            end if
            if (bd%wsum_l(il) > tiny_num) then
               emis_l(il) = emis_l(il) / bd%wsum_l(il)
            else
               emis_l(il) = 0.0_wp
            end if
            if (has_beam) then
               beta0_l(il) = 0.5_wp * (1.0_wp + bd%gc_l(il) / max(kdir_l(il), tiny_num))
            else
               beta0_l(il) = 0.0_wp
            end if
         end do
         !--- One-member layers take the cohort's own values, so a tie-free canopy is unchanged.
         do i = 1_ik, ncoh
            if (rs%nmemb(rs%lyr(i)) /= 1_ik) cycle
            il = rs%lyr(i)
            omega_beam_l(il) = omega_beam(i)
            beta0_l(il) = beta0(i)
            kdir_l(il) = kdir(i)
            emis_l(il) = emission(i)
         end do

         call solve_band(nlayer, rs%etai_l(1:nlayer), bd%modes(1:nlayer),                         &
                         omega_beam_l(1:nlayer), beta0_l(1:nlayer), kdir_l(1:nlayer),           &
                         emis_l(1:nlayer), forcing%incid_beam(b), forcing%incid_diff(b),        &
                         forcing%grnd_refl(b), forcing%grnd_emiss(b), has_beam,                  &
                         optics%has_emission(b), abs_l(1:nlayer), hit_l(1:nlayer),              &
                         inc_l(1:nlayer), dn_ground, up_ground, albedo)

         !---~---
         !   The solve's absorbed flux is net of the layer's emission. Every element of a layer
         ! sees the same light, which it absorbs in two parts (eq. (14)). The beam's first hit,
         ! the intercepted beam times 1 - omega_beam, goes to the members by the absorptivity-
         ! weighted area the sun sees; the rest, diffuse light, plus all the members emit, by
         ! absorptivity-weighted area. Each is charged its own emission; members that absorb
         ! nothing get nothing.
         !---~---
         do i = 1_ik, ncoh
            il = rs%lyr(i)
            beam_abs_l = hit_l(il) * (1.0_wp - omega_beam_l(il))
            if (rs%nmemb(il) == 1_ik) then
               absorbed(i) = abs_l(il)
               beam_abs(i) = beam_abs_l
            else
               beam_abs(i) = 0.0_wp
               if (wbeam_l(il) > tiny_num) beam_abs(i) = beam_abs_l * wbeam(i) / wbeam_l(il)
               absorbed(i) = beam_abs(i) - emit_coh(i)
               if (bd%wsum_l(il) > tiny_num)                                                        &
                  absorbed(i) = absorbed(i) + (abs_l(il) + emit_l(il) - beam_abs_l) * bd%wabs(i) / bd%wsum_l(il)
            end if
         end do

         !---~---
         !   The same within a cohort (eq. (15)): leaves and wood share the beam's first hit by
         ! beam_leaf_frac and the rest it takes in by leaf_frac, and each is charged its own
         ! emission. Every member of a layer sees the light reaching the layer's top.
         !---~---
         do i = 1_ik, ncoh
            flux%abs_leaf(b,i)  = beam_abs(i) * beam_leaf_frac(i)                                 &
                                  + (absorbed(i) + emit_coh(i) - beam_abs(i)) * bd%leaf_frac(i) - emit_leaf(i)
            flux%abs_wood(b,i)  = beam_abs(i) * (1.0_wp - beam_leaf_frac(i))                      &
                                  + (absorbed(i) + emit_coh(i) - beam_abs(i)) * (1.0_wp - bd%leaf_frac(i))  &
                                  - emit_wood(i)
            flux%incid_top(b,i) = inc_l(rs%lyr(i))
         end do
         flux%albedo(b)    = albedo
         flux%dn_ground(b) = dn_ground
         flux%up_ground(b) = up_ground
      end subroutine one_band
   end subroutine canopy_radiation

   !--- One band's diffuse-optics record for n cohorts (and as many layers), kept when it already holds n.
   pure subroutine ensure_band_diffuse(bd, n)
      type(band_diffuse_t), intent(inout) :: bd
      integer(ik),          intent(in)    :: n
      if (allocated(bd%omega)) then
         if (size(bd%omega, kind=ik) == n) return
         deallocate(bd%ol, bd%ow, bd%omega, bd%gc, bd%beta, bd%leaf_frac, bd%wabs, bd%omega_l, bd%gc_l, bd%beta_l,  &
                    bd%wsum_l, bd%modes)
      end if
      allocate(bd%ol(n), bd%ow(n), bd%omega(n), bd%gc(n), bd%beta(n), bd%leaf_frac(n), bd%wabs(n), bd%omega_l(n),    &
               bd%gc_l(n), bd%beta_l(n), bd%wsum_l(n), bd%modes(n))
   end subroutine ensure_band_diffuse

   !---~---
   !   The two-stream's records for n_band bands (and n_coh cohorts), every value zero or at its
   ! default: their arrays are kept when they already have the shape, so a caller that keeps the
   ! records (the fast step's workspace) allocates them once.
   !---~---
   !--- The per-band forcing: the incident light and the ground's boundary.
   subroutine ensure_rad_env(f, n_band)
      type(rad_env_t), intent(inout) :: f            ! the forcing record
      integer(ik),     intent(in)    :: n_band       ! number of bands
      f%n_band = n_band
      f%cosz   = 1.0_wp
      call ensure_vector(f%incid_beam, n_band)
      call ensure_vector(f%incid_diff, n_band)
      call ensure_vector(f%grnd_refl, n_band)
      call ensure_vector(f%grnd_emiss, n_band)
   end subroutine ensure_rad_env

   !--- The returned fluxes.
   subroutine ensure_rad_out(flux, n_band, n_coh)
      type(rad_out_t), intent(inout) :: flux             ! the returned fluxes
      integer(ik),     intent(in)    :: n_band, n_coh    ! number of bands, number of cohorts
      flux%n_band = n_band
      flux%n_coh  = n_coh
      call ensure_matrix(flux%abs_leaf, n_band, n_coh)
      call ensure_matrix(flux%abs_wood, n_band, n_coh)
      call ensure_matrix(flux%incid_top, n_band, n_coh)
      call ensure_vector(flux%albedo, n_band)
      call ensure_vector(flux%dn_ground, n_band)
      call ensure_vector(flux%up_ground, n_band)
   end subroutine ensure_rad_out

   !--- The ground's optics: the soil's albedo per band (its emissivity and temperature the caller's to set).
   subroutine ensure_ground_optics_env(surf, n_band)
      type(ground_optics_env_t), intent(inout) :: surf
      integer(ik),               intent(in)    :: n_band   ! number of bands
      surf%n_band = n_band
      call ensure_vector(surf%soil_albedo, n_band)
   end subroutine ensure_ground_optics_env

   !--- An array of n entries, all zero, kept when it already holds n.
   pure subroutine ensure_vector(a, n)
      real(wp), allocatable, intent(inout) :: a(:)
      integer(ik),           intent(in)    :: n
      if (allocated(a)) then
         if (size(a) /= n) deallocate(a)
      end if
      if (.not. allocated(a)) allocate(a(n))
      a = 0.0_wp
   end subroutine ensure_vector

   !--- An array of n1 by n2 entries, all zero, kept when it already has that shape.
   pure subroutine ensure_matrix(a, n1, n2)
      real(wp), allocatable, intent(inout) :: a(:,:)
      integer(ik),           intent(in)    :: n1, n2
      if (allocated(a)) then
         if (size(a, 1) /= n1 .or. size(a, 2) /= n2) deallocate(a)
      end if
      if (.not. allocated(a)) allocate(a(n1, n2))
      a = 0.0_wp
   end subroutine ensure_matrix

end module ed_canopy_radiation
