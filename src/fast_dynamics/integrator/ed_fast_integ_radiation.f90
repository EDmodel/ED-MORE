! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_fast_integ_radiation -- the step's radiation: the sky (fast_forcing_t's) through the
! two-stream canopy onto the ground as the ground's stage left it, so the canopy, the ground's
! optics and its surface's balance see one ground (docs/science/canopy_radiation_transfer.md
! §4, docs/science/ground_surface_layers.md, "The ground's radiation").
!---~---
module ed_fast_integ_radiation
   use ed_kinds,             only : wp, ik
   use ed_numerics_diagnostics, only : solver_counts_t, tally, SC_RADIATION_SKIP
   use ed_constants,         only : tiny_num, par_w_2_umol
   use ed_config,            only : ed_config_t
   use ed_pft_params,        only : N_RAD_BAND_DEFAULT, RAD_VIS, RAD_NIR, RAD_LW
   use ed_canopy_radiation,  only : ensure_rad_env, ensure_ground_optics_env, canopy_radiation, ground_optics, &
                                    rad_structure_t
   use ed_ground_optics,     only : ground_exposed_shares, ground_optics_mix, surface_shortwave, &
                                    surface_net_radiation, snow_albedos
   use ed_patch_state_vars,  only : ground_surface_state_t
   use ed_surface,           only : surface_env_t
   use ed_ground_surface_params, only : N_POROUS, WATER_LAYER, N_SURFACE, BAND_VIS, BAND_NIR
   use ed_ground_surface_lib, only : soil_surface_albedo
   use ed_fast_integ_types,  only : fast_static_state_t, fast_dynamic_state_t, fast_forcing_t, radiation_work_t
   implicit none
   private

   public :: canopy_ground_radiation

contains

   !---~---
   !   Run the patch's two-stream canopy radiation and fill each cohort's absorbed SW,
   ! incident-equivalent PAR and net LW, the ground's SW and LW, each ground surface's own, and
   ! the top-of-canopy fluxes. The ground is its surfaces top down, the pack (its top layer's), the
   ! porous layers and the bare soil, each exposed over its share (ground_exposed_shares) at its own
   ! optics and temperature; the two-stream's lower boundary is their mix (ground_optics_mix). The
   ! ground is as its stage left it: the two records the stage fills (ground_stage), the surface
   ! layers and what the ground's balance reads, give the layers, their temperatures and covers.
   ! Cohorts arrive tallest first and the solver takes them bottom to top, in static%order, so
   ! outputs go back through it. The two-stream's records are the caller's (rad), kept from step
   ! to step, and so is the canopy's part the day fixes (structure, build_radiation_structure).
   !---~---
   subroutine canopy_ground_radiation(cfg, static, dynamic, ground, surface, crown_snow, forcing, rad, exact_skips, &
                                      counts, structure)
      type(ed_config_t),            intent(in)    :: cfg
      type(fast_static_state_t),    intent(in)    :: static     ! the cohorts (gather order, top first)
      type(fast_dynamic_state_t),   intent(in)    :: dynamic    ! the tissues' and the top soil node's temperatures
      !--- The pack's top layer as it lies exposed (exposed), its cover (water_cover), each porous layer's cover.
      type(surface_env_t),          intent(in)    :: ground
      type(ground_surface_state_t), intent(in)    :: surface    ! the surface layers: which hold matter, their temperatures
      real(wp),                     intent(in)    :: crown_snow(:)  ! [-] each cohort's share its crown's snow covers
      type(fast_forcing_t),         intent(inout) :: forcing    ! the sky in; the absorbed radiation out
      type(radiation_work_t),       intent(inout) :: rad      ! the two-stream's forcing, output and ground optics
      logical,              optional, intent(in)    :: exact_skips   ! the two-stream's (canopy_radiation)
      type(solver_counts_t), optional, intent(inout) :: counts  ! the dark bands the solve skipped
      type(rad_structure_t), optional, intent(in)   :: structure   ! the day's canopy, its cohorts bottom to top
      !--- The ground's surfaces top down: the water layer, the porous layers, the bare soil.
      integer(ik), parameter :: N_GROUND = N_SURFACE + 1_ik, BARE = N_GROUND
      integer(ik) :: j, i, ig, ncoh, k
      integer(ik) :: pft_bt(static%n)
      real(wp)    :: lai_bt(static%n), wai_bt(static%n), hgt_bt(static%n)
      real(wp)    :: tleaf_bt(static%n), twood_bt(static%n), snow_bt(static%n)
      real(wp)    :: soil_albedo(N_RAD_BAND_DEFAULT)
      real(wp)    :: share(N_SURFACE), share_soil
      real(wp)    :: g_share(N_GROUND), g_vis(N_GROUND), g_nir(N_GROUND), g_emiss(N_GROUND), g_temp(N_GROUND)
      real(wp)    :: beam_share(2)   ! [-] the sky's direct beam's share of each band's light (BAND_VIS, BAND_NIR)
      integer(ik)               :: n_dark   ! the bands skipped as dark
      logical :: he(N_RAD_BAND_DEFAULT)

      associate (rf => rad%forcing, flux => rad%flux, surf => rad%ground)
         ncoh = static%n
         !--- The bare soil's albedo per band, by its colour and its top layer's water (no longwave reflection).
         associate (s => cfg%soil)
            soil_albedo = [soil_surface_albedo(dynamic%soil%theta(1), s%albedo_vis_dry, s%albedo_vis_saturated,      &
                                               s%albedo_moisture_offset, s%albedo_moisture_slope),                   &
                           soil_surface_albedo(dynamic%soil%theta(1), s%albedo_nir_dry, s%albedo_nir_saturated,      &
                                               s%albedo_moisture_offset, s%albedo_moisture_slope), 0.0_wp]
         end associate
         !---~---
         !   The ground's surfaces, top down, each with its exposed share, its own optics and the
         ! temperature it emits at: the water layer, then each porous layer at its material's optics,
         ! then the bare soil at the top soil node's temperature.
         !---~---
         call ground_exposed_shares(ground%water_cover, surface%dry_mass(1:N_POROUS) > 0.0_wp, ground%porous_cover, &
                                    share, share_soil)
         g_share(1) = share(WATER_LAYER)
         beam_share = 0.0_wp
         if (forcing%par_beam + forcing%par_diffuse > 0.0_wp)                                                  &
            beam_share(BAND_VIS) = forcing%par_beam / (forcing%par_beam + forcing%par_diffuse)
         if (forcing%nir_beam + forcing%nir_diffuse > 0.0_wp)                                                  &
            beam_share(BAND_NIR) = forcing%nir_beam / (forcing%nir_beam + forcing%nir_diffuse)
         call snow_albedos(ground%exposed, cfg%ground_surface%water, cfg%ground_surface%snow_tables, beam_share,    &
                           forcing%cosz, g_vis(1), g_nir(1))
         g_emiss(1) = cfg%ground_surface%water%emissivity
         g_temp(1)  = ground%exposed%temp
         do k = N_POROUS, 1_ik, -1_ik
            i = 2_ik + N_POROUS - k
            g_share(i) = share(k)
            g_vis(i)   = cfg%ground_surface%porous(k)%albedo_vis
            g_nir(i)   = cfg%ground_surface%porous(k)%albedo_nir
            g_emiss(i) = cfg%ground_surface%porous(k)%emissivity
            g_temp(i)  = surface%temp(k)
         end do
         g_share(BARE) = share_soil
         g_vis(BARE)   = soil_albedo(RAD_VIS)
         g_nir(BARE)   = soil_albedo(RAD_NIR)
         g_emiss(BARE) = cfg%soil%ground_emissivity
         g_temp(BARE)  = dynamic%soil%temp(1)

         !--- The cohorts bottom -> top; the tissues emit at their start-of-step temperatures.
         do j = 1_ik, ncoh
            i = static%order(j)
            pft_bt(j)   = static%pft(i)
            lai_bt(j)   = static%lai(i)
            hgt_bt(j)   = static%height(i)
            wai_bt(j)   = static%wai(i)
            tleaf_bt(j) = dynamic%leaf_temp(i)
            twood_bt(j) = dynamic%wood_temp(i)
            snow_bt(j)  = crown_snow(i)
         end do

         call ensure_rad_env(rf, N_RAD_BAND_DEFAULT)
         rf%cosz = forcing%cosz
         rf%incid_beam(RAD_VIS) = forcing%par_beam
         rf%incid_diff(RAD_VIS) = forcing%par_diffuse
         rf%incid_beam(RAD_NIR) = forcing%nir_beam
         rf%incid_diff(RAD_NIR) = forcing%nir_diffuse
         rf%incid_beam(RAD_LW)  = 0.0_wp
         rf%incid_diff(RAD_LW)  = forcing%lw_down

         !--- The ground's optics: its surfaces' mixed by their exposed shares.
         call ensure_ground_optics_env(surf, N_RAD_BAND_DEFAULT)
         surf%soil_albedo = soil_albedo
         call ground_optics_mix(N_GROUND, g_share, g_vis, g_nir, g_emiss, g_temp, surf%soil_albedo(RAD_VIS),         &
                                surf%soil_albedo(RAD_NIR), surf%soil_emiss, surf%soil_temp)
         he = [.false., .false., .true.]
         call ground_optics(surf, N_RAD_BAND_DEFAULT, he, rf%grnd_refl, rf%grnd_emiss)

         call canopy_radiation(cfg%pft%optics, rf, ncoh, pft_bt, hgt_bt, lai_bt, wai_bt, tleaf_bt, twood_bt, flux, &
                               snow_cover=snow_bt,                                                                 &
                               snow_reflect=[cfg%surf_snow_reflect_vis, cfg%surf_snow_reflect_nir, 0.0_wp],       &
                               snow_transmit=[cfg%surf_snow_transmit_vis, cfg%surf_snow_transmit_nir, 0.0_wp],    &
                               n_dark=n_dark, exact_skips=exact_skips, structure=structure)
         call tally(counts, SC_RADIATION_SKIP, n_dark)

         !--- inverse-scatter: RT index j (bottom->top) maps to gather index static%order(j).
         forcing%apar = sum(flux%abs_leaf(RAD_VIS, 1:ncoh))      ! the leaves' absorbed PAR, for the diagnostics
         do j = 1_ik, ncoh
            ig = static%order(j)
            forcing%abs_sw(ig)      = flux%abs_leaf(RAD_VIS, j) + flux%abs_leaf(RAD_NIR, j)   ! absorbed leaf SW
            forcing%abs_par(ig)     = flux%abs_leaf(RAD_VIS, j)                                          &
                                      / max(cfg%leaf_physiology%leaf_absorptance, tiny_num)   ! incident PAR
            forcing%abs_lw(ig)      = flux%abs_leaf(RAD_LW, j)                  ! net leaf LW, its own emission included
            forcing%abs_sw_wood(ig) = flux%abs_wood(RAD_VIS, j) + flux%abs_wood(RAD_NIR, j)   ! absorbed wood SW
            forcing%abs_lw_wood(ig) = flux%abs_wood(RAD_LW, j)                  ! net wood LW, its own emission included
            forcing%par_top(ig)     = flux%incid_top(RAD_VIS, j)                ! PAR at the cohort's top
         end do
         forcing%abs_sw_ground = (flux%dn_ground(RAD_VIS) - flux%up_ground(RAD_VIS))                      &
                               + (flux%dn_ground(RAD_NIR) - flux%up_ground(RAD_NIR))
         forcing%abs_lw_ground = flux%dn_ground(RAD_LW) - flux%up_ground(RAD_LW)   ! net ground LW, emission included
         !---~---
         !   What each surface takes of the radiation reaching the ground, per unit of its exposed
         ! share, at its own optics: each layer's shortwave, whose longwave its own balance forms at
         ! its own temperature, and the bare soil's net all-wave at the top soil node's.
         !---~---
         do k = N_POROUS, 1_ik, -1_ik
            i = 2_ik + N_POROUS - k
            forcing%sw_surface(k) = surface_shortwave(flux%dn_ground(RAD_VIS), flux%dn_ground(RAD_NIR), g_vis(i), g_nir(i))
         end do
         forcing%sw_surface(WATER_LAYER) = surface_shortwave(flux%dn_ground(RAD_VIS), flux%dn_ground(RAD_NIR), g_vis(1), &
                                                             g_nir(1))
         forcing%rnet_soil = surface_net_radiation(surface_shortwave(flux%dn_ground(RAD_VIS), flux%dn_ground(RAD_NIR),  &
                                                                     g_vis(BARE), g_nir(BARE)),                       &
                                                   g_emiss(BARE), flux%dn_ground(RAD_LW), g_temp(BARE))
         forcing%lw_down_ground = flux%dn_ground(RAD_LW)
         forcing%par_per_w      = par_w_2_umol                    ! true VIS absorbed -> photon flux
         !---~---
         !   Top-of-canopy fluxes: each band's albedo times the incident it was formed from, kept as
         ! fluxes (docs/science/canopy_radiation_transfer.md, Surface radiative fluxes on the
         ! diagnostic path).
         !---~---
         forcing%sw_in_vis = rf%incid_beam(RAD_VIS) + rf%incid_diff(RAD_VIS)
         forcing%sw_in_nir = rf%incid_beam(RAD_NIR) + rf%incid_diff(RAD_NIR)
         forcing%sw_up_vis = flux%albedo(RAD_VIS) * forcing%sw_in_vis
         forcing%sw_up_nir = flux%albedo(RAD_NIR) * forcing%sw_in_nir
         forcing%lw_up     = flux%albedo(RAD_LW)  * (rf%incid_beam(RAD_LW) + rf%incid_diff(RAD_LW))
      end associate
   end subroutine canopy_ground_radiation

end module ed_fast_integ_radiation
