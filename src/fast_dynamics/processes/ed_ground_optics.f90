! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_ground_optics -- the ground's surfaces, each exposed over its share of the ground, and their
! optics (docs/science/ground_surface_layers.md, "The ground's radiation"):
!   * ground_exposed_shares -- each surface's exposed share, from the layers' covers: the one
!     cover law the radiation, the energy stack and the vapour exchange all read;
!   * snow_albedos -- the pack's top layer's albedo in the visible and the near-infrared;
!   * ground_optics_mix -- the surfaces' optics mixed by their exposed shares, the two-stream's
!     lower boundary;
!   * surface_shortwave -- the shortwave a surface absorbs at its own albedo;
!   * surface_net_radiation -- a surface's net all-wave radiation, its longwave at its own
!     emissivity and temperature.
!---~---
module ed_ground_optics
   use ed_kinds,                 only : wp, ik
   use ed_constants,             only : tiny_num, stefan_boltzmann
   use ed_patch_state_vars,      only : surface_layer_t, ground_store_present, water_layer_ice
   use ed_ground_surface_params, only : water_material_t, snow_tables_t, N_POROUS, WATER_LAYER, N_SURFACE, &
                                        BAND_VIS, BAND_NIR
   use ed_snow_physics,          only : snow_albedo
   use ed_ground_surface_lib,    only : water_layer_albedo, water_layer_optics_shares, exposed_shares
   implicit none
   private

   public :: ground_exposed_shares, ground_optics_mix, surface_shortwave, surface_net_radiation, snow_albedos

contains

   !---~---
   !   ground_exposed_shares -- each surface's exposed share of the ground [-] (exposed_shares),
   ! its surfaces top down: the pack, of cover water_cover, over the porous layers present,
   ! each of its own cover (one less its gap fraction), and the bare soil the gaps leave. A layer
   ! not present has no cover and no share.
   !---~---
   pure subroutine ground_exposed_shares(water_cover, present, porous_cover, share, share_soil)
      real(wp), intent(in)  :: water_cover                  ! [-] the water layer's cover (water_layer_cover_of)
      logical,  intent(in)  :: present(N_POROUS)            ! each porous layer holds matter
      real(wp), intent(in)  :: porous_cover(N_POROUS)       ! [-] each one's cover where present
      real(wp), intent(out) :: share(N_SURFACE)             ! [-] each surface's, the pack's at WATER_LAYER
      real(wp), intent(out) :: share_soil                   ! [-] the bare soil's
      real(wp)    :: cover(N_SURFACE), top_down(N_SURFACE)
      integer(ik) :: k
      cover(1) = water_cover
      do k = N_POROUS, 1_ik, -1_ik
         cover(2_ik + N_POROUS - k) = merge(porous_cover(k), 0.0_wp, present(k))
      end do
      call exposed_shares(N_SURFACE, cover, top_down, share_soil)
      share(WATER_LAYER) = top_down(1)
      do k = N_POROUS, 1_ik, -1_ik
         share(k) = top_down(2_ik + N_POROUS - k)
      end do
   end subroutine ground_exposed_shares

   !---~---
   !   ground_optics_mix -- the ground's optics as the two-stream's lower boundary sees them, from
   ! its n surfaces' (docs/science/ground_surface_layers.md, "The ground's radiation"). The ground's
   ! layers lie on one another with no space between, so the light a lower surface reflects in a
   ! layer's gap leaves through that same gap: the ground's albedo in a band is its surfaces'
   ! albedos weighted by their exposed shares, with no light passing back and forth between them
   ! (the canopy's layers, which stand apart, take the two-stream's adding instead). Its emissivity
   ! is the same mean, and it emits at the temperature at which that emissivity emits what the
   ! surfaces emit at their own, eq. (10). A surface with no exposed share takes no part, and a
   ! single exposed surface is the ground's optics exactly.
   !---~---
   pure subroutine ground_optics_mix(n, share, albedo_vis, albedo_nir, emiss, temp, mix_vis, mix_nir, mix_emiss, mix_temp)
      integer(ik), intent(in)  :: n
      real(wp),    intent(in)  :: share(n)                              ! [-] each surface's exposed share
      real(wp),    intent(in)  :: albedo_vis(n), albedo_nir(n), emiss(n)   ! [-] each one's own
      real(wp),    intent(in)  :: temp(n)                               ! [K] each one's emission temperature
      real(wp),    intent(out) :: mix_vis, mix_nir, mix_emiss           ! [-]
      real(wp),    intent(out) :: mix_temp                              ! [K]
      real(wp)    :: emit                                               ! [K4] emission over sigma
      integer(ik) :: k
      if (count(share > 0.0_wp) == 1_ik) then
         k = findloc(share > 0.0_wp, .true., dim=1)
         mix_vis   = albedo_vis(k)
         mix_nir   = albedo_nir(k)
         mix_emiss = emiss(k)
         mix_temp  = temp(k)
         return
      end if
      mix_vis   = 0.0_wp
      mix_nir   = 0.0_wp
      mix_emiss = 0.0_wp
      emit      = 0.0_wp
      do k = 1_ik, n
         if (.not. (share(k) > 0.0_wp)) cycle
         mix_vis   = mix_vis   + share(k) * albedo_vis(k)
         mix_nir   = mix_nir   + share(k) * albedo_nir(k)
         mix_emiss = mix_emiss + share(k) * emiss(k)
         emit      = emit      + share(k) * (emiss(k) * temp(k) ** 4)
      end do
      mix_temp = (emit / max(mix_emiss, tiny_num)) ** 0.25_wp
   end subroutine ground_optics_mix

   !---~---
   !   snow_albedos -- the water layer's own shortwave albedos (water_layer_albedo), from its top
   ! layer: the water standing above its ice matrix at standing water's, the matrix at snow's, by
   ! its grains' radius in the sky's light, beam_share of each band a direct beam at the sun's
   ! cosine cosz (snow_albedo), as far as its density lies from solid ice's, else at ice's
   ! (water_layer_optics_shares). A layer not yet there covers nothing and is snow of its grains.
   !---~---
   pure subroutine snow_albedos(snow, params, tables, beam_share, cosz, albedo_vis, albedo_nir)
      type(surface_layer_t),  intent(in)  :: snow
      type(water_material_t), intent(in)  :: params
      type(snow_tables_t),    intent(in)  :: tables
      real(wp),               intent(in)  :: beam_share(2)            ! [-] each band's (BAND_VIS, BAND_NIR)
      real(wp),               intent(in)  :: cosz                     ! [-]
      real(wp),               intent(out) :: albedo_vis, albedo_nir   ! [-]
      real(wp) :: standing, porous_share, albedo_snow(2)
      standing     = 0.0_wp
      porous_share = 1.0_wp
      if (ground_store_present(snow)) then
         call water_layer_optics_shares(snow%depth, water_layer_ice(snow), snow%fliq * snow%water,            &
                                        params%firn_density, params%ice_closeoff_density, standing, porous_share)
      end if
      albedo_snow = snow_albedo(tables, params%grain_shape_ratio, snow%grain, beam_share, cosz)
      albedo_vis = water_layer_albedo(standing, porous_share, albedo_snow(BAND_VIS), params%albedo_vis_ice,      &
                                      params%albedo_vis_liquid)
      albedo_nir = water_layer_albedo(standing, porous_share, albedo_snow(BAND_NIR), params%albedo_nir_ice,      &
                                      params%albedo_nir_liquid)
   end subroutine snow_albedos

   !---~---
   !   surface_shortwave -- [W/m2] the shortwave a surface absorbs per unit of its exposed share,
   ! from what reaches the ground in each band, at its own albedo. What reaches the ground is
   ! shared by albedo, not only by area: on half-covered ground the snow's half absorbs far less
   ! than the uncovered half. Weighted by their shares, the surfaces absorb what the two-stream
   ! gives the ground at the mixed albedo (ground_optics_mix).
   !---~---
   elemental real(wp) function surface_shortwave(dn_vis, dn_nir, albedo_vis, albedo_nir) result(sw)
      real(wp), intent(in) :: dn_vis, dn_nir           ! [W/m2] each band reaching the ground
      real(wp), intent(in) :: albedo_vis, albedo_nir   ! [-] the surface's own
      sw = dn_vis * (1.0_wp - albedo_vis) + dn_nir * (1.0_wp - albedo_nir)
   end function surface_shortwave

   !---~---
   !   [W/m2] A ground surface's net all-wave radiation: the shortwave it absorbs, and the longwave
   ! reaching the ground taken in and its own emission sent out at its emissivity and
   ! temperature. The bare soil's at the step's start (the radiation) and each node's at its
   ! temperature in the energy stack (ground_surface_exchange) are this rule.
   !---~---
   elemental real(wp) function surface_net_radiation(sw, emiss, lw_down, temp) result(rnet)
      real(wp), intent(in) :: sw        ! [W/m2] the shortwave it absorbs (surface_shortwave)
      real(wp), intent(in) :: emiss     ! [-]    its emissivity
      real(wp), intent(in) :: lw_down   ! [W/m2] the longwave reaching the ground
      real(wp), intent(in) :: temp      ! [K]    the temperature it emits at
      rnet = sw + emiss * (lw_down - stefan_boltzmann * temp ** 4)
   end function surface_net_radiation

end module ed_ground_optics
