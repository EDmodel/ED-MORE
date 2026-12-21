! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_slow_restructure_patches -- the stand's patches resolved after a slow step
! (docs/science/demography.md §4, eq. (10)): sort the patches by site and age, fuse the patches
! whose light profiles are alike, and terminate those too small to keep, then compact the
! patch and cohort blocks and rebuild their maps. The cohorts' own resolution is
! ed_slow_restructure_cohorts'.
!---~---
module ed_slow_restructure_patches
   use ed_kinds,                 only : wp, ik
   use ed_constants,             only : tiny_num, almost_one
   use ed_ground_surface_params, only : ground_surface_layer_params_t
   use ed_cohort_state_vars,     only : compact_cohort_block
   use ed_patch_state_vars,      only : blend_patch_stores, reorder_patch_block, settle_patch_stores
   use ed_polygon_state_vars,    only : polygon_t, rebuild_cohort_map, rebuild_patch_map
   use ed_config,                only : ed_config_t
   use ed_diag_vars,             only : blend_patch_diag
   use ed_slow_restructure_cohorts, only : sort_cohorts
   implicit none
   private

   public :: sort_patches, patch_light_profile, fuse_patches, fuse_2_patches, terminate_patches

contains

   !--- Sort by site, then oldest first; remap owner_patch and rebuild both maps.
   subroutine sort_patches(poly)
      type(polygon_t), intent(inout) :: poly
      integer(ik) :: pperm(poly%patch%n), inv(poly%patch%n)
      integer(ik) :: np, i, j, key, k
      np = poly%patch%n
      if (np < 2_ik) return
      do i = 1_ik, np
         pperm(i) = i
      end do
      associate (patch => poly%patch, cohort => poly%cohort)
         !--- Insertion sort patch index by site, then by age descending.
         do i = 2_ik, np
            key = pperm(i)
            j   = i - 1_ik
            do while (j >= 1_ik)
               if (patch%owner_site(pperm(j)) < patch%owner_site(key)) exit
               if (patch%owner_site(pperm(j)) == patch%owner_site(key) .and.                        &
                   patch%age(pperm(j)) >= patch%age(key)) exit
               pperm(j + 1_ik) = pperm(j)
               j = j - 1_ik
            end do
            pperm(j + 1_ik) = key
         end do
         !--- Apply the permutation to every patch field, the diagnostics included.
         call reorder_patch_block(patch, pperm, np)
         !--- Remap owner_patch: old index -> new position.
         do k = 1_ik, np
            inv(pperm(k)) = k
         end do
         do i = 1_ik, cohort%n
            cohort%owner_patch(i) = inv(cohort%owner_patch(i))
         end do
      end associate
      call rebuild_patch_map(poly)
      call rebuild_cohort_map(poly)
   end subroutine sort_patches

   !---~---
   !   A patch's light profile, eq. (10) of demography.md §4: the fraction of full sunlight
   ! left at each height layer, exp(-k x the LAI at and above it), with k
   ! light_ext_coeff_fusefiss. Layer 1 is the ground, layer n_height_layers the top.
   !---~---
   subroutine patch_light_profile(poly, cfg, ip, light)
      type(polygon_t),       intent(in)  :: poly
      type(ed_config_t),   intent(in)  :: cfg
      integer(ik),         intent(in)  :: ip
      real(wp),            intent(out) :: light(:)         ! size cfg%demography%n_height_layers
      call light_profile_of(poly, cfg, ip, poly%patch%cohort_offset(ip),                                   &
                            poly%patch%cohort_offset(ip) + poly%patch%cohort_count(ip) - 1_ik, light)
   end subroutine patch_light_profile

   !---~---
   !   The light profile of patch ip's cohorts among positions i0..i1 of the cohort block: its
   ! slice, or in a fusion pass the slice widened to the patches already fused into it.
   !---~---
   subroutine light_profile_of(poly, cfg, ip, i0, i1, light)
      type(polygon_t),     intent(in)  :: poly
      type(ed_config_t),   intent(in)  :: cfg
      integer(ik),         intent(in)  :: ip, i0, i1
      real(wp),            intent(out) :: light(:)         ! size cfg%demography%n_height_layers
      real(wp)    :: cum_lai(cfg%demography%n_height_layers)
      integer(ik) :: i, ihgt, nl
      nl = cfg%demography%n_height_layers
      cum_lai = 0.0_wp
      do i = i0, i1
         if (poly%cohort%owner_patch(i) /= ip) cycle
         ihgt = min(nl, max(1_ik, count(cfg%demography%height_edges < poly%cohort%height(i)) + 1_ik))
         cum_lai(ihgt) = cum_lai(ihgt) + poly%cohort%nplant(i) * poly%cohort%leaf_area(i)
      end do
      !--- Integrate top-down: cum_lai(ihgt) = LAI in this layer and every layer above.
      do ihgt = nl - 1_ik, 1_ik, -1_ik
         cum_lai(ihgt) = cum_lai(ihgt) + cum_lai(ihgt + 1_ik)
      end do
      do ihgt = 1_ik, nl
         light(ihgt) = exp(-cfg%demography%light_ext_coeff_fusefiss * cum_lai(ihgt))
      end do
   end subroutine light_profile_of

   !---~---
   !   Patch fusion (demography.md §4) in passes, the tolerance growing from
   ! patch_light_tol to patch_light_tol_max, until no site holds more than max_patch
   ! patches. Patches less alike than the last tolerance stay apart even then. Only
   ! patches of one site fuse.
   !---~---
   subroutine fuse_patches(poly, cfg)
      type(polygon_t),  intent(inout) :: poly
      type(ed_config_t), intent(in)    :: cfg
      real(wp)    :: tol
      integer(ik) :: it

      tol = cfg%demography%patch_light_tol
      do it = 1_ik, cfg%demography%n_patch_fusion_iter
         call patch_fuse_pass(poly, cfg, tol)
         if (maxval(poly%site%patch_count(1:poly%site%n)) <= cfg%demography%max_patch) exit
         tol = tol * cfg%demography%patch_light_tol_mult
      end do
   end subroutine fuse_patches

   !---~---
   !   One fusion pass at a fixed tolerance: a receptor only absorbs patches after it, and an
   ! absorbed patch absorbs nothing, so the cohort block can stay as it is until the pass
   ! ends. patch_compact then regroups it once.
   !---~---
   subroutine patch_fuse_pass(poly, cfg, tol)
      type(polygon_t),  intent(inout) :: poly
      type(ed_config_t),   intent(in)    :: cfg
      real(wp),            intent(in)    :: tol
      logical,     allocatable :: alive(:)
      real(wp),    allocatable :: prof(:,:), lr(:), ld(:)
      integer(ik), allocatable :: last(:), ncoh(:)   ! each patch's last cohort position and its count
      real(wp)    :: davg, dmax, dif
      integer(ik) :: np, recp, donp, ihgt, npop, nl
      logical     :: similar, both_empty

      np = poly%patch%n
      if (np < 2_ik) return
      nl = cfg%demography%n_height_layers
      allocate(alive(np), prof(nl, np), lr(nl), ld(nl), last(np), ncoh(np))
      alive = .true.
      do recp = 1_ik, np
         ncoh(recp) = poly%patch%cohort_count(recp)
         last(recp) = poly%patch%cohort_offset(recp) + ncoh(recp) - 1_ik
         call light_profile_of(poly, cfg, recp, poly%patch%cohort_offset(recp), last(recp), prof(:, recp))
      end do

      do recp = 1_ik, np - 1_ik
         if (.not. alive(recp)) cycle
         do donp = recp + 1_ik, np
            if (.not. alive(donp)) cycle
            if (poly%patch%owner_site(donp) /= poly%patch%owner_site(recp)) cycle
            if (poly%patch%dist_type(donp) /= poly%patch%dist_type(recp)) cycle
            both_empty = (ncoh(recp) == 0_ik .and. ncoh(donp) == 0_ik)
            if (both_empty) then
               similar = .true.
            else
               lr = prof(:, recp)
               ld = prof(:, donp)
               davg = 0.0_wp
               dmax = 0.0_wp
               npop = 0_ik
               do ihgt = 1_ik, nl
                  !--- Skip layers above both canopies (both at full light).
                  if (lr(ihgt) >= almost_one .and. ld(ihgt) >= almost_one) cycle
                  dif  = abs(lr(ihgt) - ld(ihgt))
                  davg = davg + dif
                  dmax = max(dmax, dif)
                  npop = npop + 1_ik
               end do
               if (npop > 0_ik) davg = davg / real(npop, wp)
               similar = (davg <= tol) .and. (dmax <= tol * cfg%demography%patch_light_maxdev_factor)
            end if
            if (similar) then
               call fuse_patch_into(poly, cfg%ground_surface, recp, donp, poly%patch%cohort_offset(recp), last(recp))
               last(recp) = max(last(recp), last(donp))
               ncoh(recp) = ncoh(recp) + ncoh(donp)
               call light_profile_of(poly, cfg, recp, poly%patch%cohort_offset(recp), last(recp), prof(:, recp))
               alive(donp) = .false.
            end if
         end do
      end do

      !---~---
      !   Regroup the block and sort the receptors' widened slices only where a patch fused: a pass
      ! that fused none leaves every patch's cohorts as they came, tallest first.
      !---~---
      if (.not. all(alive)) then
         call patch_compact(poly, alive)
         call sort_cohorts(poly)
      end if
   end subroutine patch_fuse_pass

   !---~---
   !   Merge patch donp into recp: the stores blend on area and the densities scale by each
   ! patch's share of the fused area, which conserves plant number (demography.md §4).
   !---~---
   subroutine fuse_2_patches(poly, params, recp, donp)
      type(polygon_t),                     intent(inout) :: poly
      type(ground_surface_layer_params_t), intent(in)    :: params   ! the porous layers' materials
      integer(ik),                         intent(in)    :: recp, donp
      call fuse_patch_into(poly, params, recp, donp, poly%patch%cohort_offset(recp),                       &
                           poly%patch%cohort_offset(recp) + poly%patch%cohort_count(recp) - 1_ik)
   end subroutine fuse_2_patches

   !---~---
   !   fuse_2_patches, with the receptor's cohorts those it owns among positions r0..r1 (its slice, or a
   ! fusion pass's widened one); the donor has absorbed nothing, so its own slice holds its cohorts.
   !---~---
   subroutine fuse_patch_into(poly, params, recp, donp, r0, r1)
      type(polygon_t),                     intent(inout) :: poly
      type(ground_surface_layer_params_t), intent(in)    :: params   ! the porous layers' materials
      integer(ik),                         intent(in)    :: recp, donp, r0, r1
      real(wp)    :: ar, ad, anew, rawgt, dawgt
      integer(ik) :: i, i0, i1

      associate (patch => poly%patch, cohort => poly%cohort)
         ar = patch%area(recp)
         ad = patch%area(donp)
         anew = ar + ad
         if (anew <= tiny_num) then                     ! degenerate: still hand donor cohorts to recp
            i0 = patch%cohort_offset(donp)
            i1 = i0 + patch%cohort_count(donp) - 1_ik
            do i = i0, i1
               cohort%owner_patch(i) = recp
            end do
            return
         end if
         rawgt = ar / anew
         dawgt = ad / anew
         !--- The fields in the patch file's section order; the area, the weight, is set last.
         !--- 1. The age, area-weighted.
         patch%age(recp)            = rawgt * patch%age(recp)            + dawgt * patch%age(donp)
         !---~---
         !   3-9. The stores and the owed rates, area-weighted, which conserves each; then what they imply is read
         ! off them (settle_patch_stores), as a fused cohort's size and temperatures are read off
         ! its merged carbon and energy.
         !---~---
         call blend_patch_stores(patch, recp, rawgt, recp, dawgt, donp, params%water%refrozen_radius)
         call settle_patch_stores(patch, recp, poly%site%surface(patch%owner_site(recp)), params)
         !--- 10. adapt_dt_last only seeds the step controller; area-weighted to be deterministic.
         patch%adapt_dt_last(recp)   = rawgt*patch%adapt_dt_last(recp)   + dawgt*patch%adapt_dt_last(donp)
         !--- fast_cost orders the fast loop only: the fused patch carries both patches' work.
         patch%fast_cost(recp)       = patch%fast_cost(recp) + patch%fast_cost(donp)
         !--- 11. The diagnostic rows, each per m2 of its own patch's ground: area-weighted.
         call blend_patch_diag(patch%diag, recp, donp, ar, ad)
         !--- Scale the receptor's densities by its share of the fused area (per-plant amounts stay).
         do i = r0, r1
            if (cohort%owner_patch(i) /= recp) cycle
            cohort%nplant(i) = cohort%nplant(i) * rawgt
         end do
         !--- Scale the donor's densities likewise and hand its cohorts to the receptor.
         i0 = patch%cohort_offset(donp)
         i1 = i0 + patch%cohort_count(donp) - 1_ik
         do i = i0, i1
            cohort%nplant(i)      = cohort%nplant(i) * dawgt
            cohort%owner_patch(i) = recp
         end do
         patch%area(recp) = anew
         patch%area(donp) = 0.0_wp
      end associate
   end subroutine fuse_patch_into

   !---~---
   !   Termination: merge each patch below min_patch_area into its site's largest surviving
   ! patch, then renormalize each site's areas to sum to 1 (demography.md §4).
   !---~---
   subroutine terminate_patches(poly, cfg)
      type(polygon_t),  intent(inout) :: poly
      type(ed_config_t), intent(in)    :: cfg
      logical, allocatable :: pkeep(:)
      integer(ik)          :: np, ip, imax, is, p0, p1, r0, r1
      real(wp)             :: s

      np = poly%patch%n
      if (np < 1_ik) return
      allocate(pkeep(np))
      pkeep = poly%patch%area(1:np) >= cfg%demography%min_patch_area
      !--- Every site keeps at least its largest patch.
      do is = 1_ik, poly%site%n
         p0 = poly%site%patch_offset(is)
         p1 = p0 + poly%site%patch_count(is) - 1_ik
         if (p1 < p0) cycle
         if (.not. any(pkeep(p0:p1))) then
            imax = p0 - 1_ik + maxloc(poly%patch%area(p0:p1), dim=1)
            pkeep(imax) = .true.
         end if
      end do

      if (.not. all(pkeep)) then
         !---~---
         !   Merged, not deleted: dropping a sliver and renormalizing would redistribute every conserved
         ! quantity across the site, while merging conserves exactly, so the renormalization below
         ! corrects round-off only (demography.md §4). The survivor is in the sliver's own site, and a
         ! sliver absorbs nothing, so each merge reads the survivor's cohorts over the site's cohort
         ! range and patch_compact regroups the block once, as patch_fuse_pass does.
         !---~---
         do is = 1_ik, poly%site%n
            p0 = poly%site%patch_offset(is)
            p1 = p0 + poly%site%patch_count(is) - 1_ik
            if (p1 < p0) cycle
            if (all(pkeep(p0:p1))) cycle
            imax = p0 - 1_ik + maxloc(poly%patch%area(p0:p1), dim=1)
            if (.not. pkeep(imax)) imax = p0 - 1_ik + maxloc(poly%patch%area(p0:p1), dim=1, mask=pkeep(p0:p1))
            r0 = poly%patch%cohort_offset(p0)
            r1 = poly%patch%cohort_offset(p1) + poly%patch%cohort_count(p1) - 1_ik
            do ip = p0, p1
               if (pkeep(ip) .or. ip == imax) cycle
               call fuse_patch_into(poly, cfg%ground_surface, imax, ip, r0, r1)
            end do
         end do
         call patch_compact(poly, pkeep)
         call sort_cohorts(poly)   ! tallest first again, which the cohort fusion after it scans by
      end if

      !--- Renormalize each site's areas to sum to 1; after the merges, round-off only.
      do is = 1_ik, poly%site%n
         p0 = poly%site%patch_offset(is)
         p1 = p0 + poly%site%patch_count(is) - 1_ik
         if (p1 < p0) cycle
         s = sum(poly%patch%area(p0:p1))
         if (s > tiny_num) then
            do ip = p0, p1
               poly%patch%area(ip) = poly%patch%area(ip) / s
            end do
         end if
      end do
   end subroutine terminate_patches

   !---~---
   !   Drop the patches pkeep leaves out, with their cohorts; remap owner_patch to the new
   ! patch indices and rebuild both maps.
   !---~---
   subroutine patch_compact(poly, pkeep)
      type(polygon_t), intent(inout) :: poly
      logical,         intent(in)    :: pkeep(:)
      integer(ik), allocatable :: newidx(:), keep_idx(:)
      logical,     allocatable :: ckeep(:)
      integer(ik) :: np, ip, k, i, nc

      np = poly%patch%n
      allocate(newidx(np), keep_idx(max(np, 1_ik)))
      k = 0_ik
      do ip = 1_ik, np
         if (pkeep(ip)) then
            k = k + 1_ik
            newidx(ip) = k
            keep_idx(k) = ip
         else
            newidx(ip) = 0_ik
         end if
      end do

      !--- Cohorts: keep only those whose patch survives; remap owner.
      nc = poly%cohort%n
      allocate(ckeep(nc))
      do i = 1_ik, nc
         ckeep(i) = pkeep(poly%cohort%owner_patch(i))
         if (ckeep(i)) poly%cohort%owner_patch(i) = newidx(poly%cohort%owner_patch(i))
      end do
      call compact_cohort_block(poly%cohort, ckeep)

      !--- Patches: keep the survivors, in order; their indices are reorder_patch_block's permutation.
      call reorder_patch_block(poly%patch, keep_idx, k)
      call rebuild_patch_map(poly)
      call rebuild_cohort_map(poly)
   end subroutine patch_compact

end module ed_slow_restructure_patches
