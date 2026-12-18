! SPDX-License-Identifier: Apache-2.0
!---~---
!   The litter layer follows its pool (set_litter_layer_from_carbon, set_surface_layer_water):
! litter that shrinks passes the water its new depth cannot hold saturated to the water layer,
! with its energy; litter that vanishes passes all of it; matter that arrives brings what its own
! volume holds at the top soil layer's head, drawn from that layer with the energy its water has
! there, a matched pair, no more than the layer holds above its residual, its dry heat alone
! declared. On frozen ground the water comes with the soil's ice. The water and the energy, the
! declared terms included, close in every case.
!---~---
module test_containers_litter
   use ed_kinds,                only : wp, ik
   use ed_constants,            only : c2b, rho_h2o, cp_organic, cp_ice
   use ed_therm_lib,            only : internal_energy_liquid
   use ed_patch_state_vars,     only : patch_block, alloc_patch_block, ground_surface_state_t, surface_layer_energy_at, &
                                       set_surface_layer_depth, surface_layer_of, set_litter_layer_from_carbon,         &
                                       set_surface_layer_water
   use ed_ground_surface_params, only : ground_surface_layer_params_t, LITTER_LAYER, WATER_LAYER, N_POROUS
   use ed_ground_surface_lib,   only : porous_layer_matter
   use ed_soil_hydr_lib,        only : soil_head_to_theta
   use ed_test_support,         only : banner, check, check_close
   implicit none
   private
   public :: run_litter_follows
   real(wp), parameter :: SOIL_DZ = 0.1_wp   ! [m] the top soil layer's thickness
contains
   subroutine run_litter_follows()
      type(patch_block)      :: patch
      type(ground_surface_layer_params_t) :: o
      real(wp) :: heat(1), w0, e0, cap, th_in, add, u_frozen, t_before
      call banner('litter follows its pool')
      !--- A film thinner than min_depth is no layer; from it, all its matter is.
      associate (rho_b => o%porous(LITTER_LAYER)%bulk_density)
         call check(porous_layer_matter(0.5_wp * o%min_depth * rho_b, rho_b, o%min_depth) == 0.0_wp,           &
                    'litter thinner than the minimum depth is no layer')
         call check(porous_layer_matter(o%min_depth * rho_b, rho_b, o%min_depth) == o%min_depth * rho_b,       &
                    'litter at the minimum depth is a layer, all of it')
      end associate
      associate (m => o%porous(LITTER_LAYER))
         th_in = soil_head_to_theta(m%retention, -1.0_wp, m%theta_sat, m%theta_res, m%curve_par_a, m%curve_par_n)
      end associate
      call alloc_patch_block(patch, 1_ik, 1_ik)
      patch%n = 1_ik
      patch%soil(1)%theta(1)        = 0.30_wp
      patch%soil(1)%energy(1) = 2.0e8_wp
      associate (gs => patch%ground_surface(1))
         gs = ground_surface_state_t()
         gs%dry_mass(LITTER_LAYER) = 0.02_wp * o%porous(LITTER_LAYER)%bulk_density
         call set_surface_layer_depth(gs, o)
         gs%water(LITTER_LAYER)  = 0.5_wp * 0.02_wp * rho_h2o
         gs%energy(LITTER_LAYER) = surface_layer_energy_at(surface_layer_of(gs, LITTER_LAYER), o%porous(LITTER_LAYER), &
                                                          285.0_wp)
         !--- Shrinks to a fifth: 4 mm hold 3.92 kg/m2 saturated, of the 10 it held.
         w0 = total_water()
         e0 = total_energy()
         call follow_litter(0.004_wp * o%porous(LITTER_LAYER)%bulk_density, internal_energy_liquid(280.0_wp),      &
                            huge(1.0_wp))
         cap = o%porous(LITTER_LAYER)%theta_sat * rho_h2o * 0.004_wp
         call check_close(gs%water(LITTER_LAYER), cap, 1.0e-9_wp,                                                 &
                          'shrinking litter keeps what its depth holds saturated')
         call check_close(gs%water(WATER_LAYER), 10.0_wp - cap, 1.0e-9_wp, 'and passes the rest to the water layer')
         call check_close(total_water(), w0, 1.0e-9_wp, 'the water closes')
         call check_close(total_energy(), e0 + heat(1), 1.0e-9_wp * abs(e0),                                      &
                          'the energy closes on the matter''s declared heat')
         !--- Vanishes: all its water to the water layer.
         w0 = total_water()
         e0 = total_energy()
         call follow_litter(0.0_wp, internal_energy_liquid(280.0_wp), huge(1.0_wp))
         call check(gs%water(LITTER_LAYER) == 0.0_wp .and. gs%dry_mass(LITTER_LAYER) == 0.0_wp,                     &
                    'vanished litter holds nothing')
         call check_close(total_water(), w0, 1.0e-9_wp, 'vanishing: the water closes')
         call check_close(total_energy(), e0 + heat(1), 1.0e-9_wp * abs(e0), 'vanishing: the energy closes')
         !--- Appears from nothing: what its curve holds at the top soil's head (-1 m), drawn from the top soil.
         w0 = total_water()
         e0 = total_energy()
         call follow_litter(0.1_wp, internal_energy_liquid(280.0_wp), huge(1.0_wp))
         call check(gs%dry_mass(LITTER_LAYER) > 0.0_wp .and. gs%water(LITTER_LAYER) > 0.0_wp,                         &
                    'new litter appears holding water')
         call check_close(gs%water(LITTER_LAYER) / (rho_h2o * 0.1_wp / o%porous(LITTER_LAYER)%bulk_density),     &
                          0.1427_wp, 1.0e-3_wp,                                                                      &
                          'what its curve holds at the top soil''s head of -1 m')
         call check_close(total_water(), w0, 1.0e-9_wp, 'its water comes from the top soil')
         call check_close(total_energy(), e0 + heat(1), 1.0e-9_wp * abs(e0),                                      &
                          'the energy closes on the dry matter''s declared heat alone')
         call check_close(heat(1), cp_organic * 0.1_wp * 280.0_wp, 1.0e-9_wp, 'which enters at the top soil''s temperature')
         !--- Grows by half: the new matter brings what its own volume holds at the top soil's head.
         w0 = gs%water(LITTER_LAYER)
         call follow_litter(0.15_wp, internal_energy_liquid(280.0_wp), huge(1.0_wp))
         call check_close(gs%water(LITTER_LAYER), w0 + th_in * rho_h2o * 0.05_wp / o%porous(LITTER_LAYER)%bulk_density, &
                          1.0e-12_wp, 'growing litter brings the water its volume holds at the top soil''s head')
         !--- On frozen ground, a fifth liquid: the water comes with the soil's ice, at its energy there.
         u_frozen = 0.2_wp * internal_energy_liquid(268.0_wp) + 0.8_wp * cp_ice * 268.0_wp
         w0 = total_water()
         e0 = total_energy()
         add = gs%water(LITTER_LAYER)
         t_before = gs%temp(LITTER_LAYER)
         call follow_litter(0.2_wp, u_frozen, huge(1.0_wp))
         add = gs%water(LITTER_LAYER) - add
         call check(add > 0.0_wp, 'on frozen ground: the litter takes water from the soil')
         call check_close(total_water(), w0, 1.0e-9_wp, 'on frozen ground: the water closes')
         call check_close(total_energy(), e0 + heat(1), 1.0e-9_wp * abs(e0), 'on frozen ground: the energy closes')
         call check_close(heat(1), cp_organic * 0.05_wp * t_before, 1.0e-9_wp * heat(1),                              &
                          'the dry matter enters at the litter''s temperature')
         !--- A litter that holds no water vanishes: all its energy goes with its matter, declared.
         w0 = total_water()
         e0 = total_energy()
         gs%water(LITTER_LAYER)  = 0.0_wp
         gs%energy(LITTER_LAYER) = cp_organic * gs%dry_mass(LITTER_LAYER) * 276.123456789_wp
         e0 = total_energy()
         call follow_litter(0.0_wp, internal_energy_liquid(280.0_wp), huge(1.0_wp))
         call check(gs%energy(LITTER_LAYER) == 0.0_wp .and. gs%dry_mass(LITTER_LAYER) == 0.0_wp                   &
                    .and. gs%water(LITTER_LAYER) == 0.0_wp, 'a dry litter that vanishes keeps nothing')
         call check_close(total_energy(), e0 + heat(1), 1.0e-9_wp * abs(e0), 'and its energy is declared')
         !--- It returns, as before.
         call follow_litter(0.2_wp, internal_energy_liquid(280.0_wp), huge(1.0_wp))
         !--- The top soil holds little above its residual: the litter takes that much only.
         w0 = gs%water(LITTER_LAYER)
         call follow_litter(0.3_wp, internal_energy_liquid(280.0_wp), 1.0e-3_wp)
         call check_close(gs%water(LITTER_LAYER), w0 + 1.0e-3_wp, 1.0e-12_wp,                                     &
                          'no more than the top soil holds above its residual')
      end associate
   contains
      !---~---
      !   The slow step's commit and fill: the litter to the pool that makes litter_mass, new matter
      ! at 280 K, its water drawn from the top soil at a head of -1 m, at most spare.
      !---~---
      subroutine follow_litter(litter_mass, u_water, spare)
         real(wp), intent(in) :: litter_mass, u_water, spare
         real(wp) :: dry_before(N_POROUS), left, added, e_added
         associate (gs => patch%ground_surface(1))
            dry_before = gs%dry_mass(1:N_POROUS)
            call set_litter_layer_from_carbon(gs, o, litter_mass / c2b, 280.0_wp, heat(1))
            left = spare
            call set_surface_layer_water(gs, o, dry_before, -1.0_wp, u_water, added, e_added, left)
         end associate
         patch%soil(1)%theta(1)        = patch%soil(1)%theta(1) - added / (rho_h2o * SOIL_DZ)
         patch%soil(1)%energy(1) = patch%soil(1)%energy(1) - e_added / SOIL_DZ
      end subroutine follow_litter
      real(wp) function total_water()
         total_water = sum(patch%ground_surface(1)%water(1:N_POROUS)) + patch%ground_surface(1)%water(WATER_LAYER)            &
                       + rho_h2o * SOIL_DZ * patch%soil(1)%theta(1)
      end function total_water
      real(wp) function total_energy()
         total_energy = sum(patch%ground_surface(1)%energy(1:N_POROUS)) + patch%ground_surface(1)%energy(WATER_LAYER)         &
                        + SOIL_DZ * patch%soil(1)%energy(1)
      end function total_energy
   end subroutine run_litter_follows
end module test_containers_litter

!---~---
!   test_containers -- the state layer's containers (src/state):
!   1. THE COHORT CSR (ed_polygon_state_vars, ed_init_bare_ground: finalize_init;
!      ed_slow_update: terminate_cohorts): counts, offsets and owners, the height sort,
!      persistent unique ids, and termination's compaction, the diagnostic blocks' counts
!      included.
!   2. THE FAST DIAGNOSTIC BLOCK (ed_diag_vars: reorder_cohort_diag, copy_cohort_diag,
!      clear_cohort_diag, fuse_cohort_diag, cohort_diag_value): it moves in lockstep with
!      the cohorts, and a fused cohort's diagnostics blend by each field's own kind.
!   3. THE GROUND'S SURFACE LAYERS (ed_patch_state_vars: blend_ground_surface, surface_layer_totals,
!      ground_store_present): two patches' layers blend by area, each store's water, energy and
!      geometry, so the site's total is kept; a layer one patch lacks is present in the blend.
!   4. MOVES BETWEEN STORES (store_move): a move keeps the two stores' sum exactly; a store asked
!      for a round-off more than it holds gives what it holds.
!   5. THE LITTER LAYER FOLLOWS ITS POOL (set_litter_layer_from_carbon, set_surface_layer_water):
!      the module above the program.
!---~---
program test_containers
   use ed_kinds,             only : wp, ik
   use ed_config,            only : ed_config_t
   use ed_polygon_state_vars,         only : polygon_t
   use ed_init_bare_ground, only : init_bare_ground, add_cohort, finalize_init
   use ed_slow_restructure_cohorts, only : terminate_cohorts
   use ed_diag_vars,         only : cohort_diag_block, alloc_cohort_diag, reorder_cohort_diag, copy_cohort_diag,   &
                                    fuse_cohort_diag, clear_cohort_diag, cohort_diag_value, CO_LEAF_TEMP,         &
                                    CO_SAPFLOW, CO_ABS_SW, CO_WOOD_TEMP, CO_GSW
   use ed_test_support, only : banner, build_test_config, check, check_close
   use ed_slow_state,  only : kill_report_t
   use ed_patch_state_vars, only : ground_surface_state_t, ground_store_t, blend_ground_surface,                &
                                   surface_layer_totals, ground_store_present, store_move,                        &
                                   surface_layer_of, water_layer_count, pack_water, pack_matrix_depth,           &
                                   water_layer_ice, set_surface_layer_temps
   use ed_ground_surface_params, only : LITTER_LAYER, WATER_LAYER, ground_surface_layer_params_t
   use ed_therm_lib,         only : temp_to_internal_energy
   implicit none
   type(kill_report_t)  :: kills   ! what the cull and the treefall killed
   real(wp)            :: shed_water   ! an operator's shed water, unread here

   type(ed_config_t) :: cfg
   type(polygon_t)  :: poly
   integer(ik)         :: ip, k, i0, i1, nbefore, a, b, gid_dropped
   integer(ik)         :: nread
   real(wp)            :: xbuf(8), xshort(2)

   call banner('containers: CSR + sort + termination')
   cfg = build_test_config()
   call init_bare_ground(poly, cfg, 2_ik)

   !--- 1. THE COHORT CSR.
   !--- Add cohorts (same PFT so height order == diameter order), unsorted.
   call add_cohort(poly, cfg, 1_ik, 1_ik, 0.2_wp,  5.0_wp)
   call add_cohort(poly, cfg, 2_ik, 1_ik, 0.2_wp, 20.0_wp)
   call add_cohort(poly, cfg, 1_ik, 1_ik, 0.3_wp, 15.0_wp)
   call add_cohort(poly, cfg, 2_ik, 1_ik, 0.15_wp, 3.0_wp)
   call add_cohort(poly, cfg, 1_ik, 1_ik, 0.1_wp,  9.0_wp)
   call finalize_init(poly)

   !--- CSR: counts sum to n, offsets contiguous, owners match their slice.
   call check(sum(poly%patch%cohort_count(1:poly%patch%n)) == poly%cohort%n, 'cohort_count sum /= n')
   call check(poly%patch%cohort_offset(1) == 1_ik, 'cohort_offset(1) /= 1')
   call check(poly%patch%cohort_count(1) == 3_ik, 'patch 1 should have 3 cohorts')
   call check(poly%patch%cohort_count(2) == 2_ik, 'patch 2 should have 2 cohorts')
   do ip = 1_ik, poly%patch%n
      i0 = poly%patch%cohort_offset(ip)
      i1 = i0 + poly%patch%cohort_count(ip) - 1_ik
      if (ip < poly%patch%n) call check(poly%patch%cohort_offset(ip+1) == i1 + 1_ik, 'cohort_offset not contiguous')
      do k = i0, i1
         call check(poly%cohort%owner_patch(k) == ip, 'owner_patch mismatch in slice')
      end do
      !--- Sorted height-descending within the slice.
      do k = i0, i1 - 1_ik
         call check(poly%cohort%height(k) >= poly%cohort%height(k+1), 'cohorts not height-descending')
      end do
   end do

   !---~---
   !   Persistent global ids: assigned (>0) and unique across the live set, even after
   ! the sort permuted the cohort order.
   !---~---
   call check(all(poly%cohort%global_id(1:poly%cohort%n) > 0_ik), 'global_id not assigned')
   do a = 1_ik, poly%cohort%n
      do b = a + 1_ik, poly%cohort%n
         call check(poly%cohort%global_id(a) /= poly%cohort%global_id(b), 'global_id not unique')
      end do
   end do

   !---~---
   !   Termination removes a sub-threshold cohort and keeps CSR consistent.
   !
   !   THE DIAGNOSTIC BLOCKS RIDE THE SAME COMPACTION, COUNT INCLUDED. They are armed
   ! here because a cull is the operator that SHRINKS the cohort array, and a block
   ! whose `n` stays at the pre-cull value claims more live slots than the array has.
   ! extract_variable sizes its scratch buffer from cohort%n and cohort_diag_value
   ! fills 1..d%n into it, so a stale count is an out-of-bounds WRITE -- silent in
   ! Release, a SIGSEGV some steps later. A stand that never shrinks cannot show it
   ! (the Ithaca reference goes 114 -> 125 cohorts over three years).
   !---~---
   call alloc_cohort_diag(poly%cohort%diag,  poly%cohort%cap, .true.)
   call alloc_cohort_diag(poly%cohort%sdiag, poly%cohort%cap, .true., slow_rows=.true.)
   poly%cohort%diag%n  = poly%cohort%n
   poly%cohort%sdiag%n = poly%cohort%n

   nbefore = poly%cohort%n
   gid_dropped = poly%cohort%global_id(poly%patch%cohort_offset(1))
   poly%cohort%nplant(poly%patch%cohort_offset(1)) = 1.0e-12_wp     ! below negligible_nplant
   call terminate_cohorts(poly, cfg, shed_water, kills)
   call check(poly%cohort%n == nbefore - 1_ik, 'termination did not drop exactly one cohort')
   call check(sum(poly%patch%cohort_count(1:poly%patch%n)) == poly%cohort%n, 'CSR inconsistent after terminate')
   !--- The culled cohort's id never reappears (ids are not reused).
   call check(all(poly%cohort%global_id(1:poly%cohort%n) /= gid_dropped), 'dropped global_id reused')

   call check(poly%cohort%diag%n  == poly%cohort%n, 'fast diag block kept a stale n across the cull')
   call check(poly%cohort%sdiag%n == poly%cohort%n, 'slow diag block kept a stale n across the cull')

   !---~---
   !   ...and independently, the extractor must never write past the caller's array, however
   ! the counts got out of step. `xshort` is deliberately smaller than the live cohort
   ! count: the reader has to report what it actually wrote, not what the block holds.
   !---~---
   call cohort_diag_value(poly%cohort%diag, 1_ik, xbuf, nread, 0.0_wp)
   call check(nread == poly%cohort%n, 'extractor did not report the live cohort count')
   call cohort_diag_value(poly%cohort%diag, 1_ik, xshort, nread, 0.0_wp)
   call check(nread <= int(size(xshort), ik), 'extractor reported more than the caller''s array holds')

   call test_diag_lockstep()
   call test_ground_surface_blend()
   call test_pack_blend()
   call test_store_moves()

   write(*,'(a)') '   PASS'

contains

   !---~---
   !   2. THE LOCKSTEP + FUSION CONTRACT of the fast diagnostic block (ed_diag_vars). This is
   ! the highest-risk part of the output subsystem: the block is filled by the fast loop and
   ! read at the output tick, with restructuring in between, so slot i must keep meaning
   ! cohort i across every permutation -- and a fused cohort's diagnostics must blend by each
   ! field's own kind.
   !
   !   The fields exercised below are deliberately one of EACH kind, so a blend that used one
   ! rule for all of them cannot pass: leaf_temp and wood_temp fuse on their tissue's heat
   ! capacity, gsw is INTENSIVE (leaf-area-weighted), sapflow is EXTENSIVE (nplant-weighted),
   ! abs_sw is GROUND-referenced (summed).
   !---~---
   subroutine test_diag_lockstep()
      type(cohort_diag_block) :: d
      real(wp)    :: x(8)
      integer(ik) :: perm(4), n

      call alloc_cohort_diag(d, 8_ik, .true.)
      d%n = 4_ik
      d%v(CO_LEAF_TEMP, 1:4) = [290.0_wp, 300.0_wp, 310.0_wp, 320.0_wp]
      d%v(CO_WOOD_TEMP, 1:4) = [280.0_wp, 285.0_wp, 295.0_wp, 305.0_wp]
      d%v(CO_GSW,       1:4) = [  0.1_wp,   0.2_wp,   0.3_wp,   0.4_wp]
      d%v(CO_SAPFLOW,   1:4) = [  1.0_wp,   2.0_wp,   3.0_wp,   4.0_wp]
      d%v(CO_ABS_SW,    1:4) = [ 10.0_wp,  20.0_wp,  30.0_wp,  40.0_wp]
      d%w(1:4)               = 1.0_wp

      !--- REORDER: one statement must permute EVERY field, not the ones someone remembered.
      perm = [4_ik, 3_ik, 2_ik, 1_ik]
      call reorder_cohort_diag(d, perm, 4_ik)
      call cohort_diag_value(d, CO_LEAF_TEMP, x, n, 0.0_wp)
      call check(n == 4_ik, 'reorder keeps the live count')
      call check_close(x(1), 320.0_wp, 1.0e-12_wp, 'reorder permuted leaf_temp')
      call cohort_diag_value(d, CO_SAPFLOW, x, n, 0.0_wp)
      call check_close(x(1), 4.0_wp, 1.0e-12_wp, 'reorder permuted sapflow in lockstep')
      call cohort_diag_value(d, CO_ABS_SW, x, n, 0.0_wp)
      call check_close(x(1), 40.0_wp, 1.0e-12_wp, 'reorder permuted abs_sw in lockstep')

      !--- COPY SLOT (a cohort split): the daughter is a full copy.
      call copy_cohort_diag(d, 5_ik, 1_ik)
      call check_close(d%v(CO_SAPFLOW, 5_ik), d%v(CO_SAPFLOW, 1_ik), 1.0e-12_wp, 'copy_slot copies every field')
      call check_close(d%w(5_ik), d%w(1_ik), 1.0e-12_wp, 'copy_slot carries the dt weight')

      !--- CLEAR SLOT (a recruit into a reused, stale cull slot).
      call clear_cohort_diag(d, 5_ik)
      call check(d%v(CO_SAPFLOW, 5_ik) == 0.0_wp, 'clear_slot zeroes a reused slot')
      call check(d%w(5_ik) == 0.0_wp,             'clear_slot zeroes the weight')
      !--- ...and reads as the caller's "no samples" value, not as 0 K.
      d%n = 5_ik
      call cohort_diag_value(d, CO_LEAF_TEMP, x, n, -1.0_wp)
      call check(x(5) == -1.0_wp .and. x(1) == 320.0_wp, 'a slot with no samples reads the empty value')
      d%n = 4_ik

      !---~---
      !   FUSE slot 2 into slot 1 with leaf-area weights (3, 1), nplant weights (2, 6), leaf
      ! heat capacities (1, 4) and wood heat capacities (5, 1). After the reorder above:
      ! slot1 = (leaf 320, wood 305, gsw 0.4, sapflow 4, abs_sw 40), slot2 = (310, 295, 0.3,
      ! 3, 30).
      !   LEAF HEAT  leaf_temp = (1*320 + 4*310)/5      = 312.0  (317.5 on leaf area)
      !   WOOD HEAT  wood_temp = (5*305 + 1*295)/6      = 303.33 (302.5 on leaf area)
      !   INTENSIVE  gsw       = (3*0.4 + 1*0.3)/4      = 0.375
      !   EXTENSIVE  sapflow   = (2*4   + 6*3  )/8      = 3.25
      !   GROUND     abs_sw    =  40 + 30                = 70
      !---~---
      call fuse_cohort_diag(d, 1_ik, 2_ik, 3.0_wp, 1.0_wp, 2.0_wp, 6.0_wp, 1.0_wp, 4.0_wp, 5.0_wp, 1.0_wp)
      call cohort_diag_value(d, CO_LEAF_TEMP, x, n, 0.0_wp)
      call check_close(x(1), 312.0_wp, 1.0e-12_wp, 'leaf temperature fuses on leaf heat capacity')
      call cohort_diag_value(d, CO_WOOD_TEMP, x, n, 0.0_wp)
      call check_close(x(1), 1820.0_wp / 6.0_wp, 1.0e-12_wp, 'wood temperature fuses on wood heat capacity')
      call cohort_diag_value(d, CO_GSW, x, n, 0.0_wp)
      call check_close(x(1), 0.375_wp, 1.0e-12_wp, 'INTENSIVE field fuses leaf-area-weighted')
      call cohort_diag_value(d, CO_SAPFLOW, x, n, 0.0_wp)
      call check_close(x(1), 3.25_wp, 1.0e-12_wp, 'EXTENSIVE field fuses nplant-weighted')
      call cohort_diag_value(d, CO_ABS_SW, x, n, 0.0_wp)
      call check_close(x(1), 70.0_wp, 1.0e-12_wp, 'GROUND-referenced field fuses by SUM')
      !---~---
      !   The five answers are mutually distinct, so a blend that applied one rule to all
      ! of them would fail at least four of the assertions above.
      !---~---

      !--- An INACTIVE block is a total no-op: nothing allocated, every entry point safe.
      block
         type(cohort_diag_block) :: dead
         call alloc_cohort_diag(dead, 8_ik, .false.)
         call reorder_cohort_diag(dead, perm, 4_ik)      ! must not touch anything
         call cohort_diag_value(dead, CO_SAPFLOW, x, n, 0.0_wp)
         call check(n == 0_ik, 'inactive block reports no data and does not crash')
      end block
   end subroutine test_diag_lockstep

   !--- 3. Two patches' surface layers blend by area: a pack and litter on one, a litter alone on the other.
   subroutine test_ground_surface_blend()
      type(ground_surface_state_t) :: a, b, c
      type(ground_store_t)         :: sa, sb, sc
      real(wp), parameter :: W1 = 0.3_wp, W2 = 0.7_wp, REFROZEN = 1.0e-3_wp   ! [m] grains of ice the mix freezes
      call banner('the ground surface layers blend by area')
      a%water(WATER_LAYER)      = 40.0_wp
      a%energy(WATER_LAYER)     = -3.0e7_wp
      a%depth(WATER_LAYER)      = 0.16_wp
      a%dry_mass(LITTER_LAYER)  = 0.9_wp
      a%water(LITTER_LAYER)     = 2.0_wp
      a%energy(LITTER_LAYER)    = 1.5e6_wp
      b%dry_mass(LITTER_LAYER)  = 2.6_wp
      b%water(LITTER_LAYER)     = 30.0_wp
      b%energy(LITTER_LAYER)    = 3.6e7_wp
      c  = blend_ground_surface(W1, a, W2, b, REFROZEN)
      sa = surface_layer_totals(a)
      sb = surface_layer_totals(b)
      sc = surface_layer_totals(c)
      call check_close(c%water(WATER_LAYER), W1 * 40.0_wp, 1.0e-12_wp, 'the pack''s water blends by area')
      call check_close(c%depth(WATER_LAYER), W1 * 0.16_wp, 1.0e-12_wp, 'and its depth')
      call check_close(c%dry_mass(LITTER_LAYER), W1 * 0.9_wp + W2 * 2.6_wp, 1.0e-12_wp,                            &
                       'the litter''s matter blends by area')
      call check(ground_store_present(surface_layer_of(c, WATER_LAYER)), 'a pack one patch lacks is present in the blend')
      call check_close(sc%water, W1 * sa%water + W2 * sb%water, 1.0e-12_wp, 'the layers'' water is kept')
      call check_close(sc%energy, W1 * sa%energy + W2 * sb%energy, 1.0e-6_wp, 'and their energy')
   end subroutine test_ground_surface_blend

   !---~---
   !   3b. Two packs blend layer by layer as their depths' shares meet: three cold layers over one.
   ! The blend keeps the three, each pack's water, energy and matrix depth, and the ice's surface
   ! (each layer's ice over its grain radius); the top takes the other pack's top snow.
   !---~---
   subroutine test_pack_blend()
      type(ground_surface_state_t)        :: a, b, c
      type(ground_surface_layer_params_t) :: params   ! the shipped defaults
      real(wp), parameter :: W1 = 0.3_wp, W2 = 0.7_wp, REFROZEN = 1.0e-3_wp   ! [m] grains of ice the mix freezes
      real(wp), parameter :: WA(3) = [30.0_wp, 10.0_wp, 4.0_wp], DA(3) = [0.12_wp, 0.05_wp, 0.02_wp]   ! bottom first
      real(wp), parameter :: RA(3) = [500.0e-6_wp, 300.0e-6_wp, 100.0e-6_wp]
      integer(ik) :: k
      call banner('two packs blend layer by layer')
      do k = 1_ik, 3_ik
         a%water(WATER_LAYER + k - 1_ik)  = WA(k)
         a%energy(WATER_LAYER + k - 1_ik) = temp_to_internal_energy(0.0_wp, WA(k), 260.0_wp, 0.0_wp)
         a%depth(WATER_LAYER + k - 1_ik)  = DA(k)
         a%grain(WATER_LAYER + k - 1_ik)  = RA(k)
      end do
      b%water(WATER_LAYER)  = 20.0_wp
      b%energy(WATER_LAYER) = temp_to_internal_energy(0.0_wp, 20.0_wp, 265.0_wp, 0.0_wp)
      b%depth(WATER_LAYER)  = 0.08_wp
      b%grain(WATER_LAYER)  = 200.0e-6_wp
      call set_surface_layer_temps(a, params)
      call set_surface_layer_temps(b, params)
      c = blend_ground_surface(W1, a, W2, b, REFROZEN)
      call check(water_layer_count(c) == 3_ik, 'the blend keeps the three layers')
      call check_close(pack_water(c), W1 * pack_water(a) + W2 * pack_water(b), 1.0e-12_wp, 'the packs'' water is kept')
      call check_close(sum(c%energy(WATER_LAYER:)), W1 * sum(a%energy(WATER_LAYER:)) + W2 * sum(b%energy(WATER_LAYER:)), &
                       1.0e-6_wp, 'and their energy')
      call check_close(pack_matrix_depth(c), W1 * pack_matrix_depth(a) + W2 * pack_matrix_depth(b), 1.0e-12_wp,     &
                       'and their matrix depth, no ice melting')
      call check_close(ice_surface(c), W1 * ice_surface(a) + W2 * ice_surface(b), 1.0e-9_wp * ice_surface(c),        &
                       'and their ice''s surface')
      call check(c%grain(WATER_LAYER + 2_ik) > RA(3) .and. c%grain(WATER_LAYER + 2_ik) < 200.0e-6_wp,               &
                 'the top takes the other pack''s top snow')
   end subroutine test_pack_blend

   !--- [kg/m2/m] A pack's ice over its grain radius, summed over its slots: its surface over 3 / rho_ice.
   real(wp) function ice_surface(gs) result(sfc)
      type(ground_surface_state_t), intent(in) :: gs
      integer(ik) :: j
      sfc = 0.0_wp
      do j = WATER_LAYER, size(gs%water)
         if (gs%grain(j) > 0.0_wp) sfc = sfc + water_layer_ice(surface_layer_of(gs, j)) / gs%grain(j)
      end do
   end function ice_surface

   !--- 4. A pond and a pack: moves are matched pairs, and no store gives more than it holds.
   subroutine test_store_moves()
      type(ground_store_t) :: pond, pack
      real(wp) :: w_sum, e_sum
      call banner('moves between the ground''s stores')
      pond = ground_store_t(water=3.0_wp, energy=1.2e6_wp)
      pack = ground_store_t(water=20.0_wp, energy=-6.0e6_wp)
      w_sum = pond%water + pack%water
      e_sum = pond%energy + pack%energy
      call store_move(pond, pack, 1.0_wp, 4.0e5_wp)
      call check(pond%water + pack%water == w_sum .and. pond%energy + pack%energy == e_sum,                   &
                 'a move keeps the two stores'' water and energy')
      call store_move(pond, pack, pond%water * (1.0_wp + 4.0_wp * epsilon(1.0_wp)), pond%energy)
      call check(pond%water == 0.0_wp .and. pack%water == w_sum, 'a round-off more than the store holds: all of it')
      call check(ground_store_present(pond) .eqv. (pond%energy /= 0.0_wp), 'an empty store with energy is present')
   end subroutine test_store_moves

end program test_containers
