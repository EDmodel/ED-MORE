! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_allometry_lib -- a stem's size from its diameter: height, aboveground biomass
! (AGB), leaf area, wood area and sapwood; the way back from carbon to diameter; and the
! carbon-pool targets the allocator fills. The curves, their shipped coefficients and the
! inversions are docs/science/plant_carbon_allocation.md §2 (The size allometry).
!
!   Each PFT has its own record, allometry_t, the first argument of every routine: its
! height curve and cap, its biomass, leaf-area, wood-area and sapwood allometries, and the
! share of its wood above ground. The records are the PFT table's (pft%allom(pft)); each
! polygon holds its own copy, whose chave_e is its cell's (docs/configuration.md §Regional
! runs). Biomass and leaf area are in carbon.
!
!   A grass or a moss (growth_form GROWTH_GRASS or GROWTH_MOSS) has no stem: its height is the
! PFT's hgt_max, its diameter, AGB, wood carbon, wood area and sapwood are zero, and its leaf
! area follows its height alone (docs/science/plant_carbon_allocation.md §2).
!---~---
module ed_allometry_lib
   use ed_kinds,       only : wp, ik
   use ed_constants,   only : tiny_num, pio4, breast_height
   implicit none
   private

   public :: allometry_t, HEIGHT_POWER, HEIGHT_CHAVE, GROWTH_TREE, GROWTH_GRASS, GROWTH_MOSS, is_stemless
   public :: diameter_to_height, height_to_diameter
   public :: diameter_to_agb, agb_to_diameter
   public :: diameter_to_leaf_area, diameter_to_wai, sapwood_fraction
   public :: size_to_leaf_carbon, size_to_wood_carbon, wood_to_diameter, carbon_to_structure, storage_carbon_target
   public :: size_to_carbon_pools, recruit_endowment
   public :: crown_exposed_fraction

   !---~---
   !   Height curves: a power law, or the log-quadratic of Chave et al. (2014) eq. 6a,
   ! whose coefficients a PFT may fit to its own site.
   !---~---
   integer(ik), parameter :: HEIGHT_POWER = 1_ik, HEIGHT_CHAVE = 2_ik

   !---~---
   !   Growth forms: a tree, whose wood carbon sets its diameter and so its height; a grass,
   ! which has no wood and stands at its PFT's height; and a moss, a grass with no roots, whose
   ! shoots take their water from the ground they sit on
   ! (docs/science/plant_hydraulics.md §4).
   !---~---
   integer(ik), parameter :: GROWTH_TREE = 1_ik, GROWTH_GRASS = 2_ik, GROWTH_MOSS = 3_ik

   !---~---
   !   One PFT's allometry, from the PFT file's [allometry] block. The defaults are the
   ! shipped pan-tropical values, so a record made without a config (a unit test, a
   ! Python call) is usable.
   !---~---
   type :: allometry_t
      integer(ik) :: growth_form = GROWTH_TREE    ! GROWTH_TREE | GROWTH_GRASS | GROWTH_MOSS ([pft].growth_form)
      !--- The diameter every curve takes: a stem's, measured at this height.
      real(wp)    :: diameter_height = breast_height ! [m] 1.3 m (breast height) for a tree, 0 (the root collar)
                                                  !     for a shrub; a grass or a moss has no diameter
      !---~---
      !   The crown under a snow pack: its base as a share of the height (canopy bottom over top:
      ! CLM4.5's needleleaf trees 8.5 m under 17 m, Oleson et al. 2013, Table 2.2; CLM5's shrubs
      ! 0.2 and grasses 0.02, Lawrence et al. 2018, Table 2.2.2), and how far the pack bends it down,
      ! as a share of the height (CTSM's 0.2 for grasses and crops, Lombardozzi et al. 2018; none,
      ! as for trees and shrubs, by default).
      !---~---
      real(wp)    :: crown_base_fraction = 0.5_wp ! [-]
      real(wp)    :: snow_bending        = 0.0_wp ! [-]
      !--- Height: the curve, and the cap on every curve.
      integer(ik) :: height_allometry = HEIGHT_POWER   ! the height curve: power law or log-quadratic
      real(wp)    :: hgt_max     = 46.0_wp        ! [m]   the largest height
      real(wp)    :: b1Ht        = 1.139963_wp    ! [--]  power law: intercept of ln H on ln diameter
      real(wp)    :: b2Ht        = 0.564899_wp    ! [--]  power law: slope of ln H on ln diameter
      real(wp)    :: chave_a     = 0.893_wp       ! [--]  log-quadratic: intercept (Chave et al. 2014 eq. 6a)
      real(wp)    :: chave_b     = 0.760_wp       ! [--]  log-quadratic: slope on ln diameter
      real(wp)    :: chave_c     = -0.0340_wp     ! [--]  log-quadratic: coefficient of (ln diameter)^2
      real(wp)    :: chave_rse   = 0.243_wp       ! [--]  log-quadratic: residual standard error of the fit
      real(wp)    :: chave_e     = 0.0_wp         ! [--]  the site's stress index E: the larger, the shorter
      !--- Biomass, leaf area, wood area and sapwood.
      real(wp)    :: agb_c1      = 0.03365_wp     ! [kgC] AGB scale: Chave et al. (2014) eq. 4, halved to carbon
      real(wp)    :: agb_c2      = 0.976_wp       ! [--]  AGB exponent on rho and on diameter^2*h
      real(wp)    :: lai_b1      = 0.23384770_wp  ! [--]  per-stem leaf-area scale
      real(wp)    :: lai_b2      = 0.6410495_wp   ! [--]  per-stem leaf-area exponent
      real(wp)    :: wai_b1      = 0.0096_wp      ! [--]  per-stem wood-area scale
      real(wp)    :: wai_b2      = 2.0947_wp      ! [--]  per-stem wood-area exponent
      real(wp)    :: sapwood_area_b1 = 1.582_wp   ! [cm2/cm^b2] sapwood-area scale
      real(wp)    :: sapwood_area_b2 = 1.764_wp   ! [--]  sapwood-area exponent
      real(wp)    :: aboveground_frac = 0.7_wp    ! [--]  share of the wood carbon above ground
   end type allometry_t

contains

   !--- A grass or a moss: no stem, so no diameter, wood or sapwood, and a height fixed at hgt_max.
   elemental pure logical function is_stemless(allom)
      type(allometry_t), intent(in) :: allom
      is_stemless = allom%growth_form /= GROWTH_TREE
   end function is_stemless

   !--- Height: the PFT's curve, capped at hgt_max, and its inverse.

   !--- Diameter [cm] -> height [m] on the PFT's curve, capped at hgt_max; a stemless plant's is hgt_max.
   elemental pure function diameter_to_height(allom, diameter) result(h)
      type(allometry_t), intent(in) :: allom
      real(wp),          intent(in) :: diameter
      real(wp)                      :: h, x
      if (is_stemless(allom)) then
         h = allom%hgt_max
         return
      end if
      select case (allom%height_allometry)
      case (HEIGHT_CHAVE)
         x  = log(max(diameter, tiny_num))
         h  = exp(chave_intercept(allom) + allom%chave_b * x + allom%chave_c * x * x)
      case default
         h  = exp(allom%b1Ht + allom%b2Ht * log(max(diameter, tiny_num)))
      end select
      h = min(h, allom%hgt_max)
   end function diameter_to_height

   !--- Height [m] -> diameter [cm], the inverse of the uncapped curve; a stemless plant has none.
   elemental pure function height_to_diameter(allom, h) result(diameter)
      type(allometry_t), intent(in) :: allom
      real(wp),          intent(in) :: h
      real(wp)                      :: diameter
      if (is_stemless(allom)) then
         diameter = 0.0_wp
         return
      end if
      select case (allom%height_allometry)
      case (HEIGHT_CHAVE)
         diameter = exp(chave_small_root(allom%chave_c, allom%chave_b, chave_intercept(allom) - log(max(h, tiny_num))))
      case default
         diameter = exp((log(max(h, tiny_num)) - allom%b1Ht) / allom%b2Ht)
      end select
   end function height_to_diameter

   !---~---
   !   The intercept of the log-quadratic curve, ln H = intercept + chave_b x + chave_c
   ! x^2 with x = ln(diameter): the fit's, less the site's E, plus RSE^2/2, which turns
   ! the fit's median into its mean.
   !---~---
   pure real(wp) function chave_intercept(allom)
      type(allometry_t), intent(in) :: allom
      chave_intercept = allom%chave_a - allom%chave_e + 0.5_wp * allom%chave_rse * allom%chave_rse
   end function chave_intercept

   !---~---
   !   The smaller root x of a x^2 + b x + c = 0: the curve's rising branch, which for
   ! Chave's coefficients holds up to diameter = exp(-b / (2a)), about 70,000 cm. Written
   ! as 2(-c)/(b + sqrt(.)) so it keeps its digits when c is small.
   !---~---
   pure real(wp) function chave_small_root(a, b, c) result(x)
      real(wp), intent(in) :: a, b, c
      x = -2.0_wp * c / (b + sqrt(max(b * b - 4.0_wp * a * c, 0.0_wp)))
   end function chave_small_root

   !--- Aboveground biomass (Chave et al. 2014 eq. 4, in carbon) and its inverse.

   !--- Aboveground biomass [kgC/plant], Chave et al. (2014) eq. 4 in carbon; a stemless plant has none.
   elemental pure function diameter_to_agb(allom, diameter, h, rho) result(agb)
      type(allometry_t), intent(in) :: allom
      real(wp),          intent(in) :: diameter, h, rho
      real(wp)                      :: agb
      if (is_stemless(allom)) then
         agb = 0.0_wp
         return
      end if
      agb = allom%agb_c1 * rho ** allom%agb_c2 * (diameter * diameter * h) ** allom%agb_c2
   end function diameter_to_agb

   !---~---
   !   AGB -> diameter [cm], which recovers a diameter from the conserved carbon. Under
   ! the power law agb = K diameter^P on both sides of the height cap: solve the uncapped
   ! form, and redo it in the capped form if that stem is taller than hgt_max.
   !---~---
   elemental pure function agb_to_diameter(allom, agb, rho) result(diameter)
      type(allometry_t), intent(in) :: allom
      real(wp),          intent(in) :: agb, rho
      real(wp)                      :: diameter, k_un, p_un, k_cap, p_cap, h
      if (is_stemless(allom)) then
         diameter = 0.0_wp
         return
      end if
      if (allom%height_allometry == HEIGHT_CHAVE) then
         diameter = agb_to_diameter_chave(allom, agb, rho)
         return
      end if
      k_un = allom%agb_c1 * rho ** allom%agb_c2 * exp(allom%agb_c2 * allom%b1Ht)
      p_un = allom%agb_c2 * (2.0_wp + allom%b2Ht)
      diameter  = (max(agb, tiny_num) / k_un) ** (1.0_wp / p_un)
      h    = exp(allom%b1Ht + allom%b2Ht * log(max(diameter, tiny_num)))
      if (h > allom%hgt_max) then
         k_cap = allom%agb_c1 * rho ** allom%agb_c2 * allom%hgt_max ** allom%agb_c2
         p_cap = 2.0_wp * allom%agb_c2
         diameter   = (max(agb, tiny_num) / k_cap) ** (1.0_wp / p_cap)
      end if
   end function agb_to_diameter

   !---~---
   !   AGB -> diameter under Chave's height, in closed form: below the cap, the biomass
   ! law 2x + ln h(x) = target is quadratic in x = ln(diameter); x is its smaller root. A
   ! stem that root makes taller than hgt_max has 2x + ln(hgt_max) = target.
   !---~---
   elemental pure function agb_to_diameter_chave(allom, agb, rho) result(diameter)
      type(allometry_t), intent(in) :: allom
      real(wp),          intent(in) :: agb, rho
      real(wp)                      :: diameter, target, x
      target = log(max(agb, tiny_num) / (allom%agb_c1 * rho ** allom%agb_c2)) / allom%agb_c2
      x = chave_small_root(allom%chave_c, 2.0_wp + allom%chave_b, chave_intercept(allom) - target)
      if (chave_intercept(allom) + allom%chave_b * x + allom%chave_c * x * x > log(allom%hgt_max))     &
         x = 0.5_wp * (target - log(allom%hgt_max))
      diameter = exp(x)
   end function agb_to_diameter_chave

   !--- Leaf area, wood area and sapwood.

   !---~---
   !   One-sided leaf area of one stem [m2]; the cohort's LAI is nplant times it. A tree's
   ! follows diameter^2 h, a stemless plant's its height alone.
   !---~---
   elemental pure function diameter_to_leaf_area(allom, diameter, h) result(leaf_area)
      type(allometry_t), intent(in) :: allom
      real(wp),          intent(in) :: diameter, h
      real(wp)                      :: leaf_area
      if (is_stemless(allom)) then
         leaf_area = allom%lai_b1 * max(h, 0.0_wp) ** allom%lai_b2
         return
      end if
      leaf_area = allom%lai_b1 * (diameter * diameter * h) ** allom%lai_b2
   end function diameter_to_leaf_area

   !---~---
   !   Wood area index [m2/m2], nplant wai_b1 diameter^wai_b2. It follows the stem, not the
   ! leaf area, because the wood's heat store and exchanges scale with the stem
   ! (docs/science/vegetation_energy_dynamics.md, below eq. (8)).
   !---~---
   elemental pure function diameter_to_wai(allom, diameter, nplant) result(wai)
      type(allometry_t), intent(in) :: allom
      real(wp),          intent(in) :: diameter      ! [cm]    stem diameter
      real(wp),          intent(in) :: nplant   ! [pl/m2] plant density
      real(wp)                      :: wai      ! [m2/m2] wood area index
      if (is_stemless(allom)) then
         wai = 0.0_wp
         return
      end if
      wai = nplant * allom%wai_b1 * max(diameter, tiny_num) ** allom%wai_b2
   end function diameter_to_wai

   !---~---
   !   Sapwood share of basal area, sapwood_area_b1 diameter^sapwood_area_b2/(pi/4 diameter^2)
   ! (Xu 2018), capped at one since a small stem is all sapwood
   ! (docs/science/vegetation_energy_dynamics.md, below eq. (8)).
   !---~---
   elemental pure function sapwood_fraction(allom, diameter) result(f_sap)
      type(allometry_t), intent(in) :: allom
      real(wp),          intent(in) :: diameter      ! [cm] stem diameter
      real(wp)                      :: f_sap    ! [--] sapwood area / basal area, in (0,1]; 0 for a stemless plant
      real(wp) :: d, sapw_area, basal_area
      if (is_stemless(allom)) then
         f_sap = 0.0_wp
         return
      end if
      d          = max(diameter, tiny_num)
      sapw_area  = allom%sapwood_area_b1 * d ** allom%sapwood_area_b2
      basal_area = pio4 * d * d
      f_sap      = min(1.0_wp, sapw_area / max(basal_area, tiny_num))
   end function sapwood_fraction

   !--- The carbon pools: their targets, and the geometry they set.

   !---~---
   !   The leaf carbon target [kgC/plant]: the allometric leaf area over SLA, so a
   ! cohort at its target shows exactly that leaf area
   ! (docs/science/plant_carbon_allocation.md §2).
   !---~---
   elemental pure function size_to_leaf_carbon(allom, diameter, h, sla) result(leaf_carbon)
      type(allometry_t), intent(in) :: allom
      real(wp),          intent(in) :: diameter, h, sla        ! [cm],[m],[m2/kgC]
      real(wp)                      :: leaf_carbon         ! [kgC/plant]
      leaf_carbon = diameter_to_leaf_area(allom, diameter, h) / max(sla, tiny_num)
   end function size_to_leaf_carbon

   !---~---
   !   A stem's total wood carbon [kgC/plant], coarse roots included: its AGB over the
   ! aboveground fraction, so the aboveground share is exactly the AGB.
   !---~---
   elemental pure function size_to_wood_carbon(allom, diameter, h, rho) result(wood_carbon)
      type(allometry_t), intent(in) :: allom
      real(wp),          intent(in) :: diameter, h, rho
      real(wp)                      :: wood_carbon         ! [kgC/plant] total woody (above + belowground)
      wood_carbon = diameter_to_agb(allom, diameter, h, rho) / max(allom%aboveground_frac, tiny_num)
   end function size_to_wood_carbon

   !---~---
   !   The inverse of size_to_wood_carbon: wood carbon is the prognostic size, and the
   ! diameter follows from it.
   !---~---
   elemental pure function wood_to_diameter(allom, wood_carbon, rho) result(diameter)
      type(allometry_t), intent(in) :: allom
      real(wp),          intent(in) :: wood_carbon, rho
      real(wp)                      :: diameter                 ! [cm]
      diameter = agb_to_diameter(allom, wood_carbon * allom%aboveground_frac, rho)
   end function wood_to_diameter

   !---~---
   !   A cohort's geometry from its carbon pools: the diameter from wood carbon, then
   ! the height, basal area and AGB, and the leaf area from leaf carbon. It is the
   ! body of set_cohort_size_from_carbon, the one writer of a cohort's geometry.
   !---~---
   pure subroutine carbon_to_structure(allom, wood_carbon, leaf_carbon, rho, sla, diameter, height, basal_area,  &
                                       agb, leaf_area)
      type(allometry_t), intent(in)  :: allom
      real(wp),          intent(in)  :: wood_carbon, leaf_carbon    ! [kgC/plant] prognostic pools
      real(wp),          intent(in)  :: rho, sla                    ! [g/cm3], [m2/kgC]
      real(wp),          intent(out) :: diameter, height, basal_area, agb, leaf_area
      diameter        = wood_to_diameter(allom, wood_carbon, rho)
      height     = diameter_to_height(allom, diameter)
      basal_area = pio4 * diameter * diameter
      agb        = allom%aboveground_frac * wood_carbon
      leaf_area  = leaf_carbon * sla
   end subroutine carbon_to_structure

   !---~---
   !   A cohort's storage target: storage_cushion times the carbon one full flush
   ! rebuilds, its leaves plus its fine roots. It is also the starting storage of a
   ! cohort set on allometry.
   !---~---
   elemental pure function storage_carbon_target(storage_cushion, leaf_carbon, fineroot_carbon) result(storage)
      real(wp), intent(in) :: storage_cushion              ! [--]
      real(wp), intent(in) :: leaf_carbon, fineroot_carbon ! [kgC/plant]
      real(wp)             :: storage                      ! [kgC/plant]
      storage = storage_cushion * (leaf_carbon + fineroot_carbon)
   end function storage_carbon_target

   !---~---
   !   The four carbon pools [kgC/plant] of a plant of this diameter on its PFT's allometry: the
   ! leaves its leaf area needs at this SLA, its wood (coarse roots included), its fine roots,
   ! root_to_leaf_ratio of its leaves, and its storage target. A cohort placed on the
   ! allometry holds them (set_cohort_size), and a recruit's carbon is their sum
   ! (recruit_endowment).
   !---~---
   elemental pure subroutine size_to_carbon_pools(allom, diameter, sla, rho, root_to_leaf_ratio, storage_cushion,  &
                                                  leaf_carbon, wood_carbon, fineroot_carbon, storage)
      type(allometry_t), intent(in)  :: allom
      real(wp),          intent(in)  :: diameter, sla, rho            ! [cm], [m2/kgC], [g/cm3]
      real(wp),          intent(in)  :: root_to_leaf_ratio, storage_cushion   ! [--]
      real(wp),          intent(out) :: leaf_carbon, wood_carbon, fineroot_carbon, storage   ! [kgC/plant]
      real(wp) :: height
      height          = diameter_to_height(allom, diameter)
      leaf_carbon     = size_to_leaf_carbon(allom, diameter, height, sla)
      wood_carbon     = size_to_wood_carbon(allom, diameter, height, rho)
      fineroot_carbon = root_to_leaf_ratio * leaf_carbon
      storage         = storage_carbon_target(storage_cushion, leaf_carbon, fineroot_carbon)
   end subroutine size_to_carbon_pools

   !---~---
   !   The carbon of one recruit [kgC/plant]: the whole plant at its PFT's min_recruit_height, the
   ! four pools a cohort founded there holds (docs/science/demography.md §1). Its parents' reproduction
   ! carbon or the seed rain pays this much per recruit, so a recruit is founded with exactly what
   ! was paid for it. A stemless plant stands at its PFT's hgt_max whatever the height asked.
   !---~---
   elemental pure function recruit_endowment(allom, recruit_height, sla, rho, root_to_leaf_ratio,                &
                                             storage_cushion) result(carbon)
      type(allometry_t), intent(in) :: allom
      real(wp),          intent(in) :: recruit_height                 ! [m]
      real(wp),          intent(in) :: sla, rho                        ! [m2/kgC], [g/cm3]
      real(wp),          intent(in) :: root_to_leaf_ratio, storage_cushion   ! [--]
      real(wp)                      :: carbon
      real(wp) :: leaf_c, wood_c, root_c, storage_c
      call size_to_carbon_pools(allom, height_to_diameter(allom, recruit_height), sla, rho, root_to_leaf_ratio,       &
                                storage_cushion, leaf_c, wood_c, root_c, storage_c)
      carbon = leaf_c + root_c + wood_c + storage_c
   end function recruit_endowment

   !---~---
   !   The share of a cohort's crown above a snow pack [-] (docs/science/canopy_aerodynamics.md,
   ! "Snow on the canopy"): its leaves and wood spread evenly from the crown's base to its top,
   ! the pack bending the top down by snow_bending of the height while it lies on the plant.
   ! The leaves and wood under the pack drop out of the canopy; 1 with no pack, or a pack below
   ! the crown.
   !---~---
   elemental real(wp) function crown_exposed_fraction(height, snow_depth, crown_base_fraction, snow_bending)    &
      result(f)
      real(wp), intent(in) :: height               ! [m] the cohort's height
      real(wp), intent(in) :: snow_depth           ! [m] the pack's depth
      real(wp), intent(in) :: crown_base_fraction  ! [-] the crown's base over the height
      real(wp), intent(in) :: snow_bending         ! [-] the pack's bend of the top, as a share of the height
      real(wp) :: top, base
      f = 1.0_wp
      if (snow_depth <= 0.0_wp) return
      top  = height * (1.0_wp - snow_bending)
      base = crown_base_fraction * top
      if (snow_depth >= top) then
         f = 0.0_wp
      else if (snow_depth > base) then
         f = (top - snow_depth) / (top - base)
      end if
   end function crown_exposed_fraction

end module ed_allometry_lib
