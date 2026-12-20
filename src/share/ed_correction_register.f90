! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_correction_register -- the fast step's post-hoc numerics in one report: every place where
! the scheme, not a process's own law, moves mass or energy, cuts a flux, holds one at another
! value, delivers an amount owed, or commits a solve it could not finish (docs/science/
! numerical_scheme.md §5c, which has one row per entry; a lint keeps the two the same). Each
! entry counts how often it acted and, where the step forms it, how much it moved or cut
! [kg/m2, J/m2 or umol/m2 of ground]. The corrections themselves stay in their process files;
! only the reporting is here. Booking reads numbers the step has already made and changes
! none. A patch's window books into its step report; the driver folds the patches in patch
! order, weighted by area, so the amounts do not move with the thread count.
!---~---
module ed_correction_register
   use ed_kinds, only : wp, ik, lk
   implicit none
   private

   public :: correction_register_t, book_amount, book_times, register_merge, register_clear, register_report
   public :: N_FIX, FIX_NAME, FIX_UNIT
   public :: FIX_HELD_LATENT, FIX_PLANT_WATER, FIX_SOIL_WATER, FIX_OWED_CO2, FIX_OWED_SHED,               &
             FIX_CONDENSATION, FIX_DRIP, FIX_UNLOAD, FIX_LITTER_SPILL, FIX_POND_SPILL, FIX_NODE_SNAP,      &
             FIX_LEAF_SNAP, FIX_THIN_SNOW, FIX_POND_DRAIN, FIX_FILM_SUPPLY,                              &
             FIX_TRANSP_SUPPLY, FIX_AERO_FLOOR, FIX_STOMATAL_FLOOR, FIX_NEG_WATER_READ,               &
             FIX_SURFACE_CLAMP, FIX_WATER_HOLD, FIX_WATER_HELD_OUT, FIX_CAS_UNCONVERGED,               &
             FIX_STACK_FALLBACK, FIX_SOIL_HEAT_UNCONVERGED, FIX_RK45_RESCUE, FIX_STAGE_CLAMP

   !--- Held fluxes.
   integer(ik), parameter :: FIX_HELD_LATENT    = 1_ik    ! transpiration and ground evaporation held at the network's
   integer(ik), parameter :: FIX_PLANT_WATER    = 2_ik    ! plant water re-integrated from the held sapflow and uptake
   integer(ik), parameter :: FIX_SOIL_WATER     = 3_ik    ! soil water set to the network's end value
   !--- Owed, delivered later.
   integer(ik), parameter :: FIX_OWED_CO2       = 4_ik    ! growth respiration released over the window
   integer(ik), parameter :: FIX_OWED_SHED      = 5_ik    ! shed water reaching the ground over the window
   !--- Moved.
   integer(ik), parameter :: FIX_CONDENSATION   = 6_ik    ! canopy air above saturation, to the water layer
   integer(ik), parameter :: FIX_DRIP           = 7_ik    ! canopy water above capacity, dripped
   integer(ik), parameter :: FIX_UNLOAD         = 8_ik    ! canopy snow unloaded by the wind
   integer(ik), parameter :: FIX_LITTER_SPILL   = 9_ik    ! porous-layer water above saturation, to the water layer
   integer(ik), parameter :: FIX_POND_SPILL     = 10_ik   ! pond water above capacity, to runoff
   integer(ik), parameter :: FIX_NODE_SNAP      = 11_ik   ! fast core nodes set to their curves, the slack to a neighbour
   integer(ik), parameter :: FIX_LEAF_SNAP      = 12_ik   ! fast leaves set to their curve, the slack to their wood
   integer(ik), parameter :: FIX_THIN_SNOW      = 13_ik   ! a thin pack made a film at the temperature it lies on
   integer(ik), parameter :: FIX_POND_DRAIN     = 14_ik   ! the pond's face cut to what the pond holds
   !--- Bound.
   integer(ik), parameter :: FIX_FILM_SUPPLY    = 15_ik   ! leaf and wood surface-water evaporation cut to its supply
   integer(ik), parameter :: FIX_TRANSP_SUPPLY  = 16_ik   ! transpiration cut to the leaves' water
   integer(ik), parameter :: FIX_AERO_FLOOR     = 17_ik   ! aerodynamic floors and caps
   integer(ik), parameter :: FIX_STOMATAL_FLOOR = 18_ik   ! minimum conductance and the VPD floor
   integer(ik), parameter :: FIX_NEG_WATER_READ = 19_ik   ! negative tissue or surface water read as zero
   integer(ik), parameter :: FIX_SURFACE_CLAMP  = 20_ik   ! surface water below zero by round-off set to zero
   !--- Fallbacks.
   integer(ik), parameter :: FIX_WATER_HOLD     = 21_ik   ! the water network held still for the rest of a step
   integer(ik), parameter :: FIX_WATER_HELD_OUT = 22_ik   ! a core node held out of the network for the rest of a step
   integer(ik), parameter :: FIX_CAS_UNCONVERGED = 23_ik  ! a canopy-air stage committed unconverged
   integer(ik), parameter :: FIX_STACK_FALLBACK = 24_ik   ! the ground stack fell back to sweeps
   integer(ik), parameter :: FIX_SOIL_HEAT_UNCONVERGED = 25_ik   ! a soil-heat stage committed unconverged
   integer(ik), parameter :: FIX_RK45_RESCUE    = 26_ik   ! an RK45 step marched again with ESDIRK2
   integer(ik), parameter :: FIX_STAGE_CLAMP    = 27_ik   ! a stage's trial canopy air clamped into range
   integer(ik), parameter :: N_FIX              = 27_ik

   character(len=40), parameter :: FIX_NAME(N_FIX) = [character(len=40) ::                                &
      'held latent fluxes', 'plant water re-integrated', 'soil water set to the network''s',               &
      'owed growth respiration', 'owed shed water', 'canopy-air condensation', 'canopy drip',              &
      'canopy snow unload', 'porous-layer spill', 'pond spill', 'fast node set to its curve',              &
      'fast leaves set to their curve', 'thin water layer as a film', 'pond drain cut',                    &
      'surface-water supply limit', 'transpiration supply limit', 'aerodynamic floors and caps',           &
      'stomatal floors',                                                                                   &
      'negative water read as zero', 'surface-water round-off clamp', 'water network held still',          &
      'water node held out', 'canopy-air solve unconverged', 'ground-stack fallback',                      &
      'soil-heat solve unconverged', 'RK45 step re-marched', 'stage clamp on trial values']
   !--- Each entry's amount: '-' where the step forms none and only the count is kept.
   character(len=8), parameter :: FIX_UNIT(N_FIX) = [character(len=8) ::                                  &
      '-', 'kg/m2', 'kg/m2', 'umol/m2', 'kg/m2', 'kg/m2', 'kg/m2', 'kg/m2', 'kg/m2', 'kg/m2', 'kg/m2',     &
      'kg/m2', 'J/m2', 'kg/m2', 'kg/m2', 'kg/m2', '-', '-', '-', 'kg/m2', '-', '-', '-', '-', '-', '-', '-']

   type :: correction_register_t
      logical     :: on = .false.             ! book only with the numerics report on; off, nothing is booked
      integer(lk) :: n(N_FIX)      = 0_lk     ! [-] times the entry acted
      real(wp)    :: amount(N_FIX) = 0.0_wp   ! [FIX_UNIT] what it moved or cut, per m2 of ground, summed
   end type correction_register_t

contains

   !--- One action of entry i that moved or cut amount (its size is kept); nothing when it is zero.
   pure subroutine book_amount(reg, i, amount)
      type(correction_register_t), intent(inout) :: reg
      integer(ik),                 intent(in)    :: i
      real(wp),                    intent(in)    :: amount   ! [FIX_UNIT(i)]
      if (.not. reg%on) return
      if (amount == 0.0_wp) return
      reg%n(i)      = reg%n(i) + 1_lk
      reg%amount(i) = reg%amount(i) + abs(amount)
   end subroutine book_amount

   !--- k actions of entry i whose amount the step does not form.
   pure subroutine book_times(reg, i, k)
      type(correction_register_t), intent(inout) :: reg
      integer(ik),                 intent(in)    :: i
      integer(ik),                 intent(in)    :: k
      if (.not. reg%on) return
      reg%n(i) = reg%n(i) + int(k, lk)
   end subroutine book_times

   !--- Fold b into a with weight w on the amounts: a patch's area share, or 1.
   pure subroutine register_merge(a, b, w)
      type(correction_register_t), intent(inout) :: a
      type(correction_register_t), intent(in)    :: b
      real(wp),                    intent(in)    :: w
      a%n      = a%n + b%n
      a%amount = a%amount + w * b%amount
   end subroutine register_merge

   !--- Clear the counts and amounts, keeping the switch.
   pure subroutine register_clear(reg)
      type(correction_register_t), intent(inout) :: reg
      reg%n      = 0_lk
      reg%amount = 0.0_wp
   end subroutine register_clear

   !--- One line per entry: how often it acted and, where formed, what it moved or cut.
   subroutine register_report(reg)
      type(correction_register_t), intent(in) :: reg
      integer(ik) :: i
      write(*,'(a)') ' numerics register (post-hoc corrections)        times      amount per m2'
      do i = 1_ik, N_FIX
         if (FIX_UNIT(i) == '-') then
            write(*,'(3x,a40,i16)') FIX_NAME(i), reg%n(i)
         else
            write(*,'(3x,a40,i16,es14.4,1x,a)') FIX_NAME(i), reg%n(i), reg%amount(i), trim(FIX_UNIT(i))
         end if
      end do
   end subroutine register_report

end module ed_correction_register
