! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_state_coupling -- what crosses a boundary between the model's two tiers and its steps, and
! the rules for each kind. The records live here; the patch block and the polygon hold them.
!
!   THE FOUR KINDS
!   1. An OWED AMOUNT crosses exactly one boundary: the slow step makes it and the next fast window
!      delivers it (the water of shed tissue and its enthalpy to the ground, the growth respiration to
!      the canopy air). It is restart state, so a state file written between the two carries it. It is
!      cleared when it is delivered, and it is delivered only when both tiers run: with the fast loop
!      off, or the slow step off, it is dropped before the step (drop_undelivered), because nothing
!      delivers it and the slow ledger declared it out when it was made. `owe` is its only writer, so a
!      second writer in a step adds to the first.
!   2. A STEP ACCUMULATOR is filled and read within one step and is never restart state: the cohorts'
!      GPP and respiration, the patches' decomposition scalars and litter, the count of days the step
!      completed and each cohort's count of the days it saw complete (the phenology reads the mean of
!      those days). open_step empties them. The one exception is the calendar day in progress, which
!      belongs to the day, not the step: the fast loop closes it at each UTC midnight, and a day left
!      open at a state write is restart state (docs/science/plant_phenology.md §1).
!   3. A DEFERRED FLAG crosses a boundary and is restart state: the restructuring a step's end owes the
!      next step (none, a month's, a year's) and the canopy air a start owes its first window. With the
!      slow step off the restructuring is never raised, so a state file records none.
!   4. A DERIVED TABLE is rebuilt, never stored: the site leaf tables from the growth temperature, the
!      cohorts' geometry from their carbon.
!
!   WHAT FUSION KEEPS (the one statement)
!   Two cohorts fuse when they match in size, height and PFT; two patches, when their ages and stands
!   are close. The survivor is the receptor.
!   - Fusing cohorts, BLENDED: every per-plant amount of the fast loop's state (tissue energies and
!     water, surface water: by nplant), the step's per-plant sums (GPP and the three respirations: by
!     nplant), the leaf traits (SLA by leaf carbon; Vcmax25, Rd25 by leaf area; the turnover rate by leaf
!     carbon), the four carbon pools (by nplant), and the diagnostic rows (by their own kind).
!     KEPT BY THE SURVIVOR: the id, the PFT, the growth history, the phenology (its tendencies, its cue
!     memory and the calendar day's sums and last completed values) and the predawn leaf potentials.
!     SUMMED: the density.
!   - Fusing patches, BLENDED by area: the age, every store (recruit pool, canopy air, ground surface
!     layers, soil water and heat, soil carbon), the day's decomposition scalars and litter, the owed
!     rates, the step controller's last step, the diagnostic rows. KEPT BY THE SURVIVOR: the id and the
!     site. SUMMED: the area and the fast loop's cost. The cohorts' densities are rescaled by each
!     patch's share of the fused area, which conserves plant number.
!   test_slow_update checks each list: a channel blended on area conserves its integral.
!---~---
module ed_state_coupling
   use ed_kinds, only : wp, ik
   implicit none
   private

   public :: owed_t, owe, clear_owed, blend_owed
   public :: deferred_t, RESTRUCTURE_NONE, RESTRUCTURE_MONTH, RESTRUCTURE_YEAR
   public :: restructure_due, restructure_in_year, raise_restructure, clear_restructure
   public :: restructure_text, restructure_from_text
   public :: next_growth_slot

   !---~---
   !   What the slow step owes the fast loop, per patch and per m2 of its ground: the water of shed
   ! tissue [kg/m2/s] and the enthalpy it carries [W/m2], to the ground, and the growth respiration
   ! less the starvation deficit [umol/m2/s], to the canopy air.
   !---~---
   type :: owed_t
      real(wp) :: water_rate    = 0.0_wp   ! [kg/m2/s]
      real(wp) :: enthalpy_rate = 0.0_wp   ! [W/m2]
      real(wp) :: co2_rate      = 0.0_wp   ! [umol/m2/s]
   end type owed_t

   !--- The restructuring a step's end owes the next step.
   integer(ik), parameter :: RESTRUCTURE_NONE  = 0_ik
   integer(ik), parameter :: RESTRUCTURE_MONTH = 1_ik   ! the month boundary's operators
   integer(ik), parameter :: RESTRUCTURE_YEAR  = 2_ik   ! a year boundary's too

   !--- What a polygon's step defers to the next one.
   type :: deferred_t
      integer(ik) :: restructure     = RESTRUCTURE_NONE
      logical     :: seed_canopy_air = .false.   ! a start's canopy air takes its first window's first sample
   end type deferred_t

contains

   !--- Add to an owed record: the only way an amount is made. Absent arguments add nothing.
   pure subroutine owe(owed, water_rate, enthalpy_rate, co2_rate)
      type(owed_t),       intent(inout) :: owed
      real(wp), optional, intent(in)    :: water_rate, enthalpy_rate, co2_rate
      if (present(water_rate))    owed%water_rate    = owed%water_rate    + water_rate
      if (present(enthalpy_rate)) owed%enthalpy_rate = owed%enthalpy_rate + enthalpy_rate
      if (present(co2_rate))      owed%co2_rate      = owed%co2_rate      + co2_rate
   end subroutine owe

   !--- Empty an owed record: its window has delivered it, or none runs to.
   pure elemental subroutine clear_owed(owed)
      type(owed_t), intent(out) :: owed
      owed = owed_t()
   end subroutine clear_owed

   !--- Two patches' owed records blended on weights w1, w2: per m2 of ground, so they blend on area.
   pure elemental function blend_owed(w1, a, w2, b) result(c)
      real(wp),     intent(in) :: w1, w2
      type(owed_t), intent(in) :: a, b
      type(owed_t) :: c
      c%water_rate    = w1 * a%water_rate    + w2 * b%water_rate
      c%enthalpy_rate = w1 * a%enthalpy_rate + w2 * b%enthalpy_rate
      c%co2_rate      = w1 * a%co2_rate      + w2 * b%co2_rate
   end function blend_owed

   !--- Whether a restructuring is owed, and whether it is a year's.
   pure logical function restructure_due(d) result(due)
      type(deferred_t), intent(in) :: d
      due = d%restructure /= RESTRUCTURE_NONE
   end function restructure_due

   pure logical function restructure_in_year(d) result(yes)
      type(deferred_t), intent(in) :: d
      yes = d%restructure == RESTRUCTURE_YEAR
   end function restructure_in_year

   !---~---
   !   Raise the restructuring a step's end owes: a month's, a year's (a year boundary is also a
   ! month's), or none. The slow step off never raises it: nothing would run it, and a state file
   ! would then owe a restructuring to a run that freezes the stand.
   !---~---
   pure subroutine raise_restructure(d, new_month, new_year, slow_on)
      type(deferred_t), intent(inout) :: d
      logical,          intent(in)    :: new_month, new_year, slow_on
      d%restructure = RESTRUCTURE_NONE
      if (.not. slow_on) return
      if (new_year) then
         d%restructure = RESTRUCTURE_YEAR
      else if (new_month) then
         d%restructure = RESTRUCTURE_MONTH
      end if
   end subroutine raise_restructure

   pure subroutine clear_restructure(d)
      type(deferred_t), intent(inout) :: d
      d%restructure = RESTRUCTURE_NONE
   end subroutine clear_restructure

   !--- The state file's text for the restructuring owed, and the reading of it.
   pure function restructure_text(restructure) result(text)
      integer(ik), intent(in) :: restructure
      character(len=5)        :: text
      select case (restructure)
      case (RESTRUCTURE_MONTH)
         text = 'month'
      case (RESTRUCTURE_YEAR)
         text = 'year'
      case default
         text = 'none'
      end select
   end function restructure_text

   pure integer(ik) function restructure_from_text(text) result(restructure)
      character(len=*), intent(in) :: text
      restructure = RESTRUCTURE_NONE
      if (trim(text) == 'month') restructure = RESTRUCTURE_MONTH
      if (trim(text) == 'year')  restructure = RESTRUCTURE_YEAR
   end function restructure_from_text

   !---~---
   !   The growth ring buffer's clock: the slot after `slot` in a window of n_window samples. The
   ! slow step's commit, the sink limit that looks one slot ahead, and the C API's empirical path all
   ! advance it, so they all call this.
   !---~---
   pure integer(ik) function next_growth_slot(slot, n_window) result(next)
      integer(ik), intent(in) :: slot, n_window
      next = mod(slot, n_window) + 1_ik
   end function next_growth_slot

end module ed_state_coupling
