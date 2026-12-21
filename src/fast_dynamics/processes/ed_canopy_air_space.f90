! SPDX-License-Identifier: Apache-2.0
!---~---
!   ed_canopy_air_space -- the canopy air space (CAS)
! (docs/science/canopy_air_space_biophysics.md): one well-mixed layer of air carried per unit
! of its dry air, which no surface emits and none crosses its top on net. Its enthalpy per kg
! of dry air, its vapour mixing ratio and its CO2 mixing ratio each change by their summed
! surface sources and their exchange with the atmosphere above. cas_box_time_deriv gives
! their rates of change; cas_box_step_implicit advances them by one backward-Euler step,
! implicit in the atmospheric exchange; cas_condensation is the condensation sink of
! supersaturated air; cas_atm_export is what the exchange carries to the atmosphere, as the
! reported sensible heat and the vapour with its enthalpy. All read one record, cas_env_t.
!---~---
module ed_canopy_air_space
   use ed_kinds,              only : wp, ik
   use ed_constants,          only : mmdry
   use ed_therm_lib,          only : internal_energy_liquid, enthalpy_vapor, cas_heat_capacity
   implicit none
   private

   public :: cas_env_t
   public :: cas_box_time_deriv, cas_box_step_implicit, cas_condensation, cas_atm_export, check_cas_co2

   !---~---
   !   [s] e-folding time of the condensation sink, dr/dt = -(r - rsat)/TAU_COND: short against
   ! dt_fast, so supersaturated canopy air condenses within a step, and a smooth rate, not a
   ! clamp, so the step's error estimate stays small. Any short value pins r near rsat.
   !---~---
   real(wp), parameter :: TAU_COND = 300.0_wp

   !---~---
   !   What the canopy air reads, per patch: its dry-air mass, the canopy-air <-> atmosphere
   ! exchange of dry air and the atmosphere's state, held fixed over the step, and the summed
   ! sources into it, condensation included, so both forms of the update see it. CO2 is per
   ! mole of dry air: its capacity is the dry-air mass over mmdry, and its conductance the
   ! vapour's over mmdry.
   !---~---
   type :: cas_env_t
      real(wp) :: dry_air_mass = 0.0_wp   ! [kg dry air/m2] CAS dry-air mass per ground area, the three variables' capacity
      real(wp) :: atm_conductance_enthalpy = 0.0_wp  ! [kg dry air/m2/s] atm<->CAS dry-air exchange for enthalpy
                                                     !            (rho_dry*ustar*heat_transfer_factor)
      real(wp) :: atm_conductance_vapor    = 0.0_wp  ! [kg dry air/m2/s] atm<->CAS dry-air exchange for vapour
      real(wp) :: atm_conductance_co2      = 0.0_wp  ! [mol/m2/s] atm<->CAS CO2 conductance, the vapour's over mmdry
      real(wp) :: atm_enthalpy         = 0.0_wp ! [J/kg dry air]  reference-level enthalpy per kg of dry air
      real(wp) :: atm_mixing_ratio     = 0.0_wp ! [kg/kg dry air] reference-level vapour mixing ratio
      real(wp) :: atm_co2              = 400.0_wp! [umol/mol]  free-atmosphere CO2
      real(wp) :: surface_enthalpy_source = 0.0_wp   ! [W/m2]      sensible + latent into the CAS
      real(wp) :: surface_vapor_source    = 0.0_wp   ! [kg/m2/s]   vapour into the CAS
      real(wp) :: biotic_co2_source       = 0.0_wp   ! [umol/m2/s] respiration - GPP (Reco - GPP)
   end type cas_env_t

contains

   !---~---
   !   The rates of change of the canopy air's enthalpy, mixing ratio and CO2 at the current
   ! state (docs/science/canopy_air_space_biophysics.md eq. (1)): the sources plus the exchange
   ! with the atmosphere, over the dry-air mass.
   !---~---
   pure subroutine cas_box_time_deriv(cas_enthalpy, cas_mixr, cas_co2, env,                &
                                         d_enthalpy, d_mixr, d_co2)
      real(wp),           intent(in)  :: cas_enthalpy, cas_mixr, cas_co2   ! [J/kg dry air], [kg/kg dry air], [umol/mol]
      type(cas_env_t),    intent(in)  :: env   ! the dry-air mass, conductances, the atmosphere and the sources
      real(wp),           intent(out) :: d_enthalpy, d_mixr, d_co2   ! [J/kg/s], [kg/kg/s], [umol/mol/s]
      d_enthalpy = (env%surface_enthalpy_source                                             &
                    + env%atm_conductance_enthalpy * (env%atm_enthalpy - cas_enthalpy))  &
                   / env%dry_air_mass
      d_mixr     = (env%surface_vapor_source                                                &
                    + env%atm_conductance_vapor * (env%atm_mixing_ratio - cas_mixr))     &
                   / env%dry_air_mass
      d_co2      = (env%biotic_co2_source                                                    &
                    + env%atm_conductance_co2 * (env%atm_co2 - cas_co2))                  &
                   / (env%dry_air_mass / mmdry)
   end subroutine cas_box_time_deriv

   !---~---
   !   The canopy air's enthalpy, mixing ratio and CO2 after one backward-Euler step of dt
   ! (docs/science/canopy_air_space_biophysics.md eq. (2)): implicit in the atmospheric
   ! exchange, the stiff term, so the update is L-stable; the sources stay fixed over dt.
   !---~---
   pure subroutine cas_box_step_implicit(cas_enthalpy, cas_mixr, cas_co2, env, dt,         &
                                            enthalpy_new, mixr_new, co2_new)
      real(wp),           intent(in)  :: cas_enthalpy, cas_mixr, cas_co2   ! [J/kg], [kg/kg] (of dry air), [umol/mol] at the start
      type(cas_env_t),    intent(in)  :: env   ! the dry-air mass, conductances, the atmosphere and the sources
      real(wp),           intent(in)  :: dt    ! [s] step length
      real(wp),           intent(out) :: enthalpy_new, mixr_new, co2_new   ! the same three at the end
      real(wp) :: molar_capacity   ! [mol/m2] the dry air's moles
      enthalpy_new = (env%dry_air_mass * cas_enthalpy                                       &
                      + dt * (env%surface_enthalpy_source                                   &
                              + env%atm_conductance_enthalpy * env%atm_enthalpy))        &
                     / (env%dry_air_mass + dt * env%atm_conductance_enthalpy)
      mixr_new     = (env%dry_air_mass * cas_mixr                                           &
                      + dt * (env%surface_vapor_source                                      &
                              + env%atm_conductance_vapor * env%atm_mixing_ratio))       &
                     / (env%dry_air_mass + dt * env%atm_conductance_vapor)
      molar_capacity = env%dry_air_mass / mmdry
      co2_new      = (molar_capacity * cas_co2                                              &
                      + dt * (env%biotic_co2_source                                         &
                              + env%atm_conductance_co2 * env%atm_co2))                  &
                     / (molar_capacity + dt * env%atm_conductance_co2)
   end subroutine cas_box_step_implicit

   !---~---
   !   check_cas_co2 -- the canopy air's CO2 at the step's end. The box step is implicit in the
   ! exchange with the atmosphere, so only a biotic uptake larger than the air holds and the
   ! atmosphere resupplies over the step can take it below zero. That is a broken balance, not
   ! round-off, and the run stops with the start and end values, as check_surface_water does
   ! for the canopy's surface water. A positive CO2 passes unchanged.
   !---~---
   subroutine check_cas_co2(co2_end, co2_start)
      real(wp), intent(in) :: co2_end, co2_start   ! [umol/mol] at the step's end and start
      character(len=120) :: msg
      if (co2_end >= 0.0_wp) return
      write(msg, '(a,2es12.4)') 'canopy air: CO2 ended below zero (end, start) [umol/mol]:', co2_end, co2_start
      error stop trim(msg)
   end subroutine check_cas_co2

   !---~---
   !   The smooth condensation sink (dew, fog): supersaturated canopy air relaxes to saturation
   ! over TAU_COND. The condensate leaves as liquid at the air's temperature, taking only its
   ! liquid enthalpy; the latent heat stays in the air, as in real condensation.
   !---~---
   elemental subroutine cas_condensation(dry_air_mass, mixr, mixr_sat, temp, cond, cond_enth)
      real(wp), intent(in)  :: dry_air_mass        ! [kg dry air/m2] the canopy air's dry-air mass
      real(wp), intent(in)  :: mixr                ! [kg/kg dry air] its mixing ratio
      real(wp), intent(in)  :: mixr_sat            ! [kg/kg dry air] saturation at its temperature
      real(wp), intent(in)  :: temp                ! [K]       its temperature
      real(wp), intent(out) :: cond                ! [kg/m2/s] condensation rate
      real(wp), intent(out) :: cond_enth           ! [W/m2]    the liquid enthalpy the condensate carries away
      cond      = (dry_air_mass / TAU_COND) * max(0.0_wp, mixr - mixr_sat)
      cond_enth = cond * internal_energy_liquid(temp)
   end subroutine cas_condensation

   !---~---
   !   What the exchange with the atmosphere carries out of the canopy air at temperature
   ! cas_temp and mixing ratio cas_mixr (docs/science/canopy_air_space_biophysics.md eq. (1a)):
   ! the sensible heat G_h (c_p,dry + r_atm c_p,vap)(T_cas - T_atm), the reported H; the net
   ! vapour G_v (r_cas - r_atm), the reported evapotranspiration; and the vapour's own enthalpy
   ! at the canopy air's temperature. With the two conductances equal, as they are, the sensible
   ! heat and the vapour's enthalpy sum to the enthalpy export G (h_cas - h_atm) exactly.
   !---~---
   pure subroutine cas_atm_export(env, cas_temp, cas_mixr, atm_temp, heat_out, vapor_out, vapor_enthalpy_out)
      type(cas_env_t), intent(in)  :: env                  ! the conductances and the atmosphere's mixing ratio
      real(wp),        intent(in)  :: cas_temp, cas_mixr   ! [K], [kg/kg dry air] the canopy air
      real(wp),        intent(in)  :: atm_temp             ! [K] the reference level's temperature
      real(wp),        intent(out) :: heat_out             ! [W/m2]    sensible heat to the atmosphere
      real(wp),        intent(out) :: vapor_out            ! [kg/m2/s] net vapour to the atmosphere
      real(wp),        intent(out) :: vapor_enthalpy_out   ! [W/m2]    the enthalpy that vapour carries
      heat_out  = env%atm_conductance_enthalpy * cas_heat_capacity(env%atm_mixing_ratio) * (cas_temp - atm_temp)
      vapor_out = env%atm_conductance_vapor * (cas_mixr - env%atm_mixing_ratio)
      vapor_enthalpy_out = vapor_out * enthalpy_vapor(cas_temp)
   end subroutine cas_atm_export

end module ed_canopy_air_space
