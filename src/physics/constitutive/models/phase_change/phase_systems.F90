!>
!> @brief Manages phase composition (water, ice, gas, vapor) and their derivatives.
!> Integrates Fusion and Vaporization models to ensure thermodynamic consistency.
!>
module models_phase_change_manager
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use, intrinsic :: ieee_arithmetic, only:ieee_is_finite
    use :: iapws, only:type_iapws97, type_iapws06
    use :: module_core, only:type_state
    use :: constitutive_constants, only:latent_heat_fusion_water_0C, &
        TtoK => celsius_to_kelvin, Rg => universal_gas_constant, Mw => molar_mass_water, rho_std => reference_water_density, &
        tangent_pressure, tangent_temperature
    use :: models_phase_change_gcc, only:holder_gccs
    use :: models_wrf, only:holder_wrfs
    use :: models_phase_change_fusion, only:type_fusion
    use :: models_phase_change_vaporization, only:type_evaporation
    implicit none (type, external)
    private

    public :: type_phase_manager

    !>
    !> @brief Phase Manager Class
    !>
    type :: type_phase_manager
        private
        type(type_fusion) :: fusion
        type(type_evaporation) :: evap
        !> \(L_f\), the latent heat of fusion of the phase system, J/kg.
        real(real64) :: latent_heat_fusion = latent_heat_fusion_water_0C
    contains
        procedure, public :: initialize
        procedure, public :: update_water_phases
        procedure, public :: project_ice_content
        procedure, public :: calc_cryo_head_dT
        procedure, public :: calc_freezing_level_set
        procedure, public :: calc_conserved_target
        procedure, public :: solve_local_conserved_equilibrium
        procedure, public :: calc_latent_heat_fusion
        procedure, public :: calc_latent_heat_vaporization
        procedure, public :: calc_saturation_pressure
        procedure, public :: hold_unfrozen_saturation
        procedure, public :: deriv_pressure_ice_water
        ! procedure, public :: update_phases_array ! Implement as needed
    end type type_phase_manager

contains

    subroutine initialize(self, gcc, wrf, water, ice)
        implicit none (type, external)
        class(type_phase_manager), intent(inout) :: self
        type(holder_gccs), intent(in) :: gcc
        type(holder_wrfs), intent(in) :: wrf
        type(type_iapws97), intent(in), target :: water
        type(type_iapws06), intent(in), target :: ice

        call self%fusion%initialize(wrf, gcc, water, ice)
        call self%evap%initialize(water)
        self%latent_heat_fusion = latent_heat_fusion_water_0C

    end subroutine initialize

    !>
    !> @brief Update all phase quantities and their derivatives from P and T.
    !>
    subroutine update_water_phases(self, state)
        implicit none (type, external)
        class(type_phase_manager), intent(in) :: self
        type(type_state), intent(inout) :: state

        real(real64) :: water_content, ice_content, air_content, vapor_content, porosity
        real(real64) :: relative_humidity
        real(real64) :: temperature, pressure, temperature_K, exponent
        logical :: temperature_set, pressure_set

        ! Local variables for derivatives
        real(real64) :: dQw_dP, dQw_dT
        real(real64) :: dQi_dP, dQi_dT
        real(real64) :: dQa_dP, dQa_dT
        real(real64) :: dQv_dP, dQv_dT
        real(real64) :: dTheta_dP, dTheta_dT
        real(real64) :: psi_eff, dSeff_dP, dSeff_dT

        ! 1. Get porosity
        call state%get(porosity=porosity)
        porosity = min(max(porosity, 0.0_real64), 1.0_real64)

        ! 2. Ice is a dependent state function theta_i(T, p_w) of the
        !    generalized Clapeyron freezing curve, not an independent unknown:
        !    it carries no value of its own from the previous iterate, so the
        !    T-p solve has no second fixed-point map to converge. The total
        !    water is taken as the unfrozen-equivalent content theta(psi_cap)
        !    at the solved pressure, which is what removes theta_i's own degree
        !    of freedom - the transported water is already carried by p_w. The
        !    analytic dQi_dT then supplies the apparent heat capacity
        !    C_a = C_p - Lf*rho_i*dtheta_i/dT to the C_TT diagonal
        !    (thermal_coefficients.F90), so the latent heat is resolved by the
        !    fast coupled solve instead of an outer projection iteration.
        ! The phases are redistributed at fixed total water: theta_tot is what
        ! the mass balance transports, the effective suction decides how much of
        ! it can stay liquid, and the rest is ice. p_w is never assigned here -
        ! it remains the unknown of the mass balance, and the Clapeyron relation
        ! enters only through the freezing-equivalent suction.
        !
        ! calc_phase_split also returns the effective suction s_eff it used for
        ! theta_l - the SAME (possibly pore-volume-limited) suction that must
        ! drive the relative permeability and the Darcy total potential.
        ! Publishing that value (instead of a second, independent
        ! calc_effective_suction call) guarantees the storage split and the
        ! transport potential can never disagree about which suction is
        ! limited.
        psi_eff = 0.0_real64
        dSeff_dP = 0.0_real64
        dSeff_dT = 0.0_real64
        block
            real(real64) :: theta_total
            theta_total = 0.0_real64
            call self%fusion%calc_phase_split(state, theta_total, water_content, ice_content, &
                                              dQw_dP, dQw_dT, dQi_dP, dQi_dT, &
                                              dtotal_dP=dTheta_dP, dtotal_dT=dTheta_dT, &
                                              suction_effective_out=psi_eff, &
                                              dsuction_eff_dP_out=dSeff_dP, &
                                              dsuction_eff_dT_out=dSeff_dT)
        end block
        ! No post-hoc clamp on water_content/ice_content here: the identity
        ! theta_w + (rho_i/rho_w) theta_i = Theta holds pointwise by
        ! construction of calc_phase_split (theta_i is the complement of
        ! theta_w against Theta), so overwriting either phase after the split
        ! would break that identity and make the assembled storage tangent
        ! (dTheta_dP/dT, set below) inconsistent with the values it is the
        ! derivative of.
        air_content = max(0.0_real64, porosity - water_content - ice_content)
        dQa_dP = -(dQw_dP + dQi_dP)
        dQa_dT = -(dQw_dT + dQi_dT)

        ! 4. Set values (consistency ensured)
        ! Storage tangent d(Theta)/dP, d(Theta)/dT, evaluated directly by
        ! calc_phase_split rather than recombined from dQw_dP + (rho_i/rho_w)
        ! dQi_dP + Qi*d(rho_i/rho_w)/dP: calc_phase_split treats the density
        ! ratio as frozen in its own derivatives, so adding a ratio-derivative
        ! term here would double count physics the split does not carry.
        call state%set(ice_content=ice_content, dQi_dP=dQi_dP, dQi_dT=dQi_dT, &
                       water_content=water_content, dQw_dP=dQw_dP, dQw_dT=dQw_dT, &
                       dTheta_dP=dTheta_dP, dTheta_dT=dTheta_dT, &
                       air_content=air_content, dQa_dP=dQa_dP, dQa_dT=dQa_dT, &
                       effective_suction=psi_eff, dSeff_dP=dSeff_dP, dSeff_dT=dSeff_dT)

        ! 5. Update relative humidity and vapor content (theta_v)
        temperature_set = state%has_temperature()
        pressure_set = state%has_pressure()
        call state%get(temperature=temperature, pressure=pressure)
        if (.not. temperature_set) then
            write (*, '(A,L1,A,L1)') 'Error: phase state unset before RH. T_set=', temperature_set, ', P_set=', pressure_set
            error stop 'update_water_phases: temperature unset before RH.'
        end if
        if (.not. pressure_set) then
            pressure = 0.0_real64
        end if

        if (.not. ieee_is_finite(temperature) .or. .not. ieee_is_finite(pressure)) then
            write (*, '(A,2(1X,ES13.5))') 'Error: phase state non-finite before RH T/P =', temperature, pressure
            error stop 'update_water_phases: non-finite T/P before RH.'
        end if

        temperature_K = temperature + TtoK
        if (.not. ieee_is_finite(temperature_K) .or. temperature_K <= tiny(1.0_real64)) then
            write (*, '(A,2(1X,ES13.5))') 'Error: phase invalid absolute temperature T/Tk =', temperature, temperature_K
            error stop 'update_water_phases: invalid absolute temperature before RH.'
        end if

        exponent = (pressure * Mw)/(rho_std * Rg * temperature_K)
        if (.not. ieee_is_finite(exponent)) then
            write (*, '(A,3(1X,ES13.5))') 'Error: phase RH exponent non-finite P/Tk/exp =', pressure, temperature_K, exponent
            error stop 'update_water_phases: invalid RH exponent before RH.'
        end if

        if (abs(exponent) > 700.0_real64) then
            write (*, '(A,3(1X,ES13.5))') 'Error: phase RH exponent out-of-range P/Tk/exp =', pressure, temperature_K, exponent
            error stop 'update_water_phases: RH exponent outside exp-safe range.'
        end if

        call self%evap%calc_relative_humidity(state, relative_humidity)
        call state%set(relative_humidity=relative_humidity)

        !    Note: If the model depends on gas-phase volume, the logic for
        !    vapor=0 when air_content=0 should be handled inside evap,
        !    but here we call it independently.
        call self%evap%calc_vapor_content_with_derivatives(state, vapor_content, dQv_dP, dQv_dT)

        ! Guard: if air_content is zero, vapor cannot physically exist
        if (air_content <= epsilon(0.0_real64)) then
            vapor_content = 0.0_real64
            dQv_dP = 0.0_real64
            dQv_dT = 0.0_real64
        end if

        if (vapor_content < 0.0_real64) then
            vapor_content = 0.0_real64
            dQv_dP = 0.0_real64
            dQv_dT = 0.0_real64
        end if

        call state%set(vapor_content=vapor_content, dQv_dP=dQv_dP, dQv_dT=dQv_dT)

    end subroutine update_water_phases

    !> Temperature sensitivity of the total-potential head, dh/dT [m/K],
    !> where h = -psi_eff/(rho_std g) drives the liquid Darcy flux. It is the
    !> consistent T-tangent of the cryosuction flux assembled into K_HT.
    subroutine calc_cryo_head_dT(self, state, dh_dT)
        implicit none (type, external)
        class(type_phase_manager), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: dh_dT

        call self%fusion%calc_cryo_head_dT(state, dh_dT)
    end subroutine calc_cryo_head_dT

    !> Freezing-interface level set consistent with calc_phase_split's own
    !> switch; see type_fusion%calc_freezing_level_set for the definition.
    subroutine calc_freezing_level_set(self, state, phi)
        implicit none (type, external)
        class(type_phase_manager), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: phi

        call self%fusion%calc_freezing_level_set(state, phi)
    end subroutine calc_freezing_level_set

    subroutine project_ice_content(self, state, projected_ice, ice_increment, equilibrium_error, active_bound, &
                                    dice_dT, dice_dP)
        implicit none (type, external)
        class(type_phase_manager), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: projected_ice
        real(real64), intent(inout) :: ice_increment
        real(real64), intent(inout) :: equilibrium_error
        integer(int32), intent(inout), optional :: active_bound
        real(real64), intent(inout), optional :: dice_dT
        real(real64), intent(inout), optional :: dice_dP

        call self%fusion%project_ice_content(state, projected_ice, ice_increment, equilibrium_error, active_bound, &
                                              dice_dT, dice_dP)
    end subroutine project_ice_content

    subroutine calc_conserved_target(self, state, target_total_water, available)
        implicit none (type, external)
        class(type_phase_manager), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: target_total_water
        logical, intent(inout) :: available

        call self%fusion%calc_conserved_target(state, target_total_water, available)
    end subroutine calc_conserved_target

    subroutine solve_local_conserved_equilibrium(self, state, target_total_water, new_pressure, new_ice, converged)
        implicit none (type, external)
        class(type_phase_manager), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(in) :: target_total_water
        real(real64), intent(inout) :: new_pressure
        real(real64), intent(inout) :: new_ice
        logical, intent(inout) :: converged

        call self%fusion%solve_local_conserved_equilibrium(state, target_total_water, new_pressure, new_ice, converged)
    end subroutine solve_local_conserved_equilibrium

    subroutine calc_latent_heat_fusion(self, state, Lf)
        implicit none (type, external)
        class(type_phase_manager), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: Lf

        Lf = self%latent_heat_fusion

    end subroutine calc_latent_heat_fusion

    subroutine calc_latent_heat_vaporization(self, state, Lv, tangent)
        implicit none (type, external)
        class(type_phase_manager), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: Lv
        !> \((\partial L_v/\partial p_w,\partial L_v/\partial T)\); overwritten on exit when present
        real(real64), intent(inout), optional :: tangent(2)

        if (present(tangent)) then
            ! The latent heat is a function of the temperature alone.
            tangent(tangent_pressure) = 0.0_real64
            call self%evap%calc_latent_heat_vaporization(state, Lv, tangent(tangent_temperature))
        else
            call self%evap%calc_latent_heat_vaporization(state, Lv)
        end if

    end subroutine calc_latent_heat_vaporization

    subroutine calc_saturation_pressure(self, state, saturation_pressure, is_saturated, tangent)
        implicit none (type, external)
        class(type_phase_manager), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: saturation_pressure
        logical, intent(inout) :: is_saturated
        !> \((\partial p_{sat}/\partial p_w,\partial p_{sat}/\partial T)\); overwritten on exit when present
        real(real64), intent(inout), optional :: tangent(2)

        call self%fusion%calc_saturation_pressure(state, saturation_pressure, is_saturated, tangent)
    end subroutine calc_saturation_pressure

    !> Keep the saturation pressure of the ice-free states of one porosity.
    subroutine hold_unfrozen_saturation(self, porosity)
        implicit none (type, external)
        class(type_phase_manager), intent(inout) :: self
        real(real64), intent(in) :: porosity

        call self%fusion%hold_unfrozen_saturation(porosity)
    end subroutine hold_unfrozen_saturation

    subroutine deriv_pressure_ice_water(self, state, deriv)
        implicit none (type, external)
        class(type_phase_manager), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: deriv

        call self%fusion%deriv_pressure_ice_water(state, deriv)

    end subroutine deriv_pressure_ice_water

    !> C1 cubic Hermite weight: 1 when x<=0, smoothly decays to 0 at x=delta.
    pure function smooth_weight(x, delta) result(w)
        implicit none (type, external)
        real(real64), intent(in) :: x, delta
        real(real64) :: w, t

        if (x <= 0.0_real64) then
            w = 1.0_real64
        else if (x >= delta) then
            w = 0.0_real64
        else
            t = x / delta
            w = 1.0_real64 - t * t * (3.0_real64 - 2.0_real64 * t)
        end if
    end function smooth_weight

end module models_phase_change_manager
