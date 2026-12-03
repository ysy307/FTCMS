!>
!> @brief Implementation of GCC models.
!>
!> This submodule implements the methods for calculating suction and its derivatives
!> for both non-segregation and segregation GCC models.
!> Calculations are performed in Pascal [Pa].
!>
submodule(models_phase_change_gcc) gcc_base
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use :: constitutive_laws, only:FREEZING_SUCTION, FREEZING_SUCTION_SEGREGATION
    use :: core_constants_ids, only: GCC_TYPES_NON_SEGREGATION, GCC_TYPES_SEGREGATION
    implicit none (type, external)

    real(real64), parameter :: MAX_REASONABLE_DENSITY = 1.0e6_real64

contains

    !>
    !> @brief Initialize the GCC holder object.
    !>
    module subroutine initialize_holder_gccs(self, material_id, config, water, ice)
        implicit none (type, external)
        class(holder_gccs), intent(inout) :: self
        integer(int32), intent(in) :: material_id
        class(type_config_gcc), intent(in) :: config
        type(type_iapws97), target, intent(in) :: water
        type(type_iapws06), target, intent(in) :: ice
        integer(int32) :: model

        call config%get_values(gcc_model=model)

        select case (model)
        case (GCC_TYPES_NON_SEGREGATION)
            allocate (type_gcc_non_segregation :: self%p)
        case (GCC_TYPES_SEGREGATION)
            allocate (type_gcc_segregation :: self%p)
        end select

        if (allocated(self%p)) then
            call self%p%initialize(material_id, water, ice)
        end if
    end subroutine initialize_holder_gccs

    ! --------------------------------------------------------------------------
    ! Holder Wrapper Methods
    ! --------------------------------------------------------------------------

    pure module subroutine calc_holder(self, state, suction)
        implicit none (type, external)
        class(holder_gccs), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: suction
        if (allocated(self%p)) then
            call self%p%calc(state, suction)
        else
            suction = 0.0_real64
        end if
    end subroutine calc_holder

    pure module subroutine deriv_temperature_holder(self, state, deriv)
        implicit none (type, external)
        class(holder_gccs), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: deriv
        if (allocated(self%p)) then
            call self%p%deriv_temperature(state, deriv)
        else
            deriv = 0.0_real64
        end if
    end subroutine deriv_temperature_holder

    pure module subroutine deriv_pressure_holder(self, state, deriv)
        implicit none (type, external)
        class(holder_gccs), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: deriv
        if (allocated(self%p)) then
            call self%p%deriv_pressure(state, deriv)
        else
            deriv = 0.0_real64
        end if
    end subroutine deriv_pressure_holder

    pure module subroutine calc_with_slopes_holder(self, state, suction, dsuction_dP, dsuction_dT)
        implicit none (type, external)
        class(holder_gccs), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: suction, dsuction_dP, dsuction_dT

        if (allocated(self%p)) then
            call self%p%calc_with_slopes(state, suction, dsuction_dP, dsuction_dT)
        else
            suction = 0.0_real64
            dsuction_dP = 0.0_real64
            dsuction_dT = 0.0_real64
        end if
    end subroutine calc_with_slopes_holder

    pure module subroutine calc_with_slopes_abst_gcc(self, state, suction, dsuction_dP, dsuction_dT)
        implicit none (type, external)
        class(abst_gcc), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: suction, dsuction_dP, dsuction_dT

        call self%calc(state, suction)
        call self%deriv_pressure(state, dsuction_dP)
        call self%deriv_temperature(state, dsuction_dT)
    end subroutine calc_with_slopes_abst_gcc

    !>
    !> @brief Initialize the abstract GCC base.
    !>
    module subroutine initialize_abst_gcc(self, material_id, water, ice)
        implicit none (type, external)
        class(abst_gcc), intent(inout) :: self
        integer(int32), intent(in) :: material_id
        type(type_iapws97), target, intent(in) :: water
        type(type_iapws06), target, intent(in) :: ice

        self%material_id = material_id
        call self%set_iapws(water, ice)

        call self%mark_initialized()
    end subroutine initialize_abst_gcc

    ! ==========================================================================
    ! Non-Segregation Implementation
    ! ==========================================================================

    pure module subroutine calc_gcc_nonseg(self, state, suction)
        implicit none (type, external)
        class(type_gcc_non_segregation), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: suction

        logical :: usable
        real(real64) :: temperature_K, rho_water

        call self%nonseg_state(state, temperature_K, rho_water, usable)
        if (.not. usable) then
            suction = 0.0_real64
            return
        end if
        ! Keep the signed equilibrium suction above melting. The phase split
        ! selects the binding matric/freezing potential itself; clipping here
        ! makes its smooth maximum create ice in warm, nearly saturated soil.
        call FREEZING_SUCTION%evaluate(lf, Tf0_K, max(temperature_K, 1.0_real64), rho_water, suction)
    end subroutine calc_gcc_nonseg

    !> The suction and both its slopes from one reading of the state.
    pure module subroutine calc_with_slopes_gcc_nonseg(self, state, suction, dsuction_dP, dsuction_dT)
        implicit none (type, external)
        class(type_gcc_non_segregation), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: suction, dsuction_dP, dsuction_dT

        logical :: usable
        real(real64) :: temperature_K, rho_water, drho_dP, drho_dT, slopes(2), same

        suction = 0.0_real64
        dsuction_dP = 0.0_real64
        dsuction_dT = 0.0_real64
        call self%nonseg_state(state, temperature_K, rho_water, usable)
        if (.not. usable) return
        call self%calc_drho_water_dP(state, drho_dP)
        call self%calc_drho_water_dT(state, drho_dT)
        call FREEZING_SUCTION%evaluate(lf, Tf0_K, max(temperature_K, 1.0_real64), rho_water, suction)
        call FREEZING_SUCTION%evaluate_tangent(lf, Tf0_K, max(temperature_K, 1.0_real64), [0.0_real64, 1.0_real64], &
                                               rho_water, [drho_dP, drho_dT], same, slopes)
        dsuction_dP = slopes(1)
        ! Below 1 K the suction is held at its 1 K value.
        if (temperature_K > 1.0_real64) dsuction_dT = slopes(2)
    end subroutine calc_with_slopes_gcc_nonseg

    !> The absolute temperature and the liquid density the non-segregated
    !> suction is evaluated at, and whether they are usable.
    pure module subroutine nonseg_state(self, state, temperature_K, rho_water, usable)
        implicit none (type, external)
        class(type_gcc_non_segregation), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: temperature_K, rho_water
        logical, intent(inout) :: usable

        real(real64) :: temperature

        call state%get(temperature=temperature)
        call self%shift_temperature_absolute(temperature, temperature_K)
        call self%calc_rho_water(state, rho_water)
        usable = ieee_is_finite(temperature) .and. ieee_is_finite(temperature_K) .and. &
                       ieee_is_finite(rho_water) .and. abs(rho_water) <= MAX_REASONABLE_DENSITY
    end subroutine nonseg_state

    pure module subroutine deriv_temp_gcc_nonseg(self, state, suction_derivative)
        implicit none (type, external)
        class(type_gcc_non_segregation), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: suction_derivative

        logical :: usable
        real(real64) :: temperature_K, rho_water, drho_dT, suction, dsuction(1)

        suction_derivative = 0.0_real64
        call self%nonseg_state(state, temperature_K, rho_water, usable)
        if (.not. usable) return
        ! Below 1 K the suction is held at its 1 K value.
        if (temperature_K <= 1.0_real64) return
        ! The liquid density is a function of the temperature too.
        call self%calc_drho_water_dT(state, drho_dT)
        call FREEZING_SUCTION%evaluate_tangent(lf, Tf0_K, temperature_K, [1.0_real64], rho_water, [drho_dT], &
                                               suction, dsuction)
        suction_derivative = dsuction(1)
    end subroutine deriv_temp_gcc_nonseg

    pure module subroutine deriv_pres_gcc_nonseg(self, state, suction_derivative)
        implicit none (type, external)
        class(type_gcc_non_segregation), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: suction_derivative

        logical :: usable
        real(real64) :: temperature_K, rho_water, drho_dP, suction, dsuction(1)

        suction_derivative = 0.0_real64
        call self%nonseg_state(state, temperature_K, rho_water, usable)
        if (.not. usable) return
        ! The pressure reaches the suction only through the liquid density,
        ! which is held at atmospheric pressure for a negative gauge pressure.
        call self%calc_drho_water_dP(state, drho_dP)
        call FREEZING_SUCTION%evaluate_tangent(lf, Tf0_K, max(temperature_K, 1.0_real64), [0.0_real64], rho_water, [drho_dP], &
                                               suction, dsuction)
        suction_derivative = dsuction(1)
    end subroutine deriv_pres_gcc_nonseg

    module subroutine deriv2_temp_gcc_nonseg(self, state, suction_derivative)
        implicit none (type, external)
        class(type_gcc_non_segregation), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: suction_derivative

        logical :: usable
        real(real64) :: temperature_K, rho_water

        suction_derivative = 0.0_real64
        call self%nonseg_state(state, temperature_K, rho_water, usable)
        if (.not. usable) return
        suction_derivative = lf * rho_water / max(temperature_K, 1.0_real64)**2
    end subroutine deriv2_temp_gcc_nonseg

    module subroutine deriv_pressure_ice_water_abst_gcc(self, state, deriv)
        implicit none (type, external)
        class(abst_gcc), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: deriv

        ! Non-segregation model: dP_ice/dP_w = 0
        deriv = 0.0_real64
    end subroutine deriv_pressure_ice_water_abst_gcc

    ! ==========================================================================
    ! Segregation Implementation
    ! ==========================================================================

    pure module subroutine calc_gcc_seg(self, state, suction)
        implicit none (type, external)
        class(type_gcc_segregation), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: suction

        logical :: usable
        real(real64) :: temperature, pressure, temperature_K, rho_water, rho_ice

        suction = 0.0_real64
        call self%seg_state(state, temperature, pressure, temperature_K, rho_water, rho_ice, usable)
        if (.not. usable) return
        if (temperature > Tf0) return
        call FREEZING_SUCTION_SEGREGATION%evaluate(lf, Tf0_K, pressure, max(temperature_K, 1.0_real64), rho_water, rho_ice, &
                                                   suction)
    end subroutine calc_gcc_seg

    !> The state the segregated suction is evaluated at, and whether it is usable.
    pure module subroutine seg_state(self, state, temperature, pressure, temperature_K, rho_water, rho_ice, usable)
        implicit none (type, external)
        class(type_gcc_segregation), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: temperature, pressure, temperature_K, rho_water, rho_ice
        logical, intent(inout) :: usable

        call state%get(temperature=temperature)
        call state%get(pressure=pressure)
        call self%shift_temperature_absolute(temperature, temperature_K)
        call self%calc_rho_water(state, rho_water)
        call self%calc_rho_ice(state, rho_ice)
        usable = ieee_is_finite(temperature) .and. ieee_is_finite(temperature_K) .and. &
                    ieee_is_finite(pressure) .and. ieee_is_finite(rho_water) .and. ieee_is_finite(rho_ice) .and. &
                    abs(rho_water) <= MAX_REASONABLE_DENSITY .and. abs(rho_ice) <= MAX_REASONABLE_DENSITY
    end subroutine seg_state

    pure module subroutine deriv_temp_gcc_seg(self, state, suction_derivative)
        implicit none (type, external)
        class(type_gcc_segregation), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: suction_derivative

        logical :: usable
        real(real64) :: temperature, pressure, temperature_K, rho_water, rho_ice
        real(real64) :: drho_water_dT, drho_ice_dT, suction, dsuction(1)

        suction_derivative = 0.0_real64
        call self%seg_state(state, temperature, pressure, temperature_K, rho_water, rho_ice, usable)
        if (.not. usable) return
        if (temperature > Tf0 .or. temperature_K <= 1.0_real64) return
        call self%calc_drho_water_dT(state, drho_water_dT)
        call self%calc_drho_ice_dT(state, drho_ice_dT)
        call FREEZING_SUCTION_SEGREGATION%evaluate_tangent(lf, Tf0_K, pressure, [0.0_real64], temperature_K, [1.0_real64], &
                                                           rho_water, [drho_water_dT], rho_ice, [drho_ice_dT], &
                                                           suction, dsuction)
        suction_derivative = dsuction(1)
    end subroutine deriv_temp_gcc_seg

    pure module subroutine deriv_pres_gcc_seg(self, state, suction_derivative)
        implicit none (type, external)
        class(type_gcc_segregation), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: suction_derivative

        logical :: usable
        real(real64) :: temperature, pressure, temperature_K, rho_water, rho_ice
        real(real64) :: drho_water_dP, drho_ice_dP, suction, dsuction(1)

        ! Nonzero only in the frozen state: the suction is fixed at 0 when unfrozen.
        suction_derivative = 0.0_real64
        call self%seg_state(state, temperature, pressure, temperature_K, rho_water, rho_ice, usable)
        if (.not. usable) return
        if (temperature > Tf0) return
        call self%calc_drho_water_dP(state, drho_water_dP)
        call self%calc_drho_ice_dP(state, drho_ice_dP)
        call FREEZING_SUCTION_SEGREGATION%evaluate_tangent(lf, Tf0_K, pressure, [1.0_real64], max(temperature_K, 1.0_real64), &
                                                           [0.0_real64], rho_water, [drho_water_dP], rho_ice, [drho_ice_dP], &
                                                           suction, dsuction)
        suction_derivative = dsuction(1)
    end subroutine deriv_pres_gcc_seg

    module subroutine deriv2_temp_gcc_seg(self, state, suction_derivative)
        implicit none (type, external)
        class(type_gcc_segregation), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: suction_derivative

        logical :: usable
        real(real64) :: temperature, pressure, temperature_K, rho_water, rho_ice

        suction_derivative = 0.0_real64
        call self%seg_state(state, temperature, pressure, temperature_K, rho_water, rho_ice, usable)
        if (.not. usable) return
        if (temperature <= Tf0) suction_derivative = lf * rho_ice / max(temperature_K, 1.0_real64)**2
    end subroutine deriv2_temp_gcc_seg

    module subroutine deriv_pressure_ice_water_seg(self, state, deriv)
        implicit none (type, external)
        class(type_gcc_segregation), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: deriv

        logical :: usable
        real(real64) :: temperature, pressure, temperature_K, rho_water, rho_ice

        deriv = 0.0_real64
        call self%seg_state(state, temperature, pressure, temperature_K, rho_water, rho_ice, usable)
        if (.not. usable) return
        if (temperature <= Tf0) deriv = rho_ice / rho_water
    end subroutine deriv_pressure_ice_water_seg

end submodule gcc_base
