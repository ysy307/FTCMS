!> Base module for constitutive modeling
!>
!> Connects state variables to thermodynamic property models (e.g., IAPWS).
module physics_constitutive_base
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use :: iapws, only:type_iapws97, type_iapws06, type_iapws_property
    use :: module_core, only:type_state
    use :: constitutive_constants, only:TtoK => celsius_to_kelvin, &
        P_atm => standard_atmospheric_pressure, &
        reference_water_density, &
        water_triple_point_temperature, &
        water_critical_point_temperature
    implicit none (type, external)
    private

    public :: abst_constitutive
    public :: type_iapws_wrapper

    !> Lowest temperature [K] at which the bundled IAPWS-97 implementation
    !> still resolves a liquid (Region 1) state instead of reporting the
    !> region as invalid; see get_region_iapws97 in
    !> third_party/IAPWS/src/iapws97/iapws97_base.F90. This is the actual
    !> validity floor of the library's Region 1 branch, well below the
    !> triple point, and covers the supercooled liquid water that persists
    !> in unfrozen pore films below 0 degC.
    real(real64), parameter :: iapws97_liquid_min_temperature = 243.15_real64

    real(real64), parameter :: min_vapor_density = 1.0e-8_real64

    !> Abstract base type for constitutive models
    type, abstract :: abst_constitutive
        private
        !> The IAPWS-97 water and IAPWS-06 ice formulations, held by value.
        type(type_iapws97) :: water
        type(type_iapws06) :: ice
        logical :: has_water = .false.
        logical :: has_ice = .false.
        !> Initialization status flag
        logical :: initialized = .false.
    contains
        ! ---- Algorithm / Operation ----
        !> Shift temperature to absolute scale
        procedure, pass(self), public :: shift_temperature_absolute => shift_temperature_absolute_abst_constitutive
        !> Shift pressure to absolute scale
        procedure, pass(self), public :: shift_pressure_absolute => shift_pressure_absolute_abst_constitutive
        !> Calculate liquid water density
        procedure, pass(self), public :: calc_rho_water => calc_rho_water_abst_constitutive
        !> Calculate temperature derivative of water density
        procedure, pass(self), public :: calc_drho_water_dT => calc_drho_water_dT_abst_constitutive
        !> Calculate pressure derivative of water density
        procedure, pass(self), public :: calc_drho_water_dP => calc_drho_water_dP_abst_constitutive
        !> Calculate specific heat capacity of water
        procedure, pass(self), public :: calc_cp_water => calc_cp_water_abst_constitutive
        procedure, pass(self), public :: calc_dcp_water_dT => calc_dcp_water_dT_abst_constitutive
        procedure, pass(self), public :: calc_dcp_water_dP => calc_dcp_water_dP_abst_constitutive
        !> Calculate ice density
        procedure, pass(self), public :: calc_rho_ice => calc_rho_ice_abst_constitutive
        !> Calculate temperature derivative of ice density
        procedure, pass(self), public :: calc_drho_ice_dT => calc_drho_ice_dT_abst_constitutive
        !> Calculate pressure derivative of ice density
        procedure, pass(self), public :: calc_drho_ice_dP => calc_drho_ice_dP_abst_constitutive
        !> Calculate specific heat capacity of ice
        procedure, pass(self), public :: calc_cp_ice => calc_cp_ice_abst_constitutive
        procedure, pass(self), public :: calc_dcp_ice_dT => calc_dcp_ice_dT_abst_constitutive
        procedure, pass(self), public :: calc_dcp_ice_dP => calc_dcp_ice_dP_abst_constitutive
        !> Both derivatives of a heat capacity together
        procedure, pass(self), public :: calc_dcp_water => calc_dcp_water_abst_constitutive
        procedure, pass(self), public :: calc_dcp_ice => calc_dcp_ice_abst_constitutive
        !> Calculate vapor density based on relative humidity
        procedure, pass(self), public :: calc_rho_vapor => calc_rho_vapor_abst_constitutive
        !> Calculate temperature derivative of vapor density
        procedure, pass(self), public :: calc_drho_vapor_dT => calc_drho_vapor_dT_abst_constitutive
        !> Calculate pressure derivative of vapor density
        procedure, pass(self), public :: calc_drho_vapor_dP => calc_drho_vapor_dP_abst_constitutive
        !> Calculate saturation vapor density
        procedure, pass(self), public :: calc_rho_vapor_saturation => calc_rho_vapor_saturation_abst_constitutive
        !> Calculate temperature derivative of saturation vapor density
        procedure, pass(self), public :: calc_drho_vapor_saturation_dT => calc_drho_vapor_saturation_dT_abst_constitutive
        !> Calculate pressure derivative of saturation vapor density
        procedure, pass(self), public :: calc_drho_vapor_saturation_dP => calc_drho_vapor_saturation_dP_abst_constitutive
        !> Calculate specific heat capacity of vapor
        procedure, pass(self), public :: calc_cp_vapor => calc_cp_vapor_abst_constitutive
        procedure, pass(self), public :: calc_dcp_vapor_dT => calc_dcp_vapor_dT_abst_constitutive
        procedure, pass(self), public :: calc_latent_heat_saturation => calc_latent_heat_saturation_abst_constitutive
        procedure, pass(self), public :: calc_dlatent_heat_saturation_dT => calc_dlatent_heat_saturation_dT_abst_constitutive
        !> Latent heat of vaporization at a state's temperature
        procedure, pass(self), public :: calc_latent_heat => calc_latent_heat_abst_constitutive

        ! ---- Inquiry ----
        !> Check if the model is initialized
        procedure, pass(self), public :: is_initialized => is_initialized_abst_constitutive

        ! ---- Getter ----
        ! ---- Lifecycle ----
        procedure, pass(self), public, non_overridable :: set_iapws => set_iapws_abst_constitutive
        procedure, pass(self), public, non_overridable :: mark_initialized => mark_initialized_abst_constitutive
        ! ---- Algorithm ----
        !> Record the IAPWS properties at a state's temperature and pressure on the state.
        procedure, pass(self), public :: fill_properties => fill_properties_abst_constitutive
        ! ---- Inquiry ----
        procedure, pass(self), public, non_overridable :: has_iapws => has_iapws_abst_constitutive
        procedure, pass(self), public, non_overridable :: has_ice_iapws => has_ice_iapws_abst_constitutive
        procedure, pass(self), private :: phase_value
        procedure, pass(self), private :: saturation_value
        !> Retrieve absolute temperature and pressure from state
        procedure, pass(self), private :: get_thermo_state_TP
        !> Retrieve absolute temperature from state
        procedure, pass(self), private :: get_thermo_state_T

    end type abst_constitutive

    !> Concrete implementation using IAPWS models
    type, extends(abst_constitutive) :: type_iapws_wrapper
    contains
        ! ---- Lifecycle ----
        !> Initialize the IAPWS wrapper
        procedure, public :: initialize => initialize_iapws_wrapper
    end type type_iapws_wrapper

    ! The phase properties a state records, in this order: liquid water, then ice.
    integer(int32), parameter :: WATER_RHO = 1, WATER_DRHO_DT = 2, WATER_DRHO_DP = 3, WATER_CP = 4, &
                          ICE_RHO = 5, ICE_DRHO_DT = 6, ICE_DRHO_DP = 7, ICE_CP = 8, NUM_PHASE_PROPERTIES = 8
    ! The saturation properties a state records, all from one IAPWS-97 evaluation.
    integer(int32), parameter :: SATURATION_RHO = 1, SATURATION_DRHO_DT = 2, SATURATION_DRHO_DP = 3, &
                          SATURATION_DENSITY_DT = 4, SATURATION_CP = 5, SATURATION_LATENT_HEAT = 6, &
                          SATURATION_DLATENT_HEAT_DT = 7, NUM_SATURATION_PROPERTIES = 7
    !> \(c_w\) outside the IAPWS-97 liquid region, J/(kg K).
    real(real64), parameter :: reference_water_specific_heat = 4181.3_real64

contains

    pure logical function is_valid_iapws97_liquid_state(T_K, P_abs)
        implicit none (type, external)
        real(real64), intent(in) :: T_K
        real(real64), intent(in) :: P_abs

        is_valid_iapws97_liquid_state = .false.
        if (.not. ieee_is_finite(T_K) .or. .not. ieee_is_finite(P_abs)) return
        if (T_K < iapws97_liquid_min_temperature) return
        if (T_K > water_critical_point_temperature) return
        if (P_abs < 1.0e3_real64) return
        if (P_abs > 1.0e8_real64) return
        is_valid_iapws97_liquid_state = .true.
    end function is_valid_iapws97_liquid_state

    !> Shift temperature from Celsius to Kelvin
    !>
    !> Mathematical definition:
    !> - \( T = T_C + 273.15 \)
    !>
    !> Assumptions:
    !> - None
    !>
    !> Numerical guarantee:
    !> - Exact conversion
    !>
    !> Computational complexity:
    !> - Memory: \(O(1)\)
    !> - Arithmetic: \(O(1)\)
    !>
    !> Failure behavior:
    !> - Returns without error
    pure subroutine shift_temperature_absolute_abst_constitutive(self, temperature_degree, temperature_K)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Temperature in Celsius
        !> Not modified
        real(real64), intent(in) :: temperature_degree
        !> Temperature in Kelvin
        !> Overwritten on exit
        real(real64), intent(inout) :: temperature_K

        temperature_K = temperature_degree + TtoK
    end subroutine shift_temperature_absolute_abst_constitutive

    !> Shift pressure from gauge to absolute
    !>
    !> Mathematical definition:
    !> - \( P = P_{atm} + P_{gauge} \) if \( P_{gauge} \ge 0 \)
    !> - \( P = P_{atm} \) if \( P_{gauge} < 0 \)
    !>
    !> Assumptions:
    !> - Negative gauge pressure implies atmospheric conditions
    !>
    !> Numerical guarantee:
    !> - Exact conversion bounded by \( P_{atm} \)
    !>
    !> Computational complexity:
    !> - Memory: \(O(1)\)
    !> - Arithmetic: \(O(1)\)
    !>
    !> Failure behavior:
    !> - Returns without error
    pure subroutine shift_pressure_absolute_abst_constitutive(self, pressure_gauge, pressure_absolute)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Gauge pressure in Pascals
        !> Not modified
        real(real64), intent(in) :: pressure_gauge
        !> Absolute pressure in Pascals
        !> Overwritten on exit
        real(real64), intent(inout) :: pressure_absolute

        if (pressure_gauge < 0.0_real64) then
            pressure_absolute = P_atm
        else
            pressure_absolute = P_atm + pressure_gauge
        end if
    end subroutine shift_pressure_absolute_abst_constitutive

    !> Get thermodynamic temperature and pressure
    !>
    !> Mathematical definition:
    !> - Extracts temperature and pressure from state object and converts to absolute
    !>
    !> Assumptions:
    !> - Fallback values used if state variables are not set
    !>
    !> Numerical guarantee:
    !> - No theoretical error bound available
    !>
    !> Computational complexity:
    !> - Memory: \(O(1)\)
    !> - Arithmetic: \(O(1)\)
    !>
    !> Failure behavior:
    !> - Returns without error
    pure subroutine get_thermo_state_TP(self, state, T_K, P_abs, held)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state
        !> Not modified
        type(type_state), intent(in) :: state
        !> Temperature in Kelvin
        !> Overwritten on exit
        real(real64), intent(inout) :: T_K
        !> Absolute pressure in Pascals
        !> Overwritten on exit
        real(real64), intent(inout) :: P_abs
        !> Whether the pressure is held at the atmospheric one and does not follow \(p_w\),
        !> as it is for a suction and for an unset pressure
        !> Overwritten on exit
        logical, intent(inout) :: held

        real(real64) :: press_g

        call self%get_thermo_state_T(state, T_K)
        P_abs = P_atm
        held = .true.
        if (.not. state%has_pressure()) return
        call state%get(pressure=press_g)
        held = press_g < 0.0_real64
        call self%shift_pressure_absolute(press_g, P_abs)
    end subroutine get_thermo_state_TP

    !> Get thermodynamic temperature
    !>
    !> Mathematical definition:
    !> - Extracts temperature from state object and converts to absolute
    !>
    !> Assumptions:
    !> - Fallback value used if state variable is not set
    !>
    !> Numerical guarantee:
    !> - No theoretical error bound available
    !>
    !> Computational complexity:
    !> - Memory: \(O(1)\)
    !> - Arithmetic: \(O(1)\)
    !>
    !> Failure behavior:
    !> - Returns without error
    pure subroutine get_thermo_state_T(self, state, T_K)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state
        !> Not modified
        type(type_state), intent(in) :: state
        !> Temperature in Kelvin
        !> Overwritten on exit
        real(real64), intent(inout) :: T_K

        real(real64) :: temp_c
        logical :: is_set

        is_set = state%has_temperature()
        if (is_set) then
            call state%get(temperature=temp_c)
            call self%shift_temperature_absolute(temp_c, T_K)
        else
            T_K = 273.15_real64
        end if
    end subroutine get_thermo_state_T

    !> Calculate liquid water density
    !>
    !> Mathematical definition:
    !> - Uses IAPWS-97 formulation
    !>
    !> Assumptions:
    !> - IAPWS-97 also governs the supercooled liquid down to
    !>   iapws97_liquid_min_temperature (243.15 K), covering the unfrozen
    !>   water that persists in pore films below 0 degC; only outside that
    !>   range does the model fall back to a fixed reference value.
    !>
    !> Numerical guarantee:
    !> - Defined by IAPWS-97 standard
    !>
    !> Computational complexity:
    !> - Memory: \(O(1)\)
    !> - Arithmetic: \(O(1)\)
    !>
    !> Failure behavior:
    !> - Returns without error
    pure subroutine calc_rho_water_abst_constitutive(self, state, density)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state
        !> Not modified
        type(type_state), intent(in) :: state
        !> Density
        !> Overwritten on exit
        real(real64), intent(inout) :: density

        density = self%phase_value(state, WATER_RHO)
    end subroutine calc_rho_water_abst_constitutive

    !> Calculate temperature derivative of water density
    !>
    !> Mathematical definition:
    !> - \(\frac{\partial \rho}{\partial T}\)
    !>
    !> Assumptions:
    !> - IAPWS-97 also governs the supercooled liquid down to
    !>   iapws97_liquid_min_temperature (243.15 K); only outside that range
    !>   does the model fall back to a fixed (zero) tangent.
    !>
    !> Numerical guarantee:
    !> - Defined by IAPWS-97 standard
    !>
    !> Computational complexity:
    !> - Memory: \(O(1)\)
    !> - Arithmetic: \(O(1)\)
    !>
    !> Failure behavior:
    !> - Returns without error
    pure subroutine calc_drho_water_dT_abst_constitutive(self, state, deriv_density)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state
        !> Not modified
        type(type_state), intent(in) :: state
        !> Density derivative w.r.t temperature
        !> Overwritten on exit
        real(real64), intent(inout) :: deriv_density

        deriv_density = self%phase_value(state, WATER_DRHO_DT)
    end subroutine calc_drho_water_dT_abst_constitutive

    !> Calculate pressure derivative of water density
    !>
    !> Mathematical definition:
    !> - \(\frac{\partial \rho}{\partial P}\)
    !>
    !> Assumptions:
    !> - IAPWS-97 also governs the supercooled liquid down to
    !>   iapws97_liquid_min_temperature (243.15 K); only outside that range
    !>   does the model fall back to a fixed (zero) tangent.
    !>
    !> Numerical guarantee:
    !> - Defined by IAPWS-97 standard
    !>
    !> Computational complexity:
    !> - Memory: \(O(1)\)
    !> - Arithmetic: \(O(1)\)
    !>
    !> Failure behavior:
    !> - Returns without error
    pure subroutine calc_drho_water_dP_abst_constitutive(self, state, deriv_density)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state
        !> Not modified
        type(type_state), intent(in) :: state
        !> Density derivative w.r.t pressure
        !> Overwritten on exit
        real(real64), intent(inout) :: deriv_density

        deriv_density = self%phase_value(state, WATER_DRHO_DP)
    end subroutine calc_drho_water_dP_abst_constitutive

    !> Calculate specific heat capacity of water
    !>
    !> Mathematical definition:
    !> - Uses IAPWS-97 formulation
    !>
    !> Assumptions:
    !> - IAPWS-97 also governs the supercooled liquid down to
    !>   iapws97_liquid_min_temperature (243.15 K); only outside that range
    !>   does the model fall back to a fixed reference value.
    !>
    !> Numerical guarantee:
    !> - Defined by IAPWS-97 standard
    !>
    !> Computational complexity:
    !> - Memory: \(O(1)\)
    !> - Arithmetic: \(O(1)\)
    !>
    !> Failure behavior:
    !> - Returns without error
    pure subroutine calc_cp_water_abst_constitutive(self, state, cp)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state
        !> Not modified
        type(type_state), intent(in) :: state
        !> Specific heat capacity
        !> Overwritten on exit
        real(real64), intent(inout) :: cp

        cp = self%phase_value(state, WATER_CP)
    end subroutine calc_cp_water_abst_constitutive

    !> Temperature derivative of the specific heat of water.
    !>
    !> \[ \left(\frac{\partial c_p}{\partial T}\right)_P \]
    !>
    !> Assumptions: the same IAPWS-97 range as `calc_cp_water`; outside it the
    !> specific heat is a fixed reference value, so the derivative is zero.
    !> Numerical guarantees: defined by the IAPWS-97 Gibbs function.
    !> Computational complexity: \(O(1)\) memory and arithmetic.
    !> Failure behavior: returns without error.
    subroutine calc_dcp_water_dT_abst_constitutive(self, state, deriv_cp)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state; not modified
        type(type_state), intent(in) :: state
        !> \(\partial c_p/\partial T\), J/(kg K2); overwritten on exit
        real(real64), intent(inout) :: deriv_cp

        real(real64) :: unused

        call self%calc_dcp_water(state, deriv_cp, unused)
    end subroutine calc_dcp_water_dT_abst_constitutive

    !> Pore-pressure derivative of the specific heat of water.
    !>
    !> \[ \left(\frac{\partial c_p}{\partial p_w}\right)_T \]
    !>
    !> Assumptions: as `calc_dcp_water_dT`; the property is evaluated at
    !> atmospheric pressure while the gauge pressure is negative (see
    !> `shift_pressure_absolute`), where the derivative is therefore zero.
    !> Numerical guarantees: defined by the IAPWS-97 Gibbs function.
    !> Computational complexity: \(O(1)\) memory and arithmetic.
    !> Failure behavior: returns without error.
    subroutine calc_dcp_water_dP_abst_constitutive(self, state, deriv_cp)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state; not modified
        type(type_state), intent(in) :: state
        !> \(\partial c_p/\partial p_w\), J/(kg K Pa); overwritten on exit
        real(real64), intent(inout) :: deriv_cp

        real(real64) :: unused

        call self%calc_dcp_water(state, unused, deriv_cp)
    end subroutine calc_dcp_water_dP_abst_constitutive

    !> Calculate ice density
    !>
    !> Mathematical definition:
    !> - Uses IAPWS-06 formulation
    !>
    !> Assumptions:
    !> - None
    !>
    !> Numerical guarantee:
    !> - Defined by IAPWS-06 standard
    !>
    !> Computational complexity:
    !> - Memory: \(O(1)\)
    !> - Arithmetic: \(O(1)\)
    !>
    !> Failure behavior:
    !> - Returns without error
    pure subroutine calc_rho_ice_abst_constitutive(self, state, density)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state
        !> Not modified
        type(type_state), intent(in) :: state
        !> Density
        !> Overwritten on exit
        real(real64), intent(inout) :: density

        density = self%phase_value(state, ICE_RHO)
    end subroutine calc_rho_ice_abst_constitutive

    !> Calculate temperature derivative of ice density
    !>
    !> Mathematical definition:
    !> - \(\frac{\partial \rho}{\partial T}\)
    !>
    !> Assumptions:
    !> - None
    !>
    !> Numerical guarantee:
    !> - Defined by IAPWS-06 standard
    !>
    !> Computational complexity:
    !> - Memory: \(O(1)\)
    !> - Arithmetic: \(O(1)\)
    !>
    !> Failure behavior:
    !> - Returns without error
    pure subroutine calc_drho_ice_dT_abst_constitutive(self, state, deriv_density)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state
        !> Not modified
        type(type_state), intent(in) :: state
        !> Density derivative w.r.t temperature
        !> Overwritten on exit
        real(real64), intent(inout) :: deriv_density

        deriv_density = self%phase_value(state, ICE_DRHO_DT)
    end subroutine calc_drho_ice_dT_abst_constitutive

    !> Calculate pressure derivative of ice density
    !>
    !> Mathematical definition:
    !> - \(\frac{\partial \rho}{\partial P}\)
    !>
    !> Assumptions:
    !> - None
    !>
    !> Numerical guarantee:
    !> - Defined by IAPWS-06 standard
    !>
    !> Computational complexity:
    !> - Memory: \(O(1)\)
    !> - Arithmetic: \(O(1)\)
    !>
    !> Failure behavior:
    !> - Returns without error
    pure subroutine calc_drho_ice_dP_abst_constitutive(self, state, deriv_density)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state
        !> Not modified
        type(type_state), intent(in) :: state
        !> Density derivative w.r.t pressure
        !> Overwritten on exit
        real(real64), intent(inout) :: deriv_density

        deriv_density = self%phase_value(state, ICE_DRHO_DP)
    end subroutine calc_drho_ice_dP_abst_constitutive

    !> Calculate specific heat capacity of ice
    !>
    !> Mathematical definition:
    !> - Uses IAPWS-06 formulation
    !>
    !> Assumptions:
    !> - None
    !>
    !> Numerical guarantee:
    !> - Defined by IAPWS-06 standard
    !>
    !> Computational complexity:
    !> - Memory: \(O(1)\)
    !> - Arithmetic: \(O(1)\)
    !>
    !> Failure behavior:
    !> - Returns without error
    pure subroutine calc_cp_ice_abst_constitutive(self, state, cp)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state
        !> Not modified
        type(type_state), intent(in) :: state
        !> Specific heat capacity
        !> Overwritten on exit
        real(real64), intent(inout) :: cp

        cp = self%phase_value(state, ICE_CP)
    end subroutine calc_cp_ice_abst_constitutive

    !> Temperature derivative of the specific heat of ice.
    !>
    !> \[ \left(\frac{\partial c_p}{\partial T}\right)_P \]
    !>
    !> Assumptions: none beyond the IAPWS-06 Ih formulation.
    !> Numerical guarantees: defined by the IAPWS-06 Gibbs function.
    !> Computational complexity: \(O(1)\) memory and arithmetic.
    !> Failure behavior: returns without error.
    subroutine calc_dcp_ice_dT_abst_constitutive(self, state, deriv_cp)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state; not modified
        type(type_state), intent(in) :: state
        !> \(\partial c_p/\partial T\), J/(kg K2); overwritten on exit
        real(real64), intent(inout) :: deriv_cp

        real(real64) :: unused

        call self%calc_dcp_ice(state, deriv_cp, unused)
    end subroutine calc_dcp_ice_dT_abst_constitutive

    !> Pore-pressure derivative of the specific heat of ice.
    !>
    !> \[ \left(\frac{\partial c_p}{\partial p_w}\right)_T \]
    !>
    !> Assumptions: the property is evaluated at atmospheric pressure while the
    !> gauge pressure is negative, where the derivative is therefore zero.
    !> Numerical guarantees: defined by the IAPWS-06 Gibbs function.
    !> Computational complexity: \(O(1)\) memory and arithmetic.
    !> Failure behavior: returns without error.
    subroutine calc_dcp_ice_dP_abst_constitutive(self, state, deriv_cp)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state; not modified
        type(type_state), intent(in) :: state
        !> \(\partial c_p/\partial p_w\), J/(kg K Pa); overwritten on exit
        real(real64), intent(inout) :: deriv_cp

        real(real64) :: unused

        call self%calc_dcp_ice(state, unused, deriv_cp)
    end subroutine calc_dcp_ice_dP_abst_constitutive

    !> Calculate vapor density
    !>
    !> Mathematical definition:
    !> - \(\rho_v = \max(\rho_{sat}(T) \cdot RH, \rho_{min})\)
    !>
    !> Assumptions:
    !> - Density is bounded by minimum vapor density
    !>
    !> Numerical guarantee:
    !> - No theoretical error bound available
    !>
    !> Computational complexity:
    !> - Memory: \(O(1)\)
    !> - Arithmetic: \(O(1)\)
    !>
    !> Failure behavior:
    !> - Returns without error
    pure subroutine calc_rho_vapor_abst_constitutive(self, state, density)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state
        !> Not modified
        type(type_state), intent(in) :: state
        !> Density
        !> Overwritten on exit
        real(real64), intent(inout) :: density

        real(real64) :: relative_humidity

        call state%get(relative_humidity=relative_humidity)
        density = max(self%saturation_value(state, SATURATION_RHO) * relative_humidity, min_vapor_density)
    end subroutine calc_rho_vapor_abst_constitutive

    !> Calculate temperature derivative of vapor density
    !>
    !> Mathematical definition:
    !> - \(\frac{\partial \rho_v}{\partial T} = \frac{\partial \rho_{sat}}{\partial T} \cdot RH\)
    !>
    !> Assumptions:
    !> - Relative humidity is constant with respect to temperature
    !>
    !> Numerical guarantee:
    !> - No theoretical error bound available
    !>
    !> Computational complexity:
    !> - Memory: \(O(1)\)
    !> - Arithmetic: \(O(1)\)
    !>
    !> Failure behavior:
    !> - Returns without error
    subroutine calc_drho_vapor_dT_abst_constitutive(self, state, deriv_density)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state
        !> Not modified
        type(type_state), intent(in) :: state
        !> Density derivative w.r.t temperature
        !> Overwritten on exit
        real(real64), intent(inout) :: deriv_density

        real(real64) :: relative_humidity

        call state%get(relative_humidity=relative_humidity)
        deriv_density = self%saturation_value(state, SATURATION_DRHO_DT) * relative_humidity
    end subroutine calc_drho_vapor_dT_abst_constitutive

    !> Calculate pressure derivative of vapor density
    !>
    !> Mathematical definition:
    !> - \(\frac{\partial \rho_v}{\partial P} = 0\)
    !>
    !> Assumptions:
    !> - Saturation density depends only on temperature
    !>
    !> Numerical guarantee:
    !> - No theoretical error bound available
    !>
    !> Computational complexity:
    !> - Memory: \(O(1)\)
    !> - Arithmetic: \(O(1)\)
    !>
    !> Failure behavior:
    !> - Returns without error
    subroutine calc_drho_vapor_dP_abst_constitutive(self, state, deriv_density)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state
        !> Not modified
        type(type_state), intent(in) :: state
        !> Density derivative w.r.t pressure
        !> Overwritten on exit
        real(real64), intent(inout) :: deriv_density

        deriv_density = 0.0_real64
    end subroutine calc_drho_vapor_dP_abst_constitutive

    !> Calculate saturation vapor density
    !>
    !> Mathematical definition:
    !> - Uses IAPWS-97 formulation
    !>
    !> Assumptions:
    !> - None
    !>
    !> Numerical guarantee:
    !> - Defined by IAPWS-97 standard
    !>
    !> Computational complexity:
    !> - Memory: \(O(1)\)
    !> - Arithmetic: \(O(1)\)
    !>
    !> Failure behavior:
    !> - Returns without error
    pure subroutine calc_rho_vapor_saturation_abst_constitutive(self, state, density)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state
        !> Not modified
        type(type_state), intent(in) :: state
        !> Density
        !> Overwritten on exit
        real(real64), intent(inout) :: density

        density = self%saturation_value(state, SATURATION_RHO)
    end subroutine calc_rho_vapor_saturation_abst_constitutive

    !> Calculate temperature derivative of saturation vapor density
    !>
    !> Mathematical definition:
    !> - \(\frac{\mathrm{d}\rho_{sat}}{\mathrm{d}T}\), the total derivative of
    !>   \(\rho''(T,p_s(T))\) along the saturation line, which is the curve
    !>   `calc_rho_vapor_saturation` evaluates on
    !>
    !> Assumptions:
    !> - Outside the triple-to-critical range the value is held at the bound,
    !>   so the derivative there is zero
    !>
    !> Numerical guarantee:
    !> - Defined by IAPWS-97 standard
    !>
    !> Computational complexity:
    !> - Memory: \(O(1)\)
    !> - Arithmetic: \(O(1)\)
    !>
    !> Failure behavior:
    !> - Returns without error
    pure subroutine calc_drho_vapor_saturation_dT_abst_constitutive(self, state, deriv_density)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state
        !> Not modified
        type(type_state), intent(in) :: state
        !> Density derivative w.r.t temperature
        !> Overwritten on exit
        real(real64), intent(inout) :: deriv_density

        deriv_density = self%saturation_value(state, SATURATION_DENSITY_DT)
    end subroutine calc_drho_vapor_saturation_dT_abst_constitutive

    !> Calculate pressure derivative of saturation vapor density
    !>
    !> Mathematical definition:
    !> - \(\frac{\partial \rho_{sat}}{\partial P}\)
    !>
    !> Assumptions:
    !> - None
    !>
    !> Numerical guarantee:
    !> - Defined by IAPWS-97 standard
    !>
    !> Computational complexity:
    !> - Memory: \(O(1)\)
    !> - Arithmetic: \(O(1)\)
    !>
    !> Failure behavior:
    !> - Returns without error
    subroutine calc_drho_vapor_saturation_dP_abst_constitutive(self, state, deriv_density)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state
        !> Not modified
        type(type_state), intent(in) :: state
        !> Density derivative w.r.t pressure
        !> Overwritten on exit
        real(real64), intent(inout) :: deriv_density

        deriv_density = self%saturation_value(state, SATURATION_DRHO_DP)
    end subroutine calc_drho_vapor_saturation_dP_abst_constitutive

    !> Calculate specific heat capacity of vapor
    !>
    !> Mathematical definition:
    !> - Uses IAPWS-97 formulation for saturation state
    !>
    !> Assumptions:
    !> - Vapor is at saturation pressure
    !>
    !> Numerical guarantee:
    !> - Defined by IAPWS-97 standard
    !>
    !> Computational complexity:
    !> - Memory: \(O(1)\)
    !> - Arithmetic: \(O(1)\)
    !>
    !> Failure behavior:
    !> - Returns without error
    pure subroutine calc_cp_vapor_abst_constitutive(self, state, cp)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state
        !> Not modified
        type(type_state), intent(in) :: state
        !> Specific heat capacity
        !> Overwritten on exit
        real(real64), intent(inout) :: cp

        cp = self%saturation_value(state, SATURATION_CP)
    end subroutine calc_cp_vapor_abst_constitutive

    !> Temperature derivative of the specific heat of saturated vapour.
    !>
    !> \[ \frac{\mathrm{d}c_p''}{\mathrm{d}T}, \]
    !>
    !> the total derivative along the saturation line, which is the curve
    !> `calc_cp_vapor` evaluates on.
    !>
    !> Assumptions: outside the triple-to-critical range `calc_cp_vapor` holds
    !> the temperature at the bound, so the derivative there is zero.
    !> Numerical guarantees: defined by IAPWS-97 regions 2 and 4.
    !> Computational complexity: \(O(1)\) memory and arithmetic.
    !> Failure behavior: returns without error.
    pure subroutine calc_dcp_vapor_dT_abst_constitutive(self, state, deriv_cp)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Thermodynamic state; not modified
        type(type_state), intent(in) :: state
        !> \(\mathrm{d}c_p''/\mathrm{d}T\), J/(kg K2); overwritten on exit
        real(real64), intent(inout) :: deriv_cp

        real(real64) :: T_K

        call self%get_thermo_state_T(state, T_K)
        if (T_K < water_triple_point_temperature .or. T_K > water_critical_point_temperature) then
            deriv_cp = 0.0_real64
            return
        end if
        ! Third-order terms of the equation of state: evaluated only where a tangent asks.
        call self%water%calc_saturation_dcp_dT(T_K, dcp_dT_vap=deriv_cp)
    end subroutine calc_dcp_vapor_dT_abst_constitutive

    !> Latent heat of vaporization on the IAPWS-97 saturation line.
    !>
    !> \[ L_v(T) = h''(T) - h'(T) \]
    !>
    !> Assumptions: \(T\) lies between the triple and the critical point.
    !> Numerical guarantees: that of IAPWS-97; no theoretical error bound available.
    !> Computational complexity: \(O(1)\) arithmetic and memory.
    !> Failure behavior: IAPWS returns NaN outside the saturation line.
    subroutine calc_latent_heat_saturation_abst_constitutive(self, T_K, latent_heat, dlatent_heat_dT)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Absolute temperature, K, on the saturation line
        real(real64), intent(in) :: T_K
        !> \(L_v\), J/kg; overwritten on exit
        real(real64), intent(inout) :: latent_heat
        !> \(\mathrm{d}L_v/\mathrm{d}T\), J/(kg K), from the same evaluation; overwritten on exit when present
        real(real64), intent(inout), optional :: dlatent_heat_dT

        real(real64) :: values(NUM_SATURATION_PROPERTIES)

        call evaluate_saturation(self, T_K, values)
        latent_heat = values(SATURATION_LATENT_HEAT)
        if (present(dlatent_heat_dT)) dlatent_heat_dT = values(SATURATION_DLATENT_HEAT_DT)
    end subroutine calc_latent_heat_saturation_abst_constitutive

    !> Temperature derivative of the latent heat of vaporization along the saturation line.
    !>
    !> \[ \frac{\mathrm{d}L_v}{\mathrm{d}T} \]
    !>
    !> Assumptions: \(T\) lies between the triple and the critical point.
    !> Numerical guarantees: that of IAPWS-97; no theoretical error bound available.
    !> Computational complexity: \(O(1)\) arithmetic and memory.
    !> Failure behavior: IAPWS returns NaN outside the saturation line.
    subroutine calc_dlatent_heat_saturation_dT_abst_constitutive(self, T_K, deriv_latent_heat)
        implicit none (type, external)
        !> Constitutive model object
        class(abst_constitutive), intent(in) :: self
        !> Absolute temperature, K, on the saturation line
        real(real64), intent(in) :: T_K
        !> \(\mathrm{d}L_v/\mathrm{d}T\), J/(kg K); overwritten on exit
        real(real64), intent(inout) :: deriv_latent_heat

        real(real64) :: values(NUM_SATURATION_PROPERTIES)

        call evaluate_saturation(self, T_K, values)
        deriv_latent_heat = values(SATURATION_DLATENT_HEAT_DT)
    end subroutine calc_dlatent_heat_saturation_dT_abst_constitutive

    !> Initialize the IAPWS wrapper
    !>
    !> Mathematical definition:
    !> - Holds copies of the IAPWS models
    !>
    !> Assumptions:
    !> - Provided models are valid targets
    !>
    !> Numerical guarantee:
    !> - No theoretical error bound available
    !>
    !> Computational complexity:
    !> - Memory: \(O(1)\)
    !> - Arithmetic: \(O(1)\)
    !>
    !> Failure behavior:
    !> - Returns without error
    subroutine initialize_iapws_wrapper(self, water_model, ice_model)
        implicit none (type, external)
        !> IAPWS wrapper object
        class(type_iapws_wrapper), intent(inout) :: self
        !> IAPWS-97 water model
        !> Not modified
        type(type_iapws97), intent(in) :: water_model
        !> IAPWS-06 ice model
        !> Not modified
        type(type_iapws06), intent(in) :: ice_model

        call self%set_iapws(water_model, ice_model)
    end subroutine initialize_iapws_wrapper

    !> Check if the constitutive model is initialized
    !>
    !> Mathematical definition:
    !> - Returns the internal initialized flag
    !>
    !> Assumptions:
    !> - None
    !>
    !> Numerical guarantee:
    !> - No theoretical error bound available
    !>
    !> Computational complexity:
    !> - Memory: \(O(1)\)
    !> - Arithmetic: \(O(1)\)
    !>
    !> Failure behavior:
    !> - Returns without error
    pure function is_initialized_abst_constitutive(self) result(initialized)
        implicit none (type, external)
        !> Constitutive model object
        !> Not modified
        class(abst_constitutive), intent(in) :: self
        !> Initialization status
        logical :: initialized

        initialized = self%initialized
    end function is_initialized_abst_constitutive

    !> Hold copies of the water and, when given, ice formulations.
    subroutine set_iapws_abst_constitutive(self, water, ice)
        implicit none (type, external)
        class(abst_constitutive), intent(inout) :: self
        type(type_iapws97), intent(in) :: water
        type(type_iapws06), intent(in), optional :: ice

        self%water = water
        self%has_water = .true.
        if (present(ice)) then
            self%ice = ice
            self%has_ice = .true.
        end if
    end subroutine set_iapws_abst_constitutive

    subroutine mark_initialized_abst_constitutive(self)
        implicit none (type, external)
        class(abst_constitutive), intent(inout) :: self

        self%initialized = .true.
    end subroutine mark_initialized_abst_constitutive

    !> Whether the water formulation is held.
    pure logical function has_iapws_abst_constitutive(self)
        implicit none (type, external)
        class(abst_constitutive), intent(in) :: self

        has_iapws_abst_constitutive = self%has_water
    end function has_iapws_abst_constitutive

    !> Whether the ice formulation is held.
    pure logical function has_ice_iapws_abst_constitutive(self)
        implicit none (type, external)
        class(abst_constitutive), intent(in) :: self

        has_ice_iapws_abst_constitutive = self%has_ice
    end function has_ice_iapws_abst_constitutive

    !> Record the IAPWS properties of the liquid, of the ice and along the
    !> saturation line at the state's temperature and pressure, as the models read them.
    !>
    !> The models read them from the state afterwards, so one closure evaluation
    !> evaluates each formulation once, and none when the record already belongs
    !> to the point. The heat-capacity derivatives are not recorded: only a
    !> tangent reads them, once.
    pure subroutine fill_properties_abst_constitutive(self, state)
        implicit none (type, external)
        class(abst_constitutive), intent(in) :: self
        type(type_state), intent(inout) :: state

        real(real64) :: phases(NUM_PHASE_PROPERTIES), saturation(NUM_SATURATION_PROPERTIES)
        real(real64) :: T_K, P_abs, key(3)
        logical :: held, found

        found = .false.
        call self%get_thermo_state_TP(state, T_K, P_abs, held)
        key = [T_K, P_abs, merge(1.0_real64, 0.0_real64, held)]
        call state%hold_phase_properties(key, found)
        if (.not. found) then
            call evaluate_water(self, T_K, P_abs, held, phases(WATER_RHO:WATER_CP))
            call evaluate_ice(self, T_K, P_abs, held, phases(ICE_RHO:ICE_CP))
            call state%set_phase_properties(phases, key)
        end if
        call state%hold_saturation_properties([T_K], found)
        if (found) return
        call evaluate_saturation(self, T_K, saturation)
        call state%set_saturation_properties(saturation, [T_K])
    end subroutine fill_properties_abst_constitutive

    !> One phase property of a state: its record, else a direct IAPWS evaluation
    !> of that phase alone.
    pure function phase_value(self, state, index) result(value)
        implicit none (type, external)
        class(abst_constitutive), intent(in) :: self
        type(type_state), intent(in) :: state
        integer(int32), intent(in) :: index
        real(real64) :: value

        real(real64) :: phases(NUM_PHASE_PROPERTIES), T_K, P_abs
        logical :: found, held

        found = .false.
        call state%get_phase_property(index, value, found)
        if (found) return
        call self%get_thermo_state_TP(state, T_K, P_abs, held)
        if (index <= WATER_CP) then
            call evaluate_water(self, T_K, P_abs, held, phases(WATER_RHO:WATER_CP))
        else
            call evaluate_ice(self, T_K, P_abs, held, phases(ICE_RHO:ICE_CP))
        end if
        value = phases(index)
    end function phase_value

    !> One saturation property of a state: its record, else a direct IAPWS-97 evaluation.
    pure function saturation_value(self, state, index) result(value)
        implicit none (type, external)
        class(abst_constitutive), intent(in) :: self
        type(type_state), intent(in) :: state
        integer(int32), intent(in) :: index
        real(real64) :: value

        real(real64) :: saturation(NUM_SATURATION_PROPERTIES), T_K
        logical :: found

        found = .false.
        call state%get_saturation_property(index, value, found)
        if (found) return
        call self%get_thermo_state_T(state, T_K)
        call evaluate_saturation(self, T_K, saturation)
        value = saturation(index)
    end function saturation_value

    !> \((\rho_w,\partial\rho_w/\partial T,\partial\rho_w/\partial p,c_w)\) at (T_K, P_abs).
    !>
    !> Outside the IAPWS-97 liquid region the reference values without slopes; a
    !> pressure held at the atmospheric one gives no pressure slope.
    pure subroutine evaluate_water(self, T_K, P_abs, held, values)
        implicit none (type, external)
        class(abst_constitutive), intent(in) :: self
        real(real64), intent(in) :: T_K, P_abs
        logical, intent(in) :: held
        real(real64), intent(inout) :: values(4)

        type(type_iapws_property) :: property

        values = [reference_water_density, 0.0_real64, 0.0_real64, reference_water_specific_heat]
        if (.not. is_valid_iapws97_liquid_state(T_K, P_abs)) return
        call self%water%calc_properties(T_K, P_abs, property)
        values = [property%rho, property%drho_dT, merge(0.0_real64, property%drho_dP, held), property%cp]
    end subroutine evaluate_water

    !> \((\rho_i,\partial\rho_i/\partial T,\partial\rho_i/\partial p,c_i)\) at (T_K, P_abs).
    pure subroutine evaluate_ice(self, T_K, P_abs, held, values)
        implicit none (type, external)
        class(abst_constitutive), intent(in) :: self
        real(real64), intent(in) :: T_K, P_abs
        logical, intent(in) :: held
        real(real64), intent(inout) :: values(4)

        type(type_iapws_property) :: property

        call self%ice%calc_properties(T_K, P_abs, property)
        values = [property%rho, property%drho_dT, merge(0.0_real64, property%drho_dP, held), property%cp]
    end subroutine evaluate_ice

    !> \((\partial c_w/\partial T,\partial c_w/\partial p)\), from one evaluation.
    pure subroutine calc_dcp_water_abst_constitutive(self, state, dcp_dT, dcp_dP)
        implicit none (type, external)
        class(abst_constitutive), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: dcp_dT, dcp_dP

        real(real64) :: T_K, P_abs
        logical :: held

        call self%get_thermo_state_TP(state, T_K, P_abs, held)
        dcp_dT = 0.0_real64
        dcp_dP = 0.0_real64
        if (.not. is_valid_iapws97_liquid_state(T_K, P_abs)) return
        call self%water%calc_cp_derivatives(T_K, P_abs, dcp_dT, dcp_dP)
        if (held) dcp_dP = 0.0_real64
    end subroutine calc_dcp_water_abst_constitutive

    !> \((\partial c_i/\partial T,\partial c_i/\partial p)\); a held pressure needs no second evaluation.
    pure subroutine calc_dcp_ice_abst_constitutive(self, state, dcp_dT, dcp_dP)
        implicit none (type, external)
        class(abst_constitutive), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: dcp_dT, dcp_dP

        real(real64) :: T_K, P_abs
        logical :: held

        call self%get_thermo_state_TP(state, T_K, P_abs, held)
        call self%ice%calc_dcp_dT(T_K, P_abs, dcp_dT)
        dcp_dP = 0.0_real64
        if (.not. held) call self%ice%calc_dcp_dP(T_K, P_abs, dcp_dP)
    end subroutine calc_dcp_ice_abst_constitutive

    !> \(L_v\) at the state's temperature, and its slope along the saturation line.
    !>
    !> Outside the triple and critical point the value is held at the bound, so
    !> the slope is zero there.
    pure subroutine calc_latent_heat_abst_constitutive(self, state, latent_heat, dlatent_heat_dT)
        implicit none (type, external)
        class(abst_constitutive), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: latent_heat
        real(real64), intent(inout), optional :: dlatent_heat_dT

        latent_heat = self%saturation_value(state, SATURATION_LATENT_HEAT)
        if (present(dlatent_heat_dT)) dlatent_heat_dT = self%saturation_value(state, SATURATION_DLATENT_HEAT_DT)
    end subroutine calc_latent_heat_abst_constitutive

    !> Every recorded saturation property at T_K, from one IAPWS-97 evaluation.
    !>
    !> The line runs from the triple to the critical point; outside it every
    !> value is the bound's, and the slopes along the line are zero.
    pure subroutine evaluate_saturation(self, T_K, saturation)
        implicit none (type, external)
        class(abst_constitutive), intent(in) :: self
        real(real64), intent(in) :: T_K
        real(real64), intent(inout) :: saturation(NUM_SATURATION_PROPERTIES)

        call self%water%calc_saturation_properties(min(max(T_K, water_triple_point_temperature), &
                                                       water_critical_point_temperature), &
                                                   rho_vap=saturation(SATURATION_RHO), &
                                                   drho_dT_vap=saturation(SATURATION_DRHO_DT), &
                                                   drho_dP_vap=saturation(SATURATION_DRHO_DP), &
                                                   density_dT_vap=saturation(SATURATION_DENSITY_DT), &
                                                   cp_vap=saturation(SATURATION_CP), &
                                                   latent_heat=saturation(SATURATION_LATENT_HEAT), &
                                                   dlatent_heat_dT=saturation(SATURATION_DLATENT_HEAT_DT))
        if (T_K < water_triple_point_temperature .or. T_K > water_critical_point_temperature) then
            saturation(SATURATION_DENSITY_DT) = 0.0_real64
            saturation(SATURATION_DLATENT_HEAT_DT) = 0.0_real64
        end if
    end subroutine evaluate_saturation

end module physics_constitutive_base
