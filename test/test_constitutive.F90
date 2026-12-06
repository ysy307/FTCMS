module test_constitutive_suite
    use, intrinsic :: iso_fortran_env, only: error_unit, int32, int64, output_unit, real64
    use :: iapws, only: type_iapws06, type_iapws97
    use :: module_core, only: GCC_TYPES, HCF_MODES, PHYSICS_UNITS, SWCC_MODELS, &
        type_config_gcc, type_config_hcf, type_config_wrf, type_state
    use :: module_input, only: MODEL_TRANSLATOR, type_input
    use :: models_hcf, only: holder_hcfs
    use :: models_phase_change_vaporization, only: type_evaporation
    use :: models_phase_change_gcc, only: holder_gccs
    use :: models_phase_change_fusion, only: type_fusion, type_phase_split, FUSION_VARIANT
    use :: models_phase_change_manager, only: type_phase_manager
    use :: models_wrf, only: holder_wrfs
    use :: numerical_special_functions, only: type_regularized_incomplete_beta
    use :: constitutive_laws, only: ENTHALPY_DENSITY, ICE_IMPEDANCE, ICE_IMPEDANCE_RATIO, KR_BROOKS_COREY, KR_DURNER, &
            KR_KOSUGI, KR_MODIFIED_VAN_GENUCHTEN, KR_VAN_GENUCHTEN, KR_VAN_GENUCHTEN_MUALEM, &
            THERMAL_CONDUCTIVITY_CAMPBELL_HANSSON, THERMAL_CONDUCTIVITY_GEOMETRIC4, TOTAL_STORED_WATER, &
            VAN_GENUCHTEN_MUALEM_ARGUMENT, WATER_VISCOSITY_EXPONENTIAL, WATER_VISCOSITY_SUPERCOOLED
    use :: physics_constitutive_base, only: type_iapws_wrapper
    use :: core_constants_ids, only: GCC_TYPES_NON_SEGREGATION, HCF_MODES_BASE, PHYSICS_UNITS_CM, PHYSICS_UNITS_M, &
            PHYSICS_UNITS_PA, SWCC_MODELS_BC, SWCC_MODELS_DURNER, SWCC_MODELS_DVGCH, SWCC_MODELS_KO, SWCC_MODELS_MVG, &
            SWCC_MODELS_VG
    implicit none (type, external)
    private

    !> The checks of the program: each prints its outcome, and the failures are counted.
    type :: type_test_checks
        private
        integer(int32) :: failures = 0
    contains
        procedure, public, pass(self) :: check_close
        procedure, public, pass(self) :: check_true
        procedure, public, pass(self) :: finish => finish_checks
    end type type_test_checks

    !> The water retention models, and the units the translator reads them in.
    type :: type_retention_tests
    contains
        procedure, public, pass(self) :: run => run_retention_tests
        procedure, private, pass(self) :: test_translator_units
        procedure, private, pass(self) :: test_wrf_derivatives
        procedure, private, pass(self) :: test_pressure_capacity_units
    end type type_retention_tests

    !> The tangents of the relative conductivity laws, and the incomplete beta they use.
    type :: type_conductivity_law_tests
    contains
        procedure, public, pass(self) :: run => run_conductivity_law_tests
        procedure, private, pass(self) :: test_special_functions
        procedure, private, pass(self) :: test_conductivity_tangents
    end type type_conductivity_law_tests

    !> The tangents of the viscosity, impedance, conductivity and storage laws.
    type :: type_property_law_tests
    contains
        procedure, public, pass(self) :: run => run_property_law_tests
        procedure, private, pass(self) :: test_property_tangents
    end type type_property_law_tests

    !> The hydraulic conductivity functions.
    type :: type_hcf_tests
    contains
        procedure, public, pass(self) :: run => run_hcf_tests
        procedure, private, pass(self) :: test_hcf_vg_dispatch
        procedure, private, pass(self) :: test_hcf_thermal_conductivity
    end type type_hcf_tests

    !> The split of the water into its phases and the liquid pressure it drives.
    type :: type_phase_split_tests
    contains
        procedure, public, pass(self) :: run => run_phase_split_tests
        procedure, private, pass(self) :: test_freezing_storage_transport_split
        procedure, private, pass(self) :: test_liquid_pressure_driver
    end type type_phase_split_tests

    !> The vapour and the IAPWS properties a state holds.
    type :: type_vapor_tests
    contains
        procedure, public, pass(self) :: run => run_vapor_tests
        procedure, private, pass(self) :: test_vapor_combined_evaluation
        procedure, private, pass(self) :: test_iapws_memo
    end type type_vapor_tests

    !> What the phase manager solves at a state.
    type :: type_phase_manager_tests
    contains
        procedure, public, pass(self) :: run => run_phase_manager_tests
        procedure, private, pass(self) :: test_saturation_pressure
        procedure, private, pass(self) :: test_no_spurious_ice_at_warm_state
        procedure, private, pass(self) :: test_blend_derivative_sweep
    end type type_phase_manager_tests

    !> The time the hot paths take.
    type :: type_hot_path_benchmark
    contains
        procedure, public, pass(self) :: run => run_hot_path_benchmark
        procedure, private, pass(self) :: benchmark_hot_paths
        procedure, private, pass(self) :: report_benchmark
    end type type_hot_path_benchmark

    !> Every suite of the constitutive models, run in turn.
    type, public :: type_constitutive_test_suite
    contains
        procedure, public, pass(self) :: run => run_constitutive_tests
    end type type_constitutive_test_suite

contains

    subroutine run_constitutive_tests(self)
        implicit none (type, external)
        class(type_constitutive_test_suite), intent(in) :: self

        type(type_test_checks) :: checks
        type(type_retention_tests) :: retention_tests
        type(type_conductivity_law_tests) :: conductivity_law_tests
        type(type_property_law_tests) :: property_law_tests
        type(type_hcf_tests) :: hcf_tests
        type(type_phase_split_tests) :: phase_split_tests
        type(type_vapor_tests) :: vapor_tests
        type(type_phase_manager_tests) :: phase_manager_tests
        type(type_hot_path_benchmark) :: hot_path_benchmark

        call retention_tests%run(checks)
        call conductivity_law_tests%run(checks)
        call property_law_tests%run(checks)
        call hcf_tests%run(checks)
        call phase_split_tests%run(checks)
        call vapor_tests%run(checks)
        call phase_manager_tests%run(checks)
        call hot_path_benchmark%run()
        call checks%finish()
    end subroutine run_constitutive_tests

    subroutine run_retention_tests(self, checks)
        implicit none (type, external)
        class(type_retention_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        call self%test_translator_units(checks)
        call self%test_wrf_derivatives(checks)
        call self%test_pressure_capacity_units(checks)
    end subroutine run_retention_tests

    subroutine test_translator_units(self, checks)
        implicit none (type, external)
        class(type_retention_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        type(type_input) :: input
        type(type_config_wrf) :: config
        real(real64), parameter :: rho_g = 1000.0_real64 * 9.80665_real64
        real(real64) :: alpha1, h_crit, alpha2

        call input%set_num_materials(1)

        call input%set_water_characteristic_curve(1, model_number=SWCC_MODELS_VG)
        call input%set_water_characteristic_curve(1, theta_s=0.45_real64)
        call input%set_water_characteristic_curve(1, theta_r=0.05_real64)
        call input%set_water_characteristic_curve(1, n1=2.0_real64)
        call input%set_water_characteristic_curve(1, m1=0.5_real64)
        call input%set_water_characteristic_curve(1, l=0.5_real64)

        call input%set_water_characteristic_curve(1, unit=PHYSICS_UNITS_M)
        call input%set_water_characteristic_curve(1, alpha1=2.0_real64)
        call MODEL_TRANSLATOR%execute(input, 1_int32, config)
        call config%get_values(alpha1=alpha1)
        call config%get_modified_values(h_crit=h_crit, alpha2=alpha2)
        call checks%check_close("VG alpha: m to 1/m", alpha1, 2.0_real64, 1.0e-14_real64)

        call input%set_water_characteristic_curve(1, unit=PHYSICS_UNITS_CM)
        call input%set_water_characteristic_curve(1, alpha1=0.02_real64)
        call MODEL_TRANSLATOR%execute(input, 1_int32, config)
        call config%get_values(alpha1=alpha1)
        call config%get_modified_values(h_crit=h_crit, alpha2=alpha2)
        call checks%check_close("VG alpha: 1/cm to 1/m", alpha1, 2.0_real64, 1.0e-14_real64)

        call input%set_water_characteristic_curve(1, unit=PHYSICS_UNITS_PA)
        call input%set_water_characteristic_curve(1, alpha1=2.0_real64 / rho_g)
        call MODEL_TRANSLATOR%execute(input, 1_int32, config)
        call config%get_values(alpha1=alpha1)
        call config%get_modified_values(h_crit=h_crit, alpha2=alpha2)
        call checks%check_close("VG alpha: 1/Pa to 1/m", alpha1, 2.0_real64, 1.0e-12_real64)

        call input%set_water_characteristic_curve(1, model_number=SWCC_MODELS_BC)
        call input%set_water_characteristic_curve(1, n1=2.0_real64)

        call input%set_water_characteristic_curve(1, unit=PHYSICS_UNITS_M)
        call input%set_water_characteristic_curve(1, alpha1=-0.5_real64)
        call MODEL_TRANSLATOR%execute(input, 1_int32, config)
        call config%get_values(alpha1=alpha1)
        call config%get_modified_values(h_crit=h_crit, alpha2=alpha2)
        call checks%check_close("BC air-entry: m to m", alpha1, -0.5_real64, 1.0e-14_real64)

        call input%set_water_characteristic_curve(1, unit=PHYSICS_UNITS_CM)
        call input%set_water_characteristic_curve(1, alpha1=-50.0_real64)
        call MODEL_TRANSLATOR%execute(input, 1_int32, config)
        call config%get_values(alpha1=alpha1)
        call config%get_modified_values(h_crit=h_crit, alpha2=alpha2)
        call checks%check_close("BC air-entry: cm to m", alpha1, -0.5_real64, 1.0e-14_real64)

        call input%set_water_characteristic_curve(1, unit=PHYSICS_UNITS_PA)
        call input%set_water_characteristic_curve(1, alpha1=-0.5_real64 * rho_g)
        call MODEL_TRANSLATOR%execute(input, 1_int32, config)
        call config%get_values(alpha1=alpha1)
        call config%get_modified_values(h_crit=h_crit, alpha2=alpha2)
        call checks%check_close("BC air-entry: Pa to m", alpha1, -0.5_real64, 1.0e-12_real64)

        call input%set_water_characteristic_curve(1, model_number=SWCC_MODELS_KO)
        call input%set_water_characteristic_curve(1, alpha1=-0.25_real64 * rho_g)
        call MODEL_TRANSLATOR%execute(input, 1_int32, config)
        call config%get_values(alpha1=alpha1)
        call config%get_modified_values(h_crit=h_crit, alpha2=alpha2)
        call checks%check_close("KO median head: Pa to m", alpha1, -0.25_real64, 1.0e-12_real64)

        call input%set_water_characteristic_curve(1, model_number=SWCC_MODELS_MVG)
        call input%set_water_characteristic_curve(1, alpha1=1.5_real64 / rho_g)
        call input%set_water_characteristic_curve(1, h_crit=-0.1_real64 * rho_g)
        call MODEL_TRANSLATOR%execute(input, 1_int32, config)
        call config%get_values(alpha1=alpha1)
        call config%get_modified_values(h_crit=h_crit, alpha2=alpha2)
        call checks%check_close("MVG alpha: 1/Pa to 1/m", alpha1, 1.5_real64, 1.0e-12_real64)
        call checks%check_close("MVG critical head: Pa to m", h_crit, -0.1_real64, 1.0e-12_real64)

        call input%set_water_characteristic_curve(1, model_number=SWCC_MODELS_DURNER)
        call input%set_water_characteristic_curve(1, alpha1=2.0_real64 / rho_g)
        call input%set_water_characteristic_curve(1, alpha2=0.4_real64 / rho_g)
        call MODEL_TRANSLATOR%execute(input, 1_int32, config)
        call config%get_values(alpha1=alpha1)
        call config%get_modified_values(h_crit=h_crit, alpha2=alpha2)
        call checks%check_close("Durner alpha1: 1/Pa to 1/m", alpha1, 2.0_real64, 1.0e-12_real64)
        call checks%check_close("Durner alpha2: 1/Pa to 1/m", alpha2, 0.4_real64, 1.0e-12_real64)

        call input%set_water_characteristic_curve(1, model_number=SWCC_MODELS_DVGCH)
        call input%set_water_characteristic_curve(1, alpha1=0.8_real64 / rho_g)
        call MODEL_TRANSLATOR%execute(input, 1_int32, config)
        call config%get_values(alpha1=alpha1)
        call config%get_modified_values(h_crit=h_crit, alpha2=alpha2)
        call checks%check_close("DVGCH alpha: 1/Pa to 1/m", alpha1, 0.8_real64, 1.0e-12_real64)
    end subroutine test_translator_units

    subroutine test_wrf_derivatives(self, checks)
        implicit none (type, external)
        class(type_retention_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        type(type_config_wrf) :: config
        type(holder_wrfs) :: wrf
        integer(int32) :: model_id
        real(real64) :: h, dh, theta_minus, theta_plus
        real(real64) :: derivative, derivative_fd
        character(len=64) :: label

        h = -1.0_real64
        dh = 1.0e-6_real64

        do model_id = SWCC_MODELS_BC, SWCC_MODELS_DVGCH
            call configure_wrf(config, model_id)
            call wrf%initialize(config)

            call wrf%calc(h - dh, theta_minus)
            call wrf%calc(h + dh, theta_plus)
            call wrf%deriv(h, derivative)
            derivative_fd = (theta_plus - theta_minus) / (2.0_real64 * dh)

            write (label, '(A,I0)') "WRF dtheta/dh finite difference, model ", model_id
            call checks%check_close(trim(label), derivative, derivative_fd, 2.0e-6_real64)
            call checks%check_true(trim(label)//" is non-negative", derivative >= 0.0_real64)
        end do
    end subroutine test_wrf_derivatives

    subroutine test_pressure_capacity_units(self, checks)
        implicit none (type, external)
        class(type_retention_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        type(type_config_wrf) :: config
        type(holder_wrfs) :: wrf
        real(real64), parameter :: rho_g = 1000.0_real64 * 9.80665_real64
        real(real64) :: h, pressure, dp
        real(real64) :: theta_minus, theta_plus
        real(real64) :: dtheta_dh, dtheta_dP, dtheta_dP_fd
        real(real64) :: physical_capacity_saturated, lscheme_capacity

        call configure_wrf(config, SWCC_MODELS_VG)
        call wrf%initialize(config)

        h = -1.0_real64
        pressure = rho_g * h
        dp = 1.0e-2_real64
        call wrf%deriv(h, dtheta_dh)
        dtheta_dP = dtheta_dh / rho_g
        call wrf%calc((pressure - dp) / rho_g, theta_minus)
        call wrf%calc((pressure + dp) / rho_g, theta_plus)
        dtheta_dP_fd = (theta_plus - theta_minus) / (2.0_real64 * dp)
        call checks%check_close("dtheta/dP conversion from pressure head", dtheta_dP, dtheta_dP_fd, 2.0e-6_real64)

        call wrf%deriv(0.0_real64, dtheta_dh)
        physical_capacity_saturated = dtheta_dh / rho_g
        call wrf%calc_lscheme_capacity(lscheme_capacity)

        call checks%check_close("physical saturated capacity", physical_capacity_saturated, 0.0_real64, 1.0e-14_real64)
        call checks%check_true("L-scheme capacity is positive at saturation", lscheme_capacity > 0.0_real64)
        write (output_unit, '(A,ES24.16)') "physical saturated dtheta/dP [1/Pa] = ", physical_capacity_saturated
        write (output_unit, '(A,ES24.16)') "L-scheme capacity floor [1/Pa]       = ", lscheme_capacity
    end subroutine test_pressure_capacity_units

    subroutine run_conductivity_law_tests(self, checks)
        implicit none (type, external)
        class(type_conductivity_law_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        call self%test_special_functions(checks)
        call self%test_conductivity_tangents(checks)
    end subroutine run_conductivity_law_tests

    subroutine test_special_functions(self, checks)
        implicit none (type, external)
        class(type_conductivity_law_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        type(type_regularized_incomplete_beta) :: incomplete_beta
        real(real64) :: value
        logical :: converged

        value = 0.0_real64
        converged = .false.
        call incomplete_beta%initialize(2.0_real64, 3.0_real64)
        call incomplete_beta%evaluate(0.5_real64, value, converged)
        call checks%check_true("incomplete beta continued fraction converged", converged)
        call checks%check_close("regularized incomplete beta I_0.5(2,3)", value, 0.6875_real64, 2.0e-14_real64)

        value = 0.0_real64
        converged = .false.
        call incomplete_beta%initialize(0.5_real64, 0.5_real64)
        call incomplete_beta%evaluate(0.5_real64, value, converged)
        call checks%check_true("incomplete beta symmetric case converged", converged)
        call checks%check_close("regularized incomplete beta I_0.5(0.5,0.5)", value, 0.5_real64, 2.0e-14_real64)
    end subroutine test_special_functions

    subroutine test_conductivity_tangents(self, checks)
        implicit none (type, external)
        class(type_conductivity_law_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        real(real64), parameter :: tolerance = 1.0e-6_real64
        type(type_regularized_incomplete_beta) :: beta
        real(real64) :: h, step, value, ahead, behind, zeta, beta_value, a, b
        real(real64) :: tangent(1)

        ! Single-input laws: d/dh or d/dT.
        h = -0.7_real64
        step = 1.0e-6_real64
        call KR_BROOKS_COREY%evaluate_tangent(-0.3_real64, 2.0_real64, 0.5_real64, h, [1.0_real64], value, tangent)
        call KR_BROOKS_COREY%evaluate(-0.3_real64, 2.0_real64, 0.5_real64, h + step, ahead)
        call KR_BROOKS_COREY%evaluate(-0.3_real64, 2.0_real64, 0.5_real64, h - step, behind)
        call checks%check_close("Brooks-Corey kr tangent", tangent(1), (ahead - behind) / (2.0_real64 * step), tolerance)

        call KR_VAN_GENUCHTEN%evaluate_tangent(1.11_real64, 1.48_real64, 1.0_real64 - 1.0_real64 / 1.48_real64, 0.5_real64, &
                h, [1.0_real64], value, tangent)
        call KR_VAN_GENUCHTEN%evaluate(1.11_real64, 1.48_real64, 1.0_real64 - 1.0_real64 / 1.48_real64, 0.5_real64, h + step, ahead)
        call KR_VAN_GENUCHTEN%evaluate(1.11_real64, 1.48_real64, 1.0_real64 - 1.0_real64 / 1.48_real64, 0.5_real64, &
                h - step, behind)
        call checks%check_close("van Genuchten kr tangent", tangent(1), (ahead - behind) / (2.0_real64 * step), tolerance)

        ! Independent m: the incomplete beta is evaluated by the caller at each head.
        a = 0.2_real64 + 1.0_real64 / 1.48_real64
        b = 1.0_real64 - 1.0_real64 / 1.48_real64
        call beta%initialize(a, b)
        call VAN_GENUCHTEN_MUALEM_ARGUMENT%evaluate(1.11_real64, 1.48_real64, h, zeta)
        call beta%evaluate(zeta, beta_value)
        call KR_VAN_GENUCHTEN_MUALEM%evaluate_tangent(1.11_real64, 1.48_real64, 0.2_real64, 0.5_real64, a, b, &
                beta%get_log_normalization(), &
                                                      beta_value, h, [1.0_real64], value, tangent)
        call VAN_GENUCHTEN_MUALEM_ARGUMENT%evaluate(1.11_real64, 1.48_real64, h + step, zeta)
        call beta%evaluate(zeta, beta_value)
        call KR_VAN_GENUCHTEN_MUALEM%evaluate(1.11_real64, 1.48_real64, 0.2_real64, 0.5_real64, beta_value, h + step, ahead)
        call VAN_GENUCHTEN_MUALEM_ARGUMENT%evaluate(1.11_real64, 1.48_real64, h - step, zeta)
        call beta%evaluate(zeta, beta_value)
        call KR_VAN_GENUCHTEN_MUALEM%evaluate(1.11_real64, 1.48_real64, 0.2_real64, 0.5_real64, beta_value, h - step, behind)
        call checks%check_close("van Genuchten-Mualem kr tangent", tangent(1), (ahead - behind) / (2.0_real64 * step), tolerance)

        call KR_MODIFIED_VAN_GENUCHTEN%evaluate_tangent(1.11_real64, 1.48_real64, 0.32_real64, 0.5_real64, -0.02_real64, h, &
                [1.0_real64], value, tangent)
        call KR_MODIFIED_VAN_GENUCHTEN%evaluate(1.11_real64, 1.48_real64, 0.32_real64, 0.5_real64, -0.02_real64, h + step, ahead)
        call KR_MODIFIED_VAN_GENUCHTEN%evaluate(1.11_real64, 1.48_real64, 0.32_real64, 0.5_real64, -0.02_real64, h - step, behind)
        call checks%check_close("modified van Genuchten kr tangent", tangent(1), (ahead - behind) / (2.0_real64 * step), &
                              tolerance)

        call KR_KOSUGI%evaluate_tangent(-0.5_real64, 1.2_real64, 0.5_real64, h, [1.0_real64], value, tangent)
        call KR_KOSUGI%evaluate(-0.5_real64, 1.2_real64, 0.5_real64, h + step, ahead)
        call KR_KOSUGI%evaluate(-0.5_real64, 1.2_real64, 0.5_real64, h - step, behind)
        call checks%check_close("Kosugi kr tangent", tangent(1), (ahead - behind) / (2.0_real64 * step), tolerance)

        call KR_DURNER%evaluate_tangent(1.1_real64, 1.5_real64, 0.33_real64, 5.0_real64, 2.0_real64, 0.5_real64, 0.6_real64, &
                0.4_real64, 0.5_real64, h, [1.0_real64], &
                                        value, tangent)
        call KR_DURNER%evaluate(1.1_real64, 1.5_real64, 0.33_real64, 5.0_real64, 2.0_real64, 0.5_real64, 0.6_real64, &
                0.4_real64, 0.5_real64, h + step, ahead)
        call KR_DURNER%evaluate(1.1_real64, 1.5_real64, 0.33_real64, 5.0_real64, 2.0_real64, 0.5_real64, 0.6_real64, &
                0.4_real64, 0.5_real64, h - step, behind)
        call checks%check_close("Durner kr tangent", tangent(1), (ahead - behind) / (2.0_real64 * step), tolerance)

    end subroutine test_conductivity_tangents

    subroutine run_property_law_tests(self, checks)
        implicit none (type, external)
        class(type_property_law_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        call self%test_property_tangents(checks)
    end subroutine run_property_law_tests

    subroutine test_property_tangents(self, checks)
        implicit none (type, external)
        class(type_property_law_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        real(real64), parameter :: tolerance = 1.0e-6_real64
        real(real64) :: step, value, ahead, behind
        real(real64) :: tangent(1), gradient(10), x(10), unit(10, 10)
        integer(int32) :: k

        unit(:, :) = 0.0_real64
        do k = 1, 10
            unit(k, k) = 1.0_real64
        end do

        ! Single-input laws: d/dT.
        step = 1.0e-6_real64
        call WATER_VISCOSITY_EXPONENTIAL%evaluate_tangent(-2.0_real64, [1.0_real64], value, tangent)
        call WATER_VISCOSITY_EXPONENTIAL%evaluate(-2.0_real64 + step, ahead)
        call WATER_VISCOSITY_EXPONENTIAL%evaluate(-2.0_real64 - step, behind)
        call checks%check_close("exponential viscosity tangent", tangent(1), (ahead - behind) / (2.0_real64 * step), tolerance)

        call WATER_VISCOSITY_SUPERCOOLED%evaluate_tangent(-2.0_real64, [1.0_real64], value, tangent)
        call WATER_VISCOSITY_SUPERCOOLED%evaluate(-2.0_real64 + step, ahead)
        call WATER_VISCOSITY_SUPERCOOLED%evaluate(-2.0_real64 - step, behind)
        call checks%check_close("supercooled viscosity tangent", tangent(1), (ahead - behind) / (2.0_real64 * step), tolerance)

        call ICE_IMPEDANCE%evaluate_tangent(7.0_real64, 0.3_real64, [1.0_real64], value, tangent)
        call ICE_IMPEDANCE%evaluate(7.0_real64, 0.3_real64 + step, ahead)
        call ICE_IMPEDANCE%evaluate(7.0_real64, 0.3_real64 - step, behind)
        call checks%check_close("ice impedance tangent", tangent(1), (ahead - behind) / (2.0_real64 * step), tolerance)

        ! Multi-input laws: the gradient, one unit direction per input.
        x(1:2) = [0.2_real64, 0.1_real64]
        call ICE_IMPEDANCE_RATIO%evaluate_tangent(0.05_real64, x(1), unit(1:2, 1), x(2), unit(1:2, 2), value, gradient(1:2))
        do k = 1, 2
            call ICE_IMPEDANCE_RATIO%evaluate(0.05_real64, x(1) + step * unit(1, k), x(2) + step * unit(2, k), ahead)
            call ICE_IMPEDANCE_RATIO%evaluate(0.05_real64, x(1) - step * unit(1, k), x(2) - step * unit(2, k), behind)
            call checks%check_close("ice ratio gradient", gradient(k), (ahead - behind) / (2.0_real64 * step), tolerance)
        end do

        x(1:4) = [0.465_real64, 0.2_real64, 0.15_real64, 0.185_real64]
        call THERMAL_CONDUCTIVITY_GEOMETRIC4%evaluate_tangent(3.78_real64, 0.6_real64, 2.2_real64, 0.0241_real64, &
                                                              x(1), unit(1:4, 1), x(2), unit(1:4, 2), &
                                                              x(3), unit(1:4, 3), x(4), unit(1:4, 4), value, gradient(1:4))
        do k = 1, 4
            call THERMAL_CONDUCTIVITY_GEOMETRIC4%evaluate(3.78_real64, 0.6_real64, 2.2_real64, 0.0241_real64, &
                                                          x(1) + step * unit(1, k), x(2) + step * unit(2, k), &
                                                          x(3) + step * unit(3, k), x(4) + step * unit(4, k), ahead)
            call THERMAL_CONDUCTIVITY_GEOMETRIC4%evaluate(3.78_real64, 0.6_real64, 2.2_real64, 0.0241_real64, &
                                                          x(1) - step * unit(1, k), x(2) - step * unit(2, k), &
                                                          x(3) - step * unit(3, k), x(4) - step * unit(4, k), behind)
            call checks%check_close("geometric conductivity gradient", gradient(k), (ahead - behind) / (2.0_real64 * step), &
                                  tolerance)
        end do

        x(1:2) = [0.2_real64, 0.15_real64]
        call THERMAL_CONDUCTIVITY_CAMPBELL_HANSSON%evaluate_tangent(0.55_real64, 0.8_real64, 3.07_real64, 0.13_real64, &
                13.05_real64, 1.06_real64, &
                                                                    x(1), unit(1:2, 1), x(2), unit(1:2, 2), &
                                                                    value, gradient(1:2))
        do k = 1, 2
            call THERMAL_CONDUCTIVITY_CAMPBELL_HANSSON%evaluate(0.55_real64, 0.8_real64, 3.07_real64, 0.13_real64, &
                    13.05_real64, 1.06_real64, &
                                                                x(1) + step * unit(1, k), x(2) + step * unit(2, k), ahead)
            call THERMAL_CONDUCTIVITY_CAMPBELL_HANSSON%evaluate(0.55_real64, 0.8_real64, 3.07_real64, 0.13_real64, &
                    13.05_real64, 1.06_real64, &
                                                                x(1) - step * unit(1, k), x(2) - step * unit(2, k), behind)
            call checks%check_close("Campbell-Hansson gradient", gradient(k), (ahead - behind) / (2.0_real64 * step), tolerance)
        end do

        ! T, theta_w, theta_i, theta_v, rho_w, c_w, rho_i, c_i, c_v, L_v.
        x(:) = [-1.0_real64, 0.2_real64, 0.15_real64, 1.0e-6_real64, 999.8_real64, 4217.0_real64, 916.7_real64, &
                2093.0_real64, 1859.0_real64, 2.5e6_real64]
        call ENTHALPY_DENSITY%evaluate_tangent(2.5536e6_real64 * 0.465_real64, 334560.0_real64, x(1), unit(:, 1), x(2), &
                unit(:, 2), &
                                               x(3), unit(:, 3), x(4), unit(:, 4), x(5), unit(:, 5), x(6), unit(:, 6), &
                                               x(7), unit(:, 7), x(8), unit(:, 8), x(9), unit(:, 9), x(10), unit(:, 10), &
                                               value, gradient)
        do k = 1, 10
            ! U is linear in each input, so a central difference is exact at any
            ! step; a large one keeps it clear of the cancellation in U itself.
            step = 1.0e-1_real64 * max(1.0_real64, abs(x(k)))
            associate (p => x + step * unit(:, k), m => x - step * unit(:, k))
                call ENTHALPY_DENSITY%evaluate(2.5536e6_real64 * 0.465_real64, 334560.0_real64, p(1), p(2), p(3), p(4), &
                        p(5), p(6), &
                                               p(7), p(8), p(9), p(10), ahead)
                call ENTHALPY_DENSITY%evaluate(2.5536e6_real64 * 0.465_real64, 334560.0_real64, m(1), m(2), m(3), m(4), &
                        m(5), m(6), &
                                               m(7), m(8), m(9), m(10), behind)
            end associate
            call checks%check_close("enthalpy gradient", gradient(k), (ahead - behind) / (2.0_real64 * step), tolerance)
        end do

        ! theta_w, theta_i, theta_v, rho_w, rho_i, S_c.
        x(1:6) = [0.2_real64, 0.15_real64, 1.0e-6_real64, 999.8_real64, 916.7_real64, 1.0e-7_real64]
        call TOTAL_STORED_WATER%evaluate_tangent(x(1), unit(1:6, 1), x(2), unit(1:6, 2), x(3), unit(1:6, 3), &
                                                 x(4), unit(1:6, 4), x(5), unit(1:6, 5), x(6), unit(1:6, 6), &
                                                 value, gradient(1:6))
        do k = 1, 6
            step = 1.0e-6_real64 * max(1.0_real64, abs(x(k)))
            associate (p => x(1:6) + step * unit(1:6, k), m => x(1:6) - step * unit(1:6, k))
                call TOTAL_STORED_WATER%evaluate(p(1), p(2), p(3), p(4), p(5), p(6), ahead)
                call TOTAL_STORED_WATER%evaluate(m(1), m(2), m(3), m(4), m(5), m(6), behind)
            end associate
            call checks%check_close("stored water gradient", gradient(k), (ahead - behind) / (2.0_real64 * step), tolerance)
        end do
    end subroutine test_property_tangents

    subroutine run_hcf_tests(self, checks)
        implicit none (type, external)
        class(type_hcf_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        call self%test_hcf_vg_dispatch(checks)
        call self%test_hcf_thermal_conductivity(checks)
    end subroutine run_hcf_tests

    subroutine test_hcf_vg_dispatch(self, checks)
        implicit none (type, external)
        class(type_hcf_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        type(type_config_hcf) :: config
        type(type_state) :: state
        type(holder_hcfs) :: hcf
        type(type_iapws97), target :: water
        type(type_iapws06), target :: ice
        type(type_regularized_incomplete_beta) :: incomplete_beta
        real(real64), parameter :: rho_g = 1000.0_real64 * 9.80665_real64
        real(real64) :: effective_saturation, zeta, beta_value
        real(real64) :: conductivity, expected_conductivity
        logical :: converged
        real(real64), parameter :: K_SAT = 1.0_real64, L = 0.5_real64
        real(real64), parameter :: ALPHA1 = 2.0_real64, N1 = 1.48_real64, M1 = 0.2_real64

        call config%reset()
        call config%set_hcf_values(model=HCF_MODES_BASE, k_sat=K_SAT, l=L)
        call config%set_values(swcc_model=SWCC_MODELS_VG, alpha1=ALPHA1, n1=N1, m1=M1)
        call hcf%initialize(config, water, ice)

        call state%set(pressure=-rho_g)
        conductivity = 0.0_real64
        call hcf%calc_kflh(state, conductivity)

        effective_saturation = (1.0_real64 + ALPHA1**N1)**(-M1)
        zeta = effective_saturation**(1.0_real64 / M1)
        call incomplete_beta%initialize(M1 + 1.0_real64 / N1, 1.0_real64 - 1.0_real64 / N1)
        beta_value = 0.0_real64
        converged = .false.
        call incomplete_beta%evaluate(zeta, beta_value, converged)
        expected_conductivity = K_SAT * effective_saturation**L * beta_value**2

        call checks%check_true("HCF VG incomplete beta converged through bound model", converged)
        call checks%check_close("HCF VG polymorphic calc_kflh dispatch", conductivity, expected_conductivity, 2.0e-14_real64)
    end subroutine test_hcf_vg_dispatch

    subroutine test_hcf_thermal_conductivity(self, checks)
        implicit none (type, external)
        class(type_hcf_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        type(type_config_hcf) :: config
        type(type_state) :: state
        type(holder_hcfs) :: hcf
        type(type_iapws97), target :: water
        type(type_iapws06), target :: ice
        real(real64), parameter :: rho_g = 1000.0_real64 * 9.80665_real64
        real(real64) :: gain_factor
        real(real64), parameter :: gamma_0 = 71.88875_real64
        real(real64) :: conductivity, thermal_conductivity, expected_thermal_conductivity
        real(real64) :: temperature, head, dgamma_dT

        call config%reset()
        call config%set_hcf_values(model=HCF_MODES_BASE)
        call config%set_values(swcc_model=SWCC_MODELS_VG)
        call config%set_hcf_values(k_sat=3.2e-6_real64)
        call config%set_hcf_values(gain_factor=1.0_real64)
        call config%set_hcf_values(l=0.5_real64)
        call config%set_values(alpha1=1.11_real64)
        call config%set_values(n1=1.48_real64)
        call config%set_values(m1=0.2_real64)
        call water%initialize()
        call ice%initialize()
        call hcf%initialize(config, water, ice)

        temperature = -1.0_real64
        head = -0.5_real64
        call state%set(temperature=temperature)
        call state%set(pressure=rho_g * head)
        call state%set(water_content=0.3_real64)
        call state%set(ice_content=0.0_real64)

        conductivity = 0.0_real64
        thermal_conductivity = 0.0_real64
        call hcf%calc_kflh(state, conductivity)
        call hcf%calc_klt(state, thermal_conductivity)

        dgamma_dT = -0.1425_real64 - 4.76e-4_real64 * temperature
        call config%get_hcf_values(gain_factor=gain_factor)
        expected_thermal_conductivity = conductivity * head * gain_factor * dgamma_dT / gamma_0
        call checks%check_close("Hansson thermal liquid conductivity", thermal_conductivity, &
                              expected_thermal_conductivity, 2.0e-14_real64)
        call checks%check_true("thermal liquid conductivity is active", thermal_conductivity > 0.0_real64)
    end subroutine test_hcf_thermal_conductivity

    subroutine run_phase_split_tests(self, checks)
        implicit none (type, external)
        class(type_phase_split_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        call self%test_freezing_storage_transport_split(checks)
        call self%test_liquid_pressure_driver(checks)
    end subroutine run_phase_split_tests

    subroutine test_freezing_storage_transport_split(self, checks)
        implicit none (type, external)
        class(type_phase_split_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        type(type_config_wrf) :: wrf_config
        type(type_config_gcc) :: gcc_config
        type(holder_wrfs) :: wrf
        type(holder_gccs) :: gcc
        type(type_fusion) :: fusion
        type(type_phase_split) :: split
        type(type_iapws97), target :: water
        type(type_iapws06), target :: ice
        type(type_state) :: state
        real(real64) :: dwater_dP, dwater_dT, dwater_dT_cryo
        real(real64) :: cryogenic_suction, effective_suction, ice_content
        real(real64) :: theta_total, theta_liquid, theta_ice
        real(real64) :: d_effective_dP, d_effective_dT, d_cryo_dT, freezing_level_set
        integer(int32) :: i

        call configure_wrf(wrf_config, SWCC_MODELS_VG)
        call wrf_config%set_values(theta_s=0.535_real64)
        call wrf_config%set_values(theta_r=0.05_real64)
        call wrf_config%set_values(alpha1=1.11_real64)
        call wrf_config%set_values(n1=1.48_real64)
        call wrf_config%set_values(m1=0.2_real64)
        call wrf%initialize(wrf_config)

        call gcc_config%reset()
        call gcc_config%set_values(gcc_model=GCC_TYPES_NON_SEGREGATION)
        call water%initialize()
        call ice%initialize()
        call gcc%initialize(1_int32, gcc_config, water, ice)
        call fusion%initialize(wrf, gcc, water, ice)

        call state%set(porosity=0.535_real64)

        ! The liquid follows whichever chemical-potential lowering binds, so the
        ! generalized suction is max(s_m, s_f), not their sum: a single mu_w is
        ! subject to two constraints and satisfies the stronger one. Their sum
        ! measures how far the state is from equilibrium, which is not a
        ! transport potential. Deep in the frozen zone (here s_f is two orders
        ! above s_m) the max selects s_f exactly.
        call state%set(temperature=-1.0_real64)
        call state%set(pressure=-1.0e5_real64)
        call gcc%calc(state, cryogenic_suction)
        call fusion%calc_effective_suction(state, effective_suction)
        call checks%check_close("generalized suction selects the binding constraint", &
                              effective_suction, max(cryogenic_suction, 1.0e5_real64), 1.0e-12_real64)

        ! On that branch theta_l rides the freezing characteristic and no longer
        ! responds to the pore pressure. The pressure equation does not lose its
        ! diagonal to that: the storage it needs is the TOTAL water dTheta/dp =
        ! dtheta_SWRC/ds_m, which is untouched by freezing, and a pressure
        ! change there moves ice rather than liquid.
        call fusion%calc_water_content_derivatives(state, dwater_dP, dwater_dT_cryo)
        call checks%check_close("frozen liquid content is pressure independent", dwater_dP, 0.0_real64, 1.0e-14_real64)
        call checks%check_true("frozen liquid storage gains a freezing-curve slope", dwater_dT_cryo > 0.0_real64)

        ! Above freezing psi_cryo vanishes and the relation reduces to ordinary
        ! unfrozen retention in p_w alone.
        call state%set(temperature=0.5_real64)
        call state%set(pressure=-1.0e5_real64)
        call fusion%calc_effective_suction(state, effective_suction)
        call checks%check_close("unfrozen suction reduces to the capillary term", &
                              effective_suction, 1.0e5_real64, 1.0e-12_real64)
        call fusion%calc_water_content_derivatives(state, dwater_dP, dwater_dT)
        call checks%check_true("unfrozen liquid storage retains its pore-pressure derivative", dwater_dP > 0.0_real64)
        call checks%check_close("unfrozen liquid storage has no freezing-curve slope", dwater_dT, 0.0_real64, 1.0e-14_real64)

        ! A warm, nearly saturated soil holds no ice. The generalized-Clapeyron
        ! suction is SIGNED above melting: ice is stable only where the liquid
        ! pressure is below p_i, and at +6.7 C that would take -8 MPa, so the
        ! max selects the matric branch by a margin of six orders of
        ! magnitude. Clipping s_f to zero there instead lets it tie or beat a
        ! small pore pressure, and the max returns a POSITIVE effective
        ! suction at a positive pore pressure: the retention curve of this soil then reports a liquid
        ! content below theta_s and the complement becomes ice. Measured on the
        ! clipped closure at this state: theta_i = 1.2e-2, in soil seven degrees
        ! above freezing.
        call state%set(temperature=6.7_real64)
        call state%set(pressure=2.0e3_real64)
        call gcc%calc(state, cryogenic_suction)
        call checks%check_true("freezing suction is signed above melting", cryogenic_suction < -1.0e6_real64)
        ! calc_effective_suction clamps the matric term at zero, so above
        ! saturation it publishes zero rather than the negative suction
        ! calc_phase_split works with; either way the freezing branch is not
        ! selected, which is what this measures.
        call fusion%calc_effective_suction(state, effective_suction)
        call checks%check_close("warm saturated suction is not the freezing one", effective_suction, 0.0_real64, 1.0e-12_real64)
        call fusion%calc_ice_content(state, ice_content)
        call checks%check_close("warm saturated soil carries no ice", ice_content, 0.0_real64, 0.0_real64)

        ! At the capillary/freezing crossing, the compact C1 maximum gives
        ! equal weights to both branches. This is the point where the exact
        ! maximum has a discontinuous tangent.
        call state%set(temperature=-0.1_real64)
        do i = 1, 4
            call gcc%calc(state, cryogenic_suction)
            call state%set(pressure=-cryogenic_suction)
        end do
        call gcc%calc(state, cryogenic_suction)
        call gcc%deriv_temperature(state, d_cryo_dT)
        call split%compute(fusion, state, theta_total, theta_liquid, theta_ice, &
                           suction_effective_out=effective_suction, &
                           dsuction_eff_dP_out=d_effective_dP, &
                           dsuction_eff_dT_out=d_effective_dT)
        call checks%check_true("C1 maximum rounds the suction value at the crossing", &
                             effective_suction > cryogenic_suction)
        call checks%check_close("C1 maximum shares the pressure tangent at the crossing", &
                              d_effective_dP, -0.5_real64, 1.0e-12_real64)
        call checks%check_close("C1 maximum shares the temperature tangent at the crossing", &
                              d_effective_dT, 0.5_real64 * d_cryo_dT, 1.0e-12_real64)
        call fusion%calc_freezing_level_set(state, freezing_level_set)
        call checks%check_true("C1 level set places the exact crossing inside the ice band", &
                             freezing_level_set > 0.0_real64)
    end subroutine test_freezing_storage_transport_split

    subroutine test_liquid_pressure_driver(self, checks)
        implicit none (type, external)
        class(type_phase_split_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        type(type_config_wrf) :: wrf_config
        type(type_config_gcc) :: gcc_config
        type(holder_wrfs) :: wrf
        type(holder_gccs) :: gcc
        type(type_fusion) :: fusion
        type(type_phase_split) :: split
        type(type_iapws97), target :: water
        type(type_iapws06), target :: ice
        type(type_state) :: state
        ! Mizoguchi column initial condition: theta_SWRC(-p_w0) = 0.330.
        real(real64), parameter :: p_w0 = -5.40657412e4_real64
        real(real64), parameter :: delta_p = 10.0_real64
        real(real64), parameter :: delta_T = 1.0e-5_real64
        real(real64) :: theta_total, theta_liquid, theta_ice
        real(real64) :: theta_total_warm, theta_liquid_warm, theta_ice_warm
        real(real64) :: s_eff, s_eff_warm, dSeff_dP, dSeff_dT, dtotal_dT
        real(real64) :: s_fwd, s_bwd, dSeff_dP_fd, dSeff_dT_fd
        real(real64) :: cryogenic_suction, rho_w, rho_i

        call configure_wrf(wrf_config, SWCC_MODELS_VG)
        call wrf_config%set_values(theta_s=0.535_real64)
        call wrf_config%set_values(theta_r=0.05_real64)
        call wrf_config%set_values(alpha1=1.11_real64)
        call wrf_config%set_values(n1=1.48_real64)
        call wrf_config%set_values(m1=0.2_real64)
        call wrf%initialize(wrf_config)

        call gcc_config%reset()
        call gcc_config%set_values(gcc_model=GCC_TYPES_NON_SEGREGATION)
        call water%initialize()
        call ice%initialize()
        call gcc%initialize(1_int32, gcc_config, water, ice)
        call fusion%initialize(wrf, gcc, water, ice)

        call state%set(porosity=0.535_real64)
        call state%set(ice_content=0.0_real64)

        ! --- Unlimited frozen branch: s_eff = s_f(T), so the driver loses its
        !     pressure sensitivity and keeps only the Clapeyron one. ---
        call state%set(temperature=-1.0_real64)
        call state%set(pressure=-1.0e5_real64)
        call split_here()
        call finite_difference_here()
        call checks%check_close("frozen-branch d(s_eff)/dP matches finite difference", &
                              dSeff_dP, dSeff_dP_fd, 1.0e-6_real64)
        call checks%check_close("frozen-branch d(s_eff)/dT matches finite difference", &
                              dSeff_dT, dSeff_dT_fd, 1.0e-4_real64)
        call checks%check_close("frozen branch carries no pressure sensitivity", dSeff_dP, 0.0_real64, 1.0e-14_real64)
        call checks%check_true("frozen branch carries the Clapeyron slope", dSeff_dT < -1.0e5_real64)

        ! --- Pore-volume-limited state: the suction is NOT pinned any more.
        !     The constraint is carried by the stored water instead, so the
        !     Clapeyron slope must survive here - suppressing it is exactly the
        !     apparent-capacity collapse the expelling closure removes. ---
        call state%set(temperature=-0.5_real64)
        call state%set(pressure=-1.0e3_real64)
        call split_here()
        call finite_difference_here()
        call checks%check_close("pore-limited d(s_eff)/dP matches finite difference", &
                              dSeff_dP, dSeff_dP_fd, 1.0e-4_real64)
        if (FUSION_VARIANT%expels_water()) then
            ! Nothing pins the suction, so the Clapeyron slope survives - that
            ! survival is the whole point of the expelling closure.
            call checks%check_close("pore-limited d(s_eff)/dT matches finite difference", &
                                  dSeff_dT, dSeff_dT_fd, 1.0e-4_real64)
            call checks%check_true("pore-volume limit keeps the Clapeyron coupling", dSeff_dT < -1.0e5_real64)
        else
            ! The pinned branch drops dpsi_star_dT (~10 Pa/K) and suppresses the
            ! Clapeyron coupling, which is what collapses the apparent capacity.
            call checks%check_true("limited-branch d(s_eff)/dT omits only the density-ratio term", &
                                 abs(dSeff_dT - dSeff_dT_fd) <= 5.0e1_real64)
            call checks%check_true("pore-volume limit suppresses the Clapeyron coupling", &
                                 abs(dSeff_dT_fd) < 1.0e3_real64)
            call checks%check_true("pore-volume limit revives the pressure sensitivity", abs(dSeff_dP) > 1.0e-6_real64)
        end if

        ! --- Closed material point, cooled from the melting point. ---
        call state%set(temperature=0.0_real64)
        call state%set(pressure=p_w0)
        call split%compute(fusion, state, theta_total_warm, theta_liquid_warm, theta_ice_warm, &
                           suction_effective_out=s_eff_warm)
        call checks%check_close("melting point is ice-free", theta_ice_warm, 0.0_real64, 1.0e-14_real64)
        call checks%check_close("melting-point driver reduces to the pore pressure", &
                              -s_eff_warm, p_w0, 1.0e-12_real64)

        call state%set(temperature=-0.1_real64)
        call split_here()

        call checks%check_close("cooling a closed point leaves the total water invariant", &
                              theta_total, theta_total_warm, 1.0e-12_real64)
        ! The pore cap is inactive at this state under either closure, so the
        ! retention total's zero temperature tangent must survive the expelling
        ! branch's longer cancellation too. Absolute, not relative: check_close
        ! scales its tolerance by max(1e-14, |values|), which against an exact
        ! zero demands 1e-28 and so cannot express "zero to round-off".
        call checks%check_true("total water carries no temperature tangent", abs(dtotal_dT) <= 1.0e-14_real64)
        call checks%check_true("cooling a closed point produces ice", theta_ice > 0.0_real64)
        call fusion%calc_rho_water(state, rho_w)
        call fusion%calc_rho_ice(state, rho_i)
        call checks%check_close("closed point closes the water-conservation identity", &
                              theta_liquid + (rho_i / rho_w) * theta_ice, theta_total, 1.0e-12_real64)

        ! The Clapeyron depression lands on p_l, not on p_w.
        call gcc%calc(state, cryogenic_suction)
        call checks%check_close("Clapeyron suction at -0.1 C", cryogenic_suction, 1.2249e5_real64, 5.0e-3_real64)
        call checks%check_close("driver selects the binding constraint", &
                              s_eff, max(cryogenic_suction, -p_w0), 1.0e-12_real64)
        call checks%check_true("liquid pressure is far below the pore pressure", &
                             (-s_eff) - p_w0 < -5.0e4_real64)

    contains

        subroutine split_here()
            implicit none (type, external)

            theta_total = 0.0_real64
            theta_liquid = 0.0_real64
            theta_ice = 0.0_real64
            dtotal_dT = 0.0_real64
            dSeff_dP = 0.0_real64
            dSeff_dT = 0.0_real64
            call split%compute(fusion, state, theta_total, theta_liquid, theta_ice, &
                               dtotal_dT=dtotal_dT, &
                               suction_effective_out=s_eff, &
                               dsuction_eff_dP_out=dSeff_dP, &
                               dsuction_eff_dT_out=dSeff_dT)
        end subroutine split_here

        !> Central differences of the published effective suction around the
        !> state currently held in `state`, which is restored on exit.
        subroutine finite_difference_here()
            implicit none (type, external)

            real(real64) :: pressure, temperature

            call state%get(pressure=pressure)
            call state%get(temperature=temperature)

            call state%set(pressure=pressure + delta_p)
            call fusion%calc_effective_suction(state, s_fwd)
            call state%set(pressure=pressure - delta_p)
            call fusion%calc_effective_suction(state, s_bwd)
            call state%set(pressure=pressure)
            dSeff_dP_fd = (s_fwd - s_bwd) / (2.0_real64 * delta_p)

            call state%set(temperature=temperature + delta_T)
            call fusion%calc_effective_suction(state, s_fwd)
            call state%set(temperature=temperature - delta_T)
            call fusion%calc_effective_suction(state, s_bwd)
            call state%set(temperature=temperature)
            dSeff_dT_fd = (s_fwd - s_bwd) / (2.0_real64 * delta_T)
        end subroutine finite_difference_here
    end subroutine test_liquid_pressure_driver

    subroutine run_vapor_tests(self, checks)
        implicit none (type, external)
        class(type_vapor_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        call self%test_vapor_combined_evaluation(checks)
        call self%test_iapws_memo(checks)
    end subroutine run_vapor_tests

    subroutine test_vapor_combined_evaluation(self, checks)
        implicit none (type, external)
        class(type_vapor_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        type(type_evaporation) :: evaporation
        type(type_iapws97), target :: water
        type(type_state) :: state
        real(real64) :: rh
        real(real64) :: vapor_separate, dP_separate, dT_separate
        real(real64) :: vapor_combined, dP_combined, dT_combined

        call water%initialize()
        call evaporation%initialize(water)
        call state%set(temperature=-1.0_real64)
        call state%set(pressure=-10000.0_real64)
        call state%set(air_content=0.2_real64)
        call state%set(dQa_dP=-1.0e-7_real64)
        call state%set(dQa_dT=1.0e-3_real64)
        call evaporation%calc_relative_humidity(state, rh)
        call state%set(relative_humidity=rh)

        call evaporation%calc_vapor_content(state, vapor_separate)
        call evaporation%calc_vapor_content_derivatives(state, dP_separate, dT_separate)
        call evaporation%calc_vapor_content_with_derivatives(state, vapor_combined, dP_combined, dT_combined)

        call checks%check_close("combined vapor content", vapor_combined, vapor_separate, 2.0e-14_real64)
        call checks%check_close("combined vapor pressure derivative", dP_combined, dP_separate, 2.0e-14_real64)
        call checks%check_close("combined vapor temperature derivative", dT_combined, dT_separate, 2.0e-14_real64)
    end subroutine test_vapor_combined_evaluation

    subroutine test_iapws_memo(self, checks)
        implicit none (type, external)
        class(type_vapor_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        type(type_iapws_wrapper) :: wrapper
        type(type_iapws97), target :: water
        type(type_iapws06), target :: ice
        type(type_state) :: state
        ! A warm saturated state, a frozen suction state, then the first again.
        real(real64), parameter :: temperatures(3) = [5.0_real64, -2.0_real64, 5.0_real64]
        real(real64), parameter :: pressures(3) = [2.0e4_real64, -3.0e4_real64, 2.0e4_real64]
        real(real64), parameter :: T_K(3) = temperatures + 273.15_real64
        real(real64), parameter :: P_abs(3) = [101325.0_real64 + 2.0e4_real64, 101325.0_real64, 101325.0_real64 + 2.0e4_real64]
        real(real64) :: memo(9), direct(9), unused(5)
        integer(int32) :: k

        call water%initialize()
        call ice%initialize()
        call wrapper%initialize(water, ice)
        do k = 1, size(temperatures)
            call state%set(temperature=temperatures(k))
            call state%set(pressure=pressures(k))
            ! The record of the previous state must not answer for this one.
            call read_properties(memo)
            call water%calc_rho(T_K(k), P_abs(k), direct(1))
            call water%calc_cp(T_K(k), P_abs(k), direct(2))
            call water%calc_drho_dT(T_K(k), P_abs(k), direct(3))
            call ice%calc_rho(T_K(k), P_abs(k), direct(4))
            call ice%calc_cp(T_K(k), P_abs(k), direct(5))
            ! The record fills every saturation quantity from one call with these outputs.
            call water%calc_saturation_properties(max(T_K(k), 273.16_real64), rho_vap=direct(6), drho_dT_vap=unused(1), &
                                                  drho_dP_vap=unused(2), density_dT_vap=unused(3), cp_vap=unused(4), &
                                                  latent_heat=direct(7), dlatent_heat_dT=unused(5))
            call water%calc_dcp_dT(T_K(k), P_abs(k), direct(8))
            call water%calc_dcp_dp(T_K(k), P_abs(k), direct(9))
            ! Suction holds the pressure at atmospheric, so the pressure derivative is zero there.
            if (pressures(k) < 0.0_real64) direct(9) = 0.0_real64
            call checks%check_true("an unrecorded state returns the IAPWS values", all(memo == direct))
            call wrapper%fill_properties(state)
            call read_properties(memo)
            call checks%check_true("a recorded state returns the IAPWS values", all(memo == direct))
            ! The same point again, after the state let go of its record.
            call state%set(temperature=temperatures(k), pressure=pressures(k))
            call wrapper%fill_properties(state)
            call read_properties(memo)
            call checks%check_true("a held record returns the IAPWS values", all(memo == direct))
        end do

    contains

        subroutine read_properties(values)
            implicit none (type, external)
            real(real64), intent(inout) :: values(9)

            call wrapper%calc_rho_water(state, values(1))
            call wrapper%calc_cp_water(state, values(2))
            call wrapper%calc_drho_water_dt(state, values(3))
            call wrapper%calc_rho_ice(state, values(4))
            call wrapper%calc_cp_ice(state, values(5))
            call wrapper%calc_rho_vapor_saturation(state, values(6))
            call wrapper%calc_latent_heat(state, values(7))
            call wrapper%calc_dcp_water_dt(state, values(8))
            call wrapper%calc_dcp_water_dp(state, values(9))
        end subroutine read_properties
    end subroutine test_iapws_memo

    subroutine run_phase_manager_tests(self, checks)
        implicit none (type, external)
        class(type_phase_manager_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        call self%test_saturation_pressure(checks)
        call self%test_no_spurious_ice_at_warm_state(checks)
        call self%test_blend_derivative_sweep(checks)
    end subroutine run_phase_manager_tests

    subroutine test_saturation_pressure(self, checks)
        implicit none (type, external)
        class(type_phase_manager_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        type(type_config_wrf) :: wrf_config
        type(type_config_gcc) :: gcc_config
        type(holder_wrfs) :: wrf
        type(holder_gccs) :: gcc
        type(type_phase_manager) :: phase_manager
        type(type_fusion) :: fusion_probe
        type(type_iapws97), target :: water
        type(type_iapws06), target :: ice
        type(type_state) :: state
        real(real64) :: saturation_pressure, Qw, Qi, Qa, porosity
        real(real64) :: dQw_dP, dQw_dT, dQi_dP, dQi_dT
        real(real64) :: dQw_dP_fd, dQw_dT_fd, dQi_dP_fd, dQi_dT_fd
        real(real64) :: Qw_fwd, Qw_bwd, Qi_fwd, Qi_bwd
        real(real64) :: t0, p0, fd_step_T, fd_step_P
        real(real64) :: projected_ice, ice_increment, equilibrium_error
        real(real64) :: theta_predicted, rho_w_probe, rho_i_probe
        logical :: is_saturated
        ! A warm saturated state, a warm suction, a state inside the band and two frozen ones.
        real(real64), parameter :: root_temperatures(5) = [5.0_real64, 5.0_real64, 0.0_real64, -1.0_real64, -1.0_real64]
        real(real64), parameter :: root_pressures(5) = [1.0e3_real64, -1.0e2_real64, 5.0e2_real64, 0.0_real64, 1.0e3_real64]
        real(real64) :: solved(5), solved_tangent(2, 5), tangent(2)
        logical :: solved_flag(5)
        integer(int32) :: k

        call configure_wrf(wrf_config, SWCC_MODELS_VG)
        call wrf_config%set_values(theta_s=0.535_real64)
        call wrf_config%set_values(theta_r=0.05_real64)
        call wrf_config%set_values(alpha1=1.11_real64)
        call wrf_config%set_values(n1=1.48_real64)
        call wrf_config%set_values(m1=0.2_real64)
        call wrf%initialize(wrf_config)

        call gcc_config%reset()
        call gcc_config%set_values(gcc_model=GCC_TYPES_NON_SEGREGATION)
        call water%initialize()
        call ice%initialize()
        call gcc%initialize(1_int32, gcc_config, water, ice)
        call phase_manager%initialize(gcc, wrf, water, ice)
        call fusion_probe%initialize(wrf, gcc, water, ice)

        porosity = 0.535_real64
        call state%set(temperature=-1.0_real64)
        call state%set(pressure=-5.4e4_real64)
        call state%set(porosity=porosity)
        call state%set(ice_content=0.0_real64)
        call phase_manager%update_water_phases(state)
        call state%get(water_content=Qw)
        call state%get(ice_content=Qi)
        call state%get(air_content=Qa)
        call state%get(dQw_dP=dQw_dP)
        call state%get(dQw_dT=dQw_dT)
        call state%get(dQi_dP=dQi_dP)
        call state%get(dQi_dT=dQi_dT)
        ! theta_i is a dependent state function of (T,p): a zeroed ice field is
        ! overwritten by the freezing curve, it is not carried forward.
        call checks%check_true("cold state function produces ice from T-p alone", Qi > 0.0_real64)
        call checks%check_close("cold direct phase volumes close the pore volume", Qw + Qi + Qa, porosity, 2.0e-14_real64)
        call state%set(ice_content=0.0_real64)
        call phase_manager%update_water_phases(state)
        call state%get(ice_content=Qi_fwd)
        call checks%check_close("ice content carries no history of its own", Qi_fwd, Qi, 1.0e-14_real64)

        t0 = -1.0_real64
        p0 = -5.4e4_real64
        fd_step_T = 1.0e-5_real64
        fd_step_P = 1.0e2_real64

        call state%set(temperature=t0 + fd_step_T)
        call phase_manager%update_water_phases(state)
        call state%get(water_content=Qw_fwd)
        call state%get(ice_content=Qi_fwd)
        call state%set(temperature=t0 - fd_step_T)
        call phase_manager%update_water_phases(state)
        call state%get(water_content=Qw_bwd)
        call state%get(ice_content=Qi_bwd)
        call state%set(temperature=t0)
        dQw_dT_fd = (Qw_fwd - Qw_bwd) / (2.0_real64 * fd_step_T)
        dQi_dT_fd = (Qi_fwd - Qi_bwd) / (2.0_real64 * fd_step_T)
        call checks%check_close("direct dQw/dT matches finite difference", dQw_dT, dQw_dT_fd, 1.0e-4_real64)
        call checks%check_close("state-function dQi/dT matches finite difference", dQi_dT, dQi_dT_fd, 1.0e-4_real64)

        call state%set(pressure=p0 + fd_step_P)
        call phase_manager%update_water_phases(state)
        call state%get(water_content=Qw_fwd)
        call state%get(ice_content=Qi_fwd)
        call state%set(pressure=p0 - fd_step_P)
        call phase_manager%update_water_phases(state)
        call state%get(water_content=Qw_bwd)
        call state%get(ice_content=Qi_bwd)
        call state%set(pressure=p0)
        dQw_dP_fd = (Qw_fwd - Qw_bwd) / (2.0_real64 * fd_step_P)
        dQi_dP_fd = (Qi_fwd - Qi_bwd) / (2.0_real64 * fd_step_P)
        call checks%check_close("direct dQw/dP matches finite difference", dQw_dP, dQw_dP_fd, 1.0e-4_real64)
        call checks%check_close("state-function dQi/dP matches finite difference", dQi_dP, dQi_dP_fd, 1.0e-4_real64)

        call state%set(temperature=1.0_real64)
        call state%set(pressure=-5.4e4_real64)
        call phase_manager%update_water_phases(state)
        call state%get(ice_content=Qi)
        call checks%check_close("warm direct T-p state is ice-free", Qi, 0.0_real64, 1.0e-14_real64)

        ! At zero gauge pressure s_m = 0, so Theta = theta_SWRC(s_m) = theta_s =
        ! porosity: the medium is saturated on the total/matric branch, so the
        ! saturation pressure is the pressure itself.
        call state%set(temperature=-1.0_real64)
        call state%set(pressure=0.0_real64)
        call phase_manager%update_water_phases(state)
        saturation_pressure = 1.0_real64
        is_saturated = .false.
        call phase_manager%calc_saturation_pressure(state, saturation_pressure, is_saturated)
        call checks%check_true("zero gauge pressure is saturated while frozen", is_saturated)
        call state%get(water_content=Qw)
        call state%get(ice_content=Qi)
        call state%get(air_content=Qa)
        call state%get(dQw_dP=dQw_dP)
        call state%get(dQi_dP=dQi_dP)
        call checks%check_true("saturated state has zero gas volume", abs(Qa) < 1.0e-12_real64)
        ! theta_i = (rho_w/rho_i)*(Theta - theta_w) is the complement of theta_w
        ! against Theta, not against the pore volume (see calc_phase_split,
        ! fusion.F90). Without a limit, ice being less dense than water would
        ! push theta_w+theta_i above the nominal pore volume here (the raw
        ! Clapeyron suction is far larger than the vanishing matric suction at
        ! this fully saturated state). calc_limited_cryo_suction is active at
        ! this state precisely because the unlimited split WOULD overfill the
        ! pore: it caps the cryogenic suction so theta_w+theta_i settles AT the
        ! pore volume instead of exceeding it (generalized Clapeyron with a
        ! stressed ice phase, see that routine's docstring), so the check below
        ! is now an equality up to the bisection's residual, not a volume-
        ! expansion overflow. air_content still saturates at zero either way.
        call checks%check_true("ice is present in the saturated frozen state", Qi > 0.0_real64)
        call checks%check_true("saturated phase volumes exceed the pore volume when ice is present", &
                             Qw + Qi >= 0.535_real64 - 2.0e-14_real64)
        ! Pore-volume limiter identities (this state activates
        ! calc_limited_cryo_suction, see comment above): the active constraint
        ! r*Theta+(1-r)*theta_l=phi caps theta_w+theta_i AT the pore volume and
        ! makes the p-derivatives of theta_w and theta_i cancel, since neither
        ! phase can grow without the other shrinking once the pore is full.
        ! At psi_cap=0 the compact C1 maximum keeps a bounded residual because
        ! its transition band lies above the limiter's zero-suction floor.
        ! The residual is small relative to the unlimited overfill and vanishes
        ! outside the regularization band.
        call checks%check_true("limited saturated state stays within the C1 pore tolerance", &
                             Qw + Qi <= porosity + 1.0e-2_real64)
        call checks%check_true("limited-branch volumetric derivatives cancel: d(Qw+Qi)/dP = 0", &
                             abs(dQw_dP + dQi_dP) <= 1.0e-8_real64)
        ! The two closures make different promises here, so the assertion has to
        ! follow whichever one was compiled.
        call fusion_probe%calc_rho_water(state, rho_w_probe)
        call fusion_probe%calc_rho_ice(state, rho_i_probe)
        call wrf%calc(0.0_real64, theta_predicted)
        if (FUSION_VARIANT%expels_water()) then
            ! Expelling closure: theta_i is defined as phi - theta_l, so the
            ! pore volume is an exact equality, and the stored water
            ! alpha*phi + (1-alpha)*theta_l falls BELOW what the retention curve
            ! asks for. That deficit is the water the mass balance moves out of
            ! the node - closing against theta_SWRC here would mean the
            ! constraint was being met by suppressing the phase change again.
            call checks%check_close("saturated frozen state fills the pore exactly", &
                                  Qw + Qi, porosity, 1.0e-12_real64)
            call checks%check_true("saturated frozen state stores less than the retention curve demands", &
                                 Qw + (rho_i_probe / rho_w_probe) * Qi < theta_predicted - 1.0e-6_real64)
        else
            ! Suction-pinning closure: the split stays on the retention curve,
            ! and the pore bound is approached within the compact C1 band (see
            ! the note above).
            call checks%check_close("saturated frozen state closes the water-conservation identity", &
                                  Qw + (rho_i_probe / rho_w_probe) * Qi, theta_predicted, 1.0e-10_real64)
        end if

        ! Dropping the pressure far enough takes theta(psi_cap) below the bound,
        ! which deactivates it and lets a gas phase appear. The offset has to be
        ! on the retention curve's own pressure scale, not a fixed few Pa.
        call state%set(pressure=-5.4e4_real64)
        call phase_manager%update_water_phases(state)
        call phase_manager%calc_saturation_pressure(state, saturation_pressure, is_saturated)
        call checks%check_true("state well below saturation contains gas", .not. is_saturated)
        call state%get(water_content=Qw)
        call state%get(ice_content=Qi)
        call state%get(air_content=Qa)
        call checks%check_true("unsaturated state has positive gas volume", Qa > 0.0_real64)
        call checks%check_close("unsaturated phase volumes close the pore volume", Qw + Qi + Qa, 0.535_real64, 2.0e-14_real64)

        ! The root kept for ice-free states is the one solved without it, and a
        ! frozen state is not answered from it.
        do k = 1, size(root_temperatures)
            call state%set(temperature=root_temperatures(k), pressure=root_pressures(k))
            call phase_manager%update_water_phases(state)
            call phase_manager%calc_saturation_pressure(state, solved(k), solved_flag(k), solved_tangent(:, k))
        end do
        call phase_manager%hold_unfrozen_saturation(porosity)
        do k = 1, size(root_temperatures)
            call state%set(temperature=root_temperatures(k), pressure=root_pressures(k))
            call phase_manager%update_water_phases(state)
            call phase_manager%calc_saturation_pressure(state, saturation_pressure, is_saturated, tangent)
            call checks%check_true("the kept saturation pressure is the solved one", &
                                 saturation_pressure == solved(k) .and. (is_saturated .eqv. solved_flag(k)) .and. &
                                 all(abs(tangent - solved_tangent(:, k)) <= 0.0_real64))
        end do
        call checks%check_true("a warm saturated state is saturated", solved_flag(1))
    end subroutine test_saturation_pressure

    subroutine test_no_spurious_ice_at_warm_state(self, checks)
        implicit none (type, external)
        class(type_phase_manager_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        type(type_config_wrf) :: wrf_config
        type(type_config_gcc) :: gcc_config
        type(holder_wrfs) :: wrf
        type(holder_gccs) :: gcc
        type(type_phase_manager) :: phase_manager
        type(type_iapws97), target :: water
        type(type_iapws06), target :: ice
        type(type_state) :: state
        real(real64) :: Qi, dQi_dP, dQi_dT

        call configure_wrf(wrf_config, SWCC_MODELS_VG)
        call wrf_config%set_values(theta_s=0.535_real64)
        call wrf_config%set_values(theta_r=0.05_real64)
        call wrf_config%set_values(alpha1=1.11_real64)
        call wrf_config%set_values(n1=1.48_real64)
        call wrf_config%set_values(m1=0.2_real64)
        call wrf%initialize(wrf_config)

        call gcc_config%reset()
        call gcc_config%set_values(gcc_model=GCC_TYPES_NON_SEGREGATION)
        call water%initialize()
        call ice%initialize()
        call gcc%initialize(1_int32, gcc_config, water, ice)
        call phase_manager%initialize(gcc, wrf, water, ice)

        call state%set(porosity=0.535_real64)
        call state%set(ice_content=0.0_real64)
        call state%set(temperature=6.7_real64)
        call state%set(pressure=-54066.0_real64)
        call phase_manager%update_water_phases(state)

        call state%get(ice_content=Qi)
        call state%get(dQi_dP=dQi_dP)
        call state%get(dQi_dT=dQi_dT)

        call checks%check_close("warm initial condition is exactly ice-free", Qi, 0.0_real64, 0.0_real64)
        call checks%check_close("warm initial condition has zero dQi/dP", dQi_dP, 0.0_real64, 0.0_real64)
        call checks%check_close("warm initial condition has zero dQi/dT", dQi_dT, 0.0_real64, 0.0_real64)
    end subroutine test_no_spurious_ice_at_warm_state

    subroutine test_blend_derivative_sweep(self, checks)
        implicit none (type, external)
        class(type_phase_manager_tests), intent(in) :: self
        type(type_test_checks), intent(inout) :: checks

        type(type_config_wrf) :: wrf_config
        type(type_config_gcc) :: gcc_config
        type(holder_wrfs) :: wrf
        type(holder_gccs) :: gcc
        type(type_phase_manager) :: phase_manager
        type(type_iapws97), target :: water
        type(type_iapws06), target :: ice
        type(type_state) :: state
        real(real64), parameter :: pressures(7) = &
            [-3.0e4_real64, -2.0e4_real64, -1.2e4_real64, -8.0e3_real64, -4.0e3_real64, -1.0e3_real64, 0.0_real64]
        real(real64), parameter :: delta_p = 10.0_real64
        real(real64), parameter :: delta_T = 1.0e-5_real64
        real(real64), parameter :: rel_tol = 1.0e-4_real64
        real(real64), parameter :: dP_abs_floor = 1.0e-5_real64
        real(real64), parameter :: dT_abs_floor = 1.0e-3_real64
        real(real64) :: porosity, t0
        real(real64) :: Qw, dQw_dP, dQw_dT
        real(real64) :: Qw_fwd, Qw_bwd, dQw_dP_fd, dQw_dT_fd
        integer(int32) :: i, fail_count
        character(len=96) :: label

        call configure_wrf(wrf_config, SWCC_MODELS_VG)
        call wrf_config%set_values(theta_s=0.52_real64)
        call wrf_config%set_values(theta_r=0.05_real64)
        call wrf_config%set_values(alpha1=1.11_real64)
        call wrf_config%set_values(n1=1.48_real64)
        call wrf_config%set_values(m1=0.2_real64)
        call wrf%initialize(wrf_config)

        call gcc_config%reset()
        call gcc_config%set_values(gcc_model=GCC_TYPES_NON_SEGREGATION)
        call water%initialize()
        call ice%initialize()
        call gcc%initialize(1_int32, gcc_config, water, ice)
        call phase_manager%initialize(gcc, wrf, water, ice)

        porosity = 0.535_real64
        t0 = -1.0_real64
        call state%set(porosity=porosity)
        call state%set(ice_content=0.0_real64)

        fail_count = 0
        do i = 1, size(pressures)
            call state%set(temperature=t0)
            call state%set(pressure=pressures(i))
            call phase_manager%update_water_phases(state)
            call state%get(water_content=Qw)
            call state%get(dQw_dP=dQw_dP)
            call state%get(dQw_dT=dQw_dT)

            call state%set(pressure=pressures(i) + delta_p)
            call phase_manager%update_water_phases(state)
            call state%get(water_content=Qw_fwd)
            call state%set(pressure=pressures(i) - delta_p)
            call phase_manager%update_water_phases(state)
            call state%get(water_content=Qw_bwd)
            call state%set(pressure=pressures(i))
            dQw_dP_fd = (Qw_fwd - Qw_bwd) / (2.0_real64 * delta_p)

            call state%set(temperature=t0 + delta_T)
            call phase_manager%update_water_phases(state)
            call state%get(water_content=Qw_fwd)
            call state%set(temperature=t0 - delta_T)
            call phase_manager%update_water_phases(state)
            call state%get(water_content=Qw_bwd)
            call state%set(temperature=t0)
            dQw_dT_fd = (Qw_fwd - Qw_bwd) / (2.0_real64 * delta_T)

            write (label, '(A,ES10.3,A)') "blend sweep dQw/dP at p=", pressures(i), " Pa"
            if (.not. within_tolerance(dQw_dP, dQw_dP_fd, dP_abs_floor)) fail_count = fail_count + 1
            call checks%check_true(trim(label), within_tolerance(dQw_dP, dQw_dP_fd, dP_abs_floor))

            write (label, '(A,ES10.3,A)') "blend sweep dQw/dT at p=", pressures(i), " Pa"
            if (.not. within_tolerance(dQw_dT, dQw_dT_fd, dT_abs_floor)) fail_count = fail_count + 1
            call checks%check_true(trim(label), within_tolerance(dQw_dT, dQw_dT_fd, dT_abs_floor))
        end do

        if (fail_count > 0) write (error_unit, '(A,I0,A)') "blend derivative sweep: ", fail_count, " point(s) failed"

    contains

        !> Relative error < rel_tol, OR absolute error < abs_floor: the second
        !> leg only matters where the compared derivative itself is small
        !> (see the routine's docstring for which residual it covers here).
        function within_tolerance(analytic, fd, abs_floor) result(ok)
            implicit none (type, external)
            real(real64), intent(in) :: analytic, fd, abs_floor
            logical :: ok
            real(real64) :: diff, scale

            diff = abs(analytic - fd)
            scale = max(abs(analytic), abs(fd), tiny(1.0_real64))
            ok = (diff <= rel_tol * scale) .or. (diff <= abs_floor)
        end function within_tolerance
    end subroutine test_blend_derivative_sweep

    subroutine run_hot_path_benchmark(self)
        implicit none (type, external)
        class(type_hot_path_benchmark), intent(in) :: self

        call self%benchmark_hot_paths()
    end subroutine run_hot_path_benchmark

    subroutine benchmark_hot_paths(self)
        implicit none (type, external)
        class(type_hot_path_benchmark), intent(in) :: self

        real(real64) :: h_crit, alpha1, alpha2, n1, m1, n2, m2
        integer(int32), parameter :: beta_evaluations = 2000000
        integer(int32), parameter :: hcf_evaluations = 1000000
        integer(int32), parameter :: capacity_gets = 10000000
        integer(int32), parameter :: capacity_scans = 100000
        integer(int32), parameter :: wrf_initializations = 2000
        integer(int32), parameter :: vapor_evaluations = 20000
        real(real64), parameter :: rho_g = 1000.0_real64 * 9.80665_real64
        type(type_regularized_incomplete_beta) :: incomplete_beta
        type(type_config_wrf) :: wrf_config
        type(type_config_hcf) :: hcf_config
        type(holder_wrfs) :: wrf
        type(holder_hcfs) :: hcf_beta, hcf_closed
        type(type_state) :: state
        type(type_iapws97), target :: water
        type(type_iapws06), target :: ice
        type(type_evaporation) :: evaporation
        integer(int64) :: clock_start, clock_end, clock_rate
        integer(int32) :: i, j
        real(real64) :: value, x, pressure, checksum, elapsed_seconds
        real(real64) :: h_abs_min, h_abs_max, h_abs, fraction
        real(real64) :: derivative, maximum_derivative, x_peak
        real(real64) :: rh, dvapor_dP, dvapor_dT
        logical :: converged

        call system_clock(count_rate=clock_rate)
        call water%initialize()

        call incomplete_beta%initialize(0.2_real64 + 1.0_real64 / 1.48_real64, 1.0_real64 - 1.0_real64 / 1.48_real64)
        checksum = 0.0_real64
        call system_clock(clock_start)
        do i = 1, beta_evaluations
            x = 0.01_real64 + 0.98_real64 * real(mod(i, 997), real64) / 996.0_real64
            value = 0.0_real64
            converged = .false.
            call incomplete_beta%evaluate(x, value, converged)
            if (converged) checksum = checksum + value
        end do
        call system_clock(clock_end)
        elapsed_seconds = real(clock_end - clock_start, real64) / real(clock_rate, real64)
        call self%report_benchmark("incomplete beta evaluate", elapsed_seconds, beta_evaluations, checksum)

        call configure_wrf(wrf_config, SWCC_MODELS_VG)

        call wrf_config%get_values(alpha1=alpha1, n1=n1, m1=m1)
        call wrf_config%get_modified_values(h_crit=h_crit, alpha2=alpha2, n2=n2, m2=m2)
        call wrf%initialize(wrf_config)
        checksum = 0.0_real64
        call system_clock(clock_start)
        do i = 1, capacity_gets
            value = 0.0_real64
            call wrf%calc_lscheme_capacity(value)
            checksum = checksum + value
        end do
        call system_clock(clock_end)
        elapsed_seconds = real(clock_end - clock_start, real64) / real(clock_rate, real64)
        call self%report_benchmark("cached capacity get", elapsed_seconds, capacity_gets, checksum)

        h_abs_min = min(abs(h_crit), 1.0_real64 / alpha1, 1.0_real64 / alpha2) * 1.0e-4_real64
        h_abs_max = max(abs(h_crit), 1.0_real64 / alpha1, 1.0_real64 / alpha2) * 1.0e4_real64
        checksum = 0.0_real64
        call system_clock(clock_start)
        do i = 1, capacity_scans
            maximum_derivative = 0.0_real64
            do j = 0, 96
                fraction = real(j, real64) / 96.0_real64
                h_abs = exp(log(h_abs_min) + fraction * (log(h_abs_max) - log(h_abs_min)))
                derivative = 0.0_real64
                call wrf%deriv(-h_abs, derivative)
                maximum_derivative = max(maximum_derivative, derivative)
            end do
            x_peak = ((n1 - 1.0_real64) / &
                      (m1 * n1 + 1.0_real64))**(1.0_real64 / n1)
            derivative = 0.0_real64
            call wrf%deriv(-x_peak / alpha1, derivative)
            maximum_derivative = max(maximum_derivative, derivative)
            x_peak = ((n2 - 1.0_real64) / &
                      (m2 * n2 + 1.0_real64))**(1.0_real64 / n2)
            derivative = 0.0_real64
            call wrf%deriv(-x_peak / alpha2, derivative)
            maximum_derivative = max(maximum_derivative, derivative)
            derivative = 0.0_real64
            call wrf%deriv(h_crit * (1.0_real64 + 1.0e-8_real64), derivative)
            maximum_derivative = max(maximum_derivative, derivative)
            checksum = checksum + maximum_derivative / rho_g
        end do
        call system_clock(clock_end)
        elapsed_seconds = real(clock_end - clock_start, real64) / real(clock_rate, real64)
        call self%report_benchmark("legacy-equivalent capacity scan", elapsed_seconds, capacity_scans, checksum)

        checksum = 0.0_real64
        call system_clock(clock_start)
        do i = 1, wrf_initializations
            call wrf%initialize(wrf_config)
            value = 0.0_real64
            call wrf%calc_lscheme_capacity(value)
            checksum = checksum + value
        end do
        call system_clock(clock_end)
        elapsed_seconds = real(clock_end - clock_start, real64) / real(clock_rate, real64)
        call self%report_benchmark("WRF initialize and capacity scan", elapsed_seconds, wrf_initializations, checksum)

        call evaporation%initialize(water)
        call state%set(temperature=-1.0_real64)
        call state%set(pressure=-10000.0_real64)
        call state%set(air_content=0.2_real64)
        call state%set(dQa_dP=-1.0e-7_real64)
        call state%set(dQa_dT=1.0e-3_real64)
        call evaporation%calc_relative_humidity(state, rh)
        call state%set(relative_humidity=rh)

        checksum = 0.0_real64
        call system_clock(clock_start)
        do i = 1, vapor_evaluations
            value = 0.0_real64
            dvapor_dP = 0.0_real64
            dvapor_dT = 0.0_real64
            call evaporation%calc_vapor_content(state, value)
            call evaporation%calc_vapor_content_derivatives(state, dvapor_dP, dvapor_dT)
            checksum = checksum + value + dvapor_dP + dvapor_dT
        end do
        call system_clock(clock_end)
        elapsed_seconds = real(clock_end - clock_start, real64) / real(clock_rate, real64)
        call self%report_benchmark("separate vapor value and derivatives", elapsed_seconds, vapor_evaluations, checksum)

        checksum = 0.0_real64
        call system_clock(clock_start)
        do i = 1, vapor_evaluations
            value = 0.0_real64
            dvapor_dP = 0.0_real64
            dvapor_dT = 0.0_real64
            call evaporation%calc_vapor_content_with_derivatives(state, value, dvapor_dP, dvapor_dT)
            checksum = checksum + value + dvapor_dP + dvapor_dT
        end do
        call system_clock(clock_end)
        elapsed_seconds = real(clock_end - clock_start, real64) / real(clock_rate, real64)
        call self%report_benchmark("combined vapor value and derivatives", elapsed_seconds, vapor_evaluations, checksum)

        call hcf_config%reset()
        call hcf_config%set_hcf_values(model=HCF_MODES_BASE)
        call hcf_config%set_values(swcc_model=SWCC_MODELS_VG)
        call hcf_config%set_hcf_values(k_sat=1.0_real64)
        call hcf_config%set_hcf_values(l=0.5_real64)
        call hcf_config%set_values(alpha1=2.0_real64)
        call hcf_config%set_values(n1=1.48_real64)
        call hcf_config%set_values(m1=0.2_real64)
        call hcf_beta%initialize(hcf_config, water, ice)

        call hcf_config%set_values(n1=2.0_real64)
        call hcf_config%set_values(m1=0.5_real64)
        call hcf_closed%initialize(hcf_config, water, ice)

        pressure = -rho_g
        call state%set(pressure=pressure)
        checksum = 0.0_real64
        call system_clock(clock_start)
        do i = 1, hcf_evaluations
            value = 0.0_real64
            call hcf_closed%calc_kflh(state, value)
            checksum = checksum + value
        end do
        call system_clock(clock_end)
        elapsed_seconds = real(clock_end - clock_start, real64) / real(clock_rate, real64)
        call self%report_benchmark("HCF VG closed form", elapsed_seconds, hcf_evaluations, checksum)

        checksum = 0.0_real64
        call system_clock(clock_start)
        do i = 1, hcf_evaluations
            value = 0.0_real64
            call hcf_beta%calc_kflh(state, value)
            checksum = checksum + value
        end do
        call system_clock(clock_end)
        elapsed_seconds = real(clock_end - clock_start, real64) / real(clock_rate, real64)
        call self%report_benchmark("HCF VG incomplete beta", elapsed_seconds, hcf_evaluations, checksum)
    end subroutine benchmark_hot_paths

    subroutine report_benchmark(self, name, elapsed_seconds, evaluations, checksum)
        implicit none (type, external)
        class(type_hot_path_benchmark), intent(in) :: self
        character(len=*), intent(in) :: name
        real(real64), intent(in) :: elapsed_seconds
        integer(int32), intent(in) :: evaluations
        real(real64), intent(in) :: checksum

        real(real64) :: nanoseconds_per_evaluation

        nanoseconds_per_evaluation = elapsed_seconds * 1.0e9_real64 / real(evaluations, real64)
        write (output_unit, '(A,A,A,F10.6,A,F12.3,A,ES16.8)') &
            "BENCH: ", trim(name), " total[s]=", elapsed_seconds, &
            " ns/eval=", nanoseconds_per_evaluation, " checksum=", checksum
    end subroutine report_benchmark

    !> A retention configuration every test that needs one starts from.
    subroutine configure_wrf(config, model_id)
        implicit none (type, external)
        type(type_config_wrf), intent(inout) :: config
        integer(int32), intent(in) :: model_id

        call config%reset()
        call config%set_base_values(material_id=1)
        call config%set_values(swcc_model=SWCC_MODELS%to_id(SWCC_MODELS%to_name(model_id)))
        call config%set_values(theta_s=0.45_real64)
        call config%set_values(theta_r=0.05_real64)
        call config%set_values(alpha1=2.0_real64)
        call config%set_values(n1=2.0_real64)
        call config%set_values(m1=0.5_real64)
        call config%set_values(h_crit=-0.05_real64)
        call config%set_values(alpha2=0.2_real64)
        call config%set_values(n2=3.0_real64)
        call config%set_values(m2=2.0_real64 / 3.0_real64)
        call config%set_values(w1=0.4_real64)
        call config%set_values(w2=0.6_real64)

        if (model_id == SWCC_MODELS_BC .or. model_id == SWCC_MODELS_KO) then
            call config%set_values(alpha1=-0.5_real64)
            call config%set_values(n1=2.0_real64)
        end if
    end subroutine configure_wrf

    subroutine check_close(self, name, actual, expected, relative_tolerance)
        implicit none (type, external)
        class(type_test_checks), intent(inout) :: self
        character(len=*), intent(in) :: name
        real(real64), intent(in) :: actual
        real(real64), intent(in) :: expected
        real(real64), intent(in) :: relative_tolerance

        real(real64) :: scale

        scale = max(1.0e-14_real64, abs(actual), abs(expected))
        if (abs(actual - expected) <= relative_tolerance * scale) then
            write (output_unit, '(A)') "PASS: "//trim(name)
        else
            self%failures = self%failures + 1
            write (error_unit, '(A)') "FAIL: "//trim(name)
            write (error_unit, '(A,ES24.16)') "  actual   = ", actual
            write (error_unit, '(A,ES24.16)') "  expected = ", expected
        end if
    end subroutine check_close

    subroutine check_true(self, name, condition)
        implicit none (type, external)
        class(type_test_checks), intent(inout) :: self
        character(len=*), intent(in) :: name
        logical, intent(in) :: condition

        if (condition) then
            write (output_unit, '(A)') "PASS: "//trim(name)
        else
            self%failures = self%failures + 1
            write (error_unit, '(A)') "FAIL: "//trim(name)
        end if
    end subroutine check_true

    !> Stop with a failure when a check failed.
    subroutine finish_checks(self)
        implicit none (type, external)
        class(type_test_checks), intent(in) :: self

        if (self%failures > 0) then
            write (error_unit, '(A,I0)') "FAILED test_constitutive checks: ", self%failures
            error stop 1
        end if
        write (output_unit, '(A)') "All test_constitutive checks passed."
    end subroutine finish_checks

end module test_constitutive_suite

program test_constitutive
    use :: test_constitutive_suite, only: type_constitutive_test_suite
    implicit none (type, external)

    ! The suite lives in a block: a main program's own variables are implicitly saved.
    block
        type(type_constitutive_test_suite) :: suite

        call suite%run()
    end block
end program test_constitutive
