module module_core
    use :: core_constants, only: bc_data_providers, coefficient_evaluations, comp_types, constitutive_properties, error_codes, &
            fe_spaces, file_formats, flux_limiters, flux_spaces, gcc_types, gravity_acceleration, hcf_modes, hcf_viscosity_types, &
            hydraulic_bc_types, ic_methods, ic_targets, nonlinear_criteria, nonlinear_logic, nonlinear_norm_criteria, &
            node_placements, nonlinear_solver, norm_types, penalty_symmetries, potential_bases, &
            output_types, physics_types, physics_units, reference_water_density, swcc_models, thermal_bc_types, time_units
    use :: core_validation_error, only: ERROR
    use :: core_types, only: type_config_bc, type_config_constitutive, type_config_gcc, type_config_hcf, type_config_ic, &
            type_config_output_manager, type_config_time, type_config_time_ats, type_config_wrf, type_coordinate_dp, &
            type_state, type_state_thc
    use, intrinsic :: iso_fortran_env, only: int32, output_unit, real64
    implicit none (type, external)
    private
    public :: bc_data_providers, coefficient_evaluations, comp_types, constitutive_properties, error_codes, fe_spaces, &
            file_formats, flux_limiters, flux_spaces, gcc_types, gravity_acceleration, hcf_modes, hcf_viscosity_types, &
            hydraulic_bc_types, ic_methods, ic_targets, nonlinear_criteria, nonlinear_logic, nonlinear_norm_criteria, &
            node_placements, nonlinear_solver, norm_types, penalty_symmetries, potential_bases, &
            output_types, physics_types, physics_units, reference_water_density, swcc_models, thermal_bc_types, time_units, &
            ERROR, type_config_bc, &
            type_config_constitutive, type_config_gcc, type_config_hcf, type_config_ic, type_config_output_manager, &
            type_config_time, type_config_time_ats, type_config_wrf, type_coordinate_dp, type_state, type_state_thc
end module module_core
