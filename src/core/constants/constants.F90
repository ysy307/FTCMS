module core_constants
    use :: core_physical_constants, only: gravity_acceleration, reference_water_density
    use :: core_constants_ids, only: bc_data_providers, coefficient_evaluations, comp_types, constitutive_properties, fe_spaces, &
            file_formats, flux_limiters, flux_spaces, gcc_types, hcf_modes, hcf_viscosity_types, hydraulic_bc_types, ic_methods, &
            ic_targets, node_placements, nonlinear_criteria, nonlinear_logic, nonlinear_norm_criteria, nonlinear_solver, &
            norm_types, output_types, penalty_symmetries, physics_types, physics_units, potential_bases, swcc_models, &
            thermal_bc_types
    use :: core_constants_values, only: time_units
    use :: core_constants_error, only: error_codes

    implicit none (type, external)
    private
    public :: gravity_acceleration, reference_water_density, bc_data_providers, coefficient_evaluations, comp_types, &
            constitutive_properties, fe_spaces, file_formats, flux_limiters, flux_spaces, gcc_types, hcf_modes, &
            hcf_viscosity_types, hydraulic_bc_types, ic_methods, ic_targets, node_placements, nonlinear_criteria, &
            nonlinear_logic, nonlinear_norm_criteria, nonlinear_solver, norm_types, penalty_symmetries, potential_bases, &
            output_types, physics_types, physics_units, swcc_models, thermal_bc_types, time_units, error_codes

end module core_constants
