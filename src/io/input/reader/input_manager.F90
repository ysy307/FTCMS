!> The input layer: every reader of the project's JSON files and the
!> translation of what they read into the configuration types.
!>
!> The readers and the translator are one module so each can use what the
!> others read; outside it, only `type_input` and the translators are seen.
module io_input
    use, intrinsic :: iso_fortran_env, only: int32, output_unit, real64
    use, intrinsic :: iso_c_binding, only: c_ptr
    use :: stdlib_strings, only: to_string, strip, ends_with
    use :: module_core, only: COEFFICIENT_EVALUATIONS, error_codes, FE_SPACES, FLUX_LIMITERS, FLUX_SPACES, PENALTY_SYMMETRIES, &
            POTENTIAL_BASES, NODE_PLACEMENTS, hcf_viscosity_types, IC_TARGETS, &
            nonlinear_criteria, nonlinear_logic, nonlinear_norm_criteria, nonlinear_solver, norm_types, PHYSICS_TYPES, &
            physics_units, ERROR, swcc_models, bc_data_providers, hydraulic_bc_types, ic_methods, thermal_bc_types, &
            type_coordinate_dp, constitutive_properties, file_formats, gcc_types, gravity_acceleration, hcf_modes, &
            output_types, reference_water_density, time_units, type_config_bc, type_config_constitutive, &
            type_config_gcc, type_config_hcf, type_config_ic, type_config_output_manager, type_config_time, &
            type_config_time_ats, type_config_wrf
    use :: io_input_base, only: type_json_document, abst_input
    use :: core_constants_ids, only: IC_TARGETS_COUNT, PHYSICS_TYPES_COUNT
    use :: core_parallel_mpi, only: type_communicator
    use :: core_allocate, only: allocate_array
    use :: stdlib_logger, only: global_logger
    use :: domain_mesh_plex, only: type_mesh_plex
    implicit none (type, external)
    private

    public :: type_input
    public :: BOUNDARY_TRANSLATOR, INITIAL_TRANSLATOR, TIME_TRANSLATOR, PROPERTY_TRANSLATOR, MODEL_TRANSLATOR, &
        OUTPUT_TRANSLATOR
    public :: type_assimilation_settings

    ! ==== from basic_interface.F90 ====
    character(*), parameter :: thermal = "thermal"
    character(*), parameter :: hydraulic = "hydraulic"
    character(*), parameter :: mechanical = "mechanical"
    character(*), parameter :: calculate_thermal = "calculate_thermal"
    character(*), parameter :: calculate_hydraulic = "calculate_hydraulic"
    character(*), parameter :: calculate_mechanical = "calculate_mechanical"
    character(*), parameter :: enable_vapor_transport = "enable_vapor_transport"

    !!------------------------------------------------------------------------------------------------------------------------------
    type :: type_simulation_settings
        private
        character(:), allocatable :: title
        integer(int32) :: calculate_type
        integer(int32) :: calculate_dimension
        !> Which of the mesh file's x, y and z the analysis is in, one per dimension.
        integer(int32), allocatable :: axes(:)
    contains
        procedure, public, pass(self) :: display => display_simulation_settings
    end type type_simulation_settings

    interface
        module subroutine display_simulation_settings(self)
            implicit none (type, external)
            class(type_simulation_settings), intent(in) :: self
        end subroutine display_simulation_settings
    end interface
    !!------------------------------------------------------------------------------------------------------------------------------
    type :: type_analysis_controls
        private
        logical :: is_active(IC_TARGETS_COUNT)
        logical :: enable_vapor_transport = .true.
        !> Whether the heat equation carries the sensible heat of the liquid flux.
        logical :: enable_heat_advection = .true.
        character(:), allocatable :: coupling_mode
    contains
        procedure, public, pass(self) :: display => display_analysis_controls
    end type type_analysis_controls

    interface
        module subroutine display_analysis_controls(self)
            implicit none (type, external)
            class(type_analysis_controls), intent(in) :: self
        end subroutine display_analysis_controls
    end interface
    !!------------------------------------------------------------------------------------------------------------------------------
    type :: type_geometry_settings
        private
        character(:), allocatable :: file_name
        integer(int32) :: integration_order
        character(:), allocatable :: integration_type
        real(real64), allocatable :: integration_points(:)
    contains
        procedure, public, pass(self) :: display => display_geometry_settings
    end type type_geometry_settings

    interface
        module subroutine display_geometry_settings(self)
            implicit none (type, external)
            class(type_geometry_settings), intent(in) :: self

        end subroutine display_geometry_settings
    end interface
    !!------------------------------------------------------------------------------------------------------------------------------

    type :: type_materials_water_characteristic_curve
        private
        integer(int32) :: model_number = -1
        integer(int32) :: unit = -1
        real(real64) :: theta_s = 0.0_real64
        real(real64) :: theta_r = 0.0_real64
        real(real64) :: alpha1 = 0.0_real64
        real(real64) :: n1 = 0.0_real64
        real(real64) :: m1 = 0.0_real64
        real(real64) :: w1 = 0.0_real64
        real(real64) :: h_crit = 0.0_real64
        real(real64) :: alpha2 = 0.0_real64
        real(real64) :: n2 = 0.0_real64
        real(real64) :: m2 = 0.0_real64
        real(real64) :: w2 = 0.0_real64
        real(real64) :: l = 0.0_real64
    end type type_materials_water_characteristic_curve

    type :: type_phase_change
        private
        !> Whether the equilibrium model segregates the ice.
        logical :: segregation = .false.
        real(real64) :: segregation_potential = 0.0_real64
        real(real64) :: T_fringe_low = -1.0_real64
        real(real64) :: T_fringe_high = 0.0_real64
    end type type_phase_change

    type :: type_hydraulic_conductivity_model
        private
        integer(int32) :: model_number
        real(real64) :: saturated_conductivity
        real(real64) :: impedance_factor
        integer(int32) :: water_viscosity_model
        real(real64) :: gain_factor
    end type type_hydraulic_conductivity_model


    type :: type_materials_gcc
        private
        logical :: is_segregation
        character(:), allocatable :: unit
    end type type_materials_gcc

    type :: type_materials_density
        private
        real(real64), allocatable :: value(:)
    end type type_materials_density

    type :: type_materials_specific_heat
        private
        real(real64), allocatable :: value(:)
    end type type_materials_specific_heat

    type :: type_materials_volumetric_heat_capacity
        private
        real(real64), allocatable :: value(:)
        real(real64), allocatable :: params(:)
    end type type_materials_volumetric_heat_capacity

    type :: type_materials_thermal_conductivity
        private
        real(real64), allocatable :: value(:)
        logical :: is_dispersed
        real(real64), allocatable :: dispersivity(:)
        real(real64), allocatable :: params(:)
    end type type_materials_thermal_conductivity

    type :: type_material_settings
        private
        integer(int32) :: id
        character(:), allocatable :: name
        logical :: is_active(PHYSICS_TYPES_COUNT)
        integer(int32) :: phase
        type(type_materials_density) :: density
        type(type_materials_specific_heat) :: specific_heat
        type(type_materials_volumetric_heat_capacity) :: volumetric_heat_capacity
        type(type_materials_thermal_conductivity) :: thermal_conductivity

        type(type_materials_water_characteristic_curve) :: water_characteristic_curve
        type(type_phase_change) :: phase_change
        type(type_hydraulic_conductivity_model) :: hydraulic_conductivity_model
        !> Specific storage of the hydraulic storage, 1/Pa.
        real(real64) :: specific_storage = 0.0_real64
    contains
        procedure, public, pass(self) :: display => display_material_settings
        ! procedure, pass(self) :: get_density_info => get_density_info_material_settings
        ! procedure, pass(self) :: get_specific_heat_info => get_specific_heat_info_material_settings
        ! procedure, pass(self) :: get_volumetric_heat_capacity_info => get_volumetric_heat_capacity_info_material_settings
        ! procedure, pass(self) :: get_thermal_conductivity_info => get_thermal_conductivity_info_material_settings
        ! procedure, pass(self) :: get_wrf_info => get_wrf_info_material_settings
        ! procedure, pass(self) :: get_gcc_info => get_gcc_info_material_settings
        ! procedure, pass(self) :: get_hcf_info => get_hcf_info_material_settings
    end type type_material_settings

    interface
        module subroutine display_material_settings(self)
            implicit none (type, external)
            class(type_material_settings), intent(in) :: self
        end subroutine display_material_settings

        ! module subroutine get_density_info_material_settings(self, density_info)
        !     implicit none
        !     class(type_material_settings), intent(in) :: self
        !     type(type_physics_info), intent(inout) :: density_info
        ! end subroutine get_density_info_material_settings

        ! module subroutine get_specific_heat_info_material_settings(self, specific_heat_info)
        !     implicit none
        !     class(type_material_settings), intent(in) :: self
        !     type(type_physics_info), intent(inout) :: specific_heat_info

        ! end subroutine get_specific_heat_info_material_settings

        ! module subroutine get_volumetric_heat_capacity_info_material_settings(self, volumetric_heat_capacity_info)
        !     implicit none
        !     class(type_material_settings), intent(in) :: self
        !     type(type_physics_info), intent(inout) :: volumetric_heat_capacity_info

        ! end subroutine get_volumetric_heat_capacity_info_material_settings

        ! module subroutine get_thermal_conductivity_info_material_settings(self, thermal_conductivity_info)
        !     implicit none
        !     class(type_material_settings), intent(in) :: self
        !     type(type_physics_info), intent(inout) :: thermal_conductivity_info

        ! end subroutine get_thermal_conductivity_info_material_settings

        ! module subroutine get_wrf_info_material_settings(self, wrf_info)
        !     implicit none
        !     class(type_material_settings), intent(in) :: self
        !     type(type_wrf_params), intent(inout) :: wrf_info

        ! end subroutine get_wrf_info_material_settings

        ! module subroutine get_gcc_info_material_settings(self, gcc_info)
        !     implicit none
        !     class(type_material_settings), intent(in) :: self
        !     integer(int32), intent(inout) :: gcc_info

        ! end subroutine get_gcc_info_material_settings

        ! module subroutine get_hcf_info_material_settings(self, hcf_info)
        !     implicit none
        !     class(type_material_settings), intent(in) :: self
        !     type(type_hcf_params), intent(inout) :: hcf_info

        ! end subroutine get_hcf_info_material_settings
    end interface
    !!------------------------------------------------------------------------------------------------------------------------------
    type :: type_convergence_criteria
        private
        integer(int32) :: criteria
        integer(int32) :: logic
        real(real64) :: absolute_tolerance
        real(real64) :: relative_tolerance
    end type type_convergence_criteria

    type :: type_convergence
        private
        integer(int32) :: use_criteria
        integer(int32) :: norm_type
        integer(int32) :: use_logic
        type(type_convergence_criteria) :: residual
        type(type_convergence_criteria) :: update
        !> Conserved-quantity convergence tolerances (used when use_criteria == CONSERVED)
        real(real64) :: atol_enthalpy = 1.0e2_real64
        real(real64) :: atol_density = 1.0e-3_real64
        real(real64) :: rtol_conserved = 1.0e-3_real64
        real(real64) :: residual_eps = 1.0e-1_real64
    end type type_convergence

    type :: type_nonlinear_solver
        private
        integer(int32) :: method
        integer(int32) :: update_frequency
        integer(int32) :: max_iterations
        type(type_convergence) :: convergence
    end type type_nonlinear_solver

    type :: type_linear_solver
        private
        integer(int32) :: max_iterations = 10000
        real(real64) :: tolerance = 1.0e-6_real64
        !> Raw PETSc option string, inserted into the option database before
        !> KSPSetFromOptions. Anything -ksp_*/-pc_* accepts can be set here.
        character(len=512) :: petsc_options = ''
    end type type_linear_solver

    type :: type_solver_settings
        private
        integer(int32) :: bdf_order
        character(:), allocatable :: reordering
        character(:), allocatable :: coloring
        type(type_nonlinear_solver) :: nonlinear_solver
        type(type_linear_solver) :: linear_solver
    contains
        procedure, public, pass(self) :: display => display_parameters_solver_settings
        procedure, public, pass(self) :: get_options => get_options_solver_settings
    end type

    interface
        module subroutine display_parameters_solver_settings(self)
            implicit none (type, external)
            class(type_solver_settings), intent(in) :: self
        end subroutine display_parameters_solver_settings
    end interface
    !!------------------------------------------------------------------------------------------------------------------------------
    !> The discretisation each governing equation is solved in, indexed by `PHYSICS_TYPES` id.
    !>
    !> Every equation takes the same choices, so heat, water and deformation are
    !> configured alike: the finite element space (`FE_SPACES` id), its polynomial
    !> degree, where the constitutive laws are evaluated
    !> (`COEFFICIENT_EVALUATIONS` id), the space of the flux of an equation that has one
    !> (`FLUX_SPACES` id) and the nodes of a Lagrange potential (`NODE_PLACEMENTS` id), 0 where
    !> the input states none. An equation whose cells share
    !> no unknowns may state the polynomials of its potential (`POTENTIAL_BASES` id), the
    !> symmetry of its penalty form (`PENALTY_SYMMETRIES` id), its penalty and the limiter of
    !> what its faces carry (`FLUX_LIMITERS` id), 0, 0, negative and 0 where the input states
    !> none. Whether a combination is implemented is decided by the engine, which refuses the
    !> ones it has no kernels for.
    type :: type_discretization_settings
        private
        integer(int32) :: space(PHYSICS_TYPES_COUNT) = 1
        integer(int32) :: degree(PHYSICS_TYPES_COUNT) = 1
        integer(int32) :: coefficient_evaluation(PHYSICS_TYPES_COUNT) = 1
        integer(int32) :: flux_space(PHYSICS_TYPES_COUNT) = 0
        integer(int32) :: nodes(PHYSICS_TYPES_COUNT) = 0
        integer(int32) :: basis(PHYSICS_TYPES_COUNT) = 0
        integer(int32) :: symmetry(PHYSICS_TYPES_COUNT) = 0
        real(real64) :: penalty(PHYSICS_TYPES_COUNT) = -1.0_real64
        integer(int32) :: limiter(PHYSICS_TYPES_COUNT) = 0
        !> Whether `Basic.json` stated the block, as opposed to the defaults.
        logical :: is_given = .false.
    contains
        procedure, public, pass(self) :: display => display_discretization_settings
        procedure, public, pass(self) :: read => read_discretization_settings
    end type type_discretization_settings

    interface
        module subroutine display_discretization_settings(self, is_active)
            implicit none (type, external)
            class(type_discretization_settings), intent(in) :: self
            logical, intent(in) :: is_active(:)
        end subroutine display_discretization_settings
    end interface
    !!------------------------------------------------------------------------------------------------------------------------------
    type :: type_input_basic
        private
        character(:), allocatable :: file_name
        type(type_simulation_settings) :: simulation_settings
        type(type_analysis_controls) :: analysis_controls
        type(type_geometry_settings) :: geometry_settings
        integer(int32) :: num_materials
        type(type_material_settings), allocatable :: materials(:)
        type(type_solver_settings) :: solver_settings
        type(type_discretization_settings) :: discretization_settings
    contains
        procedure, public, pass(self) :: initialize => initialize_type_input_basic
        procedure, public, pass(self) :: display => display_input_basic
        procedure, public, pass(self) :: is_vapor_transport_enabled => is_vapor_transport_enabled_basic
        procedure, public, pass(self) :: is_heat_advection_enabled => is_heat_advection_enabled_basic
        procedure, public, pass(self) :: is_active => is_active_basic
        procedure, public, pass(self) :: get_num_materials => get_num_materials_basic
        procedure, public, pass(self) :: get_material_id => get_material_id_basic
        procedure, public, pass(self) :: get_specific_storage => get_specific_storage_basic
        procedure, public, pass(self) :: is_segregating => is_segregating_basic
        procedure, public, pass(self) :: get_computation_type => get_computation_type_basic
        procedure, public, pass(self) :: get_computation_dimension => get_computation_dimension_basic
        procedure, public, pass(self) :: get_computation_axes => get_computation_axes_basic
        procedure, public, pass(self) :: get_discretization => get_discretization_basic
        procedure, public, pass(self) :: get_face_terms => get_face_terms_basic
        procedure, public, pass(self) :: get_solver_options => get_solver_options_basic
        procedure, public, pass(self) :: set_num_materials => set_num_materials_basic
        procedure, pass(self), private :: read_analysis_controls
        procedure, pass(self), private :: read_geometry_settings
        procedure, pass(self), private :: read_simulation_settings
        procedure, pass(self), private :: read_materials
        procedure, pass(self), private :: read_solver_settings
    end type type_input_basic

    interface
        module subroutine read_simulation_settings(self, json)
            implicit none (type, external)
            class(type_input_basic), intent(inout) :: self
            type(type_json_document), intent(inout) :: json
        end subroutine read_simulation_settings

        module subroutine read_analysis_controls(self, json)
            implicit none (type, external)
            class(type_input_basic), intent(inout) :: self
            type(type_json_document), intent(inout) :: json
        end subroutine read_analysis_controls

        module subroutine read_geometry_settings(self, json)
            implicit none (type, external)
            class(type_input_basic), intent(inout) :: self
            type(type_json_document), intent(inout) :: json
        end subroutine read_geometry_settings

        module subroutine read_materials(self, json)
            implicit none (type, external)
            class(type_input_basic), intent(inout) :: self
            type(type_json_document), intent(inout) :: json
        end subroutine read_materials

        module subroutine read_solver_settings(self, json)
            implicit none (type, external)
            class(type_input_basic), intent(inout) :: self
            type(type_json_document), intent(inout) :: json
        end subroutine read_solver_settings

        module subroutine read_discretization_settings(self, json, is_active)
            implicit none (type, external)
            class(type_discretization_settings), intent(inout) :: self
            type(type_json_document), intent(inout) :: json
            !> Which governing equations are solved, by `PHYSICS_TYPES` id.
            logical, intent(in) :: is_active(:)
        end subroutine read_discretization_settings
    end interface

    interface
        module subroutine initialize_type_input_basic(self, file_name)
            implicit none (type, external)
            class(type_input_basic), intent(inout) :: self
            !> Path of Basic.json.
            character(len=*), intent(in) :: file_name
        end subroutine initialize_type_input_basic

        module subroutine display_input_basic(self)
            implicit none (type, external)
            class(type_input_basic), intent(in) :: self
        end subroutine display_input_basic
    end interface

    ! ==== from conditions_interface.F90 ====
    character(*), parameter :: porosity = "porosity"

    type :: type_time_controls_simulation_period
        private
        character(:), allocatable :: unit
        real(real64) :: start
        real(real64) :: end
    end type type_time_controls_simulation_period

    type :: type_time_controls_time_stepping
        private
        character(:), allocatable :: unit
        real(real64) :: initial_step
        real(real64) :: min_step
        real(real64) :: max_step
    end type type_time_controls_time_stepping

    type :: type_time_controls_ats
        private
        logical :: is_active
        integer(int32) :: iter_min
        integer(int32) :: iter_max
        real(real64) :: scale_up
        real(real64) :: scale_down
        real(real64) :: scale_retry
        logical :: use_error_control = .true.
        real(real64) :: error_relative_tolerance = 1.0e-2_real64
        real(real64) :: error_absolute_tolerance_temperature = 1.0e-3_real64
        real(real64) :: error_absolute_tolerance_pressure = 1.0e1_real64
        real(real64) :: proportional_gain = 0.10_real64
        real(real64) :: integral_gain = 0.15_real64
        real(real64) :: safety_factor = 0.9_real64
        real(real64) :: max_growth_rate = 2.0_real64
        real(real64) :: max_temperature_change_per_step = 5.0_real64
        real(real64) :: max_relative_change_per_step = 0.3_real64
    end type type_time_controls_ats

    type :: type_time_controls
        private
        type(type_time_controls_simulation_period) :: simulation_period
        type(type_time_controls_time_stepping) :: time_stepping
        type(type_time_controls_ats) :: adaptive_stepping
        ! real(real64), allocatable :: boundary_time_points(:)
    contains
        procedure, public, pass(self) :: display => display_time_controls
    end type type_time_controls

    interface
        module subroutine display_time_controls(self)
            implicit none (type, external)
            class(type_time_controls), intent(in) :: self
        end subroutine display_time_controls
    end interface

    !!------------------------------------------------------------------------------------------------------------------------------
    type :: type_boundary_local_time_dependent
        private
        real(real64) :: time
        real(real64) :: value
        real(real64), allocatable :: values(:)
    end type type_boundary_local_time_dependent

    type :: type_boundary_local
        private
        logical :: is_active = .false.
        character(:), allocatable :: bc_type
        character(:), allocatable :: bc_value_type
        integer(int32) :: num_time_points
        type(type_boundary_local_time_dependent), allocatable :: values(:)
    contains
        procedure, public, pass(self) :: read => read_conditions_bc_local
    end type type_boundary_local

    interface
        module subroutine read_conditions_bc_local(self, json, buffer_in, end_index, physics_type)
            implicit none (type, external)
            class(type_boundary_local), intent(inout) :: self
            type(type_json_document), intent(inout) :: json
            character(*), intent(in) :: buffer_in(:)
            integer(int32), intent(in) :: end_index
            integer(int32), intent(in) :: physics_type

        end subroutine read_conditions_bc_local
    end interface

    type :: type_boundary_conditions
        private
        integer(int32) :: id
        type(type_boundary_local) :: physics(PHYSICS_TYPES_COUNT)
    contains
        procedure, public, pass(self) :: display => display_boundary_conditions
    end type type_boundary_conditions

    interface
        module subroutine display_boundary_conditions(self)
            implicit none (type, external)
            class(type_boundary_conditions), intent(in) :: self
        end subroutine display_boundary_conditions
    end interface
    !!------------------------------------------------------------------------------------------------------------------------------
    type, extends(type_boundary_local) :: type_boundary_local_initial
        private
        integer(int32) :: id
    end type

    type :: type_initial_local
        private
        character(:), allocatable :: type
        real(real64) :: value
        type(type_boundary_local_initial), allocatable :: boundary(:)
        character(:), allocatable :: field_name
    end type type_initial_local

    type :: type_initial_conditions
        private
        type(type_initial_local) :: physics(IC_TARGETS_COUNT)
        !> Whether each target's equation is solved, so its condition is shown.
        logical :: shown(IC_TARGETS_COUNT) = .false.
    contains
        procedure, public, pass(self) :: display => display_initial_conditions
    end type type_initial_conditions

    interface
        module subroutine display_initial_conditions(self)
            implicit none (type, external)
            class(type_initial_conditions), intent(in) :: self
        end subroutine display_initial_conditions
    end interface
    !!------------------------------------------------------------------------------------------------------------------------------
    type :: type_conditions
        private
        character(:), allocatable :: file_name
        type(type_time_controls) :: time_control
        type(type_boundary_conditions), allocatable :: boundary_conditions(:)
        integer(int32) :: num_boundaries
        type(type_initial_conditions) :: initial_conditions
    contains
        procedure, pass(self), public :: initialize => initialize_type_conditions
        procedure, pass(self), private :: read_time_controls => read_conditions_time_controls
        procedure, pass(self), private :: read_boundary_conditions => read_conditions_bc
        procedure, pass(self), private :: read_initial_conditions => read_conditions_initial_conditions
        procedure, pass(self), public :: display => display_conditions
        procedure, pass(self), public :: get_initial_condition => get_initial_condition_conditions
    end type type_conditions

    interface
        module subroutine initialize_type_conditions(self, file_name, is_active)
            implicit none (type, external)
            class(type_conditions), intent(inout), target :: self
            !> Path of Conditions.json.
            character(len=*), intent(in) :: file_name
            !> Which governing equations are solved, by `PHYSICS_TYPES` id.
            logical, intent(in) :: is_active(:)

        end subroutine initialize_type_conditions

        module subroutine read_conditions_time_controls(self, json)
            implicit none (type, external)
            class(type_conditions), intent(inout) :: self
            type(type_json_document), intent(inout) :: json
        end subroutine read_conditions_time_controls

        module subroutine read_conditions_bc(self, json, is_active)
            implicit none (type, external)
            class(type_conditions), intent(inout) :: self
            type(type_json_document), intent(inout) :: json
            logical, intent(in) :: is_active(:)

        end subroutine read_conditions_bc

        module subroutine read_conditions_initial_conditions(self, json, is_active)
            implicit none (type, external)
            class(type_conditions), intent(inout) :: self
            type(type_json_document), intent(inout) :: json
            logical, intent(in) :: is_active(:)
        end subroutine read_conditions_initial_conditions

        module subroutine display_conditions(self)
            implicit none (type, external)
            class(type_conditions), intent(in) :: self
        end subroutine display_conditions

    end interface

    ! ==== from output_interface.F90 ====
    character(*), parameter :: file_format = "file_format"
    character(*), parameter :: unit = "unit"
    character(*), parameter :: value = "value"
    character(*), parameter :: output_interval = "output_interval"
    character(*), parameter :: valid_time_units(5) = [character(len=16) :: "second", "minute", "hour", "day", "year"]
    character(*), parameter :: variables = "variables"
    character(*), parameter :: valid_variables_lists(10) = [character(32) :: &
                                                            ! Keep this list in sync with OUTPUT_VARIABLE_TYPES in include/constants.fypp
                                                            'water_content', 'ice_content', 'vapor_content', &
                                                            'temperature', 'thermal_conductivity', 'volumetric_heat_capacity', &
                                                            'pressure', 'water_flux', 'hydraulic_conductivity', &
                                                            'vapor_flux']

    !!------------------------------------------------------------------------------------------------------------------------------
    type :: type_field_output
        private
        character(:), allocatable :: file_format
        character(:), allocatable :: output_time_unit
        real(real64) :: output_time_offset = 0.0_real64
        character(:), allocatable :: output_interval_unit
        real(real64) :: output_interval_step
        character(:), allocatable :: variable_names(:)
    contains
        procedure, public, pass(self) :: display => display_output_settings_fields
    end type type_field_output

    interface
        module subroutine display_output_settings_fields(self)
            implicit none (type, external)
            class(type_field_output), intent(in) :: self
        end subroutine display_output_settings_fields
    end interface

    !!------------------------------------------------------------------------------------------------------------------------------
    type :: types_history_output
        private
        character(:), allocatable :: file_format
        character(:), allocatable :: observation_type
        character(:), allocatable :: output_time_unit
        real(real64) :: output_time_offset = 0.0_real64
        character(:), allocatable :: output_interval_unit
        real(real64) :: output_interval_step
        character(:), allocatable :: variable_names(:)
        integer(int32) :: num_observations
        type(type_coordinate_dp), allocatable :: coordinates(:)
        integer(int32), allocatable :: node_ids(:)
    contains
        procedure, public, pass(self) :: display => display_output_settings_history
    end type types_history_output

    interface

        module subroutine display_output_settings_history(self)
            implicit none (type, external)
            class(types_history_output), intent(in) :: self
        end subroutine display_output_settings_history
    end interface
    !!------------------------------------------------------------------------------------------------------------------------------
    type :: type_standard_output
        private
        logical :: print_progress
        character(:), allocatable :: print_progress_unit
        real(real64) :: print_progress_interval
    contains
        procedure, public, pass(self) :: display => display_output_settings_standard
    end type type_standard_output
    interface
        module subroutine display_output_settings_standard(self)
            implicit none (type, external)
            class(type_standard_output), intent(in) :: self
        end subroutine display_output_settings_standard
    end interface
    !!------------------------------------------------------------------------------------------------------------------------------
    type :: type_output_settings
        private
        character(:), allocatable :: file_name
        type(type_field_output) :: field_output
        type(types_history_output) :: history_output
        type(type_standard_output) :: standard_output
    contains
        procedure, public, pass(self) :: initialize => initialize_type_output_settings
        procedure, public, pass(self) :: display => display_output_settings
        procedure, public, pass(self) :: get_field_variables => get_field_variables_output
        procedure, public, pass(self) :: get_progress => get_progress_output
        procedure, public, pass(self) :: get_history => get_history_output
        procedure, pass(self), private :: read_output_settings_fields
        procedure, pass(self), private :: read_output_settings_history
        procedure, pass(self), private :: read_output_settings_standard
    end type type_output_settings

    interface
        module subroutine read_output_settings_fields(self, json)
            implicit none (type, external)
            class(type_output_settings), intent(inout) :: self
            type(type_json_document), intent(inout) :: json
        end subroutine read_output_settings_fields

        module subroutine read_output_settings_history(self, json)
            implicit none (type, external)
            class(type_output_settings), intent(inout) :: self
            type(type_json_document), intent(inout) :: json
        end subroutine read_output_settings_history

        module subroutine read_output_settings_standard(self, json)
            implicit none (type, external)
            class(type_output_settings), intent(inout) :: self
            type(type_json_document), intent(inout) :: json
        end subroutine read_output_settings_standard
    end interface

    ! ==== from geometry_interface.F90 ====
    type :: type_input_geometry
        private
        !> The mesh itself, held as a PETSc DM. Nothing is copied out of it.
        type(type_mesh_plex) :: mesh
        character(:), allocatable :: point_data_names(:)
    contains
        procedure, pass(self), public :: initialize => initialize_type_input_geometry
        procedure, pass(self), public :: get_mesh_handle => get_mesh_handle_geometry
        procedure, pass(self), public :: destroy_mesh => destroy_mesh_geometry
        procedure, pass(self), private :: collect_fields_from_conditions
    end type type_input_geometry

    interface
        module subroutine initialize_type_input_geometry(self, input)
            implicit none (type, external)
            class(type_input_geometry), intent(inout) :: self
            !> The input the mesh is named in.
            class(abst_input), intent(in) :: input
        end subroutine initialize_type_input_geometry

        module subroutine collect_fields_from_conditions(self, input, field_list)
            implicit none (type, external)
            class(type_input_geometry), intent(inout) :: self
            class(abst_input), intent(in) :: input
            character(len=256), allocatable, intent(inout) :: field_list(:)
        end subroutine collect_fields_from_conditions

        ! module subroutine display_input_geometry(self)
        !     implicit none
        !     class(type_input_geometry), intent(in) :: self
        ! end subroutine display_input_geometry
    end interface

    ! ==== from assimilation_settings.F90 ====
    type :: type_assimilation_settings
        private
        logical :: enabled = .false.
        !> The "Face Sets" value of the surface the atmosphere acts on.
        integer(int32) :: surface_boundary = -1
        integer(int32) :: ensemble_size = 30
        real(real64) :: max_height = 200.0_real64
        integer(int32) :: num_nodes = 50
        character(len=:), allocatable :: csv_file
        character(len=:), allocatable :: upper_bc_file
        real(real64) :: interval_seconds = 3600.0_real64
        real(real64) :: sigma_T = 0.5_real64
        real(real64) :: sigma_q = 1.0e-4_real64
        real(real64) :: sigma_U = 0.5_real64
        real(real64) :: z0 = 0.01_real64
        real(real64) :: albedo = 0.2_real64
        real(real64) :: emissivity = 0.95_real64
        real(real64) :: Pmin = -1.0e5_real64
        real(real64) :: Pmax = 0.0_real64
        real(real64) :: lambda_soil = 1.5_real64
        real(real64) :: stomatal_resistance = 50.0_real64
        character(len=:), allocatable :: reference_datetime
        real(real64) :: latitude = 35.67_real64
        real(real64) :: longitude = 139.48_real64
        real(real64) :: tau_atm = 0.6_real64
        real(real64) :: utc_offset_hours = 0.0_real64
    contains
        procedure, public, pass(self) :: initialize => initialize_assimilation_settings
        procedure, public, pass(self) :: get_values => get_values_assimilation_settings
    end type type_assimilation_settings

    ! ==== the input ====
    type, extends(abst_input) :: type_input
        private
        character(:), allocatable :: input_path

        type(type_input_basic) :: basic
        type(type_conditions) :: conditions
        type(type_output_settings) :: output_settings
        type(type_input_geometry) :: geometry
        !> The optional DataAssimilation.json.
        type(type_assimilation_settings) :: assimilation
    contains
        procedure, pass(self), public :: initialize => initialize_type_input
        ! procedure, pass(self), public :: get_density_info => get_density_info_input
        ! procedure, pass(self), public :: get_specific_heat_info => get_specific_heat_info_input
        ! procedure, pass(self), public :: get_volumetric_heat_capacity_info => get_volumetric_heat_capacity_info_input
        ! procedure, pass(self), public :: get_thermal_conductivity_info => get_thermal_conductivity_info_input
        ! procedure, pass(self), public :: get_wrf_info => get_wrf_info_input
        ! procedure, pass(self), public :: get_gcc_info => get_gcc_info_input
        ! procedure, pass(self), public :: get_hcf_info => get_hcf_info_input
        procedure, pass(self), public :: display => display_input
        ! ---- Inquiry ----
        procedure, pass(self), public :: is_vapor_transport_enabled => is_vapor_transport_enabled_input
        procedure, pass(self), public :: is_heat_advection_enabled => is_heat_advection_enabled_input
        procedure, pass(self), public :: is_active => is_active_input
        procedure, pass(self), public :: is_segregating => is_segregating_input
        ! ---- Getter ----
        procedure, pass(self), public :: get_num_materials => get_num_materials_input
        procedure, pass(self), public :: get_material_id => get_material_id_input
        procedure, pass(self), public :: get_specific_storage => get_specific_storage_input
        procedure, pass(self), public :: get_computation_type => get_computation_type_input
        procedure, pass(self), public :: get_computation_dimension => get_computation_dimension_input
        procedure, pass(self), public :: get_computation_axes => get_computation_axes_input
        procedure, pass(self), public :: get_discretization => get_discretization_input
        procedure, pass(self), public :: get_face_terms => get_face_terms_input
        procedure, pass(self), public :: get_mesh_handle => get_mesh_handle_input
        procedure, pass(self), public :: get_initial_condition => get_initial_condition_input
        procedure, pass(self), public :: get_solver_options => get_solver_options_input
        procedure, pass(self), public :: get_field_variables => get_field_variables_input
        procedure, pass(self), public :: get_progress => get_progress_input
        procedure, pass(self), public :: get_history => get_history_input
        procedure, pass(self), public :: get_assimilation => get_assimilation_input
        ! ---- Mutator ----
        procedure, pass(self), public :: destroy_mesh => destroy_mesh_input
        procedure, pass(self), public :: set_num_materials => set_num_materials_input
        procedure, pass(self), public :: set_water_characteristic_curve => set_water_characteristic_curve_input
    end type type_input

    ! ==== from translator_interface.F90 ====
    !> Turns the boundary conditions of one equation into the physics' configuration.
    type :: type_boundary_translator
    contains
        procedure, public, pass(self) :: execute => execute_condition_boundary
    end type type_boundary_translator

    !> Turns one initial condition into the physics' configuration.
    type :: type_initial_translator
    contains
        procedure, public, pass(self) :: execute => execute_condition_initial
    end type type_initial_translator

    !> Turns the time window and the adaptive stepping into the engine's configuration.
    type :: type_time_translator
    contains
        generic, public :: execute => execute_condition_time, execute_condition_time_ats
        procedure, private, pass(self) :: execute_condition_time
        procedure, private, pass(self) :: execute_condition_time_ats
    end type type_time_translator

    !> Turns one property of one material into the physics' configuration.
    type :: type_property_translator
    contains
        procedure, public, pass(self) :: execute => execute_basic_properties
    end type type_property_translator

    !> Turns the retention, conductivity and freezing models of one material into the physics' configuration.
    type :: type_model_translator
    contains
        generic, public :: execute => execute_basic_swcc, execute_basic_gcc
        procedure, private, pass(self) :: execute_basic_swcc
        procedure, private, pass(self) :: execute_basic_gcc
    end type type_model_translator

    !> Turns one output schedule into the output's configuration.
    type :: type_output_translator
    contains
        procedure, public, pass(self) :: execute => execute_output_manager
    end type type_output_translator

    type(type_boundary_translator), parameter :: BOUNDARY_TRANSLATOR = type_boundary_translator()
    type(type_initial_translator), parameter :: INITIAL_TRANSLATOR = type_initial_translator()
    type(type_time_translator), parameter :: TIME_TRANSLATOR = type_time_translator()
    type(type_property_translator), parameter :: PROPERTY_TRANSLATOR = type_property_translator()
    type(type_model_translator), parameter :: MODEL_TRANSLATOR = type_model_translator()
    type(type_output_translator), parameter :: OUTPUT_TRANSLATOR = type_output_translator()

    interface
        module subroutine execute_condition_boundary(self, input, target_physics, configs)
            implicit none (type, external)
            class(type_boundary_translator), intent(in) :: self
            class(type_input), intent(in) :: input
            integer(int32), intent(in) :: target_physics
            type(type_config_bc), intent(inout), allocatable :: configs(:)
        end subroutine execute_condition_boundary

        module subroutine execute_condition_initial(self, input, ic_target, config)
            implicit none (type, external)
            class(type_initial_translator), intent(in) :: self
            class(type_input), intent(in) :: input
            integer(int32), intent(in) :: ic_target
            type(type_config_ic), intent(inout) :: config

        end subroutine execute_condition_initial

        module subroutine execute_condition_time(self, input, config)
            implicit none (type, external)
            class(type_time_translator), intent(in) :: self
            class(type_input), intent(in) :: input
            type(type_config_time), intent(inout) :: config

        end subroutine execute_condition_time

        module subroutine execute_condition_time_ats(self, input, config)
            implicit none (type, external)
            class(type_time_translator), intent(in) :: self
            class(type_input), intent(in) :: input
            type(type_config_time_ats), intent(inout) :: config

        end subroutine execute_condition_time_ats

        module subroutine execute_basic_properties(self, input, material_id, target_property, config)
            implicit none (type, external)
            class(type_property_translator), intent(in) :: self
            class(type_input), intent(in) :: input
            integer(int32), intent(in) :: material_id
            integer(int32), intent(in) :: target_property
            type(type_config_constitutive), intent(inout) :: config

        end subroutine execute_basic_properties

        module subroutine execute_basic_swcc(self, input, material_id, config)
            implicit none (type, external)
            class(type_model_translator), intent(in) :: self
            class(type_input), intent(in) :: input
            integer(int32), intent(in) :: material_id
            class(type_config_wrf), intent(inout) :: config
        end subroutine execute_basic_swcc

        module subroutine execute_basic_gcc(self, input, material_id, config)
            implicit none (type, external)
            class(type_model_translator), intent(in) :: self
            class(type_input), intent(in) :: input
            integer(int32), intent(in) :: material_id
            type(type_config_gcc), intent(inout) :: config

        end subroutine execute_basic_gcc

        module subroutine execute_output_manager(self, input, output_type, config)
            implicit none (type, external)
            class(type_output_translator), intent(in) :: self
            class(type_input), intent(in) :: input
            integer(int32), intent(in) :: output_type
            type(type_config_output_manager), intent(inout) :: config

        end subroutine execute_output_manager

    end interface

! contains

contains

    subroutine initialize_type_input(self)
        implicit none (type, external)
        class(type_input), intent(inout), target :: self

        character(*), parameter :: PROJECT_ENV = "FTCMS_PROJECT_PATH"
        character(len=*), parameter :: FILES(3) = [character(len=15) :: "Basic.json", "Conditions.json", "Output.json"]
        character(:), allocatable :: project_path_env
        integer(int32) :: status, ierr, myrank, missing, k
        type(type_communicator) :: world

        myrank = world%get_rank()
        call world%broadcast_environment_variable(PROJECT_ENV, project_path_env, status)
        if (status /= 0) then
            if (myrank == 0) then
                print *, "FATAL ERROR: Environment variable '"//PROJECT_ENV//"' is not set or is empty. Aborting."
            end if
            call world%abort(1)
        end if
        call modify_path_format(project_path_env)
        call allocate_array(self%input_path, strip(project_path_env)//"Input/")

        ! Rank 0 looks for the files, and every rank stops when one is missing.
        missing = 0
        if (myrank == 0) then
            do k = 1, size(FILES, kind=int32)
                if (.not. file_exists(self%input_path//trim(FILES(k)))) missing = k
            end do
        end if
        call world%broadcast(missing, 0, ierr)
        if (ierr /= 0) error stop "MPI could not broadcast the input check"
        if (missing /= 0) then
            if (myrank == 0) then
                print *, "FATAL ERROR: A required input file was not found. Aborting."
                print *, "-> "//trim(FILES(missing))//" is missing."
            end if
            call world%abort(1)
        end if

        call self%basic%initialize(self%input_path//"Basic.json")
        call self%conditions%initialize(self%input_path//"Conditions.json", [(self%basic%is_active(k), k=1, PHYSICS_TYPES_COUNT)])
        call self%geometry%initialize(self)
        call self%output_settings%initialize(self%input_path//"Output.json")
        call self%assimilation%initialize(self%input_path//"DataAssimilation.json")
    end subroutine initialize_type_input

    subroutine display_input(self)
        implicit none (type, external)
        class(type_input), intent(in) :: self

        type(type_communicator) :: world

        if (world%get_rank() == 0) then
            write (*, '(A)') "=== Simulation Settings ==="
            call self%basic%display()
            write (*, '(A)') "=== Conditions ==="
            call self%conditions%display()
            write (*, '(A)') "=== Output Settings ==="
            call self%output_settings%display()
        end if

    end subroutine display_input

    ! subroutine get_density_info_input(self, material_id, density_info)
    !     implicit none
    !     class(type_input), intent(in) :: self
    !     integer(int32), intent(in) :: material_id
    !     type(type_physics_info), intent(inout) :: density_info

    !     if (material_id < 1 .or. material_id > self%basic%num_materials) then
    !         error stop "Input Error: material_id is out of range in get_density_info."
    !     end if

    !     call self%basic%materials(material_id)%get_density_info(density_info)

    ! end subroutine get_density_info_input

    ! subroutine get_specific_heat_info_input(self, material_id, specific_heat_info)
    !     implicit none
    !     class(type_input), intent(in) :: self
    !     integer(int32), intent(in) :: material_id
    !     type(type_physics_info), intent(inout) :: specific_heat_info

    !     if (material_id < 1 .or. material_id > self%basic%num_materials) then
    !         error stop "Input Error: material_id is out of range in get_specific_heat_info."
    !     end if

    !     call self%basic%materials(material_id)%get_specific_heat_info(specific_heat_info)

    ! end subroutine get_specific_heat_info_input

    ! subroutine get_volumetric_heat_capacity_info_input(self, material_id, volumetric_heat_capacity_info)
    !     implicit none
    !     class(type_input), intent(in) :: self
    !     integer(int32), intent(in) :: material_id
    !     type(type_physics_info), intent(inout) :: volumetric_heat_capacity_info

    !     if (material_id < 1 .or. material_id > self%basic%num_materials) then
    !         error stop "Input Error: material_id is out of range in get_volumetric_heat_capacity_info."
    !     end if

    !     call self%basic%materials(material_id)%get_volumetric_heat_capacity_info(volumetric_heat_capacity_info)

    ! end subroutine get_volumetric_heat_capacity_info_input

    ! subroutine get_thermal_conductivity_info_input(self, material_id, thermal_conductivity_info)
    !     implicit none
    !     class(type_input), intent(in) :: self
    !     integer(int32), intent(in) :: material_id
    !     type(type_physics_info), intent(inout) :: thermal_conductivity_info

    !     if (material_id < 1 .or. material_id > self%basic%num_materials) then
    !         error stop "Input Error: material_id is out of range in get_thermal_conductivity_info."
    !     end if

    !     call self%basic%materials(material_id)%get_thermal_conductivity_info(thermal_conductivity_info)

    ! end subroutine get_thermal_conductivity_info_input

    ! subroutine get_wrf_info_input(self, material_id, wrf_info)
    !     implicit none
    !     class(type_input), intent(in) :: self
    !     integer(int32), intent(in) :: material_id
    !     type(type_wrf_params), intent(inout) :: wrf_info

    !     if (material_id < 1 .or. material_id > self%basic%num_materials) then
    !         error stop "Input Error: material_id is out of range in get_wrf_info."
    !     end if

    !     call self%basic%materials(material_id)%get_wrf_info(wrf_info)

    ! end subroutine get_wrf_info_input

    ! subroutine get_gcc_info_input(self, material_id, gcc_info)
    !     implicit none
    !     class(type_input), intent(in) :: self
    !     integer(int32), intent(in) :: material_id
    !     integer(int32), intent(inout) :: gcc_info

    !     if (material_id < 1 .or. material_id > self%basic%num_materials) then
    !         error stop "Input Error: material_id is out of range in get_gcc_info."
    !     end if

    !     call self%basic%materials(material_id)%get_gcc_info(gcc_info)

    ! end subroutine get_gcc_info_input

    ! subroutine get_hcf_info_input(self, material_id, hcf_info)
    !     implicit none
    !     class(type_input), intent(in) :: self
    !     integer(int32), intent(in) :: material_id
    !     type(type_hcf_params), intent(inout) :: hcf_info

    !     if (material_id < 1 .or. material_id > self%basic%num_materials) then
    !         error stop "Input Error: material_id is out of range in get_hcf_info."
    !     end if

    !     call self%basic%materials(material_id)%get_hcf_info(hcf_info)

    ! end subroutine get_hcf_info_input

    !>
    !> Checks if a file exists by attempting to open it.
    !> This method is more reliable than using INQUIRE(FILE=...) in some environments.
    !>
    function file_exists(file_path) result(found)
        implicit none (type, external)
        !> The path of the file to check.
        character(*), intent(in) :: file_path
        !> `.true.` if the file exists and is readable, `.false.` otherwise.
        logical :: found
        integer(int32) :: unit_num, io_status

        open (newunit=unit_num, file=trim(file_path), status="old", action="read", iostat=io_status)

        if (io_status == 0) then
            ! If opened successfully, the file exists. Close it immediately.
            close (unit_num)
            found = .true.
        else
            ! If opened failed, the file does not exist or is not accessible.
            found = .false.
        end if

    end function file_exists

    !>
    !> Normalizes a file path string.
    !> It replaces all backslashes with forward slashes and ensures the path
    !> ends with a single forward slash if it is not empty.
    !>
    subroutine modify_path_format(path)
        implicit none (type, external)
        !> The file path string to modify in place.
        character(len=:), allocatable, intent(inout) :: path
        integer(int32) :: i

        ! Replace backslashes with forward slashes
        do i = 1, len(path)
            if (path(i:i) == achar(92)) then
                path(i:i) = '/'
            end if
        end do

        ! Append a slash if the path is not empty and does not already end with one
        if (len_trim(path) > 0 .and. path(len_trim(path):len_trim(path)) /= "/") then
            call allocate_array(path, trim(path)//"/")
        end if
    end subroutine modify_path_format

    subroutine initialize_type_output_settings(self, file_name)
        implicit none (type, external)
        class(type_output_settings), intent(inout) :: self
        !> Path of Output.json.
        character(len=*), intent(in) :: file_name
        type(type_json_document) :: json

        call allocate_array(self%file_name, file_name)
        call json%initialize()

        call json%load(filename=self%file_name)
        call json%print_error_message(output_unit)

        call self%read_output_settings_fields(json)
        call self%read_output_settings_history(json)
        call self%read_output_settings_standard(json)

        call json%destroy()
        call json%print_error_message(output_unit)

    end subroutine initialize_type_output_settings

    subroutine display_output_settings(self)
        implicit none (type, external)
        class(type_output_settings), intent(in) :: self

        type(type_communicator) :: world

        if (world%get_rank() == 0) then
            write (*, '(A)') "=== Output Settings ==="
            write (*, '(A)') "--- Field Output ---"
            call self%field_output%display()
            write (*, '(A)') "--- History Output ---"
            call self%history_output%display()
            write (*, '(A)') "--- Standard Output ---"
            call self%standard_output%display()
        end if
    end subroutine display_output_settings

    !> Read `file_name` if it exists; otherwise leave assimilation off.
    !>
    !> Fails by `error stop` when assimilation is enabled without a surface boundary.
    subroutine initialize_assimilation_settings(self, file_name)
        implicit none (type, external)
        class(type_assimilation_settings), intent(inout) :: self
        character(len=*), intent(in) :: file_name

        type(type_json_document) :: json
        logical :: exists

        inquire (file=file_name, exist=exists)
        self%enabled = .false.
        if (.not. exists) return

        call json%initialize()
        call json%load(filename=file_name)
        if (json%failed()) error stop "DataAssimilation.json could not be read"

        call json%get_value("enabled", self%enabled, is_required=.false., default_value=.true.)
        if (.not. self%enabled) then
            call json%destroy()
            return
        end if
        call json%get_value("surface_boundary", self%surface_boundary, is_required=.true.)
        call json%get_value("ensemble.size", self%ensemble_size, default_value=self%ensemble_size)
        call json%get_value("ensemble.max_height", self%max_height, default_value=self%max_height)
        call json%get_value("ensemble.num_nodes", self%num_nodes, default_value=self%num_nodes)
        call json%get_value("observation.csv_file", self%csv_file, default_value="obs_data.csv")
        call json%get_value("observation.upper_bc_file", self%upper_bc_file, default_value="upper_bc.csv")
        call json%get_value("observation.interval_seconds", self%interval_seconds, &
                            default_value=self%interval_seconds)
        call json%get_value("observation.sigma_T", self%sigma_T, default_value=self%sigma_T)
        call json%get_value("observation.sigma_q", self%sigma_q, default_value=self%sigma_q)
        call json%get_value("observation.sigma_U", self%sigma_U, default_value=self%sigma_U)
        call json%get_value("surface.z0", self%z0, default_value=self%z0)
        call json%get_value("surface.albedo", self%albedo, default_value=self%albedo)
        call json%get_value("surface.emissivity", self%emissivity, default_value=self%emissivity)
        call json%get_value("surface.Pmin", self%Pmin, default_value=self%Pmin)
        call json%get_value("surface.Pmax", self%Pmax, default_value=self%Pmax)
        call json%get_value("surface.lambda_soil", self%lambda_soil, default_value=self%lambda_soil)
        call json%get_value("surface.stomatal_resistance", self%stomatal_resistance, &
                            default_value=self%stomatal_resistance)
        call json%get_value("reference_datetime", self%reference_datetime, &
                            default_value="2000-01-01T00:00:00")
        call json%get_value("solar.latitude", self%latitude, default_value=self%latitude)
        call json%get_value("solar.longitude", self%longitude, default_value=self%longitude)
        call json%get_value("solar.tau_atm", self%tau_atm, default_value=self%tau_atm)
        call json%get_value("solar.utc_offset_hours", self%utc_offset_hours, &
                            default_value=self%utc_offset_hours)
        call json%destroy()

    end subroutine initialize_assimilation_settings

    !> Whether Basic.json turns on vapour transport.
    pure logical function is_vapor_transport_enabled_input(self)
        implicit none (type, external)
        class(type_input), intent(in) :: self

        is_vapor_transport_enabled_input = self%basic%is_vapor_transport_enabled()
    end function is_vapor_transport_enabled_input

    pure integer(int32) function get_num_materials_input(self)
        implicit none (type, external)
        class(type_input), intent(in) :: self

        get_num_materials_input = self%basic%get_num_materials()
    end function get_num_materials_input

    !> The id ("Cell Sets" value) of the material at position `index` of Basic.json.
    pure integer(int32) function get_material_id_input(self, index)
        implicit none (type, external)
        class(type_input), intent(in) :: self
        integer(int32), intent(in) :: index

        get_material_id_input = self%basic%get_material_id(index)
    end function get_material_id_input

    !> The specific storage of the material at position `index`, 1/Pa.
    pure real(real64) function get_specific_storage_input(self, index)
        implicit none (type, external)
        class(type_input), intent(in) :: self
        integer(int32), intent(in) :: index

        get_specific_storage_input = self%basic%get_specific_storage(index)
    end function get_specific_storage_input

    !> The `COMP_TYPES` id of the analysis, which is its dimension.
    pure integer(int32) function get_computation_type_input(self)
        implicit none (type, external)
        class(type_input), intent(in) :: self

        get_computation_type_input = self%basic%get_computation_type()
    end function get_computation_type_input

    !> The dimension of the analysis.
    pure integer(int32) function get_computation_dimension_input(self)
        implicit none (type, external)
        class(type_input), intent(in) :: self

        get_computation_dimension_input = self%basic%get_computation_dimension()
    end function get_computation_dimension_input

    !> Which of the mesh file's x, y and z the analysis is in, one per dimension.
    pure function get_computation_axes_input(self) result(axes)
        implicit none (type, external)
        class(type_input), intent(in) :: self
        integer(int32), allocatable :: axes(:)

        allocate (axes, source=self%basic%get_computation_axes())
    end function get_computation_axes_input

    !> Whether Basic.json lets the liquid carry heat.
    pure logical function is_heat_advection_enabled_input(self)
        implicit none (type, external)
        class(type_input), intent(in) :: self

        is_heat_advection_enabled_input = self%basic%is_heat_advection_enabled()
    end function is_heat_advection_enabled_input

    !> Whether the analysis solves the equation of `IC_TARGETS` id `id`.
    pure logical function is_active_input(self, id)
        implicit none (type, external)
        class(type_input), intent(in) :: self
        integer(int32), intent(in) :: id

        is_active_input = self%basic%is_active(id)
    end function is_active_input

    !> Whether the material at position `index` freezes with segregation.
    pure logical function is_segregating_input(self, index)
        implicit none (type, external)
        class(type_input), intent(in) :: self
        integer(int32), intent(in) :: index

        is_segregating_input = self%basic%is_segregating(index)
    end function is_segregating_input

    !> The finite-element space, degree, coefficient evaluation, flux space and nodes of
    !> each equation, and whether Basic.json states them.
    pure subroutine get_discretization_input(self, space, degree, evaluation, flux_space, nodes, is_given)
        implicit none (type, external)
        class(type_input), intent(in) :: self
        integer(int32), intent(inout) :: space(PHYSICS_TYPES_COUNT), degree(PHYSICS_TYPES_COUNT)
        integer(int32), intent(inout) :: evaluation(PHYSICS_TYPES_COUNT)
        !> `FLUX_SPACES` and `NODE_PLACEMENTS` ids, 0 where the input states none.
        integer(int32), intent(inout) :: flux_space(PHYSICS_TYPES_COUNT)
        integer(int32), intent(inout) :: nodes(PHYSICS_TYPES_COUNT)
        logical, intent(inout) :: is_given

        call self%basic%get_discretization(space, degree, evaluation, flux_space, nodes, is_given)
    end subroutine get_discretization_input

    !> The polynomials of the potential, the symmetry of the penalty form, the penalty and the limiter of each equation.
    subroutine get_face_terms_input(self, basis, symmetry, penalty, limiter)
        implicit none (type, external)
        class(type_input), intent(in) :: self
        !> `POTENTIAL_BASES` and `PENALTY_SYMMETRIES` ids, 0 where the input states none.
        integer(int32), intent(inout) :: basis(PHYSICS_TYPES_COUNT)
        integer(int32), intent(inout) :: symmetry(PHYSICS_TYPES_COUNT)
        !> Negative where the input states none.
        real(real64), intent(inout) :: penalty(PHYSICS_TYPES_COUNT)
        !> `FLUX_LIMITERS` ids, 0 where the input states none.
        integer(int32), intent(inout) :: limiter(PHYSICS_TYPES_COUNT)

        call self%basic%get_face_terms(basis, symmetry, penalty, limiter)
    end subroutine get_face_terms_input

    !> The C handle of the DM of the mesh the geometry reader read, which the input keeps owning.
    function get_mesh_handle_input(self) result(handle)
        implicit none (type, external)
        class(type_input), intent(in) :: self
        type(c_ptr) :: handle

        handle = self%geometry%get_mesh_handle()
    end function get_mesh_handle_input

    subroutine destroy_mesh_input(self)
        implicit none (type, external)
        class(type_input), intent(inout) :: self

        call self%geometry%destroy_mesh()
    end subroutine destroy_mesh_input

    !> The method and value Conditions.json states for the initial condition
    !> of `IC_TARGETS` id `target`; `stated` is false when it states none.
    pure subroutine get_initial_condition_input(self, target, method, value, stated)
        implicit none (type, external)
        class(type_input), intent(in) :: self
        integer(int32), intent(in) :: target
        character(len=:), allocatable, intent(inout) :: method
        real(real64), intent(inout) :: value
        logical, intent(inout) :: stated

        call self%conditions%get_initial_condition(target, method, value, stated)
    end subroutine get_initial_condition_input

    !> The PETSc options of the linear solver and the nonlinear iteration limit.
    pure subroutine get_solver_options_input(self, petsc_options, max_iterations)
        implicit none (type, external)
        class(type_input), intent(in) :: self
        character(len=:), allocatable, intent(inout) :: petsc_options
        integer(int32), intent(inout) :: max_iterations

        call self%basic%get_solver_options(petsc_options, max_iterations)
    end subroutine get_solver_options_input

    !> The fields Output.json asks the field output to write.
    pure subroutine get_field_variables_input(self, names)
        implicit none (type, external)
        class(type_input), intent(in) :: self
        !> Overwritten on exit; each name keeps the length of the actual argument.
        character(len=*), allocatable, intent(inout) :: names(:)

        call self%output_settings%get_field_variables(names)
    end subroutine get_field_variables_input

    !> Whether progress is printed, and how often, in `unit`.
    pure subroutine get_progress_input(self, print_progress, interval, unit)
        implicit none (type, external)
        class(type_input), intent(in) :: self
        logical, intent(inout) :: print_progress
        real(real64), intent(inout) :: interval
        character(len=:), allocatable, intent(inout) :: unit

        call self%output_settings%get_progress(print_progress, interval, unit)
    end subroutine get_progress_input

    !> What the history output observes: by what kind of point, where, which
    !> variables, and the time unit of its rows.
    pure subroutine get_history_input(self, observation_type, coordinates, variable_names, time_unit)
        implicit none (type, external)
        class(type_input), intent(in) :: self
        character(len=:), allocatable, intent(inout) :: observation_type, time_unit
        type(type_coordinate_dp), allocatable, intent(inout) :: coordinates(:)
        character(len=:), allocatable, intent(inout) :: variable_names(:)

        call self%output_settings%get_history(observation_type, coordinates, variable_names, time_unit)
    end subroutine get_history_input

    !> The DataAssimilation.json settings.
    function get_assimilation_input(self) result(settings)
        implicit none (type, external)
        class(type_input), intent(in) :: self
        type(type_assimilation_settings) :: settings

        settings = self%assimilation
    end function get_assimilation_input

    !> Copy out every setting; a file or a date that is not stated leaves its argument as it is.
    subroutine get_values_assimilation_settings(self, enabled, surface_boundary, ensemble_size, max_height, num_nodes, &
            csv_file, upper_bc_file, interval_seconds, sigma_T, sigma_q, sigma_U, &
            z0, albedo, emissivity, Pmin, Pmax, lambda_soil, stomatal_resistance, &
            reference_datetime, latitude, longitude, tau_atm, utc_offset_hours)
        implicit none (type, external)
        class(type_assimilation_settings), intent(in) :: self
        logical, intent(inout) :: enabled
        integer(int32), intent(inout) :: surface_boundary
        integer(int32), intent(inout) :: ensemble_size
        real(real64), intent(inout) :: max_height
        integer(int32), intent(inout) :: num_nodes
        character(len=:), allocatable, intent(inout) :: csv_file
        character(len=:), allocatable, intent(inout) :: upper_bc_file
        real(real64), intent(inout) :: interval_seconds
        real(real64), intent(inout) :: sigma_T
        real(real64), intent(inout) :: sigma_q
        real(real64), intent(inout) :: sigma_U
        real(real64), intent(inout) :: z0
        real(real64), intent(inout) :: albedo
        real(real64), intent(inout) :: emissivity
        real(real64), intent(inout) :: Pmin
        real(real64), intent(inout) :: Pmax
        real(real64), intent(inout) :: lambda_soil
        real(real64), intent(inout) :: stomatal_resistance
        character(len=:), allocatable, intent(inout) :: reference_datetime
        real(real64), intent(inout) :: latitude
        real(real64), intent(inout) :: longitude
        real(real64), intent(inout) :: tau_atm
        real(real64), intent(inout) :: utc_offset_hours

        enabled = self%enabled
        surface_boundary = self%surface_boundary
        ensemble_size = self%ensemble_size
        max_height = self%max_height
        num_nodes = self%num_nodes
        if (allocated(self%csv_file)) call allocate_array(csv_file, self%csv_file)
        if (allocated(self%upper_bc_file)) call allocate_array(upper_bc_file, self%upper_bc_file)
        interval_seconds = self%interval_seconds
        sigma_T = self%sigma_T
        sigma_q = self%sigma_q
        sigma_U = self%sigma_U
        z0 = self%z0
        albedo = self%albedo
        emissivity = self%emissivity
        Pmin = self%Pmin
        Pmax = self%Pmax
        lambda_soil = self%lambda_soil
        stomatal_resistance = self%stomatal_resistance
        if (allocated(self%reference_datetime)) call allocate_array(reference_datetime, self%reference_datetime)
        latitude = self%latitude
        longitude = self%longitude
        tau_atm = self%tau_atm
        utc_offset_hours = self%utc_offset_hours
    end subroutine get_values_assimilation_settings

    !> Hold `count` materials, replacing any held before: an input built in memory.
    subroutine set_num_materials_input(self, count)
        implicit none (type, external)
        class(type_input), intent(inout) :: self
        integer(int32), intent(in) :: count

        call self%basic%set_num_materials(count)
    end subroutine set_num_materials_input

    !> Set any of the retention-curve parameters of the material at position
    !> `index`, in the units Basic.json states them in.
    subroutine set_water_characteristic_curve_input(self, index, model_number, unit, theta_s, theta_r, alpha1, n1, m1, &
            w1, h_crit, alpha2, n2, m2, w2, l)
        implicit none (type, external)
        class(type_input), intent(inout) :: self
        integer(int32), intent(in) :: index
        integer(int32), intent(in), optional :: model_number
        integer(int32), intent(in), optional :: unit
        real(real64), intent(in), optional :: theta_s
        real(real64), intent(in), optional :: theta_r
        real(real64), intent(in), optional :: alpha1
        real(real64), intent(in), optional :: n1
        real(real64), intent(in), optional :: m1
        real(real64), intent(in), optional :: w1
        real(real64), intent(in), optional :: h_crit
        real(real64), intent(in), optional :: alpha2
        real(real64), intent(in), optional :: n2
        real(real64), intent(in), optional :: m2
        real(real64), intent(in), optional :: w2
        real(real64), intent(in), optional :: l

        associate (curve => self%basic%materials(index)%water_characteristic_curve)
            if (present(model_number)) curve%model_number = model_number
            if (present(unit)) curve%unit = unit
            if (present(theta_s)) curve%theta_s = theta_s
            if (present(theta_r)) curve%theta_r = theta_r
            if (present(alpha1)) curve%alpha1 = alpha1
            if (present(n1)) curve%n1 = n1
            if (present(m1)) curve%m1 = m1
            if (present(w1)) curve%w1 = w1
            if (present(h_crit)) curve%h_crit = h_crit
            if (present(alpha2)) curve%alpha2 = alpha2
            if (present(n2)) curve%n2 = n2
            if (present(m2)) curve%m2 = m2
            if (present(w2)) curve%w2 = w2
            if (present(l)) curve%l = l
        end associate
    end subroutine set_water_characteristic_curve_input


    pure logical function is_vapor_transport_enabled_basic(self)
        implicit none (type, external)
        class(type_input_basic), intent(in) :: self

        is_vapor_transport_enabled_basic = self%analysis_controls%enable_vapor_transport
    end function is_vapor_transport_enabled_basic

    pure logical function is_heat_advection_enabled_basic(self)
        implicit none (type, external)
        class(type_input_basic), intent(in) :: self

        is_heat_advection_enabled_basic = self%analysis_controls%enable_heat_advection
    end function is_heat_advection_enabled_basic

    pure logical function is_active_basic(self, id)
        implicit none (type, external)
        class(type_input_basic), intent(in) :: self
        integer(int32), intent(in) :: id

        is_active_basic = self%analysis_controls%is_active(id)
    end function is_active_basic

    pure integer(int32) function get_num_materials_basic(self)
        implicit none (type, external)
        class(type_input_basic), intent(in) :: self

        get_num_materials_basic = self%num_materials
    end function get_num_materials_basic

    pure integer(int32) function get_material_id_basic(self, index)
        implicit none (type, external)
        class(type_input_basic), intent(in) :: self
        integer(int32), intent(in) :: index

        get_material_id_basic = self%materials(index)%id
    end function get_material_id_basic

    pure real(real64) function get_specific_storage_basic(self, index)
        implicit none (type, external)
        class(type_input_basic), intent(in) :: self
        integer(int32), intent(in) :: index

        get_specific_storage_basic = self%materials(index)%specific_storage
    end function get_specific_storage_basic

    pure logical function is_segregating_basic(self, index)
        implicit none (type, external)
        class(type_input_basic), intent(in) :: self
        integer(int32), intent(in) :: index

        is_segregating_basic = self%materials(index)%phase_change%segregation
    end function is_segregating_basic

    pure integer(int32) function get_computation_type_basic(self)
        implicit none (type, external)
        class(type_input_basic), intent(in) :: self

        get_computation_type_basic = self%simulation_settings%calculate_type
    end function get_computation_type_basic

    pure integer(int32) function get_computation_dimension_basic(self)
        implicit none (type, external)
        class(type_input_basic), intent(in) :: self

        get_computation_dimension_basic = self%simulation_settings%calculate_dimension
    end function get_computation_dimension_basic

    pure function get_computation_axes_basic(self) result(axes)
        implicit none (type, external)
        class(type_input_basic), intent(in) :: self
        integer(int32), allocatable :: axes(:)

        allocate (axes, source=self%simulation_settings%axes)
    end function get_computation_axes_basic

    pure subroutine get_discretization_basic(self, space, degree, evaluation, flux_space, nodes, is_given)
        implicit none (type, external)
        class(type_input_basic), intent(in) :: self
        integer(int32), intent(inout) :: space(PHYSICS_TYPES_COUNT), degree(PHYSICS_TYPES_COUNT)
        integer(int32), intent(inout) :: evaluation(PHYSICS_TYPES_COUNT)
        integer(int32), intent(inout) :: flux_space(PHYSICS_TYPES_COUNT)
        integer(int32), intent(inout) :: nodes(PHYSICS_TYPES_COUNT)
        logical, intent(inout) :: is_given

        space = self%discretization_settings%space
        degree = self%discretization_settings%degree
        evaluation = self%discretization_settings%coefficient_evaluation
        flux_space = self%discretization_settings%flux_space
        nodes = self%discretization_settings%nodes
        is_given = self%discretization_settings%is_given
    end subroutine get_discretization_basic

    pure subroutine get_face_terms_basic(self, basis, symmetry, penalty, limiter)
        implicit none (type, external)
        class(type_input_basic), intent(in) :: self
        integer(int32), intent(inout) :: basis(PHYSICS_TYPES_COUNT)
        integer(int32), intent(inout) :: symmetry(PHYSICS_TYPES_COUNT)
        real(real64), intent(inout) :: penalty(PHYSICS_TYPES_COUNT)
        integer(int32), intent(inout) :: limiter(PHYSICS_TYPES_COUNT)

        basis = self%discretization_settings%basis
        symmetry = self%discretization_settings%symmetry
        penalty = self%discretization_settings%penalty
        limiter = self%discretization_settings%limiter
    end subroutine get_face_terms_basic

    pure subroutine get_solver_options_basic(self, petsc_options, max_iterations)
        implicit none (type, external)
        class(type_input_basic), intent(in) :: self
        character(len=:), allocatable, intent(inout) :: petsc_options
        integer(int32), intent(inout) :: max_iterations

        call self%solver_settings%get_options(petsc_options, max_iterations)
    end subroutine get_solver_options_basic

    !> The PETSc options of the linear solver and the nonlinear iteration limit.
    pure subroutine get_options_solver_settings(self, petsc_options, max_iterations)
        implicit none (type, external)
        class(type_solver_settings), intent(in) :: self
        character(len=:), allocatable, intent(inout) :: petsc_options
        integer(int32), intent(inout) :: max_iterations

        if (allocated(petsc_options)) deallocate (petsc_options)
        allocate (petsc_options, source=trim(self%linear_solver%petsc_options))
        max_iterations = self%nonlinear_solver%max_iterations
    end subroutine get_options_solver_settings

    subroutine set_num_materials_basic(self, count)
        implicit none (type, external)
        class(type_input_basic), intent(inout) :: self
        integer(int32), intent(in) :: count

        self%num_materials = count
        if (allocated(self%materials)) deallocate (self%materials)
        allocate (self%materials(count))
    end subroutine set_num_materials_basic

    pure subroutine get_initial_condition_conditions(self, target, method, value, stated)
        implicit none (type, external)
        class(type_conditions), intent(in) :: self
        integer(int32), intent(in) :: target
        character(len=:), allocatable, intent(inout) :: method
        real(real64), intent(inout) :: value
        logical, intent(inout) :: stated

        associate (condition => self%initial_conditions%physics(target))
            stated = allocated(condition%type)
            if (.not. stated) return
            if (allocated(method)) deallocate (method)
            allocate (method, source=condition%type)
            value = condition%value
        end associate
    end subroutine get_initial_condition_conditions

    pure subroutine get_field_variables_output(self, names)
        implicit none (type, external)
        class(type_output_settings), intent(in) :: self
        character(len=*), allocatable, intent(inout) :: names(:)

        if (.not. allocated(self%field_output%variable_names)) return
        if (allocated(names)) deallocate (names)
        allocate (names(size(self%field_output%variable_names)))
        names(:) = self%field_output%variable_names
    end subroutine get_field_variables_output

    pure subroutine get_progress_output(self, print_progress, interval, unit)
        implicit none (type, external)
        class(type_output_settings), intent(in) :: self
        logical, intent(inout) :: print_progress
        real(real64), intent(inout) :: interval
        character(len=:), allocatable, intent(inout) :: unit

        print_progress = self%standard_output%print_progress
        interval = self%standard_output%print_progress_interval
        if (.not. allocated(self%standard_output%print_progress_unit)) return
        if (allocated(unit)) deallocate (unit)
        allocate (unit, source=self%standard_output%print_progress_unit)
    end subroutine get_progress_output

    pure subroutine get_history_output(self, observation_type, coordinates, variable_names, time_unit)
        implicit none (type, external)
        class(type_output_settings), intent(in) :: self
        character(len=:), allocatable, intent(inout) :: observation_type, time_unit
        type(type_coordinate_dp), allocatable, intent(inout) :: coordinates(:)
        character(len=:), allocatable, intent(inout) :: variable_names(:)

        associate (history => self%history_output)
            if (allocated(observation_type)) deallocate (observation_type)
            if (allocated(time_unit)) deallocate (time_unit)
            if (allocated(coordinates)) deallocate (coordinates)
            if (allocated(variable_names)) deallocate (variable_names)
            if (allocated(history%observation_type)) allocate (observation_type, source=history%observation_type)
            if (allocated(history%output_time_unit)) allocate (time_unit, source=history%output_time_unit)
            if (allocated(history%coordinates)) allocate (coordinates, source=history%coordinates)
            if (allocated(history%variable_names)) allocate (variable_names, source=history%variable_names)
        end associate
    end subroutine get_history_output

    !> The C handle of the DM of the mesh read, which the geometry keeps owning.
    function get_mesh_handle_geometry(self) result(handle)
        implicit none (type, external)
        class(type_input_geometry), intent(in) :: self
        type(c_ptr) :: handle

        handle = self%mesh%get_handle()
    end function get_mesh_handle_geometry

    subroutine destroy_mesh_geometry(self)
        implicit none (type, external)
        class(type_input_geometry), intent(inout) :: self

        call self%mesh%destroy()
    end subroutine destroy_mesh_geometry

end module io_input
