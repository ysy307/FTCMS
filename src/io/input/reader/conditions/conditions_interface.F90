module io_input_conditions
    use, intrinsic :: iso_fortran_env, only: int32, output_unit, real64
    use :: stdlib_strings, only:to_string, strip, ends_with
    use :: module_core, only: bc_data_providers, error_codes, hydraulic_bc_types, ic_methods, IC_TARGETS, PHYSICS_TYPES, &
            ERROR, thermal_bc_types
    use :: io_input_base, only:type_json_document, abst_input
    use :: core_constants_ids, only: IC_TARGETS_COUNT, PHYSICS_TYPES_COUNT
    implicit none (type, external)
    private

    public :: type_conditions

    character(*), parameter :: thermal = "thermal"
    character(*), parameter :: hydraulic = "hydraulic"
    character(*), parameter :: mechanical = "mechanical"
    character(*), parameter :: porosity = "porosity"

    type :: type_time_controls_simulation_period
        character(:), allocatable :: unit
        real(real64) :: start
        real(real64) :: end
    end type type_time_controls_simulation_period

    type :: type_time_controls_time_stepping
        character(:), allocatable :: unit
        real(real64) :: initial_step
        real(real64) :: min_step
        real(real64) :: max_step
    end type type_time_controls_time_stepping

    type :: type_time_controls_ats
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
        real(real64) :: time
        character(:), allocatable :: time_iso
        real(real64) :: value
        real(real64), allocatable :: values(:)
    end type type_boundary_local_time_dependent

    type :: type_boundary_local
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
        integer(int32) :: id
    end type

    type :: type_initial_local
        character(:), allocatable :: type
        real(real64) :: value
        type(type_boundary_local_initial), allocatable :: boundary(:)
        character(:), allocatable :: field_name
    end type type_initial_local

    type :: type_initial_conditions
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
    end type type_conditions

    interface
        module subroutine initialize_type_conditions(self, file_name, input)
            implicit none (type, external)
            class(type_conditions), intent(inout), target :: self
            !> Path of Conditions.json.
            character(len=*), intent(in) :: file_name
            !> The input the conditions belong to, for the settings they depend on.
            class(abst_input), intent(in) :: input

        end subroutine initialize_type_conditions

        module subroutine read_conditions_time_controls(self, json)
            implicit none (type, external)
            class(type_conditions), intent(inout) :: self
            type(type_json_document), intent(inout) :: json
        end subroutine read_conditions_time_controls

        module subroutine read_conditions_bc(self, json, input)
            implicit none (type, external)
            class(type_conditions), intent(inout) :: self
            type(type_json_document), intent(inout) :: json
            class(abst_input), intent(in) :: input

        end subroutine read_conditions_bc

        module subroutine read_conditions_initial_conditions(self, json, input)
            implicit none (type, external)
            class(type_conditions), intent(inout) :: self
            type(type_json_document), intent(inout) :: json
            class(abst_input), intent(in) :: input
        end subroutine read_conditions_initial_conditions

        module subroutine display_conditions(self)
            implicit none (type, external)
            class(type_conditions), intent(in) :: self
        end subroutine display_conditions

    end interface

contains

end module io_input_conditions
