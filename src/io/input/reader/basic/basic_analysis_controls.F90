submodule(io_input) input_basic_analysis_controls
    use :: core_constants_ids, only: PHYSICS_TYPES_HYDRAULIC, PHYSICS_TYPES_MECHANICAL, PHYSICS_TYPES_THERMAL
    use :: core_constants_error, only: ERROR_CODES_VAR_INVALID
    implicit none (type, external)
    !!------------------------------------------------------------------------------------------------------------------------------
    ! JSON key names for analysis controls
    !!------------------------------------------------------------------------------------------------------------------------------
    character(*), parameter :: analysis_controls = "analysis_controls"
    character(*), parameter :: calculate_thermal = "calculate_thermal"
    character(*), parameter :: calculate_hydraulic = "calculate_hydraulic"
    character(*), parameter :: calculate_mechanical = "calculate_mechanical"
    character(*), parameter :: enable_vapor_transport = "enable_vapor_transport"
    character(*), parameter :: enable_heat_advection = "enable_heat_advection"
    character(*), parameter :: coupling_mode = "coupling_mode"
    character(*), parameter :: coupling_modes_strings(2) = [character(len=16) :: "staggered", "monolithic"]
    !!------------------------------------------------------------------------------------------------------------------------------
contains
    module subroutine read_analysis_controls(self, json)
        implicit none (type, external)
        class(type_input_basic), intent(inout) :: self
        type(type_json_document), intent(inout) :: json

        character(256) :: buffer(2)

        buffer = [character(256) :: analysis_controls, ""]

        buffer(2) = calculate_thermal
        call json%get_value(json%join(buffer), self%analysis_controls%is_active(PHYSICS_TYPES_THERMAL), &
                            is_required=.true., default_value=.false.)

        buffer(2) = calculate_hydraulic
        call json%get_value(json%join(buffer), self%analysis_controls%is_active(PHYSICS_TYPES_HYDRAULIC), &
                            is_required=.true., default_value=.false.)

        buffer(2) = calculate_mechanical
        call json%get_value(json%join(buffer), self%analysis_controls%is_active(PHYSICS_TYPES_MECHANICAL), &
                            is_required=.true., default_value=.false.)

        buffer(2) = enable_vapor_transport
        call json%get_value(json%join(buffer), self%analysis_controls%enable_vapor_transport, &
                    is_required=.false., default_value=.true.)

        buffer(2) = enable_heat_advection
        call json%get_value(json%join(buffer), self%analysis_controls%enable_heat_advection, &
                            is_required=.false., default_value=.true.)

        if (.not. any(self%analysis_controls%is_active(:))) then
            call ERROR%raise(ERROR_CODES_VAR_INVALID, opt=analysis_controls)
        end if

        buffer(2) = coupling_mode
        call json%get_value(json%join(buffer), self%analysis_controls%coupling_mode, &
                            is_required=.true., default_value="monolithic", valid_list=coupling_modes_strings)


    end subroutine read_analysis_controls

    module subroutine display_analysis_controls(self)
        implicit none (type, external)
        class(type_analysis_controls), intent(in) :: self

        write (*, '(a)') "Calculate Thermal: "//to_string(self%is_active(PHYSICS_TYPES_THERMAL))
        write (*, '(a)') "Calculate Hydraulic: "//to_string(self%is_active(PHYSICS_TYPES_HYDRAULIC))
        write (*, '(a)') "Calculate Mechanical: "//to_string(self%is_active(PHYSICS_TYPES_MECHANICAL))
        write (*, '(a)') "Enable Vapor Transport: "//to_string(self%enable_vapor_transport)
        write (*, '(a)') "Enable Heat Advection: "//to_string(self%enable_heat_advection)
        write (*, '(a)') "Coupling Mode: "//strip(self%coupling_mode)

    end subroutine display_analysis_controls
end submodule input_basic_analysis_controls
