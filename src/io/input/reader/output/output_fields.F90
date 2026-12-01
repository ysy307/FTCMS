submodule(io_input) input_output_conditions_fields
    implicit none (type, external)
    !!------------------------------------------------------------------------------------------------------------------------------
    !! JSON key names for field output
    !!------------------------------------------------------------------------------------------------------------------------------
    character(*), parameter :: field_output = "field_output"
    character(*), parameter :: valid_field_file_formats(5) = &
                                       [character(len=16) :: "none", "vtk", "vtu", "hdf5", "petsc_vtu"]
    character(*), parameter :: output_time_unit = "output_time_unit"
    character(*), parameter :: output_time_offset_key = "output_time_offset"
    !!------------------------------------------------------------------------------------------------------------------------------
contains
    module subroutine read_output_settings_fields(self, json)
        implicit none (type, external)
        class(type_output_settings), intent(inout) :: self
        type(type_json_document), intent(inout) :: json

        character(256) :: buffer(3)

        buffer = [character(256) :: field_output, "", ""]

        buffer(2) = file_format
        call json%get_value(json%join(buffer(1:2)), self%field_output%file_format, &
                            is_required=.false., default_value="hdf5", valid_list=valid_field_file_formats)

        if (self%field_output%file_format == valid_field_file_formats(1)) then
            return
        end if

        buffer(2) = output_time_unit
        call json%get_value(json%join(buffer(1:2)), self%field_output%output_time_unit, &
                            is_required=.true., valid_list=valid_time_units)
        buffer(2) = output_time_offset_key
        call json%get_value(json%join(buffer(1:2)), self%field_output%output_time_offset, &
                            is_required=.false., default_value=0.0_real64)
        buffer(2) = output_interval
        buffer(3) = unit
        call json%get_value(json%join(buffer), self%field_output%output_interval_unit, &
                            is_required=.true., valid_list=valid_time_units)
        buffer(3) = value
        call json%get_value(json%join(buffer), self%field_output%output_interval_step, is_required=.true., &
                            valid_range=[0.0_real64, huge(0.0_real64)])

        buffer(2) = variables
        buffer(3) = ""
        call json%get_value(json%join(buffer), self%field_output%variable_names, is_required=.true., &
                            valid_list=valid_variables_lists)
    end subroutine read_output_settings_fields

    module subroutine display_output_settings_fields(self)
        implicit none (type, external)
        class(type_field_output), intent(in) :: self
        integer(int32) :: i

        write (output_unit, '(A)') "  Field Output Settings:"
        write (output_unit, '(A, A)') "    File Format: ", strip(self%file_format)
        write (output_unit, '(A, A, F8.3)') "    Output Interval: ", strip(self%output_interval_unit), &
            self%output_interval_step
        write (output_unit, '(A)') "    Variables:"
        do i = 1, size(self%variable_names)
            write (output_unit, '(A, A)') "      - ", strip(self%variable_names(i))
        end do

    end subroutine display_output_settings_fields
end submodule input_output_conditions_fields
