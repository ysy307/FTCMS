submodule(io_input) translator_output
    use :: core_constants_ids, only: FILE_FORMATS_NONE, OUTPUT_TYPES_FIELD, OUTPUT_TYPES_HISTORY
    implicit none (type, external)
contains

    module subroutine execute_output_manager(self, input, output_type, config)
        implicit none (type, external)
        class(type_output_translator), intent(in) :: self
        class(type_input), intent(in) :: input
        integer(int32), intent(in) :: output_type
        type(type_config_output_manager), intent(inout) :: config

        select case (output_type)
        case (OUTPUT_TYPES_FIELD)
            associate (output => input%output_settings%field_output)
                call fill(output%file_format, output%output_interval_step, output%output_interval_unit, &
                          output%output_time_unit, output%output_time_offset)
            end associate

        case (OUTPUT_TYPES_HISTORY)
            associate (output => input%output_settings%history_output)
                call fill(output%file_format, output%output_interval_step, output%output_interval_unit, &
                          output%output_time_unit, output%output_time_offset)
            end associate

        case default
            error stop "Only field and history output have output settings"
        end select


    contains

        !> An output without a file format writes nothing and keeps no interval.
        subroutine fill(file_format, interval, interval_unit, time_unit, time_offset)
            implicit none (type, external)
            character(len=*), intent(in) :: file_format, interval_unit, time_unit
            real(real64), intent(in) :: interval, time_offset

            integer(int32) :: format_id

            format_id = FILE_FORMATS%to_id(file_format)
            if (format_id == FILE_FORMATS_NONE) then
                call config%set_values(file_format=format_id, interval_val=0.0_real64, &
                                       interval_unit=TIME_UNITS%to_id("second"), output_unit=TIME_UNITS%to_id("second"), &
                                       output_time_offset=0.0_real64)
            else
                call config%set_values(file_format=format_id, interval_val=interval, &
                                       interval_unit=TIME_UNITS%to_id(interval_unit), output_unit=TIME_UNITS%to_id(time_unit), &
                                       output_time_offset=time_offset)
            end if
        end subroutine fill
    end subroutine execute_output_manager

end submodule translator_output
