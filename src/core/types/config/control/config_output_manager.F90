module types_config_control_output_manager
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use :: core_constants, only: FILE_FORMATS
    use :: core_types_config_base, only:abst_config
    use :: core_constants_ids, only: FILE_FORMATS_NONE
    implicit none (type, external)
    private

    public :: type_config_output_manager

    type, extends(abst_config) :: type_config_output_manager
        private
        real(real64) :: interval_val
        integer(int32) :: interval_unit
        integer(int32) :: output_unit
        real(real64) :: output_time_offset = 0.0_real64  ! added to converted time (e.g. 1.0 for DOY)
        integer(int32) :: file_format
    contains
        procedure, public, pass(self) :: copy => copy_config_output_manager
        procedure, public, pass(self) :: reset => reset_config_output_manager
        procedure, public, pass(self) :: set_values => set_values_config_output_manager
        procedure, public, pass(self) :: get_values => get_values_config_output_manager
    end type type_config_output_manager

contains

    subroutine copy_config_output_manager(self, source)
        implicit none (type, external)
        class(type_config_output_manager), intent(inout) :: self
        class(abst_config), intent(in) :: source

        select type (source)
        type is (type_config_output_manager)
            call self%set(self%interval_val, source%interval_val)
            call self%set(self%interval_unit, source%interval_unit)
            call self%set(self%output_unit, source%output_unit)
            self%output_time_offset = source%output_time_offset
            call self%set(self%file_format, source%file_format)
        class default
            call self%reset()
        end select
    end subroutine copy_config_output_manager

    subroutine reset_config_output_manager(self)
        implicit none (type, external)
        class(type_config_output_manager), intent(inout) :: self

        self%interval_val = 0.0_real64
        self%interval_unit = -1
        self%output_unit = -1
        self%output_time_offset = 0.0_real64
        self%file_format = FILE_FORMATS_NONE
    end subroutine reset_config_output_manager

    !> Set any of the components given.
    subroutine set_values_config_output_manager(self, interval_val, interval_unit, output_unit, output_time_offset, &
            file_format)
        implicit none (type, external)
        class(type_config_output_manager), intent(inout) :: self
        real(real64), intent(in), optional :: interval_val
        integer(int32), intent(in), optional :: interval_unit
        integer(int32), intent(in), optional :: output_unit
        real(real64), intent(in), optional :: output_time_offset
        integer(int32), intent(in), optional :: file_format

        if (present(interval_val)) self%interval_val = interval_val
        if (present(interval_unit)) self%interval_unit = interval_unit
        if (present(output_unit)) self%output_unit = output_unit
        if (present(output_time_offset)) self%output_time_offset = output_time_offset
        if (present(file_format)) self%file_format = file_format
    end subroutine set_values_config_output_manager

    !> Copy out any of the components asked for.
    subroutine get_values_config_output_manager(self, interval_val, interval_unit, output_unit, output_time_offset, &
            file_format)
        implicit none (type, external)
        class(type_config_output_manager), intent(in) :: self
        real(real64), intent(inout), optional :: interval_val
        integer(int32), intent(inout), optional :: interval_unit
        integer(int32), intent(inout), optional :: output_unit
        real(real64), intent(inout), optional :: output_time_offset
        integer(int32), intent(inout), optional :: file_format

        if (present(interval_val)) interval_val = self%interval_val
        if (present(interval_unit)) interval_unit = self%interval_unit
        if (present(output_unit)) output_unit = self%output_unit
        if (present(output_time_offset)) output_time_offset = self%output_time_offset
        if (present(file_format)) file_format = self%file_format
    end subroutine get_values_config_output_manager

end module types_config_control_output_manager
