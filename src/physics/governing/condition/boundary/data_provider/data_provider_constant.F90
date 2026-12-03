submodule(boundary_data_provider) data_provider_constant
    use :: core_constants_ids, only: BC_DATA_PROVIDERS_CONSTANT
    implicit none (type, external)
contains

    module subroutine initialize_type_bc_data_constant(self, config)
        implicit none (type, external)
        class(type_bc_data_constant), intent(inout) :: self
        type(type_config_bc), intent(in) :: config

        real(real64), allocatable :: values(:, :)

        call config%get_values(num_variables=self%data_size)
        call config%get_series(values=values)
        ! A constant condition carries its values at its first time.
        call allocate_array(self%constant_values, values(1:self%data_size, 1))

        self%data_kind = BC_DATA_PROVIDERS_CONSTANT
    end subroutine initialize_type_bc_data_constant

    module subroutine update_data_constant(self, new_values)
        implicit none (type, external)
        class(type_bc_data_constant), intent(inout) :: self
        real(real64), intent(in) :: new_values(:)

        integer(int32) :: n
        n = min(size(new_values), size(self%constant_values))
        if (n > 0) self%constant_values(1:n) = new_values(1:n)
    end subroutine update_data_constant

    module subroutine destroy_type_bc_data_constant(self)
        implicit none (type, external)
        class(type_bc_data_constant), intent(inout) :: self

        call deallocate_array(self%constant_values)

        self%data_kind = -1
    end subroutine destroy_type_bc_data_constant

    module pure subroutine get_data_bc_data_constant(self, current_time, values)
        implicit none (type, external)
        class(type_bc_data_constant), intent(inout) :: self
        real(real64), intent(in) :: current_time
        real(real64), intent(inout) :: values(BC_DATA_SIZE)

        values = 0.0_real64
        values(1:self%data_size) = self%constant_values(1:self%data_size)

    end subroutine get_data_bc_data_constant

end submodule data_provider_constant
