submodule(boundary_strategy) strategy_base
    use :: boundary_data_provider, only: type_bc_data_constant, type_bc_data_dynamic, type_bc_data_table
    use :: core_constants_ids, only: BC_DATA_PROVIDERS_CONSTANT, BC_DATA_PROVIDERS_DYNAMIC, BC_DATA_PROVIDERS_TABLE
    implicit none (type, external)
contains

    module pure elemental subroutine initialize_type_bc_result(self)
        implicit none (type, external)
        class(type_bc_result), intent(inout) :: self

        self%is_dirichlet = .false.
        self%prescribed_value = 0.0_real64
        self%flux_value = 0.0_real64
        self%flux_derivative = 0.0_real64
    end subroutine initialize_type_bc_result

    module subroutine initialize_abst_bc(self, physics_type, config)
        implicit none (type, external)
        class(abst_bc), intent(inout), target :: self
        integer(int32), intent(in) :: physics_type
        type(type_config_bc), intent(in) :: config

        self%physics_type = physics_type
        call config%get_values(bc_kind=self%bc_kind)

        self%provider = create_bc_data_provider(config)
    end subroutine initialize_abst_bc

    module subroutine destroy_abst_bc(self)
        implicit none (type, external)
        class(abst_bc), intent(inout) :: self

        if (allocated(self%provider)) then
            call self%provider%destroy()
            deallocate (self%provider)
        end if
    end subroutine destroy_abst_bc

    module subroutine update_provider_data_abst_bc(self, new_values)
        implicit none (type, external)
        class(abst_bc), intent(inout) :: self
        real(real64), intent(in) :: new_values(:)

        if (allocated(self%provider)) call self%provider%update_data(new_values)
    end subroutine update_provider_data_abst_bc

    !> The provider's data at `current_time`, without the state-dependent part.
    pure module subroutine get_data_abst_bc(self, current_time, values)
        implicit none (type, external)
        class(abst_bc), intent(inout) :: self
        real(real64), intent(in) :: current_time
        real(real64), intent(inout) :: values(BC_DATA_SIZE)

        values = 0.0_real64
        if (allocated(self%provider)) call self%provider%get_data(current_time, values)
    end subroutine get_data_abst_bc


    !> The data provider a condition asks for.
    function create_bc_data_provider(config) result(provider)
        implicit none (type, external)
        type(type_config_bc), intent(in) :: config
        class(abst_bc_data), allocatable :: provider
        integer(int32) :: data_kind

        call config%get_values(bc_data_kind=data_kind)

        select case (data_kind)
        case (BC_DATA_PROVIDERS_CONSTANT)
            allocate (type_bc_data_constant :: provider)
        case (BC_DATA_PROVIDERS_DYNAMIC)
            allocate (type_bc_data_dynamic :: provider)
        case (BC_DATA_PROVIDERS_TABLE)
            allocate (type_bc_data_table :: provider)
        end select

        call provider%initialize(config)
    end function create_bc_data_provider

end submodule strategy_base
