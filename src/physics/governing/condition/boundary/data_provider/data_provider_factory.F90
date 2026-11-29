module boundary_data_provider_factory
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use :: module_core, only: BC_DATA_PROVIDERS, type_config_bc
    use :: boundary_data_provider, only: abst_bc_data, type_bc_data_constant, type_bc_data_dynamic, type_bc_data_table
    use :: core_constants_ids, only: BC_DATA_PROVIDERS_CONSTANT, BC_DATA_PROVIDERS_DYNAMIC, BC_DATA_PROVIDERS_TABLE
    implicit none (type, external)
    private

    public :: create_bc_data_provider

contains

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

end module boundary_data_provider_factory
