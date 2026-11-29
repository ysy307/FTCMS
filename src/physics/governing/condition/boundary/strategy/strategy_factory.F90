module boundary_strategy_factory
    use, intrinsic :: iso_fortran_env, only: int32
    use :: module_core, only: HYDRAULIC_BC_TYPES, PHYSICS_TYPES, THERMAL_BC_TYPES, type_config_bc
    use :: boundary_strategy, only: abst_bc, type_bc_atmospheric, type_bc_convective, type_bc_dirichlet, type_bc_flux, &
            type_bc_radiation, type_bc_robin, type_bc_seepage
    use :: core_constants_ids, only: HYDRAULIC_BC_TYPES_ATMOSPHERIC, HYDRAULIC_BC_TYPES_DIRICHLET, HYDRAULIC_BC_TYPES_FLUX, &
            HYDRAULIC_BC_TYPES_ROBIN, HYDRAULIC_BC_TYPES_SEEPAGE, PHYSICS_TYPES_HYDRAULIC, PHYSICS_TYPES_THERMAL, &
            THERMAL_BC_TYPES_ATMOSPHERIC, THERMAL_BC_TYPES_CONVECTIVE, THERMAL_BC_TYPES_DIRICHLET, THERMAL_BC_TYPES_FLUX, &
            THERMAL_BC_TYPES_RADIATION, THERMAL_BC_TYPES_ROBIN
    implicit none (type, external)
    private

    public :: create_bc_strategy

contains

    function create_bc_strategy(config) result(bc)
        implicit none (type, external)
        type(type_config_bc), intent(in) :: config
        class(abst_bc), allocatable :: bc

        integer(int32) :: physics_type
        integer(int32) :: bc_kind

        call config%get_values(bc_kind=bc_kind)

        select case (bc_kind)
        case (THERMAL_BC_TYPES_DIRICHLET)
            allocate (type_bc_dirichlet :: bc)
            physics_type = PHYSICS_TYPES_THERMAL
        case (HYDRAULIC_BC_TYPES_DIRICHLET)
            allocate (type_bc_dirichlet :: bc)
            physics_type = PHYSICS_TYPES_HYDRAULIC
        case (THERMAL_BC_TYPES_FLUX)
            allocate (type_bc_flux :: bc)
            physics_type = PHYSICS_TYPES_THERMAL
        case (HYDRAULIC_BC_TYPES_FLUX)
            allocate (type_bc_flux :: bc)
            physics_type = PHYSICS_TYPES_HYDRAULIC
        case (THERMAL_BC_TYPES_ROBIN)
            allocate (type_bc_robin :: bc)
            physics_type = PHYSICS_TYPES_THERMAL
        case (HYDRAULIC_BC_TYPES_ROBIN)
            allocate (type_bc_robin :: bc)
            physics_type = PHYSICS_TYPES_HYDRAULIC
        case (THERMAL_BC_TYPES_ATMOSPHERIC)
            allocate (type_bc_atmospheric :: bc)
            physics_type = PHYSICS_TYPES_THERMAL
        case (HYDRAULIC_BC_TYPES_ATMOSPHERIC)
            allocate (type_bc_atmospheric :: bc)
            physics_type = PHYSICS_TYPES_HYDRAULIC
        case (THERMAL_BC_TYPES_RADIATION)
            allocate (type_bc_radiation :: bc)
            physics_type = PHYSICS_TYPES_THERMAL
        case (THERMAL_BC_TYPES_CONVECTIVE)
            allocate (type_bc_convective :: bc)
            physics_type = PHYSICS_TYPES_THERMAL
        case (HYDRAULIC_BC_TYPES_SEEPAGE)
            allocate (type_bc_seepage :: bc)
            physics_type = PHYSICS_TYPES_HYDRAULIC
        case default
            error stop "create_bc_strategy: unknown bc_kind. Check that boundary is active for the target physics."
        end select

        call bc%initialize(physics_type, config)
    end function create_bc_strategy

end module boundary_strategy_factory
