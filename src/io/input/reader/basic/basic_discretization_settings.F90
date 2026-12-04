submodule(io_input) input_basic_discretization_settings
    use :: core_constants_ids, only: PHYSICS_TYPES_COUNT
    implicit none (type, external)
    !!------------------------------------------------------------------------------------------------------------------------------
    ! JSON key names for the discretisation of the governing equations
    !!------------------------------------------------------------------------------------------------------------------------------
    character(*), parameter :: discretization_settings = "discretization_settings"
    character(*), parameter :: space = "space"
    character(*), parameter :: degree = "degree"
    character(*), parameter :: coefficient_evaluation = "coefficient_evaluation"
    character(*), parameter :: flux_space = "flux_space"
    character(*), parameter :: basis = "basis"
    character(*), parameter :: symmetry = "symmetry"
    character(*), parameter :: penalty = "penalty"
    character(*), parameter :: limiter = "limiter"
    character(*), parameter :: nodes = "nodes"
    character(*), parameter :: space_strings(9) = [character(len=20) :: "lagrange", "mixed", "expanded_mixed", &
                                                   "crouzeix_raviart", "discontinuous", "enriched_galerkin", &
                                                   "local_discontinuous", "finite_volume", "hybridized"]
    character(*), parameter :: basis_strings(2) = [character(len=16) :: "full", "reduced"]
    character(*), parameter :: symmetry_strings(3) = [character(len=16) :: "symmetric", "incomplete", "nonsymmetric"]
    character(*), parameter :: limiter_strings(8) = [character(len=20) :: "upwind", "unlimited", "minmod", "van_leer", &
                                                     "van_albada", "superbee", "monotonized_central", "sine"]
    character(*), parameter :: node_strings(2) = [character(len=16) :: "gauss_lobatto", "equispaced"]
    character(*), parameter :: evaluation_strings(2) = [character(len=16) :: "quadrature", "nodal"]
    character(*), parameter :: flux_space_strings(2) = [character(len=24) :: "raviart_thomas", "brezzi_douglas_marini"]
    !!------------------------------------------------------------------------------------------------------------------------------
contains
    !> Read `discretization_settings.<physics>.{space, degree, coefficient_evaluation, flux_space, nodes, basis, symmetry,
    !> penalty, limiter}`.
    !>
    !> One block per active governing equation, keyed by its `PHYSICS_TYPES`
    !> name, with the same keys for every equation. A missing block or key
    !> keeps the default of `type_discretization_settings`: a degree-one
    !> Lagrange space with the laws evaluated at the quadrature points. Only the
    !> names and the range are checked here; whether the engine implements a
    !> combination is the engine's decision.
    module subroutine read_discretization_settings(self, json, is_active)
        implicit none (type, external)
        class(type_discretization_settings), intent(inout) :: self
        type(type_json_document), intent(inout) :: json
        logical, intent(in) :: is_active(:)

        character(256) :: buffer(3)
        character(:), allocatable :: name
        integer(int32) :: id
        logical :: found

        buffer = [character(256) :: discretization_settings, "", ""]

        associate (settings => self)
            settings%is_given = .false.
            do id = 1, PHYSICS_TYPES_COUNT
                if (.not. is_active(id)) cycle
                buffer(2) = PHYSICS_TYPES%to_name(id)

                buffer(3) = space
                call json%get_value(json%join(buffer), name, found=found, is_required=.false., &
                                    default_value="lagrange", valid_list=space_strings)
                settings%is_given = settings%is_given .or. found
                settings%space(id) = FE_SPACES%to_id(name)

                buffer(3) = degree
                call json%get_value(json%join(buffer), settings%degree(id), found=found, is_required=.false., &
                                    default_value=1_int32, valid_range=[0_int32, 8_int32])
                settings%is_given = settings%is_given .or. found

                buffer(3) = coefficient_evaluation
                call json%get_value(json%join(buffer), name, found=found, is_required=.false., &
                                    default_value="quadrature", valid_list=evaluation_strings)
                settings%is_given = settings%is_given .or. found
                settings%coefficient_evaluation(id) = COEFFICIENT_EVALUATIONS%to_id(name)

                ! The key has no default: it belongs to an equation with a flux only.
                settings%flux_space(id) = 0
                buffer(3) = flux_space
                call json%get_value(json%join(buffer), name, found=found, is_required=.false., &
                                    default_value="raviart_thomas", valid_list=flux_space_strings)
                if (found) settings%flux_space(id) = FLUX_SPACES%to_id(name)
                settings%is_given = settings%is_given .or. found

                ! Nor has this, which belongs to a Lagrange potential.
                settings%nodes(id) = 0
                buffer(3) = nodes
                call json%get_value(json%join(buffer), name, found=found, is_required=.false., &
                                    default_value="gauss_lobatto", valid_list=node_strings)
                if (found) settings%nodes(id) = NODE_PLACEMENTS%to_id(name)
                settings%is_given = settings%is_given .or. found

                ! Nor have these, which belong to an equation whose cells share no unknowns.
                settings%basis(id) = 0
                buffer(3) = basis
                call json%get_value(json%join(buffer), name, found=found, is_required=.false., &
                                    default_value="full", valid_list=basis_strings)
                if (found) settings%basis(id) = POTENTIAL_BASES%to_id(name)
                settings%is_given = settings%is_given .or. found

                settings%symmetry(id) = 0
                buffer(3) = symmetry
                call json%get_value(json%join(buffer), name, found=found, is_required=.false., &
                                    default_value="incomplete", valid_list=symmetry_strings)
                if (found) settings%symmetry(id) = PENALTY_SYMMETRIES%to_id(name)
                settings%is_given = settings%is_given .or. found

                buffer(3) = penalty
                call json%get_value(json%join(buffer), settings%penalty(id), found=found, is_required=.false., &
                                    default_value=-1.0_real64, valid_range=[0.0_real64, 1.0e6_real64])
                settings%is_given = settings%is_given .or. found

                ! Nor has this, which belongs to the heat of cell values that the liquid carries.
                settings%limiter(id) = 0
                buffer(3) = limiter
                call json%get_value(json%join(buffer), name, found=found, is_required=.false., &
                                    default_value="upwind", valid_list=limiter_strings)
                if (found) settings%limiter(id) = FLUX_LIMITERS%to_id(name)
                settings%is_given = settings%is_given .or. found
            end do
        end associate
    end subroutine read_discretization_settings

    module subroutine display_discretization_settings(self, is_active)
        implicit none (type, external)
        class(type_discretization_settings), intent(in) :: self
        logical, intent(in) :: is_active(:)

        integer(int32) :: id

        do id = 1, PHYSICS_TYPES_COUNT
            if (.not. is_active(id)) cycle
            write (*, '(a)') "Discretization "//PHYSICS_TYPES%to_name(id)//": " &
                //FE_SPACES%to_name(self%space(id))//", degree "//to_string(self%degree(id)) &
                //", "//COEFFICIENT_EVALUATIONS%to_name(self%coefficient_evaluation(id))
        end do
    end subroutine display_discretization_settings
end submodule input_basic_discretization_settings
