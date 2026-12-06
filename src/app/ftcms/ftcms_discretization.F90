!> What the input makes of every equation: its space, its fields and what crosses its faces.
submodule(app_ftcms) ftcms_discretization
    use :: stdlib_logger, only:global_logger
    use, intrinsic :: iso_c_binding, only: c_int, c_null_ptr
    use :: module_core, only:FE_SPACES, COEFFICIENT_EVALUATIONS, type_config_bc
    use :: module_input, only:BOUNDARY_TRANSLATOR
    use :: core_constants_ids, only: COEFFICIENT_EVALUATIONS_NODAL, COEFFICIENT_EVALUATIONS_QUADRATURE, &
            FE_SPACES_CROUZEIX_RAVIART, FE_SPACES_LAGRANGE, FLUX_SPACES_BREZZI_DOUGLAS_MARINI, &
            PENALTY_SYMMETRIES_NONSYMMETRIC, PENALTY_SYMMETRIES_SYMMETRIC, PHYSICS_TYPES_HYDRAULIC, PHYSICS_TYPES_THERMAL, &
            POTENTIAL_BASES_REDUCED, JUMP_HYBRID, JUMP_LOCAL, JUMP_PENALTY, JUMP_TWO_POINT, FLUX_LIMITERS_UPWIND, &
            NODE_PLACEMENTS_EQUISPACED
    use :: core_interop_petscfe_space, only: ELEMENT_FLUX, facet_element, scalar_element, vector_element
    implicit none (type, external)

    !> \(\sigma\) of an equation that states none.
    real(real64), parameter :: DEFAULT_PENALTY = 10.0_real64

contains

    module procedure choose_discretization
        integer(int32) :: id
        logical :: is_given

        do id = 1, PHYSICS_TYPES_COUNT
            self%is_active(id) = self%input%is_active(id)
        end do
        call self%input%get_discretization(self%space, self%degree, self%evaluation, self%flux_space, self%nodes, is_given)
        call self%input%get_face_terms(self%basis, self%symmetry, self%penalty, self%limiter)
        if (.not. is_given) then
            call global_logger%log_information("discretization_settings absent: every equation is lagrange, "// &
                                               "degree 1, quadrature")
        end if
        if (self%input%is_vapor_transport_enabled()) then
            error stop "Vapour transport is not implemented in this engine; set enable_vapor_transport false"
        end if
        ! The segregation sink and its latent heat (ice-lens growth) have
        ! no kernels; a material asking for them must not run without them.
        do id = 1, self%input%get_num_materials()
            if (self%input%is_segregating(id)) then
                error stop "Segregation (ice-lens growth) is not implemented in this engine; set segregation false"
            end if
        end do

        do id = 1, PHYSICS_TYPES_COUNT
            if (.not. self%is_active(id)) cycle
            if (.not. is_implemented(self, id)) then
                write (*, '(a)') "Not implemented: "//PHYSICS_TYPES%to_name(id)//" in "// &
                    FE_SPACES%to_name(self%space(id))//" of degree "//to_text(self%degree(id))//" with "// &
                    COEFFICIENT_EVALUATIONS%to_name(self%evaluation(id))//" coefficients"
                error stop "The discretisation_settings name a combination without kernels"
            end if
        end do
        if (.not. (self%is_active(PHYSICS_TYPES_THERMAL) .or. self%is_active(PHYSICS_TYPES_HYDRAULIC))) then
            error stop "Kernels exist for the heat and water equations only"
        end if
        call check_pair(self)
        do id = 1, PHYSICS_TYPES_COUNT
            self%coupled = self%coupled .or. (self%is_active(id) .and. has_jumps(self, id))
        end do
    end procedure choose_discretization

    !> Whether kernels exist for equation `id` in its chosen discretisation.
    logical function is_implemented(self, id)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        integer(int32), intent(in) :: id

        logical :: penalized, broken

        associate (space => self%space(id), degree => self%degree(id))
            penalized = space == FE_SPACES_DISCONTINUOUS .or. space == FE_SPACES_ENRICHED_GALERKIN
            broken = space == FE_SPACES_DISCONTINUOUS .or. space == FE_SPACES_LOCAL_DISCONTINUOUS
            select case (space)
            case (FE_SPACES_MIXED, FE_SPACES_EXPANDED_MIXED, FE_SPACES_HYBRIDIZED)
                is_implemented = .true.
            case (FE_SPACES_CROUZEIX_RAVIART)
                is_implemented = degree == 1
            case (FE_SPACES_FINITE_VOLUME)
                is_implemented = degree == 0
            case default
                is_implemented = degree >= 1
            end select
            ! A key that does not belong to the space is an error, not a wish.
            is_implemented = is_implemented .and. any(id == [PHYSICS_TYPES_THERMAL, PHYSICS_TYPES_HYDRAULIC]) &
                             .and. (self%flux_space(id) == 0 .or. has_flux_unknown(self, id)) &
                             .and. (self%nodes(id) == 0 .or. space == FE_SPACES_LAGRANGE) &
                             .and. (self%basis(id) == 0 .or. broken) &
                             .and. (self%symmetry(id) == 0 .or. penalized) &
                             .and. (self%penalty(id) < 0.0_real64 .or. penalized &
                                    .or. any(space == [FE_SPACES_LOCAL_DISCONTINUOUS, FE_SPACES_HYBRIDIZED])) &
                             .and. (self%limiter(id) == 0 .or. carries_cell_values(self, id))
            if (.not. is_implemented .or. self%evaluation(id) == COEFFICIENT_EVALUATIONS_QUADRATURE) return
            ! A flux of the lowest degree has its resistance at the vertices, with the temperature the cell holds there.
            if (space == FE_SPACES_MIXED) then
                is_implemented = id == PHYSICS_TYPES_HYDRAULIC .and. degree == 0
                return
            end if
            ! The nodal flux takes the temperature at the nodes of the pressure: those of the same space.
            is_implemented = id == PHYSICS_TYPES_HYDRAULIC .and. space == FE_SPACES_LAGRANGE &
                             .and. self%evaluation(id) == COEFFICIENT_EVALUATIONS_NODAL &
                             .and. self%is_active(PHYSICS_TYPES_THERMAL) .and. self%degree(PHYSICS_TYPES_THERMAL) == degree &
                             .and. self%space(PHYSICS_TYPES_THERMAL) == FE_SPACES_LAGRANGE &
                             .and. (self%nodes(id) == NODE_PLACEMENTS_EQUISPACED .eqv. &
                                    self%nodes(PHYSICS_TYPES_THERMAL) == NODE_PLACEMENTS_EQUISPACED)
        end associate
    end function is_implemented

    !> Whether equation `id` is the heat of cell values that the liquid carries across their faces.
    logical function carries_cell_values(self, id)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        integer(int32), intent(in) :: id

        carries_cell_values = id == PHYSICS_TYPES_THERMAL .and. self%space(id) == FE_SPACES_FINITE_VOLUME &
                              .and. self%is_active(PHYSICS_TYPES_HYDRAULIC) .and. self%input%is_heat_advection_enabled()
    end function carries_cell_values

    !> Whether equation `id` reconstructs its face values from a gradient of its cell values.
    pure logical function reconstructs(self, id)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        integer(int32), intent(in) :: id

        reconstructs = self%limiter(id) > FLUX_LIMITERS_UPWIND
    end function reconstructs

    !> Refuse a pair of spaces one of which lacks what the other reads of it.
    !>
    !> A temperature of cell values has no gradient, so the water that is drawn by one
    !> would not move and nothing would say so; and a pressure of cell values gives a
    !> flux between cells only, which carries heat between cell values only.
    subroutine check_pair(self)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self

        logical :: gradient_missing, flux_missing

        if (.not. (self%is_active(PHYSICS_TYPES_THERMAL) .and. self%is_active(PHYSICS_TYPES_HYDRAULIC))) return
        associate (heat => self%space(PHYSICS_TYPES_THERMAL), water => self%space(PHYSICS_TYPES_HYDRAULIC))
            gradient_missing = heat == FE_SPACES_FINITE_VOLUME &
                               .and. any(water == [FE_SPACES_LAGRANGE, FE_SPACES_CROUZEIX_RAVIART, FE_SPACES_DISCONTINUOUS, &
                                                   FE_SPACES_ENRICHED_GALERKIN])
            flux_missing = water == FE_SPACES_FINITE_VOLUME .and. heat /= FE_SPACES_FINITE_VOLUME &
                           .and. self%input%is_heat_advection_enabled()
            if (.not. (gradient_missing .or. flux_missing)) return
            write (*, '(a)') "Not implemented: thermal in "//FE_SPACES%to_name(heat)//" with hydraulic in "// &
                FE_SPACES%to_name(water)
            if (gradient_missing) error stop "A temperature of cell values has no gradient for the water to follow"
            error stop "A flux between cell values carries heat between cell values only; set enable_heat_advection false"
        end associate
    end subroutine check_pair

    !> The face unknowns of every equation a condition of which needs them follow
    !> the fields of the table, in the same order of equations.
    module procedure build_field_table
        integer(int32) :: id, next

        self%field_table%num_fields = 0
        do id = 1, PHYSICS_TYPES_COUNT
            if (.not. self%is_active(id)) cycle
            if (has_flux_unknown(self, id) .or. self%space(id) == FE_SPACES_LOCAL_DISCONTINUOUS) call add_field(self, id, ROLE_FLUX)
            if (self%space(id) == FE_SPACES_EXPANDED_MIXED .or. reconstructs(self, id)) call add_field(self, id, ROLE_GRADIENT)
            call add_field(self, id, ROLE_POTENTIAL)
            if (self%space(id) == FE_SPACES_ENRICHED_GALERKIN) call add_field(self, id, ROLE_CONSTANT)
        end do
        next = self%field_table%num_fields
        do id = 1, PHYSICS_TYPES_COUNT
            if (.not. (self%is_active(id) .and. needs_face_unknowns(self, id))) cycle
            self%field_numbers(ROLE_FACE, id) = next
            next = next + 1
        end do
        self%nodal_flux = self%is_active(PHYSICS_TYPES_HYDRAULIC) .and. &
                          self%evaluation(PHYSICS_TYPES_HYDRAULIC) == COEFFICIENT_EVALUATIONS_NODAL
    end procedure build_field_table

    !> Whether a condition of equation `id` needs a face unknown, or its space one on every face.
    logical function needs_face_unknowns(self, id)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        integer(int32), intent(in) :: id

        type(type_config_bc), allocatable :: configs(:)
        integer(int32) :: condition, bc_kind

        needs_face_unknowns = self%space(id) == FE_SPACES_HYBRIDIZED
        if (needs_face_unknowns) return
        call BOUNDARY_TRANSLATOR%execute(self%input, id, configs)
        if (.not. allocated(configs)) return
        do condition = 1, size(configs)
            call configs(condition)%get_values(bc_kind=bc_kind)
            needs_face_unknowns = needs_face_unknowns .or. takes_face_unknown(self, id, bc_kind)
        end do
    end function needs_face_unknowns

    !> The degree of the face unknowns of equation `id`: that of the normal component of
    !> a flux that is an unknown, which they pair with, or else that of the potential.
    pure function face_degree(self, id) result(degree)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        integer(int32), intent(in) :: id
        integer(int32) :: degree

        degree = self%degree(id)
        if (has_flux_unknown(self, id) .and. self%flux_space(id) == FLUX_SPACES_BREZZI_DOUGLAS_MARINI) degree = degree + 1
    end function face_degree

    !> Whether the flux of equation `id` is an unknown of RT or BDM, continuous or broken.
    pure logical function has_flux_unknown(self, id)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        integer(int32), intent(in) :: id

        has_flux_unknown = has_flux(self, id) .or. self%space(id) == FE_SPACES_HYBRIDIZED
    end function has_flux_unknown

    subroutine add_field(self, id, role)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        integer(int32), intent(in) :: id
        integer(int32), intent(in) :: role

        character(len=32) :: name

        name = field_name(id, role)
        associate (table => self%field_table)
            table%num_fields = table%num_fields + 1
            table%fields(table%num_fields) = type_field_entry(id, role, name, table%num_fields - 1, element_of(self, id, role))
            self%field_numbers(role, id) = table%num_fields - 1
        end associate
        self%temperature_field = self%field_numbers(ROLE_POTENTIAL, PHYSICS_TYPES_THERMAL)
        self%pressure_field = self%field_numbers(ROLE_POTENTIAL, PHYSICS_TYPES_HYDRAULIC)
    end subroutine add_field

    !> The element of one field of equation `id`.
    !>
    !> A Lagrange potential is continuous, and an enriched one with a number per cell
    !> besides. A flux of degree k is RT_k, or BDM_(k+1), with the discontinuous
    !> potential of degree k its divergence fills; one of a local discontinuous form is
    !> a vector of the potential's own polynomials. A gradient has the flux's element
    !> cell by cell: what conducts jumps between materials, so its normal component
    !> does, and it has to hold whatever tests it; that of cell values is one vector
    !> per cell. A hybridized flux has the flux's element cell by cell too: the face
    !> unknowns hold its cells together.
    pure function element_of(self, id, role) result(element)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        integer(int32), intent(in) :: id
        integer(int32), intent(in) :: role
        type(type_element_description) :: element

        logical :: shared, full

        shared = role == ROLE_FLUX .and. self%space(id) /= FE_SPACES_HYBRIDIZED
        full = self%basis(id) /= POTENTIAL_BASES_REDUCED
        if (role == ROLE_CONSTANT) then
            element = scalar_element(0_int32)
        else if (role == ROLE_POTENTIAL) then
            select case (self%space(id))
            case (FE_SPACES_LAGRANGE, FE_SPACES_ENRICHED_GALERKIN)
                element = scalar_element(self%degree(id), continuous=.true., &
                                         equispaced=self%nodes(id) == NODE_PLACEMENTS_EQUISPACED)
            case (FE_SPACES_CROUZEIX_RAVIART)
                element = facet_element()
            case default
                element = scalar_element(self%degree(id), continuous=.false., tensor=full)
            end select
        else if (any(self%space(id) == [FE_SPACES_LOCAL_DISCONTINUOUS, FE_SPACES_FINITE_VOLUME])) then
            element = scalar_element(self%degree(id), components=self%dimension, continuous=.false., tensor=full)
        else if (self%flux_space(id) == FLUX_SPACES_BREZZI_DOUGLAS_MARINI) then
            element = vector_element(ELEMENT_FLUX, self%degree(id) + 1_int32, self%dimension, trimmed=.false., continuous=shared)
        else
            element = vector_element(ELEMENT_FLUX, self%degree(id), self%dimension, trimmed=.true., continuous=shared)
        end if
    end function element_of

    !> The name of a field, which is also its options prefix and output name.
    pure function field_name(id, role) result(name)
        implicit none (type, external)
        integer(int32), intent(in) :: id
        integer(int32), intent(in) :: role
        character(len=32) :: name

        character(len=*), parameter :: HEAT(NUM_ROLES) = [character(len=32) :: "temperature", "heat_flux", &
                                                          "temperature_gradient", "temperature_constant", &
                                                          "temperature_face"]
        character(len=*), parameter :: WATER(NUM_ROLES) = [character(len=32) :: "pressure", "water_flux", &
                                                           "pressure_gradient", "pressure_constant", "pressure_face"]

        if (id == PHYSICS_TYPES_THERMAL) then
            name = HEAT(role)
        else if (id == PHYSICS_TYPES_HYDRAULIC) then
            name = WATER(role)
        else
            name = PHYSICS_TYPES%to_name(id)
        end if
    end function field_name

    !> The quadrature the fields share integrates the square of the largest polynomials
    !> exactly on an affine cell, which the mass of the flux needs.
    module procedure build_fields
        integer(int32) :: f, degree, id, face_number
        integer(c_int) :: ierr

        ierr = 0
        call self%field_table%elements%initialize(transfer(self%dm%v, c_null_ptr), ierr)
        if (ierr /= 0) error stop "The mesh has cells of more than two shapes, or of a shape without elements"
        ! On a segment BDM_k+1 is RT_k, and the values at the middle of the faces are those at the vertices.
        if (self%dimension == 1 .and. any(self%is_active .and. self%flux_space == FLUX_SPACES_BREZZI_DOUGLAS_MARINI)) then
            write (*, '(a)') "Not implemented: brezzi_douglas_marini on segments, where it is raviart_thomas"
            error stop "The flux space has no element of its own on a segment"
        end if
        if (self%dimension == 1 .and. any(self%is_active .and. self%space == FE_SPACES_CROUZEIX_RAVIART)) then
            write (*, '(a)') "Not implemented: crouzeix_raviart on segments, where it is lagrange"
            error stop "The space has no element of its own on a segment"
        end if
        ! On a tensor cell PETSc's full vector space is [Q_k]^d, which is not BDM: its divergence
        ! leaves the potential's space and the pair loses its accuracy. BDM_1 of a quadrilateral has its own.
        if (any(self%flux_space == FLUX_SPACES_BREZZI_DOUGLAS_MARINI .and. (self%degree > 0 .or. self%dimension == 3)) .and. &
            self%field_table%elements%has_tensor_cells()) then
            write (*, '(a)') "Not implemented: brezzi_douglas_marini on hexahedra, and of degree 1 and more on "// &
                "quadrilaterals; use raviart_thomas"
            error stop "The flux space has no element on a cell shape of the mesh"
        end if
        if (any(self%is_active .and. self%space == FE_SPACES_CROUZEIX_RAVIART) .and. &
            self%field_table%elements%has_tensor_cells()) then
            write (*, '(a)') "Not implemented: crouzeix_raviart on quadrilaterals and hexahedra"
            error stop "The space has no element on a cell shape of the mesh"
        end if
        if (any(self%basis == POTENTIAL_BASES_REDUCED)) then
            if (.not. self%field_table%elements%is_affine()) then
                call global_logger%log_warning("basis reduced: the mesh has quadrilaterals that are no parallelograms, on "// &
                                               "which these polynomials do not hold a linear function")
            end if
        end if
        degree = 1
        do f = 1, self%field_table%num_fields
            associate (entry => self%field_table%fields(f))
                call self%field_table%elements%add_field(trim(entry%name), entry%element)
                degree = max(degree, entry%element%get_polynomial_degree())
            end associate
        end do
        self%quadrature_order = 2*degree
        call self%field_table%elements%attach(self%quadrature_order, ierr)
        if (ierr /= 0) error stop "PETSc could not build the elements of the fields"
        do id = 1, PHYSICS_TYPES_COUNT
            if (self%field_numbers(ROLE_FACE, id) < 0) cycle
            call self%field_table%elements%add_face_field(face_degree(self, id), face_number)
            if (face_number /= self%field_numbers(ROLE_FACE, id) - self%field_table%num_fields) then
                error stop "The face unknowns are not numbered after the fields"
            end if
        end do
    end procedure build_fields

    !> Heat is conducted, and carried by the liquid wherever water moves unless
    !> the input turns that advection off. A `nodal` water field assembles its
    !> Darcy term outside the cell loop.
    module procedure set_physics_layout
        integer(int32) :: id

        call self%physics%set_layout(self%dimension, self%field_numbers(:, PHYSICS_TYPES_THERMAL), &
                                     self%field_numbers(:, PHYSICS_TYPES_HYDRAULIC), &
                                     self%input%is_heat_advection_enabled(), self%nodal_flux)
        do id = 1, PHYSICS_TYPES_COUNT
            if (.not. (self%is_active(id) .and. has_jumps(self, id))) cycle
            call self%physics%set_jump(id, jump_of(self%space(id)), penalty_of(self, id), theta_of(self%symmetry(id)), &
                                       self%limiter(id))
        end do
    end procedure set_physics_layout

    !> What holds the cells of one space together across their faces.
    pure function jump_of(space) result(jump)
        implicit none (type, external)
        integer(int32), intent(in) :: space
        integer(int32) :: jump

        select case (space)
        case (FE_SPACES_FINITE_VOLUME)
            jump = JUMP_TWO_POINT
        case (FE_SPACES_LOCAL_DISCONTINUOUS)
            jump = JUMP_LOCAL
        case (FE_SPACES_HYBRIDIZED)
            jump = JUMP_HYBRID
        case default
            jump = JUMP_PENALTY
        end select
    end function jump_of

    !> \(\sigma k^2\) of one equation, or the \(\tau h/\delta\) of a hybridized one, zero unless given.
    pure function penalty_of(self, id) result(penalty)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        integer(int32), intent(in) :: id
        real(real64) :: penalty

        if (self%space(id) == FE_SPACES_HYBRIDIZED) then
            penalty = max(self%penalty(id), 0.0_real64)
            return
        end if
        penalty = DEFAULT_PENALTY
        if (self%penalty(id) >= 0.0_real64) penalty = self%penalty(id)
        penalty = penalty*real(self%degree(id)**2, real64)
    end function penalty_of

    !> \(\theta\) of a penalty form.
    pure function theta_of(symmetry) result(theta)
        implicit none (type, external)
        !> `PENALTY_SYMMETRIES` id, 0 for the default.
        integer(int32), intent(in) :: symmetry
        real(real64) :: theta

        select case (symmetry)
        case (PENALTY_SYMMETRIES_SYMMETRIC)
            theta = 1.0_real64
        case (PENALTY_SYMMETRIES_NONSYMMETRIC)
            theta = -1.0_real64
        case default
            theta = 0.0_real64
        end select
    end function theta_of

end submodule ftcms_discretization
