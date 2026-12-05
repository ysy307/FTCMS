!> The finite-element spaces of a DMPlex, described by what they are.
!>
!> A field is described by its kind of degree of freedom, its degree and its
!> continuity, and PETSc's elements are built from that for every cell shape the
!> mesh holds. The fields, the essential conditions and the section they decide
!> are given to the DM in that order:
!>
!> 1. `initialize` finds the cell shapes,
!> 2. `add_field`, once per field, and `attach`,
!> 3. `constrain`, once per essential condition, and `add_face_field` and
!>    `place`, once per field of unknowns on faces alone and per label value it holds on,
!> 4. `build_section`,
!> 5. `get_constrained`, once per field with conditions, `give_matrix` to the solver, and `condense` where
!>    the cells meet through face fields alone.
module core_interop_petscfe_space
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use, intrinsic :: iso_c_binding, only: c_char, c_double, c_int, c_null_char, c_null_ptr, c_ptr
    implicit none (type, external)
    private

    public :: type_element_description
    public :: type_petscfe_space
    public :: scalar_element
    public :: vector_element
    public :: facet_element

    ! What the degrees of freedom of an element are, as in petscfe_space.c.
    integer(int32), parameter, public :: ELEMENT_VALUE = 0       !< Point values of a scalar.
    integer(int32), parameter, public :: ELEMENT_FLUX = 1        !< Normal components: H(div).
    integer(int32), parameter, public :: ELEMENT_CIRCULATION = 2 !< Tangential components: H(curl).
    integer(int32), parameter, public :: ELEMENT_FACET = 3       !< Values at the middle of the faces: Crouzeix-Raviart.

    !> How many cell shapes one mesh may hold.
    integer(int32), parameter, public :: MAX_CELL_SHAPES = 2

    !> Length of the name of a field.
    integer(int32), parameter :: NAME_LENGTH = 32

    !> One element, whatever the shape of the cell.
    !>
    !> | element                    | kind        | trimmed | continuous |
    !> | -------------------------- | ----------- | ------- | ---------- |
    !> | Lagrange of degree k       | value       |         | yes        |
    !> | discontinuous of degree k  | value       |         | no         |
    !> | Raviart-Thomas RT_k        | flux        | yes     | yes        |
    !> | Brezzi-Douglas-Marini      | flux        | no      | yes        |
    !> | Nedelec, first and second  | circulation | yes, no | yes        |
    !> | Crouzeix-Raviart           | facet       |         | in the mean |
    !>
    !> A full flux element on a quadrilateral is [Q_k]^2, which is not BDM and is
    !> no partner of a discontinuous potential, except of degree one, which is BDM_1;
    !> Crouzeix-Raviart lives on triangles.
    type :: type_element_description
        private
        !> `ELEMENT_*`.
        integer(int32) :: kind = ELEMENT_VALUE
        !> Degree of the polynomials; k for RT_k and the first Nedelec family.
        integer(int32) :: degree = 1
        !> Components of the field; the dimension for a vector element.
        integer(int32) :: components = 1
        !> Whether a vector element is trimmed, which a full one of the same degree contains.
        logical :: trimmed = .false.
        !> Whether cells share the degrees of freedom on their faces.
        logical :: continuous = .true.
        !> Whether a scalar is Q_k on a tensor cell; P_k otherwise, if discontinuous.
        logical :: tensor = .true.
        !> Whether a continuous scalar has equispaced nodes; Gauss-Lobatto ones, PETSc's, otherwise.
        logical :: equispaced = .false.
    contains
        ! ---- Getter ----
        procedure, public, pass(self) :: get_polynomial_degree
    end type type_element_description

    !> One field of a space.
    type :: type_space_field
        private
        character(len=NAME_LENGTH) :: name = ""
        type(type_element_description) :: element
    end type type_space_field

    !> The fields of one DM.
    type :: type_petscfe_space
        private
        !> The DM handle, `transfer(dm%v, c_null_ptr)`.
        type(c_ptr) :: dm = c_null_ptr
        !> Polytope numbers of the cell shapes the mesh holds.
        integer(c_int) :: shapes(MAX_CELL_SHAPES) = 0
        integer(c_int) :: num_shapes = 0
        type(type_space_field), allocatable :: fields(:)
        !> Degree of each field of unknowns on faces alone, which follow the fields.
        integer(c_int), allocatable :: face_degrees(:)
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_petscfe_space
        ! ---- Mutator ----
        procedure, public, pass(self) :: add_field
        procedure, public, pass(self) :: attach
        procedure, public, pass(self) :: constrain
        procedure, public, pass(self) :: add_face_field
        procedure, public, pass(self) :: place
        procedure, public, pass(self) :: build_section
        procedure, public, pass(self) :: give_matrix
        procedure, public, pass(self) :: condense
        ! ---- Inquiry ----
        procedure, public, pass(self) :: has_tensor_cells
        procedure, public, pass(self) :: is_affine
        ! ---- Getter ----
        procedure, public, pass(self) :: get_constrained
        procedure, public, pass(self) :: get_node_weights
    end type type_petscfe_space

    interface
        function ftcms_space_shapes(dm, count, shapes) bind(c, name="ftcms_space_shapes") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), intent(inout) :: count
            integer(c_int), intent(inout) :: shapes(*)
            integer(c_int) :: ierr
        end function ftcms_space_shapes

        function ftcms_space_is_tensor(shape) bind(c, name="ftcms_space_is_tensor") result(is_tensor)
            import :: c_int
            implicit none (type, external)
            integer(c_int), value :: shape
            integer(c_int) :: is_tensor
        end function ftcms_space_is_tensor

        function ftcms_space_is_affine(dm, affine) bind(c, name="ftcms_space_is_affine") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), intent(inout) :: affine
            integer(c_int) :: ierr
        end function ftcms_space_is_affine

        function ftcms_space_create_element(dm, shape, kind, degree, components, trimmed, continuous, tensor, equispaced, &
                                            order, name, element) bind(c, name="ftcms_space_create_element") result(ierr)
            import :: c_char, c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: shape
            integer(c_int), value :: kind
            integer(c_int), value :: degree
            integer(c_int), value :: components
            integer(c_int), value :: trimmed
            integer(c_int), value :: continuous
            integer(c_int), value :: tensor
            integer(c_int), value :: equispaced
            integer(c_int), value :: order
            character(kind=c_char), intent(in) :: name(*)
            type(c_ptr), intent(inout) :: element
            integer(c_int) :: ierr
        end function ftcms_space_create_element

        function ftcms_space_attach(dm, num_shapes, shapes, num_fields, elements) &
            bind(c, name="ftcms_space_attach") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: num_shapes
            integer(c_int), intent(in) :: shapes(*)
            integer(c_int), value :: num_fields
            type(c_ptr), intent(inout) :: elements(*)
            integer(c_int) :: ierr
        end function ftcms_space_attach

        function ftcms_space_constrain(dm, field, label_name, value, number) &
            bind(c, name="ftcms_space_constrain") result(ierr)
            import :: c_char, c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: field
            character(kind=c_char), intent(in) :: label_name(*)
            integer(c_int), value :: value
            integer(c_int), value :: number
            integer(c_int) :: ierr
        end function ftcms_space_constrain

        function ftcms_space_place(dm, face_field, label_name, value) bind(c, name="ftcms_space_place") result(ierr)
            import :: c_char, c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: face_field, value
            character(kind=c_char), intent(in) :: label_name(*)
            integer(c_int) :: ierr
        end function ftcms_space_place

        function ftcms_space_build_section(dm, num_face_fields, degrees) bind(c, name="ftcms_space_build_section") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: num_face_fields
            integer(c_int), intent(in) :: degrees(*)
            integer(c_int) :: ierr
        end function ftcms_space_build_section

        function ftcms_space_give_matrix(dm, snes) bind(c, name="ftcms_space_give_matrix") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            type(c_ptr), value :: snes
            integer(c_int) :: ierr
        end function ftcms_space_give_matrix

        function ftcms_space_condense(dm, snes) bind(c, name="ftcms_space_condense") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            type(c_ptr), value :: snes
            integer(c_int) :: ierr
        end function ftcms_space_condense

        function ftcms_space_constrained(dm, field, count, dofs, numbers, weights) &
            bind(c, name="ftcms_space_constrained") result(ierr)
            import :: c_double, c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: field
            integer(c_int), intent(inout) :: count
            integer(c_int), intent(inout) :: dofs(*)
            integer(c_int), intent(inout) :: numbers(*)
            real(c_double), intent(inout) :: weights(*)
            integer(c_int) :: ierr
        end function ftcms_space_constrained

        function ftcms_space_node_weights(dm, shape, field, count, weights) bind(c, name="ftcms_space_node_weights") result(ierr)
            import :: c_double, c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: shape
            integer(c_int), value :: field
            integer(c_int), value :: count
            real(c_double), intent(inout) :: weights(*)
            integer(c_int) :: ierr
        end function ftcms_space_node_weights
    end interface

contains

    ! ---- Elements ----

    !> Point values of a scalar, or of every component of one.
    pure function scalar_element(degree, components, continuous, tensor, equispaced) result(element)
        implicit none (type, external)
        !> Degree of the polynomials.
        integer(int32), intent(in) :: degree
        !> Components of the field; one by default.
        integer(int32), intent(in), optional :: components
        !> Whether cells share the values on their faces; true by default.
        logical, intent(in), optional :: continuous
        !> Whether it is Q_k on a tensor cell, the default, or P_k.
        logical, intent(in), optional :: tensor
        !> Whether its nodes are equispaced; Gauss-Lobatto by default.
        logical, intent(in), optional :: equispaced
        type(type_element_description) :: element

        element%kind = ELEMENT_VALUE
        element%degree = degree
        if (present(components)) element%components = components
        if (present(continuous)) element%continuous = continuous
        if (present(tensor)) element%tensor = tensor
        if (present(equispaced)) element%equispaced = equispaced
    end function scalar_element

    !> Normal or tangential components of a vector.
    pure function vector_element(kind, degree, dimension, trimmed, continuous) result(element)
        implicit none (type, external)
        !> `ELEMENT_FLUX` or `ELEMENT_CIRCULATION`.
        integer(int32), intent(in) :: kind
        !> Degree of the polynomials; k for RT_k and the first Nedelec family.
        integer(int32), intent(in) :: degree
        !> Dimension of the cells.
        integer(int32), intent(in) :: dimension
        !> Whether the space is trimmed: RT and the first Nedelec family.
        logical, intent(in) :: trimmed
        !> Whether cells share the components on their faces; true by default.
        logical, intent(in), optional :: continuous
        type(type_element_description) :: element

        element%kind = kind
        element%degree = degree
        element%components = dimension
        element%trimmed = trimmed
        if (present(continuous)) element%continuous = continuous
    end function vector_element

    !> A linear scalar whose values at the middle of the faces are shared, on triangles only.
    pure function facet_element() result(element)
        implicit none (type, external)
        type(type_element_description) :: element

        element%kind = ELEMENT_FACET
    end function facet_element

    ! ---- Lifecycle ----

    !> Hold the DM and find its cell shapes. Collective.
    !>
    !> Returns PETSc's error code when the mesh holds more shapes than
    !> `MAX_CELL_SHAPES`.
    subroutine initialize_petscfe_space(self, dm, ierr)
        implicit none (type, external)
        class(type_petscfe_space), intent(inout) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        self%dm = dm
        self%num_shapes = int(MAX_CELL_SHAPES, c_int)
        if (allocated(self%fields)) deallocate (self%fields)
        allocate (self%fields(0))
        if (allocated(self%face_degrees)) deallocate (self%face_degrees)
        allocate (self%face_degrees(0))
        ierr = ftcms_space_shapes(dm, self%num_shapes, self%shapes)
    end subroutine initialize_petscfe_space

    ! ---- Mutator ----

    !> Append one field; its number is how many were added before it.
    subroutine add_field(self, name, element)
        implicit none (type, external)
        class(type_petscfe_space), intent(inout) :: self
        !> The name PETSc gives the field.
        character(len=*), intent(in) :: name
        type(type_element_description), intent(in) :: element

        type(type_space_field), allocatable :: grown(:)

        if (.not. allocated(self%fields)) error stop "A field is added to a space before it is initialised"
        allocate (grown, source=[self%fields, type_space_field(name, element)])
        call move_alloc(grown, self%fields)
    end subroutine add_field

    !> Build the element of every field on every shape and give them to the DM. Collective.
    !>
    !> Returns PETSc's error code when PETSc has no such element.
    subroutine attach(self, order, ierr)
        implicit none (type, external)
        class(type_petscfe_space), intent(inout) :: self
        !> Order of the quadrature every field shares.
        integer(int32), intent(in) :: order
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        type(c_ptr) :: elements(size(self%fields), self%num_shapes)
        character(kind=c_char, len=NAME_LENGTH + 1) :: name
        integer(int32) :: f, s

        elements = c_null_ptr
        do s = 1, self%num_shapes
            do f = 1, size(self%fields, kind=int32)
                associate (element => self%fields(f)%element)
                    name = trim(self%fields(f)%name)//c_null_char
                    ierr = ftcms_space_create_element(self%dm, self%shapes(s), int(element%kind, c_int), &
                                                      int(element%degree, c_int), int(element%components, c_int), &
                                                      merge(1_c_int, 0_c_int, element%trimmed), &
                                                      merge(1_c_int, 0_c_int, element%continuous), &
                                                      merge(1_c_int, 0_c_int, element%tensor), &
                                                      merge(1_c_int, 0_c_int, element%equispaced), int(order, c_int), name, &
                                                      elements(f, s))
                end associate
                if (ierr /= 0) return
            end do
        end do
        ierr = ftcms_space_attach(self%dm, self%num_shapes, self%shapes, size(self%fields, kind=c_int), elements)
    end subroutine attach

    !> Constrain a field on the faces of one label value, as condition `number`.
    !>
    !> A point two conditions share belongs to the one with the larger number. Every
    !> rank calls it, whether or not it holds such a face.
    !> Costs \(O(N_F)\) in the faces of the value.
    subroutine constrain(self, field, label, value, number, ierr)
        implicit none (type, external)
        class(type_petscfe_space), intent(in) :: self
        !> Zero-based field number.
        integer(int32), intent(in) :: field
        !> The label and value of the faces.
        character(len=*), intent(in) :: label
        integer(int32), intent(in) :: value
        !> Number of the condition, from 1.
        integer(int32), intent(in) :: number
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        character(kind=c_char, len=len_trim(label) + 1) :: name

        name = trim(label)//c_null_char
        ierr = ftcms_space_constrain(self%dm, int(field, c_int), name, int(value, c_int), int(number, c_int))
    end subroutine constrain

    !> Append a field of unknowns on faces alone, independent polynomials of one
    !> degree on each face it is placed on, and return its number from zero.
    !>
    !> Its field number in the section is the number of fields of elements plus that number.
    subroutine add_face_field(self, degree, face_field)
        implicit none (type, external)
        class(type_petscfe_space), intent(inout) :: self
        !> Degree of the polynomials on each face.
        integer(int32), intent(in) :: degree
        !> Number of the face field, from zero.
        integer(int32), intent(inout) :: face_field

        integer(c_int), allocatable :: grown(:)

        if (.not. allocated(self%face_degrees)) error stop "A face field is added to a space before it is initialised"
        face_field = size(self%face_degrees, kind=int32)
        allocate (grown, source=[self%face_degrees, int(degree, c_int)])
        call move_alloc(grown, self%face_degrees)
    end subroutine add_face_field

    !> Let face field `face_field` carry unknowns on the faces of one label value.
    !>
    !> Every rank calls it, whether or not it holds such a face. Costs \(O(N_F)\)
    !> in the faces of the value.
    subroutine place(self, face_field, label, value, ierr)
        implicit none (type, external)
        class(type_petscfe_space), intent(in) :: self
        !> Number of the face field, from zero.
        integer(int32), intent(in) :: face_field
        !> The label and value of the faces.
        character(len=*), intent(in) :: label
        integer(int32), intent(in) :: value
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        character(kind=c_char, len=len_trim(label) + 1) :: name

        if (face_field < 0 .or. face_field >= size(self%face_degrees)) error stop "A face field is placed before it is added"
        name = trim(label)//c_null_char
        ierr = ftcms_space_place(self%dm, int(face_field, c_int), name, int(value, c_int))
    end subroutine place

    !> Build the DM's section from its fields, constraints and face fields. Collective.
    subroutine build_section(self, ierr)
        implicit none (type, external)
        class(type_petscfe_space), intent(in) :: self
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        integer(c_int) :: none(1)

        none = 0
        if (size(self%face_degrees) == 0) then
            ierr = ftcms_space_build_section(self%dm, 0_c_int, none)
        else
            ierr = ftcms_space_build_section(self%dm, size(self%face_degrees, kind=c_int), self%face_degrees)
        end if
    end subroutine build_section

    !> Give a solver of the DM its matrix where the DM has face fields, of which
    !> PETSc's own matrices know nothing; otherwise leave it to make its own. Collective.
    subroutine give_matrix(self, snes, ierr)
        implicit none (type, external)
        class(type_petscfe_space), intent(in) :: self
        !> The solver, as its C handle; its DM must be this one.
        type(c_ptr), intent(in) :: snes
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        if (size(self%face_degrees) == 0) return
        ierr = ftcms_space_give_matrix(self%dm, snes)
    end subroutine give_matrix

    !> Make a solver of the DM eliminate the unknowns of each cell from its linear systems, which then solve for the
    !> others alone with the options of the solver's prefix and `condensed_`. Call after the solver took its options,
    !> and only where the cells meet through face fields alone: the solver stops with an error otherwise. Collective.
    subroutine condense(self, snes, ierr)
        implicit none (type, external)
        class(type_petscfe_space), intent(in) :: self
        !> The solver, as its C handle; its DM must be this one.
        type(c_ptr), intent(in) :: snes
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_space_condense(self%dm, snes)
    end subroutine condense

    ! ---- Getter ----

    !> The degree of the largest polynomials of an element, which its quadrature has to follow.
    pure function get_polynomial_degree(self) result(degree)
        implicit none (type, external)
        class(type_element_description), intent(in) :: self
        integer(int32) :: degree

        degree = self%degree
        if (self%trimmed) degree = degree + 1
    end function get_polynomial_degree

    !> Whether the mesh holds quadrilaterals, on any rank.
    function has_tensor_cells(self) result(found)
        implicit none (type, external)
        class(type_petscfe_space), intent(in) :: self
        logical :: found

        integer(int32) :: s

        found = .false.
        do s = 1, self%num_shapes
            found = found .or. ftcms_space_is_tensor(self%shapes(s)) /= 0
        end do
    end function has_tensor_cells

    !> Whether every cell is a triangle or a parallelogram, on every rank. Collective.
    function is_affine(self) result(affine)
        implicit none (type, external)
        class(type_petscfe_space), intent(in) :: self
        logical :: affine

        integer(c_int) :: mark, ierr

        mark = 0
        ierr = ftcms_space_is_affine(self%dm, mark)
        if (ierr /= 0) error stop "PETSc could not tell whether the cells of the mesh are affine"
        affine = mark == 1
    end function is_affine

    !> The constrained unknowns of every field on this rank, field after field, after
    !> `build_section`. Costs \(O(N)\) in the points.
    !>
    !> An unknown of condition `numbers(k)` takes `weights(k)` times the condition's
    !> value: a point value, or the outward normal component of a flux.
    subroutine get_constrained(self, dofs, numbers, weights, ierr)
        implicit none (type, external)
        class(type_petscfe_space), intent(in) :: self
        !> Positions in a local vector, from one; must be unallocated.
        integer(int32), allocatable, intent(inout) :: dofs(:)
        !> The condition of each unknown; must be unallocated.
        integer(int32), allocatable, intent(inout) :: numbers(:)
        !> What each unknown is for a unit value of its condition; must be unallocated.
        real(real64), allocatable, intent(inout) :: weights(:)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        integer(c_int), allocatable :: positions(:), conditions(:)
        integer(c_int) :: counts(size(self%fields)), none(1), field, first
        real(c_double) :: nothing(1)

        counts = 0
        do field = 1, size(self%fields, kind=c_int)
            ierr = ftcms_space_constrained(self%dm, field - 1_c_int, counts(field), none, none, nothing)
            if (ierr /= 0) return
        end do
        allocate (positions(sum(counts)), conditions(sum(counts)), weights(sum(counts)))
        first = 1
        do field = 1, size(self%fields, kind=c_int)
            if (counts(field) == 0) cycle
            ierr = ftcms_space_constrained(self%dm, field - 1_c_int, counts(field), positions(first:), conditions(first:), &
                                           weights(first:))
            if (ierr /= 0) return
            first = first + counts(field)
        end do
        allocate (dofs, source=int(positions, int32))
        allocate (numbers, source=int(conditions, int32))
    end subroutine get_constrained

    !> The weights of the quadrature at the nodes of a field on cells of one shape:
    !> \(\int_{\hat K}\hat\phi_i\) on the reference cell, in closure order.
    subroutine get_node_weights(self, shape, field, weights, ierr)
        implicit none (type, external)
        class(type_petscfe_space), intent(in) :: self
        !> Polytope number of the shape.
        integer(c_int), intent(in) :: shape
        !> Number of the field, from zero.
        integer(int32), intent(in) :: field
        !> One per basis function of the field.
        real(real64), intent(inout) :: weights(:)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_space_node_weights(self%dm, shape, int(field, c_int), size(weights, kind=c_int), weights)
    end subroutine get_node_weights

end module core_interop_petscfe_space
