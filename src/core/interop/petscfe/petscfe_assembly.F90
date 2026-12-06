!> Fortran access to the per-cell PETSc calls of a cell-major volume assembly.
!>
!> Every handle is the C handle PETSc passes to a DMSNES local callback. Arrays
!> are column-major mirrors of the shim's point-major C layouts, so `(c, k, q)`
!> here is `[q][k][c]` there.
module core_interop_petscfe_assembly
    use, intrinsic :: iso_c_binding, only: c_char, c_int, c_double, c_f_pointer, c_loc, c_null_char, c_null_ptr, c_ptr
    use :: core_allocate, only: allocate_array
    implicit none (type, external)
    private

    public :: type_petscfe_assembly
    public :: PETSCFE_ASSEMBLY

    !> How many cell shapes one DM may have elements for.
    integer(c_int), parameter :: MAX_SHAPES = 8_c_int

    interface
        function ftcms_assembly_shapes(dm, count, shapes) bind(c, name="ftcms_assembly_shapes") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), intent(inout) :: count
            integer(c_int), intent(inout) :: shapes(*)
            integer(c_int) :: ierr
        end function ftcms_assembly_shapes

        function ftcms_assembly_cell_shapes(dm, num_cells, cells, shapes) &
            bind(c, name="ftcms_assembly_cell_shapes") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: num_cells
            integer(c_int), intent(in) :: cells(*)
            integer(c_int), intent(inout) :: shapes(*)
            integer(c_int) :: ierr
        end function ftcms_assembly_cell_shapes

        function ftcms_assembly_sizes(dm, shape, dim, num_points, num_dofs, num_components, max_components) &
            bind(c, name="ftcms_assembly_sizes") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: shape
            integer(c_int), intent(inout) :: dim
            integer(c_int), intent(inout) :: num_points
            integer(c_int), intent(inout) :: num_dofs
            integer(c_int), intent(inout) :: num_components
            integer(c_int), intent(inout) :: max_components
            integer(c_int) :: ierr
        end function ftcms_assembly_sizes

        function ftcms_assembly_dofs(dm, shape, num_dofs, dof_offset, dof_components) &
            bind(c, name="ftcms_assembly_dofs") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: shape
            integer(c_int), value :: num_dofs
            integer(c_int), intent(inout) :: dof_offset(*)
            integer(c_int), intent(inout) :: dof_components(*)
            integer(c_int) :: ierr
        end function ftcms_assembly_dofs

        function ftcms_assembly_cells(dm, c_start, c_end) bind(c, name="ftcms_assembly_cells") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), intent(inout) :: c_start
            integer(c_int), intent(inout) :: c_end
            integer(c_int) :: ierr
        end function ftcms_assembly_cells

        function ftcms_assembly_owned(dm, num_points, points, owned) bind(c, name="ftcms_assembly_owned") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: num_points
            integer(c_int), intent(in) :: points(*)
            integer(c_int), intent(inout) :: owned(*)
            integer(c_int) :: ierr
        end function ftcms_assembly_owned

        function ftcms_assembly_interior_faces(dm, count, faces, cells, assembled) &
            bind(c, name="ftcms_assembly_interior_faces") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), intent(inout) :: count
            integer(c_int), intent(inout) :: faces(*)
            integer(c_int), intent(inout) :: cells(*)
            integer(c_int), intent(inout) :: assembled(*)
            integer(c_int) :: ierr
        end function ftcms_assembly_interior_faces

        function ftcms_assembly_trace_basis(dm, cell, num_points, coordinates, num_dofs, max_components, values, gradients) &
            bind(c, name="ftcms_assembly_trace_basis") result(ierr)
            import :: c_double, c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: cell
            integer(c_int), value :: num_points
            real(c_double), intent(in) :: coordinates(*)
            integer(c_int), value :: num_dofs
            integer(c_int), value :: max_components
            real(c_double), intent(inout) :: values(*)
            real(c_double), intent(inout) :: gradients(*)
            integer(c_int) :: ierr
        end function ftcms_assembly_trace_basis

        function ftcms_assembly_face_geometry(dm, face, num_cells, cells, centers, extent) &
            bind(c, name="ftcms_assembly_face_geometry") result(ierr)
            import :: c_double, c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: face
            integer(c_int), value :: num_cells
            integer(c_int), intent(in) :: cells(*)
            real(c_double), intent(inout) :: centers(*)
            real(c_double), intent(inout) :: extent
            integer(c_int) :: ierr
        end function ftcms_assembly_face_geometry

        function ftcms_point_geometry(dm, point, measure, centroid, normal) bind(c, name="ftcms_point_geometry") result(ierr)
            import :: c_double, c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: point
            real(c_double), intent(inout) :: measure
            real(c_double), intent(inout) :: centroid(*)
            real(c_double), intent(inout) :: normal(*)
            integer(c_int) :: ierr
        end function ftcms_point_geometry

        function ftcms_assembly_closure_map(dm, num_cells, cells, num_dofs, dofs, signs, rows) &
            bind(c, name="ftcms_assembly_closure_map") result(ierr)
            import :: c_double, c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: num_cells
            integer(c_int), intent(in) :: cells(*)
            integer(c_int), value :: num_dofs
            integer(c_int), intent(inout) :: dofs(*)
            real(c_double), intent(inout) :: signs(*)
            type(c_ptr), value :: rows
            integer(c_int) :: ierr
        end function ftcms_assembly_closure_map

        function ftcms_assembly_open_read(vector, size, array) bind(c, name="ftcms_assembly_open_read") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: vector
            integer(c_int), intent(inout) :: size
            type(c_ptr), intent(inout) :: array
            integer(c_int) :: ierr
        end function ftcms_assembly_open_read

        function ftcms_assembly_close_read(vector, array) bind(c, name="ftcms_assembly_close_read") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: vector
            type(c_ptr), intent(inout) :: array
            integer(c_int) :: ierr
        end function ftcms_assembly_close_read

        function ftcms_assembly_open(vector, size, array) bind(c, name="ftcms_assembly_open") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: vector
            integer(c_int), intent(inout) :: size
            type(c_ptr), intent(inout) :: array
            integer(c_int) :: ierr
        end function ftcms_assembly_open

        function ftcms_assembly_close(vector, array) bind(c, name="ftcms_assembly_close") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: vector
            type(c_ptr), intent(inout) :: array
            integer(c_int) :: ierr
        end function ftcms_assembly_close

        function ftcms_assembly_cell_basis(dm, cell, num_points, num_dofs, max_components, coordinates, measure, &
                                           values, gradients) bind(c, name="ftcms_assembly_cell_basis") result(ierr)
            import :: c_int, c_double, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: cell
            integer(c_int), value :: num_points
            integer(c_int), value :: num_dofs
            integer(c_int), value :: max_components
            real(c_double), intent(inout) :: coordinates(*)
            real(c_double), intent(inout) :: measure(*)
            real(c_double), intent(inout) :: values(*)
            real(c_double), intent(inout) :: gradients(*)
            integer(c_int) :: ierr
        end function ftcms_assembly_cell_basis

        function ftcms_assembly_add_matrix(matrix, num_dofs, rows, element) &
            bind(c, name="ftcms_assembly_add_matrix") result(ierr)
            import :: c_int, c_double, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: matrix
            integer(c_int), value :: num_dofs
            integer(c_int), intent(in) :: rows(*)
            real(c_double), intent(in) :: element(*)
            integer(c_int) :: ierr
        end function ftcms_assembly_add_matrix

        function ftcms_assembly_finish_matrix(matrix) bind(c, name="ftcms_assembly_finish_matrix") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: matrix
            integer(c_int) :: ierr
        end function ftcms_assembly_finish_matrix
        function ftcms_assembly_face_sizes(dm, shape, num_points) bind(c, name="ftcms_assembly_face_sizes") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: shape
            integer(c_int), intent(inout) :: num_points
            integer(c_int) :: ierr
        end function ftcms_assembly_face_sizes

        function ftcms_assembly_label_faces(dm, label_name, value, count, faces, cells) &
            bind(c, name="ftcms_assembly_label_faces") result(ierr)
            import :: c_char, c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            character(kind=c_char), intent(in) :: label_name(*)
            integer(c_int), value :: value
            integer(c_int), intent(inout) :: count
            integer(c_int), intent(inout) :: faces(*)
            integer(c_int), intent(inout) :: cells(*)
            integer(c_int) :: ierr
        end function ftcms_assembly_label_faces

        function ftcms_assembly_face_basis(dm, face, cell, num_points, num_dofs, max_components, coordinates, normal, &
                                           measure, values, gradients) bind(c, name="ftcms_assembly_face_basis") result(ierr)
            import :: c_double, c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: face
            integer(c_int), value :: cell
            integer(c_int), value :: num_points
            integer(c_int), value :: num_dofs
            integer(c_int), value :: max_components
            real(c_double), intent(inout) :: coordinates(*)
            real(c_double), intent(inout) :: normal(*)
            real(c_double), intent(inout) :: measure(*)
            real(c_double), intent(inout) :: values(*)
            real(c_double), intent(inout) :: gradients(*)
            integer(c_int) :: ierr
        end function ftcms_assembly_face_basis

        function ftcms_assembly_face_fields(dm, first, count) bind(c, name="ftcms_assembly_face_fields") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), intent(inout) :: first
            integer(c_int), intent(inout) :: count
            integer(c_int) :: ierr
        end function ftcms_assembly_face_fields

        function ftcms_assembly_face_unknowns(dm, face, field, count, positions, rows, num_corners, corners) &
            bind(c, name="ftcms_assembly_face_unknowns") result(ierr)
            import :: c_double, c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: face
            integer(c_int), value :: field
            integer(c_int), intent(inout) :: count
            integer(c_int), intent(inout) :: positions(*)
            integer(c_int), intent(inout) :: rows(*)
            integer(c_int), intent(inout) :: num_corners
            real(c_double), intent(inout) :: corners(*)
            integer(c_int) :: ierr
        end function ftcms_assembly_face_unknowns

        function ftcms_assembly_vertices(shape, count) bind(c, name="ftcms_assembly_vertices") result(ierr)
            import :: c_int
            implicit none (type, external)
            integer(c_int), value :: shape
            integer(c_int), intent(inout) :: count
            integer(c_int) :: ierr
        end function ftcms_assembly_vertices
    end interface

    !> The per-cell PETSc calls of a volume assembly. Stateless: use `PETSCFE_ASSEMBLY`.
    type :: type_petscfe_assembly
    contains
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: add_matrix => add_cell_matrix
        procedure, public, pass(self) :: finish_matrix
        procedure, public, pass(self) :: open_read => open_vector_read
        procedure, public, pass(self) :: close_read => close_vector_read
        procedure, public, pass(self) :: open => open_vector
        procedure, public, pass(self) :: close => close_vector
        ! ---- Getter ----
        procedure, public, pass(self) :: get_shapes
        procedure, public, pass(self) :: get_cell_shapes
        procedure, public, pass(self) :: get_sizes
        procedure, public, pass(self) :: get_dofs
        procedure, public, pass(self) :: get_cells
        procedure, public, pass(self) :: get_closure_map
        procedure, public, pass(self) :: get_basis => get_cell_basis
        procedure, public, pass(self) :: get_face_sizes
        procedure, public, pass(self) :: get_vertices
        procedure, public, pass(self) :: get_label_faces
        procedure, public, pass(self) :: get_face_basis
        procedure, public, pass(self) :: get_owned
        procedure, public, pass(self) :: get_interior_faces
        procedure, public, pass(self) :: get_trace_basis
        procedure, public, pass(self) :: get_face_geometry
        procedure, public, pass(self) :: get_point_geometry
        procedure, public, pass(self) :: get_face_fields
        procedure, public, pass(self) :: get_face_unknowns
    end type type_petscfe_assembly

    !> The one instance the calls are made through.
    type(type_petscfe_assembly), parameter :: PETSCFE_ASSEMBLY = type_petscfe_assembly()

contains

    ! ---- Algorithm / Operation ----

    !> Add a row-major element matrix to the given rows of a matrix. Costs \(O(N_{dof}^2)\).
    subroutine add_cell_matrix(self, matrix, rows, element, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> Matrix the element is added to; unassembled afterwards.
        type(c_ptr), intent(in) :: matrix
        !> Row of each closure dof; a negative one is skipped.
        integer(c_int), intent(in), contiguous :: rows(:)
        !> Element matrix, row k and column l at (k - 1) N + l for closure size N.
        real(c_double), intent(in), contiguous :: element(:)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_assembly_add_matrix(matrix, size(rows, kind=c_int), rows, element)
    end subroutine add_cell_matrix

    !> Open a local vector for reading, until `close_read`.
    subroutine open_vector_read(self, vector, handle, values, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The vector, as its C handle.
        type(c_ptr), intent(in) :: vector
        !> What `close_read` needs.
        type(c_ptr), intent(inout) :: handle
        !> The entries.
        real(c_double), pointer, contiguous, intent(inout) :: values(:)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        integer(c_int) :: n

        n = 0
        handle = c_null_ptr
        nullify (values)
        ierr = ftcms_assembly_open_read(vector, n, handle)
        if (ierr == 0) call c_f_pointer(handle, values, [n])
    end subroutine open_vector_read

    !> Close a vector `open_read` opened.
    subroutine close_vector_read(self, vector, handle, values, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        type(c_ptr), intent(in) :: vector
        type(c_ptr), intent(inout) :: handle
        real(c_double), pointer, contiguous, intent(inout) :: values(:)
        integer(c_int), intent(inout) :: ierr

        nullify (values)
        ierr = ftcms_assembly_close_read(vector, handle)
    end subroutine close_vector_read

    !> Open a local vector for adding, until `close`.
    subroutine open_vector(self, vector, handle, values, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The vector, as its C handle.
        type(c_ptr), intent(in) :: vector
        !> What `close` needs.
        type(c_ptr), intent(inout) :: handle
        !> The entries.
        real(c_double), pointer, contiguous, intent(inout) :: values(:)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        integer(c_int) :: n

        n = 0
        handle = c_null_ptr
        nullify (values)
        ierr = ftcms_assembly_open(vector, n, handle)
        if (ierr == 0) call c_f_pointer(handle, values, [n])
    end subroutine open_vector

    !> Close a vector `open` opened.
    subroutine close_vector(self, vector, handle, values, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        type(c_ptr), intent(in) :: vector
        type(c_ptr), intent(inout) :: handle
        real(c_double), pointer, contiguous, intent(inout) :: values(:)
        integer(c_int), intent(inout) :: ierr

        nullify (values)
        ierr = ftcms_assembly_close(vector, handle)
    end subroutine close_vector

    !> Finish the assembly of a matrix element matrices were added to.
    subroutine finish_matrix(self, matrix, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The matrix, as its C handle.
        type(c_ptr), intent(in) :: matrix
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_assembly_finish_matrix(matrix)
    end subroutine finish_matrix

    ! ---- Getter ----

    !> The cell shapes the DM has elements for, one block of an assembly each. Costs \(O(1)\).
    subroutine get_shapes(self, dm, shapes, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> Polytope numbers of the shapes; reallocated.
        integer(c_int), allocatable, intent(inout) :: shapes(:)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        integer(c_int) :: found(MAX_SHAPES), count

        count = MAX_SHAPES
        found = 0
        ierr = ftcms_assembly_shapes(dm, count, found)
        if (ierr /= 0) return
        call allocate_array(shapes, found(1:count))
    end subroutine get_shapes

    !> The shape of every given cell. Costs \(O(N)\).
    subroutine get_cell_shapes(self, dm, cells, shapes, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> PETSc point numbers of the cells.
        integer(c_int), intent(in), contiguous :: cells(:)
        !> Polytope number of each, same size.
        integer(c_int), intent(inout), contiguous :: shapes(:)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_assembly_cell_shapes(dm, size(cells, kind=c_int), cells, shapes)
    end subroutine get_cell_shapes

    !> The sizes of the assembly on cells of one shape.
    !>
    !> Fails with a PETSc error when a field is not a PetscFE, holds another
    !> quadrature than field 0, or has more than three components.
    subroutine get_sizes(self, dm, shape, dim, num_points, num_dofs, num_components, max_components, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> Polytope number of the shape.
        integer(c_int), intent(in) :: shape
        !> Cell dimension.
        integer(c_int), intent(inout) :: dim
        !> Quadrature points per cell.
        integer(c_int), intent(inout) :: num_points
        !> Closure dofs of a cell, every field together.
        integer(c_int), intent(inout) :: num_dofs
        !> Components at a point, every field together.
        integer(c_int), intent(inout) :: num_components
        !> Components of the field with the most.
        integer(c_int), intent(inout) :: max_components
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_assembly_sizes(dm, shape, dim, num_points, num_dofs, num_components, max_components)
    end subroutine get_sizes

    !> For every closure dof, the components before its field and the field's components.
    subroutine get_dofs(self, dm, shape, dof_offset, dof_components, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> Polytope number of the shape.
        integer(c_int), intent(in) :: shape
        !> Components before the dof's field, size of the closure.
        integer(c_int), intent(inout) :: dof_offset(:)
        !> Components of the dof's field, size of the closure.
        integer(c_int), intent(inout) :: dof_components(:)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_assembly_dofs(dm, shape, size(dof_offset, kind=c_int), dof_offset, dof_components)
    end subroutine get_dofs

    !> The local cells, c_start to c_end - 1.
    subroutine get_cells(self, dm, c_start, c_end, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> First local cell.
        integer(c_int), intent(inout) :: c_start
        !> One past the last local cell.
        integer(c_int), intent(inout) :: c_end
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_assembly_cells(dm, c_start, c_end)
    end subroutine get_cells

    !> Where every closure dof of some cells is kept. Costs \(O(N_{dof})\) per cell.
    !>
    !> Fails with a PETSc error when a closure is not a signed permutation of the
    !> vector, as that of a field with rotated facet dofs is not.
    subroutine get_closure_map(self, dm, cells, dofs, signs, ierr, rows)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> PETSc point numbers of the cells.
        integer(c_int), intent(in), contiguous :: cells(:)
        !> Position in a local vector, from one, shape (num_dofs, num_cells).
        integer(c_int), intent(inout), contiguous :: dofs(:, :)
        !> Orientation factor, one or minus one, shape (num_dofs, num_cells).
        real(c_double), intent(inout), contiguous :: signs(:, :)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr
        !> Row of a matrix from DMCreateMatrix, negative where constrained, shape (num_dofs, num_cells).
        integer(c_int), intent(inout), contiguous, target, optional :: rows(:, :)

        type(c_ptr) :: row_handle

        row_handle = c_null_ptr
        if (present(rows)) then
            if (size(rows) > 0) row_handle = c_loc(rows)
        end if
        ierr = ftcms_assembly_closure_map(dm, size(cells, kind=c_int), cells, size(dofs, 1, kind=c_int), dofs, signs, row_handle)
    end subroutine get_closure_map

    !> The physical basis of every closure dof at every quadrature point of one cell,
    !> and at its vertices after them when the arrays have room for them too.
    !>
    !> Values and gradients are PETSc's push-forward of the reference basis: the
    !> identity and \(J^{-T}\) for an H1 field, the contravariant Piola map for
    !> an H(div) field. A vertex weighs an equal share of the reference cell times
    !> \(\det J\) there. Costs \(O(N_q N_{dof} n_c d^2)\).
    subroutine get_cell_basis(self, dm, cell, coordinates, measure, values, gradients, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> PETSc point number of the cell.
        integer(c_int), intent(in) :: cell
        !> Physical coordinates of the points, shape (dim, num_points).
        real(c_double), intent(inout) :: coordinates(:, :)
        !> Quadrature weight times \(\det J\), size num_points.
        real(c_double), intent(inout) :: measure(:)
        !> Basis values at (c, k, q), shape (max_components, num_dofs, num_points).
        real(c_double), intent(inout) :: values(:, :, :)
        !> Basis gradients \(\partial\phi/\partial x_d\) at (d, c, k, q).
        real(c_double), intent(inout) :: gradients(:, :, :, :)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_assembly_cell_basis(dm, cell, size(values, 3, kind=c_int), size(values, 2, kind=c_int), &
                                         size(values, 1, kind=c_int), coordinates, measure, values, gradients)
    end subroutine get_cell_basis

    !> Points of the face quadrature of cells of one shape. Costs \(O(1)\).
    subroutine get_face_sizes(self, dm, shape, num_points, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> Polytope number of the shape.
        integer(c_int), intent(in) :: shape
        !> Quadrature points per face.
        integer(c_int), intent(inout) :: num_points
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_assembly_face_sizes(dm, shape, num_points)
    end subroutine get_face_sizes

    !> Vertices of a cell of one shape: the points of its vertex quadrature,
    !> which `get_basis` appends to its quadrature points when they are counted.
    subroutine get_vertices(self, shape, count, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> Polytope number of the shape.
        integer(c_int), intent(in) :: shape
        integer(c_int), intent(inout) :: count
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_assembly_vertices(shape, count)
    end subroutine get_vertices

    !> The faces of one label value and the cell each is integrated from.
    !>
    !> A face is a point of height one and its cell is the first of its
    !> support, as in PETSc's boundary integration. Costs \(O(N_F)\) for the
    !> \(N_F\) points of the stratum.
    subroutine get_label_faces(self, dm, label_name, value, faces, cells, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> Name of the label.
        character(len=*), intent(in) :: label_name
        !> Label value of the faces.
        integer(c_int), intent(in) :: value
        !> PETSc point numbers of the faces; reallocated.
        integer(c_int), allocatable, intent(inout) :: faces(:)
        !> PETSc point number of each face's cell; reallocated.
        integer(c_int), allocatable, intent(inout) :: cells(:)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        character(kind=c_char, len=len_trim(label_name) + 1) :: name
        integer(c_int) :: count, none(1)

        name = trim(label_name)//c_null_char
        count = 0
        ierr = ftcms_assembly_label_faces(dm, name, value, count, none, none)
        if (ierr /= 0) return
        if (allocated(faces)) deallocate (faces)
        if (allocated(cells)) deallocate (cells)
        allocate (faces(count), cells(count))
        if (count > 0) ierr = ftcms_assembly_label_faces(dm, name, value, count, faces, cells)
    end subroutine get_label_faces

    !> The physical basis of a cell's closure at the face points of one of its faces.
    !>
    !> Costs \(O(N_q N_{dof} n_c d)\).
    subroutine get_face_basis(self, dm, face, cell, coordinates, normals, measure, values, gradients, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> PETSc point number of the face.
        integer(c_int), intent(in) :: face
        !> PETSc point number of the cell it is integrated from.
        integer(c_int), intent(in) :: cell
        !> Physical coordinates of the face points, shape (dim, num_points).
        real(c_double), intent(inout) :: coordinates(:, :)
        !> Unit normals pointing out of the cell, shape (dim, num_points).
        real(c_double), intent(inout) :: normals(:, :)
        !> Face quadrature weight times the face's area element, size num_points.
        real(c_double), intent(inout) :: measure(:)
        !> Basis values at (c, k, q), shape (max_components, num_dofs, num_points).
        real(c_double), intent(inout) :: values(:, :, :)
        !> Basis gradients \(\partial\phi/\partial x_d\) at (d, c, k, q).
        real(c_double), intent(inout) :: gradients(:, :, :, :)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_assembly_face_basis(dm, face, cell, size(values, 3, kind=c_int), size(values, 2, kind=c_int), &
                                         size(values, 1, kind=c_int), coordinates, normals, measure, values, gradients)
    end subroutine get_face_basis

    !> Which of some points this rank owns. Costs \(O(N\log N_{leaf})\).
    subroutine get_owned(self, dm, points, owned, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> PETSc point numbers.
        integer(c_int), intent(in), contiguous :: points(:)
        !> Whether no other rank owns the point; reallocated.
        logical, allocatable, intent(inout) :: owned(:)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        integer(c_int) :: marks(size(points))

        ierr = ftcms_assembly_owned(dm, size(points, kind=c_int), points, marks)
        call allocate_array(owned, marks /= 0_c_int)
    end subroutine get_owned

    !> The faces between two cells of which this rank owns at least one. Costs \(O(N_F)\).
    subroutine get_interior_faces(self, dm, faces, cells, assembled, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> PETSc point numbers of the faces; reallocated.
        integer(c_int), allocatable, intent(inout) :: faces(:)
        !> PETSc point numbers of the cells of each face at (side, face); reallocated.
        integer(c_int), allocatable, intent(inout) :: cells(:, :)
        !> Whether the face is this rank's to assemble; reallocated.
        logical, allocatable, intent(inout) :: assembled(:)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        integer(c_int), allocatable :: marks(:)
        integer(c_int) :: count, none(1), no_cells(2)

        count = 0
        ierr = ftcms_assembly_interior_faces(dm, count, none, no_cells, none)
        if (ierr /= 0) return
        if (allocated(faces)) deallocate (faces)
        if (allocated(cells)) deallocate (cells)
        allocate (faces(count), cells(2, count), marks(count))
        if (count > 0) ierr = ftcms_assembly_interior_faces(dm, count, faces, cells, marks)
        call allocate_array(assembled, marks /= 0_c_int)
    end subroutine get_interior_faces

    !> The physical basis of a cell's closure at physical points of one of its faces.
    !>
    !> Costs \(O(N_q N_{dof} n_c d)\), and the inversion of the cell's map at every point.
    subroutine get_trace_basis(self, dm, cell, coordinates, values, gradients, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> PETSc point number of the cell.
        integer(c_int), intent(in) :: cell
        !> Physical coordinates of the points, shape (dim, num_points).
        real(c_double), intent(in) :: coordinates(:, :)
        !> Basis values at (c, k, q), shape (max_components, num_dofs, num_points).
        real(c_double), intent(inout) :: values(:, :, :)
        !> Basis gradients \(\partial\phi/\partial x_d\) at (d, c, k, q).
        real(c_double), intent(inout) :: gradients(:, :, :, :)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_assembly_trace_basis(dm, cell, size(values, 3, kind=c_int), coordinates, size(values, 2, kind=c_int), &
                                          size(values, 1, kind=c_int), values, gradients)
    end subroutine get_trace_basis

    !> The centroids of a face's cells, and the mean of their measures per measure of the face.
    subroutine get_face_geometry(self, dm, face, cells, centers, extent, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> PETSc point number of the face.
        integer(c_int), intent(in) :: face
        !> PETSc point numbers of its cells.
        integer(c_int), intent(in), contiguous :: cells(:)
        !> Centroids at (d, side).
        real(c_double), intent(inout) :: centers(:, :)
        real(c_double), intent(inout) :: extent
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_assembly_face_geometry(dm, face, size(cells, kind=c_int), cells, centers, extent)
    end subroutine get_face_geometry

    !> The measure and the centroid of a cell or a face, and a unit normal of a face, its cells curved or not.
    subroutine get_point_geometry(self, dm, point, measure, centroid, normal, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> PETSc point number of the cell or the face.
        integer(c_int), intent(in) :: point
        real(c_double), intent(inout) :: measure
        !> One entry per coordinate of the mesh, at least.
        real(c_double), intent(inout) :: centroid(:)
        !> Out of the first cell of a face's support; unset for a cell.
        real(c_double), intent(inout) :: normal(:)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_point_geometry(dm, point, measure, centroid, normal)
    end subroutine get_point_geometry

    !> The number of the first field of unknowns on faces alone, and how many there are.
    subroutine get_face_fields(self, dm, first, count, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> Zero-based number of the first face field: the number of fields of elements.
        integer(c_int), intent(inout) :: first
        integer(c_int), intent(inout) :: count
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_assembly_face_fields(dm, first, count)
    end subroutine get_face_fields

    !> The unknowns of one face field on one face, values at points spaced evenly
    !> on it, and its corners.
    subroutine get_face_unknowns(self, dm, face, field, count, positions, rows, num_corners, corners, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> PETSc point number of the face.
        integer(c_int), intent(in) :: face
        !> Zero-based field number.
        integer(c_int), intent(in) :: field
        !> How many unknowns the field has there, zero for none.
        integer(c_int), intent(inout) :: count
        !> Positions in a local vector, from one, and matrix rows; as long as the most a face may have.
        integer(c_int), intent(inout), contiguous :: positions(:), rows(:)
        !> The vertices of the face's closure, one to four, at (d, corner); room for four.
        integer(c_int), intent(inout) :: num_corners
        real(c_double), intent(inout) :: corners(:, :)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        count = size(positions, kind=c_int)
        ierr = ftcms_assembly_face_unknowns(dm, face, field, count, positions, rows, num_corners, corners)
    end subroutine get_face_unknowns

end module core_interop_petscfe_assembly
