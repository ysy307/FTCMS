!> Fortran access to the per-cell PETSc calls of a cell-major volume assembly.
!>
!> Every handle is the C handle PETSc passes to a DMSNES local callback. Arrays
!> are column-major mirrors of the shim's point-major C layouts, so `(c, k, q)`
!> here is `[q][k][c]` there.
module core_interop_petscfe_assembly
    use, intrinsic :: iso_c_binding, only: c_char, c_int, c_double, c_ptr, c_null_char
    implicit none (type, external)
    private

    public :: type_petscfe_assembly
    public :: PETSCFE_ASSEMBLY

    interface
        function ftcms_assembly_sizes(dm, dim, num_points, num_dofs, num_components, max_components) &
            bind(c, name="ftcms_assembly_sizes") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), intent(inout) :: dim
            integer(c_int), intent(inout) :: num_points
            integer(c_int), intent(inout) :: num_dofs
            integer(c_int), intent(inout) :: num_components
            integer(c_int), intent(inout) :: max_components
            integer(c_int) :: ierr
        end function ftcms_assembly_sizes

        function ftcms_assembly_dofs(dm, num_dofs, dof_offset, dof_components) &
            bind(c, name="ftcms_assembly_dofs") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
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

        function ftcms_assembly_cell_closure(dm, local_x, cell, num_dofs, coefficients) &
            bind(c, name="ftcms_assembly_cell_closure") result(ierr)
            import :: c_int, c_double, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            type(c_ptr), value :: local_x
            integer(c_int), value :: cell
            integer(c_int), value :: num_dofs
            real(c_double), intent(inout) :: coefficients(*)
            integer(c_int) :: ierr
        end function ftcms_assembly_cell_closure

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

        function ftcms_assembly_add_vector(dm, local_f, cell, element) &
            bind(c, name="ftcms_assembly_add_vector") result(ierr)
            import :: c_int, c_double, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            type(c_ptr), value :: local_f
            integer(c_int), value :: cell
            real(c_double), intent(in) :: element(*)
            integer(c_int) :: ierr
        end function ftcms_assembly_add_vector

        function ftcms_assembly_add_matrix(dm, matrix, cell, element) &
            bind(c, name="ftcms_assembly_add_matrix") result(ierr)
            import :: c_int, c_double, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            type(c_ptr), value :: matrix
            integer(c_int), value :: cell
            real(c_double), intent(in) :: element(*)
            integer(c_int) :: ierr
        end function ftcms_assembly_add_matrix

        function ftcms_assembly_finish_matrix(matrix) bind(c, name="ftcms_assembly_finish_matrix") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: matrix
            integer(c_int) :: ierr
        end function ftcms_assembly_finish_matrix
        function ftcms_assembly_face_sizes(dm, num_points) bind(c, name="ftcms_assembly_face_sizes") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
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
    end interface

    !> The per-cell PETSc calls of a volume assembly. Stateless: use `PETSCFE_ASSEMBLY`.
    type :: type_petscfe_assembly
    contains
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: add_vector => add_cell_vector
        procedure, public, pass(self) :: add_matrix => add_cell_matrix
        procedure, public, pass(self) :: finish_matrix
        ! ---- Getter ----
        procedure, public, pass(self) :: get_sizes
        procedure, public, pass(self) :: get_dofs
        procedure, public, pass(self) :: get_cells
        procedure, public, pass(self) :: get_closure => get_cell_closure
        procedure, public, pass(self) :: get_basis => get_cell_basis
        procedure, public, pass(self) :: get_face_sizes
        procedure, public, pass(self) :: get_label_faces
        procedure, public, pass(self) :: get_face_basis
    end type type_petscfe_assembly

    !> The one instance the calls are made through.
    type(type_petscfe_assembly), parameter :: PETSCFE_ASSEMBLY = type_petscfe_assembly()

contains

    ! ---- Algorithm / Operation ----

    !> Add an element vector to a local vector, constrained dofs included. Costs \(O(N_{dof})\).
    subroutine add_cell_vector(self, dm, local_f, cell, element, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> Local vector the element is added to.
        type(c_ptr), intent(in) :: local_f
        !> PETSc point number of the cell.
        integer(c_int), intent(in) :: cell
        !> Element vector in closure order, size of the closure.
        real(c_double), intent(in) :: element(:)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_assembly_add_vector(dm, local_f, cell, element)
    end subroutine add_cell_vector

    !> Add a row-major element matrix to a matrix from DMCreateMatrix. Costs \(O(N_{dof}^2)\).
    subroutine add_cell_matrix(self, dm, matrix, cell, element, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> Matrix the element is added to; unassembled afterwards.
        type(c_ptr), intent(in) :: matrix
        !> PETSc point number of the cell.
        integer(c_int), intent(in) :: cell
        !> Element matrix, row k and column l at (k - 1) N + l for closure size N.
        real(c_double), intent(in) :: element(:)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_assembly_add_matrix(dm, matrix, cell, element)
    end subroutine add_cell_matrix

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

    !> The sizes of the assembly of a DM's DS.
    !>
    !> Fails with a PETSc error when a field is not a PetscFE, holds another
    !> quadrature than field 0, or has more than three components.
    subroutine get_sizes(self, dm, dim, num_points, num_dofs, num_components, max_components, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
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

        ierr = ftcms_assembly_sizes(dm, dim, num_points, num_dofs, num_components, max_components)
    end subroutine get_sizes

    !> For every closure dof, the components before its field and the field's components.
    subroutine get_dofs(self, dm, dof_offset, dof_components, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> Components before the dof's field, size of the closure.
        integer(c_int), intent(inout) :: dof_offset(:)
        !> Components of the dof's field, size of the closure.
        integer(c_int), intent(inout) :: dof_components(:)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_assembly_dofs(dm, size(dof_offset, kind=c_int), dof_offset, dof_components)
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

    !> The closure of a local vector on one cell. Costs \(O(N_{dof})\).
    subroutine get_cell_closure(self, dm, local_x, cell, coefficients, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> Local vector.
        type(c_ptr), intent(in) :: local_x
        !> PETSc point number of the cell.
        integer(c_int), intent(in) :: cell
        !> Closure values; its size must be the closure's.
        real(c_double), intent(inout) :: coefficients(:)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_assembly_cell_closure(dm, local_x, cell, size(coefficients, kind=c_int), coefficients)
    end subroutine get_cell_closure

    !> The physical basis of every closure dof at every quadrature point of one cell.
    !>
    !> Values and gradients are PETSc's push-forward of the reference basis: the
    !> identity and \(J^{-T}\) for an H1 field, the contravariant Piola map for
    !> an H(div) field. Costs \(O(N_q N_{dof} n_c d^2)\).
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

    !> Points of the face quadrature every field shares. Costs \(O(1)\).
    subroutine get_face_sizes(self, dm, num_points, ierr)
        implicit none (type, external)
        class(type_petscfe_assembly), intent(in) :: self
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> Quadrature points per face.
        integer(c_int), intent(inout) :: num_points
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_assembly_face_sizes(dm, num_points)
    end subroutine get_face_sizes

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
        allocate (faces(max(count, 1)), cells(max(count, 1)))
        if (count > 0) ierr = ftcms_assembly_label_faces(dm, name, value, count, faces, cells)
        faces = faces(1:count)
        cells = cells(1:count)
    end subroutine get_label_faces

    !> The physical basis of a cell's closure at the face points of one of its faces.
    !>
    !> Costs \(O(N_q N_{dof} n_c d)\).
    subroutine get_face_basis(self, dm, face, cell, coordinates, normal, measure, values, gradients, ierr)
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
        !> Unit normal pointing out of the cell, size dim.
        real(c_double), intent(inout) :: normal(:)
        !> Face quadrature weight times the face \(\det J\), size num_points.
        real(c_double), intent(inout) :: measure(:)
        !> Basis values at (c, k, q), shape (max_components, num_dofs, num_points).
        real(c_double), intent(inout) :: values(:, :, :)
        !> Basis gradients \(\partial\phi/\partial x_d\) at (d, c, k, q).
        real(c_double), intent(inout) :: gradients(:, :, :, :)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_assembly_face_basis(dm, face, cell, size(values, 3, kind=c_int), size(values, 2, kind=c_int), &
                                         size(values, 1, kind=c_int), coordinates, normal, measure, values, gradients)
    end subroutine get_face_basis

end module core_interop_petscfe_assembly
