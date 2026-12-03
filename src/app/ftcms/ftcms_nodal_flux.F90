#include <petsc/finclude/petscdmplex.h>
#include <petsc/finclude/petscsnes.h>

!> The mesh of a nodal water field, as the weak form integrates its Darcy term.
!>
!> The weak form is handed each cell once with its physical basis gradients, and
!> numbers no vertex itself: every (material, vertex) pair the local cells hold
!> is one node. A cell has as many nodes as it has vertices.
submodule(app_ftcms) ftcms_nodal_flux
    use :: petscdmplex, only: DMPlexGetConeSize, DMPlexGetDepthStratum
    use :: core_interop_petscfe_assembly, only: PETSCFE_ASSEMBLY
    use :: core_constants_sizes, only: MAX_CELL_NODES
    use :: core_validation_check_status, only: check_status
    implicit none (type, external)

contains

    module procedure install_nodal_flux
        PetscSection :: section
        PetscInt :: vertices(MAX_CELL_NODES)
        PetscInt :: cell, c_start, c_end, v_start, v_end
        PetscErrorCode :: ierr
        integer(int32), allocatable :: slots(:), nodes(:, :), counts(:), node_of(:, :)
        real(real64), allocatable :: measures(:), gradients(:, :, :)
        real(real64) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION)
        integer(int32) :: e, i, num_cells, count

        call DMGetLocalSection(self%dm, section, ierr)
        call check_status(ierr, "PETSc could not read the nodes of the mesh")
        call DMPlexGetHeightStratum(self%dm, 0, c_start, c_end, ierr)
        call check_status(ierr, "PETSc could not read the nodes of the mesh")
        call DMPlexGetDepthStratum(self%dm, 0, v_start, v_end, ierr)
        call check_status(ierr, "PETSc could not read the nodes of the mesh")
        num_cells = int(c_end - c_start, int32)
        allocate (slots(num_cells), counts(num_cells), nodes(MAX_CELL_NODES, num_cells))
        allocate (node_of(size(self%material_ids), v_start:v_end - 1), source=0_int32)
        count = 0
        do e = 1, num_cells
            cell = c_start + e - 1
            call cell_coefficients(self, cell, slots(e), inverse_mobility)
            call read_cell_vertices(self%dm, section, cell, counts(e), vertices)
            if (slots(e) < 1 .or. slots(e) > size(node_of, 1)) error stop "A cell names a material the closure lacks"
            do i = 1, counts(e)
                if (node_of(slots(e), vertices(i)) == 0) then
                    count = count + 1
                    node_of(slots(e), vertices(i)) = count
                end if
                nodes(i, e) = node_of(slots(e), vertices(i))
            end do
        end do
        call self%physics%install_nodal_flux(num_cells, count)
        do e = 1, num_cells
            cell = c_start + e - 1
            call cell_coefficients(self, cell, slots(e), inverse_mobility)
            call read_gradients(self, cell, counts(e), measures, gradients)
            call self%physics%integrate_nodal_cell(e, slots(e), nodes(:counts(e), e), inverse_mobility, measures, gradients)
        end do
    end procedure install_nodal_flux

    !> The measure and the basis gradients of one cell at every quadrature point.
    subroutine read_gradients(self, cell, num_nodes, measures, gradients)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        PetscInt, intent(in) :: cell
        integer(int32), intent(in) :: num_nodes
        !> \(w_q|\det J|\), and \(\partial\phi_i/\partial x_d\) at (d, i, q); reallocated.
        real(real64), allocatable, intent(inout) :: measures(:)
        real(real64), allocatable, intent(inout) :: gradients(:, :, :)

        type(c_ptr) :: dm
        integer(c_int) :: shapes(1), dim, num_points, num_dofs, num_components, max_components, cerr
        real(c_double), allocatable :: coordinates(:, :), values(:, :, :), every_gradient(:, :, :, :)
        integer(int32) :: i, q

        dm = transfer(self%dm%v, c_null_ptr)
        call PETSCFE_ASSEMBLY%get_cell_shapes(dm, [int(cell, c_int)], shapes, cerr)
        call check_status(cerr, "PETSc could not read the shape of a cell")
        call PETSCFE_ASSEMBLY%get_sizes(dm, shapes(1), dim, num_points, num_dofs, num_components, max_components, cerr)
        call check_status(cerr, "PETSc could not size the basis of a cell")
        if (allocated(measures)) deallocate (measures)
        if (allocated(gradients)) deallocate (gradients)
        allocate (measures(num_points), gradients(PLANE_DIMENSION, num_nodes, num_points))
        allocate (coordinates(dim, num_points), values(max_components, num_dofs, num_points))
        allocate (every_gradient(dim, max_components, num_dofs, num_points))
        call PETSCFE_ASSEMBLY%get_basis(dm, int(cell, c_int), coordinates, measures, values, every_gradient, cerr)
        call check_status(cerr, "PETSc could not evaluate the basis of a cell")
        ! The closure is field-major: the nodes of the first field come first.
        do q = 1, num_points
            do i = 1, num_nodes
                gradients(:, i, q) = every_gradient(:, 1, i, q)
            end do
        end do
    end subroutine read_gradients

    module procedure compute_nodal_cell_flux
        PetscSection :: section
        PetscErrorCode :: ierr
        PetscInt :: closure_size, c_start, c_end
        PetscScalar, pointer :: closure(:)
        real(real64) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION)
        real(real64), allocatable :: measures(:), gradients(:, :, :)
        integer(int32) :: slot

        nullify (closure)
        closure_size = 0
        call cell_coefficients(self, cell, slot, inverse_mobility)
        call DMPlexGetHeightStratum(self%dm, 0, c_start, c_end, ierr)
        if (ierr == 0) call DMGetLocalSection(self%dm, section, ierr)
        if (ierr == 0) call DMPlexVecGetClosure(self%dm, section, self%local_solution, cell, closure_size, closure, ierr)
        if (ierr /= 0) error stop "PETSc could not read the nodes of a cell"
        call read_gradients(self, cell, int(closure_size, int32)/2, measures, gradients)
        call self%physics%compute_nodal_cell_flux(int(cell - c_start, int32) + 1, closure(:closure_size), &
                                                  inverse_mobility, measures, gradients, flux, ok)
        call DMPlexVecRestoreClosure(self%dm, section, self%local_solution, cell, closure_size, closure, ierr)
        if (ierr /= 0) error stop "PETSc could not read the nodes of a cell"
    end procedure compute_nodal_cell_flux

    !> The mesh vertex of every node of a cell, in the closure's node order.
    !>
    !> A field of this form has one degree of freedom on each vertex and none
    !> elsewhere; fails by `error stop` on any other layout.
    subroutine read_cell_vertices(dm, section, cell, num_nodes, vertices)
        implicit none (type, external)
        DM, intent(in) :: dm
        PetscSection, intent(in) :: section
        PetscInt, intent(in) :: cell
        !> How many nodes the cell has: as many as it has sides.
        integer(int32), intent(inout) :: num_nodes
        PetscInt, intent(inout) :: vertices(MAX_CELL_NODES)

        character(len=*), parameter :: FAILED = "PETSc could not read the nodes of a cell"
        PetscInt, pointer :: points(:)
        PetscInt :: closure_size, num_dofs, num_sides, k
        PetscErrorCode :: ierr
        integer(int32) :: found

        nullify (points)
        vertices = -1
        found = 0
        call DMPlexGetConeSize(dm, cell, num_sides, ierr)
        call check_status(ierr, FAILED)
        call DMPlexGetTransitiveClosure(dm, cell, PETSC_TRUE, closure_size, points, ierr)
        if (ierr /= 0) error stop FAILED
        num_nodes = int(num_sides, int32)
        do k = 1, closure_size
            call PetscSectionGetFieldDof(section, points(2*k - 1), 0, num_dofs, ierr)
            call check_status(ierr, FAILED)
            if (num_dofs == 0) cycle
            found = found + 1
            if (num_dofs /= 1 .or. found > min(num_nodes, MAX_CELL_NODES)) then
                error stop "The nodal flux needs one unknown per vertex"
            end if
            vertices(found) = points(2*k - 1)
        end do
        if (found /= num_nodes) error stop "The nodal flux needs one unknown per vertex"
        call DMPlexRestoreTransitiveClosure(dm, cell, PETSC_TRUE, closure_size, points, ierr)
        call check_status(ierr, FAILED)
    end subroutine read_cell_vertices

end submodule ftcms_nodal_flux
