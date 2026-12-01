#include <petsc/finclude/petscdmplex.h>
#include <petsc/finclude/petscsnes.h>

!> The mesh of a nodal water field, as the weak form integrates its Darcy term.
!>
!> The weak form is handed each cell once with its physical basis gradients, and
!> numbers no vertex itself: every (material, vertex) pair the local cells hold
!> is one node.
submodule(app_ftcms) ftcms_nodal_flux
    use :: petscdmplex, only: DMPlexComputeCellGeometryAffineFEM, DMPlexGetDepthStratum
    use :: core_interop_petscfe, only: type_petscfe_basis, type_petscfe_probe
    implicit none (type, external)

    !> The largest number of quadrature points of a cell.
    integer(int32), parameter :: MAX_QUADRATURE_POINTS = 32

contains

    module procedure install_nodal_flux
        PetscSection :: section
        PetscInt, allocatable :: vertices(:, :)
        PetscInt :: cell, c_start, c_end, v_start, v_end
        integer(int32), allocatable :: slots(:), nodes(:, :), node_of(:, :)
        real(real64), allocatable :: inverse_mobility(:, :), gradients(:, :, :)
        real(real64) :: measure
        integer(int32) :: e, i, num_cells, num_basis, count

        call tabulate_basis(self, ierr)
        if (ierr == 0) call DMGetLocalSection(self%dm, section, ierr)
        if (ierr == 0) call DMPlexGetHeightStratum(self%dm, 0, c_start, c_end, ierr)
        if (ierr == 0) call DMPlexGetDepthStratum(self%dm, 0, v_start, v_end, ierr)
        if (ierr /= 0) return
        self%nodal%first_cell = int(c_start, int32)
        num_cells = int(c_end - c_start, int32)
        num_basis = size(self%nodal%gradients, 2, kind=int32)
        allocate (vertices(num_basis, num_cells), slots(num_cells), nodes(num_basis, num_cells))
        allocate (inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION, num_cells))
        allocate (node_of(size(self%material_ids), v_start:v_end - 1), source=0_int32)
        count = 0
        do e = 1, num_cells
            cell = c_start + e - 1
            call cell_coefficients(self, cell, slots(e), inverse_mobility(:, e))
            call read_cell_vertices(self%dm, section, cell, num_basis, vertices(:, e), ierr)
            if (ierr /= 0) return
            if (slots(e) < 1 .or. slots(e) > size(node_of, 1)) error stop "A cell names a material the closure lacks"
            do i = 1, num_basis
                if (node_of(slots(e), vertices(i, e)) == 0) then
                    count = count + 1
                    node_of(slots(e), vertices(i, e)) = count
                end if
                nodes(i, e) = node_of(slots(e), vertices(i, e))
            end do
        end do
        call self%physics%install_nodal_flux(num_basis, num_cells, count)
        allocate (gradients, mold=self%nodal%gradients)
        do e = 1, num_cells
            cell = c_start + e - 1
            call read_gradients(self, cell, gradients, measure, ierr)
            if (ierr /= 0) return
            call self%physics%integrate_nodal_cell(e, slots(e), nodes(:, e), inverse_mobility(:, e), &
                                                   self%nodal%weights*measure, gradients)
        end do
    end procedure install_nodal_flux

    !> Keep the weights and the reference gradients of the first field's basis.
    subroutine tabulate_basis(self, ierr)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        PetscErrorCode, intent(inout) :: ierr

        PetscObject :: discretisation
        real(c_double) :: points(PLANE_DIMENSION, MAX_QUADRATURE_POINTS), weights(MAX_QUADRATURE_POINTS)
        real(c_double), allocatable :: values(:, :)
        type(c_ptr) :: fe_handle
        integer(c_int) :: count, order, num_basis, num_components, cerr
        type(type_petscfe_probe) :: probe
        type(type_petscfe_basis) :: basis

        call probe%initialize(transfer(self%dm%v, c_null_ptr))
        cerr = 0
        call probe%get_field_size(0_c_int, num_basis, num_components, cerr)
        if (cerr == 0) call probe%compute_quadrature(0_c_int, points, weights, count, order, cerr)
        ierr = cerr
        if (ierr == 0 .and. count > MAX_QUADRATURE_POINTS) error stop "The nodal flux holds at most 32 quadrature points"
        if (ierr == 0) call DMGetField(self%dm, 0, PETSC_NULL_DMLABEL, discretisation, ierr)
        if (ierr /= 0) return
        fe_handle = transfer(discretisation%v, fe_handle)
        self%nodal%weights = weights(:count)
        allocate (values(num_basis, count), self%nodal%gradients(PLANE_DIMENSION, num_basis, count))
        call basis%initialize(fe_handle)
        call basis%compute_tabulation(points(:, :count), values, self%nodal%gradients, cerr)
        ierr = cerr
    end subroutine tabulate_basis

    !> The physical basis gradients of one cell at every quadrature point, and \(|\det J|\).
    subroutine read_gradients(self, cell, gradients, measure, ierr)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        PetscInt, intent(in) :: cell
        !> \(\partial\phi_i/\partial x_d\) at (d, i, q).
        real(real64), intent(inout) :: gradients(:, :, :)
        real(real64), intent(inout) :: measure
        PetscErrorCode, intent(inout) :: ierr

        PetscReal :: v0(PLANE_DIMENSION), jac(PLANE_DIMENSION*PLANE_DIMENSION)
        PetscReal :: inverse_jac(PLANE_DIMENSION*PLANE_DIMENSION), determinant
        integer(int32) :: q, i, d, e

        call DMPlexComputeCellGeometryAffineFEM(self%dm, cell, v0, jac, inverse_jac, determinant, ierr)
        if (ierr /= 0) return
        measure = abs(determinant)
        ! Physical gradient: d(phi)/dx_d = sum_e d(phi)/d(xi_e) invJ(e, d), invJ row major.
        gradients = 0.0_real64
        do q = 1, size(gradients, 3, kind=int32)
            do i = 1, size(gradients, 2, kind=int32)
                do d = 1, PLANE_DIMENSION
                    do e = 1, PLANE_DIMENSION
                        gradients(d, i, q) = gradients(d, i, q) &
                                             + self%nodal%gradients(e, i, q)*inverse_jac((e - 1)*PLANE_DIMENSION + d)
                    end do
                end do
            end do
        end do
    end subroutine read_gradients

    module procedure compute_nodal_cell_flux
        PetscSection :: section
        PetscErrorCode :: ierr
        PetscInt :: closure_size
        PetscScalar, pointer :: closure(:)
        real(real64) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION), measure
        real(real64), allocatable :: gradients(:, :, :)
        integer(int32) :: slot

        nullify (closure)
        closure_size = 0
        allocate (gradients, mold=self%nodal%gradients)
        call cell_coefficients(self, cell, slot, inverse_mobility)
        call read_gradients(self, cell, gradients, measure, ierr)
        if (ierr == 0) call DMGetLocalSection(self%dm, section, ierr)
        if (ierr == 0) call DMPlexVecGetClosure(self%dm, section, self%local_solution, cell, closure_size, closure, ierr)
        if (ierr /= 0) error stop "PETSc could not read the nodes of a cell"
        call self%physics%compute_nodal_cell_flux(int(cell, int32) - self%nodal%first_cell + 1, closure(:closure_size), &
                                                  inverse_mobility, self%nodal%weights, gradients, flux, ok)
        call DMPlexVecRestoreClosure(self%dm, section, self%local_solution, cell, closure_size, closure, ierr)
        if (ierr /= 0) error stop "PETSc could not read the nodes of a cell"
    end procedure compute_nodal_cell_flux

    !> The mesh vertex of every node of a cell, in the closure's node order.
    !>
    !> A field of this form has one degree of freedom on each vertex and none
    !> elsewhere; fails by `error stop` on any other layout.
    subroutine read_cell_vertices(dm, section, cell, num_nodes, vertices, ierr)
        implicit none (type, external)
        DM, intent(in) :: dm
        PetscSection, intent(in) :: section
        PetscInt, intent(in) :: cell
        integer(int32), intent(in) :: num_nodes
        PetscInt, intent(inout) :: vertices(num_nodes)
        PetscErrorCode, intent(inout) :: ierr

        PetscInt, pointer :: points(:)
        PetscInt :: closure_size, num_dofs, k
        integer(int32) :: found

        nullify (points)
        vertices = -1
        found = 0
        call DMPlexGetTransitiveClosure(dm, cell, PETSC_TRUE, closure_size, points, ierr)
        if (ierr /= 0) return
        do k = 1, closure_size
            call PetscSectionGetFieldDof(section, points(2*k - 1), 0, num_dofs, ierr)
            if (ierr /= 0) return
            if (num_dofs == 0) cycle
            found = found + 1
            if (num_dofs /= 1 .or. found > num_nodes) error stop "The nodal flux needs one unknown per vertex"
            vertices(found) = points(2*k - 1)
        end do
        if (found /= num_nodes) error stop "The nodal flux needs one unknown per vertex"
        call DMPlexRestoreTransitiveClosure(dm, cell, PETSC_TRUE, closure_size, points, ierr)
    end subroutine read_cell_vertices

end submodule ftcms_nodal_flux
