#include <petsc/finclude/petscdmplex.h>
#include <petsc/finclude/petscsnes.h>

!> The mesh of a nodal water field, as the weak form integrates its Darcy term.
!>
!> The weak form is handed each cell once with its physical basis gradients and
!> the weights of its nodes, and numbers no node itself: every (material, node)
!> pair the local cells hold is one node, a node being one unknown of the pressure.
submodule(app_ftcms) ftcms_nodal_flux
    use :: core_constants_ids, only: PHYSICS_TYPES_HYDRAULIC
    use :: core_interop_petscfe_assembly, only: PETSCFE_ASSEMBLY
    use :: core_validation_check_status, only: check_status
    implicit none (type, external)

contains

    module procedure install_nodal_flux
        type(c_ptr) :: dm
        integer(c_int), allocatable :: cells(:)
        integer(int32), allocatable :: slots(:), counts(:), nodes(:, :), node_of(:, :)
        real(real64), allocatable :: weights(:, :), measures(:), gradients(:, :, :)
        real(real64) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION)
        integer(c_int) :: c_start, c_end, cerr
        integer(int32) :: e, i, count

        dm = transfer(self%dm%v, c_null_ptr)
        call PETSCFE_ASSEMBLY%get_cells(dm, c_start, c_end, cerr)
        call check_status(cerr, "PETSc could not read the cells of the mesh")
        allocate (cells, source=[(e, e=c_start, c_end - 1)])
        call read_cell_nodes(self, dm, cells, counts, nodes, weights)
        allocate (slots(size(cells)))
        allocate (node_of(size(self%material_ids), maxval(nodes)), source=0_int32)
        count = 0
        do e = 1, size(cells, kind=int32)
            call cell_coefficients(self, cells(e), slots(e), inverse_mobility)
            if (slots(e) < 1 .or. slots(e) > size(node_of, 1)) error stop "A cell names a material the closure lacks"
            do i = 1, counts(e)
                if (node_of(slots(e), nodes(i, e)) == 0) then
                    count = count + 1
                    node_of(slots(e), nodes(i, e)) = count
                end if
                nodes(i, e) = node_of(slots(e), nodes(i, e))
            end do
        end do
        call self%physics%install_nodal_flux(size(cells, kind=int32), count, maxval(counts))
        do e = 1, size(cells, kind=int32)
            call cell_coefficients(self, cells(e), slots(e), inverse_mobility)
            call read_gradients(self, cells(e), counts(e), measures, gradients)
            call self%physics%integrate_nodal_cell(e, slots(e), nodes(:counts(e), e), weights(:counts(e), e), &
                                                   inverse_mobility, measures, gradients)
        end do
    end procedure install_nodal_flux

    !> The nodes of every cell, as positions of the pressure's unknowns in a local
    !> vector, and their weights.
    !>
    !> A closure holds the temperature's nodes, then the pressure's, of the same
    !> element; PETSc's closure order, orientation flips included, gives a node the
    !> same position from every cell. Refuses by `error stop` a shape whose nodes have
    !> weights that are not all positive.
    subroutine read_cell_nodes(self, dm, cells, counts, nodes, weights)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        type(c_ptr), intent(in) :: dm
        integer(c_int), intent(in) :: cells(:)
        !> Nodes of each cell, and at (i, cell) the position and the weight of each; reallocated.
        integer(int32), allocatable, intent(inout) :: counts(:)
        integer(int32), allocatable, intent(inout) :: nodes(:, :)
        real(real64), allocatable, intent(inout) :: weights(:, :)

        character(len=*), parameter :: FAILED = "PETSc could not read the nodes of the mesh"
        integer(c_int), allocatable :: shapes(:), found(:), dofs(:, :)
        integer(int32), allocatable :: held(:)
        real(real64), allocatable :: signs(:, :), shape_weights(:)
        integer(c_int) :: dim, num_points, num_dofs, num_components, max_components, cerr
        integer(int32) :: s, n, e

        allocate (shapes(size(cells)), counts(size(cells)))
        call PETSCFE_ASSEMBLY%get_cell_shapes(dm, cells, shapes, cerr)
        if (cerr == 0) call PETSCFE_ASSEMBLY%get_shapes(dm, found, cerr)
        call check_status(cerr, FAILED)
        do s = 1, size(found, kind=int32)
            call PETSCFE_ASSEMBLY%get_sizes(dm, found(s), dim, num_points, num_dofs, num_components, max_components, cerr)
            call check_status(cerr, FAILED)
            where (shapes == found(s)) counts(:) = int(num_dofs, int32)/2
        end do
        allocate (nodes(maxval(counts), size(cells)), source=0_int32)
        allocate (weights(maxval(counts), size(cells)), source=0.0_real64)
        do s = 1, size(found, kind=int32)
            if (.not. any(shapes == found(s))) cycle
            allocate (held, source=pack([(e, e=1, size(cells, kind=int32))], shapes == found(s)))
            n = counts(held(1))
            allocate (dofs(2*n, size(held)), signs(2*n, size(held)), shape_weights(n))
            call PETSCFE_ASSEMBLY%get_closure_map(dm, cells(held), dofs, signs, cerr)
            if (cerr == 0) call self%field_table%elements%get_node_weights(found(s), self%pressure_field, shape_weights, cerr)
            call check_status(cerr, FAILED)
            if (any(shape_weights <= 0.0_real64)) then
                write (*, '(a)') "Not implemented: nodal coefficients on cells of "//to_text(n)//" nodes of degree "// &
                    to_text(self%degree(PHYSICS_TYPES_HYDRAULIC))//", whose weights are not all positive"
                error stop "Nodal coefficients need nodes of positive weights"
            end if
            nodes(:n, held) = int(dofs(n + 1:, :), int32)
            weights(:n, held) = spread(shape_weights, 2, size(held))
            deallocate (held, dofs, signs, shape_weights)
        end do
    end subroutine read_cell_nodes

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

end submodule ftcms_nodal_flux
