#include <petsc/finclude/petscdmplex.h>
#include <petsc/finclude/petscsnes.h>

!> The primal water flux with a nodal liquid pressure.
!>
!> The same primal row as `ftcms_kernels_lagrange`, with the two choices the CG
!> code of this repository makes for the Darcy term:
!>
!> \[
!>   \mathbf q_l^K=-\bar k_r^K\,\mathbf M\Bigl(\sum_i p_l(T_i,p_{w,i})\nabla\phi_i-\rho_l\mathbf g\Bigr),
!>   \qquad
!>   \bar k_r^K=\Bigl(\prod_{i\in K}k_r(T_i,p_{w,i})\Bigr)^{1/n_K}.
!> \]
!>
!> The liquid pressure is evaluated at the nodes and interpolated, so its
!> gradient is that of a continuous function of the nodal unknowns and not the
!> chain rule \(p_{l,p}\nabla p_w+p_{l,T}\nabla T\) at a quadrature point. The
!> element conductivity is the geometric mean of the nodal values, which cannot
!> exceed the largest of them across a freezing front.
!>
!> ## How it reaches the solver
!>
!> The integrands of a quadrature point never see the nodal values, so this term
!> is added to the cell as a whole, in the engine's cell loop. With the element
!> conductivity outside the integral, the mesh and the material decide
!>
!> \[
!>   K_{ji}=\int_K\nabla\phi_j\cdot\mathbf M\nabla\phi_i,\qquad
!>   b_j=\int_K\nabla\phi_j\cdot\mathbf M\rho_l\mathbf g,
!> \]
!>
!> which are integrated once per cell and kept, and a row is
!> \(\bar k_r^K(\sum_iK_{ji}p_{l,i}-b_j)\). The storage term and the heat row stay
!> in the integrands. The Jacobian is exact in the nodal unknowns, so the solver
!> is the same Newton iteration as for the mixed form.
!>
!> Every (material, vertex) a cell holds owns one closure point, so the cells
!> around a vertex share its evaluation, and a Jacobian continues from the phase
!> split its residual solved there. Only the flow part is ever evaluated.
submodule(app_ftcms_closure) ftcms_nodal_flux
    use :: petscsnes, only: DMGetField, DMGetLocalSection, PETSC_NULL_DMLABEL, PETSC_TRUE, PetscSectionGetFieldDof, &
            PetscSectionGetFieldOffset, tDM, tPetscObject, tPetscSection, tVec, VecGetArrayRead, VecRestoreArrayRead
    use :: petscdmplex, only: DMPlexComputeCellGeometryAffineFEM, DMPlexGetDepthStratum, DMPlexGetHeightStratum, &
            DMPlexGetTransitiveClosure, DMPlexRestoreTransitiveClosure, DMPlexVecGetClosure, DMPlexVecRestoreClosure
    use, intrinsic :: iso_c_binding, only: c_int32_t, c_double
    use :: core_interop_petscfe, only: type_petscfe_basis, type_petscfe_probe
    implicit none (type, external)

contains

    module procedure install_nodal_flux
        DM :: solve_dm
        PetscObject :: discretisation
        real(c_double) :: points(PLANE_DIMENSION, MAX_QUADRATURE_POINTS), weights(MAX_QUADRATURE_POINTS)
        type(c_ptr) :: fe_handle
        integer(c_int) :: count, order, num_basis, num_components
        PetscErrorCode :: code
        type(type_petscfe_probe) :: probe
        type(type_petscfe_basis) :: basis

        call probe%initialize(dm)
        ierr = 0
        call probe%get_field_size(0_c_int, num_basis, num_components, ierr)
        if (ierr == 0) call probe%compute_quadrature(0_c_int, points, weights, count, order, ierr)
        if (ierr /= 0) return
        if (num_basis > MAX_NODES) error stop "The nodal flux holds cells of at most four nodes"
        if (count > MAX_QUADRATURE_POINTS) error stop "The nodal flux holds at most 32 quadrature points"
        solve_dm%v = transfer(dm, solve_dm%v)
        call DMGetField(solve_dm, 0, PETSC_NULL_DMLABEL, discretisation, code)
        ierr = int(code, c_int)
        if (ierr /= 0) return
        fe_handle = transfer(discretisation%v, fe_handle)
        associate (nodal => self%nodal)
            nodal%num_basis = int(num_basis, int32)
            nodal%num_points = int(count, int32)
            nodal%weights = weights(:count)
            allocate (nodal%values(num_basis, count), nodal%gradients(PLANE_DIMENSION, num_basis, count))
            call basis%initialize(fe_handle)
            call basis%compute_tabulation(points(:, :count), nodal%values, nodal%gradients, ierr)
            if (ierr /= 0) return
            nodal%dm = dm
            nodal%aux_dm = aux_dm
            nodal%auxiliary = auxiliary
        end associate
        call integrate_cells(self, solve_dm, code)
        ierr = int(code, c_int)
        self%nodal%active = ierr == 0
    end procedure install_nodal_flux

    !> Integrate \(K_{ji}\) and \(b_j\) of every cell, and give every (material slot,
    !> vertex) a cell holds its closure point.
    subroutine integrate_cells(self, dm, ierr)
        implicit none (type, external)
        class(type_ftcms_physics), intent(inout) :: self
        DM, intent(in) :: dm
        PetscErrorCode, intent(inout) :: ierr

        PetscSection :: section
        PetscInt :: vertices(MAX_NODES)
        PetscInt :: cell, c_start, c_end, v_start, v_end
        real(real64) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION), mobility(PLANE_DIMENSION, PLANE_DIMENSION)
        real(real64) :: gradients(PLANE_DIMENSION, MAX_NODES), measure, driven(PLANE_DIMENSION)
        integer(int32), allocatable :: node_of(:, :)
        integer(int32) :: slot, i, j, q, e, n, count

        call DMGetLocalSection(dm, section, ierr)
        if (ierr == 0) call DMPlexGetHeightStratum(dm, 0, c_start, c_end, ierr)
        if (ierr == 0) call DMPlexGetDepthStratum(dm, 0, v_start, v_end, ierr)
        if (ierr /= 0) return
        n = self%nodal%num_basis
        allocate (node_of(self%closure%get_num_materials(), v_start:v_end - 1), source=0_int32)
        associate (nodal => self%nodal)
            nodal%first_cell = int(c_start, int32)
            allocate (nodal%slot(c_end - c_start), nodal%node(n, c_end - c_start))
            allocate (nodal%matrix(n, n, c_end - c_start), source=0.0_real64)
            allocate (nodal%load(n, c_end - c_start), source=0.0_real64)
            count = 0
            do cell = c_start, c_end - 1
                e = int(cell - c_start, int32) + 1
                call read_cell_material(self, cell, slot, inverse_mobility, ierr)
                if (ierr == 0) call read_cell_vertices(dm, section, cell, n, vertices, ierr)
                if (ierr /= 0) return
                if (slot < 1 .or. slot > size(node_of, 1)) error stop "A cell names a material the closure lacks"
                nodal%slot(e) = slot
                do i = 1, n
                    if (node_of(slot, vertices(i)) == 0) then
                        count = count + 1
                        node_of(slot, vertices(i)) = count
                    end if
                    nodal%node(i, e) = node_of(slot, vertices(i))
                end do
                mobility = invert_row_major(inverse_mobility)
                do q = 1, nodal%num_points
                    call read_gradients(self, dm, cell, q, gradients, measure, ierr)
                    if (ierr /= 0) return
                    measure = nodal%weights(q)*measure
                    do i = 1, n
                        driven = measure*matmul(mobility, gradients(:, i))
                        do j = 1, n
                            nodal%matrix(j, i, e) = nodal%matrix(j, i, e) + dot_product(gradients(:, j), driven)
                        end do
                        nodal%load(i, e) = nodal%load(i, e) + dot_product(driven, self%density*self%gravity)
                    end do
                end do
            end do
            allocate (nodal%nodes(count))
        end associate
    end subroutine integrate_cells

    !> The physical basis gradients of one cell at one quadrature point, and \(|\det J|\).
    subroutine read_gradients(self, dm, cell, q, gradients, measure, ierr)
        implicit none (type, external)
        class(type_ftcms_physics), intent(in) :: self
        DM, intent(in) :: dm
        PetscInt, intent(in) :: cell
        integer(int32), intent(in) :: q
        real(real64), intent(inout) :: gradients(PLANE_DIMENSION, MAX_NODES)
        real(real64), intent(inout) :: measure
        PetscErrorCode, intent(inout) :: ierr

        PetscReal :: v0(PLANE_DIMENSION), jac(PLANE_DIMENSION*PLANE_DIMENSION)
        PetscReal :: inverse_jac(PLANE_DIMENSION*PLANE_DIMENSION), determinant
        integer(int32) :: i, d, e

        call DMPlexComputeCellGeometryAffineFEM(dm, cell, v0, jac, inverse_jac, determinant, ierr)
        if (ierr /= 0) return
        measure = abs(determinant)
        ! Physical gradient: d(phi)/dx_d = sum_e d(phi)/d(xi_e) invJ(e, d), invJ row major.
        gradients = 0.0_real64
        do i = 1, self%nodal%num_basis
            do d = 1, PLANE_DIMENSION
                do e = 1, PLANE_DIMENSION
                    gradients(d, i) = gradients(d, i) + self%nodal%gradients(e, i, q)*inverse_jac((e - 1)*PLANE_DIMENSION + d)
                end do
            end do
        end do
    end subroutine read_gradients

    !> The transpose of the inverse of a row-major inverse mobility: \(\mathbf M\).
    pure function invert_row_major(inverse_mobility) result(mobility)
        implicit none (type, external)
        real(real64), intent(in) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION)
        real(real64) :: mobility(PLANE_DIMENSION, PLANE_DIMENSION)

        real(real64) :: determinant

        determinant = inverse_mobility(1)*inverse_mobility(4) - inverse_mobility(2)*inverse_mobility(3)
        mobility(1, 1) = inverse_mobility(4)/determinant
        mobility(1, 2) = -inverse_mobility(2)/determinant
        mobility(2, 1) = -inverse_mobility(3)/determinant
        mobility(2, 2) = inverse_mobility(1)/determinant
    end function invert_row_major

    !> The material slot and the saturated inverse mobility, row major, of one cell.
    subroutine read_cell_material(self, cell, slot, inverse_mobility, ierr)
        implicit none (type, external)
        class(type_ftcms_physics), intent(in) :: self
        PetscInt, intent(in) :: cell
        integer(int32), intent(inout) :: slot
        real(real64), intent(inout) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION)
        PetscErrorCode, intent(inout) :: ierr

        DM :: aux_dm
        Vec :: auxiliary
        PetscSection :: aux_section
        PetscScalar, pointer :: aux_raw(:)
        PetscInt :: offset
        integer(int32) :: k

        aux_dm%v = transfer(self%nodal%aux_dm, aux_dm%v)
        auxiliary%v = transfer(self%nodal%auxiliary, auxiliary%v)
        call DMGetLocalSection(aux_dm, aux_section, ierr)
        if (ierr /= 0) return
        call VecGetArrayRead(auxiliary, aux_raw, ierr)
        if (ierr /= 0) return
        call PetscSectionGetFieldOffset(aux_section, cell, AUX_MATERIAL - 1, offset, ierr)
        if (ierr == 0) slot = nint(aux_raw(offset + 1), int32)
        if (ierr == 0) call PetscSectionGetFieldOffset(aux_section, cell, AUX_INVERSE_MOBILITY - 1, offset, ierr)
        if (ierr == 0) then
            do k = 1, PLANE_DIMENSION*PLANE_DIMENSION
                inverse_mobility(k) = aux_raw(offset + k)
            end do
        end if
        call VecRestoreArrayRead(auxiliary, aux_raw, ierr)
    end subroutine read_cell_material

    !> The element conductivity of one cell and, at each of its nodes, the closure.
    subroutine evaluate_nodes(self, cell, coefficients, with_tangents, conductivity, liquid, ok)
        implicit none (type, external)
        class(type_ftcms_physics), intent(inout) :: self
        !> Ordinal of the cell among the local ones, from 1.
        integer(int32), intent(in) :: cell
        !> The temperature's nodes, then the pressure's.
        real(real64), intent(in) :: coefficients(:)
        logical, intent(in) :: with_tangents
        !> \(\bar k_r^K\) and \(p_l\) at each node.
        real(real64), intent(inout) :: conductivity
        real(real64), intent(inout) :: liquid(MAX_NODES)
        logical, intent(inout) :: ok

        real(real64) :: temperature, pressure, log_mean
        logical :: flow(NUM_PARTS)
        integer(int32) :: i, n

        n = self%nodal%num_basis
        if (size(coefficients) /= 2*n) error stop "The nodal flux needs a temperature and a pressure at every node"
        flow = NO_PARTS
        flow(PART_FLOW) = .true.
        log_mean = 0.0_real64
        do i = 1, n
            temperature = self%temperature_scale*coefficients(i)
            pressure = self%pressure_scale*coefficients(n + i)
            associate (node => self%nodal%nodes(self%nodal%node(i, cell)))
                call self%closure%evaluate(node, self%nodal%slot(cell), temperature, pressure, flow, with_tangents, ok)
                if (.not. ok) then
                    call self%note_fault(self%nodal%slot(cell), temperature, pressure)
                    return
                end if
                liquid(i) = node%response%liquid_pressure
                log_mean = log_mean + log(node%response%relative_conductivity)
            end associate
        end do
        conductivity = exp(log_mean/real(n, real64))
    end subroutine evaluate_nodes

    !> \(\sum_iK_{ji}p_{l,i}-b_j\) of every node \(j\) of one cell.
    pure function driven_rows(self, cell, liquid) result(rows)
        implicit none (type, external)
        class(type_ftcms_physics), intent(in) :: self
        integer(int32), intent(in) :: cell
        real(real64), intent(in) :: liquid(MAX_NODES)
        real(real64) :: rows(MAX_NODES)

        integer(int32) :: i, n

        n = self%nodal%num_basis
        rows = 0.0_real64
        do i = 1, n
            rows(:n) = rows(:n) + self%nodal%matrix(:, i, cell)*liquid(i)
        end do
        rows(:n) = rows(:n) - self%nodal%load(:, cell)
    end function driven_rows

    !> The flux rows \(\bar k_r^K(\sum_iK_{ji}p_{l,i}-b_j)L/q_\mathrm{scale}\) of one cell.
    module procedure add_cell_residual
        real(real64) :: conductivity, liquid(MAX_NODES), rows(MAX_NODES)
        integer(int32) :: n

        if (.not. self%nodal%active) return
        n = self%nodal%num_basis
        call evaluate_nodes(self, cell, coefficients, .false., conductivity, liquid, ok)
        if (.not. ok) return
        rows = driven_rows(self, cell, liquid)
        element(n + 1:2*n) = element(n + 1:2*n) + (conductivity*self%length_scale/self%flux_scale)*rows(:n)
    end procedure add_cell_residual

    !> The exact derivative of `add_cell_residual` in the cell's nodal unknowns,
    !> \[
    !>   \frac{\partial R_j}{\partial u_i}=s_u\Bigl(\bar k_r\,K_{ji}\frac{\partial p_{l,i}}{\partial u_i}
    !>   +\frac{\bar k_r}{n_K}\frac{\partial\ln k_{r,i}}{\partial u_i}\bigl(\textstyle\sum_lK_{jl}p_{l,l}-b_j\bigr)\Bigr)
    !>   \frac{L}{q_{\mathrm{scale}}},
    !> \]
    !> with \(u\) the temperature or the pressure of node \(i\) and \(s_u\) its unit.
    module procedure add_cell_jacobian
        real(real64) :: conductivity, liquid(MAX_NODES), rows(MAX_NODES), scale, share
        integer(int32) :: i, j, n, row

        if (.not. self%nodal%active) return
        n = self%nodal%num_basis
        call evaluate_nodes(self, cell, coefficients, .true., conductivity, liquid, ok)
        if (.not. ok) return
        rows = driven_rows(self, cell, liquid)
        scale = conductivity*self%length_scale/self%flux_scale
        share = scale/real(n, real64)
        do j = 1, n
            row = (n + j - 1)*2*n
            do i = 1, n
                associate (tangents => self%nodal%nodes(self%nodal%node(i, cell))%tangents)
                    element(row + i) = element(row + i) + self%temperature_scale &
                                       *(scale*self%nodal%matrix(j, i, cell)*tangents%dliquid_dtemperature &
                                         + share*tangents%dlog_conductivity_dtemperature*rows(j))
                    element(row + n + i) = element(row + n + i) + self%pressure_scale &
                                           *(scale*self%nodal%matrix(j, i, cell)*tangents%dliquid_dpressure &
                                             + share*tangents%dlog_conductivity_dpressure*rows(j))
                end associate
            end do
        end do
    end procedure add_cell_jacobian

    !> \(\bar{\mathbf q}_l^K=-\bar k_r\mathbf M\,|K|^{-1}\int_K(\nabla\hat p_l-\rho_l\mathbf g)\),
    !> on the quadrature the residual uses; for P1 and Q1 on an axis-aligned cell
    !> this is the flux at the centroid. Fails with a nonzero `ierr`, or
    !> `ok = .false.` when the closure cannot answer at a node.
    module procedure compute_nodal_cell_flux
        DM :: dm
        Vec :: local
        PetscSection :: section
        PetscErrorCode :: code
        PetscInt :: point, closure_size
        PetscScalar, pointer :: closure(:)
        real(real64) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION)
        real(real64) :: gradients(PLANE_DIMENSION, MAX_NODES), measure, liquid(MAX_NODES), conductivity
        real(real64) :: mean(PLANE_DIMENSION), driver(PLANE_DIMENSION)
        integer(int32) :: i, q, slot

        if (.not. self%nodal%active) error stop "The nodal flux is evaluated before it is installed"
        point = cell
        dm%v = transfer(self%nodal%dm, dm%v)
        local%v = transfer(local_state, local%v)
        nullify (closure)
        closure_size = 0
        call read_cell_material(self, point, slot, inverse_mobility, code)
        if (code == 0) call DMGetLocalSection(dm, section, code)
        if (code == 0) call DMPlexVecGetClosure(dm, section, local, point, closure_size, closure, code)
        ierr = int(code, c_int)
        if (ierr /= 0) return
        call evaluate_nodes(self, int(cell, int32) - self%nodal%first_cell + 1, closure(:closure_size), .false., &
                            conductivity, liquid, ok)
        call DMPlexVecRestoreClosure(dm, section, local, point, closure_size, closure, code)
        mean = 0.0_real64
        do q = 1, self%nodal%num_points
            if (code == 0) call read_gradients(self, dm, point, q, gradients, measure, code)
            driver = -self%density*self%gravity
            do i = 1, self%nodal%num_basis
                driver = driver + liquid(i)*gradients(:, i)
            end do
            mean = mean + self%nodal%weights(q)*driver
        end do
        ierr = int(code, c_int)
        if (ierr /= 0 .or. .not. ok) return
        flux = -conductivity*matmul(invert_row_major(inverse_mobility), mean/sum(self%nodal%weights))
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
        PetscInt, intent(inout) :: vertices(MAX_NODES)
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
