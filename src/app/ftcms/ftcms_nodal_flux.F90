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
!> is assembled here, element by element, after the engine's cell loop. The
!> storage term and the heat row stay in that loop. The Jacobian is exact in the
!> nodal unknowns, so the solver is the same Newton iteration as for the mixed
!> form. The reference tabulation is the physics' own component.
submodule(app_ftcms_closure) ftcms_nodal_flux
    use :: petscsnes, only: ADD_VALUES, DMGetField, DMGetGlobalSection, DMGetLocalSection, MAT_FINAL_ASSEMBLY, &
            MatAssemblyBegin, MatAssemblyEnd, PETSC_NULL_DMLABEL, PetscSectionGetFieldOffset, tDM, tMat, tPetscObject, &
            tPetscSection, tVec, VecGetArrayRead, VecRestoreArrayRead
    use :: petscdmplex, only: DMPlexComputeCellGeometryAffineFEM, DMPlexGetHeightStratum, DMPlexMatSetClosure, &
            DMPlexVecGetClosure, DMPlexVecRestoreClosure, DMPlexVecSetClosure
    use, intrinsic :: iso_c_binding, only: c_int32_t, c_double
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use :: core_interop_petscfe, only: type_petscfe_basis, type_petscfe_probe
    implicit none (type, external)

    !> The largest number of nodes of a cell, and of quadrature points.
    integer(int32), parameter :: MAX_NODES = 4
    integer(int32), parameter :: MAX_QUADRATURE_POINTS = 32

    !> One cell of the nodal form: its geometry, its material and the closure at its nodes.
    type :: type_nodal_cell
        private
        integer(int32) :: slot = 0
        real(real64) :: jacobian_determinant = 0.0_real64
        !> Physical basis gradients at (d, i, q).
        real(real64) :: gradients(PLANE_DIMENSION, MAX_NODES, MAX_QUADRATURE_POINTS) = 0.0_real64
        real(real64) :: mobility(PLANE_DIMENSION, PLANE_DIMENSION) = 0.0_real64
        !> \(p_l\) and its slopes at each node.
        real(real64) :: liquid(MAX_NODES) = 0.0_real64
        real(real64) :: liquid_dpressure(MAX_NODES) = 0.0_real64
        real(real64) :: liquid_dtemperature(MAX_NODES) = 0.0_real64
        real(real64) :: log_conductivity_dpressure(MAX_NODES) = 0.0_real64
        real(real64) :: log_conductivity_dtemperature(MAX_NODES) = 0.0_real64
        !> \(\bar k_r^K\).
        real(real64) :: conductivity = 0.0_real64
    end type type_nodal_cell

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
            nodal%active = .true.
        end associate
    end procedure install_nodal_flux

    module procedure add_nodal_residual
        DM :: dm
        Vec :: local_state, local_residual
        PetscSection :: section
        PetscInt :: cell, c_start, c_end
        PetscScalar :: element(2*MAX_NODES)
        PetscErrorCode :: code
        real(real64) :: rows(MAX_NODES)
        integer(int32) :: n
        logical :: ok

        call check_installed(self)
        dm%v = transfer(self%nodal%dm, dm%v)
        local_state%v = transfer(local_x, local_state%v)
        local_residual%v = transfer(local_f, local_residual%v)
        n = self%nodal%num_basis
        call DMGetLocalSection(dm, section, code)
        if (code == 0) call DMPlexGetHeightStratum(dm, 0, c_start, c_end, code)
        ierr = int(code, c_int)
        if (ierr /= 0) return
        do cell = c_start, c_end - 1
            call element_flux(self, dm, section, local_state, cell, rows, ok, code)
            ierr = int(code, c_int)
            if (ierr /= 0) return
            ! The closure is field-major: the temperature's nodes, then the pressure's.
            element = 0.0_real64
            if (ok) then
                element(n + 1:2*n) = rows(:n)
            else
                ! A refused state refuses the step, as a refused quadrature point does.
                element(n + 1:2*n) = ieee_value(1.0_real64, ieee_quiet_nan)
            end if
            call DMPlexVecSetClosure(dm, section, local_residual, cell, element(:2*n), ADD_VALUES, code)
            ierr = int(code, c_int)
            if (ierr /= 0) return
        end do
    end procedure add_nodal_residual

    module procedure add_nodal_jacobian
        DM :: dm
        Vec :: local_state
        Mat :: target_matrix
        PetscSection :: section, global_section
        PetscInt :: cell, c_start, c_end
        PetscScalar :: element(4*MAX_NODES*MAX_NODES)
        PetscErrorCode :: code
        real(real64) :: block(MAX_NODES, 2*MAX_NODES)
        integer(int32) :: n, r, c
        logical :: ok

        call check_installed(self)
        dm%v = transfer(self%nodal%dm, dm%v)
        local_state%v = transfer(local_x, local_state%v)
        target_matrix%v = transfer(matrix, target_matrix%v)
        call DMGetLocalSection(dm, section, code)
        if (code == 0) call DMGetGlobalSection(dm, global_section, code)
        if (code == 0) call DMPlexGetHeightStratum(dm, 0, c_start, c_end, code)
        ierr = int(code, c_int)
        if (ierr /= 0) return
        n = self%nodal%num_basis
        do cell = c_start, c_end - 1
            call element_flux_jacobian(self, dm, section, local_state, cell, block, ok, code)
            ierr = int(code, c_int)
            if (ierr /= 0) return
            if (.not. ok) cycle
            ! Row-major over the closure [T nodes, p nodes]; only the p rows carry the flux.
            element(:4*n*n) = 0.0_real64
            do r = 1, n
                do c = 1, 2*n
                    element((n + r - 1)*2*n + c) = block(r, c)
                end do
            end do
            call DMPlexMatSetClosure(dm, section, global_section, target_matrix, cell, element(:4*n*n), ADD_VALUES, code)
            ierr = int(code, c_int)
            if (ierr /= 0) return
        end do
        call MatAssemblyBegin(target_matrix, MAT_FINAL_ASSEMBLY, code)
        if (code == 0) call MatAssemblyEnd(target_matrix, MAT_FINAL_ASSEMBLY, code)
        ierr = int(code, c_int)
    end procedure add_nodal_jacobian

    !> \(\bar{\mathbf q}_l^K=-\bar k_r\mathbf M\,|K|^{-1}\int_K(\nabla\hat p_l-\rho_l\mathbf g)\),
    !> on the quadrature the residual uses; for P1 and Q1 on an axis-aligned cell
    !> this is the flux at the centroid. Fails with a nonzero `ierr`, or
    !> `ok = .false.` when the closure cannot answer at a node.
    module procedure compute_nodal_cell_flux
        DM :: dm
        Vec :: local
        PetscSection :: section
        PetscErrorCode :: code
        type(type_nodal_cell) :: element
        PetscInt :: point
        real(real64) :: mean(PLANE_DIMENSION), total
        integer(int32) :: q

        call check_installed(self)
        point = cell
        dm%v = transfer(self%nodal%dm, dm%v)
        local%v = transfer(local_state, local%v)
        call DMGetLocalSection(dm, section, code)
        ierr = int(code, c_int)
        if (ierr /= 0) return
        call read_nodal_cell(self, dm, section, local, point, element, ok, code)
        ierr = int(code, c_int)
        if (ierr /= 0 .or. .not. ok) return
        mean = 0.0_real64
        total = 0.0_real64
        do q = 1, self%nodal%num_points
            mean = mean + self%nodal%weights(q)*nodal_driver(self, element, q)
            total = total + self%nodal%weights(q)
        end do
        flux = -element%conductivity*matmul(element%mobility, mean/total)
    end procedure compute_nodal_cell_flux

    !> Read one cell: its physical basis gradients, its material and saturated
    !> mobility, and the closure at every node.
    !>
    !> `ok` is false when the closure could not answer at one of the nodes.
    subroutine read_nodal_cell(self, dm, section, local_state, cell, element, ok, ierr)
        implicit none (type, external)
        class(type_ftcms_physics), intent(inout) :: self
        DM, intent(in) :: dm
        PetscSection, intent(in) :: section
        Vec, intent(in) :: local_state
        PetscInt, intent(in) :: cell
        type(type_nodal_cell), intent(inout) :: element
        logical, intent(inout) :: ok
        PetscErrorCode, intent(inout) :: ierr

        DM :: aux_dm
        Vec :: auxiliary
        PetscSection :: aux_section
        PetscScalar, pointer :: closure(:), aux_raw(:)
        PetscInt :: closure_size, offset
        PetscReal :: v0(PLANE_DIMENSION), jac(PLANE_DIMENSION*PLANE_DIMENSION)
        PetscReal :: inverse_jac(PLANE_DIMENSION*PLANE_DIMENSION), determinant
        type(type_closure_response) :: response
        type(type_closure_tangents) :: tangents
        real(real64) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION), log_mean
        real(real64) :: temperature, pressure, det_mobility
        integer(int32) :: i, q, d, e, n, k

        ok = .false.
        n = self%nodal%num_basis
        call DMPlexComputeCellGeometryAffineFEM(dm, cell, v0, jac, inverse_jac, determinant, ierr)
        if (ierr /= 0) return
        element%jacobian_determinant = abs(determinant)
        ! Physical gradient: d(phi)/dx_d = sum_e d(phi)/d(xi_e) invJ(e, d), invJ row major.
        do q = 1, self%nodal%num_points
            do i = 1, n
                do d = 1, PLANE_DIMENSION
                    element%gradients(d, i, q) = 0.0_real64
                    do e = 1, PLANE_DIMENSION
                        element%gradients(d, i, q) = element%gradients(d, i, q) &
                                                     + self%nodal%gradients(e, i, q) &
                                                     *inverse_jac((e - 1)*PLANE_DIMENSION + d)
                    end do
                end do
            end do
        end do
        ! Material slot and saturated inverse mobility of the cell.
        aux_dm%v = transfer(self%nodal%aux_dm, aux_dm%v)
        auxiliary%v = transfer(self%nodal%auxiliary, auxiliary%v)
        call DMGetLocalSection(aux_dm, aux_section, ierr)
        if (ierr /= 0) return
        call VecGetArrayRead(auxiliary, aux_raw, ierr)
        if (ierr /= 0) return
        call PetscSectionGetFieldOffset(aux_section, cell, AUX_MATERIAL - 1, offset, ierr)
        if (ierr == 0) element%slot = nint(aux_raw(offset + 1), int32)
        if (ierr == 0) call PetscSectionGetFieldOffset(aux_section, cell, AUX_INVERSE_MOBILITY - 1, offset, ierr)
        if (ierr == 0) then
            do k = 1, PLANE_DIMENSION*PLANE_DIMENSION
                inverse_mobility(k) = aux_raw(offset + k)
            end do
        end if
        call VecRestoreArrayRead(auxiliary, aux_raw, ierr)
        if (ierr /= 0) return
        det_mobility = inverse_mobility(1)*inverse_mobility(4) - inverse_mobility(2)*inverse_mobility(3)
        element%mobility(1, 1) = inverse_mobility(4)/det_mobility
        element%mobility(1, 2) = -inverse_mobility(2)/det_mobility
        element%mobility(2, 1) = -inverse_mobility(3)/det_mobility
        element%mobility(2, 2) = inverse_mobility(1)/det_mobility
        ! The nodal unknowns, field-major, and the closure at every node.
        nullify (closure)
        closure_size = 0
        call DMPlexVecGetClosure(dm, section, local_state, cell, closure_size, closure, ierr)
        if (ierr /= 0) return
        log_mean = 0.0_real64
        ok = (closure_size == 2*n)
        do i = 1, n
            if (.not. ok) exit
            temperature = self%temperature_scale*closure(i)
            pressure = self%pressure_scale*closure(n + i)
            ok = .false.
            call self%closure%evaluate(element%slot, temperature, pressure, response, ok, tangents)
            if (.not. ok) then
                call self%note_fault(element%slot, temperature, pressure)
                exit
            end if
            element%liquid(i) = response%liquid_pressure
            element%liquid_dpressure(i) = tangents%dliquid_dpressure
            element%liquid_dtemperature(i) = tangents%dliquid_dtemperature
            element%log_conductivity_dpressure(i) = tangents%dlog_conductivity_dpressure
            element%log_conductivity_dtemperature(i) = tangents%dlog_conductivity_dtemperature
            log_mean = log_mean + log(response%relative_conductivity)
        end do
        call DMPlexVecRestoreClosure(dm, section, local_state, cell, closure_size, closure, ierr)
        if (.not. ok) return
        element%conductivity = exp(log_mean/real(n, real64))
    end subroutine read_nodal_cell

    !> \(\nabla\hat p_l-\rho_l\mathbf g\) at one quadrature point, Pa/m.
    pure function nodal_driver(self, element, q) result(driver)
        implicit none (type, external)
        class(type_ftcms_physics), intent(in) :: self
        type(type_nodal_cell), intent(in) :: element
        integer(int32), intent(in) :: q
        real(real64) :: driver(PLANE_DIMENSION)

        integer(int32) :: i

        driver = -self%density*self%gravity
        do i = 1, self%nodal%num_basis
            driver = driver + element%liquid(i)*element%gradients(:, i, q)
        end do
    end function nodal_driver

    !> The flux rows of one cell:
    !> \(\int_K\bar k_r\mathbf M(\nabla\hat p_l-\rho_l\mathbf g)\cdot\nabla\phi_j\,L/q_{\mathrm{scale}}\).
    subroutine element_flux(self, dm, section, local_state, cell, rows, ok, ierr)
        implicit none (type, external)
        class(type_ftcms_physics), intent(inout) :: self
        DM, intent(in) :: dm
        PetscSection, intent(in) :: section
        Vec, intent(in) :: local_state
        PetscInt, intent(in) :: cell
        real(real64), intent(inout) :: rows(MAX_NODES)
        logical, intent(inout) :: ok
        PetscErrorCode, intent(inout) :: ierr

        type(type_nodal_cell) :: element
        real(real64) :: flow(PLANE_DIMENSION), weight, row_scale
        integer(int32) :: j, q

        rows = 0.0_real64
        call read_nodal_cell(self, dm, section, local_state, cell, element, ok, ierr)
        if (ierr /= 0 .or. .not. ok) return
        row_scale = self%length_scale/self%flux_scale
        do q = 1, self%nodal%num_points
            weight = self%nodal%weights(q)*element%jacobian_determinant*row_scale
            flow = element%conductivity*matmul(element%mobility, nodal_driver(self, element, q))
            do j = 1, self%nodal%num_basis
                rows(j) = rows(j) + weight*dot_product(flow, element%gradients(:, j, q))
            end do
        end do
    end subroutine element_flux

    !> The exact derivative of `element_flux` in the cell's nodal unknowns.
    !>
    !> \[
    !>   \frac{\partial R_j}{\partial u_i}=s_u\int_K\Bigl(\bar k_r\,\mathbf M\,\frac{\partial p_{l,i}}{\partial u_i}
    !>   \nabla\phi_i+\frac{\bar k_r}{n_K}\frac{\partial\ln k_{r,i}}{\partial u_i}\,\mathbf M\mathbf d\Bigr)
    !>   \cdot\nabla\phi_j\,\frac{L}{q_{\mathrm{scale}}},
    !> \]
    !>
    !> with \(u\) the temperature or the pressure of node \(i\) and \(s_u\) its
    !> unit. Columns 1..n are the temperature nodes, n+1..2n the pressure nodes.
    subroutine element_flux_jacobian(self, dm, section, local_state, cell, block, ok, ierr)
        implicit none (type, external)
        class(type_ftcms_physics), intent(inout) :: self
        DM, intent(in) :: dm
        PetscSection, intent(in) :: section
        Vec, intent(in) :: local_state
        PetscInt, intent(in) :: cell
        real(real64), intent(inout) :: block(MAX_NODES, 2*MAX_NODES)
        logical, intent(inout) :: ok
        PetscErrorCode, intent(inout) :: ierr

        type(type_nodal_cell) :: element
        real(real64) :: driven(PLANE_DIMENSION), along(PLANE_DIMENSION), weight, mean_share, row_scale
        integer(int32) :: i, j, q, n

        block = 0.0_real64
        call read_nodal_cell(self, dm, section, local_state, cell, element, ok, ierr)
        if (ierr /= 0 .or. .not. ok) return
        n = self%nodal%num_basis
        row_scale = self%length_scale/self%flux_scale
        mean_share = element%conductivity/real(n, real64)
        do q = 1, self%nodal%num_points
            weight = self%nodal%weights(q)*element%jacobian_determinant*row_scale
            driven = matmul(element%mobility, nodal_driver(self, element, q))
            do i = 1, n
                along = element%conductivity*matmul(element%mobility, element%gradients(:, i, q))
                do j = 1, n
                    block(j, i) = block(j, i) + weight*self%temperature_scale &
                                  *dot_product(element%liquid_dtemperature(i)*along &
                                               + mean_share*element%log_conductivity_dtemperature(i)*driven, &
                                               element%gradients(:, j, q))
                    block(j, n + i) = block(j, n + i) + weight*self%pressure_scale &
                                      *dot_product(element%liquid_dpressure(i)*along &
                                                   + mean_share*element%log_conductivity_dpressure(i)*driven, &
                                                   element%gradients(:, j, q))
                end do
            end do
        end do
    end subroutine element_flux_jacobian

    !> Refuse to evaluate the flux before it is installed.
    subroutine check_installed(self)
        implicit none (type, external)
        class(type_ftcms_physics), intent(in) :: self

        if (.not. self%nodal%active) error stop "The nodal flux is evaluated before it is installed"
    end subroutine check_installed

end submodule ftcms_nodal_flux
