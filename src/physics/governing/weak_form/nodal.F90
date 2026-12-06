!> The primal water flux with a nodal liquid pressure.
!>
!> The same primal row as `weak_form_lagrange`, with the two choices the CG
!> code of this repository makes for the Darcy term:
!>
!> \[
!>   \mathbf q_l^K=-\bar k_r^K\,\mathbf M\Bigl(\sum_i p_l(T_i,p_{w,i})\nabla\phi_i-\rho_l\mathbf g\Bigr),
!>   \qquad
!>   \bar k_r^K=\exp\Bigl(\frac{\sum_iw_i\ln k_r(T_i,p_{w,i})}{\sum_iw_i}\Bigr).
!> \]
!>
!> The liquid pressure is evaluated at the nodes and interpolated, so its
!> gradient is that of a continuous function of the nodal unknowns and not the
!> chain rule \(p_{l,p}\nabla p_w+p_{l,T}\nabla T\) at a quadrature point. The
!> element conductivity is the geometric mean of the nodal values weighted by the
!> quadrature at the nodes, \(w_i\propto\int_{\hat K}\hat\phi_i\) on the reference
!> cell: equal weights at the vertices of degree one. Positive weights keep it
!> within the nodal values across a freezing front.
!>
!> ## How it reaches the solver
!>
!> The integrands of a quadrature point never see the nodal values, so this term
!> is added to the cell as a whole, in the assembly's cell loop. With the element
!> conductivity outside the integral, the mesh and the material decide
!>
!> \[
!>   K_{ji}=\int_K\nabla\phi_j\cdot\mathbf M\nabla\phi_i,\qquad
!>   b_j=\int_K\nabla\phi_j\cdot\mathbf M\rho_l\mathbf g,
!> \]
!>
!> which are integrated once per cell and kept, and a row is
!> \(\bar k_r^K(\sum_iK_{ji}p_{l,i}-b_j)\). The storage terms and the conducted heat
!> stay in the integrands. The heat the liquid carries, \((C_l\mathbf q_l^K\cdot\nabla
!> T,w)\), takes this \(\mathbf q_l^K\) at the cell's quadrature points, so the heat
!> row carries the water the water row moves. The Jacobian is exact in the nodal
!> unknowns, \(C_l\) lagged, so the solver is the same Newton iteration as for the
!> mixed form.
!>
!> Every (material, node) a cell holds owns one closure point, so the cells
!> around a node share its evaluation, and a Jacobian continues from the phase
!> split its residual solved there. Only the flow part is ever evaluated.
module physics_governing_weak_form_nodal
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use :: physics_governing_weak_form_closure, only: type_closure, type_closure_fault, type_closure_point
    use :: core_constants_ids, only: CLOSURE_CONDUCTIVITY, CLOSURE_COUNT, CLOSURE_LIQUID_PRESSURE, &
            tangent_pressure, tangent_temperature
    implicit none (type, external)
    private

    public :: type_nodal_flux

    !> The Darcy term of a nodal Lagrange pressure, as the mesh and the materials decide it.
    type :: type_nodal_flux
        private
        !> Nodes of each cell: those of its Lagrange element.
        integer(int32), allocatable :: num_basis(:)
        !> Material slot of each cell, and the closure point of each of its nodes at (i, cell).
        integer(int32), allocatable :: slot(:)
        integer(int32), allocatable :: node(:, :)
        !> \(w_i\) at (i, cell), relative to the largest of the cell.
        real(real64), allocatable :: weight(:, :)
        !> \(K_{ji}\) at (j, i, cell) and \(b_j\) at (j, cell).
        real(real64), allocatable :: matrix(:, :, :)
        real(real64), allocatable :: load(:, :)
        !> \(\mathbf M\) at (:, :, cell), and \(\rho_l\mathbf g\), in the dimension of the cells.
        real(real64), allocatable :: mobility(:, :, :)
        real(real64), allocatable :: body_force(:)
        !> The closure at every (material slot, vertex) a cell holds.
        type(type_closure_point), allocatable :: nodes(:)
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self), non_overridable :: initialize => initialize_nodal_flux
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self), non_overridable :: integrate_cell
        procedure, public, pass(self), non_overridable :: evaluate => evaluate_nodes
        procedure, public, pass(self), non_overridable :: compute_rows
        procedure, public, pass(self), non_overridable :: compute_flux
        procedure, public, pass(self), non_overridable :: compute_flux_slopes
        procedure, public, pass(self), non_overridable :: add_jacobian => add_row_slopes
        ! ---- Getter ----
        procedure, public, pass(self), non_overridable :: get_num_basis
    end type type_nodal_flux

contains

    !> Size the term to the mesh, with nothing integrated. \(O(N_K n_K^2)\) memory.
    subroutine initialize_nodal_flux(self, dimension, num_cells, num_nodes, max_cell_nodes)
        implicit none (type, external)
        class(type_nodal_flux), intent(inout) :: self
        !> Of the cells.
        integer(int32), intent(in) :: dimension
        !> Local cells.
        integer(int32), intent(in) :: num_cells
        !> How many (material slot, node) pairs the local cells hold.
        integer(int32), intent(in) :: num_nodes
        !> The most nodes a cell has.
        integer(int32), intent(in) :: max_cell_nodes

        allocate (self%num_basis(num_cells), source=0_int32)
        allocate (self%slot(num_cells), source=0_int32)
        allocate (self%node(max_cell_nodes, num_cells), source=0_int32)
        allocate (self%weight(max_cell_nodes, num_cells), source=0.0_real64)
        allocate (self%matrix(max_cell_nodes, max_cell_nodes, num_cells), source=0.0_real64)
        allocate (self%load(max_cell_nodes, num_cells), source=0.0_real64)
        allocate (self%mobility(dimension, dimension, num_cells), source=0.0_real64)
        allocate (self%body_force(dimension), source=0.0_real64)
        allocate (self%nodes(num_nodes))
    end subroutine initialize_nodal_flux

    !> Integrate \(K_{ji}\) and \(b_j\) of one cell from its geometry. Costs \(O(N_q n_K^2)\).
    !>
    !> Fails by `error stop` on a cell of more nodes than the term holds, or of a weight
    !> that is not positive.
    subroutine integrate_cell(self, cell, slot, nodes, weights, mobility, body_force, measures, gradients)
        implicit none (type, external)
        class(type_nodal_flux), intent(inout) :: self
        !> Ordinal of the cell among the local ones, from 1.
        integer(int32), intent(in) :: cell
        !> Its material slot, and its nodes as (material slot, node) ordinals.
        integer(int32), intent(in) :: slot
        integer(int32), intent(in) :: nodes(:)
        !> \(\int_{\hat K}\hat\phi_i\) of each node, in any unit.
        real(real64), intent(in) :: weights(:)
        !> \(\mathbf M\), and \(\rho_l\mathbf g\), in the dimension of the cells.
        real(real64), intent(in) :: mobility(:, :)
        real(real64), intent(in) :: body_force(:)
        !> \(w_q|\det J|\) of each quadrature point, and \(\partial\phi_i/\partial x_d\) at (d, i, q).
        real(real64), intent(in) :: measures(:)
        real(real64), intent(in) :: gradients(:, :, :)

        real(real64) :: driven(size(body_force))
        integer(int32) :: i, j, n, q

        n = size(nodes, kind=int32)
        if (n > size(self%node, 1)) error stop "A cell has more nodes than the nodal flux was sized for"
        if (any(weights <= 0.0_real64)) error stop "The nodal flux needs nodes of positive weights"
        self%num_basis(cell) = n
        self%slot(cell) = slot
        self%node(:n, cell) = nodes
        self%weight(:n, cell) = weights/maxval(weights)
        self%mobility(:, :, cell) = mobility
        self%body_force(:) = body_force
        do q = 1, size(measures, kind=int32)
            do i = 1, n
                driven = measures(q)*matmul(mobility, gradients(:, i, q))
                do j = 1, n
                    self%matrix(j, i, cell) = self%matrix(j, i, cell) + dot_product(gradients(:, j, q), driven)
                end do
                self%load(i, cell) = self%load(i, cell) + dot_product(driven, body_force)
            end do
        end do
    end subroutine integrate_cell

    !> \(\bar k_r^K\) of one cell and, at each of its nodes, the closure.
    !>
    !> Costs \(n_K\) closure evaluations, or nothing at a node that already holds
    !> the state. Records a fault and fails with `ok = .false.` when the closure
    !> cannot answer at a node.
    pure subroutine evaluate_nodes(self, closure, cell, temperature, pressure, with_tangents, conductivity, liquid, slopes, &
                                   fault, ok)
        implicit none (type, external)
        class(type_nodal_flux), intent(inout) :: self
        class(type_closure), intent(inout) :: closure
        integer(int32), intent(in) :: cell
        !> Temperature, C, and pore pressure, Pa, at each node.
        real(real64), intent(in) :: temperature(:)
        real(real64), intent(in) :: pressure(:)
        logical, intent(in) :: with_tangents
        !> \(\bar k_r^K\) and \(p_l\) at each node.
        real(real64), intent(inout) :: conductivity
        real(real64), intent(inout) :: liquid(:)
        !> The closure's slopes at each node, when asked for.
        real(real64), intent(inout) :: slopes(:, :, :)
        type(type_closure_fault), intent(inout) :: fault
        logical, intent(inout) :: ok

        real(real64) :: values(CLOSURE_COUNT), log_mean
        logical :: flow(CLOSURE_COUNT)
        integer(int32) :: i

        flow = .false.
        flow(CLOSURE_CONDUCTIVITY) = .true.
        log_mean = 0.0_real64
        do i = 1, self%num_basis(cell)
            call closure%evaluate(self%nodes(self%node(i, cell)), self%slot(cell), temperature(i), pressure(i), flow, &
                                  with_tangents, values, slopes(:, :, i), ok)
            if (.not. ok) then
                call fault%note(self%slot(cell), temperature(i), pressure(i))
                return
            end if
            liquid(i) = values(CLOSURE_LIQUID_PRESSURE)
            log_mean = log_mean + self%weight(i, cell)*log(values(CLOSURE_CONDUCTIVITY))
        end do
        conductivity = exp(log_mean/sum(self%weight(:self%num_basis(cell), cell)))
    end subroutine evaluate_nodes

    !> \(\sum_iK_{ji}p_{l,i}-b_j\) of every node \(j\) of one cell. Costs \(O(n_K^2)\).
    pure function compute_rows(self, cell, liquid) result(rows)
        implicit none (type, external)
        class(type_nodal_flux), intent(in) :: self
        integer(int32), intent(in) :: cell
        real(real64), intent(in) :: liquid(:)
        real(real64) :: rows(self%num_basis(cell))

        integer(int32) :: i, n

        n = self%num_basis(cell)
        rows = 0.0_real64
        do i = 1, n
            rows = rows + self%matrix(:n, i, cell)*liquid(i)
        end do
        rows = rows - self%load(:n, cell)
    end function compute_rows

    !> \(\mathbf q_l^K=-\bar k_r^K\mathbf M(\sum_ip_{l,i}\nabla\phi_i-\rho_l\mathbf g)\) at one point of a cell, m/s.
    !> Costs \(O(n_K)\).
    pure function compute_flux(self, cell, conductivity, liquid, gradients) result(flux)
        implicit none (type, external)
        class(type_nodal_flux), intent(in) :: self
        integer(int32), intent(in) :: cell
        !> \(\bar k_r^K\), and \(p_l\) at each node.
        real(real64), intent(in) :: conductivity
        real(real64), intent(in) :: liquid(:)
        !> \(\partial\phi_i/\partial x_d\) at (d, i), at the point.
        real(real64), intent(in) :: gradients(:, :)
        real(real64) :: flux(size(gradients, 1))

        flux = -conductivity*matmul(self%mobility(:, :, cell), matmul(gradients, liquid) - self%body_force)
    end function compute_flux

    !> \(\partial\mathbf q_l^K/\partial u_i=\frac{w_i}{\sum_lw_l}\frac{\partial\ln k_{r,i}}{\partial u_i}\mathbf q_l^K
    !> -\bar k_r^K\frac{\partial p_{l,i}}{\partial u_i}\mathbf M\nabla\phi_i\) at one point of a cell, at (d, i, t)
    !> for \(u\) the temperature or the pressure of node \(i\) as tangent \(t\) numbers them. Costs \(O(n_K)\).
    pure function compute_flux_slopes(self, cell, conductivity, flux, slopes, gradients) result(flux_slopes)
        implicit none (type, external)
        class(type_nodal_flux), intent(in) :: self
        integer(int32), intent(in) :: cell
        !> \(\bar k_r^K\) and \(\mathbf q_l^K\) at the point.
        real(real64), intent(in) :: conductivity
        real(real64), intent(in) :: flux(:)
        !> The closure's slopes at each node.
        real(real64), intent(in) :: slopes(:, :, :)
        !> \(\partial\phi_i/\partial x_d\) at (d, i), at the point.
        real(real64), intent(in) :: gradients(:, :)
        real(real64) :: flux_slopes(size(gradients, 1), size(gradients, 2), 2)

        real(real64) :: total
        integer(int32) :: i, t

        total = sum(self%weight(:self%num_basis(cell), cell))
        do t = 1, 2
            do i = 1, self%num_basis(cell)
                flux_slopes(:, i, t) = self%weight(i, cell)/total*slopes(t, CLOSURE_CONDUCTIVITY, i)*flux &
                                       - conductivity*slopes(t, CLOSURE_LIQUID_PRESSURE, i) &
                                       *matmul(self%mobility(:, :, cell), gradients(:, i))
            end do
        end do
    end function compute_flux_slopes

    !> The exact derivative of \(s\,(\sum_iK_{ji}p_{l,i}-b_j)\), \(s\propto\bar k_r^K\), in the nodal unknowns,
    !> \[
    !>   \frac{\partial R_j}{\partial u_i}=s_u\Bigl(s\,K_{ji}\frac{\partial p_{l,i}}{\partial u_i}
    !>   +\frac{s\,w_i}{\sum_lw_l}\frac{\partial\ln k_{r,i}}{\partial u_i}\bigl(\textstyle\sum_lK_{jl}p_{l,l}-b_j\bigr)\Bigr),
    !> \]
    !> with \(u\) the temperature or the pressure of node \(i\) and \(s_u\) its unit. Costs \(O(n_K^2)\).
    pure subroutine add_row_slopes(self, cell, scale, rows, slopes, temperature_scale, pressure_scale, element)
        implicit none (type, external)
        class(type_nodal_flux), intent(in) :: self
        integer(int32), intent(in) :: cell
        !> \(s\).
        real(real64), intent(in) :: scale
        !> What `compute_rows` gives, and the closure's slopes at each node.
        real(real64), intent(in) :: rows(:)
        real(real64), intent(in) :: slopes(:, :, :)
        !> \(s_u\) of the temperature and of the pressure.
        real(real64), intent(in) :: temperature_scale
        real(real64), intent(in) :: pressure_scale
        !> Element matrix by rows, the temperature's dofs before the pressure's.
        real(real64), intent(inout) :: element(:)

        real(real64) :: share, total
        integer(int32) :: i, j, n, row

        n = self%num_basis(cell)
        total = sum(self%weight(:n, cell))
        do j = 1, n
            row = (n + j - 1)*2*n
            do i = 1, n
                share = scale*self%weight(i, cell)/total
                element(row + i) = element(row + i) + temperature_scale &
                                   *(scale*self%matrix(j, i, cell)*slopes(tangent_temperature, CLOSURE_LIQUID_PRESSURE, i) &
                                     + share*slopes(tangent_temperature, CLOSURE_CONDUCTIVITY, i)*rows(j))
                element(row + n + i) = element(row + n + i) + pressure_scale &
                                       *(scale*self%matrix(j, i, cell)*slopes(tangent_pressure, CLOSURE_LIQUID_PRESSURE, i) &
                                         + share*slopes(tangent_pressure, CLOSURE_CONDUCTIVITY, i)*rows(j))
            end do
        end do
    end subroutine add_row_slopes

    !> Nodes of one cell.
    pure function get_num_basis(self, cell) result(count)
        implicit none (type, external)
        class(type_nodal_flux), intent(in) :: self
        integer(int32), intent(in) :: cell
        integer(int32) :: count

        count = self%num_basis(cell)
    end function get_num_basis

end module physics_governing_weak_form_nodal
