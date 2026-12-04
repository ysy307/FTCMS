!> The nodal Darcy term of the weak form, in the units of its unknowns and rows.
submodule(physics_governing_weak_form) weak_form_nodal
    implicit none (type, external)

contains

    module procedure install_nodal_flux
        if (allocated(self%nodal)) deallocate (self%nodal)
        allocate (self%nodal)
        call self%nodal%initialize(num_cells, num_nodes, max_cell_nodes)
    end procedure install_nodal_flux

    module procedure integrate_nodal_cell
        call self%nodal%integrate_cell(cell, slot, nodes, weights, mobility_of(inverse_mobility), &
                                       layout%density*layout%gravity, measures, gradients)
    end procedure integrate_nodal_cell

    !> The closure at the nodes of one cell, from its dofs.
    subroutine evaluate_cell_nodes(self, layout, cell, coefficients, with_tangents, conductivity, liquid, slopes, ok)
        implicit none (type, external)
        class(type_closure_evaluator), intent(inout) :: self
        class(type_law_layout), intent(in) :: layout
        integer(int32), intent(in) :: cell
        !> The temperature's nodes, then the pressure's.
        real(real64), intent(in) :: coefficients(:)
        logical, intent(in) :: with_tangents
        real(real64), intent(inout) :: conductivity
        !> \(p_l\) and the closure's slopes at each node.
        real(real64), intent(inout) :: liquid(:)
        real(real64), intent(inout) :: slopes(:, :, :)
        logical, intent(inout) :: ok

        integer(int32) :: n

        n = self%nodal%get_num_basis(cell)
        if (size(coefficients) /= 2*n) error stop "The nodal flux needs a temperature and a pressure at every node"
        call self%nodal%evaluate(self%closure, cell, layout%forms(tangent_temperature)%potential_scale*coefficients(:n), &
                                 layout%forms(tangent_pressure)%potential_scale*coefficients(n + 1:), with_tangents, &
                                 conductivity, liquid, slopes, self%fault, ok)
    end subroutine evaluate_cell_nodes

    !> The flux rows \(\bar k_r^K(\sum_iK_{ji}p_{l,i}-b_j)L/q_\mathrm{scale}\) of one cell.
    module procedure add_cell_residual
        real(real64) :: conductivity, liquid(size(coefficients)/2), slopes(2, CLOSURE_SLOPES_COUNT, size(coefficients)/2)
        integer(int32) :: n

        if (.not. allocated(self%nodal)) return
        call evaluate_cell_nodes(self, layout, cell, coefficients, .false., conductivity, liquid, slopes, ok)
        if (.not. ok) return
        n = size(liquid, kind=int32)
        element(n + 1:2*n) = element(n + 1:2*n) &
                             + (conductivity*layout%forms(tangent_pressure)%row_scale)*self%nodal%compute_rows(cell, liquid)
    end procedure add_cell_residual

    module procedure add_cell_jacobian
        real(real64) :: conductivity, liquid(size(coefficients)/2), slopes(2, CLOSURE_SLOPES_COUNT, size(coefficients)/2)

        if (.not. allocated(self%nodal)) return
        call evaluate_cell_nodes(self, layout, cell, coefficients, .true., conductivity, liquid, slopes, ok)
        if (.not. ok) return
        call self%nodal%add_jacobian(cell, conductivity*layout%forms(tangent_pressure)%row_scale, &
                                     self%nodal%compute_rows(cell, liquid), slopes, &
                                     layout%forms(tangent_temperature)%potential_scale, &
                                     layout%forms(tangent_pressure)%potential_scale, element)
    end procedure add_cell_jacobian

    !> \(\bar{\mathbf q}_l^K=-\bar k_r\mathbf M\,|K|^{-1}\int_K(\nabla\hat p_l-\rho_l\mathbf g)\),
    !> on the quadrature the residual uses; for P1 and Q1 on an axis-aligned cell
    !> this is the flux at the centroid. Fails with `ok = .false.` when the closure
    !> cannot answer at a node.
    module procedure compute_nodal_cell_flux
        real(real64) :: liquid(size(coefficients)/2), conductivity, slopes(2, CLOSURE_SLOPES_COUNT, size(coefficients)/2)
        real(real64) :: mean(PLANE_DIMENSION), driver(PLANE_DIMENSION)
        integer(int32) :: i, q

        if (.not. allocated(self%nodal)) error stop "The nodal flux is evaluated before it is installed"
        call evaluate_cell_nodes(self, layout, cell, coefficients, .false., conductivity, liquid, slopes, ok)
        if (.not. ok) return
        mean = 0.0_real64
        do q = 1, size(measures, kind=int32)
            driver = -layout%density*layout%gravity
            do i = 1, size(liquid, kind=int32)
                driver = driver + liquid(i)*gradients(:, i, q)
            end do
            mean = mean + measures(q)*driver
        end do
        flux = -conductivity*matmul(mobility_of(inverse_mobility), mean/sum(measures))
    end procedure compute_nodal_cell_flux

end submodule weak_form_nodal
