!> The nodal Darcy term of the weak form, and the heat its flux carries, in the units of its unknowns and rows.
submodule(physics_governing_weak_form) weak_form_nodal
    implicit none (type, external)

contains

    module procedure install_nodal_flux
        if (allocated(self%nodal)) deallocate (self%nodal)
        allocate (self%nodal)
        call self%nodal%initialize(dimension, num_cells, num_nodes, max_cell_nodes)
    end procedure install_nodal_flux

    module procedure integrate_nodal_cell
        real(real64) :: mobility(MAX_DIMENSION, MAX_DIMENSION)

        mobility = mobility_of(inverse_mobility, layout%dimension)
        associate (n => layout%dimension)
            call self%nodal%integrate_cell(cell, slot, nodes, weights, mobility(:n, :n), layout%density*layout%gravity(:n), &
                                           measures, gradients)
        end associate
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

    !> The flux rows \(\bar k_r^K(\sum_iK_{ji}p_{l,i}-b_j)L/q_\mathrm{scale}\) of one cell, and the heat its flux carries.
    module procedure add_cell_residual
        real(real64) :: conductivity, liquid(size(coefficients)/2), slopes(2, CLOSURE_SLOPES_COUNT, size(coefficients)/2)
        integer(int32) :: n

        if (.not. allocated(self%nodal)) return
        call evaluate_cell_nodes(self, layout, cell, coefficients, .false., conductivity, liquid, slopes, ok)
        if (.not. ok) return
        n = size(liquid, kind=int32)
        element(n + 1:2*n) = element(n + 1:2*n) &
                             + (conductivity*layout%forms(tangent_pressure)%row_scale)*self%nodal%compute_rows(cell, liquid)
        if (layout%carried_by_nodes) then
            call add_carried_rows(self, layout, cell, coefficients(:n), values(1, :n, :), gradients(:, 1, :n, :), measures, &
                                  conductivity, liquid, element(:n), ok)
        end if
    end procedure add_cell_residual

    module procedure add_cell_jacobian
        real(real64) :: conductivity, liquid(size(coefficients)/2), slopes(2, CLOSURE_SLOPES_COUNT, size(coefficients)/2)
        integer(int32) :: n

        if (.not. allocated(self%nodal)) return
        call evaluate_cell_nodes(self, layout, cell, coefficients, .true., conductivity, liquid, slopes, ok)
        if (.not. ok) return
        call self%nodal%add_jacobian(cell, conductivity*layout%forms(tangent_pressure)%row_scale, &
                                     self%nodal%compute_rows(cell, liquid), slopes, &
                                     layout%forms(tangent_temperature)%potential_scale, &
                                     layout%forms(tangent_pressure)%potential_scale, element)
        n = size(liquid, kind=int32)
        if (layout%carried_by_nodes) then
            call add_carried_slopes(self, layout, cell, coefficients(:n), values(1, :n, :), gradients(:, 1, :n, :), measures, &
                                    conductivity, liquid, slopes, element, ok)
        end if
    end procedure add_cell_jacobian

    !> \(\sum_qw_q\det J_q\,\phi_j(x_q)\,C_l\,\mathbf q_l^K\cdot\nabla T_h\) into the temperature's rows,
    !> \(C_l\) as each quadrature point holds it. Costs \(O(N_q n_K)\).
    subroutine add_carried_rows(self, layout, cell, temperatures, values, gradients, measures, conductivity, liquid, rows, ok)
        implicit none (type, external)
        class(type_closure_evaluator), intent(inout) :: self
        class(type_law_layout), intent(in) :: layout
        integer(int32), intent(in) :: cell
        !> The temperature at each node, in units of the unknowns.
        real(real64), intent(in) :: temperatures(:)
        !> \(\phi_i\) at (i, q), \(\partial\phi_i/\partial x_d\) at (d, i, q) and \(w_q\det J_q\) at q.
        real(real64), intent(in) :: values(:, :)
        real(real64), intent(in) :: gradients(:, :, :)
        real(real64), intent(in) :: measures(:)
        !> \(\bar k_r^K\), and \(p_l\) at each node.
        real(real64), intent(in) :: conductivity
        real(real64), intent(in) :: liquid(:)
        real(real64), intent(inout) :: rows(:)
        logical, intent(inout) :: ok

        real(real64) :: capacity, flux(size(gradients, 1)), temperature_gradient(size(gradients, 1))
        integer(int32) :: q

        do q = 1, size(measures, kind=int32)
            call read_carried(self, layout, cell, q, temperatures, gradients(:, :, q), conductivity, liquid, capacity, flux, &
                              temperature_gradient, ok)
            if (.not. ok) return
            rows = rows + (measures(q)*capacity*dot_product(flux, temperature_gradient) &
                           *layout%forms(tangent_temperature)%row_scale)*values(:, q)
        end do
    end subroutine add_carried_rows

    !> The exact derivative of `add_carried_rows` in the nodal unknowns, \(C_l\) lagged,
    !> \[
    !>   \frac{\partial R_j}{\partial u_i}=\sum_qw_q\det J_q\,\phi_jC_l\Bigl(\frac{\partial\mathbf q_l^K}{\partial u_i}
    !>   \cdot\nabla T_h+\delta_{uT}\,\mathbf q_l^K\cdot\nabla\phi_i\Bigr).
    !> \]
    !> Costs \(O(N_q n_K^2)\).
    subroutine add_carried_slopes(self, layout, cell, temperatures, values, gradients, measures, conductivity, liquid, slopes, &
                                  element, ok)
        implicit none (type, external)
        class(type_closure_evaluator), intent(inout) :: self
        class(type_law_layout), intent(in) :: layout
        integer(int32), intent(in) :: cell
        !> As `add_carried_rows` has them.
        real(real64), intent(in) :: temperatures(:)
        real(real64), intent(in) :: values(:, :)
        real(real64), intent(in) :: gradients(:, :, :)
        real(real64), intent(in) :: measures(:)
        real(real64), intent(in) :: conductivity
        real(real64), intent(in) :: liquid(:)
        !> The closure's slopes at each node.
        real(real64), intent(in) :: slopes(:, :, :)
        !> Element matrix by rows, the temperature's dofs before the pressure's.
        real(real64), intent(inout) :: element(:)
        logical, intent(inout) :: ok

        real(real64) :: capacity, flux(size(gradients, 1)), temperature_gradient(size(gradients, 1))
        real(real64) :: flux_slopes(size(gradients, 1), size(liquid), 2), weight
        integer(int32) :: i, j, n, q, row

        n = size(liquid, kind=int32)
        associate (heat => layout%forms(tangent_temperature), water => layout%forms(tangent_pressure))
            do q = 1, size(measures, kind=int32)
                call read_carried(self, layout, cell, q, temperatures, gradients(:, :, q), conductivity, liquid, capacity, &
                                  flux, temperature_gradient, ok)
                if (.not. ok) return
                flux_slopes = self%nodal%compute_flux_slopes(cell, conductivity, flux, slopes, gradients(:, :, q))
                do j = 1, n
                    weight = measures(q)*capacity*heat%row_scale*values(j, q)
                    row = (j - 1)*2*n
                    do i = 1, n
                        element(row + i) = element(row + i) + weight*heat%potential_scale &
                                           *(dot_product(flux, gradients(:, i, q)) &
                                             + dot_product(flux_slopes(:, i, tangent_temperature), temperature_gradient))
                        element(row + n + i) = element(row + n + i) + weight*water%potential_scale &
                                               *dot_product(flux_slopes(:, i, tangent_pressure), temperature_gradient)
                    end do
                end do
            end do
        end associate
    end subroutine add_carried_slopes

    !> \(C_l\), \(\mathbf q_l^K\) and \(\nabla T_h\) at one quadrature point of a cell.
    !>
    !> \(C_l\) is the one the point's integrands evaluated, which the assembly asks
    !> for before the cell; fails with `ok = .false.` where the point holds none.
    subroutine read_carried(self, layout, cell, point, temperatures, gradients, conductivity, liquid, capacity, flux, &
                            temperature_gradient, ok)
        implicit none (type, external)
        class(type_closure_evaluator), intent(in) :: self
        class(type_law_layout), intent(in) :: layout
        integer(int32), intent(in) :: cell
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: temperatures(:)
        !> \(\partial\phi_i/\partial x_d\) at (d, i), at the point.
        real(real64), intent(in) :: gradients(:, :)
        real(real64), intent(in) :: conductivity
        real(real64), intent(in) :: liquid(:)
        real(real64), intent(inout) :: capacity
        real(real64), intent(inout) :: flux(:)
        real(real64), intent(inout) :: temperature_gradient(:)
        logical, intent(inout) :: ok

        call self%points(point, cell)%read_value(CLOSURE_CARRIED, capacity, ok)
        flux = self%nodal%compute_flux(cell, conductivity, liquid, gradients)
        temperature_gradient = layout%forms(tangent_temperature)%potential_scale*matmul(gradients, temperatures)
    end subroutine read_carried

    !> \(\bar{\mathbf q}_l^K=|K|^{-1}\int_K\mathbf q_l^K\), on the quadrature the residual uses; for P1 and Q1 on an
    !> axis-aligned cell this is the flux at the centroid. Fails with `ok = .false.` when the closure
    !> cannot answer at a node.
    module procedure compute_nodal_cell_flux
        real(real64) :: liquid(size(coefficients)/2), conductivity, slopes(2, CLOSURE_SLOPES_COUNT, size(coefficients)/2)
        integer(int32) :: q

        if (.not. allocated(self%nodal)) error stop "The nodal flux is evaluated before it is installed"
        call evaluate_cell_nodes(self, layout, cell, coefficients, .false., conductivity, liquid, slopes, ok)
        if (.not. ok) return
        flux = 0.0_real64
        associate (n => size(gradients, 1))
            do q = 1, size(measures, kind=int32)
                flux(:n) = flux(:n) + measures(q)*self%nodal%compute_flux(cell, conductivity, liquid, gradients(:, :, q))
            end do
        end associate
        flux = flux/sum(measures)
    end procedure compute_nodal_cell_flux

end submodule weak_form_nodal
