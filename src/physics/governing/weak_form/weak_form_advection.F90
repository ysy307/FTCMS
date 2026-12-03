!> Sensible heat carried by the liquid flux.
!>
!> \[
!>   R_T(w)\mathrel{+}=\bigl(C_l\,\mathbf q_l\cdot\nabla T,\ w\bigr),
!>   \qquad C_l=\rho_w c_w,
!> \]
!>
!> the advective form of the legacy heat row. \(\nabla T\) is the one the form of
!> the heat law gives, and the flux the one the form of the water law does: the
!> unknown where it is one, and for a Lagrange pressure Darcy's law,
!> \[
!>   \mathbf q_l=-k_r\,\Lambda\Bigl(\frac{\partial p_l}{\partial p_w}\nabla p_w
!>   +\frac{\partial p_l}{\partial T}\nabla T-\rho_l\mathbf g\Bigr),
!> \]
!> evaluated at the quadrature point. A `nodal` water field uses the same
!> pointwise flux here: its element-mean conductivity enters the water row only.
!>
!> The Jacobian carries the dependence on both gradients and on a flux unknown.
!> In a heat row that also holds the conduction, the dependence of Darcy's flux on
!> the state is not differentiated: it is second order in the advection, which is
!> small against conduction in these soils. A heat law with a flux has no conduction
!> in that row for it to be small against, and it is. \(C_l\) is lagged always.
submodule(physics_governing_weak_form) weak_form_advection
    implicit none (type, external)

contains

    pure module subroutine add_advection_residual(self, state, f0)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: self
        type(type_point_state), intent(in) :: state
        real(real64), intent(inout) :: f0(:)

        type(type_advection_point) :: point

        call read_advection_point(self, state, point)
        associate (heat => self%forms(tangent_temperature))
            f0(heat%potential) = f0(heat%potential) &
                                 + point%capacity*dot_product(point%flux, state%gradients(:, tangent_temperature))*heat%row_scale
        end associate
    end subroutine add_advection_residual

    !> \(\partial f_0/\partial(\nabla T)=C_l(\mathbf q_l+(\partial\mathbf q_l/\partial\nabla T)^T\nabla T)\),
    !> and \(\partial f_0/\partial\mathbf q_l=C_l\nabla T\) of a flux unknown or
    !> \(\partial f_0/\partial(\nabla p_w)=C_l(\partial\mathbf q_l/\partial\nabla p_w)^T\nabla T\).
    pure module subroutine add_advection_jacobian(self, state, g0, g1)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: self
        type(type_point_state), intent(in) :: state
        real(real64), intent(inout) :: g0(:, :)
        real(real64), intent(inout) :: g1(:, :, :)

        type(type_advection_point) :: point
        real(real64) :: weight
        integer(int32) :: d, w

        call read_advection_point(self, state, point)
        associate (heat => self%forms(tangent_temperature), water => self%forms(tangent_pressure), &
                   gradient => state%gradients(:, tangent_temperature))
            weight = point%capacity*heat%row_scale
            call add_gradient_slope(self, tangent_temperature, state, &
                                    weight*(point%flux + matmul(gradient, point%slopes(:, :, tangent_temperature))), g0, g1)
            if (water%flux == 0) then
                call add_gradient_slope(self, tangent_pressure, state, &
                                        weight*matmul(gradient, point%slopes(:, :, tangent_pressure)), g0, g1)
                if (heat%flux == 0) return
                do w = 1, size(self%forms, kind=int32)
                    g0(heat%potential, self%forms(w)%potential) = g0(heat%potential, self%forms(w)%potential) &
                        + weight*self%forms(w)%potential_scale*dot_product(gradient, point%state_slopes(:, w))
                end do
                return
            end if
            do d = 1, PLANE_DIMENSION
                g0(heat%potential, water%flux + d - 1) = g0(heat%potential, water%flux + d - 1) &
                                                         + weight*gradient(d)*water%flux_scale
            end do
        end associate
    end subroutine add_advection_jacobian

    !> Add what the heat row's \(f_0\) gets from \(\nabla v\), given its slope in it.
    pure subroutine add_gradient_slope(self, w, state, slope, g0, g1)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: self
        !> The law whose potential is \(v\).
        integer(int32), intent(in) :: w
        type(type_point_state), intent(in) :: state
        real(real64), intent(in) :: slope(PLANE_DIMENSION)
        real(real64), intent(inout) :: g0(:, :)
        real(real64), intent(inout) :: g1(:, :, :)

        type(type_gradient_slopes) :: gradient
        integer(int32) :: d, x, row

        row = self%forms(tangent_temperature)%potential
        call self%compute_point_gradient_slopes(w, state, gradient)
        if (gradient%by_gradient) then
            g1(:, row, gradient%component) = g1(:, row, gradient%component) + gradient%weight*slope
            return
        end if
        do d = 1, PLANE_DIMENSION
            g0(row, gradient%component + d - 1) = g0(row, gradient%component + d - 1) + gradient%weight*slope(d)
        end do
        do x = 1, size(self%forms, kind=int32)
            if (self%forms(x)%potential == 0) cycle
            g0(row, self%forms(x)%potential) = g0(row, self%forms(x)%potential) + dot_product(slope, gradient%values(:, x))
        end do
    end subroutine add_gradient_slope

    !> The flux, its slopes and \(C_l\) at one point, from the closure the point holds.
    pure subroutine read_advection_point(self, state, point)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: self
        type(type_point_state), intent(in) :: state
        type(type_advection_point), intent(inout) :: point

        type(type_point_law) :: water
        integer(int32) :: w

        point = type_advection_point()
        point%capacity = state%values(CLOSURE_CARRIED)
        if (self%forms(tangent_pressure)%flux > 0) then
            point%flux = state%fluxes(:, tangent_pressure)
            return
        end if
        call self%compute_point_law(tangent_pressure, state, water)
        point%flux = -water%coefficient*apply_tensor(water%tensor, water%driver)
        do w = 1, size(self%forms, kind=int32)
            point%slopes(:, :, w) = -water%coefficient*water%potential_slopes(w)*water%tensor
            point%state_slopes(:, w) = water%coefficient_slopes(w)*point%flux &
                                       - water%coefficient*apply_tensor(water%tensor, state%curvatures(:, w))
        end do
    end subroutine read_advection_point

end submodule weak_form_advection
