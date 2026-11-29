!> Sensible heat carried by the liquid flux.
!>
!> \[
!>   R_T(w)\mathrel{+}=\bigl(C_l\,\mathbf q_l\cdot\nabla T,\ w\bigr)/R_T,
!>   \qquad C_l=\rho_w c_w,
!> \]
!>
!> the advective form of the legacy heat row. The flux is the one the water
!> equation's space defines: the RT unknown of a `mixed` field, and Darcy's law
!> from the pressure gradient for a `lagrange` field,
!> \[
!>   \mathbf q_l=-k_r\,\Lambda\Bigl(\frac{\partial p_l}{\partial p_w}\nabla p_w
!>   +\frac{\partial p_l}{\partial T}\nabla T-\rho_l\mathbf g\Bigr),
!> \]
!> evaluated at the quadrature point. A `nodal` water field uses the same
!> pointwise flux here: its element-mean conductivity enters the water row only.
!>
!> The Jacobian carries the dependence on \(\nabla T\), on the RT unknown and on
!> \(\nabla p_w\). The dependence of \(C_l\), \(k_r\) and the liquid-pressure
!> slopes on the state is not differentiated: it is second order in the
!> advection, which is small against conduction in these soils.
submodule(app_ftcms_closure) ftcms_kernels_advection
    implicit none (type, external)

    !> The liquid flux at one point and its slopes.
    type :: type_advection_point
        private
        !> \(C_l\), J/(m3 K).
        real(real64) :: capacity = 0.0_real64
        !> \(\nabla T\), K/m, and \(\mathbf q_l\), m/s.
        real(real64) :: temperature_gradient(PLANE_DIMENSION) = 0.0_real64
        real(real64) :: flux(PLANE_DIMENSION) = 0.0_real64
        !> \(\partial q_i/\partial(\nabla T)_d\) and \(\partial q_i/\partial(\nabla p_w)_d\).
        real(real64) :: dflux_dtemperature_gradient(PLANE_DIMENSION, PLANE_DIMENSION) = 0.0_real64
        real(real64) :: dflux_dpressure_gradient(PLANE_DIMENSION, PLANE_DIMENSION) = 0.0_real64
    end type type_advection_point

contains

    module procedure add_advection_residual
        type(type_advection_point) :: point

        call read_advection_point(self, state, point)
        f0(self%temperature_component) = f0(self%temperature_component) &
                                         + point%capacity*dot_product(point%flux, point%temperature_gradient) &
                                         /self%thermal_scale
        ok = .true.
    end procedure add_advection_residual

    !> \(\partial f_0/\partial(\nabla T)=C_l(\mathbf q_l+(\partial\mathbf q_l/\partial\nabla T)^T\nabla T)T_s/R_T\),
    !> and \(\partial f_0/\partial\mathbf q=C_l\nabla T\,q_s/R_T\) of an RT flux or
    !> \(\partial f_0/\partial(\nabla p_w)=C_l(\partial\mathbf q_l/\partial\nabla p_w)^T\nabla T\,p_s/R_T\)
    !> of a Lagrange pressure.
    module procedure add_advection_jacobian
        type(type_advection_point) :: point
        real(real64) :: weight
        integer(int32) :: t, d

        t = self%temperature_component
        call read_advection_point(self, state, point)
        weight = point%capacity*self%temperature_scale/self%thermal_scale
        do d = 1, PLANE_DIMENSION
            g1(d, t, t) = g1(d, t, t) &
                          + weight*(point%flux(d) + dot_product(point%temperature_gradient, &
                                                                point%dflux_dtemperature_gradient(:, d)))
        end do
        if (self%flux_component > 0) then
            do d = 1, PLANE_DIMENSION
                g0(t, self%flux_component + d - 1) = point%capacity*point%temperature_gradient(d)*self%flux_scale &
                                                     /self%thermal_scale
            end do
        else
            do d = 1, PLANE_DIMENSION
                g1(d, t, self%pressure_component) = point%capacity &
                                                    *dot_product(point%temperature_gradient, &
                                                                 point%dflux_dpressure_gradient(:, d)) &
                                                    *self%pressure_scale/self%thermal_scale
            end do
        end if
    end procedure add_advection_jacobian

    !> The flux, its slopes and \(C_l\) at one point, from the closure the point holds.
    subroutine read_advection_point(self, state, point)
        implicit none (type, external)
        class(type_ftcms_physics), intent(in) :: self
        type(type_point_state), intent(in) :: state
        type(type_advection_point), intent(inout) :: point

        real(real64) :: pressure_gradient(PLANE_DIMENSION)
        real(real64) :: mobility(PLANE_DIMENSION, PLANE_DIMENSION), inverse(PLANE_DIMENSION*PLANE_DIMENSION)
        real(real64) :: determinant

        point = type_advection_point()
        associate (response => state%response)
            point%capacity = response%liquid_heat_capacity
            point%temperature_gradient = self%temperature_scale*state%temperature_unknown_gradient
            if (self%flux_component > 0) then
                point%flux = self%flux_scale*state%flux_unknown
                return
            end if
            pressure_gradient = self%pressure_scale*state%pressure_unknown_gradient
            inverse = state%inverse_mobility
            determinant = inverse(1)*inverse(4) - inverse(2)*inverse(3)
            mobility = response%relative_conductivity*reshape([inverse(4), -inverse(3), -inverse(2), inverse(1)], &
                                                              [PLANE_DIMENSION, PLANE_DIMENSION])/determinant
            point%flux = -matmul(mobility, response%liquid_dpressure*pressure_gradient &
                                 + response%liquid_dtemperature*point%temperature_gradient &
                                 - self%density*self%gravity)
            point%dflux_dpressure_gradient = -response%liquid_dpressure*mobility
            point%dflux_dtemperature_gradient = -response%liquid_dtemperature*mobility
        end associate
    end subroutine read_advection_point

end submodule ftcms_kernels_advection
