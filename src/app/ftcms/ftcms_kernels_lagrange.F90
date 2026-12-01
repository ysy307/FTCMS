!> The water row with the pore pressure in a Lagrange space.
!>
!> The same storage rate as `ftcms_kernels`, with the pore pressure \(p_w\) in
!> \(H^1\) (P1 on a triangle, Q1 on a rectangle) instead of the RT0 flux and P0
!> pressure pair:
!>
!> \[
!>   R_p(\omega)=\bigl(\dot W(T,p_w)-s,\omega\bigr)
!>   -(\mathbf q_l,\nabla\omega),\qquad
!>   \mathbf q_l=-k_r(T,p_w)\,\mathbf M\bigl(\nabla p_l(T,p_w)-\rho_l\mathbf g\bigr),
!> \]
!>
!> with \(\mathbf M=\mathbf\Lambda_{\mathrm{sat}}\) the saturated mobility of the
!> cell and \(\nabla p_l=(\partial p_l/\partial p_w)\nabla p_w+(\partial
!> p_l/\partial T)\nabla T\). The closed boundary is the natural condition of
!> this form and needs no constraint. A `nodal` field carries the storage here
!> and its Darcy term in `ftcms_nodal_flux`.
!>
!> ## What the primal form needs that the mixed one does not
!>
!> The mixed Darcy row tests the liquid pressure against \(\nabla\cdot\mathbf
!> v\), so \(p_l\) enters as a value and only its first derivatives reach the
!> Jacobian. Here \(\nabla p_l\) is in the residual, so the Jacobian needs the
!> derivatives of \(\partial p_l/\partial p_w\) and \(\partial p_l/\partial T\).
!> The closure publishes the first derivatives only; the second ones are
!> central differences of them.
submodule(app_ftcms_closure) ftcms_kernels_lagrange
    implicit none (type, external)

    ! Offsets of the central differences of the liquid-pressure tangents.
    real(real64), parameter :: HESSIAN_PRESSURE_STEP = 1.0_real64
    real(real64), parameter :: HESSIAN_TEMPERATURE_STEP = 1.0e-4_real64

contains

    !> Storage \(f_0=(\dot W-s)L/q_s\) and, unless the field is nodal, the
    !> Darcy term \(f_1=k_r\mathbf M\mathbf d\,L/q_s\) with
    !> \(\mathbf d=\nabla p_l-\rho_l\mathbf g\).
    module procedure add_lagrange_residual
        real(real64) :: rate, flow(PLANE_DIMENSION)
        integer(int32) :: p

        p = self%pressure_component
        rate = 0.0_real64
        if (self%dt > 0.0_real64) rate = self%storage_rate(state, .false.)
        f0(p) = (rate - state%source)*(self%length_scale/self%flux_scale)
        if (self%nodal_layout) return

        flow = state%response%relative_conductivity*matmul(invert_inverse_mobility(state%inverse_mobility), &
                                                           liquid_driver(self, state)) &
               *(self%length_scale/self%flux_scale)
        f1(:, p) = flow
    end procedure add_lagrange_residual

    !> The Jacobian of `add_lagrange_residual`.
    !>
    !> The storage blocks \(\partial f_0/\partial p_w\) and \(\partial f_0/\partial T\);
    !> and, unless the field is nodal, the value blocks
    !> \(\partial(k_r\mathbf M\mathbf d)/\partial v=k_r(\partial_v\ln k_r\,\mathbf M\mathbf d
    !> +\mathbf M\,\partial_v\mathbf d)\) and the gradient blocks
    !> \(k_r\,\partial p_l/\partial v\,\mathbf M\) for \(v=p_w,T\).
    module procedure add_lagrange_jacobian
        real(real64) :: mobility(PLANE_DIMENSION, PLANE_DIMENSION), driver(PLANE_DIMENSION)
        real(real64) :: row_scale
        integer(int32) :: t, p

        t = self%temperature_component
        p = self%pressure_component
        associate (tangents => state%tangents)
            if (self%dt > 0.0_real64) then
                g0(p, p) = tangents%dwater_dpressure*self%pressure_scale*self%length_scale*self%bdf(1) &
                           /(self%dt*self%flux_scale)
                if (t > 0) g0(p, t) = tangents%dwater_dtemperature*self%temperature_scale*self%length_scale*self%bdf(1) &
                                      /(self%dt*self%flux_scale)
            end if
            if (self%nodal_layout) return

            row_scale = self%length_scale/self%flux_scale
            mobility = invert_inverse_mobility(state%inverse_mobility)
            driver = liquid_driver(self, state)
            call add_value_block(self, state, mobility, driver, .true., row_scale, g2(:, p, p))
            g3(:, :, p, p) = tangents%dliquid_dpressure*self%pressure_scale*state%response%relative_conductivity &
                             *row_scale*mobility
            if (t == 0) return
            call add_value_block(self, state, mobility, driver, .false., row_scale, g2(:, p, t))
            g3(:, :, p, t) = tangents%dliquid_dtemperature*self%temperature_scale*state%response%relative_conductivity &
                             *row_scale*mobility
        end associate
    end procedure add_lagrange_jacobian

    module procedure compute_darcy_flux
        real(real64) :: driver(PLANE_DIMENSION)
        logical :: flow(NUM_PARTS)

        flow = NO_PARTS
        flow(PART_FLOW) = .true.
        ok = .false.
        call self%closure%evaluate(self%free_point, slot, temperature, pressure, flow, .false., ok)
        if (.not. ok) return
        associate (response => self%free_point%response)
            driver = response%liquid_dpressure*pressure_gradient + response%liquid_dtemperature*temperature_gradient &
                     - self%density*self%gravity
            flux = -response%relative_conductivity*matmul(invert_inverse_mobility(inverse_mobility), driver)
        end associate
    end procedure compute_darcy_flux

    !> \(\mathbf d=\nabla p_l-\rho_l\mathbf g\) at a point, Pa/m.
    function liquid_driver(self, state) result(driver)
        implicit none (type, external)
        class(type_ftcms_physics), intent(in) :: self
        type(type_point_state), intent(in) :: state
        real(real64) :: driver(PLANE_DIMENSION)

        real(real64) :: temperature_gradient(PLANE_DIMENSION), pressure_gradient(PLANE_DIMENSION)

        temperature_gradient = 0.0_real64
        if (self%temperature_component > 0) temperature_gradient = self%temperature_scale*state%temperature_unknown_gradient
        pressure_gradient = self%pressure_scale*state%pressure_unknown_gradient
        driver = state%response%liquid_dpressure*pressure_gradient &
                 + state%response%liquid_dtemperature*temperature_gradient &
                 - self%density*self%gravity
    end function liquid_driver

    !> One value block \(\partial f_1/\partial v\) of the Darcy term, for \(v=p_w\) or \(T\).
    !>
    !> \(\partial\mathbf d/\partial v=p_{l,p_wv}\nabla p_w+p_{l,Tv}\nabla T\), with the second
    !> derivatives central differences of the published first ones; a state the
    !> closure refuses at an offset leaves them zero.
    subroutine add_value_block(self, state, mobility, driver, in_pressure, row_scale, block)
        implicit none (type, external)
        class(type_ftcms_physics), intent(inout) :: self
        type(type_point_state), intent(in) :: state
        real(real64), intent(in) :: mobility(PLANE_DIMENSION, PLANE_DIMENSION)
        real(real64), intent(in) :: driver(PLANE_DIMENSION)
        logical, intent(in) :: in_pressure
        real(real64), intent(in) :: row_scale
        real(real64), intent(inout) :: block(PLANE_DIMENSION)

        real(real64) :: ahead(2), behind(2)
        real(real64) :: step, slope_pressure, slope_temperature, dlog_conductivity, unit
        real(real64) :: temperature_gradient(PLANE_DIMENSION), pressure_gradient(PLANE_DIMENSION)
        real(real64) :: change(PLANE_DIMENSION)
        logical :: ok

        slope_pressure = 0.0_real64
        slope_temperature = 0.0_real64
        ok = .false.
        if (in_pressure) then
            step = HESSIAN_PRESSURE_STEP
            call read_liquid_slopes(self, state%slot, state%temperature, state%pressure + step, ahead, ok)
            if (ok) call read_liquid_slopes(self, state%slot, state%temperature, state%pressure - step, behind, ok)
            dlog_conductivity = state%tangents%dlog_conductivity_dpressure
            unit = self%pressure_scale
        else
            step = HESSIAN_TEMPERATURE_STEP
            call read_liquid_slopes(self, state%slot, state%temperature + step, state%pressure, ahead, ok)
            if (ok) call read_liquid_slopes(self, state%slot, state%temperature - step, state%pressure, behind, ok)
            dlog_conductivity = state%tangents%dlog_conductivity_dtemperature
            unit = self%temperature_scale
        end if
        if (ok) then
            slope_pressure = (ahead(1) - behind(1))/(2.0_real64*step)
            slope_temperature = (ahead(2) - behind(2))/(2.0_real64*step)
        end if
        temperature_gradient = 0.0_real64
        if (self%temperature_component > 0) temperature_gradient = self%temperature_scale*state%temperature_unknown_gradient
        pressure_gradient = self%pressure_scale*state%pressure_unknown_gradient
        change = slope_pressure*pressure_gradient + slope_temperature*temperature_gradient
        block = state%response%relative_conductivity &
                *(dlog_conductivity*matmul(mobility, driver) + matmul(mobility, change)) &
                *unit*row_scale
    end subroutine add_value_block

    !> \((\partial p_l/\partial p_w,\partial p_l/\partial T)\) at one state: the phase split alone.
    subroutine read_liquid_slopes(self, slot, temperature, pressure, slopes, ok)
        implicit none (type, external)
        class(type_ftcms_physics), intent(inout) :: self
        integer(int32), intent(in) :: slot
        real(real64), intent(in) :: temperature, pressure
        real(real64), intent(inout) :: slopes(2)
        logical, intent(inout) :: ok

        call self%closure%evaluate(self%free_point, slot, temperature, pressure, NO_PARTS, .false., ok)
        if (ok) slopes = [self%free_point%response%liquid_dpressure, self%free_point%response%liquid_dtemperature]
    end subroutine read_liquid_slopes

    !> \(\mathbf M=\mathbf\Lambda^{-1}\) of a row-major inverse mobility.
    pure function invert_inverse_mobility(inverse_mobility) result(mobility)
        implicit none (type, external)
        real(real64), intent(in) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION)
        real(real64) :: mobility(PLANE_DIMENSION, PLANE_DIMENSION)

        real(real64) :: determinant

        determinant = inverse_mobility(1)*inverse_mobility(4) - inverse_mobility(2)*inverse_mobility(3)
        mobility(1, 1) = inverse_mobility(4)/determinant
        mobility(1, 2) = -inverse_mobility(2)/determinant
        mobility(2, 1) = -inverse_mobility(3)/determinant
        mobility(2, 2) = inverse_mobility(1)/determinant
    end function invert_inverse_mobility

end submodule ftcms_kernels_lagrange
