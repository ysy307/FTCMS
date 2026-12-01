!> The water row with the pore pressure in a Lagrange space.
!>
!> The same storage rate as `weak_form_point`, with the pore pressure \(p_w\) in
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
!> and its Darcy term in `weak_form_nodal`.
!>
!> ## What the primal form needs that the mixed one does not
!>
!> The mixed Darcy row tests the liquid pressure against \(\nabla\cdot\mathbf
!> v\), so \(p_l\) enters as a value and only its first derivatives reach the
!> Jacobian. Here \(\nabla p_l\) is in the residual, so the Jacobian needs the
!> derivatives of \(\partial p_l/\partial p_w\) and \(\partial p_l/\partial T\).
!> The closure publishes the first derivatives only; the second ones are
!> central differences of them.
submodule(physics_governing_weak_form) weak_form_lagrange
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
        if (state%transient) then
            rate = self%history%compute_rate(CLOSURE_WATER, state%values(CLOSURE_WATER), state%point, state%cell)
        end if
        f0(p) = (rate - state%source)*(self%length_scale/self%flux_scale)
        if (self%nodal_layout) return

        flow = state%values(CLOSURE_CONDUCTIVITY)*matmul(mobility_of(state%inverse_mobility, 1.0_real64), &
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
        associate (slopes => state%slopes)
            if (state%transient) then
                g0(p, p) = slopes(tangent_pressure, CLOSURE_WATER)*self%pressure_scale*self%length_scale*state%lead &
                           /(state%dt*self%flux_scale)
                if (t > 0) g0(p, t) = slopes(tangent_temperature, CLOSURE_WATER)*self%temperature_scale &
                                      *self%length_scale*state%lead/(state%dt*self%flux_scale)
            end if
            if (self%nodal_layout) return

            row_scale = self%length_scale/self%flux_scale
            mobility = mobility_of(state%inverse_mobility, 1.0_real64)
            driver = liquid_driver(self, state)
            call add_value_block(self, state, mobility, driver, .true., row_scale, g2(:, p, p))
            g3(:, :, p, p) = slopes(tangent_pressure, CLOSURE_LIQUID_PRESSURE)*self%pressure_scale &
                             *state%values(CLOSURE_CONDUCTIVITY)*row_scale*mobility
            if (t == 0) return
            call add_value_block(self, state, mobility, driver, .false., row_scale, g2(:, p, t))
            g3(:, :, p, t) = slopes(tangent_temperature, CLOSURE_LIQUID_PRESSURE)*self%temperature_scale &
                             *state%values(CLOSURE_CONDUCTIVITY)*row_scale*mobility
        end associate
    end procedure add_lagrange_jacobian

    module procedure compute_darcy_flux
        real(real64) :: driver(PLANE_DIMENSION), values(NUM_CLOSURE_VALUES), slopes(2, NUM_CLOSURE_SLOPES)
        logical :: flow(NUM_CLOSURE_VALUES)

        flow = NO_PARTS
        flow(CLOSURE_CONDUCTIVITY) = .true.
        ok = .false.
        call self%closure%evaluate(self%free_point, slot, temperature, pressure, flow, .false., values, slopes, ok)
        if (.not. ok) return
        driver = slopes(tangent_pressure, CLOSURE_LIQUID_PRESSURE)*pressure_gradient &
                 + slopes(tangent_temperature, CLOSURE_LIQUID_PRESSURE)*temperature_gradient &
                 - self%density*self%gravity
        flux = -values(CLOSURE_CONDUCTIVITY)*matmul(mobility_of(inverse_mobility, 1.0_real64), driver)
    end procedure compute_darcy_flux

    !> \(\mathbf d=\nabla p_l-\rho_l\mathbf g\) at a point, Pa/m.
    function liquid_driver(self, state) result(driver)
        implicit none (type, external)
        class(type_weak_form), intent(in) :: self
        type(type_point_state), intent(in) :: state
        real(real64) :: driver(PLANE_DIMENSION)

        real(real64) :: temperature_gradient(PLANE_DIMENSION), pressure_gradient(PLANE_DIMENSION)

        temperature_gradient = 0.0_real64
        if (self%temperature_component > 0) temperature_gradient = self%temperature_scale*state%temperature_unknown_gradient
        pressure_gradient = self%pressure_scale*state%pressure_unknown_gradient
        driver = state%slopes(tangent_pressure, CLOSURE_LIQUID_PRESSURE)*pressure_gradient &
                 + state%slopes(tangent_temperature, CLOSURE_LIQUID_PRESSURE)*temperature_gradient &
                 - self%density*self%gravity
    end function liquid_driver

    !> One value block \(\partial f_1/\partial v\) of the Darcy term, for \(v=p_w\) or \(T\).
    !>
    !> \(\partial\mathbf d/\partial v=p_{l,p_wv}\nabla p_w+p_{l,Tv}\nabla T\), with the second
    !> derivatives central differences of the published first ones; a state the
    !> closure refuses at an offset leaves them zero.
    subroutine add_value_block(self, state, mobility, driver, in_pressure, row_scale, block)
        implicit none (type, external)
        class(type_weak_form), intent(inout) :: self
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
            dlog_conductivity = state%slopes(tangent_pressure, CLOSURE_CONDUCTIVITY)
            unit = self%pressure_scale
        else
            step = HESSIAN_TEMPERATURE_STEP
            call read_liquid_slopes(self, state%slot, state%temperature + step, state%pressure, ahead, ok)
            if (ok) call read_liquid_slopes(self, state%slot, state%temperature - step, state%pressure, behind, ok)
            dlog_conductivity = state%slopes(tangent_temperature, CLOSURE_CONDUCTIVITY)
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
        block = state%values(CLOSURE_CONDUCTIVITY) &
                *(dlog_conductivity*matmul(mobility, driver) + matmul(mobility, change)) &
                *unit*row_scale
    end subroutine add_value_block

    !> \((\partial p_l/\partial p_w,\partial p_l/\partial T)\) at one state: the phase split alone.
    subroutine read_liquid_slopes(self, slot, temperature, pressure, slopes, ok)
        implicit none (type, external)
        class(type_weak_form), intent(inout) :: self
        integer(int32), intent(in) :: slot
        real(real64), intent(in) :: temperature, pressure
        real(real64), intent(inout) :: slopes(2)
        logical, intent(inout) :: ok

        real(real64) :: values(NUM_CLOSURE_VALUES), all_slopes(2, NUM_CLOSURE_SLOPES)

        call self%closure%evaluate(self%free_point, slot, temperature, pressure, NO_PARTS, .false., values, all_slopes, ok)
        if (ok) slopes = all_slopes(:, CLOSURE_LIQUID_PRESSURE)
    end subroutine read_liquid_slopes

end submodule weak_form_lagrange
