!> One conservation law at one quadrature point, whatever its form.
!>
!> The closure gives every law the same things -- the stored rate, the potential,
!> the coefficient, the tensor and the body force, and their slopes -- and the form
!> says which rows they enter. Heat and water share every row below; what they
!> differ in is `read_rate` and `compute_point_law`. The closed boundary is the
!> natural condition of the Lagrange form and needs no constraint. A `nodal` law
!> carries its storage here and what it conducts in `weak_form_nodal`.
!>
!> ## What the Lagrange form needs that the others do not
!>
!> The flux row tests \(\varphi\) against \(\nabla\cdot\mathbf v\), so \(\varphi\)
!> enters as a value and only its first derivatives reach the Jacobian. In the
!> Lagrange form \(\nabla\varphi\) is in the residual, so the Jacobian needs the
!> derivatives of the slopes of \(p_l\). The closure publishes the slopes only;
!> their derivatives are central differences of them.
submodule(physics_governing_weak_form) weak_form_law
    implicit none (type, external)

    ! Offsets of the central differences of the liquid-pressure slopes, by tangent index.
    real(real64), parameter :: HESSIAN_STEPS(2) = [1.0_real64, 1.0e-4_real64]

contains

    ! ---- The closure of a law ----

    !> \(\dot s-f\).
    pure function read_rate(self, law, state) result(rate)
        implicit none (type, external)
        class(type_weak_form), intent(in) :: self
        integer(int32), intent(in) :: law
        type(type_point_state), intent(in) :: state
        real(real64) :: rate

        rate = 0.0_real64
        associate (storage => self%forms(law)%storage)
            if (state%transient) rate = self%history%compute_rate(storage, state%values(storage), state%point, state%cell)
        end associate
        if (law == tangent_pressure) rate = rate - state%source
    end function read_rate

    module procedure compute_point_law
        integer(int32) :: d

        associate (form => self%forms(law))
            values%coefficient = state%values(form%coefficient)
            if (law == tangent_temperature) then
                values%potential = state%temperature
                values%potential_slopes = 0.0_real64
                values%potential_slopes(tangent_temperature) = 1.0_real64
                values%coefficient_slopes = state%slopes(:, CLOSURE_THERMAL)/values%coefficient
                values%tensor = 0.0_real64
                do d = 1, PLANE_DIMENSION
                    values%tensor(d, d) = 1.0_real64
                end do
                values%body = 0.0_real64
            else
                values%potential = state%values(CLOSURE_LIQUID_PRESSURE)
                values%potential_slopes = state%slopes(:, CLOSURE_LIQUID_PRESSURE)
                ! The closure publishes the slopes of the logarithm.
                values%coefficient_slopes = state%slopes(:, CLOSURE_CONDUCTIVITY)
                if (form%flux > 0 .and. form%gradient == 0) then
                    ! Row major, and symmetric.
                    values%tensor = reshape(state%inverse_mobility, [PLANE_DIMENSION, PLANE_DIMENSION])
                else
                    values%tensor = mobility_of(state%inverse_mobility)
                end if
                values%body = self%density*self%gravity
            end if
            if (form%gradient > 0) then
                values%driver = state%drivers(:, law)
            else
                values%driver = apply_tensor(state%gradients, values%potential_slopes) - values%body
            end if
        end associate
    end procedure compute_point_law

    module procedure compute_point_gradient_slopes
        real(real64) :: log_slope
        integer(int32) :: w

        slopes = type_gradient_slopes()
        associate (form => self%forms(law))
            if (form%flux == 0) then
                slopes%component = form%potential
                slopes%by_gradient = .true.
                slopes%weight = form%potential_scale
            else if (form%gradient > 0) then
                slopes%component = form%gradient
                slopes%weight = form%gradient_scale
            else
                ! \(\nabla T=-\mathbf q_T/\lambda(T,p_w)\).
                slopes%component = form%flux
                slopes%weight = -form%flux_scale/state%values(CLOSURE_THERMAL)
                do w = 1, size(self%forms, kind=int32)
                    log_slope = state%slopes(w, CLOSURE_THERMAL)/state%values(CLOSURE_THERMAL)
                    slopes%values(:, w) = -log_slope*self%forms(w)%potential_scale*state%gradients(:, law)
                end do
            end if
        end associate
    end procedure compute_point_gradient_slopes

    module procedure compute_point_curvatures
        real(real64) :: offset(2), ahead(2), behind(2)
        integer(int32) :: w
        logical :: ok

        associate (water => self%forms(tangent_pressure))
            if (water%potential == 0 .or. water%flux > 0 .or. water%nodal) return
        end associate
        do w = 1, size(self%forms, kind=int32)
            if (self%forms(w)%potential == 0) cycle
            offset = 0.0_real64
            offset(w) = HESSIAN_STEPS(w)
            ok = .false.
            call read_liquid_slopes(self, state%slot, state%temperature + offset(tangent_temperature), &
                                    state%pressure + offset(tangent_pressure), ahead, ok)
            if (ok) call read_liquid_slopes(self, state%slot, state%temperature - offset(tangent_temperature), &
                                            state%pressure - offset(tangent_pressure), behind, ok)
            if (ok) state%curvatures(:, w) = apply_tensor(state%gradients, (ahead - behind)/(2.0_real64*HESSIAN_STEPS(w)))
        end do
    end procedure compute_point_curvatures

    ! ---- The rows of a law ----

    !> The rows of the module's header, each in its unit: the conservation row times
    !> \(L/q_s\), the flux row over \(\varphi_s\) and the gradient row over \(q_s\).
    module procedure compute_point_law_residual
        type(type_point_law) :: values
        real(real64) :: resistance(PLANE_DIMENSION)
        integer(int32) :: c

        associate (form => self%forms(law))
            f0(form%potential) = f0(form%potential) + (read_rate(self, law, state) + state%divergences(law))*form%row_scale
            if (form%nodal) return
            call self%compute_point_law(law, state, values)
            if (form%flux == 0) then
                f1(:, form%potential) = f1(:, form%potential) &
                                        + values%coefficient*form%row_scale*apply_tensor(values%tensor, values%driver)
                return
            end if
            if (form%gradient == 0) then
                resistance = apply_tensor(values%tensor/values%coefficient, state%fluxes(:, law))
            else
                resistance = -values%driver
                f0(form%gradient:form%gradient + PLANE_DIMENSION - 1) = &
                    (state%fluxes(:, law) + values%coefficient*apply_tensor(values%tensor, values%driver))/form%flux_scale
            end if
            do c = 1, PLANE_DIMENSION
                f0(form%flux + c - 1) = (resistance(c) - values%body(c))/form%potential_scale
                f1(c, form%flux + c - 1) = -values%potential/form%potential_scale
            end do
        end associate
    end procedure compute_point_law_residual

    module procedure compute_point_law_jacobian
        type(type_point_law) :: values
        integer(int32) :: w

        associate (form => self%forms(law))
            if (state%transient) then
                do w = 1, size(self%forms, kind=int32)
                    if (self%forms(w)%potential == 0) cycle
                    g0(form%potential, self%forms(w)%potential) = g0(form%potential, self%forms(w)%potential) &
                                                                  + state%slopes(w, form%storage) &
                                                                  *self%forms(w)%potential_scale &
                                                                  *form%row_scale*state%lead/state%dt
                end do
            end if
            if (form%nodal) return
            call self%compute_point_law(law, state, values)
            if (form%flux > 0) then
                call add_flux_rows(self, law, state, values, g0, g1, g2)
            else
                call add_lagrange_row(self, law, state, values, g2, g3)
            end if
        end associate
    end procedure compute_point_law_jacobian

    !> The slopes of the flux row, of the gradient row and of the divergence.
    subroutine add_flux_rows(self, law, state, values, g0, g1, g2)
        implicit none (type, external)
        class(type_weak_form), intent(in) :: self
        integer(int32), intent(in) :: law
        type(type_point_state), intent(in) :: state
        type(type_point_law), intent(in) :: values
        real(real64), intent(inout) :: g0(:, :)
        real(real64), intent(inout) :: g1(:, :, :)
        real(real64), intent(inout) :: g2(:, :, :)

        ! What the coefficient's slopes multiply, in the rows they enter.
        real(real64) :: response(PLANE_DIMENSION)
        integer(int32) :: w, c, d, j, row

        associate (form => self%forms(law))
            if (form%gradient == 0) then
                row = form%flux
                response = -apply_tensor(values%tensor/values%coefficient, state%fluxes(:, law))/form%potential_scale
            else
                row = form%gradient
                response = values%coefficient*apply_tensor(values%tensor, values%driver)/form%flux_scale
            end if
            do w = 1, size(self%forms, kind=int32)
                j = self%forms(w)%potential
                if (j == 0) cycle
                do c = 1, PLANE_DIMENSION
                    g0(row + c - 1, j) = values%coefficient_slopes(w)*self%forms(w)%potential_scale*response(c)
                    g2(c, form%flux + c - 1, j) = -values%potential_slopes(w)*self%forms(w)%potential_scale/form%potential_scale
                end do
            end do
            do d = 1, PLANE_DIMENSION
                g1(d, form%potential, form%flux + d - 1) = form%flux_scale*form%row_scale
                if (form%gradient == 0) then
                    g0(form%flux:form%flux + PLANE_DIMENSION - 1, form%flux + d - 1) = &
                        values%tensor(:, d)/values%coefficient*form%flux_scale/form%potential_scale
                else
                    g0(form%flux + d - 1, form%gradient + d - 1) = -form%gradient_scale/form%potential_scale
                    g0(form%gradient + d - 1, form%flux + d - 1) = 1.0_real64
                    g0(form%gradient:form%gradient + PLANE_DIMENSION - 1, form%gradient + d - 1) = &
                        values%tensor(:, d)*values%coefficient*form%gradient_scale/form%flux_scale
                end if
            end do
        end associate
    end subroutine add_flux_rows

    !> The slopes of \(a\mathbf K(\nabla\varphi-\mathbf b)\) in the potentials and in their gradients.
    !>
    !> With \(\nabla\varphi=\sum_v\varphi_v\nabla v\) over \(v=p_w,T\),
    !> \(\partial_w\) of it is \(a(\partial_w\ln a\,\mathbf K\mathbf d+\mathbf K\sum_v\varphi_{vw}\nabla v)\)
    !> and the slope in \(\nabla v\) is \(a\,\varphi_v\mathbf K\).
    subroutine add_lagrange_row(self, law, state, values, g2, g3)
        implicit none (type, external)
        class(type_weak_form), intent(in) :: self
        integer(int32), intent(in) :: law
        type(type_point_state), intent(in) :: state
        type(type_point_law), intent(in) :: values
        real(real64), intent(inout) :: g2(:, :, :)
        real(real64), intent(inout) :: g3(:, :, :, :)

        real(real64) :: change(PLANE_DIMENSION), weight
        integer(int32) :: w, j

        associate (form => self%forms(law))
            weight = values%coefficient*form%row_scale
            do w = 1, size(self%forms, kind=int32)
                j = self%forms(w)%potential
                if (j == 0) cycle
                change = values%coefficient_slopes(w)*apply_tensor(values%tensor, values%driver)
                if (law == tangent_pressure) change = change + apply_tensor(values%tensor, state%curvatures(:, w))
                g2(:, form%potential, j) = g2(:, form%potential, j) + weight*self%forms(w)%potential_scale*change
                if (abs(values%potential_slopes(w)) <= 0.0_real64) cycle
                call add_gradient_slope(self, w, state, weight*values%potential_slopes(w)*values%tensor, form%potential, g2, g3)
            end do
        end associate
    end subroutine add_lagrange_row

    !> Add what a row's \(\mathbf f_1\) gets from \(\nabla v\), given its slope \(\mathbf D\) in it.
    subroutine add_gradient_slope(self, w, state, slope, row, g2, g3)
        implicit none (type, external)
        class(type_weak_form), intent(in) :: self
        !> The law whose potential is \(v\).
        integer(int32), intent(in) :: w
        type(type_point_state), intent(in) :: state
        real(real64), intent(in) :: slope(PLANE_DIMENSION, PLANE_DIMENSION)
        integer(int32), intent(in) :: row
        real(real64), intent(inout) :: g2(:, :, :)
        real(real64), intent(inout) :: g3(:, :, :, :)

        type(type_gradient_slopes) :: gradient
        integer(int32) :: d, x

        call self%compute_point_gradient_slopes(w, state, gradient)
        if (gradient%by_gradient) then
            g3(:, :, row, gradient%component) = g3(:, :, row, gradient%component) + gradient%weight*slope
            return
        end if
        do d = 1, PLANE_DIMENSION
            g2(:, row, gradient%component + d - 1) = g2(:, row, gradient%component + d - 1) + gradient%weight*slope(:, d)
        end do
        do x = 1, size(self%forms, kind=int32)
            if (self%forms(x)%potential == 0) cycle
            g2(:, row, self%forms(x)%potential) = g2(:, row, self%forms(x)%potential) &
                                                  + apply_tensor(slope, gradient%values(:, x))
        end do
    end subroutine add_gradient_slope

    !> The slopes of \(p_l\) at one state: the phase split alone.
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

    ! ---- Output ----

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
        flux = -values(CLOSURE_CONDUCTIVITY)*apply_tensor(mobility_of(inverse_mobility), driver)
    end procedure compute_darcy_flux

end submodule weak_form_law
