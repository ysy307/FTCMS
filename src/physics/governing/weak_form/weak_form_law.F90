!> The layout of the laws, and one conservation law at one quadrature point, whatever its form.
!>
!> The layout says which components of a point are the unknowns of each law and
!> in what units; `read_point` reads them.
!>
!> The closure gives every law the same things -- the stored rate, the potential,
!> the coefficient, the tensor and the body force, and their slopes -- and the form
!> says which rows they enter. Heat and water share every row below; what they
!> differ in is `read_rate` and `compute_point_law`. The closed boundary is the
!> natural condition of the Lagrange form and needs no constraint. A `nodal` law
!> carries its storage here and what it conducts in `weak_form_nodal`, or with a flux
!> its resistance at the vertices of the cells, and a law of cell values what it
!> conducts between them in `weak_form_jump`.
!>
!> ## What the Lagrange form needs that the others do not
!>
!> The flux row tests \(\varphi\) against \(\nabla\cdot\mathbf v\), so \(\varphi\)
!> enters as a value and only its first derivatives reach the Jacobian. In the
!> Lagrange form \(\nabla\varphi\) is in the residual, so the Jacobian needs the
!> derivatives of the slopes of \(p_l\). The closure publishes the slopes only;
!> their derivatives are central differences of them, which the evaluator takes.
submodule(physics_governing_weak_form) weak_form_law
    use :: core_constants_ids, only: PHYSICS_TYPES_THERMAL
    implicit none (type, external)

contains

    ! ---- The layout ----

    module procedure set_jump
        integer(int32) :: law

        law = tangent_pressure
        if (physics_id == PHYSICS_TYPES_THERMAL) law = tangent_temperature
        self%forms(law)%jump = jump
        self%forms(law)%penalty = penalty
        self%forms(law)%symmetry = symmetry
        self%forms(law)%limiter = limiter
    end procedure set_jump

    module procedure set_layout
        integer(int32), parameter :: COMPONENTS(MAX_LAW_FIELDS) = [1_int32, PLANE_DIMENSION, PLANE_DIMENSION, 1_int32, &
                                                                   1_int32, 1_int32, PLANE_DIMENSION, PLANE_DIMENSION, &
                                                                   1_int32, 1_int32]
        integer(int32) :: fields(MAX_LAW_FIELDS), first(MAX_LAW_FIELDS), k, offset
        logical :: carried

        ! The components of a point are numbered field by field in the section's order.
        fields = [heat_fields, water_fields]
        first = 0
        offset = 1
        do k = 0, MAX_LAW_FIELDS - 1
            if (count(fields == k) > 1) error stop "Two fields of the layout share a number"
            if (.not. any(fields == k)) cycle
            first(findloc(fields, k, dim=1)) = offset
            offset = offset + COMPONENTS(findloc(fields, k, dim=1))
        end do
        if (any(fields >= 0 .and. first == 0)) error stop "The fields of the layout are not numbered from zero"
        self%field_offset(:) = 0
        do k = 1, MAX_LAW_FIELDS
            if (fields(k) >= 0) self%field_offset(fields(k)) = first(k)
        end do
        associate (heat => self%forms(tangent_temperature), water => self%forms(tangent_pressure))
            heat%potential = first(1)
            heat%flux = first(2)
            heat%gradient = first(3)
            heat%constant = first(4)
            heat%face = first(5)
            heat%storage = CLOSURE_ENTHALPY
            heat%coefficient = CLOSURE_THERMAL
            water%potential = first(6)
            water%flux = first(7)
            water%gradient = first(8)
            water%constant = first(9)
            water%face = first(10)
            water%storage = CLOSURE_WATER
            water%coefficient = CLOSURE_CONDUCTIVITY
            water%nodal = nodal
            if (any(self%forms%potential == 0 .and. self%forms%flux > 0)) error stop "A flux of the layout has no potential"
            if (any(self%forms%potential == 0 .and. self%forms%gradient > 0)) error stop "A gradient of the layout has no potential"
            if (any(self%forms%potential == 0 .and. self%forms%constant > 0)) error stop "A number per cell has no potential"
            if (any(self%forms%potential == 0 .and. self%forms%face > 0)) error stop "A face unknown has no potential"
            self%enriched = any(self%forms%constant > 0)
            if (nodal .and. water%flux == 0 .and. (heat%potential /= 1 .or. water%potential /= 2)) then
                error stop "The nodal flux needs the temperature as field 0 and the pressure as field 1"
            end if
            carried = heat_advection .and. heat%potential > 0 .and. water%potential > 0
            ! A quadrature point does not see the nodes a nodal flux is made of, so its cell carries the heat.
            self%carried_by_nodes = carried .and. nodal .and. water%flux == 0
            self%heat_advection = carried .and. .not. self%carried_by_nodes
            self%history_parts(:) = .false.
            self%history_parts(CLOSURE_WATER) = water%potential > 0
            self%history_parts(CLOSURE_ENTHALPY) = heat%potential > 0
            self%point_parts = self%history_parts
            self%point_parts(CLOSURE_THERMAL) = heat%potential > 0
            ! A nodal law reads its conductivity at the nodes or the vertices.
            self%point_parts(CLOSURE_CONDUCTIVITY) = water%potential > 0 .and. .not. nodal
            self%point_parts(CLOSURE_CARRIED) = carried
        end associate
    end procedure set_layout

    module procedure set_scales
        associate (heat => self%forms(tangent_temperature), water => self%forms(tangent_pressure))
            heat%potential_scale = temperature_scale
            heat%flux_scale = heat_flux_scale
            water%potential_scale = pressure_scale
            water%flux_scale = flux_scale
        end associate
        self%forms%gradient_scale = self%forms%potential_scale/length_scale
        self%forms%row_scale = length_scale/self%forms%flux_scale
        self%density = density
        self%gravity = gravity
        self%fixed_temperature = fixed_temperature
        self%fixed_pressure = fixed_pressure
    end procedure set_scales

    module procedure has_jumps
        jumps = any(self%forms%potential > 0 .and. self%forms%jump /= JUMP_NONE)
    end procedure has_jumps

    pure module function find_component(self, field) result(component)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: self
        integer(int32), intent(in) :: field
        integer(int32) :: component

        component = 0
        if (field >= lbound(self%field_offset, 1) .and. field <= ubound(self%field_offset, 1)) then
            component = self%field_offset(field)
        end if
        if (component == 0) error stop "A boundary condition names a field the layout does not hold"
    end function find_component

    pure module subroutine get_water_rows(self, component, row_scale)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: self
        integer(int32), intent(inout) :: component
        real(real64), intent(inout) :: row_scale

        component = self%forms(tangent_pressure)%potential
        row_scale = self%forms(tangent_pressure)%row_scale
    end subroutine get_water_rows

    pure module subroutine read_point(self, cell, point, u, u_x, a, state)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: self
        integer(int32), intent(in) :: cell
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        type(type_point_state), intent(inout) :: state

        integer(int32) :: law, d

        state%cell = cell
        state%point = point
        state%slot = nint(a(A_MATERIAL), int32)
        state%inverse_mobility = a(A_INVERSE_MOBILITY:A_INVERSE_MOBILITY + PLANE_DIMENSION*PLANE_DIMENSION - 1)
        state%source = a(A_SOURCE)
        state%temperature = self%fixed_temperature
        state%pressure = self%fixed_pressure
        state%accepted = [self%fixed_temperature, self%fixed_pressure]
        state%older = state%accepted
        associate (heat => self%forms(tangent_temperature), water => self%forms(tangent_pressure))
            if (heat%potential > 0) then
                state%temperature = heat%potential_scale*u(heat%potential)
                state%accepted(1) = heat%potential_scale*a(A_TEMPERATURE_OLD)
                state%older(1) = heat%potential_scale*a(A_TEMPERATURE_OLDER)
            end if
            if (water%potential > 0) then
                state%pressure = water%potential_scale*u(water%potential)
                state%accepted(2) = water%potential_scale*a(A_PRESSURE_OLD)
                state%older(2) = water%potential_scale*a(A_PRESSURE_OLDER)
            end if
        end associate
        do law = 1, size(self%forms, kind=int32)
            associate (form => self%forms(law))
                if (form%potential == 0) cycle
                if (form%flux == 0) then
                    state%gradients(:, law) = form%potential_scale*u_x(:, form%potential)
                    ! Cell values have no gradient of their own: one that is an unknown reconstructs their faces.
                    if (form%gradient > 0) then
                        state%drivers(:, law) = form%gradient_scale*u(form%gradient:form%gradient + PLANE_DIMENSION - 1)
                    end if
                    cycle
                end if
                state%fluxes(:, law) = form%flux_scale*u(form%flux:form%flux + PLANE_DIMENSION - 1)
                do d = 1, PLANE_DIMENSION
                    state%divergences(law) = state%divergences(law) + form%flux_scale*u_x(d, form%flux + d - 1)
                end do
                if (form%gradient == 0) cycle
                state%drivers(:, law) = form%gradient_scale*u(form%gradient:form%gradient + PLANE_DIMENSION - 1)
                if (law == tangent_temperature) state%gradients(:, law) = state%drivers(:, law)
            end associate
        end do
    end subroutine read_point

    ! ---- The closure of a law ----

    !> \(\dot s-f\), from the rate of what the law stores.
    pure function read_rate(law, state, storage_rate) result(rate)
        implicit none (type, external)
        integer(int32), intent(in) :: law
        type(type_point_state), intent(in) :: state
        real(real64), intent(in) :: storage_rate
        real(real64) :: rate

        rate = storage_rate
        if (law == tangent_pressure) rate = rate - state%source
    end function read_rate

    pure module subroutine compute_point_law(self, law, state, values)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: self
        integer(int32), intent(in) :: law
        type(type_point_state), intent(in) :: state
        type(type_point_law), intent(inout) :: values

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
    end subroutine compute_point_law

    pure module subroutine compute_point_gradient_slopes(self, law, state, slopes)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: self
        integer(int32), intent(in) :: law
        type(type_point_state), intent(in) :: state
        type(type_gradient_slopes), intent(inout) :: slopes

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
    end subroutine compute_point_gradient_slopes

    ! ---- The rows of a law ----

    !> The rows of the module's header, each in its unit: the conservation row times
    !> \(L/q_s\), the flux row over \(\varphi_s\) and the gradient row over \(q_s\).
    pure module subroutine compute_point_law_residual(self, law, state, rate, f0, f1)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: self
        integer(int32), intent(in) :: law
        type(type_point_state), intent(in) :: state
        real(real64), intent(in) :: rate
        real(real64), intent(inout) :: f0(:)
        real(real64), intent(inout) :: f1(:, :)

        type(type_point_law) :: values
        real(real64) :: resistance(PLANE_DIMENSION)
        integer(int32) :: c

        associate (form => self%forms(law))
            f0(form%potential) = f0(form%potential) + (read_rate(law, state, rate) + state%divergences(law))*form%row_scale
            if ((form%nodal .and. form%flux == 0) .or. form%jump == JUMP_TWO_POINT) then
                ! The gradient of cell values: its mass here, what its faces give it in `weak_form_jump`.
                if (form%gradient > 0) then
                    f0(form%gradient:form%gradient + PLANE_DIMENSION - 1) = state%drivers(:, law)/form%potential_scale
                end if
                return
            end if
            call self%compute_point_law(law, state, values)
            if (form%flux == 0) then
                f1(:, form%potential) = f1(:, form%potential) &
                                        + values%coefficient*form%row_scale*apply_tensor(values%tensor, values%driver)
                return
            end if
            if (form%gradient == 0) then
                resistance = 0.0_real64
                ! A nodal law has its resistance at the vertices.
                if (.not. form%nodal) resistance = apply_tensor(values%tensor/values%coefficient, state%fluxes(:, law))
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
    end subroutine compute_point_law_residual

    pure module subroutine compute_point_law_jacobian(self, law, state, g0, g1, g2, g3)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: self
        integer(int32), intent(in) :: law
        type(type_point_state), intent(in) :: state
        real(real64), intent(inout) :: g0(:, :)
        real(real64), intent(inout) :: g1(:, :, :)
        real(real64), intent(inout) :: g2(:, :, :)
        real(real64), intent(inout) :: g3(:, :, :, :)

        type(type_point_law) :: values
        integer(int32) :: w, d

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
            if ((form%nodal .and. form%flux == 0) .or. form%jump == JUMP_TWO_POINT) then
                if (form%gradient == 0) return
                do d = 1, PLANE_DIMENSION
                    g0(form%gradient + d - 1, form%gradient + d - 1) = form%gradient_scale/form%potential_scale
                end do
                return
            end if
            call self%compute_point_law(law, state, values)
            if (form%flux > 0) then
                call add_flux_rows(self, law, state, values, g0, g1, g2)
            else
                call add_lagrange_row(self, law, state, values, g2, g3)
            end if
        end associate
    end subroutine compute_point_law_jacobian

    !> The slopes of the flux row, of the gradient row and of the divergence.
    pure subroutine add_flux_rows(self, law, state, values, g0, g1, g2)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: self
        integer(int32), intent(in) :: law
        type(type_point_state), intent(in) :: state
        type(type_point_law), intent(in) :: values
        real(real64), intent(inout) :: g0(:, :)
        real(real64), intent(inout) :: g1(:, :, :)
        real(real64), intent(inout) :: g2(:, :, :)

        ! What the coefficient's slopes multiply, in the gradient rows.
        real(real64) :: response(PLANE_DIMENSION)
        integer(int32) :: w, d, j

        associate (form => self%forms(law))
            if (form%gradient == 0) then
                ! A nodal law has its resistance at the vertices.
                if (.not. form%nodal) call add_resistance_slopes(self, law, state, values, g0)
            else
                response = values%coefficient*apply_tensor(values%tensor, values%driver)/form%flux_scale
                do w = 1, size(self%forms, kind=int32)
                    j = self%forms(w)%potential
                    if (j == 0) cycle
                    g0(form%gradient:form%gradient + PLANE_DIMENSION - 1, j) = &
                        values%coefficient_slopes(w)*self%forms(w)%potential_scale*response
                end do
            end if
            do w = 1, size(self%forms, kind=int32)
                j = self%forms(w)%potential
                if (j == 0) cycle
                do d = 1, PLANE_DIMENSION
                    g2(d, form%flux + d - 1, j) = -values%potential_slopes(w)*self%forms(w)%potential_scale/form%potential_scale
                end do
            end do
            do d = 1, PLANE_DIMENSION
                g1(d, form%potential, form%flux + d - 1) = form%flux_scale*form%row_scale
                if (form%gradient > 0) then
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
    pure subroutine add_lagrange_row(self, law, state, values, g2, g3)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: self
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
    pure subroutine add_gradient_slope(self, w, state, slope, row, g2, g3)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: self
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


end submodule weak_form_law
