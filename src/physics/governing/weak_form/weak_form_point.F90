!> Lifecycle of the weak form, and the volume integrands of one quadrature point.
!>
!> The assembly asks for every row of a point at once, and the point holds what
!> was evaluated there, so a Jacobian adds the slopes to its residual's values.
!> The accepted temperature and pressure are auxiliary fields with the same
!> discretisations and units as the unknowns, so a point finds the state it holds
!> again, bit for bit, when the next step asks for its storage.
submodule(physics_governing_weak_form) weak_form_point
    use :: core_physical_constants, only: gravity_acceleration
    implicit none (type, external)

contains

    ! ---- Lifecycle ----

    module procedure initialize_weak_form
        allocate (self%closure, self%boundary, self%free_point)
        call self%closure%initialize(input, ids, porosities)
    end procedure initialize_weak_form

    module procedure destroy_weak_form
        if (allocated(self%closure)) then
            call self%closure%destroy()
            call self%boundary%destroy()
            deallocate (self%closure, self%boundary, self%free_point)
        end if
        call self%history%destroy()
        if (allocated(self%nodal)) deallocate (self%nodal)
        if (allocated(self%points)) deallocate (self%points)
        call self%clear_fault()
    end procedure destroy_weak_form

    module procedure allocate_points
        if (allocated(self%points)) deallocate (self%points)
        allocate (self%points(num_points, num_cells))
        call self%history%initialize(num_points, num_cells)
    end procedure allocate_points

    ! ---- Mutator ----

    module procedure set_layout
        integer(int32) :: fields(3), components(3), order(3), k, offset

        ! The components of a point are numbered field by field in DS order.
        fields = [temperature_field, flux_field, pressure_field]
        components = [1_int32, PLANE_DIMENSION, 1_int32]
        order = 0
        offset = 1
        do k = 0, 2
            if (count(fields == k) > 1) error stop "Two fields of the layout share a number"
            if (.not. any(fields == k)) cycle
            order(findloc(fields, k, dim=1)) = offset
            offset = offset + components(findloc(fields, k, dim=1))
        end do
        if (any(fields >= 0 .and. order == 0)) error stop "The fields of the layout are not numbered from zero"
        self%field_offset(:) = 0
        do k = 1, 3
            if (fields(k) >= 0) self%field_offset(fields(k)) = order(k)
        end do
        self%temperature_component = order(1)
        self%flux_component = order(2)
        self%pressure_component = order(3)
        self%heat_advection = heat_advection .and. order(1) > 0 .and. order(3) > 0
        self%nodal_layout = nodal
        if (nodal .and. (order(1) /= 1 .or. order(3) /= 2)) then
            error stop "The nodal flux needs the temperature as field 0 and the pressure as field 1"
        end if
        self%history_parts(:) = .false.
        self%history_parts(CLOSURE_WATER) = order(3) > 0
        self%history_parts(CLOSURE_ENTHALPY) = order(1) > 0
        self%point_parts = self%history_parts
        self%point_parts(CLOSURE_THERMAL) = order(1) > 0
        ! The nodal Darcy term reads its conductivity at the nodes, the carried heat at the point.
        self%point_parts(CLOSURE_CONDUCTIVITY) = order(3) > 0 .and. (self%heat_advection .or. .not. nodal)
        self%point_parts(CLOSURE_CARRIED) = self%heat_advection
    end procedure set_layout

    module procedure set_scales
        self%flux_scale = flux_scale
        self%pressure_scale = pressure_scale
        self%length_scale = length_scale
        self%temperature_scale = temperature_scale
        self%thermal_scale = thermal_scale
        self%density = density
        self%gravity = gravity
        self%fixed_temperature = fixed_temperature
        self%fixed_pressure = fixed_pressure
    end procedure set_scales

    module procedure set_step
        call self%history%set_step(dt, bdf)
    end procedure set_step

    module procedure shift_storage_history
        call self%history%shift()
    end procedure shift_storage_history

    module procedure clear_fault
        call self%fault%clear()
    end procedure clear_fault

    ! ---- Inquiry and Getter ----

    module procedure has_fault
        recorded = self%fault%is_recorded()
    end procedure has_fault

    module procedure get_fault
        call self%fault%get(slot, temperature, pressure)
    end procedure get_fault

    module procedure get_work
        call self%closure%get_work(evaluations, tangent_evaluations, publications)
    end procedure get_work

    module procedure get_weak_form_conductivity
        value = self%closure%get_saturated_conductivity(slot)
    end procedure get_weak_form_conductivity

    ! ---- Values for the setup and the output ----

    module procedure compute_inverse_mobility
        real(real64) :: conductivity(PLANE_DIMENSION, PLANE_DIMENSION)
        integer(int32) :: k

        conductivity = 0.0_real64
        do k = 1, PLANE_DIMENSION
            conductivity(k, k) = self%closure%get_saturated_conductivity(slot)
        end do
        call invert_mobility(conductivity, self%density, gravity_acceleration, inverse_mobility, ok)
    end procedure compute_inverse_mobility

    !> \(\Lambda^{-1}=\rho g\,K^{-1}\), row major, from a saturated conductivity \(K\) in m/s.
    !>
    !> Fails by returning `ok = .false.` on a nonpositive density or gravity, or
    !> a tensor that is not symmetric positive definite.
    subroutine invert_mobility(conductivity, density, gravity_magnitude, inverse_mobility, ok)
        implicit none (type, external)
        real(real64), intent(in) :: conductivity(PLANE_DIMENSION, PLANE_DIMENSION)
        real(real64), intent(in) :: density
        real(real64), intent(in) :: gravity_magnitude
        real(real64), intent(inout) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION)
        logical, intent(inout) :: ok

        real(real64) :: determinant, weight, asymmetry, scale

        ok = .false.
        if (density <= 0.0_real64 .or. gravity_magnitude <= 0.0_real64) return
        scale = maxval(abs(conductivity))
        if (scale <= 0.0_real64) return
        asymmetry = abs(conductivity(1, 2) - conductivity(2, 1))
        if (asymmetry > 1.0e-12_real64*scale) return
        determinant = conductivity(1, 1)*conductivity(2, 2) - conductivity(1, 2)*conductivity(2, 1)
        if (conductivity(1, 1) <= 0.0_real64 .or. conductivity(2, 2) <= 0.0_real64) return
        if (determinant <= 0.0_real64) return
        weight = density*gravity_magnitude/determinant
        inverse_mobility(1) = weight*conductivity(2, 2)
        inverse_mobility(2) = -weight*conductivity(1, 2)
        inverse_mobility(3) = -weight*conductivity(2, 1)
        inverse_mobility(4) = weight*conductivity(1, 1)
        ok = .true.
    end subroutine invert_mobility

    module procedure describe_state
        real(real64) :: response(NUM_CLOSURE_VALUES), slopes(2, NUM_CLOSURE_SLOPES)
        logical :: everything(NUM_CLOSURE_VALUES)

        everything = .true.
        ok = .false.
        call self%closure%evaluate(self%free_point, slot, temperature, pressure, everything, .true., response, slopes, ok)
        if (.not. ok) return
        values(1) = response(CLOSURE_LIQUID)
        values(2) = response(CLOSURE_ICE)
        values(3) = response(CLOSURE_VAPOR)
        values(4) = response(CLOSURE_THERMAL)
        values(5) = slopes(tangent_temperature, CLOSURE_ENTHALPY)
        values(6) = response(CLOSURE_CONDUCTIVITY)*self%closure%get_saturated_conductivity(slot)
    end procedure describe_state

    ! ---- The point ----

    module procedure read_point
        integer(int32) :: d

        state%cell = cell
        state%point = point
        state%slot = nint(a(A_MATERIAL), int32)
        state%inverse_mobility = a(A_INVERSE_MOBILITY:A_INVERSE_MOBILITY + PLANE_DIMENSION*PLANE_DIMENSION - 1)
        state%source = a(A_SOURCE)
        call self%history%get_step(state%dt, state%lead)
        state%transient = state%dt > 0.0_real64
        state%accepted = [self%fixed_temperature, self%fixed_pressure]
        state%older = state%accepted
        if (self%temperature_component > 0) then
            state%accepted(1) = self%temperature_scale*a(A_TEMPERATURE_OLD)
            state%older(1) = self%temperature_scale*a(A_TEMPERATURE_OLDER)
            state%temperature = self%temperature_scale*u(self%temperature_component)
            state%temperature_unknown_gradient = u_x(:, self%temperature_component)
        else
            state%temperature = self%fixed_temperature
            state%temperature_unknown_gradient = 0.0_real64
        end if
        if (self%pressure_component > 0) then
            state%accepted(2) = self%pressure_scale*a(A_PRESSURE_OLD)
            state%older(2) = self%pressure_scale*a(A_PRESSURE_OLDER)
            state%pressure = self%pressure_scale*u(self%pressure_component)
            state%pressure_unknown_gradient = u_x(:, self%pressure_component)
        else
            state%pressure = self%fixed_pressure
            state%pressure_unknown_gradient = 0.0_real64
        end if
        state%flux_unknown = 0.0_real64
        state%flux_unknown_divergence = 0.0_real64
        if (self%flux_component > 0) then
            state%flux_unknown = u(self%flux_component:self%flux_component + PLANE_DIMENSION - 1)
            do d = 1, PLANE_DIMENSION
                state%flux_unknown_divergence = state%flux_unknown_divergence + u_x(d, self%flux_component + d - 1)
            end do
        end if
    end procedure read_point

    module procedure evaluate_point
        if (.not. allocated(self%points)) error stop "A point is evaluated before the points are allocated"
        ok = .false.
        call self%closure%evaluate(self%points(state%point, state%cell), state%slot, state%temperature, state%pressure, &
                                   self%point_parts, with_tangents, state%values, state%slopes, ok)
        if (.not. ok) call self%fault%note(state%slot, state%temperature, state%pressure)
    end procedure evaluate_point

    ! ---- Volume integrands ----

    module procedure compute_point_residual
        type(type_point_state) :: state

        if (size(x) /= PLANE_DIMENSION) error stop "The weak form is integrated in the intrinsic plane"
        if (.not. allocated(self%points)) error stop "A point is evaluated before the points are allocated"
        call self%read_point(cell, point, u, u_x, a, state)
        call self%history%read(self%closure, self%points(point, cell), point, cell, state%slot, state%accepted, state%older, &
                               self%history_parts, self%fault, ok)
        if (ok) call self%evaluate_point(state, .false., ok)
        if (.not. ok) return
        call self%add_mixed_residual(state, f0, f1)
        if (self%heat_advection) call self%add_advection_residual(state, f0)
        if (self%flux_component == 0 .and. self%pressure_component > 0) call self%add_lagrange_residual(state, f0, f1)
    end procedure compute_point_residual

    module procedure compute_point_jacobian
        type(type_point_state) :: state

        if (size(x) /= PLANE_DIMENSION) error stop "The weak form is integrated in the intrinsic plane"
        call self%read_point(cell, point, u, u_x, a, state)
        call self%evaluate_point(state, .true., ok)
        if (.not. ok) return
        call self%add_mixed_jacobian(state, u_x, g0, g1, g2, g3)
        if (self%heat_advection) call self%add_advection_jacobian(state, g0, g1)
        if (self%flux_component == 0 .and. self%pressure_component > 0) then
            call self%add_lagrange_jacobian(state, g0, g2, g3)
        end if
    end procedure compute_point_jacobian

    !> The heat row, and the flux and conservation rows of a mixed water field.
    !>
    !> Heat storage \(f_0=\dot U/R_T\) and conduction \(f_1=\lambda T_s\nabla u_T/R_T\);
    !> Darcy's law \(f_0=(\mathbf\Lambda^{-1}\mathbf q_l-\rho_l\mathbf g)/p_s\) with
    !> its driver \(f_1=-p_l\mathbf I/p_s\), the liquid pressure and not the solved
    !> \(p_w\); conservation \(f_0=(\dot W+\nabla\cdot\mathbf q_l-s)L/q_s\).
    module procedure add_mixed_residual
        real(real64) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION)
        real(real64) :: flux(PLANE_DIMENSION), resistance(PLANE_DIMENSION)
        real(real64) :: rate, weight, driver
        integer(int32) :: t, q, p, c

        t = self%temperature_component
        q = self%flux_component
        p = self%pressure_component
        if (t > 0) then
            f0(t) = self%history%compute_rate(CLOSURE_ENTHALPY, state%values(CLOSURE_ENTHALPY), state%point, state%cell) &
                    /self%thermal_scale
            weight = state%values(CLOSURE_THERMAL)*self%temperature_scale/self%thermal_scale
            f1(:, t) = weight*state%temperature_unknown_gradient
        end if
        if (q == 0) return

        inverse_mobility = state%inverse_mobility/state%values(CLOSURE_CONDUCTIVITY)
        flux = self%flux_scale*state%flux_unknown
        resistance = resistance_of(inverse_mobility, flux)
        do c = 1, PLANE_DIMENSION
            f0(q + c - 1) = (resistance(c) - self%density*self%gravity(c))/self%pressure_scale
        end do
        driver = state%values(CLOSURE_LIQUID_PRESSURE)/self%pressure_scale
        do c = 1, PLANE_DIMENSION
            f1(c, q + c - 1) = -driver
        end do

        rate = 0.0_real64
        if (state%transient) then
            rate = self%history%compute_rate(CLOSURE_WATER, state%values(CLOSURE_WATER), state%point, state%cell)
        end if
        f0(p) = (rate + self%flux_scale*state%flux_unknown_divergence - state%source)*self%length_scale/self%flux_scale
    end procedure add_mixed_residual

    !> The Jacobian of `add_mixed_residual`, every block of it at one point.
    module procedure add_mixed_jacobian
        real(real64) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION)
        real(real64) :: flux(PLANE_DIMENSION), resistance(PLANE_DIMENSION)
        real(real64) :: weight
        integer(int32) :: t, q, p, c, d

        t = self%temperature_component
        q = self%flux_component
        p = self%pressure_component
        associate (slopes => state%slopes, values => state%values)
            if (t > 0) then
                ! \(\partial f_0^T/\partial T\) and \(\partial f_0^T/\partial p_w\): the storage.
                if (state%transient) then
                    g0(t, t) = slopes(tangent_temperature, CLOSURE_ENTHALPY)*self%temperature_scale*state%lead &
                               /(state%dt*self%thermal_scale)
                    if (p > 0) g0(t, p) = slopes(tangent_pressure, CLOSURE_ENTHALPY)*self%pressure_scale*state%lead &
                                          /(state%dt*self%thermal_scale)
                end if
                ! \(\partial f_1^T/\partial T\), \(\partial f_1^T/\partial p_w\) and \(\partial f_1^T/\partial\nabla T\).
                weight = slopes(tangent_temperature, CLOSURE_THERMAL)*self%temperature_scale**2/self%thermal_scale
                g2(:, t, t) = weight*u_x(:, t)
                if (p > 0) then
                    weight = slopes(tangent_pressure, CLOSURE_THERMAL)*self%pressure_scale*self%temperature_scale/self%thermal_scale
                    g2(:, t, p) = weight*u_x(:, t)
                end if
                weight = values(CLOSURE_THERMAL)*self%temperature_scale/self%thermal_scale
                do c = 1, PLANE_DIMENSION
                    g3(c, c, t, t) = weight
                end do
            end if
            if (q == 0) return

            ! \(\partial f_0^q/\partial\mathbf q=\mathbf\Lambda^{-1}q_s/p_s\).
            weight = self%flux_scale/self%pressure_scale
            inverse_mobility = state%inverse_mobility/values(CLOSURE_CONDUCTIVITY)
            do c = 1, PLANE_DIMENSION
                do d = 1, PLANE_DIMENSION
                    g0(q + c - 1, q + d - 1) = inverse_mobility((c - 1)*PLANE_DIMENSION + d)*weight
                end do
            end do
            flux = self%flux_scale*state%flux_unknown
            resistance = resistance_of(inverse_mobility, flux)
            ! \(\partial f_0^q/\partial p_w=-(\partial\ln k_r/\partial p_w)\mathbf\Lambda^{-1}\mathbf q\): the
            ! row is divided by the pressure scale and the pressure is measured in it.
            do c = 1, PLANE_DIMENSION
                g0(q + c - 1, p) = -slopes(tangent_pressure, CLOSURE_CONDUCTIVITY)*resistance(c)
            end do
            ! \(\partial f_1^q/\partial p_w=-(\partial p_l/\partial p_w)\mathbf I\).
            do c = 1, PLANE_DIMENSION
                g2(c, q + c - 1, p) = -slopes(tangent_pressure, CLOSURE_LIQUID_PRESSURE)
            end do
            ! \(\partial f_0^p/\partial(\nabla\mathbf q)=L\,\mathbf I\).
            do c = 1, PLANE_DIMENSION
                g1(c, p, q + c - 1) = self%length_scale
            end do
            if (state%transient) then
                g0(p, p) = slopes(tangent_pressure, CLOSURE_WATER)*self%pressure_scale*self%length_scale*state%lead &
                           /(state%dt*self%flux_scale)
            end if
            if (t == 0) return

            ! \(\partial f_0^q/\partial T=-(\partial\ln k_r/\partial T)T_s\mathbf\Lambda^{-1}\mathbf q/p_s\).
            do c = 1, PLANE_DIMENSION
                g0(q + c - 1, t) = -slopes(tangent_temperature, CLOSURE_CONDUCTIVITY)*self%temperature_scale*resistance(c) &
                                   /self%pressure_scale
            end do
            ! \(\partial f_1^q/\partial T=-(\partial p_l/\partial T)T_s\mathbf I/p_s\): the cryosuction
            ! block, the temperature gradient's whole effect on the water flux.
            weight = slopes(tangent_temperature, CLOSURE_LIQUID_PRESSURE)*self%temperature_scale/self%pressure_scale
            do c = 1, PLANE_DIMENSION
                g2(c, q + c - 1, t) = -weight
            end do
            ! \(\partial f_0^p/\partial T\): small, the vapour term's temperature dependence.
            if (state%transient) then
                g0(p, t) = slopes(tangent_temperature, CLOSURE_WATER)*self%temperature_scale*self%length_scale*state%lead &
                           /(state%dt*self%flux_scale)
            end if
        end associate
    end procedure add_mixed_jacobian

    !> \(\Lambda^{-1}\mathbf q\), with \(\Lambda^{-1}\) row major.
    pure function resistance_of(inverse_mobility, flux) result(resistance)
        implicit none (type, external)
        real(real64), intent(in) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION)
        real(real64), intent(in) :: flux(PLANE_DIMENSION)
        real(real64) :: resistance(PLANE_DIMENSION)

        integer(int32) :: i, j

        do i = 1, PLANE_DIMENSION
            resistance(i) = 0.0_real64
            do j = 1, PLANE_DIMENSION
                resistance(i) = resistance(i) + inverse_mobility((i - 1)*PLANE_DIMENSION + j)*flux(j)
            end do
        end do
    end function resistance_of

end submodule weak_form_point
