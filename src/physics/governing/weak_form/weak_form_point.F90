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
        integer(int32), parameter :: COMPONENTS(MAX_LAW_FIELDS) = [1_int32, PLANE_DIMENSION, PLANE_DIMENSION, &
                                                                   1_int32, PLANE_DIMENSION, PLANE_DIMENSION]
        integer(int32) :: fields(MAX_LAW_FIELDS), first(MAX_LAW_FIELDS), k, offset

        ! The components of a point are numbered field by field in DS order.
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
            heat%storage = CLOSURE_ENTHALPY
            heat%coefficient = CLOSURE_THERMAL
            water%potential = first(4)
            water%flux = first(5)
            water%gradient = first(6)
            water%storage = CLOSURE_WATER
            water%coefficient = CLOSURE_CONDUCTIVITY
            water%nodal = nodal
            if (any(self%forms%potential == 0 .and. self%forms%flux > 0)) error stop "A flux of the layout has no potential"
            if (any(self%forms%flux == 0 .and. self%forms%gradient > 0)) error stop "A gradient of the layout has no flux"
            if (nodal .and. (heat%potential /= 1 .or. water%potential /= 2)) then
                error stop "The nodal flux needs the temperature as field 0 and the pressure as field 1"
            end if
            self%heat_advection = heat_advection .and. heat%potential > 0 .and. water%potential > 0
            self%history_parts(:) = .false.
            self%history_parts(CLOSURE_WATER) = water%potential > 0
            self%history_parts(CLOSURE_ENTHALPY) = heat%potential > 0
            self%point_parts = self%history_parts
            self%point_parts(CLOSURE_THERMAL) = heat%potential > 0
            ! The nodal Darcy term reads its conductivity at the nodes, the carried heat at the point.
            self%point_parts(CLOSURE_CONDUCTIVITY) = water%potential > 0 .and. (self%heat_advection .or. .not. nodal)
            self%point_parts(CLOSURE_CARRIED) = self%heat_advection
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
        integer(int32) :: law, d

        state%cell = cell
        state%point = point
        state%slot = nint(a(A_MATERIAL), int32)
        state%inverse_mobility = a(A_INVERSE_MOBILITY:A_INVERSE_MOBILITY + PLANE_DIMENSION*PLANE_DIMENSION - 1)
        state%source = a(A_SOURCE)
        call self%history%get_step(state%dt, state%lead)
        state%transient = state%dt > 0.0_real64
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
    end procedure read_point

    module procedure evaluate_point
        if (.not. allocated(self%points)) error stop "A point is evaluated before the points are allocated"
        ok = .false.
        call self%closure%evaluate(self%points(state%point, state%cell), state%slot, state%temperature, state%pressure, &
                                   self%point_parts, with_tangents, state%values, state%slopes, ok)
        if (.not. ok) then
            call self%fault%note(state%slot, state%temperature, state%pressure)
            return
        end if
        ! The temperature of a mixed pair is discontinuous: its gradient is the one its flux conducts down.
        associate (heat => self%forms(tangent_temperature))
            if (heat%flux > 0 .and. heat%gradient == 0) then
                state%gradients(:, tangent_temperature) = -state%fluxes(:, tangent_temperature)/state%values(CLOSURE_THERMAL)
            end if
        end associate
    end procedure evaluate_point

    ! ---- Volume integrands ----

    module procedure compute_point_residual
        type(type_point_state) :: state
        integer(int32) :: law

        if (size(x) /= PLANE_DIMENSION) error stop "The weak form is integrated in the intrinsic plane"
        if (.not. allocated(self%points)) error stop "A point is evaluated before the points are allocated"
        call self%read_point(cell, point, u, u_x, a, state)
        call self%history%read(self%closure, self%points(point, cell), point, cell, state%slot, state%accepted, state%older, &
                               self%history_parts, self%fault, ok)
        if (ok) call self%evaluate_point(state, .false., ok)
        if (.not. ok) return
        do law = 1, size(self%forms, kind=int32)
            if (self%forms(law)%potential > 0) call self%compute_point_law_residual(law, state, f0, f1)
        end do
        if (self%heat_advection) call self%add_advection_residual(state, f0)
    end procedure compute_point_residual

    module procedure compute_point_jacobian
        type(type_point_state) :: state
        integer(int32) :: law

        if (size(x) /= PLANE_DIMENSION) error stop "The weak form is integrated in the intrinsic plane"
        call self%read_point(cell, point, u, u_x, a, state)
        call self%evaluate_point(state, .true., ok)
        if (.not. ok) return
        call self%compute_point_curvatures(state)
        do law = 1, size(self%forms, kind=int32)
            if (self%forms(law)%potential > 0) call self%compute_point_law_jacobian(law, state, g0, g1, g2, g3)
        end do
        if (self%heat_advection) call self%add_advection_jacobian(state, g0, g1)
    end procedure compute_point_jacobian

end submodule weak_form_point
