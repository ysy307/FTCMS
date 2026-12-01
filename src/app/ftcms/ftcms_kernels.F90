!> The heat and water weak forms, as the integrands of one quadrature point.
!>
!> \(T\) in \(H^1\); the water either as the mixed pair \(\mathbf q_l\) in
!> \(H(\mathrm{div})\) and \(p_w\) in \(L^2\), or as \(p_w\) in \(H^1\)
!> (`ftcms_kernels_lagrange`):
!>
!> \[
!>   R_T(w)=\bigl(\dot U(T,p_w),w\bigr)+(\lambda\nabla T,\nabla w),
!> \]
!> \[
!>   R_q(\mathbf v)=(\mathbf\Lambda^{-1}(T,p_w)\mathbf q_l-\rho_l\mathbf g,\mathbf v)
!>   -(p_l(T,p_w),\nabla\cdot\mathbf v),
!> \]
!> \[
!>   R_p(\omega)=\bigl(\dot W(T,p_w)+\nabla\cdot\mathbf q_l-s,\omega\bigr),
!> \]
!>
!> with \(\dot X=(c_0X+c_1X^n+c_2X^{n-1})/\Delta t\), the BDF rate. The
!> assembly asks for every row of a point at once, and the point holds what was
!> evaluated there, so a Jacobian adds the tangents to its residual's values.
!>
!> ## What is coupled, and where
!>
!> Every constitutive value comes from the closure, which is the repository's
!> own governing models. Cryosuction enters once, as \(p_l=-\psi_{\mathrm{eff}}(T,p_w)\)
!> in the Darcy row, and nothing adds a second temperature-driven water flux.
!>
!> ## The history
!>
!> The accepted temperature and pressure are auxiliary fields with the same
!> discretisations and units as the unknowns. Their stored water and enthalpy
!> are kept at (q, cell) and shifted with the fields, so the storage rate is a
!> difference of one function of the state. A point still holds the accepted
!> state when the next step first asks for its storage, which then costs nothing.
!>
!> Heat carried by the liquid is added in `ftcms_kernels_advection`.
submodule(app_ftcms_closure) ftcms_kernels
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    implicit none (type, external)

contains

    ! ---- Lifecycle ----

    module procedure initialize_physics
        call self%closure%initialize(input, ids, porosities)
    end procedure initialize_physics

    module procedure destroy_physics
        integer(int32) :: id

        call self%closure%destroy()
        do id = 1, PHYSICS_TYPES_COUNT
            call self%managers(id)%destroy()
        end do
        self%slots(:) = type_boundary_slot()
        self%num_slots = 0
        self%time = 0.0_real64
        self%nodal = type_nodal_flux()
        self%free_point%published = .false.
        if (allocated(self%points)) then
            deallocate (self%points, self%accepted_water, self%accepted_enthalpy, self%older_water, self%older_enthalpy, &
                        self%accepted_known, self%older_known)
        end if
        call self%clear_fault()
    end procedure destroy_physics

    module procedure allocate_points
        if (allocated(self%points)) then
            deallocate (self%points, self%accepted_water, self%accepted_enthalpy, self%older_water, self%older_enthalpy, &
                        self%accepted_known, self%older_known)
        end if
        allocate (self%points(num_points, num_cells))
        allocate (self%accepted_water(num_points, num_cells), source=0.0_real64)
        allocate (self%accepted_enthalpy(num_points, num_cells), source=0.0_real64)
        allocate (self%older_water(num_points, num_cells), source=0.0_real64)
        allocate (self%older_enthalpy(num_points, num_cells), source=0.0_real64)
        allocate (self%accepted_known(num_points, num_cells), self%older_known(num_points, num_cells), source=.false.)
    end procedure allocate_points

    ! ---- Setter ----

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
        self%history_parts(PART_WATER) = order(3) > 0
        self%history_parts(PART_ENTHALPY) = order(1) > 0
        self%point_parts = self%history_parts
        self%point_parts(PART_HEAT) = order(1) > 0
        ! The nodal Darcy term reads its conductivity at the nodes, the carried heat at the point.
        self%point_parts(PART_FLOW) = order(3) > 0 .and. (self%heat_advection .or. .not. nodal)
        self%point_parts(PART_CARRIED) = self%heat_advection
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
        self%dt = dt
        self%bdf = bdf
    end procedure set_step

    module procedure shift_storage_history
        if (.not. allocated(self%accepted_known)) return
        self%older_water(:, :) = self%accepted_water
        self%older_enthalpy(:, :) = self%accepted_enthalpy
        self%older_known(:, :) = self%accepted_known
        self%accepted_known(:, :) = .false.
    end procedure shift_storage_history

    ! ---- Fault ----

    module procedure clear_fault
        self%fault = .false.
        self%fault_slot = 0
        self%fault_temperature = 0.0_real64
        self%fault_pressure = 0.0_real64
    end procedure clear_fault

    module procedure has_fault
        recorded = self%fault
    end procedure has_fault

    module procedure get_fault
        slot = self%fault_slot
        temperature = self%fault_temperature
        pressure = self%fault_pressure
    end procedure get_fault

    module procedure note_fault
        if (self%fault) return
        self%fault = .true.
        self%fault_slot = slot
        self%fault_temperature = temperature
        self%fault_pressure = pressure
    end procedure note_fault

    ! ---- Getter ----

    module procedure get_work
        call self%closure%get_work(evaluations, tangent_evaluations, publications)
    end procedure get_work

    module procedure get_physics_saturated_conductivity
        value = self%closure%get_saturated_conductivity(slot)
    end procedure get_physics_saturated_conductivity

    module procedure describe_state
        ok = .false.
        call self%closure%evaluate(self%free_point, slot, temperature, pressure, ALL_PARTS, .true., ok)
        if (.not. ok) return
        associate (response => self%free_point%response)
            values(1) = response%liquid_content
            values(2) = response%ice_content
            values(3) = response%vapor_content
            values(4) = response%thermal_conductivity
            values(5) = self%free_point%tangents%denthalpy_dtemperature
            values(6) = response%relative_conductivity*self%closure%get_saturated_conductivity(slot)
        end associate
    end procedure describe_state

    ! ---- The point ----

    module procedure read_point
        integer(int32) :: d

        state%cell = cell
        state%point = point
        state%slot = nint(a(A_MATERIAL), int32)
        state%inverse_mobility = a(A_INVERSE_MOBILITY:A_INVERSE_MOBILITY + PLANE_DIMENSION*PLANE_DIMENSION - 1)
        state%source = a(A_SOURCE)
        state%temperature_old = self%fixed_temperature
        state%temperature_older = self%fixed_temperature
        state%pressure_old = self%fixed_pressure
        state%pressure_older = self%fixed_pressure
        if (self%temperature_component > 0) then
            state%temperature_old = self%temperature_scale*a(A_TEMPERATURE_OLD)
            state%temperature_older = self%temperature_scale*a(A_TEMPERATURE_OLDER)
            state%temperature = self%temperature_scale*u(self%temperature_component)
            state%temperature_unknown_gradient = u_x(:, self%temperature_component)
        else
            state%temperature = self%fixed_temperature
            state%temperature_unknown_gradient = 0.0_real64
        end if
        if (self%pressure_component > 0) then
            state%pressure_old = self%pressure_scale*a(A_PRESSURE_OLD)
            state%pressure_older = self%pressure_scale*a(A_PRESSURE_OLDER)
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
        associate (point => self%points(state%point, state%cell))
            call self%closure%evaluate(point, state%slot, state%temperature, state%pressure, self%point_parts, &
                                       with_tangents, ok)
            state%response = point%response
            state%tangents = point%tangents
        end associate
        if (.not. ok) call self%note_fault(state%slot, state%temperature, state%pressure)
    end procedure evaluate_point

    module procedure read_history
        ok = .true.
        if (.not. self%dt > 0.0_real64) return
        if (.not. allocated(self%points)) error stop "The storage history is used before it is allocated"
        associate (point => self%points(state%point, state%cell), q => state%point, c => state%cell)
            if (.not. self%accepted_known(q, c)) then
                call self%closure%evaluate(point, state%slot, state%temperature_old, state%pressure_old, &
                                           self%history_parts, .false., ok)
                if (.not. ok) then
                    call self%note_fault(state%slot, state%temperature_old, state%pressure_old)
                    return
                end if
                self%accepted_water(q, c) = point%response%stored_water
                self%accepted_enthalpy(q, c) = point%response%enthalpy
                self%accepted_known(q, c) = .true.
            end if
            if (self%older_known(q, c) .or. abs(self%bdf(3)) <= 0.0_real64) return
            call self%closure%evaluate(point, state%slot, state%temperature_older, state%pressure_older, &
                                       self%history_parts, .false., ok)
            if (.not. ok) then
                call self%note_fault(state%slot, state%temperature_older, state%pressure_older)
                return
            end if
            self%older_water(q, c) = point%response%stored_water
            self%older_enthalpy(q, c) = point%response%enthalpy
            self%older_known(q, c) = .true.
        end associate
    end procedure read_history

    module procedure storage_rate
        associate (q => state%point, c => state%cell)
            if (enthalpy) then
                rate = self%bdf(1)*state%response%enthalpy
                rate = rate + self%bdf(2)*self%accepted_enthalpy(q, c)
                rate = rate + self%bdf(3)*self%older_enthalpy(q, c)
            else
                rate = self%bdf(1)*state%response%stored_water
                rate = rate + self%bdf(2)*self%accepted_water(q, c)
                rate = rate + self%bdf(3)*self%older_water(q, c)
            end if
        end associate
        rate = rate/self%dt
    end procedure storage_rate

    ! ---- Volume integrands ----

    module procedure compute_point_residual
        type(type_point_state) :: state

        if (size(x) /= PLANE_DIMENSION) error stop "The weak form is integrated in the intrinsic plane"
        call self%read_point(cell, point, u, u_x, a, state)
        call self%read_history(state, ok)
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
            f0(t) = self%storage_rate(state, .true.)/self%thermal_scale
            weight = state%response%thermal_conductivity*self%temperature_scale/self%thermal_scale
            f1(:, t) = weight*state%temperature_unknown_gradient
        end if
        if (q == 0) return

        inverse_mobility = state%inverse_mobility/state%response%relative_conductivity
        flux = self%flux_scale*state%flux_unknown
        resistance = resistance_of(inverse_mobility, flux)
        do c = 1, PLANE_DIMENSION
            f0(q + c - 1) = (resistance(c) - self%density*self%gravity(c))/self%pressure_scale
        end do
        driver = state%response%liquid_pressure/self%pressure_scale
        do c = 1, PLANE_DIMENSION
            f1(c, q + c - 1) = -driver
        end do

        rate = 0.0_real64
        if (self%dt > 0.0_real64) rate = self%storage_rate(state, .false.)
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
        associate (tangents => state%tangents, response => state%response)
            if (t > 0) then
                ! \(\partial f_0^T/\partial T\) and \(\partial f_0^T/\partial p_w\): the storage.
                if (self%dt > 0.0_real64) then
                    g0(t, t) = tangents%denthalpy_dtemperature*self%temperature_scale*self%bdf(1) &
                               /(self%dt*self%thermal_scale)
                    if (p > 0) g0(t, p) = tangents%denthalpy_dpressure*self%pressure_scale*self%bdf(1) &
                                          /(self%dt*self%thermal_scale)
                end if
                ! \(\partial f_1^T/\partial T\), \(\partial f_1^T/\partial p_w\) and \(\partial f_1^T/\partial\nabla T\).
                weight = tangents%dthermal_dtemperature*self%temperature_scale**2/self%thermal_scale
                g2(:, t, t) = weight*u_x(:, t)
                if (p > 0) then
                    weight = tangents%dthermal_dpressure*self%pressure_scale*self%temperature_scale/self%thermal_scale
                    g2(:, t, p) = weight*u_x(:, t)
                end if
                weight = response%thermal_conductivity*self%temperature_scale/self%thermal_scale
                do c = 1, PLANE_DIMENSION
                    g3(c, c, t, t) = weight
                end do
            end if
            if (q == 0) return

            ! \(\partial f_0^q/\partial\mathbf q=\mathbf\Lambda^{-1}q_s/p_s\).
            weight = self%flux_scale/self%pressure_scale
            inverse_mobility = state%inverse_mobility/response%relative_conductivity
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
                g0(q + c - 1, p) = -tangents%dlog_conductivity_dpressure*resistance(c)
            end do
            ! \(\partial f_1^q/\partial p_w=-(\partial p_l/\partial p_w)\mathbf I\).
            do c = 1, PLANE_DIMENSION
                g2(c, q + c - 1, p) = -tangents%dliquid_dpressure
            end do
            ! \(\partial f_0^p/\partial(\nabla\mathbf q)=L\,\mathbf I\).
            do c = 1, PLANE_DIMENSION
                g1(c, p, q + c - 1) = self%length_scale
            end do
            if (self%dt > 0.0_real64) then
                g0(p, p) = tangents%dwater_dpressure*self%pressure_scale*self%length_scale*self%bdf(1) &
                           /(self%dt*self%flux_scale)
            end if
            if (t == 0) return

            ! \(\partial f_0^q/\partial T=-(\partial\ln k_r/\partial T)T_s\mathbf\Lambda^{-1}\mathbf q/p_s\).
            do c = 1, PLANE_DIMENSION
                g0(q + c - 1, t) = -tangents%dlog_conductivity_dtemperature*self%temperature_scale*resistance(c) &
                                   /self%pressure_scale
            end do
            ! \(\partial f_1^q/\partial T=-(\partial p_l/\partial T)T_s\mathbf I/p_s\): the cryosuction
            ! block, the temperature gradient's whole effect on the water flux.
            weight = tangents%dliquid_dtemperature*self%temperature_scale/self%pressure_scale
            do c = 1, PLANE_DIMENSION
                g2(c, q + c - 1, t) = -weight
            end do
            ! \(\partial f_0^p/\partial T\): small, the vapour term's temperature dependence.
            if (self%dt > 0.0_real64) then
                g0(p, t) = tangents%dwater_dtemperature*self%temperature_scale*self%length_scale*self%bdf(1) &
                           /(self%dt*self%flux_scale)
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

end submodule ftcms_kernels
