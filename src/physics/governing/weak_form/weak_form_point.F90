!> The volume integrands of one quadrature point, and of one vertex of a cell.
!>
!> The assembly asks for every row of a point at once, and the point holds what
!> was evaluated there, so a Jacobian adds the slopes to its residual's values.
!> A vertex is a point of the cell's vertex quadrature, where a nodal flux has its
!> resistance and nothing else.
submodule(physics_governing_weak_form) weak_form_point
    implicit none (type, external)

contains

    ! ---- The requests of the weak form, beside what answers them so the call folds in ----

    pure module subroutine compute_weak_form_point_residual(self, cell, point, x, u, u_x, a, f0, f1, ok)
        implicit none (type, external)
        class(type_weak_form), intent(inout) :: self
        integer(int32), intent(in) :: cell
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: f0(:)
        real(real64), intent(inout) :: f1(:, :)
        logical, intent(inout) :: ok

        call INTEGRANDS%compute_point_residual(self%layout, self%evaluator, cell, point, x, u, u_x, a, f0, f1, ok)
    end subroutine compute_weak_form_point_residual

    pure module subroutine compute_weak_form_point_jacobian(self, cell, point, x, u, u_x, a, g0, g1, g2, g3, ok)
        implicit none (type, external)
        class(type_weak_form), intent(inout) :: self
        integer(int32), intent(in) :: cell
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: g0(:, :)
        real(real64), intent(inout) :: g1(:, :, :)
        real(real64), intent(inout) :: g2(:, :, :)
        real(real64), intent(inout) :: g3(:, :, :, :)
        logical, intent(inout) :: ok

        call INTEGRANDS%compute_point_jacobian(self%layout, self%evaluator, cell, point, x, u, u_x, a, g0, g1, g2, g3, ok)
    end subroutine compute_weak_form_point_jacobian

    pure module subroutine compute_point_residual(self, layout, evaluator, cell, point, x, u, u_x, a, f0, f1, ok)
        implicit none (type, external)
        class(type_integrands), intent(in) :: self
        class(type_law_layout), intent(in) :: layout
        class(type_closure_evaluator), intent(inout) :: evaluator
        integer(int32), intent(in) :: cell
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: f0(:)
        real(real64), intent(inout) :: f1(:, :)
        logical, intent(inout) :: ok

        if (size(x) /= layout%dimension) error stop "The weak form is integrated in the dimension of the cells"
        if (layout%enriched) then
            call add_enriched_rows(layout, evaluator, cell, point, u, u_x, a, f0, f1, ok)
        else
            call add_point_rows(layout, evaluator, cell, point, u, u_x, a, f0, f1, ok)
        end if
    end subroutine compute_point_residual

    !> The rows of a state whose potentials are whole.
    pure subroutine add_point_rows(layout, evaluator, cell, point, u, u_x, a, f0, f1, ok)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        class(type_closure_evaluator), intent(inout) :: evaluator
        integer(int32), intent(in) :: cell
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: f0(:)
        real(real64), intent(inout) :: f1(:, :)
        logical, intent(inout) :: ok

        type(type_point_state) :: state
        integer(int32) :: law

        call read_cell_point(layout, evaluator, cell, point, u, u_x, a, state)
        call evaluator%read_history(layout, state, ok)
        if (ok) call evaluator%evaluate_point(layout, state, .false., ok)
        if (.not. ok) return
        do law = 1, size(layout%forms, kind=int32)
            if (layout%forms(law)%potential > 0) then
                call layout%compute_point_law_residual(law, state, evaluator%compute_rate(layout, law, state), f0, f1)
            end if
        end do
        if (layout%heat_advection) call layout%add_advection_residual(state, f0)
    end subroutine add_point_rows

    !> The rows of a state whose potentials are sums, which the rows of each part share.
    pure subroutine add_enriched_rows(layout, evaluator, cell, point, u, u_x, a, f0, f1, ok)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        class(type_closure_evaluator), intent(inout) :: evaluator
        integer(int32), intent(in) :: cell
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: f0(:)
        real(real64), intent(inout) :: f1(:, :)
        logical, intent(inout) :: ok

        real(real64) :: whole(size(u)), history(size(a))

        call read_sums(layout, u, a, whole, history)
        call add_point_rows(layout, evaluator, cell, point, whole, u_x, history, f0, f1, ok)
        call unfold_rows(layout%forms, 1_int32, f0)
    end subroutine add_enriched_rows

    !> The state and the history with their numbers per cell added.
    pure subroutine read_sums(layout, u, a, whole, history)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: whole(:)
        real(real64), intent(inout) :: history(:)

        whole = u
        call fold_potentials(layout%forms, 1_int32, whole)
        history = a
        history(A_TEMPERATURE_OLD:A_PRESSURE_OLDER) = a(A_TEMPERATURE_OLD:A_PRESSURE_OLDER) &
                                                      + a(A_TEMPERATURE_OLD + A_TO_CONSTANT:A_PRESSURE_OLDER + A_TO_CONSTANT)
    end subroutine read_sums

    !> Read a cell point, and the step its storage changes over.
    pure subroutine read_cell_point(layout, evaluator, cell, point, u, u_x, a, state)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        class(type_closure_evaluator), intent(in) :: evaluator
        integer(int32), intent(in) :: cell
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        type(type_point_state), intent(inout) :: state

        call layout%read_point(cell, point, u, u_x, a, state)
        call evaluator%get_step(state%dt, state%lead)
        state%transient = state%dt > 0.0_real64
    end subroutine read_cell_point

    !> Read a cell point whose potentials are sums.
    pure subroutine read_enriched_point(layout, evaluator, cell, point, u, u_x, a, state)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        class(type_closure_evaluator), intent(in) :: evaluator
        integer(int32), intent(in) :: cell
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        type(type_point_state), intent(inout) :: state

        real(real64) :: whole(size(u)), history(size(a))

        call read_sums(layout, u, a, whole, history)
        call read_cell_point(layout, evaluator, cell, point, whole, u_x, history, state)
    end subroutine read_enriched_point

    pure module subroutine compute_point_jacobian(self, layout, evaluator, cell, point, x, u, u_x, a, g0, g1, g2, g3, ok)
        implicit none (type, external)
        class(type_integrands), intent(in) :: self
        class(type_law_layout), intent(in) :: layout
        class(type_closure_evaluator), intent(inout) :: evaluator
        integer(int32), intent(in) :: cell
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: g0(:, :)
        real(real64), intent(inout) :: g1(:, :, :)
        real(real64), intent(inout) :: g2(:, :, :)
        real(real64), intent(inout) :: g3(:, :, :, :)
        logical, intent(inout) :: ok

        type(type_point_state) :: state
        integer(int32) :: law

        if (size(x) /= layout%dimension) error stop "The weak form is integrated in the dimension of the cells"
        if (layout%enriched) then
            call read_enriched_point(layout, evaluator, cell, point, u, u_x, a, state)
        else
            call read_cell_point(layout, evaluator, cell, point, u, u_x, a, state)
        end if
        call evaluator%evaluate_point(layout, state, .true., ok)
        if (.not. ok) return
        call evaluator%compute_point_curvatures(layout, state)
        do law = 1, size(layout%forms, kind=int32)
            if (layout%forms(law)%potential > 0) call layout%compute_point_law_jacobian(law, state, g0, g1, g2, g3)
        end do
        if (layout%heat_advection) call layout%add_advection_jacobian(state, g0, g1)
        if (layout%enriched) call unfold_slopes(layout%forms, 1_int32, g0, g1, g2)
    end subroutine compute_point_jacobian

    ! ---- The vertices of a nodal flux ----

    pure module subroutine compute_weak_form_vertex_residual(self, cell, point, x, u, u_x, a, f0, f1, ok)
        implicit none (type, external)
        class(type_weak_form), intent(inout) :: self
        integer(int32), intent(in) :: cell
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: f0(:)
        real(real64), intent(inout) :: f1(:, :)
        logical, intent(inout) :: ok

        call INTEGRANDS%compute_vertex_residual(self%layout, self%evaluator, cell, point, x, u, u_x, a, f0, f1, ok)
    end subroutine compute_weak_form_vertex_residual

    pure module subroutine compute_weak_form_vertex_jacobian(self, cell, point, x, u, u_x, a, g0, g1, g2, g3, ok)
        implicit none (type, external)
        class(type_weak_form), intent(inout) :: self
        integer(int32), intent(in) :: cell
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: g0(:, :)
        real(real64), intent(inout) :: g1(:, :, :)
        real(real64), intent(inout) :: g2(:, :, :)
        real(real64), intent(inout) :: g3(:, :, :, :)
        logical, intent(inout) :: ok

        call INTEGRANDS%compute_vertex_jacobian(self%layout, self%evaluator, cell, point, x, u, u_x, a, g0, g1, g2, g3, ok)
    end subroutine compute_weak_form_vertex_jacobian

    pure module subroutine compute_vertex_residual(self, layout, evaluator, cell, point, x, u, u_x, a, f0, f1, ok)
        implicit none (type, external)
        class(type_integrands), intent(in) :: self
        class(type_law_layout), intent(in) :: layout
        class(type_closure_evaluator), intent(inout) :: evaluator
        integer(int32), intent(in) :: cell
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: f0(:)
        real(real64), intent(inout) :: f1(:, :)
        logical, intent(inout) :: ok

        type(type_point_state) :: state
        type(type_point_law) :: water
        real(real64) :: resistance(MAX_DIMENSION)

        call read_vertex(layout, evaluator, cell, point, x, u, u_x, a, .false., state, water, ok)
        if (.not. ok) return
        resistance = apply_tensor(water%tensor/water%coefficient, state%fluxes(:, tangent_pressure))
        associate (form => layout%forms(tangent_pressure))
            f0(form%flux:form%flux + layout%dimension - 1) = resistance(:layout%dimension)/form%potential_scale
        end associate
    end subroutine compute_vertex_residual

    pure module subroutine compute_vertex_jacobian(self, layout, evaluator, cell, point, x, u, u_x, a, g0, g1, g2, g3, ok)
        implicit none (type, external)
        class(type_integrands), intent(in) :: self
        class(type_law_layout), intent(in) :: layout
        class(type_closure_evaluator), intent(inout) :: evaluator
        integer(int32), intent(in) :: cell
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: g0(:, :)
        real(real64), intent(inout) :: g1(:, :, :)
        real(real64), intent(inout) :: g2(:, :, :)
        real(real64), intent(inout) :: g3(:, :, :, :)
        logical, intent(inout) :: ok

        type(type_point_state) :: state
        type(type_point_law) :: water

        call read_vertex(layout, evaluator, cell, point, x, u, u_x, a, .true., state, water, ok)
        if (.not. ok) return
        call add_resistance_slopes(layout, tangent_pressure, state, water, g0)
        ! A temperature that is a sum has the slopes of its part in its number per cell too.
        call unfold_slopes(layout%forms, 1_int32, g0, g1, g2)
    end subroutine compute_vertex_jacobian

    !> Read a vertex of a cell, its potentials whole, and what the water conducts with there.
    pure subroutine read_vertex(layout, evaluator, cell, point, x, u, u_x, a, with_tangents, state, water, ok)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        class(type_closure_evaluator), intent(inout) :: evaluator
        integer(int32), intent(in) :: cell
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        logical, intent(in) :: with_tangents
        type(type_point_state), intent(inout) :: state
        type(type_point_law), intent(inout) :: water
        logical, intent(inout) :: ok

        real(real64) :: whole(size(u))

        if (size(x) /= layout%dimension) error stop "The weak form is integrated in the dimension of the cells"
        whole = u
        call fold_potentials(layout%forms, 1_int32, whole)
        call layout%read_point(cell, point, whole, u_x, a, state)
        call evaluator%evaluate_vertex(state, with_tangents, ok)
        if (ok) call layout%compute_point_law(tangent_pressure, state, water)
    end subroutine read_vertex

    ! ---- The evaluator at a cell point, here so the calls fold in ----

    pure module subroutine get_step(self, dt, lead)
        implicit none (type, external)
        class(type_closure_evaluator), intent(in) :: self
        real(real64), intent(inout) :: dt, lead

        call self%history%get_step(dt, lead)
    end subroutine get_step

    pure module subroutine evaluate_point(self, layout, state, with_tangents, ok)
        implicit none (type, external)
        class(type_closure_evaluator), intent(inout) :: self
        class(type_law_layout), intent(in) :: layout
        type(type_point_state), intent(inout) :: state
        logical, intent(in) :: with_tangents
        logical, intent(inout) :: ok

        if (.not. allocated(self%points)) error stop "A point is evaluated before the points are allocated"
        ok = .false.
        call self%closure%evaluate(self%points(state%point, state%cell), state%slot, state%temperature, state%pressure, &
                                   layout%point_parts, with_tangents, state%values, state%slopes, ok)
        if (.not. ok) then
            call self%fault%note(state%slot, state%temperature, state%pressure)
            return
        end if
        call set_conducted_gradient(layout%forms(tangent_temperature), state)
    end subroutine evaluate_point

    pure module subroutine evaluate_vertex(self, state, with_tangents, ok)
        implicit none (type, external)
        class(type_closure_evaluator), intent(inout) :: self
        type(type_point_state), intent(inout) :: state
        logical, intent(in) :: with_tangents
        logical, intent(inout) :: ok

        logical :: flow(CLOSURE_COUNT)

        if (.not. allocated(self%points)) error stop "A point is evaluated before the points are allocated"
        flow = NO_PARTS
        flow(CLOSURE_CONDUCTIVITY) = .true.
        ok = .false.
        call self%closure%evaluate(self%points(state%point, state%cell), state%slot, state%temperature, state%pressure, &
                                   flow, with_tangents, state%values, state%slopes, ok)
        if (.not. ok) call self%fault%note(state%slot, state%temperature, state%pressure)
    end subroutine evaluate_vertex

    pure module subroutine read_history(self, layout, state, ok)
        implicit none (type, external)
        class(type_closure_evaluator), intent(inout) :: self
        class(type_law_layout), intent(in) :: layout
        type(type_point_state), intent(in) :: state
        logical, intent(inout) :: ok

        if (.not. allocated(self%points)) error stop "A point is evaluated before the points are allocated"
        call self%history%read(self%closure, self%points(state%point, state%cell), state%point, state%cell, state%slot, &
                               state%accepted, state%older, layout%history_parts, self%fault, ok)
    end subroutine read_history

    pure module function compute_point_rate(self, layout, law, state) result(rate)
        implicit none (type, external)
        class(type_closure_evaluator), intent(in) :: self
        class(type_law_layout), intent(in) :: layout
        integer(int32), intent(in) :: law
        type(type_point_state), intent(in) :: state
        real(real64) :: rate

        rate = 0.0_real64
        associate (storage => layout%forms(law)%storage)
            if (state%transient) rate = self%history%compute_rate(storage, state%values(storage), state%point, state%cell)
        end associate
    end function compute_point_rate

end submodule weak_form_point
