!> The boundary integrands.
!>
!> A natural condition is integrated by the face assembly, which asks for it by
!> slot.
submodule(physics_governing_weak_form) weak_form_face
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    implicit none (type, external)

contains

    ! ---- The requests of the weak form, beside what answers them so the call folds in ----

    pure module subroutine compute_weak_form_face_residual(self, boundary, x, normal, center, extent, u, u_x, a, f0, f1, ok)
        implicit none (type, external)
        class(type_weak_form), intent(inout) :: self
        integer(int32), intent(in) :: boundary
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: normal(:)
        real(real64), intent(in) :: center(:)
        real(real64), intent(in) :: extent
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: f0(:)
        real(real64), intent(inout) :: f1(:, :)
        logical, intent(inout) :: ok

        call INTEGRANDS%compute_face_residual(self%layout, self%evaluator, self%boundary, boundary, x, normal, center, &
                                              extent, u, u_x, a, f0, f1, ok)
    end subroutine compute_weak_form_face_residual

    pure module subroutine compute_weak_form_face_jacobian(self, boundary, x, normal, center, extent, u, u_x, a, g0, g1, g2, &
                                                           g3, ok)
        implicit none (type, external)
        class(type_weak_form), intent(inout) :: self
        integer(int32), intent(in) :: boundary
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: normal(:)
        real(real64), intent(in) :: center(:)
        real(real64), intent(in) :: extent
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: g0(:, :)
        real(real64), intent(inout) :: g1(:, :, :)
        real(real64), intent(inout) :: g2(:, :, :)
        real(real64), intent(inout) :: g3(:, :, :, :)
        logical, intent(inout) :: ok

        call INTEGRANDS%compute_face_jacobian(self%layout, self%evaluator, self%boundary, boundary, x, normal, center, &
                                              extent, u, u_x, a, g0, g1, g2, g3, ok)
    end subroutine compute_weak_form_face_jacobian

    ! ---- Boundary integrands ----

    !> \(f_0^\partial=-q_\mathrm{in}(u)\,s_\mathrm{row}\) of an inflow, the
    !> potential flux \(q_\mathrm{pot}\,s_\mathrm{row}\) of a seepage face, and
    !> \(\varphi_D\,\mathbf n/\varphi_s\) on the flux row of a law with a flux.
    !>
    !> A seepage face is held between its bounds by the variable bounds of the
    !> solve, not here: its flux is the same at every state, so the residual stays
    !> smooth and the bound alone switches the face. The prescribed potential on a
    !> flux row is the boundary term of \(-(\varphi,\nabla\cdot\mathbf v)\) integrated by
    !> parts: the prescribed temperature, or the liquid pressure the closure gives at
    !> the boundary temperature and the prescribed pore pressure; its tangent in
    !> \(T\) is not assembled, so Newton sees it lagged in \(T\).
    pure module subroutine compute_face_residual(self, layout, evaluator, conditions, boundary, x, normal, center, extent, u, u_x, &
                                                 a, f0, f1, ok)
        implicit none (type, external)
        class(type_integrands), intent(in) :: self
        class(type_law_layout), intent(in) :: layout
        class(type_closure_evaluator), intent(inout) :: evaluator
        class(type_boundary_terms), intent(inout) :: conditions
        integer(int32), intent(in) :: boundary
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: normal(:)
        real(real64), intent(in) :: center(:)
        real(real64), intent(in) :: extent
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: f0(:)
        real(real64), intent(inout) :: f1(:, :)
        logical, intent(inout) :: ok

        real(real64) :: whole(size(u))
        integer(int32) :: kind, component

        if (size(normal) /= layout%dimension) error stop "The weak form is integrated in the dimension of the cells"
        whole = u
        if (layout%enriched) call fold_potentials(layout%forms, 1_int32, whole)
        call conditions%get_role(boundary, kind, component)
        if (is_weak(layout, kind, component)) then
            call self%compute_face_weak_residual(layout, evaluator, conditions, boundary, x, normal, center, extent, whole, &
                                                 u_x, a, f0, f1, ok)
        else
            call add_natural_residual(layout, evaluator, conditions, boundary, normal, whole, a, f0, ok)
        end if
        if (layout%enriched) call unfold_rows(layout%forms, 1_int32, f0)
    end subroutine compute_face_residual

    !> Whether a slot enters every row of a form whose cells meet across faces, as a
    !> potential held weakly: a prescribed one, or the face unknown of such a form.
    pure function is_weak(layout, kind, component) result(weak)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        integer(int32), intent(in) :: kind
        integer(int32), intent(in) :: component
        logical :: weak

        weak = kind == SLOT_WEAK_POTENTIAL .or. kind == SLOT_OPEN_FLUX
        if (kind == SLOT_FACE_INFLOW .or. kind == SLOT_FACE_SEEPAGE) then
            weak = layout%forms(law_of(layout%forms, component))%jump /= JUMP_NONE
        end if
    end function is_weak

    !> A condition that enters the rows of one potential or of one flux.
    pure subroutine add_natural_residual(layout, evaluator, conditions, boundary, normal, u, a, f0, ok)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        class(type_closure_evaluator), intent(inout) :: evaluator
        class(type_boundary_terms), intent(inout) :: conditions
        integer(int32), intent(in) :: boundary
        real(real64), intent(in) :: normal(:)
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: f0(:)
        logical, intent(inout) :: ok

        real(real64) :: values(CLOSURE_COUNT), slopes(2, CLOSURE_SLOPES_COUNT), temperature, potential, slope
        integer(int32) :: kind, component, law, material, d

        call conditions%get_role(boundary, kind, component)
        select case (kind)
        case (SLOT_INFLOW)
            call conditions%compute_inflow(boundary, u(component), f0(component), slope)
        case (SLOT_SEEPAGE)
            call conditions%compute_seepage_flux(boundary, f0(component))
        case (SLOT_FACE_INFLOW, SLOT_FACE_SEEPAGE)
            call add_face_residual(layout, conditions, boundary, normal, u, f0)
        case (SLOT_POTENTIAL)
            law = tangent_pressure
            if (component == layout%forms(tangent_temperature)%potential) law = tangent_temperature
            call conditions%compute_potential(boundary, potential)
            if (law == tangent_pressure) then
                material = nint(a(A_MATERIAL), int32)
                call read_boundary_temperature(layout, conditions, boundary, u, temperature)
                ok = .false.
                ! The liquid pressure comes with the phase split: no other value is read.
                call evaluator%evaluate_free(material, temperature, potential, NO_PARTS, .false., values, slopes, ok)
                if (.not. ok) then
                    call evaluator%note_fault(material, temperature, potential)
                    f0(layout%forms(law)%flux:layout%forms(law)%flux + layout%dimension - 1) = ieee_value(1.0_real64, &
                                                                                                         ieee_quiet_nan)
                    return
                end if
                potential = values(CLOSURE_LIQUID_PRESSURE)
            end if
            do d = 1, layout%dimension
                f0(layout%forms(law)%flux + d - 1) = potential*normal(d)/layout%forms(law)%potential_scale
            end do
        case default
            error stop "An essential slot has no boundary integrand"
        end select
    end subroutine add_natural_residual

    !> The rows of a face unknown \(\hat\varphi\) of a law whose flux is an unknown.
    !>
    !> The flux row takes \(\hat\varphi\,\mathbf n/\varphi_s\), as it takes a
    !> prescribed potential, and the face row is
    !> \(q_\mathrm{out}(\hat\varphi)\,s_\mathrm{row}-\mathbf q_h\cdot\mathbf n\,s_\mathrm{row}\):
    !> the condition's outflow, or a seepage face's potential flux, against the flux.
    pure subroutine add_face_residual(layout, conditions, slot, normal, u, f0)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        class(type_boundary_terms), intent(inout) :: conditions
        integer(int32), intent(in) :: slot
        real(real64), intent(in) :: normal(:)
        real(real64), intent(in) :: u(:)
        real(real64), intent(inout) :: f0(:)

        real(real64) :: row, slope
        integer(int32) :: kind, component, d

        call conditions%get_role(slot, kind, component)
        associate (form => layout%forms(law_of(layout%forms, component)))
            do d = 1, layout%dimension
                f0(form%flux + d - 1) = u(component)*normal(d)
            end do
            call compute_face_condition(conditions, slot, kind, u(component), row, slope)
            f0(component) = row - dot_product(u(form%flux:form%flux + layout%dimension - 1), normal)*form%flux_scale &
                            *form%row_scale
        end associate
    end subroutine add_face_residual

    !> The temperature of a face point of one slot: the one prescribed there, where the
    !> unknown has no trace, and the unknown's otherwise.
    pure subroutine read_boundary_temperature(layout, conditions, slot, u, temperature)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        class(type_boundary_terms), intent(inout) :: conditions
        integer(int32), intent(in) :: slot
        real(real64), intent(in) :: u(:)
        real(real64), intent(inout) :: temperature

        integer(int32) :: prescribed

        temperature = layout%fixed_temperature
        associate (heat => layout%forms(tangent_temperature))
            if (heat%potential == 0) return
            temperature = heat%potential_scale*u(heat%potential)
            prescribed = conditions%find_beside(slot, SLOT_POTENTIAL, heat%potential)
            if (prescribed == 0) prescribed = conditions%find_beside(slot, SLOT_WEAK_POTENTIAL, heat%potential)
        end associate
        if (prescribed > 0) call conditions%compute_potential(prescribed, temperature)
    end subroutine read_boundary_temperature

    !> \(g_0^\partial=-(\partial q_\mathrm{in}/\partial u)\,s_u\,s_\mathrm{row}\) of an
    !> inflow; the other natural conditions of one row do not depend on the state.
    pure module subroutine compute_face_jacobian(self, layout, evaluator, conditions, boundary, x, normal, center, extent, u, u_x, &
                                                 a, g0, g1, g2, g3, ok)
        implicit none (type, external)
        class(type_integrands), intent(in) :: self
        class(type_law_layout), intent(in) :: layout
        class(type_closure_evaluator), intent(inout) :: evaluator
        class(type_boundary_terms), intent(inout) :: conditions
        integer(int32), intent(in) :: boundary
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: normal(:)
        real(real64), intent(in) :: center(:)
        real(real64), intent(in) :: extent
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: g0(:, :)
        real(real64), intent(inout) :: g1(:, :, :)
        real(real64), intent(inout) :: g2(:, :, :)
        real(real64), intent(inout) :: g3(:, :, :, :)
        logical, intent(inout) :: ok

        real(real64) :: whole(size(u)), row
        integer(int32) :: kind, component

        whole = u
        if (layout%enriched) call fold_potentials(layout%forms, 1_int32, whole)
        call conditions%get_role(boundary, kind, component)
        if (is_weak(layout, kind, component)) then
            call self%compute_face_weak_jacobian(layout, evaluator, conditions, boundary, x, normal, center, extent, whole, &
                                                 u_x, a, g0, g1, g2, g3, ok)
        else if (kind == SLOT_INFLOW) then
            call conditions%compute_inflow(boundary, whole(component), row, g0(component, component))
        else if (kind == SLOT_FACE_INFLOW .or. kind == SLOT_FACE_SEEPAGE) then
            call add_face_jacobian(layout, conditions, boundary, normal, whole, g0)
        end if
        if (layout%enriched) call unfold_slopes(layout%forms, 1_int32, g0, g1, g2)
    end subroutine compute_face_jacobian

    !> The Jacobian of `add_face_residual`.
    pure subroutine add_face_jacobian(layout, conditions, slot, normal, u, g0)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        class(type_boundary_terms), intent(inout) :: conditions
        integer(int32), intent(in) :: slot
        real(real64), intent(in) :: normal(:)
        real(real64), intent(in) :: u(:)
        real(real64), intent(inout) :: g0(:, :)

        real(real64) :: row, slope
        integer(int32) :: kind, component, d

        call conditions%get_role(slot, kind, component)
        associate (form => layout%forms(law_of(layout%forms, component)))
            do d = 1, layout%dimension
                g0(form%flux + d - 1, component) = g0(form%flux + d - 1, component) + normal(d)
                g0(component, form%flux + d - 1) = g0(component, form%flux + d - 1) - normal(d)*form%flux_scale*form%row_scale
            end do
            call compute_face_condition(conditions, slot, kind, u(component), row, slope)
            g0(component, component) = g0(component, component) + slope
        end associate
    end subroutine add_face_jacobian

end submodule weak_form_face
