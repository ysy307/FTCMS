!> What crosses a face.
!>
!> With \(\delta=a\,\mathbf n\cdot\mathbf K\mathbf n\), \(\mathbf k=\mathbf K\mathbf n/(\mathbf
!> n\cdot\mathbf K\mathbf n)\), \(\mathbf d=\nabla\varphi-\mathbf b\), \([\varphi]=\varphi^--\varphi^+\)
!> and \(\mathbf n\) from the first cell to the second, the flux that crosses is
!>
!> \[
!>   \text{penalty:}\quad \hat q=H\Bigl(-\mathbf k^-\!\cdot\mathbf d^--\mathbf k^+\!\cdot\mathbf d^+
!>   +\tfrac{2\sigma k^2}{h}[\varphi]\Bigr),\qquad H=\frac{\delta^-\delta^+}{\delta^-+\delta^+},
!> \]
!> \[
!>   \text{two-point:}\quad \hat q=H\bigl([\varphi]+\mathbf b\cdot(\mathbf x^+-\mathbf x^-)\bigr),\qquad
!>   H=\Bigl(\frac{d^-}{\delta^-}+\frac{d^+}{\delta^+}\Bigr)^{-1},
!> \]
!> \[
!>   \text{local:}\quad \hat q=\mathbf q^{c'}\!\cdot\mathbf n+\tfrac{2\sigma k^2}{h}H[\varphi],\qquad
!>   \hat\varphi=\varphi^{c}.
!> \]
!>
!> \(H\mathbf k^\mp\cdot\mathbf d^\mp\) is the mean of both fluxes with the weights
!> \(\omega^\mp=\delta^\pm/(\delta^-+\delta^+)\), which the side that conducts less
!> governs, and the same weights are the slopes of \(\ln H\) in \(\ln a^\mp\).
!> On the boundary \(\delta^+\to\infty\), and the other side's potential is the
!> prescribed one.
!>
!> The side whose potential a local face takes follows the direction of its normal,
!> so it does not depend on which rank holds which cell.
submodule(physics_governing_weak_form) weak_form_jump
    use :: core_constants_ids, only: SLOT_ESSENTIAL_POTENTIAL
    implicit none (type, external)

    !> Plus for the first cell of a face, whose normal points out of it, and minus for the second.
    real(real64), parameter :: OUTWARD(2) = [1.0_real64, -1.0_real64]
    !> The direction that picks the side of a local face; no face of a structured mesh is along it.
    real(real64), parameter :: SWITCH(PLANE_DIMENSION) = [0.8191520442889918_real64, 0.5735764363510460_real64]

contains

    ! ---- The requests of the weak form, beside what answers them so the call folds in ----

    pure module subroutine compute_weak_form_interior_residual(self, face, point, x, normal, centers, extent, u, u_x, a, f0, &
                                                               f1, ok)
        implicit none (type, external)
        class(type_weak_form), intent(inout) :: self
        integer(int32), intent(in) :: face
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: normal(:)
        real(real64), intent(in) :: centers(:, :)
        real(real64), intent(in) :: extent
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: f0(:)
        real(real64), intent(inout) :: f1(:, :)
        logical, intent(inout) :: ok

        call INTEGRANDS%compute_interior_residual(self%layout, self%evaluator, face, point, x, normal, centers, extent, &
                                                  u, u_x, a, f0, f1, ok)
    end subroutine compute_weak_form_interior_residual

    pure module subroutine compute_weak_form_interior_jacobian(self, face, point, x, normal, centers, extent, u, u_x, a, &
                                                               g0, g1, g2, g3, ok)
        implicit none (type, external)
        class(type_weak_form), intent(inout) :: self
        integer(int32), intent(in) :: face
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: normal(:)
        real(real64), intent(in) :: centers(:, :)
        real(real64), intent(in) :: extent
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: g0(:, :)
        real(real64), intent(inout) :: g1(:, :, :)
        real(real64), intent(inout) :: g2(:, :, :)
        real(real64), intent(inout) :: g3(:, :, :, :)
        logical, intent(inout) :: ok

        call INTEGRANDS%compute_interior_jacobian(self%layout, self%evaluator, face, point, x, normal, centers, extent, &
                                                  u, u_x, a, g0, g1, g2, g3, ok)
    end subroutine compute_weak_form_interior_jacobian

    ! ---- Faces between two cells ----

    pure module subroutine compute_face_pair_residual(self, layout, evaluator, face, point, x, normal, centers, extent, u, &
                                                      u_x, a, f0, f1, ok)
        implicit none (type, external)
        class(type_integrands), intent(in) :: self
        class(type_law_layout), intent(in) :: layout
        class(type_closure_evaluator), intent(inout) :: evaluator
        integer(int32), intent(in) :: face
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: normal(:)
        real(real64), intent(in) :: centers(:, :)
        real(real64), intent(in) :: extent
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: f0(:)
        real(real64), intent(inout) :: f1(:, :)
        logical, intent(inout) :: ok

        type(type_face_sides) :: sides
        type(type_face_value) :: carried
        integer(int32) :: law

        call read_pair(layout, evaluator, face, point, x, normal, centers, extent, u, u_x, a, .false., sides, ok)
        if (.not. ok) return
        do law = 1, size(layout%forms, kind=int32)
            if (layout%forms(law)%jump /= JUMP_NONE) call add_jump_rows(layout, law, sides, f0, f1)
        end do
        if (carries_upwind(layout)) then
            call compute_pair_flux(layout, sides, carried)
            call add_upwind_rows(layout, sides, carried, f0)
        end if
        if (layout%enriched) call unfold_rows(layout%forms, 2_int32, f0)
    end subroutine compute_face_pair_residual

    pure module subroutine compute_face_pair_jacobian(self, layout, evaluator, face, point, x, normal, centers, extent, u, &
                                                      u_x, a, g0, g1, g2, g3, ok)
        implicit none (type, external)
        class(type_integrands), intent(in) :: self
        class(type_law_layout), intent(in) :: layout
        class(type_closure_evaluator), intent(inout) :: evaluator
        integer(int32), intent(in) :: face
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: normal(:)
        real(real64), intent(in) :: centers(:, :)
        real(real64), intent(in) :: extent
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: g0(:, :)
        real(real64), intent(inout) :: g1(:, :, :)
        real(real64), intent(inout) :: g2(:, :, :)
        real(real64), intent(inout) :: g3(:, :, :, :)
        logical, intent(inout) :: ok

        type(type_face_sides) :: sides
        type(type_face_value) :: carried
        integer(int32) :: law

        call read_pair(layout, evaluator, face, point, x, normal, centers, extent, u, u_x, a, .true., sides, ok)
        if (.not. ok) return
        do law = 1, size(layout%forms, kind=int32)
            if (layout%forms(law)%jump /= JUMP_NONE) call add_jump_slopes(layout, law, sides, g0, g1, g2)
        end do
        if (carries_upwind(layout)) then
            call compute_pair_flux(layout, sides, carried)
            call add_upwind_slopes(layout, sides, carried, g0, g1)
        end if
        if (layout%enriched) call unfold_slopes(layout%forms, 2_int32, g0, g1, g2)
    end subroutine compute_face_pair_jacobian

    !> Read both sides of one point of a face, and evaluate the closure there.
    pure subroutine read_pair(layout, evaluator, face, point, x, normal, centers, extent, u, u_x, a, with_tangents, sides, ok)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        class(type_closure_evaluator), intent(inout) :: evaluator
        integer(int32), intent(in) :: face
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: normal(:)
        real(real64), intent(in) :: centers(:, :)
        real(real64), intent(in) :: extent
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        logical, intent(in) :: with_tangents
        type(type_face_sides), intent(inout) :: sides
        logical, intent(inout) :: ok

        real(real64) :: whole(size(u))
        integer(int32) :: side, n, m

        whole = u
        if (layout%enriched) call fold_potentials(layout%forms, 2_int32, whole)
        n = size(u, kind=int32)/2
        m = size(a, kind=int32)/2
        sides%num_sides = 2
        sides%x = x
        sides%normal = normal
        sides%centers = centers
        sides%extent = extent
        do side = 1, 2
            call layout%read_point(face, point, whole((side - 1)*n + 1:side*n), u_x(:, (side - 1)*n + 1:side*n), &
                                 a((side - 1)*m + 1:side*m), sides%states(side))
            call evaluator%evaluate_side(side, point, face, face_parts(layout), with_tangents, sides%states(side), ok)
            call finish_side(layout, evaluator, side, with_tangents, sides, ok)
            if (.not. ok) return
        end do
    end subroutine read_pair

    !> What the laws conduct with on one side, from the closure evaluated there.
    pure subroutine finish_side(layout, evaluator, side, with_tangents, sides, ok)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        class(type_closure_evaluator), intent(inout) :: evaluator
        integer(int32), intent(in) :: side
        logical, intent(in) :: with_tangents
        type(type_face_sides), intent(inout) :: sides
        logical, intent(in) :: ok

        integer(int32) :: law

        associate (state => sides%states(side))
            if (.not. ok) then
                call evaluator%note_fault(state%slot, state%temperature, state%pressure)
                return
            end if
            call set_conducted_gradient(layout%forms(tangent_temperature), state)
            if (with_tangents) call evaluator%compute_point_curvatures(layout, state)
            do law = 1, size(layout%forms, kind=int32)
                if (layout%forms(law)%potential > 0) call layout%compute_point_law(law, state, sides%laws(law, side))
            end do
        end associate
    end subroutine finish_side

    !> The values a face reads: those of a point but for what is stored there.
    pure function face_parts(layout) result(parts)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        logical :: parts(CLOSURE_COUNT)

        parts = layout%point_parts .and. .not. layout%history_parts
    end function face_parts

    ! ---- Faces of the boundary ----

    pure module subroutine compute_face_weak_residual(self, layout, evaluator, conditions, slot, x, normal, center, extent, &
                                                      u, u_x, a, f0, f1, ok)
        implicit none (type, external)
        class(type_integrands), intent(in) :: self
        class(type_law_layout), intent(in) :: layout
        class(type_closure_evaluator), intent(inout) :: evaluator
        class(type_boundary_terms), intent(inout) :: conditions
        integer(int32), intent(in) :: slot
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

        type(type_face_sides) :: sides
        type(type_face_value) :: carried
        real(real64) :: row, slope
        integer(int32) :: kind, component, law

        call conditions%get_role(slot, kind, component)
        law = law_of(layout%forms, component)
        call read_boundary_side(layout, evaluator, x, normal, center, extent, u, u_x, a, .false., sides, ok)
        if (.not. ok) return
        if (kind == SLOT_OPEN_FLUX) then
            call conditions%compute_inflow(slot, u(component), row, slope)
            call add_open_rows(layout, law, sides, row, f0)
            return
        end if
        call prescribe_potential(layout, evaluator, conditions, slot, law, sides, ok)
        if (.not. ok) return
        call add_jump_rows(layout, law, sides, f0, f1)
        if (kind == SLOT_FACE_INFLOW .or. kind == SLOT_FACE_SEEPAGE) then
            call compute_face_condition(conditions, slot, kind, u(component), row, slope)
            carried = face_flux(layout, law, sides)
            associate (form => layout%forms(law))
                f0(form%face) = f0(form%face) + row - carried%value*form%row_scale
            end associate
        end if
        if (law == tangent_temperature .and. carries_upwind(layout)) then
            call compute_boundary_flux(layout, evaluator, conditions, slot, sides, carried)
            call add_upwind_rows(layout, sides, carried, f0)
        end if
    end subroutine compute_face_weak_residual

    pure module subroutine compute_face_weak_jacobian(self, layout, evaluator, conditions, slot, x, normal, center, extent, &
                                                      u, u_x, a, g0, g1, g2, g3, ok)
        implicit none (type, external)
        class(type_integrands), intent(in) :: self
        class(type_law_layout), intent(in) :: layout
        class(type_closure_evaluator), intent(inout) :: evaluator
        class(type_boundary_terms), intent(inout) :: conditions
        integer(int32), intent(in) :: slot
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

        type(type_face_sides) :: sides
        type(type_face_value) :: carried
        real(real64) :: row, slope
        integer(int32) :: kind, component, law

        call conditions%get_role(slot, kind, component)
        law = law_of(layout%forms, component)
        call read_boundary_side(layout, evaluator, x, normal, center, extent, u, u_x, a, .true., sides, ok)
        if (.not. ok) return
        if (kind == SLOT_OPEN_FLUX) then
            call conditions%compute_inflow(slot, u(component), row, slope)
            call add_open_slopes(layout, law, sides, slope, g0, g1)
            return
        end if
        call prescribe_potential(layout, evaluator, conditions, slot, law, sides, ok)
        if (.not. ok) return
        call add_jump_slopes(layout, law, sides, g0, g1, g2)
        if (kind == SLOT_FACE_INFLOW .or. kind == SLOT_FACE_SEEPAGE) then
            call compute_face_condition(conditions, slot, kind, u(component), row, slope)
            associate (form => layout%forms(law))
                call add_value_slopes(layout, sides, face_flux(layout, law, sides), law, form%face, -form%row_scale, g0, g1)
                g0(form%face, form%face) = g0(form%face, form%face) + slope
            end associate
        end if
        if (law == tangent_temperature .and. carries_upwind(layout)) then
            call compute_boundary_flux(layout, evaluator, conditions, slot, sides, carried)
            call add_upwind_slopes(layout, sides, carried, g0, g1)
        end if
    end subroutine compute_face_weak_jacobian

    !> Read the one side of a point of the boundary, and evaluate the closure there.
    pure subroutine read_boundary_side(layout, evaluator, x, normal, center, extent, u, u_x, a, with_tangents, sides, ok)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        class(type_closure_evaluator), intent(inout) :: evaluator
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: normal(:)
        real(real64), intent(in) :: center(:)
        real(real64), intent(in) :: extent
        !> The state with its numbers per cell added.
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        logical, intent(in) :: with_tangents
        type(type_face_sides), intent(inout) :: sides
        logical, intent(inout) :: ok

        integer(int32) :: law

        sides%num_sides = 1
        sides%x = x
        sides%normal = normal
        sides%centers(:, 1) = center
        sides%extent = extent
        call layout%read_point(1_int32, 1_int32, u, u_x, a, sides%states(1))
        ! A face holds the face unknowns only where a face field has unknowns on it.
        do law = 1, size(layout%forms, kind=int32)
            if (layout%forms(law)%face > 0 .and. layout%forms(law)%face <= size(u)) sides%faces(law) = u(layout%forms(law)%face)
        end do
        ok = .false.
        associate (state => sides%states(1))
            call evaluator%evaluate_free(state%slot, state%temperature, state%pressure, face_parts(layout), with_tangents, &
                                         state%values, state%slopes, ok)
        end associate
        call finish_side(layout, evaluator, 1_int32, with_tangents, sides, ok)
    end subroutine read_boundary_side

    !> Give a boundary point the \(\varphi_D\) of a condition, and its slopes in the
    !> temperature of the cell and in the face unknown.
    !>
    !> A prescribed pore pressure is a liquid pressure at the temperature prescribed
    !> on the same face, or else at the cell's own. A face slot's \(\varphi_D\) is
    !> its face unknown \(\hat\varphi\), a potential itself.
    pure subroutine prescribe_potential(layout, evaluator, conditions, slot, law, sides, ok)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        class(type_closure_evaluator), intent(inout) :: evaluator
        class(type_boundary_terms), intent(inout) :: conditions
        integer(int32), intent(in) :: slot
        integer(int32), intent(in) :: law
        type(type_face_sides), intent(inout) :: sides
        logical, intent(inout) :: ok

        real(real64) :: values(CLOSURE_COUNT), slopes(2, CLOSURE_SLOPES_COUNT), temperature, pressure
        integer(int32) :: beside, kind, component

        sides%prescribed_slope = 0.0_real64
        sides%face_slope = 0.0_real64
        call conditions%get_role(slot, kind, component)
        if (kind == SLOT_FACE_INFLOW .or. kind == SLOT_FACE_SEEPAGE) then
            sides%prescribed = layout%forms(law)%potential_scale*sides%faces(law)
            sides%face_slope = 1.0_real64
            return
        end if
        call conditions%compute_potential(slot, sides%prescribed)
        if (law == tangent_temperature) return
        pressure = sides%prescribed
        temperature = sides%states(1)%temperature
        associate (heat => layout%forms(tangent_temperature))
            beside = conditions%find_beside(slot, SLOT_WEAK_POTENTIAL, heat%potential)
            if (beside == 0) beside = conditions%find_beside(slot, SLOT_POTENTIAL, heat%potential)
        end associate
        if (beside > 0) call conditions%compute_potential(beside, temperature)
        ok = .false.
        ! The liquid pressure comes with the phase split: no other value is read.
        call evaluator%evaluate_free(sides%states(1)%slot, temperature, pressure, NO_PARTS, .false., values, slopes, ok)
        if (.not. ok) then
            call evaluator%note_fault(sides%states(1)%slot, temperature, pressure)
            return
        end if
        sides%prescribed = values(CLOSURE_LIQUID_PRESSURE)
        if (beside == 0) sides%prescribed_slope = slopes(tangent_temperature, CLOSURE_LIQUID_PRESSURE)
    end subroutine prescribe_potential

    !> The rows of a law whose flux is discontinuous where that flux is given: \(\hat q\) is, and \(\hat\varphi=\varphi\).
    pure subroutine add_open_rows(layout, law, sides, row, f0)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        integer(int32), intent(in) :: law
        type(type_face_sides), intent(in) :: sides
        !> \(\hat q\) in the unit of the conservation row.
        real(real64), intent(in) :: row
        real(real64), intent(inout) :: f0(:)

        integer(int32) :: d

        associate (form => layout%forms(law))
            f0(form%potential) = f0(form%potential) + row &
                                 - dot_product(sides%states(1)%fluxes(:, law), sides%normal)*form%row_scale
            do d = 1, PLANE_DIMENSION
                f0(form%flux + d - 1) = f0(form%flux + d - 1) &
                                        + sides%laws(law, 1)%potential*sides%normal(d)/form%potential_scale
            end do
        end associate
    end subroutine add_open_rows

    !> The Jacobian of `add_open_rows`.
    pure subroutine add_open_slopes(layout, law, sides, slope, g0, g1)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        integer(int32), intent(in) :: law
        type(type_face_sides), intent(in) :: sides
        !> Slope of \(\hat q\) in the potential, in their units.
        real(real64), intent(in) :: slope
        real(real64), intent(inout) :: g0(:, :)
        real(real64), intent(inout) :: g1(:, :, :)

        type(type_face_value) :: own
        integer(int32) :: d

        associate (form => layout%forms(law))
            g0(form%potential, form%potential) = g0(form%potential, form%potential) + slope
            own%fluxes(:, 1) = -sides%normal
            call add_value_slopes(layout, sides, own, law, form%potential, form%row_scale, g0, g1)
            own = type_face_value()
            own%states(:, 1) = sides%laws(law, 1)%potential_slopes
            do d = 1, PLANE_DIMENSION
                call add_value_slopes(layout, sides, own, law, form%flux + d - 1, sides%normal(d)/form%potential_scale, g0, g1)
            end do
        end associate
    end subroutine add_open_slopes

    ! ---- The rows of a law ----

    pure subroutine add_jump_rows(layout, law, sides, f0, f1)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        integer(int32), intent(in) :: law
        type(type_face_sides), intent(in) :: sides
        real(real64), intent(inout) :: f0(:)
        real(real64), intent(inout) :: f1(:, :)

        type(type_face_value) :: flux, potential
        real(real64) :: strength, shares(2), directions(PLANE_DIMENSION, 2), own
        integer(int32) :: side, shift, d

        flux = face_flux(layout, law, sides)
        associate (form => layout%forms(law))
            do side = 1, sides%num_sides
                shift = (side - 1)*(size(f0, kind=int32)/sides%num_sides)
                ! The volume term of a form with a flux has its divergence: the face corrects what that leaves the cell by.
                own = 0.0_real64
                if (form%jump == JUMP_LOCAL) own = dot_product(sides%states(side)%fluxes(:, law), sides%normal)
                f0(form%potential + shift) = f0(form%potential + shift) + OUTWARD(side)*(flux%value - own)*form%row_scale
            end do
            if (form%jump == JUMP_LOCAL) then
                potential = face_potential(law, sides)
                do side = 1, sides%num_sides
                    shift = form%flux - 1 + (side - 1)*(size(f0, kind=int32)/sides%num_sides)
                    do d = 1, PLANE_DIMENSION
                        f0(shift + d) = f0(shift + d) + OUTWARD(side)*sides%normal(d)*potential%value/form%potential_scale
                    end do
                end do
            else if (form%jump == JUMP_PENALTY .and. abs(form%symmetry) > 0.0_real64) then
                call weigh_sides(layout, law, sides, strength, shares, directions)
                do side = 1, sides%num_sides
                    shift = (side - 1)*(size(f0, kind=int32)/sides%num_sides)
                    f1(:, form%potential + shift) = f1(:, form%potential + shift) - form%symmetry*form%row_scale*strength &
                                                    *potential_jump(law, sides)*directions(:, side)
                end do
            end if
        end associate
    end subroutine add_jump_rows

    !> The Jacobian of `add_jump_rows`.
    pure subroutine add_jump_slopes(layout, law, sides, g0, g1, g2)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        integer(int32), intent(in) :: law
        type(type_face_sides), intent(in) :: sides
        real(real64), intent(inout) :: g0(:, :)
        real(real64), intent(inout) :: g1(:, :, :)
        real(real64), intent(inout) :: g2(:, :, :)

        type(type_face_value) :: flux, rest, potential
        integer(int32) :: side, shift, d

        flux = face_flux(layout, law, sides)
        associate (form => layout%forms(law))
            do side = 1, sides%num_sides
                shift = (side - 1)*(size(g0, 1, kind=int32)/sides%num_sides)
                rest = flux
                if (form%jump == JUMP_LOCAL) rest%fluxes(:, side) = rest%fluxes(:, side) - sides%normal
                call add_value_slopes(layout, sides, rest, law, form%potential + shift, OUTWARD(side)*form%row_scale, g0, g1)
            end do
            if (form%jump == JUMP_LOCAL) then
                potential = face_potential(law, sides)
                do side = 1, sides%num_sides
                    shift = form%flux - 1 + (side - 1)*(size(g0, 1, kind=int32)/sides%num_sides)
                    do d = 1, PLANE_DIMENSION
                        call add_value_slopes(layout, sides, potential, law, shift + d, &
                                              OUTWARD(side)*sides%normal(d)/form%potential_scale, g0, g1)
                    end do
                end do
            else if (form%jump == JUMP_PENALTY .and. abs(form%symmetry) > 0.0_real64) then
                call add_adjoint_slopes(layout, law, sides, g2)
            end if
        end associate
    end subroutine add_jump_slopes

    !> The slopes of \(-\theta H[\varphi]\,\mathbf k\), which tests with the gradient.
    pure subroutine add_adjoint_slopes(layout, law, sides, g2)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        integer(int32), intent(in) :: law
        type(type_face_sides), intent(in) :: sides
        real(real64), intent(inout) :: g2(:, :, :)

        type(type_face_value) :: jump
        real(real64) :: strength, shares(2), directions(PLANE_DIMENSION, 2)
        integer(int32) :: side, other, n, w, row, column

        n = size(g2, 2, kind=int32)/sides%num_sides
        call weigh_sides(layout, law, sides, strength, shares, directions)
        associate (form => layout%forms(law))
            call add_weighted_jump(law, sides, -form%symmetry*form%row_scale, strength, shares, jump)
            do side = 1, sides%num_sides
                row = form%potential + (side - 1)*n
                do other = 1, sides%num_sides
                    do w = 1, size(layout%forms, kind=int32)
                        if (layout%forms(w)%potential == 0) cycle
                        column = layout%forms(w)%potential + (other - 1)*n
                        g2(:, row, column) = g2(:, row, column) &
                                             + jump%states(w, other)*layout%forms(w)%potential_scale*directions(:, side)
                    end do
                end do
                if (form%face > 0 .and. abs(jump%face) > 0.0_real64) then
                    g2(:, row, form%face) = g2(:, row, form%face) + jump%face*form%potential_scale*directions(:, side)
                end if
            end do
        end associate
    end subroutine add_adjoint_slopes

    !> Add a weight times the slopes of a value to the Jacobian of one row.
    pure subroutine add_value_slopes(layout, sides, value, flux_law, row, weight, g0, g1)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        type(type_face_sides), intent(in) :: sides
        type(type_face_value), intent(in) :: value
        !> The law whose flux the value has slopes in.
        integer(int32), intent(in) :: flux_law
        integer(int32), intent(in) :: row
        real(real64), intent(in) :: weight
        real(real64), intent(inout) :: g0(:, :)
        real(real64), intent(inout) :: g1(:, :, :)

        integer(int32) :: side, shift, w, j

        do side = 1, sides%num_sides
            shift = (side - 1)*(size(g0, 2, kind=int32)/sides%num_sides)
            do w = 1, size(layout%forms, kind=int32)
                if (layout%forms(w)%potential == 0) cycle
                j = layout%forms(w)%potential + shift
                g0(row, j) = g0(row, j) + weight*value%states(w, side)*layout%forms(w)%potential_scale
                if (any(abs(value%gradients(:, w, side)) > 0.0_real64)) then
                    call add_gradient_slopes(layout, w, sides%states(side), weight*value%gradients(:, w, side), row, shift, g0, g1)
                end if
            end do
            if (layout%forms(flux_law)%flux == 0) cycle
            j = layout%forms(flux_law)%flux + shift
            g0(row, j:j + PLANE_DIMENSION - 1) = g0(row, j:j + PLANE_DIMENSION - 1) &
                                                 + weight*layout%forms(flux_law)%flux_scale*value%fluxes(:, side)
        end do
        associate (form => layout%forms(flux_law))
            if (form%face > 0 .and. abs(value%face) > 0.0_real64) then
                g0(row, form%face) = g0(row, form%face) + weight*value%face*form%potential_scale
            end if
        end associate
    end subroutine add_value_slopes

    !> Add what a row gets from \(\nabla v\) of one side, given its slope in it.
    pure subroutine add_gradient_slopes(layout, w, state, slope, row, shift, g0, g1)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        !> The law whose potential is \(v\).
        integer(int32), intent(in) :: w
        type(type_point_state), intent(in) :: state
        real(real64), intent(in) :: slope(PLANE_DIMENSION)
        integer(int32), intent(in) :: row
        !> Components before those of the side.
        integer(int32), intent(in) :: shift
        real(real64), intent(inout) :: g0(:, :)
        real(real64), intent(inout) :: g1(:, :, :)

        type(type_gradient_slopes) :: gradient
        integer(int32) :: first, x, j

        call layout%compute_point_gradient_slopes(w, state, gradient)
        first = gradient%component + shift
        if (gradient%by_gradient) then
            g1(:, row, first) = g1(:, row, first) + gradient%weight*slope
            return
        end if
        g0(row, first:first + PLANE_DIMENSION - 1) = g0(row, first:first + PLANE_DIMENSION - 1) + gradient%weight*slope
        do x = 1, size(layout%forms, kind=int32)
            if (layout%forms(x)%potential == 0) cycle
            j = layout%forms(x)%potential + shift
            g0(row, j) = g0(row, j) + dot_product(slope, gradient%values(:, x))
        end do
    end subroutine add_gradient_slopes

    ! ---- What crosses, with its slopes ----

    !> \(H\), the share of each side in the slope of its logarithm, and \(\mathbf k\) of each side.
    pure subroutine weigh_sides(layout, law, sides, strength, shares, directions)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        integer(int32), intent(in) :: law
        type(type_face_sides), intent(in) :: sides
        real(real64), intent(inout) :: strength
        real(real64), intent(inout) :: shares(2)
        real(real64), intent(inout) :: directions(PLANE_DIMENSION, 2)

        real(real64) :: conductance(2), reach(2), along
        integer(int32) :: side

        conductance = 0.0_real64
        directions = 0.0_real64
        do side = 1, sides%num_sides
            associate (values => sides%laws(law, side))
                directions(:, side) = apply_tensor(values%tensor, sides%normal)
                along = dot_product(sides%normal, directions(:, side))
                directions(:, side) = directions(:, side)/along
                ! The tensor of a form with a flux is the inverse.
                if (layout%forms(law)%flux > 0) along = 1.0_real64/along
                conductance(side) = values%coefficient*along
            end associate
        end do
        if (layout%forms(law)%jump == JUMP_TWO_POINT) then
            reach = 0.0_real64
            reach(1) = dot_product(sides%normal, sides%x - sides%centers(:, 1))/conductance(1)
            if (sides%num_sides == 2) reach(2) = dot_product(sides%normal, sides%centers(:, 2) - sides%x)/conductance(2)
            strength = 1.0_real64/sum(reach)
            shares = reach*strength
        else if (sides%num_sides == 2) then
            shares = [conductance(2), conductance(1)]/sum(conductance)
            strength = conductance(1)*shares(1)
        else
            shares = [1.0_real64, 0.0_real64]
            strength = conductance(1)
        end if
    end subroutine weigh_sides

    !> \([\varphi]\), from side to side or to the prescribed potential.
    pure function potential_jump(law, sides) result(jump)
        implicit none (type, external)
        integer(int32), intent(in) :: law
        type(type_face_sides), intent(in) :: sides
        real(real64) :: jump

        jump = sides%laws(law, 1)%potential
        if (sides%num_sides == 2) then
            jump = jump - sides%laws(law, 2)%potential
        else
            jump = jump - sides%prescribed
        end if
    end function potential_jump

    !> Add a factor times \(H[\varphi]\) to a value, and its slopes.
    pure subroutine add_weighted_jump(law, sides, factor, strength, shares, total)
        implicit none (type, external)
        integer(int32), intent(in) :: law
        type(type_face_sides), intent(in) :: sides
        real(real64), intent(in) :: factor
        real(real64), intent(in) :: strength
        real(real64), intent(in) :: shares(2)
        type(type_face_value), intent(inout) :: total

        real(real64) :: part
        integer(int32) :: side

        part = factor*strength*potential_jump(law, sides)
        total%value = total%value + part
        do side = 1, sides%num_sides
            associate (values => sides%laws(law, side))
                total%states(:, side) = total%states(:, side) + part*shares(side)*values%coefficient_slopes &
                                        + factor*strength*OUTWARD(side)*values%potential_slopes
            end associate
        end do
        if (sides%num_sides == 1) then
            total%states(tangent_temperature, 1) = total%states(tangent_temperature, 1) - factor*strength*sides%prescribed_slope
            total%face = total%face - factor*strength*sides%face_slope
        end if
    end subroutine add_weighted_jump

    !> Add a part of a value that \(H\) multiplies: what the slopes of \(H\) make of it.
    pure subroutine add_strength_part(law, sides, part, shares, total)
        implicit none (type, external)
        integer(int32), intent(in) :: law
        type(type_face_sides), intent(in) :: sides
        real(real64), intent(in) :: part
        real(real64), intent(in) :: shares(2)
        type(type_face_value), intent(inout) :: total

        integer(int32) :: side

        total%value = total%value + part
        do side = 1, sides%num_sides
            total%states(:, side) = total%states(:, side) + part*shares(side)*sides%laws(law, side)%coefficient_slopes
        end do
    end subroutine add_strength_part

    !> \(\hat q\) of one law.
    pure function face_flux(layout, law, sides) result(flux)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        integer(int32), intent(in) :: law
        type(type_face_sides), intent(in) :: sides
        type(type_face_value) :: flux

        real(real64) :: strength, shares(2), directions(PLANE_DIMENSION, 2), penalty, line(PLANE_DIMENSION)
        integer(int32) :: side, w

        call weigh_sides(layout, law, sides, strength, shares, directions)
        penalty = real(sides%num_sides, real64)*layout%forms(law)%penalty/sides%extent
        select case (layout%forms(law)%jump)
        case (JUMP_PENALTY)
            do side = 1, sides%num_sides
                associate (values => sides%laws(law, side))
                    call add_strength_part(law, sides, -strength*dot_product(directions(:, side), values%driver), shares, flux)
                    do w = 1, size(layout%forms, kind=int32)
                        flux%gradients(:, w, side) = -strength*values%potential_slopes(w)*directions(:, side)
                        if (law == tangent_temperature) cycle
                        flux%states(w, side) = flux%states(w, side) &
                                               - strength*dot_product(directions(:, side), sides%states(side)%curvatures(:, w))
                    end do
                end associate
            end do
        case (JUMP_TWO_POINT)
            penalty = 1.0_real64
            line = sides%x - sides%centers(:, 1)
            if (sides%num_sides == 2) line = sides%centers(:, 2) - sides%centers(:, 1)
            call add_strength_part(law, sides, strength*dot_product(sides%laws(law, 1)%body, line), shares, flux)
        case default
            side = 1
            if (sides%num_sides == 2) side = 3_int32 - potential_side(sides)
            flux%value = dot_product(sides%states(side)%fluxes(:, law), sides%normal)
            flux%fluxes(:, side) = sides%normal
        end select
        call add_weighted_jump(law, sides, penalty, strength, shares, flux)
    end function face_flux

    !> The side whose potential a local face takes; the flux is the other's.
    pure function potential_side(sides) result(side)
        implicit none (type, external)
        type(type_face_sides), intent(in) :: sides
        integer(int32) :: side

        side = merge(1_int32, 2_int32, dot_product(sides%normal, SWITCH) > 0.0_real64)
    end function potential_side

    !> \(\hat\varphi\) of a local face.
    pure function face_potential(law, sides) result(potential)
        implicit none (type, external)
        integer(int32), intent(in) :: law
        type(type_face_sides), intent(in) :: sides
        type(type_face_value) :: potential

        integer(int32) :: side

        if (sides%num_sides == 1) then
            potential%value = sides%prescribed
            potential%states(tangent_temperature, 1) = sides%prescribed_slope
            potential%face = sides%face_slope
            return
        end if
        side = potential_side(sides)
        potential%value = sides%laws(law, side)%potential
        potential%states(:, side) = sides%laws(law, side)%potential_slopes
    end function face_potential

    ! ---- The heat the liquid carries across ----

    !> Whether the heat needs the upwind temperature on faces: where the temperature jumps and nothing else carries it.
    pure function carries_upwind(layout) result(carries)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        logical :: carries

        carries = layout%heat_advection .and. any(layout%forms(tangent_temperature)%jump == [JUMP_PENALTY, JUMP_TWO_POINT])
    end function carries_upwind

    !> \(C_l\min(\hat q_l,0)(T^{\mathrm{ext}}-T)\) of every side the liquid flows into.
    !>
    !> With the volume term it is the advective form of the heat a conservative flux
    !> carries: \(\hat q_l\) is the one the water law has on the same face.
    pure subroutine add_upwind_rows(layout, sides, carried, f0)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        type(type_face_sides), intent(in) :: sides
        !> \(\hat q_l\), with its slopes.
        type(type_face_value), intent(in) :: carried
        real(real64), intent(inout) :: f0(:)

        integer(int32) :: side, row

        associate (heat => layout%forms(tangent_temperature))
            do side = 1, sides%num_sides
                row = heat%potential + (side - 1)*(size(f0, kind=int32)/sides%num_sides)
                f0(row) = f0(row) + sides%states(side)%values(CLOSURE_CARRIED)*min(OUTWARD(side)*carried%value, 0.0_real64) &
                          *outer_excess(side, sides)*heat%row_scale
            end do
        end associate
    end subroutine add_upwind_rows

    !> The Jacobian of `add_upwind_rows`; \(C_l\) is lagged.
    pure subroutine add_upwind_slopes(layout, sides, carried, g0, g1)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        type(type_face_sides), intent(in) :: sides
        !> \(\hat q_l\), with its slopes.
        type(type_face_value), intent(in) :: carried
        real(real64), intent(inout) :: g0(:, :)
        real(real64), intent(inout) :: g1(:, :, :)

        real(real64) :: capacity
        integer(int32) :: side, row, n

        n = size(g0, 1, kind=int32)/sides%num_sides
        associate (heat => layout%forms(tangent_temperature))
            do side = 1, sides%num_sides
                if (OUTWARD(side)*carried%value >= 0.0_real64) cycle
                row = heat%potential + (side - 1)*n
                capacity = sides%states(side)%values(CLOSURE_CARRIED)*OUTWARD(side)*heat%row_scale
                call add_value_slopes(layout, sides, carried, tangent_pressure, row, capacity*outer_excess(side, sides), g0, g1)
                g0(row, row) = g0(row, row) - capacity*carried%value*heat%potential_scale
                if (sides%num_sides == 1 .and. heat%face > 0 .and. sides%face_slope > 0.0_real64) then
                    g0(row, heat%face) = g0(row, heat%face) + capacity*carried%value*heat%potential_scale*sides%face_slope
                end if
                if (sides%num_sides == 1) cycle
                g0(row, heat%potential + (2 - side)*n) = g0(row, heat%potential + (2 - side)*n) &
                                                         + capacity*carried%value*heat%potential_scale
            end do
        end associate
    end subroutine add_upwind_slopes

    !> \(T^{\mathrm{ext}}-T\) of one side.
    pure function outer_excess(side, sides) result(excess)
        implicit none (type, external)
        integer(int32), intent(in) :: side
        type(type_face_sides), intent(in) :: sides
        real(real64) :: excess

        if (sides%num_sides == 2) then
            excess = sides%states(3 - side)%temperature - sides%states(side)%temperature
        else
            excess = sides%prescribed - sides%states(side)%temperature
        end if
    end function outer_excess

    !> \(\hat q_l\) between two cells: what the water law has on the face, in whatever form.
    pure subroutine compute_pair_flux(layout, sides, flux)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        type(type_face_sides), intent(in) :: sides
        type(type_face_value), intent(inout) :: flux

        flux = type_face_value()
        if (layout%forms(tangent_pressure)%jump /= JUMP_NONE) then
            flux = face_flux(layout, tangent_pressure, sides)
        else
            call add_own_fluxes(layout, sides, flux)
        end if
    end subroutine compute_pair_flux

    !> \(\hat q_l\) on the boundary, beside a condition of the heat.
    pure subroutine compute_boundary_flux(layout, evaluator, conditions, slot, sides, flux)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        class(type_closure_evaluator), intent(inout) :: evaluator
        class(type_boundary_terms), intent(inout) :: conditions
        integer(int32), intent(in) :: slot
        type(type_face_sides), intent(in) :: sides
        type(type_face_value), intent(inout) :: flux

        type(type_face_sides) :: wet
        real(real64) :: row, slope
        integer(int32) :: beside
        logical :: ok

        flux = type_face_value()
        associate (water => layout%forms(tangent_pressure))
            beside = conditions%find_beside(slot, SLOT_WEAK_POTENTIAL, water%potential)
            if (beside == 0 .and. water%jump /= JUMP_NONE .and. water%face > 0) then
                beside = conditions%find_beside(slot, SLOT_FACE_INFLOW, water%face)
                if (beside == 0) beside = conditions%find_beside(slot, SLOT_FACE_SEEPAGE, water%face)
            end if
            if (beside > 0) then
                wet = sides
                ok = .true.
                call prescribe_potential(layout, evaluator, conditions, beside, tangent_pressure, wet, ok)
                if (ok) flux = face_flux(layout, tangent_pressure, wet)
                return
            end if
            beside = conditions%find_beside(slot, SLOT_INFLOW, water%potential)
            if (beside == 0) beside = conditions%find_beside(slot, SLOT_OPEN_FLUX, water%potential)
            if (beside > 0) then
                call conditions%compute_inflow(beside, sides%states(1)%pressure/water%potential_scale, row, slope)
                flux%value = row/water%row_scale
                flux%states(tangent_pressure, 1) = slope/(water%row_scale*water%potential_scale)
                return
            end if
            ! A face without a condition is closed, and one of a flux that is continuous has it as its unknown.
            beside = conditions%find_beside(slot, SLOT_ESSENTIAL_POTENTIAL, water%potential)
            if (beside == 0) beside = conditions%find_beside(slot, SLOT_SEEPAGE, water%potential)
            if (water%jump == JUMP_NONE .and. (water%flux > 0 .or. beside > 0)) call add_own_fluxes(layout, sides, flux)
        end associate
    end subroutine compute_boundary_flux

    !> The mean of the fluxes the sides have of a water law whose cells share its unknowns.
    pure subroutine add_own_fluxes(layout, sides, flux)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        type(type_face_sides), intent(in) :: sides
        type(type_face_value), intent(inout) :: flux

        real(real64) :: weight, along(PLANE_DIMENSION), part
        integer(int32) :: side, w

        weight = 1.0_real64/real(sides%num_sides, real64)
        do side = 1, sides%num_sides
            associate (values => sides%laws(tangent_pressure, side), state => sides%states(side))
                if (layout%forms(tangent_pressure)%flux > 0) then
                    flux%value = flux%value + weight*dot_product(state%fluxes(:, tangent_pressure), sides%normal)
                    flux%fluxes(:, side) = weight*sides%normal
                    cycle
                end if
                along = -weight*values%coefficient*apply_tensor(values%tensor, sides%normal)
                part = dot_product(along, values%driver)
                flux%value = flux%value + part
                flux%states(:, side) = part*values%coefficient_slopes + matmul(along, state%curvatures)
                do w = 1, size(layout%forms, kind=int32)
                    flux%gradients(:, w, side) = values%potential_slopes(w)*along
                end do
            end associate
        end do
    end subroutine add_own_fluxes

    ! ---- The evaluator at a side of a face, here so the call folds in ----

    pure module subroutine evaluate_side(self, side, point, face, parts, with_tangents, state, ok)
        implicit none (type, external)
        class(type_closure_evaluator), intent(inout) :: self
        integer(int32), intent(in) :: side, point, face
        logical, intent(in) :: parts(CLOSURE_COUNT)
        logical, intent(in) :: with_tangents
        type(type_point_state), intent(inout) :: state
        logical, intent(inout) :: ok

        if (.not. allocated(self%face_points)) error stop "A face is evaluated before the faces are allocated"
        ok = .false.
        call self%closure%evaluate(self%face_points(side, point, face), state%slot, state%temperature, state%pressure, &
                                   parts, with_tangents, state%values, state%slopes, ok)
    end subroutine evaluate_side

end submodule weak_form_jump
