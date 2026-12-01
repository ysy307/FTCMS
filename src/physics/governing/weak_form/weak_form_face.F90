!> The boundary integrands, and what the boundary terms hold for the engine.
!>
!> A natural condition is integrated by the face assembly, which asks for it by
!> slot.
submodule(physics_governing_weak_form) weak_form_face
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    implicit none (type, external)

contains

    ! ---- Conditions ----

    module procedure install_boundary_conditions
        call self%boundary%initialize(physics_id, configs)
    end procedure install_boundary_conditions

    module procedure add_boundary_slot
        integer(int32) :: component

        component = 0
        if (field >= lbound(self%field_offset, 1) .and. field <= ubound(self%field_offset, 1)) then
            component = self%field_offset(field)
        end if
        if (component == 0) error stop "A boundary condition names a field the layout does not hold"
        slot = self%boundary%add_slot(kind, physics_id, condition, component, unknown_scale, row_scale, label, label_value)
    end procedure add_boundary_slot

    module procedure set_facets
        call self%boundary%set_facets(slot, starts, ends, normals)
    end procedure set_facets

    module procedure set_time
        call self%boundary%set_time(time)
    end procedure set_time

    module procedure read_boundary_data
        call self%boundary%read_data(slot, values)
    end procedure read_boundary_data

    module procedure assimilate
        call self%boundary%assimilate(controller, time, day)
    end procedure assimilate

    module procedure compute_essential_potential
        call self%boundary%compute_essential_potential(slot, value)
    end procedure compute_essential_potential

    module procedure compute_essential_flux
        call self%boundary%compute_essential_flux(slot, x, flux)
    end procedure compute_essential_flux

    ! ---- Boundary integrands ----

    !> \(f_0^\partial=-q_\mathrm{in}(u)\,s_\mathrm{row}\) of an inflow, the
    !> potential flux \(q_\mathrm{pot}\,s_\mathrm{row}\) of a seepage face, and
    !> \(p_l(T,p_D)\,\mathbf n/p_s\) on the flux row of a mixed field.
    !>
    !> A seepage face is held between its bounds by the variable bounds of the
    !> solve, not here: its flux is the same at every state, so the residual stays
    !> smooth and the bound alone switches the face. The prescribed potential on a
    !> flux row is the boundary term of \(-(p_l,\nabla\cdot\mathbf v)\) integrated by
    !> parts, with the liquid pressure the closure gives at the boundary
    !> temperature and the prescribed pore pressure; its tangent in \(T\) is not
    !> assembled, so Newton sees it lagged in \(T\).
    module procedure compute_face_residual
        real(real64) :: values(NUM_CLOSURE_VALUES), slopes(2, NUM_CLOSURE_SLOPES), temperature, pressure, slope
        integer(int32) :: kind, component, material, d

        if (size(normal) /= PLANE_DIMENSION) error stop "The weak form is integrated in the intrinsic plane"
        call self%boundary%get_role(boundary, kind, component)
        select case (kind)
        case (SLOT_INFLOW)
            call self%boundary%compute_inflow(boundary, u(component), f0(component), slope)
        case (SLOT_SEEPAGE)
            call self%boundary%compute_seepage_flux(boundary, f0(component))
        case (SLOT_POTENTIAL)
            call self%boundary%compute_potential(boundary, pressure)
            temperature = self%fixed_temperature
            if (self%temperature_component > 0) temperature = self%temperature_scale*u(self%temperature_component)
            material = nint(a(A_MATERIAL), int32)
            ok = .false.
            ! The liquid pressure comes with the phase split: no other value is read.
            call self%closure%evaluate(self%free_point, material, temperature, pressure, NO_PARTS, .false., values, slopes, ok)
            if (.not. ok) then
                call self%fault%note(material, temperature, pressure)
                f0(self%flux_component:self%flux_component + PLANE_DIMENSION - 1) = ieee_value(1.0_real64, ieee_quiet_nan)
                return
            end if
            do d = 1, PLANE_DIMENSION
                f0(self%flux_component + d - 1) = values(CLOSURE_LIQUID_PRESSURE)*normal(d)/self%pressure_scale
            end do
        case default
            error stop "An essential slot has no boundary integrand"
        end select
    end procedure compute_face_residual

    !> \(g_0^\partial=-(\partial q_\mathrm{in}/\partial u)\,s_u\,s_\mathrm{row}\) of an
    !> inflow; the other natural conditions do not depend on the state.
    module procedure compute_face_jacobian
        real(real64) :: row
        integer(int32) :: kind, component

        call self%boundary%get_role(boundary, kind, component)
        if (kind /= SLOT_INFLOW) return
        call self%boundary%compute_inflow(boundary, u(component), row, g0(component, component))
    end procedure compute_face_jacobian

    module procedure compute_boundary_residual
        character(len=BOUNDARY_LABEL_LENGTH) :: label
        integer(int32) :: slot, label_value

        do slot = 1, self%boundary%get_num_slots()
            if (.not. self%boundary%is_natural(slot)) cycle
            call self%boundary%get_faces(slot, label, label_value)
            call faces%compute_residual(self, slot, label, label_value, local_x, local_f, ok, ierr, local_a)
            if (ierr /= 0) return
        end do
    end procedure compute_boundary_residual

    module procedure compute_boundary_jacobian
        character(len=BOUNDARY_LABEL_LENGTH) :: label
        integer(int32) :: slot, label_value, kind, component

        do slot = 1, self%boundary%get_num_slots()
            call self%boundary%get_role(slot, kind, component)
            if (kind /= SLOT_INFLOW) cycle
            call self%boundary%get_faces(slot, label, label_value)
            call faces%compute_jacobian(self, slot, label, label_value, local_x, matrix, ok, ierr, local_a)
            if (ierr /= 0) return
        end do
    end procedure compute_boundary_jacobian

end submodule weak_form_face
