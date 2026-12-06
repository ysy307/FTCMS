!> Each request to the weak form, handed to the part that owns what it needs.
!>
!> The layout answers for the discretisation, the evaluator for the closure and
!> what it keeps at the points, the boundary terms for the conditions, and the
!> integrands, which hold nothing, for the rows of a point. The requests for those
!> rows sit beside the integrands that answer them, so the call folds in.
submodule(physics_governing_weak_form) weak_form_facade
    implicit none (type, external)

contains

    ! ---- Lifecycle ----

    module procedure initialize_weak_form
        allocate (self%layout, self%evaluator, self%boundary)
        call self%evaluator%initialize(input, ids, porosities)
    end procedure initialize_weak_form

    module procedure destroy_weak_form
        if (.not. allocated(self%evaluator)) return
        call self%evaluator%destroy()
        call self%boundary%destroy()
        deallocate (self%layout, self%evaluator, self%boundary)
    end procedure destroy_weak_form

    module procedure allocate_weak_form_points
        call self%evaluator%allocate_points(num_points, num_cells)
    end procedure allocate_weak_form_points

    module procedure allocate_weak_form_face_points
        call self%evaluator%allocate_face_points(num_points, num_faces)
    end procedure allocate_weak_form_face_points

    module procedure install_boundary_conditions
        call self%boundary%initialize(physics_id, configs)
    end procedure install_boundary_conditions

    module procedure install_weak_form_nodal_flux
        call self%evaluator%install_nodal_flux(self%layout%dimension, num_cells, num_nodes, max_cell_nodes)
    end procedure install_weak_form_nodal_flux

    module procedure integrate_weak_form_nodal_cell
        call self%evaluator%integrate_nodal_cell(self%layout, cell, slot, nodes, weights, inverse_mobility, measures, gradients)
    end procedure integrate_weak_form_nodal_cell

    ! ---- Mutator ----

    module procedure set_weak_form_layout
        call self%layout%set_layout(dimension, heat_fields, water_fields, heat_advection, nodal)
    end procedure set_weak_form_layout

    module procedure set_weak_form_scales
        call self%layout%set_scales(flux_scale, pressure_scale, heat_flux_scale, temperature_scale, length_scale, &
                                    density, gravity, fixed_temperature, fixed_pressure)
    end procedure set_weak_form_scales

    module procedure set_weak_form_jump
        call self%layout%set_jump(physics_id, jump, penalty, symmetry, limiter)
    end procedure set_weak_form_jump

    module procedure set_weak_form_step
        call self%evaluator%set_step(dt, bdf)
    end procedure set_weak_form_step

    module procedure set_time
        call self%boundary%set_time(time)
    end procedure set_time

    module procedure add_boundary_slot
        slot = self%boundary%add_slot(kind, physics_id, condition, self%layout%find_component(field), unknown_scale, &
                                      row_scale, label, label_value)
    end procedure add_boundary_slot

    module procedure shift_weak_form_history
        call self%evaluator%shift_storage_history()
    end procedure shift_weak_form_history

    module procedure clear_weak_form_fault
        call self%evaluator%clear_fault()
    end procedure clear_weak_form_fault

    module procedure assimilate
        call self%boundary%assimilate(controller, time, day)
    end procedure assimilate

    ! ---- Integrands ----

    module procedure add_weak_form_cell_residual
        call self%evaluator%add_cell_residual(self%layout, cell, coefficients, values, gradients, measures, element, ok)
    end procedure add_weak_form_cell_residual

    module procedure add_weak_form_cell_jacobian
        call self%evaluator%add_cell_jacobian(self%layout, cell, coefficients, values, gradients, measures, element, ok)
    end procedure add_weak_form_cell_jacobian

    ! ---- Assembly over the boundary ----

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
            if (.not. any(kind == [SLOT_INFLOW, SLOT_WEAK_POTENTIAL, SLOT_OPEN_FLUX, SLOT_FACE_INFLOW, SLOT_FACE_SEEPAGE])) cycle
            call self%boundary%get_faces(slot, label, label_value)
            call faces%compute_jacobian(self, slot, label, label_value, local_x, matrix, ok, ierr, local_a)
            if (ierr /= 0) return
        end do
    end procedure compute_boundary_jacobian

    module procedure add_flux_moments
        character(len=BOUNDARY_LABEL_LENGTH) :: label
        integer(int32) :: slot, label_value, kind, component, water
        real(real64) :: row_scale

        call self%layout%get_water_rows(water, row_scale)
        call interior%add_moments(self, water, local_x, moments, ok, ierr, local_a)
        do slot = 1, self%boundary%get_num_slots()
            if (ierr /= 0) return
            call self%boundary%get_role(slot, kind, component)
            ! The water's rows on a face of its face unknown are those of a prescribed potential.
            if (all(component /= [water, self%layout%forms(tangent_pressure)%face]) .or. .not. self%boundary%is_natural(slot)) cycle
            call self%boundary%get_faces(slot, label, label_value)
            call faces%add_moments(self, slot, label, label_value, water, local_x, moments, ok, ierr, local_a)
        end do
        moments = moments/row_scale
    end procedure add_flux_moments

    ! ---- Values for the setup and the output ----

    module procedure compute_essential_potential
        call self%boundary%compute_essential_potential(slot, value)
    end procedure compute_essential_potential

    module procedure compute_essential_flux
        call self%boundary%compute_essential_flux(slot, flux)
    end procedure compute_essential_flux

    module procedure read_boundary_data
        call self%boundary%read_data(slot, values)
    end procedure read_boundary_data

    module procedure compute_weak_form_darcy_flux
        call self%evaluator%compute_darcy_flux(self%layout, slot, temperature, pressure, temperature_gradient, &
                                               pressure_gradient, inverse_mobility, flux, ok)
    end procedure compute_weak_form_darcy_flux

    module procedure compute_weak_form_nodal_cell_flux
        call self%evaluator%compute_nodal_cell_flux(self%layout, cell, coefficients, measures, gradients, flux, ok)
    end procedure compute_weak_form_nodal_cell_flux

    module procedure compute_weak_form_inverse_mobility
        call self%evaluator%compute_inverse_mobility(self%layout, slot, inverse_mobility, ok)
    end procedure compute_weak_form_inverse_mobility

    module procedure describe_weak_form_state
        call self%evaluator%describe_state(slot, temperature, pressure, values, ok)
    end procedure describe_weak_form_state

    ! ---- Inquiry and Getter ----

    module procedure has_weak_form_fault
        recorded = self%evaluator%has_fault()
    end procedure has_weak_form_fault

    module procedure has_weak_form_jumps
        jumps = self%layout%has_jumps()
    end procedure has_weak_form_jumps

    module procedure get_weak_form_fault
        call self%evaluator%get_fault(slot, temperature, pressure)
    end procedure get_weak_form_fault

    module procedure get_weak_form_work
        call self%evaluator%get_work(evaluations, tangent_evaluations, publications)
    end procedure get_weak_form_work

    module procedure get_weak_form_conductivity
        value = self%evaluator%get_saturated_conductivity(slot)
    end procedure get_weak_form_conductivity

end submodule weak_form_facade
