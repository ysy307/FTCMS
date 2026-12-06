!> The closure at the points the forms evaluate it at, and what it keeps there.
!>
!> A point holds what was evaluated there, so a Jacobian adds the slopes to its
!> residual's values. The accepted temperature and pressure are auxiliary fields
!> with the same discretisations and units as the unknowns, so a point finds the
!> state it holds again, bit for bit, when the next step asks for its storage.
!> What it evaluates at a cell point and at a side of a face sits beside the
!> integrands that ask for it, so the calls fold in.
submodule(physics_governing_weak_form) weak_form_evaluator
    use :: core_physical_constants, only: gravity_acceleration
    implicit none (type, external)

    ! Offsets of the central differences of the liquid-pressure slopes, by tangent index.
    real(real64), parameter :: HESSIAN_STEPS(2) = [1.0_real64, 1.0e-4_real64]

contains

    ! ---- Lifecycle ----

    module procedure initialize_evaluator
        allocate (self%closure, self%free_point, self%history)
        call self%closure%initialize(input, ids, porosities)
    end procedure initialize_evaluator

    module procedure destroy_evaluator
        if (allocated(self%closure)) then
            call self%closure%destroy()
            call self%history%destroy()
            deallocate (self%closure, self%free_point, self%history)
        end if
        if (allocated(self%nodal)) deallocate (self%nodal)
        if (allocated(self%points)) deallocate (self%points)
        if (allocated(self%face_points)) deallocate (self%face_points)
        call self%clear_fault()
    end procedure destroy_evaluator

    module procedure allocate_points
        if (allocated(self%points)) deallocate (self%points)
        allocate (self%points(num_points, num_cells))
        call self%history%initialize(num_points, num_cells)
    end procedure allocate_points

    module procedure allocate_face_points
        if (allocated(self%face_points)) deallocate (self%face_points)
        allocate (self%face_points(2, num_points, num_faces))
    end procedure allocate_face_points

    ! ---- Mutator ----

    module procedure set_step
        call self%history%set_step(dt, bdf)
    end procedure set_step

    module procedure shift_storage_history
        call self%history%shift()
    end procedure shift_storage_history

    module procedure clear_fault
        call self%fault%clear()
    end procedure clear_fault

    pure module subroutine note_fault(self, slot, temperature, pressure)
        implicit none (type, external)
        class(type_closure_evaluator), intent(inout) :: self
        integer(int32), intent(in) :: slot
        real(real64), intent(in) :: temperature, pressure

        call self%fault%note(slot, temperature, pressure)
    end subroutine note_fault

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

    module procedure get_saturated_conductivity
        value = self%closure%get_saturated_conductivity(slot)
    end procedure get_saturated_conductivity

    ! ---- The points ----

    pure module subroutine evaluate_free(self, slot, temperature, pressure, parts, with_tangents, values, slopes, ok)
        implicit none (type, external)
        class(type_closure_evaluator), intent(inout) :: self
        integer(int32), intent(in) :: slot
        real(real64), intent(in) :: temperature, pressure
        logical, intent(in) :: parts(CLOSURE_COUNT)
        logical, intent(in) :: with_tangents
        real(real64), intent(inout) :: values(CLOSURE_COUNT)
        real(real64), intent(inout) :: slopes(2, CLOSURE_SLOPES_COUNT)
        logical, intent(inout) :: ok

        call self%closure%evaluate(self%free_point, slot, temperature, pressure, parts, with_tangents, values, slopes, ok)
    end subroutine evaluate_free

    pure module subroutine compute_point_curvatures(self, layout, state)
        implicit none (type, external)
        class(type_closure_evaluator), intent(inout) :: self
        class(type_law_layout), intent(in) :: layout
        type(type_point_state), intent(inout) :: state

        real(real64) :: offset(2), values(CLOSURE_COUNT)
        real(real64) :: ahead(2, CLOSURE_SLOPES_COUNT), behind(2, CLOSURE_SLOPES_COUNT)
        integer(int32) :: w
        logical :: ok

        associate (water => layout%forms(tangent_pressure))
            if (water%potential == 0 .or. water%flux > 0 .or. water%jump == JUMP_TWO_POINT) return
            ! A nodal Darcy term has no flux at the point, but the carried heat does.
            if (water%nodal .and. .not. layout%heat_advection) return
        end associate
        do w = 1, size(layout%forms, kind=int32)
            if (layout%forms(w)%potential == 0) cycle
            offset = 0.0_real64
            offset(w) = HESSIAN_STEPS(w)
            ok = .false.
            ! The slopes of the liquid pressure come with the phase split alone.
            call self%evaluate_free(state%slot, state%temperature + offset(tangent_temperature), &
                                    state%pressure + offset(tangent_pressure), NO_PARTS, .false., values, ahead, ok)
            if (ok) call self%evaluate_free(state%slot, state%temperature - offset(tangent_temperature), &
                                            state%pressure - offset(tangent_pressure), NO_PARTS, .false., values, behind, ok)
            if (.not. ok) cycle
            state%curvatures(:, w) = matmul(state%gradients, &
                                                  (ahead(:, CLOSURE_LIQUID_PRESSURE) - behind(:, CLOSURE_LIQUID_PRESSURE)) &
                                                  /(2.0_real64*HESSIAN_STEPS(w)))
        end do
    end subroutine compute_point_curvatures

    ! ---- Values for the setup and the output ----

    module procedure compute_inverse_mobility
        real(real64) :: conductivity(MAX_DIMENSION, MAX_DIMENSION)
        integer(int32) :: k

        conductivity = 0.0_real64
        do k = 1, layout%dimension
            conductivity(k, k) = self%closure%get_saturated_conductivity(slot)
        end do
        call invert_mobility(conductivity, layout%dimension, layout%density, gravity_acceleration, inverse_mobility, ok)
    end procedure compute_inverse_mobility

    !> \(\Lambda^{-1}=\rho g\,K^{-1}\), row major, from a saturated conductivity \(K\) in m/s.
    !>
    !> Fails by returning `ok = .false.` on a nonpositive density or gravity, or
    !> a tensor that is not symmetric positive definite.
    subroutine invert_mobility(conductivity, dimension, density, gravity_magnitude, inverse_mobility, ok)
        implicit none (type, external)
        real(real64), intent(in) :: conductivity(MAX_DIMENSION, MAX_DIMENSION)
        !> Of the cells, where the conductivity ends.
        integer(int32), intent(in) :: dimension
        real(real64), intent(in) :: density
        real(real64), intent(in) :: gravity_magnitude
        real(real64), intent(inout) :: inverse_mobility(MAX_DIMENSION*MAX_DIMENSION)
        logical, intent(inout) :: ok

        real(real64) :: adjugate(MAX_DIMENSION, MAX_DIMENSION), inverse(MAX_DIMENSION, MAX_DIMENSION)
        real(real64) :: determinant, weight, asymmetry, scale

        ok = .false.
        if (density <= 0.0_real64 .or. gravity_magnitude <= 0.0_real64) return
        scale = maxval(abs(conductivity))
        if (scale <= 0.0_real64) return
        asymmetry = maxval(abs(conductivity - transpose(conductivity)))
        if (asymmetry > 1.0e-12_real64*scale) return
        call compute_adjugate(conductivity, dimension, adjugate, determinant)
        ! Positive definite: the leading minors of every order are positive.
        if (conductivity(1, 1) <= 0.0_real64 .or. adjugate(3, 3) <= 0.0_real64 .or. determinant <= 0.0_real64) return
        weight = density*gravity_magnitude/determinant
        inverse = 0.0_real64
        inverse(:dimension, :dimension) = weight*adjugate(:dimension, :dimension)
        inverse_mobility = reshape(transpose(inverse), [MAX_DIMENSION*MAX_DIMENSION])
        ok = .true.
    end subroutine invert_mobility

    module procedure describe_state
        real(real64) :: response(CLOSURE_COUNT), slopes(2, CLOSURE_SLOPES_COUNT)
        logical :: everything(CLOSURE_COUNT)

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

    module procedure compute_darcy_flux
        real(real64) :: driver(MAX_DIMENSION), values(CLOSURE_COUNT), slopes(2, CLOSURE_SLOPES_COUNT)
        logical :: flow(CLOSURE_COUNT)

        flow = NO_PARTS
        flow(CLOSURE_CONDUCTIVITY) = .true.
        ok = .false.
        call self%closure%evaluate(self%free_point, slot, temperature, pressure, flow, .false., values, slopes, ok)
        if (.not. ok) return
        driver = slopes(tangent_pressure, CLOSURE_LIQUID_PRESSURE)*pressure_gradient &
                 + slopes(tangent_temperature, CLOSURE_LIQUID_PRESSURE)*temperature_gradient &
                 - layout%density*layout%gravity
        flux = -values(CLOSURE_CONDUCTIVITY)*apply_tensor(mobility_of(inverse_mobility, layout%dimension), driver)
    end procedure compute_darcy_flux

end submodule weak_form_evaluator
