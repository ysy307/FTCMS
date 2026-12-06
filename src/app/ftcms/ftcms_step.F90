#include <petsc/finclude/petscdmplex.h>
#include <petsc/finclude/petscsnes.h>

!> Advancing the engine in time.
submodule(app_ftcms) ftcms_step
    use, intrinsic :: iso_fortran_env, only: int64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use :: stdlib_logger, only:global_logger
    use :: core_constants_ids, only: PHYSICS_TYPES_HYDRAULIC, PHYSICS_TYPES_THERMAL, AUX_PRESSURE_OLD, &
            AUX_PRESSURE_OLDER, AUX_PRESSURE_OLDER_CONSTANT, AUX_PRESSURE_OLD_CONSTANT, AUX_TEMPERATURE_OLD, &
            AUX_TEMPERATURE_OLDER, AUX_TEMPERATURE_OLDER_CONSTANT, AUX_TEMPERATURE_OLD_CONSTANT
    use :: core_constants_sizes, only: BC_DATA_SIZE
    use :: core_validation_check_status, only: check_status
    implicit none (type, external)

contains

    !> Advance from the start to the end of the time window.
    !>
    !> Each step is attempted at the controller's length, clipped so that the
    !> window and every output time are met exactly. A step is refused when
    !> SNES does not converge, and, with error control, when its local error
    !> exceeds the tolerance; it is then retried shorter from the accepted
    !> state. A step refused at the floor stops the run with an error.
    module subroutine run_ftcms(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        real(real64) :: dt, error
        integer(int32) :: iterations
        logical :: converged

        if (.not. self%ready) error stop "The engine runs only after it is initialised"

        call assimilate(self)
        do while (self%time < self%end_time)
            dt = min(self%next_step, self%end_time - self%time, next_output_time(self) - self%time)
            dt = max(dt, min(self%step_control%minimum, self%end_time - self%time))
            call choose_order(self, dt)
            call attempt_step(self, dt, converged, iterations)
            error = -1.0_real64
            if (converged) error = local_error(self, dt)
            if (error > 1.0_real64) then
                converged = .false.
                call refuse_step(self)
            end if

            if (converged) then
                call accept_step(self, dt)
                call assimilate(self)
                self%accepted_steps = self%accepted_steps + 1
                self%total_iterations = self%total_iterations + iterations
                self%next_step = next_length(self, max(self%next_step, dt), iterations, error)
                call write_output(self, force=.false.)
                call report_progress(self, iterations, .false.)
            else
                self%rejected_steps = self%rejected_steps + 1
                if (dt <= self%step_control%minimum) then
                    call report_progress(self, iterations, .true.)
                    error stop "A step was refused at the minimum step length of Conditions.json"
                end if
                call retry_step(self, dt, error)
            end if
        end do
        call write_output(self, force=.true.)
        call report_progress(self, 0, .true.)
        call report_closure_work(self)
    end subroutine run_ftcms

    !> The BDF order and weights of a step of length `dt`.
    !>
    !> Second order once one accepted step lies behind, unless the step grows
    !> by more than \(1+\sqrt2\) over the last one, beyond which variable-step
    !> BDF2 is not zero-stable; that step is taken at first order.
    subroutine choose_order(self, dt)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        real(real64), intent(in) :: dt

        real(real64), parameter :: MAX_STEP_RATIO = 1.0_real64 + sqrt(2.0_real64)
        real(real64) :: ratio

        self%order = 1
        self%bdf_weights = [1.0_real64, -1.0_real64, 0.0_real64]
        if (self%target_order < 2 .or. self%history_depth < 1) return
        ratio = dt/self%history_steps(1)
        if (ratio > MAX_STEP_RATIO) return
        self%order = 2
        self%bdf_weights = [(1.0_real64 + 2.0_real64*ratio)/(1.0_real64 + ratio), -(1.0_real64 + ratio), &
                            ratio**2/(1.0_real64 + ratio)]
    end subroutine choose_order

    !> The length after an accepted step: PI on the local error, or the iteration count.
    function next_length(self, dt, iterations, error) result(next)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        real(real64), intent(in) :: dt
        integer(int32), intent(in) :: iterations
        real(real64), intent(in) :: error
        real(real64) :: next

        real(real64) :: ratio, current

        if (.not. (error > 0.0_real64)) then
            next = next_step_length(self%step_control, dt, iterations)
            return
        end if
        associate (control => self%step_control%error)
            current = max(error, 1.0e-12_real64)
            ratio = control%safety*current**(-(control%integral_gain + control%proportional_gain)) &
                    *max(control%previous_error, 1.0e-12_real64)**control%proportional_gain
            ratio = min(max(ratio, 1.0_real64/control%max_growth), control%max_growth)
            ! Right after a refusal the error history describes a step never
            ! taken; growing on it re-enters the step that just failed.
            if (control%after_rejection) ratio = min(ratio, 1.0_real64)
            control%after_rejection = .false.
            control%previous_error = current
        end associate
        next = dt*ratio
        if (iterations >= self%step_control%iterations_high) next = min(next, dt*self%step_control%shrink)
        next = min(max(next, self%step_control%minimum), self%step_control%maximum)
    end function next_length

    !> Choose the length a refused step is retried at, and remember the refusal.
    subroutine retry_step(self, dt, error)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        real(real64), intent(in) :: dt
        real(real64), intent(in) :: error

        real(real64) :: ratio

        if (error > 1.0_real64) then
            ratio = self%step_control%error%safety*error**(-1.0_real64/real(self%order + 1, real64))
            self%next_step = dt*min(0.8_real64, max(0.1_real64, ratio))
        else
            self%next_step = dt*self%step_control%retry
        end if
        self%next_step = max(self%next_step, self%step_control%minimum)
        self%step_control%error%after_rejection = .true.
    end subroutine retry_step

    !> The weighted RMS of the local truncation error of the step just solved.
    !>
    !> From divided differences of the accepted history: \(h^2\,y[n+1,n,n-1]\)
    !> for backward Euler and \(\tfrac43h^3\,y[n+1,\dots,n-2]\) for BDF2,
    !> weighted by \(a_i+r\max(|y_i|,|y^n_i|)\) over the potentials. Returns -1
    !> when the error is not controlled or the history is too short to estimate it.
    function local_error(self, dt) result(error)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        real(real64), intent(in) :: dt
        real(real64) :: error

        character(len=*), parameter :: FAILED = "PETSc could not estimate the local error"
        Vec :: new_slope, old_slope, older_slope, curvature, weight
        PetscReal :: norm, count
        PetscErrorCode :: ierr
        real(real64) :: h1, h2

        error = -1.0_real64
        if (.not. self%step_control%error%active .or. self%history_depth < self%order) return
        h1 = self%history_steps(1)
        h2 = self%history_steps(2)
        call DMGetGlobalVector(self%dm, new_slope, ierr)
        call check_status(ierr, FAILED)
        call DMGetGlobalVector(self%dm, old_slope, ierr)
        call check_status(ierr, FAILED)
        call DMGetGlobalVector(self%dm, curvature, ierr)
        call check_status(ierr, FAILED)
        call DMGetGlobalVector(self%dm, weight, ierr)
        call check_status(ierr, FAILED)

        call divided(self%solution, self%old_solution, dt, new_slope)
        call divided(self%old_solution, self%older_solution, h1, old_slope)
        call divided(new_slope, old_slope, dt + h1, curvature)
        if (self%order == 1) then
            call VecScale(curvature, dt**2, ierr)
            call check_status(ierr, FAILED)
        else
            call DMGetGlobalVector(self%dm, older_slope, ierr)
            call check_status(ierr, FAILED)
            call divided(self%older_solution, self%oldest_solution, h2, older_slope)
            call divided(old_slope, older_slope, h1 + h2, new_slope)
            call divided(curvature, new_slope, dt + h1 + h2, old_slope)
            call VecCopy(old_slope, curvature, ierr)
            call check_status(ierr, FAILED)
            call VecScale(curvature, 4.0_real64/3.0_real64*dt**3, ierr)
            call check_status(ierr, FAILED)
            call DMRestoreGlobalVector(self%dm, older_slope, ierr)
            call check_status(ierr, FAILED)
        end if

        ! weight = atol + rtol*max(|y|, |y^n|)
        call VecCopy(self%solution, weight, ierr)
        call check_status(ierr, FAILED)
        call VecAbs(weight, ierr)
        call check_status(ierr, FAILED)
        call VecCopy(self%old_solution, new_slope, ierr)
        call check_status(ierr, FAILED)
        call VecAbs(new_slope, ierr)
        call check_status(ierr, FAILED)
        call VecPointwiseMax(weight, weight, new_slope, ierr)
        call check_status(ierr, FAILED)
        call VecAYPX(weight, self%step_control%error%relative_tolerance, self%error_tolerance, ierr)
        call check_status(ierr, FAILED)
        call VecPointwiseDivide(curvature, curvature, weight, ierr)
        call check_status(ierr, FAILED)
        call VecPointwiseMult(curvature, curvature, self%error_mask, ierr)
        call check_status(ierr, FAILED)
        call VecNorm(curvature, NORM_2, norm, ierr)
        call check_status(ierr, FAILED)
        call VecSum(self%error_mask, count, ierr)
        call check_status(ierr, FAILED)
        error = norm/sqrt(max(count, 1.0_real64))

        call DMRestoreGlobalVector(self%dm, new_slope, ierr)
        call check_status(ierr, FAILED)
        call DMRestoreGlobalVector(self%dm, old_slope, ierr)
        call check_status(ierr, FAILED)
        call DMRestoreGlobalVector(self%dm, curvature, ierr)
        call check_status(ierr, FAILED)
        call DMRestoreGlobalVector(self%dm, weight, ierr)
        call check_status(ierr, FAILED)
    contains
        !> result = (upper - lower)/span
        subroutine divided(upper, lower, span, result)
            implicit none (type, external)
            Vec, intent(in) :: upper, lower
            real(real64), intent(in) :: span
            Vec, intent(inout) :: result
            PetscErrorCode :: code

            call VecWAXPY(result, -1.0_real64, lower, upper, code)
            call check_status(code, FAILED)
            call VecScale(result, 1.0_real64/span, code)
            call check_status(code, FAILED)
        end subroutine divided
    end function local_error

    !> How much constitutive work the run did on this rank.
    subroutine report_closure_work(self)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self

        integer(int64) :: evaluations, tangent_evaluations, publications

        evaluations = 0
        tangent_evaluations = 0
        publications = 0
        call self%physics%get_work(evaluations, tangent_evaluations, publications)
        call global_logger%log_information("closure: asked "//long_text(evaluations)// &
                                           ", asked with tangents "//long_text(tangent_evaluations)// &
                                           ", phase splits "//long_text(publications))
    end subroutine report_closure_work

    pure function long_text(value) result(text)
        implicit none (type, external)
        integer(int64), intent(in) :: value
        character(len=:), allocatable :: text

        character(len=24) :: buffer

        write (buffer, '(i0)') value
        allocate (text, source=trim(buffer))
    end function long_text

    !> The earliest output time still ahead, or the end of the window.
    pure function next_output_time(self) result(time)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        real(real64) :: time

        time = min(self%end_time, self%writers%fields%get_next_time(), self%writers%history%get_next_time())
        if (time <= self%time) time = self%end_time
    end function next_output_time

    !> The iteration-count controller: grow an easy step, shrink a laboured one.
    pure function next_step_length(control, dt, iterations) result(next)
        implicit none (type, external)
        type(type_step_control), intent(in) :: control
        real(real64), intent(in) :: dt
        integer(int32), intent(in) :: iterations
        real(real64) :: next

        next = dt
        if (iterations <= control%iterations_low) then
            next = dt*control%grow
        else if (iterations >= control%iterations_high) then
            next = dt*control%shrink
        end if
        next = min(max(next, control%minimum), control%maximum)
    end function next_step_length

    !> Solve one step of length `dt` from the accepted state, at the chosen order.
    !>
    !> Converged only when SNES converged and the solution is finite; a solve
    !> that did not converge is refused here and leaves the accepted state, the
    !> auxiliary fields and the time as they were.
    subroutine attempt_step(self, dt, converged, iterations)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        real(real64), intent(in) :: dt
        logical, intent(inout) :: converged
        integer(int32), intent(inout) :: iterations

        SNESConvergedReason :: reason
        PetscInt :: taken
        PetscReal :: norm
        PetscErrorCode :: ierr

        converged = .false.
        iterations = 0
        if (.not. (dt > 0.0_real64) .or. .not. ieee_is_finite(dt)) error stop "A step length must be positive"

        self%dt = dt
        ierr = 0
        call store_constants(self)
        call self%physics%clear_fault()
        call self%physics%set_time(self%time + dt)
        call hold_essential_values(self)
        if (self%num_seepage > 0) call update_seepage_bounds(self)

        call SNESSolve(self%snes, PETSC_NULL_VEC, self%solution, ierr)
        call check_status(ierr, "SNES could not solve the step")
        call SNESGetIterationNumber(self%snes, taken, ierr)
        call check_status(ierr, "SNES could not report its iterations")
        iterations = taken
        call SNESGetConvergedReason(self%snes, reason, ierr)
        call check_status(ierr, "SNES could not report why it stopped")
        if (reason%v > 0 .or. failed_on_round_off(self, reason)) then
            call VecNorm(self%solution, NORM_INFINITY, norm, ierr)
            call check_status(ierr, "PETSc could not measure the solution")
            converged = ieee_is_finite(norm)
        end if
        if (.not. converged) then
            call report_fault(self)
            call discard_failed_factorization(self, reason)
            call refuse_step(self)
        end if
    end subroutine attempt_step

    !> Whether the line search failed on a Newton step shorter than the step tolerance times the solution, which
    !> newtonls takes as converged after a failed search: nleqerr returns without the length of the step it failed on,
    !> so newtonls cannot tell, and a step started at round-off would be refused.
    logical function failed_on_round_off(self, reason)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        SNESConvergedReason, intent(in) :: reason

        Vec :: update
        PetscReal :: absolute, relative, step, update_norm, solution_norm
        PetscInt :: iterations, evaluations
        PetscErrorCode :: ierr

        failed_on_round_off = .false.
        if (reason%v /= SNES_DIVERGED_LINE_SEARCH%v) return
        call SNESGetTolerances(self%snes, absolute, relative, step, iterations, evaluations, ierr)
        call check_status(ierr, "SNES could not report its tolerances")
        call SNESGetSolutionUpdate(self%snes, update, ierr)
        call check_status(ierr, "SNES could not report its last step")
        call VecNorm(update, NORM_2, update_norm, ierr)
        if (ierr == 0) call VecNorm(self%solution, NORM_2, solution_norm, ierr)
        call check_status(ierr, "PETSc could not measure the last step")
        failed_on_round_off = update_norm < step*solution_norm
    end function failed_on_round_off

    module procedure insert_essential_values
        PetscScalar, pointer :: raw(:)
        PetscErrorCode :: ierr
        integer(int32) :: k

        if (size(self%essential%dofs) == 0) return
        call VecGetArray(local, raw, ierr)
        if (ierr /= 0) error stop "PETSc could not open a local state"
        do k = 1, size(self%essential%dofs, kind=int32)
            raw(self%essential%dofs(k)) = self%essential%values(k)
        end do
        call VecRestoreArray(local, raw, ierr)
        call check_status(ierr, "PETSc could not close a local state")
    end procedure insert_essential_values

    !> Hold every seepage face's pressure between its data's bounds at the new time.
    !>
    !> values(2) and values(3) of a seepage condition are the drying and the
    !> saturation pressure; every other degree of freedom is unbounded. The pressure
    !> on a face is the liquid pressure of the water's face unknowns where it has them,
    !> on the faces of its conditions, and the pressure's own unknowns on the face otherwise.
    subroutine update_seepage_bounds(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        character(len=*), parameter :: FAILED = "PETSc could not set the variable bounds"
        PetscSection :: section
        Vec :: lower_local, upper_local
        PetscScalar, pointer :: lower_raw(:), upper_raw(:)
        PetscErrorCode :: ierr
        real(real64) :: values(BC_DATA_SIZE)
        integer(int32) :: face, field

        call DMGetLocalVector(self%dm, lower_local, ierr)
        call check_status(ierr, FAILED)
        call DMGetLocalVector(self%dm, upper_local, ierr)
        call check_status(ierr, FAILED)
        call VecSet(lower_local, PETSC_NINFINITY, ierr)
        call check_status(ierr, FAILED)
        call VecSet(upper_local, PETSC_INFINITY, ierr)
        call check_status(ierr, FAILED)
        call DMGetLocalSection(self%dm, section, ierr)
        call check_status(ierr, FAILED)
        call VecGetArray(lower_local, lower_raw, ierr)
        if (ierr /= 0) error stop FAILED
        call VecGetArray(upper_local, upper_raw, ierr)
        if (ierr /= 0) error stop FAILED
        field = self%field_numbers(ROLE_FACE, PHYSICS_TYPES_HYDRAULIC)
        if (field < 0) field = self%pressure_field
        do face = 1, self%num_seepage
            call self%physics%read_boundary_data(self%seepage_slots(face), values)
            if (stratum_is_empty(self%dm, self%seepage_ids(face))) cycle
            call bound_face(self, section, field, self%seepage_ids(face), values(2:3)/self%pressure_scale, lower_raw, &
                            upper_raw)
        end do
        call VecRestoreArray(lower_local, lower_raw, ierr)
        call check_status(ierr, FAILED)
        call VecRestoreArray(upper_local, upper_raw, ierr)
        call check_status(ierr, FAILED)
        call DMLocalToGlobalBegin(self%dm, lower_local, INSERT_VALUES, self%lower_bound, ierr)
        call check_status(ierr, FAILED)
        call DMLocalToGlobalEnd(self%dm, lower_local, INSERT_VALUES, self%lower_bound, ierr)
        call check_status(ierr, FAILED)
        call DMLocalToGlobalBegin(self%dm, upper_local, INSERT_VALUES, self%upper_bound, ierr)
        call check_status(ierr, FAILED)
        call DMLocalToGlobalEnd(self%dm, upper_local, INSERT_VALUES, self%upper_bound, ierr)
        call check_status(ierr, FAILED)
        call DMRestoreLocalVector(self%dm, lower_local, ierr)
        call check_status(ierr, FAILED)
        call DMRestoreLocalVector(self%dm, upper_local, ierr)
        call check_status(ierr, FAILED)
        call SNESVISetVariableBounds(self%snes, self%lower_bound, self%upper_bound, ierr)
        call check_status(ierr, "PETSc rejected the variable bounds")
    end subroutine update_seepage_bounds

    !> Hold the unknowns of one field on the closure of the faces of one "Face Sets" value between two bounds.
    subroutine bound_face(self, section, field, face_id, bounds, lower_raw, upper_raw)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        PetscSection, intent(in) :: section
        !> Zero-based field number
        integer(int32), intent(in) :: field
        !> "Face Sets" value of the faces
        integer(int32), intent(in) :: face_id
        !> The lower and the upper bound, in the solution's unit
        real(real64), intent(in) :: bounds(2)
        !> The bounds of the local state
        PetscScalar, intent(inout) :: lower_raw(:), upper_raw(:)

        character(len=*), parameter :: FAILED = "PETSc could not read a seepage face"
        IS :: facets
        PetscInt, pointer :: points(:), closure(:)
        PetscInt :: k, c, closure_size, offset, num_dofs
        PetscErrorCode :: ierr

        call DMGetStratumIS(self%dm, "Face Sets", face_id, facets, ierr)
        call check_status(ierr, FAILED)
        call ISGetIndices(facets, points, ierr)
        if (ierr /= 0) error stop FAILED
        do k = 1, size(points)
            nullify (closure)
            call DMPlexGetTransitiveClosure(self%dm, points(k), PETSC_TRUE, closure_size, closure, ierr)
            if (ierr /= 0) error stop FAILED
            do c = 1, closure_size
                call PetscSectionGetFieldDof(section, closure(2*c - 1), field, num_dofs, ierr)
                call check_status(ierr, FAILED)
                if (num_dofs <= 0) cycle
                call PetscSectionGetFieldOffset(section, closure(2*c - 1), field, offset, ierr)
                call check_status(ierr, FAILED)
                lower_raw(offset + 1:offset + num_dofs) = bounds(1)
                upper_raw(offset + 1:offset + num_dofs) = bounds(2)
            end do
            call DMPlexRestoreTransitiveClosure(self%dm, points(k), PETSC_TRUE, closure_size, closure, ierr)
            call check_status(ierr, FAILED)
        end do
        call ISRestoreIndices(facets, points, ierr)
        call check_status(ierr, FAILED)
        call ISDestroy(facets, ierr)
        call check_status(ierr, FAILED)
    end subroutine bound_face

    !> Return to the accepted state.
    subroutine refuse_step(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        PetscErrorCode :: ierr

        call VecCopy(self%old_solution, self%solution, ierr)
        if (ierr == 0) call VecCopy(self%accepted_auxiliary, self%auxiliary, ierr)
        if (ierr /= 0) error stop "PETSc could not restore the accepted state"
        call self%physics%set_time(self%time)
    end subroutine refuse_step

    !> Make the solved state the accepted one and shift the history.
    subroutine accept_step(self, dt)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        real(real64), intent(in) :: dt

        PetscErrorCode :: ierr

        call VecCopy(self%older_solution, self%oldest_solution, ierr)
        if (ierr == 0) call VecCopy(self%old_solution, self%older_solution, ierr)
        if (ierr == 0) call VecCopy(self%solution, self%old_solution, ierr)
        call check_status(ierr, "PETSc could not shift the accepted states")
        self%history_steps = [dt, self%history_steps(1)]
        self%history_depth = min(self%history_depth + 1, 2)
        self%time = self%time + dt
        call publish_accepted_state(self)
        call VecCopy(self%auxiliary, self%accepted_auxiliary, ierr)
        call check_status(ierr, "PETSc could not publish the accepted state")
    end subroutine accept_step

    !> A failed direct factorisation would otherwise be reused by the retry.
    subroutine discard_failed_factorization(self, reason)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        SNESConvergedReason, intent(in) :: reason

        KSP :: ksp
        PetscErrorCode :: ierr

        if (reason%v /= SNES_DIVERGED_LINEAR_SOLVE%v) return
        call SNESGetKSP(self%snes, ksp, ierr)
        call check_status(ierr, "SNES could not report its linear solver")
        call KSPReset(ksp, ierr)
        call check_status(ierr, "PETSc could not discard the failed factorisation")
    end subroutine discard_failed_factorization

    !> Name the state the closure could not answer for, if an integrand recorded one.
    subroutine report_fault(self)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self

        integer(int32) :: slot
        real(real64) :: temperature, pressure

        if (.not. self%physics%has_fault()) return
        slot = 0
        temperature = 0.0_real64
        pressure = 0.0_real64
        call self%physics%get_fault(slot, temperature, pressure)
        call global_logger%log_warning("The closure has no state for material slot "//to_text(slot)// &
                                       " at T = "//real_text(temperature)//" C, p_w = "//real_text(pressure)//" Pa")
    end subroutine report_fault

    !> Copy the accepted potentials into the auxiliary history fields.
    !>
    !> The boundary values are inserted first, so an essential degree of
    !> freedom carries the value the step was solved with.
    module subroutine publish_accepted_state(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        PetscErrorCode :: ierr

        call DMGlobalToLocalBegin(self%dm, self%old_solution, INSERT_VALUES, self%local_solution, ierr)
        call check_status(ierr, "PETSc could not scatter the accepted state")
        call DMGlobalToLocalEnd(self%dm, self%old_solution, INSERT_VALUES, self%local_solution, ierr)
        call check_status(ierr, "PETSc could not scatter the accepted state")
        call hold_essential_values(self)
        call insert_essential_values(self, self%local_solution)
        call self%physics%shift_storage_history()
        call publish_field(self, self%temperature_field, AUX_TEMPERATURE_OLD, AUX_TEMPERATURE_OLDER)
        call publish_field(self, self%pressure_field, AUX_PRESSURE_OLD, AUX_PRESSURE_OLDER)
        call publish_field(self, self%field_numbers(ROLE_CONSTANT, PHYSICS_TYPES_THERMAL), AUX_TEMPERATURE_OLD_CONSTANT, &
                           AUX_TEMPERATURE_OLDER_CONSTANT)
        call publish_field(self, self%field_numbers(ROLE_CONSTANT, PHYSICS_TYPES_HYDRAULIC), AUX_PRESSURE_OLD_CONSTANT, &
                           AUX_PRESSURE_OLDER_CONSTANT)
    end subroutine publish_accepted_state

    !> Make the accepted values of one field of the solution, if there is one, the latest of its history.
    subroutine publish_field(self, field, old, older)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        PetscInt, intent(in) :: field
        integer(int32), intent(in) :: old, older

        if (field < 0) return
        call shift_history(self, old, older)
        call copy_field(self, field, old)
    end subroutine publish_field

    !> Auxiliary field `older` takes the values of auxiliary field `old`.
    subroutine shift_history(self, old, older)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        integer(int32), intent(in) :: old, older

        character(len=*), parameter :: FAILED = "PETSc could not shift an auxiliary history field"
        PetscSection :: section
        PetscScalar, pointer :: raw(:)
        PetscInt :: point, p_start, p_end, old_offset, older_offset, num_dofs
        PetscErrorCode :: ierr

        call DMGetLocalSection(self%aux_dm, section, ierr)
        call check_status(ierr, FAILED)
        call PetscSectionGetChart(section, p_start, p_end, ierr)
        call check_status(ierr, FAILED)
        call VecGetArray(self%auxiliary, raw, ierr)
        if (ierr /= 0) error stop FAILED
        do point = p_start, p_end - 1
            call PetscSectionGetFieldDof(section, point, old - 1, num_dofs, ierr)
            call check_status(ierr, FAILED)
            if (num_dofs <= 0) cycle
            call PetscSectionGetFieldOffset(section, point, old - 1, old_offset, ierr)
            call check_status(ierr, FAILED)
            call PetscSectionGetFieldOffset(section, point, older - 1, older_offset, ierr)
            call check_status(ierr, FAILED)
            raw(older_offset + 1:older_offset + num_dofs) = raw(old_offset + 1:old_offset + num_dofs)
        end do
        call VecRestoreArray(self%auxiliary, raw, ierr)
        call check_status(ierr, FAILED)
    end subroutine shift_history

    !> Auxiliary field `aux` takes the values of solution field `field`, in its unit.
    subroutine copy_field(self, field, aux)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        PetscInt, intent(in) :: field
        integer(int32), intent(in) :: aux

        character(len=*), parameter :: FAILED = "PETSc could not copy a field into its history"
        PetscSection :: section, aux_section
        PetscScalar, pointer :: solution_raw(:), aux_raw(:)
        PetscInt :: point, p_start, p_end, offset, aux_offset, num_dofs, aux_dofs
        PetscErrorCode :: ierr

        call DMGetLocalSection(self%dm, section, ierr)
        call check_status(ierr, FAILED)
        call DMGetLocalSection(self%aux_dm, aux_section, ierr)
        call check_status(ierr, FAILED)
        call PetscSectionGetChart(section, p_start, p_end, ierr)
        call check_status(ierr, FAILED)
        call VecGetArrayRead(self%local_solution, solution_raw, ierr)
        if (ierr /= 0) error stop FAILED
        call VecGetArray(self%auxiliary, aux_raw, ierr)
        if (ierr /= 0) error stop FAILED
        do point = p_start, p_end - 1
            call PetscSectionGetFieldDof(section, point, field, num_dofs, ierr)
            call check_status(ierr, FAILED)
            if (num_dofs <= 0) cycle
            call PetscSectionGetFieldDof(aux_section, point, aux - 1, aux_dofs, ierr)
            call check_status(ierr, FAILED)
            if (aux_dofs /= num_dofs) error stop "An auxiliary history field does not match its solution field"
            call PetscSectionGetFieldOffset(section, point, field, offset, ierr)
            call check_status(ierr, FAILED)
            call PetscSectionGetFieldOffset(aux_section, point, aux - 1, aux_offset, ierr)
            call check_status(ierr, FAILED)
            aux_raw(aux_offset + 1:aux_offset + num_dofs) = solution_raw(offset + 1:offset + num_dofs)
        end do
        call VecRestoreArray(self%auxiliary, aux_raw, ierr)
        call check_status(ierr, FAILED)
        call VecRestoreArrayRead(self%local_solution, solution_raw, ierr)
        call check_status(ierr, FAILED)
    end subroutine copy_field

    !> One progress line at the `Output.json` print interval, and at the end.
    subroutine report_progress(self, iterations, force)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        integer(int32), intent(in) :: iterations
        logical, intent(in) :: force

        if (.not. force) then
            if (self%progress_interval <= 0.0_real64) return
            if (self%time < self%next_progress_time) return
            do while (self%next_progress_time <= self%time)
                self%next_progress_time = self%next_progress_time + self%progress_interval
            end do
        end if
        call global_logger%log_information("t = "//real_text(self%time)//" s, dt = "//real_text(self%dt)// &
                                           " s, iterations "//to_text(iterations)//", accepted "// &
                                           to_text(self%accepted_steps)//", refused "//to_text(self%rejected_steps)// &
                                           ", next "//real_text(self%next_step)//" s")
    end subroutine report_progress

    pure function real_text(value) result(text)
        implicit none (type, external)
        real(real64), intent(in) :: value
        character(len=:), allocatable :: text

        character(len=24) :: buffer

        write (buffer, '(es12.5)') value
        allocate (text, source=trim(adjustl(buffer)))
    end function real_text

end submodule ftcms_step
