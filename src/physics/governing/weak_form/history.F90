!> The stored water and enthalpy of the accepted states, at every quadrature point.
!>
!> \[
!>   \dot X=(c_0X+c_1X^n+c_2X^{n-1})/\Delta t,\qquad X\in\{W,U\},
!> \]
!>
!> the BDF rate, is a difference of one function of the state: \(X^n\) and
!> \(X^{n-1}\) are evaluated once at each point and shifted when a step is
!> accepted. A point still holds the accepted state when the next step first
!> asks for its storage, which then costs nothing.
module physics_governing_weak_form_history
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use :: physics_governing_weak_form_closure, only: type_closure, type_closure_fault, type_closure_point
    use :: core_constants_ids, only: CLOSURE_COUNT, CLOSURE_ENTHALPY, CLOSURE_SLOPES_COUNT, CLOSURE_WATER
    implicit none (type, external)
    private

    public :: type_storage_history

    !> How many values of the closure are differenced in time: the first ones.
    integer(int32), parameter :: NUM_STORED = max(CLOSURE_WATER, CLOSURE_ENTHALPY)

    !> The storage of the accepted and older states, and the BDF step it is differenced over.
    type :: type_storage_history
        private
        !> Time step, s; zero for a steady equation.
        real(real64) :: dt = 0.0_real64
        !> Weights of the current, accepted and older storage: backward Euler is (1, -1, 0).
        real(real64) :: bdf(3) = [1.0_real64, -1.0_real64, 0.0_real64]
        !> Storage of the accepted and older states at (`CLOSURE_*`, q, cell).
        real(real64), allocatable :: accepted(:, :, :)
        real(real64), allocatable :: older(:, :, :)
        !> Whether they are known, at (q, cell).
        logical, allocatable :: accepted_known(:, :)
        logical, allocatable :: older_known(:, :)
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self), non_overridable :: initialize => initialize_storage_history
        procedure, public, pass(self), non_overridable :: destroy => destroy_storage_history
        ! ---- Mutator ----
        procedure, public, pass(self), non_overridable :: set_step => set_history_step
        procedure, public, pass(self), non_overridable :: shift => shift_storage_history
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self), non_overridable :: read => read_storage_history
        procedure, public, pass(self), non_overridable :: compute_rate => compute_storage_rate
        ! ---- Getter ----
        procedure, public, pass(self), non_overridable :: get_step => get_history_step
    end type type_storage_history

contains

    !> Size the history to the assembly, with nothing known. \(O(N_q N_K)\) memory.
    subroutine initialize_storage_history(self, num_points, num_cells)
        implicit none (type, external)
        class(type_storage_history), intent(inout) :: self
        !> Quadrature points per cell.
        integer(int32), intent(in) :: num_points
        !> Local cells.
        integer(int32), intent(in) :: num_cells

        call self%destroy()
        allocate (self%accepted(NUM_STORED, num_points, num_cells), source=0.0_real64)
        allocate (self%older(NUM_STORED, num_points, num_cells), source=0.0_real64)
        allocate (self%accepted_known(num_points, num_cells), self%older_known(num_points, num_cells), source=.false.)
    end subroutine initialize_storage_history

    !> Release the history. Costs \(O(1)\).
    subroutine destroy_storage_history(self)
        implicit none (type, external)
        class(type_storage_history), intent(inout) :: self

        if (allocated(self%accepted)) deallocate (self%accepted, self%older, self%accepted_known, self%older_known)
    end subroutine destroy_storage_history

    !> Set the step the next solve takes and its BDF weights. Costs \(O(1)\).
    pure subroutine set_history_step(self, dt, bdf)
        implicit none (type, external)
        class(type_storage_history), intent(inout) :: self
        !> Time step, s.
        real(real64), intent(in) :: dt
        !> Weights of the current, accepted and older storage.
        real(real64), intent(in) :: bdf(3)

        self%dt = dt
        self%bdf = bdf
    end subroutine set_history_step

    !> Make the accepted storage the older one.
    !>
    !> Call when the accepted state becomes the older one; the new accepted
    !> storage is read when a step first needs it. Costs \(O(N_q N_K)\).
    subroutine shift_storage_history(self)
        implicit none (type, external)
        class(type_storage_history), intent(inout) :: self

        if (.not. allocated(self%accepted_known)) return
        self%older(:, :, :) = self%accepted
        self%older_known(:, :) = self%accepted_known
        self%accepted_known(:, :) = .false.
    end subroutine shift_storage_history

    !> Make the storage of the accepted states known at one point.
    !>
    !> Call before the point's own state is evaluated: the point still holds the
    !> accepted state then, when the step that was accepted ended on it. Costs
    !> one evaluation per state not known yet. Records a fault and fails with
    !> `ok = .false.` when the closure cannot answer at one of them.
    pure subroutine read_storage_history(self, closure, point, q, cell, slot, accepted, older, parts, fault, ok)
        implicit none (type, external)
        class(type_storage_history), intent(inout) :: self
        class(type_closure), intent(inout) :: closure
        !> The closure point of (q, cell).
        type(type_closure_point), intent(inout) :: point
        integer(int32), intent(in) :: q
        integer(int32), intent(in) :: cell
        !> Slot in the closure's material table.
        integer(int32), intent(in) :: slot
        !> \((T,p_w)\) of the accepted and older states, C and Pa.
        real(real64), intent(in) :: accepted(2)
        real(real64), intent(in) :: older(2)
        !> The stored values the equations difference, by `CLOSURE_*`.
        logical, intent(in) :: parts(CLOSURE_COUNT)
        type(type_closure_fault), intent(inout) :: fault
        logical, intent(inout) :: ok

        real(real64) :: values(CLOSURE_COUNT), slopes(2, CLOSURE_SLOPES_COUNT)

        ok = .true.
        if (.not. self%dt > 0.0_real64) return
        if (.not. allocated(self%accepted)) error stop "The storage history is used before it is allocated"
        if (.not. self%accepted_known(q, cell)) then
            call closure%evaluate(point, slot, accepted(1), accepted(2), parts, .false., values, slopes, ok)
            if (.not. ok) then
                call fault%note(slot, accepted(1), accepted(2))
                return
            end if
            self%accepted(:, q, cell) = values(:NUM_STORED)
            self%accepted_known(q, cell) = .true.
        end if
        if (self%older_known(q, cell) .or. abs(self%bdf(3)) <= 0.0_real64) return
        call closure%evaluate(point, slot, older(1), older(2), parts, .false., values, slopes, ok)
        if (.not. ok) then
            call fault%note(slot, older(1), older(2))
            return
        end if
        self%older(:, q, cell) = values(:NUM_STORED)
        self%older_known(q, cell) = .true.
    end subroutine read_storage_history

    !> \((c_0X+c_1X^n+c_2X^{n-1})/\Delta t\) of one stored value at one point. Costs \(O(1)\).
    pure function compute_storage_rate(self, quantity, value, q, cell) result(rate)
        implicit none (type, external)
        class(type_storage_history), intent(in) :: self
        !> `CLOSURE_WATER` or `CLOSURE_ENTHALPY`.
        integer(int32), intent(in) :: quantity
        !> \(X\) at the current state.
        real(real64), intent(in) :: value
        integer(int32), intent(in) :: q
        integer(int32), intent(in) :: cell
        real(real64) :: rate

        rate = self%bdf(1)*value
        rate = rate + self%bdf(2)*self%accepted(quantity, q, cell)
        rate = rate + self%bdf(3)*self%older(quantity, q, cell)
        rate = rate/self%dt
    end function compute_storage_rate

    !> The step, s, zero for a steady equation, and the BDF weight of the current storage.
    pure subroutine get_history_step(self, dt, lead)
        implicit none (type, external)
        class(type_storage_history), intent(in) :: self
        real(real64), intent(inout) :: dt
        real(real64), intent(inout) :: lead

        dt = self%dt
        lead = self%bdf(1)
    end subroutine get_history_step

end module physics_governing_weak_form_history
