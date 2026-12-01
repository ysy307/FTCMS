!> The frozen constitutive contract every water and heat kernel evaluates.
!>
!> One map, evaluated cell-locally,
!>
!> \[
!>   (T,p_w,\text{material})\longmapsto
!>   \bigl(W,\;U,\;p_l,\;k_r\bigr),
!> \]
!>
!> together with its tangents in both unknowns. Every value is produced by the
!> repository's own governing models -- `type_hydraulic` and `type_thermal`,
!> built from `Basic.json` -- so every discretisation evaluates the same
!> freezing closure rather than a second statement of it. Nothing here restates
!> a retention curve, a freezing curve, an impedance law or a storage formula.
!>
!> ## The two pressures
!>
!> The solved unknown is \(p_w\), the **total-water-equivalent** pore
!> pressure: the closure defines the total stored water as the unfrozen
!> equivalent content at that pressure, and it is \(p_w\) the mass balance
!> transports. It is not the pressure of the liquid phase.
!>
!> The liquid phase sees \(p_l=-\psi_{\mathrm{eff}}\), where
!> \(\psi_{\mathrm{eff}}\) is the effective suction the phase split publishes: a
!> smooth maximum of the matric suction of \(p_w\) and the freezing suction of
!> the generalized Clapeyron relation, limited by the pore volume. Freezing
!> raises that suction, and \(\nabla p_l\) is what draws water toward a front --
!> the cryosuction a freezing soil shows.
!>
!> Cryosuction therefore enters this contract exactly once, through
!> \(\psi_{\mathrm{eff}}\), and it enters in two places that are the same
!> number: the Darcy driver \(p_l\), and the head at which the relative
!> conductivity is evaluated (`calc_head_hcf` reads \(\psi_{\mathrm{eff}}\) off
!> the state when it is set). There is no second cryosuction term anywhere in
!> this module, no thermo-osmotic contribution added on top of it, and no
!> inverse map \(p_l\to p_w\): the unknown stays \(p_w\), and \(p_l\) is a
!> published function of it. A solver that drove the flux with \(\nabla p_w\)
!> and then added a freezing-suction term of its own would count the same
!> physics twice.
!>
!> Writing the liquid driver on the unknowns by the chain rule,
!>
!> \[
!>   \nabla p_l=\frac{\partial p_l}{\partial p_w}\nabla p_w
!>             +\frac{\partial p_l}{\partial T}\nabla T,\qquad
!>   \frac{\partial p_l}{\partial p_w}=-\frac{\partial\psi_{\mathrm{eff}}}{\partial p_w},
!> \]
!>
!> is what the tangents below report, so a consumer composes one driver and not
!> two.
!>
!> ## The stored quantity
!>
!> \(W\) is `compute_total_storage`,
!>
!> \[
!>   W=\theta_w+\frac{\rho_i}{\rho_w}\theta_i+\theta_v+S_c,\qquad
!>   S_c=\frac{S_s}{\rho_{\mathrm{std}}g}\max(0,p_w-p_{\mathrm{sat}}),
!> \]
!>
!> This is the full frozen quantity: the ice term through its density ratio,
!> the vapour term when the run carries it, and the compressive storage.
!>
!> ## Tangents
!>
!> Every tangent is the governing models' own, evaluated at the same published
!> state as the value: the phase split publishes the analytic tangents of the
!> contents and of \(\psi_{\mathrm{eff}}\), and the models compose them through
!> the closed-form laws of `constitutive_laws`, whose value and derivative are
!> generated from one SymPy statement. Nothing is differenced, so a tangent costs
!> one phase split, the one its value needs. Each tangent is the derivative on
!> the branch the state is on (ice present or not, compressive storage open or
!> not), which at a branch change is the one-sided derivative from that side.
!>
!> ## Repetition
!>
!> Every quadrature point, and every node of a nodal pressure, owns one
!> `type_closure_point`: the state published there and what was evaluated of it.
!> A state is published once, and each value of the response is evaluated once
!> and only when an equation asks for it, so the Jacobian continues from the split
!> its residual solved and adds the slopes. A point forgets its state when it is
!> asked for another one.
module physics_governing_weak_form_closure
    use, intrinsic :: iso_fortran_env, only: int32, int64, real64
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use :: core_physical_constants, only: gravity_acceleration
    use :: module_core, only: type_state, type_config_hcf
    use :: module_input, only: type_input, input_translator
    use :: constitutive_constants, only: celsius_to_kelvin, tangent_pressure, tangent_temperature, &
        rh_gas_constant => universal_gas_constant, rh_molar_mass_water => molar_mass_water, &
        rh_reference_water_density => reference_water_density
    use :: physics_governing_thermal, only: type_thermal
    use :: physics_governing_hydraulic, only: type_hydraulic
    implicit none (type, external)
    private

    public :: type_closure
    public :: type_closure_point
    public :: type_closure_fault

    ! What the closure gives at a state, as positions in an array of values. The
    ! first `NUM_CLOSURE_SLOPES` of them have slopes in the unknowns.
    integer(int32), parameter, public :: CLOSURE_WATER = 1           !< \(W\), total stored water, dimensionless.
    integer(int32), parameter, public :: CLOSURE_ENTHALPY = 2        !< \(U\), enthalpy density, J/m3.
    integer(int32), parameter, public :: CLOSURE_LIQUID_PRESSURE = 3 !< \(p_l=-\psi_{\mathrm{eff}}\), Pa.
    integer(int32), parameter, public :: CLOSURE_CONDUCTIVITY = 4    !< \(k_r\), positive; its slopes are \(\ln k_r\)'s.
    integer(int32), parameter, public :: CLOSURE_THERMAL = 5         !< \(\lambda\), of an isotropic tensor, W/(m K).
    integer(int32), parameter, public :: CLOSURE_LIQUID = 6          !< \(\theta_w\), liquid water content.
    integer(int32), parameter, public :: CLOSURE_ICE = 7             !< \(\theta_i\), ice content.
    integer(int32), parameter, public :: CLOSURE_VAPOR = 8           !< \(\theta_v\), vapour content.
    integer(int32), parameter, public :: CLOSURE_CARRIED = 9         !< \(\rho_wc_w\), J/(m3 K).
    integer(int32), parameter, public :: NUM_CLOSURE_VALUES = 9
    integer(int32), parameter, public :: NUM_CLOSURE_SLOPES = 5

    !> The values the phase split itself gives, known wherever a state is published.
    logical, parameter :: FROM_SPLIT(NUM_CLOSURE_VALUES) = &
        [.false., .false., .true., .false., .false., .true., .true., .true., .false.]

    !> Installation probe pressure, Pa; not a conductivity normalisation state.
    real(real64), parameter :: REFERENCE_PRESSURE = 0.0_real64
    !> Installation probe temperature, C. No unfrozen-state guarantee is assumed.
    real(real64), parameter :: REFERENCE_TEMPERATURE = 20.0_real64
    !> Relative departure from isotropy a thermal conductivity tensor may carry.
    real(real64), parameter :: ISOTROPY_TOLERANCE = 1.0e-12_real64

    !> The closure at one point: the state published there and what was evaluated of it.
    type :: type_closure_point
        private
        !> The phase split of the published state, with its tangents.
        type(type_state) :: state
        !> Whether a state is published, and which one.
        logical :: published = .false.
        integer(int32) :: slot = 0
        real(real64) :: temperature = 0.0_real64
        real(real64) :: pressure = 0.0_real64
        !> The values evaluated at the published state, by `CLOSURE_*`, and which are known.
        real(real64) :: values(NUM_CLOSURE_VALUES) = 0.0_real64
        logical :: has_value(NUM_CLOSURE_VALUES) = .false.
        !> Their slopes at (`tangent_pressure` or `tangent_temperature`, `CLOSURE_*`).
        real(real64) :: slopes(2, NUM_CLOSURE_SLOPES) = 0.0_real64
        logical :: has_slope(NUM_CLOSURE_VALUES) = .false.
    end type type_closure_point

    !> The first state the closure could not answer since the last clear.
    type :: type_closure_fault
        private
        logical :: recorded = .false.
        integer(int32) :: slot = 0
        real(real64) :: temperature = 0.0_real64
        real(real64) :: pressure = 0.0_real64
    contains
        ! ---- Mutator ----
        procedure, public, pass(self), non_overridable :: clear => clear_closure_fault
        procedure, public, pass(self), non_overridable :: note => note_closure_fault
        ! ---- Inquiry ----
        procedure, public, pass(self), non_overridable :: is_recorded => is_fault_recorded
        ! ---- Getter ----
        procedure, public, pass(self), non_overridable :: get => get_closure_fault
    end type type_closure_fault

    !> The governing models of a run and the material table they are evaluated for.
    type :: type_closure
        private
        ! Held as `class`: passing a `type` component to a type-bound procedure
        ! makes ifx rebuild the descriptor of every type nested in it, each time.
        class(type_hydraulic), allocatable :: hydraulic
        class(type_thermal), allocatable :: thermal
        !> The "Cell Sets" value of each slot's material.
        integer(int32), allocatable :: material_ids(:)
        !> The porosity of each slot.
        real(real64), allocatable :: porosity(:)
        !> The saturated hydraulic conductivity of each slot, m/s.
        real(real64), allocatable :: saturated_conductivity(:)
        !> Evaluations asked for without and with slopes, and phase splits solved.
        integer(int64) :: evaluations = 0_int64
        integer(int64) :: tangent_evaluations = 0_int64
        integer(int64) :: publications = 0_int64
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self), non_overridable :: initialize => initialize_closure
        procedure, public, pass(self), non_overridable :: destroy => destroy_closure
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self), non_overridable :: evaluate => evaluate_closure
        procedure, private, pass(self), non_overridable :: publish => publish_closure_state
        procedure, private, pass(self), non_overridable :: evaluate_flow
        procedure, private, pass(self), non_overridable :: evaluate_water
        procedure, private, pass(self), non_overridable :: evaluate_enthalpy
        procedure, private, pass(self), non_overridable :: evaluate_heat
        procedure, private, pass(self), non_overridable :: evaluate_carried_heat
        ! ---- Getter ----
        procedure, public, pass(self), non_overridable :: get_saturated_conductivity
        procedure, public, pass(self), non_overridable :: get_work => get_closure_work
        procedure, public, pass(self), non_overridable :: get_num_materials
    end type type_closure

contains

    ! ---- type_closure_fault ----

    !> Forget the recorded state. Costs \(O(1)\).
    pure subroutine clear_closure_fault(self)
        implicit none (type, external)
        class(type_closure_fault), intent(inout) :: self

        self%recorded = .false.
        self%slot = 0
        self%temperature = 0.0_real64
        self%pressure = 0.0_real64
    end subroutine clear_closure_fault

    !> Record a state the closure could not answer, unless one is recorded. Costs \(O(1)\).
    pure subroutine note_closure_fault(self, slot, temperature, pressure)
        implicit none (type, external)
        class(type_closure_fault), intent(inout) :: self
        integer(int32), intent(in) :: slot
        real(real64), intent(in) :: temperature, pressure

        if (self%recorded) return
        self%recorded = .true.
        self%slot = slot
        self%temperature = temperature
        self%pressure = pressure
    end subroutine note_closure_fault

    !> Whether a state was recorded since the last clear.
    pure function is_fault_recorded(self) result(recorded)
        implicit none (type, external)
        class(type_closure_fault), intent(in) :: self
        logical :: recorded

        recorded = self%recorded
    end function is_fault_recorded

    !> The recorded state; slot zero when there is none.
    pure subroutine get_closure_fault(self, slot, temperature, pressure)
        implicit none (type, external)
        class(type_closure_fault), intent(in) :: self
        integer(int32), intent(inout) :: slot
        real(real64), intent(inout) :: temperature, pressure

        slot = self%slot
        temperature = self%temperature
        pressure = self%pressure
    end subroutine get_closure_fault

    ! ---- type_closure ----

    !> Build the frozen closure of every material, in the order given.
    !>
    !> A material's slot is its index in `ids`, which is the number the
    !> auxiliary material field carries; its id is what the governing models key
    !> it by. Costs one governing-model construction for the whole table and one
    !> saturated conductivity evaluation per material.
    !>
    !> Fails by `error stop` on an empty or invalid table, and when the closure
    !> cannot evaluate its own reference state.
    subroutine initialize_closure(self, input, ids, porosities)
        implicit none (type, external)
        class(type_closure), intent(inout) :: self
        !> The project input the governing models are built from.
        type(type_input), intent(in) :: input
        !> The "Cell Sets" value of each material, in slot order.
        integer(int32), intent(in) :: ids(:)
        !> The porosity of each material, in slot order.
        real(real64), intent(in) :: porosities(:)

        integer(int32) :: m, count
        type(type_config_hcf) :: conductivity_function
        type(type_closure_point) :: reference
        real(real64) :: values(NUM_CLOSURE_VALUES), slopes(2, NUM_CLOSURE_SLOPES)
        logical :: everything(NUM_CLOSURE_VALUES)
        logical :: ok

        if (allocated(self%material_ids)) error stop "A closure is initialised twice"
        count = int(size(ids), int32)
        if (count < 1) error stop "The closure needs at least one material"
        if (size(porosities) /= count) error stop "The closure needs one porosity per material"
        do m = 1, count
            if (ids(m) < 1) error stop "A closure material needs a positive region identifier"
            if (porosities(m) <= 0.0_real64 .or. porosities(m) >= 1.0_real64) then
                error stop "A closure material needs a porosity strictly between zero and one"
            end if
        end do
        self%material_ids = ids
        self%porosity = porosities
        allocate (self%saturated_conductivity(count))
        allocate (self%thermal, self%hydraulic)
        call self%thermal%initialize(input, ids)
        call self%hydraulic%initialize(input, ids)
        do m = 1, count
            call conductivity_function%reset()
            call input_translator%execute(input, material_index(input, ids(m)), conductivity_function)
            call conductivity_function%get_hcf_values(k_sat=self%saturated_conductivity(m))
            if (.not. ieee_is_finite(self%saturated_conductivity(m))) then
                error stop "Nonfinite saturated conductivity in the closure"
            end if
            if (self%saturated_conductivity(m) <= 0.0_real64) then
                error stop "Nonpositive saturated conductivity in the closure"
            end if
            call self%hydraulic%hold_unfrozen_saturation(ids(m), porosities(m))
        end do
        everything = .true.
        ok = .false.
        call self%evaluate(reference, 1_int32, REFERENCE_TEMPERATURE, REFERENCE_PRESSURE, everything, .false., values, &
                           slopes, ok)
        if (.not. ok) error stop "The closure could not evaluate its own reference state"
    end subroutine initialize_closure

    !> Release the governing models and the table. Costs \(O(1)\).
    subroutine destroy_closure(self)
        implicit none (type, external)
        class(type_closure), intent(inout) :: self

        if (allocated(self%material_ids)) then
            call self%hydraulic%destroy()
            call self%thermal%destroy()
            deallocate (self%hydraulic, self%thermal)
            deallocate (self%material_ids, self%porosity, self%saturated_conductivity)
        end if
        self%evaluations = 0_int64
        self%tangent_evaluations = 0_int64
        self%publications = 0_int64
    end subroutine destroy_closure

    !> Make the asked values of one slot known at one state of a point.
    !>
    !> \[
    !>   (T,p_w)\longmapsto(p_l,\ W,\ U,\ k_r,\ \lambda,\dots),
    !> \]
    !> with \(k_r\) normalised by the slot's saturated conductivity, and with
    !> `with_tangents` the analytic tangents from the same phase split. The phase
    !> split is solved once per state of a point, and each value once; a state or
    !> value the point already holds costs \(O(1)\). The liquid pressure, its
    !> slopes and the contents come with the split.
    !>
    !> Fails with `ok = .false.` for a slot outside the table, a state outside
    !> the freezing model's domain, a conductivity that is not positive and
    !> finite, an anisotropic thermal conductivity, and a value or tangent that
    !> is not finite. A failed value stays unknown.
    subroutine evaluate_closure(self, point, slot, temperature, pressure, parts, with_tangents, values, slopes, ok)
        implicit none (type, external)
        class(type_closure), intent(inout) :: self
        !> The point the state belongs to; keeps the values for the next evaluation there.
        type(type_closure_point), intent(inout) :: point
        !> One-based index into the material table.
        integer(int32), intent(in) :: slot
        !> Temperature, C.
        real(real64), intent(in) :: temperature
        !> Total-water-equivalent pore pressure \(p_w\), Pa.
        real(real64), intent(in) :: pressure
        !> The values asked for, by `CLOSURE_*`.
        logical, intent(in) :: parts(NUM_CLOSURE_VALUES)
        !> Whether their slopes are asked for too.
        logical, intent(in) :: with_tangents
        !> What the closure gives, by `CLOSURE_*`. An entry that was not asked for
        !> and that the phase split does not give is meaningless; unchanged on failure.
        real(real64), intent(inout) :: values(NUM_CLOSURE_VALUES)
        !> Its slopes at (`tangent_pressure` or `tangent_temperature`, `CLOSURE_*`),
        !> under the same condition; the liquid pressure's are always known.
        real(real64), intent(inout) :: slopes(2, NUM_CLOSURE_SLOPES)
        !> True when every model supplied a usable value.
        logical, intent(inout) :: ok

        logical :: missing(NUM_CLOSURE_VALUES)

        if (with_tangents) then
            self%tangent_evaluations = self%tangent_evaluations + 1_int64
        else
            self%evaluations = self%evaluations + 1_int64
        end if
        ok = holds_state(point, slot, temperature, pressure)
        if (.not. ok) call self%publish(point, slot, temperature, pressure, ok)
        if (.not. ok) return
        if (with_tangents) then
            missing = parts .and. .not. point%has_slope
        else
            missing = parts .and. .not. point%has_value
        end if
        if (missing(CLOSURE_CONDUCTIVITY)) call self%evaluate_flow(point, with_tangents, ok)
        if (ok .and. missing(CLOSURE_THERMAL)) call self%evaluate_heat(point, with_tangents, ok)
        if (ok .and. missing(CLOSURE_WATER)) call self%evaluate_water(point, with_tangents, ok)
        if (ok .and. missing(CLOSURE_ENTHALPY)) call self%evaluate_enthalpy(point, with_tangents, ok)
        if (ok .and. missing(CLOSURE_CARRIED)) call self%evaluate_carried_heat(point, with_tangents, ok)
        if (.not. ok) return
        values = point%values
        slopes = point%slopes
    end subroutine evaluate_closure

    !> Whether a point holds the state of one slot at \((T,p_w)\).
    pure function holds_state(point, slot, temperature, pressure) result(holds)
        implicit none (type, external)
        type(type_closure_point), intent(in) :: point
        integer(int32), intent(in) :: slot
        real(real64), intent(in) :: temperature
        real(real64), intent(in) :: pressure
        logical :: holds

        holds = point%published
        if (holds) holds = point%slot == slot .and. point%temperature == temperature .and. point%pressure == pressure
    end function holds_state

    !> Publish the phase split of one slot at one state onto a point.
    !>
    !> Fails with `ok = .false.` for a slot outside the table and for a state
    !> outside the domain the freezing model is defined on. An iterate that
    !> leaves the domain is refused, never clamped onto its boundary: a clamped
    !> state would be reported as an answer for a state the solver never visited.
    subroutine publish_closure_state(self, point, slot, temperature, pressure, ok)
        implicit none (type, external)
        class(type_closure), intent(inout) :: self
        type(type_closure_point), intent(inout) :: point
        integer(int32), intent(in) :: slot
        real(real64), intent(in) :: temperature
        real(real64), intent(in) :: pressure
        logical, intent(inout) :: ok

        real(real64) :: suction, suction_dpressure, suction_dtemperature

        ok = .false.
        point%published = .false.
        if (.not. allocated(self%material_ids)) return
        if (slot < 1 .or. slot > size(self%material_ids)) return
        if (.not. state_is_admissible(temperature, pressure)) return
        self%publications = self%publications + 1_int64
        point%slot = slot
        point%temperature = temperature
        point%pressure = pressure
        point%has_value(:) = FROM_SPLIT
        point%has_slope(:) = FROM_SPLIT
        ! Full freezing physics: this path runs no homotopy continuation.
        call point%state%set(temperature=temperature, pressure=pressure, porosity=self%porosity(slot), &
                             continuation_lambda=1.0_real64)
        call self%hydraulic%update_water_phases(self%material_ids(slot), point%state)
        call point%state%get(effective_suction=suction, dSeff_dP=suction_dpressure, dSeff_dT=suction_dtemperature, &
                             water_content=point%values(CLOSURE_LIQUID), ice_content=point%values(CLOSURE_ICE), &
                             vapor_content=point%values(CLOSURE_VAPOR))
        point%values(CLOSURE_LIQUID_PRESSURE) = -suction
        point%slopes(tangent_pressure, CLOSURE_LIQUID_PRESSURE) = -suction_dpressure
        point%slopes(tangent_temperature, CLOSURE_LIQUID_PRESSURE) = -suction_dtemperature
        ok = ieee_is_finite(point%values(CLOSURE_LIQUID_PRESSURE))
        point%published = ok
    end subroutine publish_closure_state

    !> \(k_r\) of the published state, and its log tangents.
    !>
    !> `compute_diffusion_term` forms \(K/(\rho_w g)\); multiplying the same two
    !> quantities back recovers the model's own conductivity without restating it.
    subroutine evaluate_flow(self, point, with_tangents, ok)
        implicit none (type, external)
        class(type_closure), intent(inout) :: self
        type(type_closure_point), intent(inout) :: point
        logical, intent(in) :: with_tangents
        logical, intent(inout) :: ok

        real(real64) :: tensor(2, 2), density, value, tangent(2)

        tensor(:, :) = 0.0_real64
        tangent(:) = 0.0_real64
        if (with_tangents) then
            call self%hydraulic%compute_diffusion_term(self%material_ids(point%slot), point%state, tensor, tangent)
        else
            call self%hydraulic%compute_diffusion_term(self%material_ids(point%slot), point%state, tensor)
        end if
        call self%thermal%calc_density_water(point%state, density)
        value = tensor(1, 1)*density*gravity_acceleration
        ok = ieee_is_finite(value) .and. value > 0.0_real64
        if (.not. ok) return
        value = value/self%saturated_conductivity(point%slot)
        ok = ieee_is_finite(value + sum(tangent)) .and. value > 0.0_real64
        if (.not. ok) return
        point%values(CLOSURE_CONDUCTIVITY) = value
        point%has_value(CLOSURE_CONDUCTIVITY) = .true.
        if (.not. with_tangents) return
        point%slopes(:, CLOSURE_CONDUCTIVITY) = tangent
        point%has_slope(CLOSURE_CONDUCTIVITY) = .true.
    end subroutine evaluate_flow

    !> \(\lambda\) of the published state, the scalar of an isotropic tensor, and its tangents.
    !>
    !> Fails with `ok = .false.` for a tensor that is not finite, positive and isotropic.
    subroutine evaluate_heat(self, point, with_tangents, ok)
        implicit none (type, external)
        class(type_closure), intent(inout) :: self
        type(type_closure_point), intent(inout) :: point
        logical, intent(in) :: with_tangents
        logical, intent(inout) :: ok

        real(real64) :: tensor(2, 2), scale, tangent(2)

        if (.not. point%has_value(CLOSURE_THERMAL)) then
            ok = .false.
            tensor(:, :) = 0.0_real64
            call self%thermal%compute_diffusion_term(self%material_ids(point%slot), point%state, tensor)
            scale = max(abs(tensor(1, 1)), abs(tensor(2, 2)))
            if (.not. ieee_is_finite(scale)) return
            if (scale <= 0.0_real64) return
            if (abs(tensor(1, 1) - tensor(2, 2)) > ISOTROPY_TOLERANCE*scale) return
            if (max(abs(tensor(1, 2)), abs(tensor(2, 1))) > ISOTROPY_TOLERANCE*scale) return
            point%values(CLOSURE_THERMAL) = tensor(1, 1)
            point%has_value(CLOSURE_THERMAL) = .true.
        end if
        ok = .true.
        if (.not. with_tangents) return
        ! The tensor is isotropic, so its tangent is the scalar's.
        call self%thermal%compute_conductivity_tangent(self%material_ids(point%slot), point%state, tangent)
        ok = ieee_is_finite(sum(tangent))
        if (.not. ok) return
        point%slopes(:, CLOSURE_THERMAL) = tangent
        point%has_slope(CLOSURE_THERMAL) = .true.
    end subroutine evaluate_heat

    !> \(W\) of the published state, and its tangents.
    subroutine evaluate_water(self, point, with_tangents, ok)
        implicit none (type, external)
        class(type_closure), intent(inout) :: self
        type(type_closure_point), intent(inout) :: point
        logical, intent(in) :: with_tangents
        logical, intent(inout) :: ok

        real(real64) :: value, tangent(2)

        tangent(:) = 0.0_real64
        if (with_tangents) then
            call self%hydraulic%compute_total_storage(self%material_ids(point%slot), point%state, value, tangent)
        else
            call self%hydraulic%compute_total_storage(self%material_ids(point%slot), point%state, value)
        end if
        ok = ieee_is_finite(value + sum(tangent))
        if (.not. ok) return
        point%values(CLOSURE_WATER) = value
        point%has_value(CLOSURE_WATER) = .true.
        if (.not. with_tangents) return
        point%slopes(:, CLOSURE_WATER) = tangent
        point%has_slope(CLOSURE_WATER) = .true.
    end subroutine evaluate_water

    !> \(U\) of the published state, and its tangents.
    subroutine evaluate_enthalpy(self, point, with_tangents, ok)
        implicit none (type, external)
        class(type_closure), intent(inout) :: self
        type(type_closure_point), intent(inout) :: point
        logical, intent(in) :: with_tangents
        logical, intent(inout) :: ok

        real(real64) :: value, tangent(2)

        tangent(:) = 0.0_real64
        if (with_tangents) then
            call self%thermal%calc_enthalpy_density(self%material_ids(point%slot), point%state, value, tangent)
        else
            call self%thermal%calc_enthalpy_density(self%material_ids(point%slot), point%state, value)
        end if
        ok = ieee_is_finite(value + sum(tangent))
        if (.not. ok) return
        point%values(CLOSURE_ENTHALPY) = value
        point%has_value(CLOSURE_ENTHALPY) = .true.
        if (.not. with_tangents) return
        point%slopes(:, CLOSURE_ENTHALPY) = tangent
        point%has_slope(CLOSURE_ENTHALPY) = .true.
    end subroutine evaluate_enthalpy

    !> \(\rho_wc_w\) of the published state. The advection lags it, so it has no tangent.
    subroutine evaluate_carried_heat(self, point, with_tangents, ok)
        implicit none (type, external)
        class(type_closure), intent(inout) :: self
        type(type_closure_point), intent(inout) :: point
        logical, intent(in) :: with_tangents
        logical, intent(inout) :: ok

        real(real64) :: density, specific_heat

        if (.not. point%has_value(CLOSURE_CARRIED)) then
            call self%thermal%calc_density_water(point%state, density)
            call self%thermal%calc_specific_heat_water(point%state, specific_heat)
            point%values(CLOSURE_CARRIED) = density*specific_heat
        end if
        ok = ieee_is_finite(point%values(CLOSURE_CARRIED))
        point%has_value(CLOSURE_CARRIED) = ok
        point%has_slope(CLOSURE_CARRIED) = ok .and. with_tangents
    end subroutine evaluate_carried_heat

    !> The saturated hydraulic conductivity of one slot, m/s.
    pure function get_saturated_conductivity(self, slot) result(value)
        implicit none (type, external)
        class(type_closure), intent(in) :: self
        integer(int32), intent(in) :: slot
        real(real64) :: value

        value = self%saturated_conductivity(slot)
    end function get_saturated_conductivity

    !> How many materials the table holds; zero before `initialize`.
    pure function get_num_materials(self) result(count)
        implicit none (type, external)
        class(type_closure), intent(in) :: self
        integer(int32) :: count

        count = 0
        if (allocated(self%material_ids)) count = int(size(self%material_ids), int32)
    end function get_num_materials

    !> How much constitutive work the closure did since it was initialised.
    subroutine get_closure_work(self, evaluations, tangent_evaluations, publications)
        implicit none (type, external)
        class(type_closure), intent(in) :: self
        integer(int64), intent(inout) :: evaluations, tangent_evaluations, publications

        evaluations = self%evaluations
        tangent_evaluations = self%tangent_evaluations
        publications = self%publications
    end subroutine get_closure_work

    !> The index in the input's materials of the material whose id is `id`.
    !>
    !> A single material serves every region, as the governing models allow.
    !> Fails by `error stop` when several are defined and none matches.
    function material_index(input, id) result(index)
        implicit none (type, external)
        type(type_input), intent(in) :: input
        integer(int32), intent(in) :: id
        integer(int32) :: index

        do index = 1, input%get_num_materials()
            if (input%get_material_id(index) == id) return
        end do
        if (input%get_num_materials() == 1) then
            index = 1
            return
        end if
        error stop "No material of Basic.json carries the region identifier of a mesh cell"
    end function material_index

    !> Whether the freezing model is defined at \((T,p_w)\).
    !>
    !> It divides by the absolute temperature to form the relative humidity and
    !> exponentiates \(p_wM_w/(\rho_wRT)\); a nonfinite unknown, a temperature
    !> at or below absolute zero, or an exponent past the range of a real is
    !> outside it. Each comparison is reached only after the ones before it pass.
    pure logical function state_is_admissible(temperature, pressure)
        implicit none (type, external)
        real(real64), intent(in) :: temperature
        real(real64), intent(in) :: pressure

        real(real64) :: temperature_K, rh_exponent

        state_is_admissible = .false.
        if (.not. ieee_is_finite(temperature)) return
        if (.not. ieee_is_finite(pressure)) return
        temperature_K = temperature + celsius_to_kelvin
        if (.not. (temperature_K > tiny(1.0_real64))) return
        rh_exponent = (pressure*rh_molar_mass_water)/(rh_reference_water_density*rh_gas_constant*temperature_K)
        if (.not. ieee_is_finite(rh_exponent)) return
        state_is_admissible = abs(rh_exponent) <= 700.0_real64
    end function state_is_admissible

end module physics_governing_weak_form_closure
