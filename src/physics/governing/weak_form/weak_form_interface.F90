!> The coupled heat and water equations in weak form.
!>
!> Both are one conservation law,
!>
!> \[
!>   \dot s(u)+\nabla\cdot\mathbf q=f,\qquad
!>   \mathbf q=-a(u)\,\mathbf K\bigl(\nabla\varphi(u)-\mathbf b\bigr),
!> \]
!>
!> | law   | \(s\) | \(a\)       | \(\mathbf K\)                          | \(\varphi\)      | \(\mathbf b\)          |
!> | ----- | ----- | ----------- | -------------------------------------- | ---------------- | ---------------------- |
!> | heat  | \(U\) | \(\lambda\) | \(\mathbf I\)                          | \(T\)            | \(\mathbf 0\)          |
!> | water | \(W\) | \(k_r\)     | \(\mathbf\Lambda_{\mathrm{sat}}\)      | \(p_l(T,p_w)\)   | \(\rho_l\mathbf g\)    |
!>
!> and a law is discretised by what its unknowns are: the potential \(u\) alone
!> (`lagrange`), with the flux \(\mathbf q\) in \(H(\mathrm{div})\) (`mixed`), or with
!> the flux and the gradient \(\mathbf g=\nabla\varphi-\mathbf b\) (`expanded_mixed`):
!>
!> \[
!>   \text{lagrange:}\quad (\dot s-f,w)+\bigl(a\mathbf K(\nabla\varphi-\mathbf b),\nabla w\bigr)=0,
!> \]
!> \[
!>   \text{otherwise:}\quad (\dot s+\nabla\cdot\mathbf q-f,w)=0,\qquad
!>   (\mathbf r-\mathbf b,\mathbf v)-(\varphi,\nabla\cdot\mathbf v)
!>   +\langle\varphi_D,\mathbf v\cdot\mathbf n\rangle=0,
!> \]
!>
!> with \(\mathbf r=(a\mathbf K)^{-1}\mathbf q\) of the mixed pair, and
!> \(\mathbf r=-\mathbf g\), \((\mathbf q+a\mathbf K\mathbf g,\boldsymbol\mu)=0\) of the
!> expanded triple, which never divides by \(a\). The heat the liquid carries,
!> \((\rho_wc_w\,\mathbf q_l\cdot\nabla T,w)\), is added to the heat law.
!>
!> Every constitutive value comes from the closure, which is the repository's
!> own governing models. Cryosuction enters once, as \(p_l=-\psi_{\mathrm{eff}}(T,p_w)\)
!> in the water law, and nothing adds a second temperature-driven water flux.
!>
!> ## Ownership
!>
!> The closure, the history of every quadrature point and the boundary terms are
!> components of one `type_weak_form`. The assembly hands that object to the
!> integrands, so nothing here is module state: two solvers hold two weak forms.
!> Meshes and solvers are not known here: what the integrands need of a mesh
!> arrives as arguments.
module physics_governing_weak_form
    use, intrinsic :: iso_fortran_env, only: int32, int64, real64
    use, intrinsic :: iso_c_binding, only: c_int, c_ptr
    use :: module_core, only: type_config_bc
    use :: core_interop_petscfe_volume, only: abst_point_physics, type_face_assembler
    use :: module_input, only: type_input
    use :: constitutive_constants, only: tangent_pressure, tangent_temperature
    use :: module_boundary, only: BC_DATA_SIZE
    use :: governing_atmosphere, only: type_assimilation_controller
    use :: physics_governing_weak_form_boundary, only: BOUNDARY_LABEL_LENGTH, SLOT_INFLOW, SLOT_POTENTIAL, SLOT_SEEPAGE, &
            type_boundary_terms
    use :: physics_governing_weak_form_closure, only: CLOSURE_CARRIED, CLOSURE_CONDUCTIVITY, CLOSURE_ENTHALPY, CLOSURE_ICE, &
            CLOSURE_LIQUID, CLOSURE_LIQUID_PRESSURE, CLOSURE_THERMAL, CLOSURE_VAPOR, CLOSURE_WATER, NUM_CLOSURE_SLOPES, &
            NUM_CLOSURE_VALUES, type_closure, type_closure_fault, type_closure_point
    use :: physics_governing_weak_form_history, only: type_storage_history
    use :: physics_governing_weak_form_nodal, only: MAX_NODES, type_nodal_flux
    use :: physics_governing_weak_form_plane, only: PLANE_DIMENSION
    implicit none (type, external)
    private

    public :: type_weak_form

    ! Auxiliary fields, in the order they are numbered from one.
    integer(int32), parameter, public :: AUX_INVERSE_MOBILITY = 1 !< Saturated inverse mobility, row major, P0.
    integer(int32), parameter, public :: AUX_MATERIAL = 2         !< Slot in the closure's material table, P0.
    integer(int32), parameter, public :: AUX_SOURCE = 3           !< Water source, 1/s, P0.
    integer(int32), parameter, public :: AUX_TEMPERATURE_OLD = 4  !< Accepted temperature, in units of the unknown.
    integer(int32), parameter, public :: AUX_PRESSURE_OLD = 5     !< Accepted pore pressure, in units of the unknown.
    integer(int32), parameter, public :: AUX_TEMPERATURE_OLDER = 6 !< Temperature before the accepted one.
    integer(int32), parameter, public :: AUX_PRESSURE_OLDER = 7    !< Pore pressure before the accepted one.

    ! The same fields as components of the interpolated auxiliary vector `a`.
    integer(int32), parameter :: A_INVERSE_MOBILITY = 1
    integer(int32), parameter :: A_MATERIAL = A_INVERSE_MOBILITY + PLANE_DIMENSION*PLANE_DIMENSION
    integer(int32), parameter :: A_SOURCE = A_MATERIAL + 1
    integer(int32), parameter :: A_TEMPERATURE_OLD = A_SOURCE + 1
    integer(int32), parameter :: A_PRESSURE_OLD = A_TEMPERATURE_OLD + 1
    integer(int32), parameter :: A_TEMPERATURE_OLDER = A_PRESSURE_OLD + 1
    integer(int32), parameter :: A_PRESSURE_OLDER = A_TEMPERATURE_OLDER + 1

    !> How many fields the laws may hold: a potential, a flux and a gradient each.
    integer(int32), parameter :: MAX_LAW_FIELDS = 6

    !> No value beyond what the phase split gives.
    logical, parameter :: NO_PARTS(NUM_CLOSURE_VALUES) = .false.

    !> How one law is discretised: which components of a point are its unknowns, and their units.
    !>
    !> Laws are numbered as the closure numbers the unknowns they conserve:
    !> `tangent_pressure` is the water's and `tangent_temperature` the heat's.
    type :: type_law_form
        private
        !> First component of the state vector of the potential, the flux and the
        !> gradient, from 1; zero for an unknown the law is not discretised with.
        integer(int32) :: potential = 0
        integer(int32) :: flux = 0
        integer(int32) :: gradient = 0
        !> What the law stores and conducts with, by `CLOSURE_*`.
        integer(int32) :: storage = 0
        integer(int32) :: coefficient = 0
        !> Physical values of the unknowns per unit of them.
        real(real64) :: potential_scale = 1.0_real64
        real(real64) :: flux_scale = 1.0_real64
        real(real64) :: gradient_scale = 1.0_real64
        !> What the conservation row is multiplied by.
        real(real64) :: row_scale = 1.0_real64
        !> Whether what conducts is assembled at the nodes and not at the points.
        logical :: nodal = .false.
    end type type_law_form

    !> The state of one quadrature point, as the volume integrands read it.
    type :: type_point_state
        private
        !> Ordinals of the cell among the local cells and of the point in it.
        integer(int32) :: cell = 0
        integer(int32) :: point = 0
        !> Slot in the closure's material table.
        integer(int32) :: slot = 0
        !> Temperature, C, and total-water-equivalent pore pressure, Pa.
        real(real64) :: temperature = 0.0_real64
        real(real64) :: pressure = 0.0_real64
        !> \(\nabla p_w\), Pa/m, and \(\nabla T\), K/m, as the form of their law gives them.
        real(real64) :: gradients(PLANE_DIMENSION, 2) = 0.0_real64
        !> The fluxes that are unknowns, m/s and W/m2, and their divergences.
        real(real64) :: fluxes(PLANE_DIMENSION, 2) = 0.0_real64
        real(real64) :: divergences(2) = 0.0_real64
        !> The \(\nabla\varphi-\mathbf b\) that are unknowns, Pa/m and K/m.
        real(real64) :: drivers(PLANE_DIMENSION, 2) = 0.0_real64
        !> Saturated inverse mobility, row major, and the water source, 1/s.
        real(real64) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION) = 0.0_real64
        real(real64) :: source = 0.0_real64
        !> \((T,p_w)\) of the accepted states the BDF rate differences.
        real(real64) :: accepted(2) = 0.0_real64
        real(real64) :: older(2) = 0.0_real64
        !> Whether the equations carry a storage rate, the step, s, and the BDF
        !> weight of the current storage.
        logical :: transient = .false.
        real(real64) :: dt = 0.0_real64
        real(real64) :: lead = 0.0_real64
        !> The closure at the point, and its slopes when a Jacobian asks for them.
        real(real64) :: values(NUM_CLOSURE_VALUES) = 0.0_real64
        real(real64) :: slopes(2, NUM_CLOSURE_SLOPES) = 0.0_real64
        !> \(\sum_v\partial_w\partial_vp_l\,\nabla v\) for \(w=p_w,T\), where a Jacobian needs it.
        real(real64) :: curvatures(PLANE_DIMENSION, 2) = 0.0_real64
    end type type_point_state

    !> What one law conducts with at one point, from the closure. Slopes are in \((p_w,T)\).
    type :: type_point_law
        private
        !> \(\varphi\) and its slopes.
        real(real64) :: potential = 0.0_real64
        real(real64) :: potential_slopes(2) = 0.0_real64
        !> \(a\) and the slopes of \(\ln a\).
        real(real64) :: coefficient = 0.0_real64
        real(real64) :: coefficient_slopes(2) = 0.0_real64
        !> \(\mathbf K\) or, for the mixed pair alone, \(\mathbf K^{-1}\).
        real(real64) :: tensor(PLANE_DIMENSION, PLANE_DIMENSION) = 0.0_real64
        !> \(\mathbf b\).
        real(real64) :: body(PLANE_DIMENSION) = 0.0_real64
        !> \(\nabla\varphi-\mathbf b\): the unknown, or by the chain rule on the potentials.
        real(real64) :: driver(PLANE_DIMENSION) = 0.0_real64
    end type type_point_law

    !> How the gradient of one potential depends on the components of a point.
    type :: type_gradient_slopes
        private
        !> First component it is read from, and whether from its gradient or its values.
        integer(int32) :: component = 0
        logical :: by_gradient = .false.
        !> Its slope in what it is read from.
        real(real64) :: weight = 0.0_real64
        !> Its slopes in the unknowns \((p_w,T)\), in their units.
        real(real64) :: values(PLANE_DIMENSION, 2) = 0.0_real64
    end type type_gradient_slopes

    !> The liquid flux at one point and its slopes.
    type :: type_advection_point
        private
        !> \(C_l\), J/(m3 K).
        real(real64) :: capacity = 0.0_real64
        !> \(\mathbf q_l\), m/s.
        real(real64) :: flux(PLANE_DIMENSION) = 0.0_real64
        !> \(\partial q_i/\partial(\nabla p_w)_d\) and \(\partial q_i/\partial(\nabla T)_d\), at (i, d, 1:2).
        real(real64) :: slopes(PLANE_DIMENSION, PLANE_DIMENSION, 2) = 0.0_real64
        !> \(\partial\mathbf q_l/\partial p_w\) and \(\partial\mathbf q_l/\partial T\) at fixed gradients.
        real(real64) :: state_slopes(PLANE_DIMENSION, 2) = 0.0_real64
    end type type_advection_point

    !> The weak form of the heat and water equations, with everything it evaluates.
    !>
    !> Volume integrands for `type_volume_assembler`, boundary integrands for
    !> `type_face_assembler`, the values the essential conditions hold, and the
    !> nodal Darcy term of a `nodal` water field.
    type, extends(abst_point_physics) :: type_weak_form
        private
        ! Held as `class`: passing a `type` component to a type-bound procedure
        ! makes ifx rebuild the descriptor of every type nested in it, each time.
        class(type_closure), allocatable :: closure
        class(type_boundary_terms), allocatable :: boundary
        !> The Darcy term of a nodal water field; allocated only for one.
        class(type_nodal_flux), allocatable :: nodal
        type(type_storage_history) :: history
        type(type_closure_fault) :: fault
        ! ---- Layout ----
        !> The forms of the water law and of the heat law, by tangent index.
        type(type_law_form) :: forms(2)
        !> The first component of each zero-based field number; zero for none.
        integer(int32) :: field_offset(0:MAX_LAW_FIELDS - 1) = 0
        !> Whether heat is carried by the liquid.
        logical :: heat_advection = .false.
        !> The values a quadrature point reads, and those its storage history reads.
        logical :: point_parts(NUM_CLOSURE_VALUES) = .false.
        logical :: history_parts(NUM_CLOSURE_VALUES) = .false.
        ! ---- Constants ----
        real(real64) :: density = 1000.0_real64        !< Reference liquid density, kg/m3.
        real(real64) :: gravity(PLANE_DIMENSION) = 0.0_real64 !< Gravity in the intrinsic plane, m/s2.
        real(real64) :: fixed_temperature = 0.0_real64  !< Temperature of a run without a heat equation, C.
        real(real64) :: fixed_pressure = 0.0_real64     !< Pore pressure of a run without a water equation, Pa.
        ! ---- Points ----
        !> The closure at every quadrature point, at (q, cell).
        type(type_closure_point), allocatable :: points(:, :)
        !> The closure at a point no field owns: output, a boundary, an offset state.
        type(type_closure_point), allocatable :: free_point
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_weak_form
        procedure, public, pass(self) :: destroy => destroy_weak_form
        procedure, public, pass(self) :: allocate_points
        procedure, public, pass(self) :: install_boundary_conditions
        procedure, public, pass(self) :: install_nodal_flux
        ! ---- Mutator ----
        procedure, public, pass(self) :: set_layout
        procedure, public, pass(self) :: set_scales
        procedure, public, pass(self) :: set_step
        procedure, public, pass(self) :: set_time
        procedure, public, pass(self) :: add_boundary_slot
        procedure, public, pass(self) :: shift_storage_history
        procedure, public, pass(self) :: clear_fault
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: compute_point_residual
        procedure, public, pass(self) :: compute_point_jacobian
        procedure, public, pass(self) :: compute_face_residual
        procedure, public, pass(self) :: compute_face_jacobian
        procedure, public, pass(self) :: compute_boundary_residual
        procedure, public, pass(self) :: compute_boundary_jacobian
        procedure, public, pass(self) :: compute_essential_potential
        procedure, public, pass(self) :: compute_essential_flux
        procedure, public, pass(self) :: add_cell_residual
        procedure, public, pass(self) :: add_cell_jacobian
        procedure, public, pass(self) :: integrate_nodal_cell
        procedure, public, pass(self) :: compute_darcy_flux
        procedure, public, pass(self) :: compute_nodal_cell_flux
        procedure, public, pass(self) :: compute_inverse_mobility
        procedure, public, pass(self) :: describe_state
        procedure, public, pass(self) :: read_boundary_data
        procedure, public, pass(self) :: assimilate
        procedure, private, pass(self), non_overridable :: read_point
        procedure, private, pass(self), non_overridable :: evaluate_point
        procedure, private, pass(self), non_overridable :: compute_point_law
        procedure, private, pass(self), non_overridable :: compute_point_law_residual
        procedure, private, pass(self), non_overridable :: compute_point_law_jacobian
        procedure, private, pass(self), non_overridable :: compute_point_gradient_slopes
        procedure, private, pass(self), non_overridable :: compute_point_curvatures
        procedure, private, pass(self), non_overridable :: add_advection_residual
        procedure, private, pass(self), non_overridable :: add_advection_jacobian
        ! ---- Inquiry ----
        procedure, public, pass(self) :: has_fault
        ! ---- Getter ----
        procedure, public, pass(self) :: get_fault
        procedure, public, pass(self) :: get_work
        procedure, public, pass(self) :: get_saturated_conductivity => get_weak_form_conductivity
    end type type_weak_form

    interface
        ! ---- weak_form_point: lifecycle, setters and the volume integrands ----

        !> Build the closure of every material, in slot order. Fails by `error stop`
        !> as `type_closure%initialize` does.
        module subroutine initialize_weak_form(self, input, ids, porosities)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            !> The project input the governing models are built from.
            type(type_input), intent(in) :: input
            !> The "Cell Sets" value of each material, in slot order.
            integer(int32), intent(in) :: ids(:)
            !> The porosity of each material, in slot order.
            real(real64), intent(in) :: porosities(:)
        end subroutine initialize_weak_form

        !> Release the closure, the history and every boundary condition. Costs \(O(1)\) per slot.
        module subroutine destroy_weak_form(self)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
        end subroutine destroy_weak_form

        !> Size the per-point closure and storage history to the assembly. \(O(N_q N_K)\) memory.
        module subroutine allocate_points(self, num_points, num_cells)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            !> Quadrature points per cell.
            integer(int32), intent(in) :: num_points
            !> Local cells.
            integer(int32), intent(in) :: num_cells
        end subroutine allocate_points

        !> Name the fields of the state, as zero-based field numbers, -1 when absent.
        !>
        !> The fields are numbered as the DS numbers them; a potential carries one
        !> component and a flux or a gradient `PLANE_DIMENSION`.
        module subroutine set_layout(self, heat_fields, water_fields, heat_advection, nodal)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            !> The potential, the flux and the gradient of each law.
            integer(int32), intent(in) :: heat_fields(3)
            integer(int32), intent(in) :: water_fields(3)
            !> Whether heat is carried by the liquid.
            logical, intent(in) :: heat_advection
            !> Whether a Lagrange pressure's Darcy term is the nodal one.
            logical, intent(in) :: nodal
        end subroutine set_layout

        !> Set the units of the unknowns and rows and the run's physical constants.
        !>
        !> A potential is measured in its scale, its flux in the flux scale of its law
        !> and its gradient in the potential scale per length; the conservation row is
        !> multiplied by the length per flux scale.
        module subroutine set_scales(self, flux_scale, pressure_scale, heat_flux_scale, temperature_scale, length_scale, &
                                     density, gravity, fixed_temperature, fixed_pressure)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            !> Of the water, m/s and Pa.
            real(real64), intent(in) :: flux_scale, pressure_scale
            !> Of the heat, W/m2 and K.
            real(real64), intent(in) :: heat_flux_scale, temperature_scale
            !> m.
            real(real64), intent(in) :: length_scale
            real(real64), intent(in) :: density
            real(real64), intent(in) :: gravity(PLANE_DIMENSION)
            real(real64), intent(in) :: fixed_temperature, fixed_pressure
        end subroutine set_scales

        !> Set the step the next solve takes and its BDF weights.
        module subroutine set_step(self, dt, bdf)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            !> Time step, s.
            real(real64), intent(in) :: dt
            !> Weights of the current, accepted and older storage.
            real(real64), intent(in) :: bdf(3)
        end subroutine set_step

        !> Make the accepted stored water and enthalpy the older ones.
        !>
        !> Call when the accepted auxiliary fields become the older ones; the new
        !> accepted storage is read when a step first needs it. Costs \(O(N_q N_K)\).
        module subroutine shift_storage_history(self)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
        end subroutine shift_storage_history

        !> Forget any closure fault a previous trial recorded.
        module subroutine clear_fault(self)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
        end subroutine clear_fault

        !> Whether an integrand could not evaluate the closure since the last clear.
        module function has_fault(self) result(recorded)
            implicit none (type, external)
            class(type_weak_form), intent(in) :: self
            logical :: recorded
        end function has_fault

        !> What the recorded fault was; slot zero when none was recorded.
        module subroutine get_fault(self, slot, temperature, pressure)
            implicit none (type, external)
            class(type_weak_form), intent(in) :: self
            integer(int32), intent(inout) :: slot
            real(real64), intent(inout) :: temperature, pressure
        end subroutine get_fault

        !> How much constitutive work the run did, on this rank.
        module subroutine get_work(self, evaluations, tangent_evaluations, publications)
            implicit none (type, external)
            class(type_weak_form), intent(in) :: self
            !> Evaluations asked for a value, and for a value and its tangents.
            integer(int64), intent(inout) :: evaluations, tangent_evaluations
            !> Phase splits solved.
            integer(int64), intent(inout) :: publications
        end subroutine get_work

        !> The saturated hydraulic conductivity of one slot, m/s.
        module function get_weak_form_conductivity(self, slot) result(value)
            implicit none (type, external)
            class(type_weak_form), intent(in) :: self
            integer(int32), intent(in) :: slot
            real(real64) :: value
        end function get_weak_form_conductivity

        !> \(\Lambda^{-1}=\rho g\,K^{-1}\) of one slot, row major: what `AUX_INVERSE_MOBILITY` holds.
        !>
        !> A run without gravity still needs the mobility's units, so \(g\) is the
        !> standard one. Fails with `ok = .false.` on an impermeable material or a
        !> nonpositive density.
        module subroutine compute_inverse_mobility(self, slot, inverse_mobility, ok)
            implicit none (type, external)
            class(type_weak_form), intent(in) :: self
            integer(int32), intent(in) :: slot
            real(real64), intent(inout) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION)
            logical, intent(inout) :: ok
        end subroutine compute_inverse_mobility

        !> What the closure gives at one state, for output.
        !>
        !> `values` is \(\theta_w\), \(\theta_i\), \(\theta_v\), \(\lambda\),
        !> \(\partial U/\partial T\) and \(k_r K_s\). Fails with `ok = .false.`.
        module subroutine describe_state(self, slot, temperature, pressure, values, ok)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            integer(int32), intent(in) :: slot
            real(real64), intent(in) :: temperature, pressure
            real(real64), intent(inout) :: values(6)
            logical, intent(inout) :: ok
        end subroutine describe_state

        !> The residual integrands of every field at one quadrature point.
        module subroutine compute_point_residual(self, cell, point, x, u, u_x, a, f0, f1, ok)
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
        end subroutine compute_point_residual

        !> The Jacobian integrands of every pair of fields at one quadrature point.
        module subroutine compute_point_jacobian(self, cell, point, x, u, u_x, a, g0, g1, g2, g3, ok)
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
        end subroutine compute_point_jacobian

        !> Read the state, its gradients and the auxiliary fields of one point.
        module subroutine read_point(self, cell, point, u, u_x, a, state)
            implicit none (type, external)
            class(type_weak_form), intent(in) :: self
            integer(int32), intent(in) :: cell
            integer(int32), intent(in) :: point
            real(real64), intent(in) :: u(:)
            real(real64), intent(in) :: u_x(:, :)
            real(real64), intent(in) :: a(:)
            type(type_point_state), intent(inout) :: state
        end subroutine read_point

        !> Evaluate the closure at a point, with its slopes when asked; records a fault.
        module subroutine evaluate_point(self, state, with_tangents, ok)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            type(type_point_state), intent(inout) :: state
            logical, intent(in) :: with_tangents
            logical, intent(inout) :: ok
        end subroutine evaluate_point

        ! ---- weak_form_law: one conservation law ----

        !> What one law conducts with at one point; its slopes are meaningless unless
        !> the state was evaluated with tangents.
        module subroutine compute_point_law(self, law, state, values)
            implicit none (type, external)
            class(type_weak_form), intent(in) :: self
            !> `tangent_pressure` or `tangent_temperature`.
            integer(int32), intent(in) :: law
            type(type_point_state), intent(in) :: state
            type(type_point_law), intent(inout) :: values
        end subroutine compute_point_law

        !> Add the rows of one law at one point.
        module subroutine compute_point_law_residual(self, law, state, f0, f1)
            implicit none (type, external)
            class(type_weak_form), intent(in) :: self
            !> `tangent_pressure` or `tangent_temperature`.
            integer(int32), intent(in) :: law
            type(type_point_state), intent(in) :: state
            real(real64), intent(inout) :: f0(:)
            real(real64), intent(inout) :: f1(:, :)
        end subroutine compute_point_law_residual

        !> Add the Jacobian of `compute_point_law_residual`.
        module subroutine compute_point_law_jacobian(self, law, state, g0, g1, g2, g3)
            implicit none (type, external)
            class(type_weak_form), intent(in) :: self
            !> `tangent_pressure` or `tangent_temperature`.
            integer(int32), intent(in) :: law
            type(type_point_state), intent(in) :: state
            real(real64), intent(inout) :: g0(:, :)
            real(real64), intent(inout) :: g1(:, :, :)
            real(real64), intent(inout) :: g2(:, :, :)
            real(real64), intent(inout) :: g3(:, :, :, :)
        end subroutine compute_point_law_jacobian

        !> Make the curvatures of \(p_l\) known at one point, where the water law has no flux
        !> and is not nodal; zero for an unknown at an offset of which the closure refuses the state.
        module subroutine compute_point_curvatures(self, state)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            type(type_point_state), intent(inout) :: state
        end subroutine compute_point_curvatures

        !> How \(\nabla T\) or \(\nabla p_w\) of one point depends on its components.
        module subroutine compute_point_gradient_slopes(self, law, state, slopes)
            implicit none (type, external)
            class(type_weak_form), intent(in) :: self
            !> `tangent_pressure` or `tangent_temperature`.
            integer(int32), intent(in) :: law
            type(type_point_state), intent(in) :: state
            type(type_gradient_slopes), intent(inout) :: slopes
        end subroutine compute_point_gradient_slopes

        !> Darcy's law from the pressure gradient at one state, m/s, for output.
        module subroutine compute_darcy_flux(self, slot, temperature, pressure, temperature_gradient, &
                                             pressure_gradient, inverse_mobility, flux, ok)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            integer(int32), intent(in) :: slot
            real(real64), intent(in) :: temperature, pressure
            !> \(\nabla T\), K/m, and \(\nabla p_w\), Pa/m.
            real(real64), intent(in) :: temperature_gradient(PLANE_DIMENSION)
            real(real64), intent(in) :: pressure_gradient(PLANE_DIMENSION)
            !> Saturated inverse mobility, row major.
            real(real64), intent(in) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION)
            real(real64), intent(inout) :: flux(PLANE_DIMENSION)
            logical, intent(inout) :: ok
        end subroutine compute_darcy_flux

        ! ---- weak_form_advection: heat carried by the liquid ----

        !> \(C_l\,\mathbf q_l\cdot\nabla T/R_T\) added to the heat row at one point.
        module subroutine add_advection_residual(self, state, f0)
            implicit none (type, external)
            class(type_weak_form), intent(in) :: self
            type(type_point_state), intent(in) :: state
            real(real64), intent(inout) :: f0(:)
        end subroutine add_advection_residual

        !> The Jacobian of `add_advection_residual`.
        module subroutine add_advection_jacobian(self, state, g0, g1)
            implicit none (type, external)
            class(type_weak_form), intent(in) :: self
            type(type_point_state), intent(in) :: state
            real(real64), intent(inout) :: g0(:, :)
            real(real64), intent(inout) :: g1(:, :, :)
        end subroutine add_advection_jacobian

        ! ---- weak_form_face: boundary conditions ----

        !> Build the strategy of every condition of one equation.
        module subroutine install_boundary_conditions(self, physics_id, configs)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            integer(int32), intent(in) :: physics_id
            type(type_config_bc), intent(in) :: configs(:)
        end subroutine install_boundary_conditions

        !> Register one condition and return its slot. Fails by `error stop` once
        !> `MAX_BOUNDARY_SLOTS` slots are taken, and on a field the layout lacks.
        module function add_boundary_slot(self, kind, physics_id, condition, field, unknown_scale, row_scale, label, &
                                          label_value) result(slot)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            !> `SLOT_*`.
            integer(int32), intent(in) :: kind
            integer(int32), intent(in) :: physics_id
            integer(int32), intent(in) :: condition
            !> Zero-based field number the condition reads its unknown from.
            integer(int32), intent(in) :: field
            real(real64), intent(in) :: unknown_scale
            real(real64), intent(in) :: row_scale
            !> The label and value of the condition's faces.
            character(len=*), intent(in) :: label
            integer(int32), intent(in) :: label_value
            integer(int32) :: slot
        end function add_boundary_slot

        !> Set the time every condition is evaluated at, s.
        module subroutine set_time(self, time)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            real(real64), intent(in) :: time
        end subroutine set_time

        !> The provider data of slot `slot` at the time being solved for.
        module subroutine read_boundary_data(self, slot, values)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            integer(int32), intent(in) :: slot
            real(real64), intent(inout) :: values(BC_DATA_SIZE)
        end subroutine read_boundary_data

        !> Run one assimilation cycle on the thermal and hydraulic conditions.
        module subroutine assimilate(self, controller, time, day)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            type(type_assimilation_controller), intent(inout) :: controller
            !> Time, s, and fractional day of the cycle.
            real(real64), intent(in) :: time, day
        end subroutine assimilate

        !> The prescribed potential of an essential slot, in the unit of its unknown.
        module subroutine compute_essential_potential(self, slot, value)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            integer(int32), intent(in) :: slot
            real(real64), intent(inout) :: value
        end subroutine compute_essential_potential

        !> The prescribed outward normal flux of an essential slot, in the unit of its unknown.
        module subroutine compute_essential_flux(self, slot, flux)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            integer(int32), intent(in) :: slot
            real(real64), intent(inout) :: flux
        end subroutine compute_essential_flux

        !> The boundary residual integrand of slot `boundary` at one face point.
        module subroutine compute_face_residual(self, boundary, x, normal, u, u_x, a, f0, ok)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            integer(int32), intent(in) :: boundary
            real(real64), intent(in) :: x(:)
            real(real64), intent(in) :: normal(:)
            real(real64), intent(in) :: u(:)
            real(real64), intent(in) :: u_x(:, :)
            real(real64), intent(in) :: a(:)
            real(real64), intent(inout) :: f0(:)
            logical, intent(inout) :: ok
        end subroutine compute_face_residual

        !> The boundary Jacobian integrand of slot `boundary` at one face point.
        module subroutine compute_face_jacobian(self, boundary, x, normal, u, u_x, a, g0, ok)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            integer(int32), intent(in) :: boundary
            real(real64), intent(in) :: x(:)
            real(real64), intent(in) :: normal(:)
            real(real64), intent(in) :: u(:)
            real(real64), intent(in) :: u_x(:, :)
            real(real64), intent(in) :: a(:)
            real(real64), intent(inout) :: g0(:, :)
            logical, intent(inout) :: ok
        end subroutine compute_face_jacobian

        !> Add the boundary residual of every natural slot to a local vector.
        module subroutine compute_boundary_residual(self, faces, local_x, local_f, ok, ierr, local_a)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            type(type_face_assembler), intent(inout) :: faces
            type(c_ptr), intent(in) :: local_x, local_f
            logical, intent(inout) :: ok
            integer(c_int), intent(inout) :: ierr
            type(c_ptr), intent(in) :: local_a
        end subroutine compute_boundary_residual

        !> Add the boundary Jacobian of every natural slot to a matrix, unassembled.
        module subroutine compute_boundary_jacobian(self, faces, local_x, matrix, ok, ierr, local_a)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            type(type_face_assembler), intent(inout) :: faces
            type(c_ptr), intent(in) :: local_x, matrix
            logical, intent(inout) :: ok
            integer(c_int), intent(inout) :: ierr
            type(c_ptr), intent(in) :: local_a
        end subroutine compute_boundary_jacobian

        ! ---- weak_form_nodal: the nodal Darcy term ----

        !> Size the nodal Darcy term to the mesh. \(O(N_K n_K^2)\) memory.
        module subroutine install_nodal_flux(self, num_cells, num_nodes)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            !> Local cells.
            integer(int32), intent(in) :: num_cells
            !> How many (material slot, vertex) pairs the local cells hold.
            integer(int32), intent(in) :: num_nodes
        end subroutine install_nodal_flux

        !> Integrate \(K_{ji}\) and \(b_j\) of one cell from its geometry.
        module subroutine integrate_nodal_cell(self, cell, slot, nodes, inverse_mobility, measures, gradients)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            !> Ordinal of the cell among the local ones, from 1.
            integer(int32), intent(in) :: cell
            !> Its material slot, and its nodes as (material slot, vertex) ordinals.
            integer(int32), intent(in) :: slot
            integer(int32), intent(in) :: nodes(:)
            !> Saturated inverse mobility, row major.
            real(real64), intent(in) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION)
            !> \(w_q|\det J|\) of each quadrature point, and \(\partial\phi_i/\partial x_d\) at (d, i, q).
            real(real64), intent(in) :: measures(:)
            real(real64), intent(in) :: gradients(:, :, :)
        end subroutine integrate_nodal_cell

        !> Add the nodal Darcy rows of one cell to its element vector.
        module subroutine add_cell_residual(self, cell, coefficients, element, ok)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            integer(int32), intent(in) :: cell
            real(real64), intent(in) :: coefficients(:)
            real(real64), intent(inout) :: element(:)
            logical, intent(inout) :: ok
        end subroutine add_cell_residual

        !> Add the exact derivative of the nodal Darcy rows to a cell's element matrix.
        module subroutine add_cell_jacobian(self, cell, coefficients, element, ok)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            integer(int32), intent(in) :: cell
            real(real64), intent(in) :: coefficients(:)
            real(real64), intent(inout) :: element(:)
            logical, intent(inout) :: ok
        end subroutine add_cell_jacobian

        !> The cell-average liquid flux of the nodal form, m/s.
        module subroutine compute_nodal_cell_flux(self, cell, coefficients, inverse_mobility, measures, gradients, flux, ok)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            !> Ordinal of the cell among the local ones, from 1.
            integer(int32), intent(in) :: cell
            !> The temperature's nodes, then the pressure's, in units of the unknowns.
            real(real64), intent(in) :: coefficients(:)
            !> Saturated inverse mobility, row major.
            real(real64), intent(in) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION)
            !> \(w_q|\det J|\) of each quadrature point, and \(\partial\phi_i/\partial x_d\) at (d, i, q).
            real(real64), intent(in) :: measures(:)
            real(real64), intent(in) :: gradients(:, :, :)
            real(real64), intent(inout) :: flux(PLANE_DIMENSION)
            logical, intent(inout) :: ok
        end subroutine compute_nodal_cell_flux
    end interface

contains

    !> \(\mathbf\Lambda\) from a row-major \(\mathbf\Lambda^{-1}\).
    pure function mobility_of(inverse_mobility) result(mobility)
        implicit none (type, external)
        real(real64), intent(in) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION)
        real(real64) :: mobility(PLANE_DIMENSION, PLANE_DIMENSION)

        real(real64) :: determinant

        determinant = inverse_mobility(1)*inverse_mobility(4) - inverse_mobility(2)*inverse_mobility(3)
        mobility(1, 1) = inverse_mobility(4)/determinant
        mobility(1, 2) = -inverse_mobility(2)/determinant
        mobility(2, 1) = -inverse_mobility(3)/determinant
        mobility(2, 2) = inverse_mobility(1)/determinant
    end function mobility_of

    !> \(\mathbf A\mathbf v\).
    pure function apply_tensor(tensor, vector) result(product)
        implicit none (type, external)
        real(real64), intent(in) :: tensor(PLANE_DIMENSION, PLANE_DIMENSION)
        real(real64), intent(in) :: vector(PLANE_DIMENSION)
        real(real64) :: product(PLANE_DIMENSION)

        integer(int32) :: d

        product = 0.0_real64
        do d = 1, PLANE_DIMENSION
            product = product + tensor(:, d)*vector(d)
        end do
    end function apply_tensor

end module physics_governing_weak_form
