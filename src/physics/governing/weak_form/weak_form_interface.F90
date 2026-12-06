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
!> Where cells share no unknowns on a face, the two of them are held together by
!> what the form lets cross it, \(\langle\hat q,[w]\rangle\): see `weak_form_jump`.
!> A potential may also be the sum of a continuous part and a number per cell
!> (`enriched_galerkin`). The sum is taken before an integrand is asked for and its
!> rows are copied afterwards, so the forms see one potential.
!>
!> Every constitutive value comes from the closure, which is the repository's
!> own governing models. Cryosuction enters once, as \(p_l=-\psi_{\mathrm{eff}}(T,p_w)\)
!> in the water law, and nothing adds a second temperature-driven water flux.
!>
!> ## Ownership
!>
!> A `type_weak_form` owns three parts: the layout of the laws, the closure
!> evaluator, which holds the closure, the history of every quadrature point and
!> the first fault, and the boundary terms. Each request goes to the part that owns
!> what it needs; the integrands hold nothing, and read a point through the layout
!> and evaluate it through the evaluator. Nothing here is module state: two solvers
!> hold two weak forms. Meshes and solvers are not known here: what the integrands
!> need of a mesh arrives as arguments.
module physics_governing_weak_form
    use, intrinsic :: iso_fortran_env, only: int32, int64, real64
    use, intrinsic :: iso_c_binding, only: c_int, c_ptr
    use :: module_core, only: type_config_bc
    use :: core_interop_petscfe_volume, only: abst_point_physics, type_face_assembler, type_interior_assembler
    use :: module_input, only: type_input
    use :: governing_atmosphere, only: type_assimilation_controller
    use :: physics_governing_weak_form_boundary, only: type_boundary_terms
    use :: physics_governing_weak_form_closure, only: type_closure, type_closure_fault, type_closure_point
    use :: physics_governing_weak_form_history, only: type_storage_history
    use :: physics_governing_weak_form_nodal, only: type_nodal_flux
    use :: core_constants_ids, only: CLOSURE_CARRIED, CLOSURE_CONDUCTIVITY, CLOSURE_COUNT, CLOSURE_ENTHALPY, &
            CLOSURE_ICE, CLOSURE_LIQUID, CLOSURE_LIQUID_PRESSURE, CLOSURE_SLOPES_COUNT, CLOSURE_THERMAL, &
            CLOSURE_VAPOR, CLOSURE_WATER, JUMP_HYBRID, JUMP_LOCAL, JUMP_NONE, JUMP_PENALTY, JUMP_TWO_POINT, SLOT_FACE_INFLOW, &
            SLOT_FACE_SEEPAGE, SLOT_INFLOW, SLOT_OPEN_FLUX, SLOT_POTENTIAL, SLOT_SEEPAGE, SLOT_WEAK_POTENTIAL, &
            tangent_pressure, tangent_temperature
    use :: core_constants_sizes, only: BC_DATA_SIZE, BOUNDARY_LABEL_LENGTH, MAX_DIMENSION
    implicit none (type, external)
    private

    public :: type_weak_form

    ! The same fields as components of the interpolated auxiliary vector `a`.
    integer(int32), parameter :: A_INVERSE_MOBILITY = 1
    integer(int32), parameter :: A_MATERIAL = A_INVERSE_MOBILITY + MAX_DIMENSION*MAX_DIMENSION
    integer(int32), parameter :: A_SOURCE = A_MATERIAL + 1
    integer(int32), parameter :: A_TEMPERATURE_OLD = A_SOURCE + 1
    integer(int32), parameter :: A_PRESSURE_OLD = A_TEMPERATURE_OLD + 1
    integer(int32), parameter :: A_TEMPERATURE_OLDER = A_PRESSURE_OLD + 1
    integer(int32), parameter :: A_PRESSURE_OLDER = A_TEMPERATURE_OLDER + 1
    !> What lies between a potential of the history and the number per cell it is the sum with.
    integer(int32), parameter :: A_TO_CONSTANT = 4

    !> How many fields the laws may hold: a potential, a flux, a gradient, a number per
    !> cell and a field of unknowns on faces each.
    integer(int32), parameter :: MAX_LAW_FIELDS = 10

    !> No value beyond what the phase split gives.
    logical, parameter :: NO_PARTS(CLOSURE_COUNT) = .false.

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
        !> Component of the number per cell the potential is the sum with; zero for none.
        integer(int32) :: constant = 0
        !> Component of the potential \(\hat\varphi\) on faces, the temperature or the liquid
        !> pressure: on the boundary faces of a condition evaluated there, and on every face
        !> of a hybridized law; zero for none. Only a face holds it, after the components of
        !> its cells.
        integer(int32) :: face = 0
        !> What the law stores and conducts with, by `CLOSURE_*`.
        integer(int32) :: storage = 0
        integer(int32) :: coefficient = 0
        !> Physical values of the unknowns per unit of them.
        real(real64) :: potential_scale = 1.0_real64
        real(real64) :: flux_scale = 1.0_real64
        real(real64) :: gradient_scale = 1.0_real64
        !> What the conservation row is multiplied by.
        real(real64) :: row_scale = 1.0_real64
        !> Whether what conducts is assembled at the nodes and not at the points: with a
        !> flux, its resistance at the vertices of the cells.
        logical :: nodal = .false.
        !> `JUMP_*`, the factor \(\sigma k^2\) of its penalty, and \(\theta\): one for the
        !> symmetric penalty form, zero for the incomplete and minus one for the nonsymmetric.
        integer(int32) :: jump = JUMP_NONE
        real(real64) :: penalty = 0.0_real64
        real(real64) :: symmetry = 0.0_real64
        !> `FLUX_LIMITERS` id of the temperature a law of cell values carries across a face,
        !> reconstructed from its gradient where it has one; 0 where the input states none.
        integer(int32) :: limiter = 0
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
        real(real64) :: gradients(MAX_DIMENSION, 2) = 0.0_real64
        !> The fluxes that are unknowns, m/s and W/m2, and their divergences.
        real(real64) :: fluxes(MAX_DIMENSION, 2) = 0.0_real64
        real(real64) :: divergences(2) = 0.0_real64
        !> The \(\nabla\varphi-\mathbf b\) that are unknowns, Pa/m and K/m.
        real(real64) :: drivers(MAX_DIMENSION, 2) = 0.0_real64
        !> Saturated inverse mobility, row major, and the water source, 1/s.
        real(real64) :: inverse_mobility(MAX_DIMENSION*MAX_DIMENSION) = 0.0_real64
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
        real(real64) :: values(CLOSURE_COUNT) = 0.0_real64
        real(real64) :: slopes(2, CLOSURE_SLOPES_COUNT) = 0.0_real64
        !> \(\sum_v\partial_w\partial_vp_l\,\nabla v\) for \(w=p_w,T\), where a Jacobian needs it.
        real(real64) :: curvatures(MAX_DIMENSION, 2) = 0.0_real64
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
        real(real64) :: tensor(MAX_DIMENSION, MAX_DIMENSION) = 0.0_real64
        !> \(\mathbf b\).
        real(real64) :: body(MAX_DIMENSION) = 0.0_real64
        !> \(\nabla\varphi-\mathbf b\): the unknown, or by the chain rule on the potentials.
        real(real64) :: driver(MAX_DIMENSION) = 0.0_real64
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
        real(real64) :: values(MAX_DIMENSION, 2) = 0.0_real64
    end type type_gradient_slopes

    !> The liquid flux at one point and its slopes.
    type :: type_advection_point
        private
        !> \(C_l\), J/(m3 K).
        real(real64) :: capacity = 0.0_real64
        !> \(\mathbf q_l\), m/s.
        real(real64) :: flux(MAX_DIMENSION) = 0.0_real64
        !> \(\partial q_i/\partial(\nabla p_w)_d\) and \(\partial q_i/\partial(\nabla T)_d\), at (i, d, 1:2).
        real(real64) :: slopes(MAX_DIMENSION, MAX_DIMENSION, 2) = 0.0_real64
        !> \(\partial\mathbf q_l/\partial p_w\) and \(\partial\mathbf q_l/\partial T\) at fixed gradients.
        real(real64) :: state_slopes(MAX_DIMENSION, 2) = 0.0_real64
    end type type_advection_point

    !> What the forms read at one point of a face, of one cell on the boundary and of two between cells.
    type :: type_face_sides
        private
        integer(int32) :: num_sides = 1
        !> Components of the state of one side: those of a cell. Between cells the face
        !> unknowns of a hybridized law follow those of both.
        integer(int32) :: stride = 0
        !> The states at (side) and what the laws conduct with at (law, side).
        type(type_point_state) :: states(2)
        type(type_point_law) :: laws(2, 2)
        !> The point, the unit normal out of the first cell, the centroids of the cells
        !> at (d, side) and their mean measure per measure of the face.
        real(real64) :: x(MAX_DIMENSION) = 0.0_real64
        real(real64) :: normal(MAX_DIMENSION) = 0.0_real64
        real(real64) :: centers(MAX_DIMENSION, 2) = 0.0_real64
        real(real64) :: extent = 1.0_real64
        !> On the boundary, the \(\varphi_D\) of the law whose condition it is and its slope in \(T\).
        real(real64) :: prescribed = 0.0_real64
        real(real64) :: prescribed_slope = 0.0_real64
        !> Where \(\varphi_D\) is \(\hat\varphi\), its slope in the face unknown of its law, in their units.
        real(real64) :: face_slope = 0.0_real64
        !> The face unknowns of the water and the heat law, in their units, at (law).
        real(real64) :: faces(2) = 0.0_real64
    end type type_face_sides

    !> A scalar at one point of a face and its slopes in what the sides hold.
    type :: type_face_value
        private
        real(real64) :: value = 0.0_real64
        !> In \((p_w,T)\) of each side, at (w, side).
        real(real64) :: states(2, 2) = 0.0_real64
        !> In \(\nabla p_w\) and \(\nabla T\) of each side, at (d, w, side).
        real(real64) :: gradients(MAX_DIMENSION, 2, 2) = 0.0_real64
        !> In the flux that is an unknown of its law, of each side, at (d, side).
        real(real64) :: fluxes(MAX_DIMENSION, 2) = 0.0_real64
        !> In the face unknown of the law whose flux it is.
        real(real64) :: face = 0.0_real64
    end type type_face_value

    !> How the two laws are discretised, and the rows each gives at a point.
    !>
    !> Which components of a point are the unknowns of each law and their units,
    !> what holds the cells of a law together across faces, and the physical
    !> constants the rows use. The other parts of the weak form read it.
    type :: type_law_layout
        private
        !> Of the cells, and of the vectors PETSc gives a point.
        integer(int32) :: dimension = 0
        !> The forms of the water law and of the heat law, by tangent index.
        type(type_law_form) :: forms(2)
        !> The first component of each zero-based field number; zero for none.
        integer(int32) :: field_offset(0:MAX_LAW_FIELDS - 1) = 0
        !> Whether heat is carried by the liquid at the points, and whether by a nodal flux
        !> with the nodes of its cell, which a quadrature point does not see.
        logical :: heat_advection = .false.
        logical :: carried_by_nodes = .false.
        !> Whether a potential is the sum with a number per cell.
        logical :: enriched = .false.
        !> The values a quadrature point reads, and those its storage history reads.
        logical :: point_parts(CLOSURE_COUNT) = .false.
        logical :: history_parts(CLOSURE_COUNT) = .false.
        real(real64) :: density = 1000.0_real64        !< Reference liquid density, kg/m3.
        real(real64) :: gravity(MAX_DIMENSION) = 0.0_real64 !< Gravity in the axes of the cells, m/s2.
        real(real64) :: fixed_temperature = 0.0_real64  !< Temperature of a run without a heat equation, C.
        real(real64) :: fixed_pressure = 0.0_real64     !< Pore pressure of a run without a water equation, Pa.
    contains
        ! ---- Mutator ----
        procedure, public, pass(self), non_overridable :: set_layout
        procedure, public, pass(self), non_overridable :: set_scales
        procedure, public, pass(self), non_overridable :: set_jump
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self), non_overridable :: read_point
        procedure, public, pass(self), non_overridable :: compute_point_law
        procedure, public, pass(self), non_overridable :: compute_point_law_residual
        procedure, public, pass(self), non_overridable :: compute_point_law_jacobian
        procedure, public, pass(self), non_overridable :: compute_point_gradient_slopes
        procedure, public, pass(self), non_overridable :: add_advection_residual
        procedure, public, pass(self), non_overridable :: add_advection_jacobian
        ! ---- Inquiry ----
        procedure, public, pass(self), non_overridable :: has_jumps
        ! ---- Getter ----
        procedure, public, pass(self), non_overridable :: find_component
        procedure, public, pass(self), non_overridable :: get_water_rows
    end type type_law_layout

    !> The closure wherever the forms evaluate it, and what it keeps there.
    !>
    !> The quadrature points of the cells with their storage history and the vertices
    !> after them, both sides of every point of the faces between cells, the nodes of a
    !> nodal water field and one free point for a state no field owns; and the first
    !> state the closure could not answer.
    type :: type_closure_evaluator
        private
        ! Held as `class`: passing a `type` component to a type-bound procedure
        ! makes ifx rebuild the descriptor of every type nested in it, each time.
        class(type_closure), allocatable :: closure
        !> The Darcy term of a nodal water field; allocated only for one.
        class(type_nodal_flux), allocatable :: nodal
        !> What every cell point stored at the accepted and the older state.
        class(type_storage_history), allocatable :: history
        type(type_closure_fault) :: fault
        !> The closure at every quadrature point, and every vertex after them, at (q, cell).
        type(type_closure_point), allocatable :: points(:, :)
        !> The closure on both sides of every point of the faces between cells, at (side, q, face).
        type(type_closure_point), allocatable :: face_points(:, :, :)
        !> The closure at a point no field owns: output, a boundary, an offset state.
        type(type_closure_point), allocatable :: free_point
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self), non_overridable :: initialize => initialize_evaluator
        procedure, public, pass(self), non_overridable :: destroy => destroy_evaluator
        procedure, public, pass(self), non_overridable :: allocate_points
        procedure, public, pass(self), non_overridable :: allocate_face_points
        procedure, public, pass(self), non_overridable :: install_nodal_flux
        procedure, public, pass(self), non_overridable :: integrate_nodal_cell
        ! ---- Mutator ----
        procedure, public, pass(self), non_overridable :: set_step
        procedure, public, pass(self), non_overridable :: shift_storage_history
        procedure, public, pass(self), non_overridable :: clear_fault
        procedure, public, pass(self), non_overridable :: note_fault
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self), non_overridable :: evaluate_point
        procedure, public, pass(self), non_overridable :: evaluate_vertex
        procedure, public, pass(self), non_overridable :: evaluate_side
        procedure, public, pass(self), non_overridable :: evaluate_free
        procedure, public, pass(self), non_overridable :: read_history
        procedure, public, pass(self), non_overridable :: compute_rate => compute_point_rate
        procedure, public, pass(self), non_overridable :: compute_point_curvatures
        procedure, public, pass(self), non_overridable :: add_cell_residual
        procedure, public, pass(self), non_overridable :: add_cell_jacobian
        procedure, public, pass(self), non_overridable :: compute_nodal_cell_flux
        procedure, public, pass(self), non_overridable :: compute_darcy_flux
        procedure, public, pass(self), non_overridable :: compute_inverse_mobility
        procedure, public, pass(self), non_overridable :: describe_state
        ! ---- Inquiry ----
        procedure, public, pass(self), non_overridable :: has_fault
        ! ---- Getter ----
        procedure, public, pass(self), non_overridable :: get_fault
        procedure, public, pass(self), non_overridable :: get_work
        procedure, public, pass(self), non_overridable :: get_step
        procedure, public, pass(self), non_overridable :: get_saturated_conductivity
    end type type_closure_evaluator

    !> The integrands of the cells, of the boundary and of the faces between cells.
    !>
    !> Holds nothing: each request reads its point through the layout, evaluates the
    !> closure through the evaluator and adds what the laws and the conditions give.
    type :: type_integrands
    contains
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self), non_overridable :: compute_point_residual
        procedure, public, pass(self), non_overridable :: compute_point_jacobian
        procedure, public, pass(self), non_overridable :: compute_vertex_residual
        procedure, public, pass(self), non_overridable :: compute_vertex_jacobian
        procedure, public, pass(self), non_overridable :: compute_face_residual
        procedure, public, pass(self), non_overridable :: compute_face_jacobian
        procedure, public, pass(self), non_overridable :: compute_interior_residual => compute_face_pair_residual
        procedure, public, pass(self), non_overridable :: compute_interior_jacobian => compute_face_pair_jacobian
        procedure, public, pass(self), non_overridable :: compute_face_weak_residual
        procedure, public, pass(self), non_overridable :: compute_face_weak_jacobian
    end type type_integrands

    !> The integrands every weak form hands its points to.
    type(type_integrands), parameter :: INTEGRANDS = type_integrands()

    !> The weak form of the heat and water equations.
    !>
    !> Volume integrands for `type_volume_assembler`, boundary integrands for
    !> `type_face_assembler`, the values the essential conditions hold, and the
    !> nodal Darcy term of a `nodal` water field. Each request goes to the part
    !> that owns what it needs: the layout, the closure evaluator or the conditions.
    type, extends(abst_point_physics) :: type_weak_form
        private
        ! Held as `class`: passing a `type` component to a type-bound procedure
        ! makes ifx rebuild the descriptor of every type nested in it, each time.
        class(type_law_layout), allocatable :: layout
        class(type_closure_evaluator), allocatable :: evaluator
        class(type_boundary_terms), allocatable :: boundary
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_weak_form
        procedure, public, pass(self) :: destroy => destroy_weak_form
        procedure, public, pass(self) :: allocate_points => allocate_weak_form_points
        procedure, public, pass(self) :: allocate_face_points => allocate_weak_form_face_points
        procedure, public, pass(self) :: install_boundary_conditions
        procedure, public, pass(self) :: install_nodal_flux => install_weak_form_nodal_flux
        ! ---- Mutator ----
        procedure, public, pass(self) :: set_layout => set_weak_form_layout
        procedure, public, pass(self) :: set_scales => set_weak_form_scales
        procedure, public, pass(self) :: set_jump => set_weak_form_jump
        procedure, public, pass(self) :: set_step => set_weak_form_step
        procedure, public, pass(self) :: set_time
        procedure, public, pass(self) :: add_boundary_slot
        procedure, public, pass(self) :: shift_storage_history => shift_weak_form_history
        procedure, public, pass(self) :: clear_fault => clear_weak_form_fault
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: compute_point_residual => compute_weak_form_point_residual
        procedure, public, pass(self) :: compute_point_jacobian => compute_weak_form_point_jacobian
        procedure, public, pass(self) :: compute_vertex_residual => compute_weak_form_vertex_residual
        procedure, public, pass(self) :: compute_vertex_jacobian => compute_weak_form_vertex_jacobian
        procedure, public, pass(self) :: compute_face_residual => compute_weak_form_face_residual
        procedure, public, pass(self) :: compute_face_jacobian => compute_weak_form_face_jacobian
        procedure, public, pass(self) :: compute_interior_residual => compute_weak_form_interior_residual
        procedure, public, pass(self) :: compute_interior_jacobian => compute_weak_form_interior_jacobian
        procedure, public, pass(self) :: compute_boundary_residual
        procedure, public, pass(self) :: compute_boundary_jacobian
        procedure, public, pass(self) :: add_flux_moments
        procedure, public, pass(self) :: compute_essential_potential
        procedure, public, pass(self) :: compute_essential_flux
        procedure, public, pass(self) :: add_cell_residual => add_weak_form_cell_residual
        procedure, public, pass(self) :: add_cell_jacobian => add_weak_form_cell_jacobian
        procedure, public, pass(self) :: integrate_nodal_cell => integrate_weak_form_nodal_cell
        procedure, public, pass(self) :: compute_darcy_flux => compute_weak_form_darcy_flux
        procedure, public, pass(self) :: compute_nodal_cell_flux => compute_weak_form_nodal_cell_flux
        procedure, public, pass(self) :: compute_inverse_mobility => compute_weak_form_inverse_mobility
        procedure, public, pass(self) :: describe_state => describe_weak_form_state
        procedure, public, pass(self) :: read_boundary_data
        procedure, public, pass(self) :: assimilate
        ! ---- Inquiry ----
        procedure, public, pass(self) :: has_fault => has_weak_form_fault
        procedure, public, pass(self) :: has_jumps => has_weak_form_jumps
        ! ---- Getter ----
        procedure, public, pass(self) :: get_fault => get_weak_form_fault
        procedure, public, pass(self) :: get_work => get_weak_form_work
        procedure, public, pass(self) :: get_saturated_conductivity => get_weak_form_conductivity
    end type type_weak_form

    interface
        ! ---- type_weak_form: each request goes to the part that owns what it needs ----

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
        module subroutine allocate_weak_form_points(self, num_points, num_cells)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            !> Quadrature points per cell.
            integer(int32), intent(in) :: num_points
            !> Local cells.
            integer(int32), intent(in) :: num_cells
        end subroutine allocate_weak_form_points

        !> Size the closure on the faces between cells to the assembly. \(O(N_q N_F)\) memory.
        module subroutine allocate_weak_form_face_points(self, num_points, num_faces)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            !> Quadrature points per face.
            integer(int32), intent(in) :: num_points
            !> Local faces between two cells.
            integer(int32), intent(in) :: num_faces
        end subroutine allocate_weak_form_face_points

        !> Say what holds the cells of one equation together across their faces.
        module subroutine set_weak_form_jump(self, physics_id, jump, penalty, symmetry, limiter)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            !> `PHYSICS_TYPES` id of the equation, of heat or of water.
            integer(int32), intent(in) :: physics_id
            !> `JUMP_*`.
            integer(int32), intent(in) :: jump
            !> \(\sigma k^2\), and \(\theta\) of a penalty form.
            real(real64), intent(in) :: penalty
            real(real64), intent(in) :: symmetry
            !> `FLUX_LIMITERS` id of the face values a law of cell values carries, 0 for none.
            integer(int32), intent(in) :: limiter
        end subroutine set_weak_form_jump

        !> Whether any equation has terms on the faces between cells.
        module function has_weak_form_jumps(self) result(jumps)
            implicit none (type, external)
            class(type_weak_form), intent(in) :: self
            logical :: jumps
        end function has_weak_form_jumps

        !> Name the fields of the state, as zero-based field numbers, -1 when absent.
        !>
        !> The fields are numbered as the section numbers them; a potential carries one
        !> component, as its number per cell and its face unknown do, and a flux or a
        !> gradient one per dimension. Face unknowns follow every field of cells.
        module subroutine set_weak_form_layout(self, dimension, heat_fields, water_fields, heat_advection, nodal)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            !> Of the cells.
            integer(int32), intent(in) :: dimension
            !> The potential, the flux, the gradient, the number per cell and the face unknown of each law.
            integer(int32), intent(in) :: heat_fields(MAX_LAW_FIELDS/2)
            integer(int32), intent(in) :: water_fields(MAX_LAW_FIELDS/2)
            !> Whether heat is carried by the liquid.
            logical, intent(in) :: heat_advection
            !> Whether a Lagrange pressure's Darcy term is the nodal one.
            logical, intent(in) :: nodal
        end subroutine set_weak_form_layout

        !> Set the units of the unknowns and rows and the run's physical constants.
        !>
        !> A potential is measured in its scale, its flux in the flux scale of its law
        !> and its gradient in the potential scale per length; the conservation row is
        !> multiplied by the length per flux scale.
        module subroutine set_weak_form_scales(self, flux_scale, pressure_scale, heat_flux_scale, temperature_scale, length_scale, &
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
            real(real64), intent(in) :: gravity(MAX_DIMENSION)
            real(real64), intent(in) :: fixed_temperature, fixed_pressure
        end subroutine set_weak_form_scales

        !> Set the step the next solve takes and its BDF weights.
        module subroutine set_weak_form_step(self, dt, bdf)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            !> Time step, s.
            real(real64), intent(in) :: dt
            !> Weights of the current, accepted and older storage.
            real(real64), intent(in) :: bdf(3)
        end subroutine set_weak_form_step

        !> Make the accepted stored water and enthalpy the older ones.
        !>
        !> Call when the accepted auxiliary fields become the older ones; the new
        !> accepted storage is read when a step first needs it. Costs \(O(N_q N_K)\).
        module subroutine shift_weak_form_history(self)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
        end subroutine shift_weak_form_history

        !> Forget any closure fault a previous trial recorded.
        module subroutine clear_weak_form_fault(self)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
        end subroutine clear_weak_form_fault

        !> Whether an integrand could not evaluate the closure since the last clear.
        module function has_weak_form_fault(self) result(recorded)
            implicit none (type, external)
            class(type_weak_form), intent(in) :: self
            logical :: recorded
        end function has_weak_form_fault

        !> What the recorded fault was; slot zero when none was recorded.
        module subroutine get_weak_form_fault(self, slot, temperature, pressure)
            implicit none (type, external)
            class(type_weak_form), intent(in) :: self
            integer(int32), intent(inout) :: slot
            real(real64), intent(inout) :: temperature, pressure
        end subroutine get_weak_form_fault

        !> How much constitutive work the run did, on this rank.
        module subroutine get_weak_form_work(self, evaluations, tangent_evaluations, publications)
            implicit none (type, external)
            class(type_weak_form), intent(in) :: self
            !> Evaluations asked for a value, and for a value and its tangents.
            integer(int64), intent(inout) :: evaluations, tangent_evaluations
            !> Phase splits solved.
            integer(int64), intent(inout) :: publications
        end subroutine get_weak_form_work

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
        module subroutine compute_weak_form_inverse_mobility(self, slot, inverse_mobility, ok)
            implicit none (type, external)
            class(type_weak_form), intent(in) :: self
            integer(int32), intent(in) :: slot
            real(real64), intent(inout) :: inverse_mobility(MAX_DIMENSION*MAX_DIMENSION)
            logical, intent(inout) :: ok
        end subroutine compute_weak_form_inverse_mobility

        !> What the closure gives at one state, for output.
        !>
        !> `values` is \(\theta_w\), \(\theta_i\), \(\theta_v\), \(\lambda\),
        !> \(\partial U/\partial T\) and \(k_r K_s\). Fails with `ok = .false.`.
        module subroutine describe_weak_form_state(self, slot, temperature, pressure, values, ok)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            integer(int32), intent(in) :: slot
            real(real64), intent(in) :: temperature, pressure
            real(real64), intent(inout) :: values(6)
            logical, intent(inout) :: ok
        end subroutine describe_weak_form_state

        !> The residual integrands of every field at one quadrature point.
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
        end subroutine compute_weak_form_point_residual

        !> The Jacobian integrands of every pair of fields at one quadrature point.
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
        end subroutine compute_weak_form_point_jacobian

        !> The residual integrands at one vertex of a cell: the resistance of a nodal flux.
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
        end subroutine compute_weak_form_vertex_residual

        !> The Jacobian integrands at one vertex of a cell.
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
        end subroutine compute_weak_form_vertex_jacobian

        !> Darcy's law from the pressure gradient at one state, m/s, for output.
        module subroutine compute_weak_form_darcy_flux(self, slot, temperature, pressure, temperature_gradient, &
                                                       pressure_gradient, inverse_mobility, flux, ok)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            integer(int32), intent(in) :: slot
            real(real64), intent(in) :: temperature, pressure
            !> \(\nabla T\), K/m, and \(\nabla p_w\), Pa/m.
            real(real64), intent(in) :: temperature_gradient(MAX_DIMENSION)
            real(real64), intent(in) :: pressure_gradient(MAX_DIMENSION)
            !> Saturated inverse mobility, row major.
            real(real64), intent(in) :: inverse_mobility(MAX_DIMENSION*MAX_DIMENSION)
            real(real64), intent(inout) :: flux(MAX_DIMENSION)
            logical, intent(inout) :: ok
        end subroutine compute_weak_form_darcy_flux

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

        !> The boundary residual integrands of slot `boundary` at one face point.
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
        end subroutine compute_weak_form_face_residual

        !> The boundary Jacobian integrands of slot `boundary` at one face point.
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
        end subroutine compute_weak_form_face_jacobian

        !> The residual integrands at one point of a face between two cells.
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
        end subroutine compute_weak_form_interior_residual

        !> The Jacobian integrands at one point of a face between two cells.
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
        end subroutine compute_weak_form_interior_jacobian

        !> Add \(\int_{\partial K}\hat q_l(\mathbf x-\mathbf x_K)\), m2 m/s, of every local cell.
        !>
        !> \(\hat q_l\) is the flux of water out of the cell that its faces carry.
        module subroutine add_flux_moments(self, faces, interior, local_x, moments, ok, ierr, local_a)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            type(type_face_assembler), intent(inout) :: faces
            type(type_interior_assembler), intent(in) :: interior
            type(c_ptr), intent(in) :: local_x
            !> The sums at (d, ordinal of the local cell).
            real(real64), intent(inout) :: moments(:, :)
            logical, intent(inout) :: ok
            integer(c_int), intent(inout) :: ierr
            type(c_ptr), intent(in) :: local_a
        end subroutine add_flux_moments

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

        !> Size the nodal Darcy term to the mesh. \(O(N_K n_K^2)\) memory.
        module subroutine install_weak_form_nodal_flux(self, num_cells, num_nodes, max_cell_nodes)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            !> Local cells.
            integer(int32), intent(in) :: num_cells
            !> How many (material slot, node) pairs the local cells hold.
            integer(int32), intent(in) :: num_nodes
            !> The most nodes a cell has.
            integer(int32), intent(in) :: max_cell_nodes
        end subroutine install_weak_form_nodal_flux

        !> Integrate \(K_{ji}\) and \(b_j\) of one cell from its geometry.
        module subroutine integrate_weak_form_nodal_cell(self, cell, slot, nodes, weights, inverse_mobility, measures, &
                                                         gradients)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            !> Ordinal of the cell among the local ones, from 1.
            integer(int32), intent(in) :: cell
            !> Its material slot, and its nodes as (material slot, node) ordinals.
            integer(int32), intent(in) :: slot
            integer(int32), intent(in) :: nodes(:)
            !> \(\int_{\hat K}\hat\phi_i\) of each node, in any unit.
            real(real64), intent(in) :: weights(:)
            !> Saturated inverse mobility, row major.
            real(real64), intent(in) :: inverse_mobility(MAX_DIMENSION*MAX_DIMENSION)
            !> \(w_q|\det J|\) of each quadrature point, and \(\partial\phi_i/\partial x_d\) at (d, i, q).
            real(real64), intent(in) :: measures(:)
            real(real64), intent(in) :: gradients(:, :, :)
        end subroutine integrate_weak_form_nodal_cell

        !> Add the nodal Darcy rows of one cell, and the heat its flux carries, to its element vector.
        module subroutine add_weak_form_cell_residual(self, cell, coefficients, values, gradients, measures, element, ok)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            integer(int32), intent(in) :: cell
            real(real64), intent(in) :: coefficients(:)
            !> The cell's basis at its quadrature points: values at (c, k, q), \(\partial\phi/\partial x_d\) at
            !> (d, c, k, q), and \(w_q\det J_q\) at q.
            real(real64), intent(in) :: values(:, :, :)
            real(real64), intent(in) :: gradients(:, :, :, :)
            real(real64), intent(in) :: measures(:)
            real(real64), intent(inout) :: element(:)
            logical, intent(inout) :: ok
        end subroutine add_weak_form_cell_residual

        !> Add the exact derivative of what `add_weak_form_cell_residual` adds to a cell's element matrix.
        module subroutine add_weak_form_cell_jacobian(self, cell, coefficients, values, gradients, measures, element, ok)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            integer(int32), intent(in) :: cell
            real(real64), intent(in) :: coefficients(:)
            !> The cell's basis at its quadrature points: values at (c, k, q), \(\partial\phi/\partial x_d\) at
            !> (d, c, k, q), and \(w_q\det J_q\) at q.
            real(real64), intent(in) :: values(:, :, :)
            real(real64), intent(in) :: gradients(:, :, :, :)
            real(real64), intent(in) :: measures(:)
            real(real64), intent(inout) :: element(:)
            logical, intent(inout) :: ok
        end subroutine add_weak_form_cell_jacobian

        !> The cell-average liquid flux of the nodal form, m/s.
        module subroutine compute_weak_form_nodal_cell_flux(self, cell, coefficients, measures, gradients, flux, ok)
            implicit none (type, external)
            class(type_weak_form), intent(inout) :: self
            !> Ordinal of the cell among the local ones, from 1.
            integer(int32), intent(in) :: cell
            !> The temperature's nodes, then the pressure's, in units of the unknowns.
            real(real64), intent(in) :: coefficients(:)
            !> \(w_q|\det J|\) of each quadrature point, and \(\partial\phi_i/\partial x_d\) at (d, i, q).
            real(real64), intent(in) :: measures(:)
            real(real64), intent(in) :: gradients(:, :, :)
            real(real64), intent(inout) :: flux(MAX_DIMENSION)
            logical, intent(inout) :: ok
        end subroutine compute_weak_form_nodal_cell_flux

        ! ---- type_law_layout: the discretisation of the laws and their rows at a point ----

        !> Say what holds the cells of one equation together across their faces.
        module subroutine set_jump(self, physics_id, jump, penalty, symmetry, limiter)
            implicit none (type, external)
            class(type_law_layout), intent(inout) :: self
            !> `PHYSICS_TYPES` id of the equation, of heat or of water.
            integer(int32), intent(in) :: physics_id
            !> `JUMP_*`.
            integer(int32), intent(in) :: jump
            !> \(\sigma k^2\), and \(\theta\) of a penalty form.
            real(real64), intent(in) :: penalty
            real(real64), intent(in) :: symmetry
            !> `FLUX_LIMITERS` id of the face values a law of cell values carries, 0 for none.
            integer(int32), intent(in) :: limiter
        end subroutine set_jump

        !> Whether any equation has terms on the faces between cells.
        module function has_jumps(self) result(jumps)
            implicit none (type, external)
            class(type_law_layout), intent(in) :: self
            logical :: jumps
        end function has_jumps

        !> Name the fields of the state, as zero-based field numbers, -1 when absent.
        !>
        !> The fields are numbered as the section numbers them; a potential carries one
        !> component, as its number per cell and its face unknown do, and a flux or a
        !> gradient one per dimension. Face unknowns follow every field of cells.
        module subroutine set_layout(self, dimension, heat_fields, water_fields, heat_advection, nodal)
            implicit none (type, external)
            class(type_law_layout), intent(inout) :: self
            !> Of the cells.
            integer(int32), intent(in) :: dimension
            !> The potential, the flux, the gradient, the number per cell and the face unknown of each law.
            integer(int32), intent(in) :: heat_fields(MAX_LAW_FIELDS/2)
            integer(int32), intent(in) :: water_fields(MAX_LAW_FIELDS/2)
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
            class(type_law_layout), intent(inout) :: self
            !> Of the water, m/s and Pa.
            real(real64), intent(in) :: flux_scale, pressure_scale
            !> Of the heat, W/m2 and K.
            real(real64), intent(in) :: heat_flux_scale, temperature_scale
            !> m.
            real(real64), intent(in) :: length_scale
            real(real64), intent(in) :: density
            real(real64), intent(in) :: gravity(MAX_DIMENSION)
            real(real64), intent(in) :: fixed_temperature, fixed_pressure
        end subroutine set_scales

        !> Read the state, its gradients and the auxiliary fields of one point.
        pure module subroutine read_point(self, cell, point, u, u_x, a, state)
            implicit none (type, external)
            class(type_law_layout), intent(in) :: self
            integer(int32), intent(in) :: cell
            integer(int32), intent(in) :: point
            real(real64), intent(in) :: u(:)
            real(real64), intent(in) :: u_x(:, :)
            real(real64), intent(in) :: a(:)
            type(type_point_state), intent(inout) :: state
        end subroutine read_point

        !> What one law conducts with at one point; its slopes are meaningless unless
        !> the state was evaluated with tangents.
        pure module subroutine compute_point_law(self, law, state, values)
            implicit none (type, external)
            class(type_law_layout), intent(in) :: self
            !> `tangent_pressure` or `tangent_temperature`.
            integer(int32), intent(in) :: law
            type(type_point_state), intent(in) :: state
            type(type_point_law), intent(inout) :: values
        end subroutine compute_point_law

        !> Add the rows of one law at one point.
        pure module subroutine compute_point_law_residual(self, law, state, rate, f0, f1)
            implicit none (type, external)
            class(type_law_layout), intent(in) :: self
            !> `tangent_pressure` or `tangent_temperature`.
            integer(int32), intent(in) :: law
            type(type_point_state), intent(in) :: state
            !> The BDF rate of what the law stores, from `type_closure_evaluator%compute_rate`.
            real(real64), intent(in) :: rate
            real(real64), intent(inout) :: f0(:)
            real(real64), intent(inout) :: f1(:, :)
        end subroutine compute_point_law_residual

        !> Add the Jacobian of `compute_point_law_residual`.
        pure module subroutine compute_point_law_jacobian(self, law, state, g0, g1, g2, g3)
            implicit none (type, external)
            class(type_law_layout), intent(in) :: self
            !> `tangent_pressure` or `tangent_temperature`.
            integer(int32), intent(in) :: law
            type(type_point_state), intent(in) :: state
            real(real64), intent(inout) :: g0(:, :)
            real(real64), intent(inout) :: g1(:, :, :)
            real(real64), intent(inout) :: g2(:, :, :)
            real(real64), intent(inout) :: g3(:, :, :, :)
        end subroutine compute_point_law_jacobian

        !> How \(\nabla T\) or \(\nabla p_w\) of one point depends on its components.
        pure module subroutine compute_point_gradient_slopes(self, law, state, slopes)
            implicit none (type, external)
            class(type_law_layout), intent(in) :: self
            !> `tangent_pressure` or `tangent_temperature`.
            integer(int32), intent(in) :: law
            type(type_point_state), intent(in) :: state
            type(type_gradient_slopes), intent(inout) :: slopes
        end subroutine compute_point_gradient_slopes

        !> \(C_l\,\mathbf q_l\cdot\nabla T/R_T\) added to the heat row at one point.
        pure module subroutine add_advection_residual(self, state, f0)
            implicit none (type, external)
            class(type_law_layout), intent(in) :: self
            type(type_point_state), intent(in) :: state
            real(real64), intent(inout) :: f0(:)
        end subroutine add_advection_residual

        !> The Jacobian of `add_advection_residual`.
        pure module subroutine add_advection_jacobian(self, state, g0, g1)
            implicit none (type, external)
            class(type_law_layout), intent(in) :: self
            type(type_point_state), intent(in) :: state
            real(real64), intent(inout) :: g0(:, :)
            real(real64), intent(inout) :: g1(:, :, :)
        end subroutine add_advection_jacobian

        !> The first component of a zero-based field number. Fails by `error stop` on a
        !> field the layout does not hold.
        pure module function find_component(self, field) result(component)
            implicit none (type, external)
            class(type_law_layout), intent(in) :: self
            integer(int32), intent(in) :: field
            integer(int32) :: component
        end function find_component

        !> The component of the water potential, and what the water row is multiplied by.
        pure module subroutine get_water_rows(self, component, row_scale)
            implicit none (type, external)
            class(type_law_layout), intent(in) :: self
            integer(int32), intent(inout) :: component
            real(real64), intent(inout) :: row_scale
        end subroutine get_water_rows

        ! ---- type_closure_evaluator: the closure at the points ----

        !> Build the closure of every material, in slot order. Fails by `error stop`
        !> as `type_closure%initialize` does.
        module subroutine initialize_evaluator(self, input, ids, porosities)
            implicit none (type, external)
            class(type_closure_evaluator), intent(inout) :: self
            !> The project input the governing models are built from.
            type(type_input), intent(in) :: input
            !> The "Cell Sets" value of each material, in slot order.
            integer(int32), intent(in) :: ids(:)
            !> The porosity of each material, in slot order.
            real(real64), intent(in) :: porosities(:)
        end subroutine initialize_evaluator

        !> Release the closure, the history and every boundary condition. Costs \(O(1)\) per slot.
        module subroutine destroy_evaluator(self)
            implicit none (type, external)
            class(type_closure_evaluator), intent(inout) :: self
        end subroutine destroy_evaluator

        !> Size the per-point closure and storage history to the assembly. \(O(N_q N_K)\) memory.
        module subroutine allocate_points(self, num_points, num_cells)
            implicit none (type, external)
            class(type_closure_evaluator), intent(inout) :: self
            !> Quadrature points per cell.
            integer(int32), intent(in) :: num_points
            !> Local cells.
            integer(int32), intent(in) :: num_cells
        end subroutine allocate_points

        !> Size the closure on the faces between cells to the assembly. \(O(N_q N_F)\) memory.
        module subroutine allocate_face_points(self, num_points, num_faces)
            implicit none (type, external)
            class(type_closure_evaluator), intent(inout) :: self
            !> Quadrature points per face.
            integer(int32), intent(in) :: num_points
            !> Local faces between two cells.
            integer(int32), intent(in) :: num_faces
        end subroutine allocate_face_points

        !> Set the step the next solve takes and its BDF weights.
        module subroutine set_step(self, dt, bdf)
            implicit none (type, external)
            class(type_closure_evaluator), intent(inout) :: self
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
            class(type_closure_evaluator), intent(inout) :: self
        end subroutine shift_storage_history

        !> Forget any closure fault a previous trial recorded.
        module subroutine clear_fault(self)
            implicit none (type, external)
            class(type_closure_evaluator), intent(inout) :: self
        end subroutine clear_fault

        !> Whether an integrand could not evaluate the closure since the last clear.
        module function has_fault(self) result(recorded)
            implicit none (type, external)
            class(type_closure_evaluator), intent(in) :: self
            logical :: recorded
        end function has_fault

        !> What the recorded fault was; slot zero when none was recorded.
        module subroutine get_fault(self, slot, temperature, pressure)
            implicit none (type, external)
            class(type_closure_evaluator), intent(in) :: self
            integer(int32), intent(inout) :: slot
            real(real64), intent(inout) :: temperature, pressure
        end subroutine get_fault

        !> How much constitutive work the run did, on this rank.
        module subroutine get_work(self, evaluations, tangent_evaluations, publications)
            implicit none (type, external)
            class(type_closure_evaluator), intent(in) :: self
            !> Evaluations asked for a value, and for a value and its tangents.
            integer(int64), intent(inout) :: evaluations, tangent_evaluations
            !> Phase splits solved.
            integer(int64), intent(inout) :: publications
        end subroutine get_work

        !> The saturated hydraulic conductivity of one slot, m/s.
        module function get_saturated_conductivity(self, slot) result(value)
            implicit none (type, external)
            class(type_closure_evaluator), intent(in) :: self
            integer(int32), intent(in) :: slot
            real(real64) :: value
        end function get_saturated_conductivity

        !> \(\Lambda^{-1}=\rho g\,K^{-1}\) of one slot, row major: what `AUX_INVERSE_MOBILITY` holds.
        !>
        !> A run without gravity still needs the mobility's units, so \(g\) is the
        !> standard one. Fails with `ok = .false.` on an impermeable material or a
        !> nonpositive density.
        module subroutine compute_inverse_mobility(self, layout, slot, inverse_mobility, ok)
            implicit none (type, external)
            class(type_closure_evaluator), intent(in) :: self
            !> How the laws are discretised.
            class(type_law_layout), intent(in) :: layout
            integer(int32), intent(in) :: slot
            real(real64), intent(inout) :: inverse_mobility(MAX_DIMENSION*MAX_DIMENSION)
            logical, intent(inout) :: ok
        end subroutine compute_inverse_mobility

        !> What the closure gives at one state, for output.
        !>
        !> `values` is \(\theta_w\), \(\theta_i\), \(\theta_v\), \(\lambda\),
        !> \(\partial U/\partial T\) and \(k_r K_s\). Fails with `ok = .false.`.
        module subroutine describe_state(self, slot, temperature, pressure, values, ok)
            implicit none (type, external)
            class(type_closure_evaluator), intent(inout) :: self
            integer(int32), intent(in) :: slot
            real(real64), intent(in) :: temperature, pressure
            real(real64), intent(inout) :: values(6)
            logical, intent(inout) :: ok
        end subroutine describe_state

        !> Evaluate the closure at a point, with its slopes when asked; records a fault.
        pure module subroutine evaluate_point(self, layout, state, with_tangents, ok)
            implicit none (type, external)
            class(type_closure_evaluator), intent(inout) :: self
            !> How the laws are discretised.
            class(type_law_layout), intent(in) :: layout
            type(type_point_state), intent(inout) :: state
            logical, intent(in) :: with_tangents
            logical, intent(inout) :: ok
        end subroutine evaluate_point

        !> Evaluate the conductivity at a vertex, with its slopes when asked; records a fault.
        pure module subroutine evaluate_vertex(self, state, with_tangents, ok)
            implicit none (type, external)
            class(type_closure_evaluator), intent(inout) :: self
            type(type_point_state), intent(inout) :: state
            logical, intent(in) :: with_tangents
            logical, intent(inout) :: ok
        end subroutine evaluate_vertex

        !> Make the curvatures of \(p_l\) known at one point, where the water law has no flux
        !> and Darcy's flux at the point enters a row; zero for an unknown at an offset of which
        !> the closure refuses the state.
        pure module subroutine compute_point_curvatures(self, layout, state)
            implicit none (type, external)
            class(type_closure_evaluator), intent(inout) :: self
            !> How the laws are discretised.
            class(type_law_layout), intent(in) :: layout
            type(type_point_state), intent(inout) :: state
        end subroutine compute_point_curvatures

        !> Darcy's law from the pressure gradient at one state, m/s, for output.
        module subroutine compute_darcy_flux(self, layout, slot, temperature, pressure, temperature_gradient, &
                                             pressure_gradient, inverse_mobility, flux, ok)
            implicit none (type, external)
            class(type_closure_evaluator), intent(inout) :: self
            !> How the laws are discretised.
            class(type_law_layout), intent(in) :: layout
            integer(int32), intent(in) :: slot
            real(real64), intent(in) :: temperature, pressure
            !> \(\nabla T\), K/m, and \(\nabla p_w\), Pa/m.
            real(real64), intent(in) :: temperature_gradient(MAX_DIMENSION)
            real(real64), intent(in) :: pressure_gradient(MAX_DIMENSION)
            !> Saturated inverse mobility, row major.
            real(real64), intent(in) :: inverse_mobility(MAX_DIMENSION*MAX_DIMENSION)
            real(real64), intent(inout) :: flux(MAX_DIMENSION)
            logical, intent(inout) :: ok
        end subroutine compute_darcy_flux

        !> Size the nodal Darcy term to the mesh. \(O(N_K n_K^2)\) memory.
        module subroutine install_nodal_flux(self, dimension, num_cells, num_nodes, max_cell_nodes)
            implicit none (type, external)
            class(type_closure_evaluator), intent(inout) :: self
            !> Of the cells.
            integer(int32), intent(in) :: dimension
            !> Local cells.
            integer(int32), intent(in) :: num_cells
            !> How many (material slot, node) pairs the local cells hold.
            integer(int32), intent(in) :: num_nodes
            !> The most nodes a cell has.
            integer(int32), intent(in) :: max_cell_nodes
        end subroutine install_nodal_flux

        !> Integrate \(K_{ji}\) and \(b_j\) of one cell from its geometry.
        module subroutine integrate_nodal_cell(self, layout, cell, slot, nodes, weights, inverse_mobility, measures, gradients)
            implicit none (type, external)
            class(type_closure_evaluator), intent(inout) :: self
            !> How the laws are discretised.
            class(type_law_layout), intent(in) :: layout
            !> Ordinal of the cell among the local ones, from 1.
            integer(int32), intent(in) :: cell
            !> Its material slot, and its nodes as (material slot, node) ordinals.
            integer(int32), intent(in) :: slot
            integer(int32), intent(in) :: nodes(:)
            !> \(\int_{\hat K}\hat\phi_i\) of each node, in any unit.
            real(real64), intent(in) :: weights(:)
            !> Saturated inverse mobility, row major.
            real(real64), intent(in) :: inverse_mobility(MAX_DIMENSION*MAX_DIMENSION)
            !> \(w_q|\det J|\) of each quadrature point, and \(\partial\phi_i/\partial x_d\) at (d, i, q).
            real(real64), intent(in) :: measures(:)
            real(real64), intent(in) :: gradients(:, :, :)
        end subroutine integrate_nodal_cell

        !> Add the nodal Darcy rows of one cell, and the heat its flux carries, to its element vector.
        module subroutine add_cell_residual(self, layout, cell, coefficients, values, gradients, measures, element, ok)
            implicit none (type, external)
            class(type_closure_evaluator), intent(inout) :: self
            !> How the laws are discretised.
            class(type_law_layout), intent(in) :: layout
            integer(int32), intent(in) :: cell
            real(real64), intent(in) :: coefficients(:)
            !> The cell's basis at its quadrature points: values at (c, k, q), \(\partial\phi/\partial x_d\) at
            !> (d, c, k, q), and \(w_q\det J_q\) at q.
            real(real64), intent(in) :: values(:, :, :)
            real(real64), intent(in) :: gradients(:, :, :, :)
            real(real64), intent(in) :: measures(:)
            real(real64), intent(inout) :: element(:)
            logical, intent(inout) :: ok
        end subroutine add_cell_residual

        !> Add the exact derivative of what `add_cell_residual` adds to a cell's element matrix.
        module subroutine add_cell_jacobian(self, layout, cell, coefficients, values, gradients, measures, element, ok)
            implicit none (type, external)
            class(type_closure_evaluator), intent(inout) :: self
            !> How the laws are discretised.
            class(type_law_layout), intent(in) :: layout
            integer(int32), intent(in) :: cell
            real(real64), intent(in) :: coefficients(:)
            !> The cell's basis at its quadrature points: values at (c, k, q), \(\partial\phi/\partial x_d\) at
            !> (d, c, k, q), and \(w_q\det J_q\) at q.
            real(real64), intent(in) :: values(:, :, :)
            real(real64), intent(in) :: gradients(:, :, :, :)
            real(real64), intent(in) :: measures(:)
            real(real64), intent(inout) :: element(:)
            logical, intent(inout) :: ok
        end subroutine add_cell_jacobian

        !> The cell-average liquid flux of the nodal form, m/s.
        module subroutine compute_nodal_cell_flux(self, layout, cell, coefficients, measures, gradients, flux, ok)
            implicit none (type, external)
            class(type_closure_evaluator), intent(inout) :: self
            !> How the laws are discretised.
            class(type_law_layout), intent(in) :: layout
            !> Ordinal of the cell among the local ones, from 1.
            integer(int32), intent(in) :: cell
            !> The temperature's nodes, then the pressure's, in units of the unknowns.
            real(real64), intent(in) :: coefficients(:)
            !> \(w_q|\det J|\) of each quadrature point, and \(\partial\phi_i/\partial x_d\) at (d, i, q).
            real(real64), intent(in) :: measures(:)
            real(real64), intent(in) :: gradients(:, :, :)
            real(real64), intent(inout) :: flux(MAX_DIMENSION)
            logical, intent(inout) :: ok
        end subroutine compute_nodal_cell_flux

        !> Record a state the closure could not answer, unless one is recorded.
        pure module subroutine note_fault(self, slot, temperature, pressure)
            implicit none (type, external)
            class(type_closure_evaluator), intent(inout) :: self
            integer(int32), intent(in) :: slot
            real(real64), intent(in) :: temperature, pressure
        end subroutine note_fault

        !> Evaluate the closure at one side of a point of a face between cells.
        pure module subroutine evaluate_side(self, side, point, face, parts, with_tangents, state, ok)
            implicit none (type, external)
            class(type_closure_evaluator), intent(inout) :: self
            !> The side, the point of the face and the face, from 1.
            integer(int32), intent(in) :: side, point, face
            !> The values to evaluate beyond what the phase split gives, by `CLOSURE_*`.
            logical, intent(in) :: parts(CLOSURE_COUNT)
            logical, intent(in) :: with_tangents
            type(type_point_state), intent(inout) :: state
            logical, intent(inout) :: ok
        end subroutine evaluate_side

        !> Evaluate the closure at a state no field owns.
        pure module subroutine evaluate_free(self, slot, temperature, pressure, parts, with_tangents, values, slopes, ok)
            implicit none (type, external)
            class(type_closure_evaluator), intent(inout) :: self
            integer(int32), intent(in) :: slot
            real(real64), intent(in) :: temperature, pressure
            !> The values to evaluate beyond what the phase split gives, by `CLOSURE_*`.
            logical, intent(in) :: parts(CLOSURE_COUNT)
            logical, intent(in) :: with_tangents
            real(real64), intent(inout) :: values(CLOSURE_COUNT)
            real(real64), intent(inout) :: slopes(2, CLOSURE_SLOPES_COUNT)
            logical, intent(inout) :: ok
        end subroutine evaluate_free

        !> Read the accepted and older storage of a cell point; records a fault.
        pure module subroutine read_history(self, layout, state, ok)
            implicit none (type, external)
            class(type_closure_evaluator), intent(inout) :: self
            !> How the laws are discretised.
            class(type_law_layout), intent(in) :: layout
            type(type_point_state), intent(in) :: state
            logical, intent(inout) :: ok
        end subroutine read_history

        !> The BDF rate of what one law stores at a cell point; zero for a steady state.
        pure module function compute_point_rate(self, layout, law, state) result(rate)
            implicit none (type, external)
            class(type_closure_evaluator), intent(in) :: self
            !> How the laws are discretised.
            class(type_law_layout), intent(in) :: layout
            !> `tangent_pressure` or `tangent_temperature`.
            integer(int32), intent(in) :: law
            type(type_point_state), intent(in) :: state
            real(real64) :: rate
        end function compute_point_rate

        !> The step the next solve takes, s, and the BDF weight of the current storage.
        pure module subroutine get_step(self, dt, lead)
            implicit none (type, external)
            class(type_closure_evaluator), intent(in) :: self
            real(real64), intent(inout) :: dt, lead
        end subroutine get_step

        ! ---- type_integrands: the integrands ----

        !> The residual integrands of every field at one quadrature point.
        pure module subroutine compute_point_residual(self, layout, evaluator, cell, point, x, u, u_x, a, f0, f1, ok)
            implicit none (type, external)
            class(type_integrands), intent(in) :: self
            !> How the laws are discretised.
            class(type_law_layout), intent(in) :: layout
            !> The closure at the points.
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
        end subroutine compute_point_residual

        !> The Jacobian integrands of every pair of fields at one quadrature point.
        pure module subroutine compute_point_jacobian(self, layout, evaluator, cell, point, x, u, u_x, a, g0, g1, g2, g3, ok)
            implicit none (type, external)
            class(type_integrands), intent(in) :: self
            !> How the laws are discretised.
            class(type_law_layout), intent(in) :: layout
            !> The closure at the points.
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
        end subroutine compute_point_jacobian

        !> The resistance \(\mathbf K^{-1}\mathbf q_l/k_r\) of a nodal water flux at one vertex of a cell, over
        !> \(p_s\): the term its vertex quadrature integrates.
        pure module subroutine compute_vertex_residual(self, layout, evaluator, cell, point, x, u, u_x, a, f0, f1, ok)
            implicit none (type, external)
            class(type_integrands), intent(in) :: self
            !> How the laws are discretised.
            class(type_law_layout), intent(in) :: layout
            !> The closure at the points.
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
        end subroutine compute_vertex_residual

        !> The slopes of `compute_vertex_residual`.
        pure module subroutine compute_vertex_jacobian(self, layout, evaluator, cell, point, x, u, u_x, a, g0, g1, g2, g3, ok)
            implicit none (type, external)
            class(type_integrands), intent(in) :: self
            !> How the laws are discretised.
            class(type_law_layout), intent(in) :: layout
            !> The closure at the points.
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
        end subroutine compute_vertex_jacobian

        !> The boundary residual integrands of slot `boundary` at one face point.
        pure module subroutine compute_face_residual(self, layout, evaluator, conditions, boundary, x, normal, center, extent, u, &
                                                     u_x, a, f0, f1, ok)
            implicit none (type, external)
            class(type_integrands), intent(in) :: self
            !> How the laws are discretised.
            class(type_law_layout), intent(in) :: layout
            !> The closure at the points.
            class(type_closure_evaluator), intent(inout) :: evaluator
            !> The boundary conditions.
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
        end subroutine compute_face_residual

        !> The boundary Jacobian integrands of slot `boundary` at one face point.
        pure module subroutine compute_face_jacobian(self, layout, evaluator, conditions, boundary, x, normal, center, extent, u, &
                                                     u_x, a, g0, g1, g2, g3, ok)
            implicit none (type, external)
            class(type_integrands), intent(in) :: self
            !> How the laws are discretised.
            class(type_law_layout), intent(in) :: layout
            !> The closure at the points.
            class(type_closure_evaluator), intent(inout) :: evaluator
            !> The boundary conditions.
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
        end subroutine compute_face_jacobian

        !> The residual integrands at one point of a face between two cells.
        pure module subroutine compute_face_pair_residual(self, layout, evaluator, face, point, x, normal, centers, extent, u, &
                                                          u_x, a, f0, f1, ok)
            implicit none (type, external)
            class(type_integrands), intent(in) :: self
            !> How the laws are discretised.
            class(type_law_layout), intent(in) :: layout
            !> The closure at the points.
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
        end subroutine compute_face_pair_residual

        !> The Jacobian integrands at one point of a face between two cells.
        pure module subroutine compute_face_pair_jacobian(self, layout, evaluator, face, point, x, normal, centers, extent, u, &
                                                          u_x, a, g0, g1, g2, g3, ok)
            implicit none (type, external)
            class(type_integrands), intent(in) :: self
            !> How the laws are discretised.
            class(type_law_layout), intent(in) :: layout
            !> The closure at the points.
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
        end subroutine compute_face_pair_jacobian

        !> The residual integrands of a potential that is prescribed weakly, or of a flux through
        !> a face of a law whose flux is discontinuous, at one boundary point.
        pure module subroutine compute_face_weak_residual(self, layout, evaluator, conditions, slot, x, normal, center, extent, u, &
                                                          u_x, a, f0, f1, ok)
            implicit none (type, external)
            class(type_integrands), intent(in) :: self
            !> How the laws are discretised.
            class(type_law_layout), intent(in) :: layout
            !> The closure at the points.
            class(type_closure_evaluator), intent(inout) :: evaluator
            !> The boundary conditions.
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
        end subroutine compute_face_weak_residual

        !> The Jacobian of `compute_face_weak_residual`.
        pure module subroutine compute_face_weak_jacobian(self, layout, evaluator, conditions, slot, x, normal, center, extent, u, &
                                                          u_x, a, g0, g1, g2, g3, ok)
            implicit none (type, external)
            class(type_integrands), intent(in) :: self
            !> How the laws are discretised.
            class(type_law_layout), intent(in) :: layout
            !> The closure at the points.
            class(type_closure_evaluator), intent(inout) :: evaluator
            !> The boundary conditions.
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
        end subroutine compute_face_weak_jacobian
    end interface

contains

    !> \(\mathbf\Lambda\) from a row-major \(\mathbf\Lambda^{-1}\) of cells of `dimension`.
    pure function mobility_of(inverse_mobility, dimension) result(mobility)
        implicit none (type, external)
        real(real64), intent(in) :: inverse_mobility(MAX_DIMENSION*MAX_DIMENSION)
        integer(int32), intent(in) :: dimension
        real(real64) :: mobility(MAX_DIMENSION, MAX_DIMENSION)

        real(real64) :: adjugate(MAX_DIMENSION, MAX_DIMENSION), determinant

        call compute_adjugate(reshape(inverse_mobility, [MAX_DIMENSION, MAX_DIMENSION]), dimension, adjugate, determinant)
        mobility = 0.0_real64
        mobility(:dimension, :dimension) = adjugate(:dimension, :dimension)/determinant
    end function mobility_of

    !> The adjugate and the determinant of the block of a matrix up to `dimension`.
    !>
    !> By the cofactors of the matrix with a unit block past it, so the adjugate holds
    !> the determinant there and \(A_{33}\) is the leading minor of order two.
    pure subroutine compute_adjugate(matrix, dimension, adjugate, determinant)
        implicit none (type, external)
        real(real64), intent(in) :: matrix(MAX_DIMENSION, MAX_DIMENSION)
        integer(int32), intent(in) :: dimension
        real(real64), intent(inout) :: adjugate(MAX_DIMENSION, MAX_DIMENSION)
        real(real64), intent(inout) :: determinant

        real(real64) :: m(MAX_DIMENSION, MAX_DIMENSION)
        integer(int32) :: d

        m = matrix
        do d = dimension + 1, MAX_DIMENSION
            m(d, :) = 0.0_real64
            m(:, d) = 0.0_real64
            m(d, d) = 1.0_real64
        end do
        adjugate(1, 1) = m(2, 2)*m(3, 3) - m(2, 3)*m(3, 2)
        adjugate(1, 2) = -(m(1, 2)*m(3, 3) - m(1, 3)*m(3, 2))
        adjugate(1, 3) = m(1, 2)*m(2, 3) - m(1, 3)*m(2, 2)
        adjugate(2, 1) = -(m(2, 1)*m(3, 3) - m(2, 3)*m(3, 1))
        adjugate(2, 2) = m(1, 1)*m(3, 3) - m(1, 3)*m(3, 1)
        adjugate(2, 3) = -(m(1, 1)*m(2, 3) - m(1, 3)*m(2, 1))
        adjugate(3, 1) = m(2, 1)*m(3, 2) - m(2, 2)*m(3, 1)
        adjugate(3, 2) = -(m(1, 1)*m(3, 2) - m(1, 2)*m(3, 1))
        adjugate(3, 3) = m(1, 1)*m(2, 2) - m(1, 2)*m(2, 1)
        determinant = m(1, 1)*adjugate(1, 1) + m(1, 2)*adjugate(2, 1) + m(1, 3)*adjugate(3, 1)
    end subroutine compute_adjugate

    !> The law whose potential, or whose face unknown, one component is.
    pure function law_of(forms, component) result(law)
        implicit none (type, external)
        type(type_law_form), intent(in) :: forms(2)
        integer(int32), intent(in) :: component
        integer(int32) :: law

        law = tangent_pressure
        if (component == forms(tangent_temperature)%potential .or. component == forms(tangent_temperature)%face) then
            law = tangent_temperature
        end if
    end function law_of

    !> \(q_\mathrm{out}\,s_\mathrm{row}\) of a face slot at its face unknown, and its slope in it:
    !> the outflow of an inflow condition, or the potential flux of a seepage face.
    pure subroutine compute_face_condition(conditions, slot, kind, unknown, row, slope)
        implicit none (type, external)
        class(type_boundary_terms), intent(inout) :: conditions
        integer(int32), intent(in) :: slot
        integer(int32), intent(in) :: kind
        real(real64), intent(in) :: unknown
        real(real64), intent(inout) :: row
        real(real64), intent(inout) :: slope

        slope = 0.0_real64
        if (kind == SLOT_FACE_INFLOW) then
            call conditions%compute_inflow(slot, unknown, row, slope)
        else
            call conditions%compute_seepage_flux(slot, row)
        end if
    end subroutine compute_face_condition

    !> Give the gradient of a discontinuous temperature: the one its flux conducts down.
    pure subroutine set_conducted_gradient(heat, state)
        implicit none (type, external)
        type(type_law_form), intent(in) :: heat
        type(type_point_state), intent(inout) :: state

        if (heat%flux > 0 .and. heat%gradient == 0) then
            state%gradients(:, tangent_temperature) = -state%fluxes(:, tangent_temperature)/state%values(CLOSURE_THERMAL)
        end if
    end subroutine set_conducted_gradient

    !> Components of the state of one side of a face of `length` components.
    pure function side_stride(forms, length, num_sides) result(stride)
        implicit none (type, external)
        type(type_law_form), intent(in) :: forms(2)
        integer(int32), intent(in) :: length
        integer(int32), intent(in) :: num_sides
        integer(int32) :: stride

        stride = length
        ! Every face field has a component where a hybridized law puts unknowns on the face.
        if (num_sides == 2 .and. any(forms%jump == JUMP_HYBRID)) stride = length - count(forms%face > 0)
        stride = stride/num_sides
    end function side_stride

    !> Add the numbers per cell to the potentials they are the sums with, of one cell or of two.
    pure subroutine fold_potentials(forms, num_sides, u)
        implicit none (type, external)
        type(type_law_form), intent(in) :: forms(2)
        integer(int32), intent(in) :: num_sides
        real(real64), intent(inout) :: u(:)

        integer(int32) :: law, side, shift

        do side = 1, num_sides
            shift = (side - 1)*side_stride(forms, size(u, kind=int32), num_sides)
            do law = 1, size(forms, kind=int32)
                if (forms(law)%constant == 0) cycle
                u(forms(law)%potential + shift) = u(forms(law)%potential + shift) + u(forms(law)%constant + shift)
            end do
        end do
    end subroutine fold_potentials

    !> Test the rows of the potentials with the numbers per cell too, whose gradient is zero.
    pure subroutine unfold_rows(forms, num_sides, f0)
        implicit none (type, external)
        type(type_law_form), intent(in) :: forms(2)
        integer(int32), intent(in) :: num_sides
        real(real64), intent(inout) :: f0(:)

        integer(int32) :: law, side, shift

        do side = 1, num_sides
            shift = (side - 1)*side_stride(forms, size(f0, kind=int32), num_sides)
            do law = 1, size(forms, kind=int32)
                if (forms(law)%constant > 0) f0(forms(law)%constant + shift) = f0(forms(law)%potential + shift)
            end do
        end do
    end subroutine unfold_rows

    !> The slopes of `unfold_rows`, and those in the numbers per cell.
    pure subroutine unfold_slopes(forms, num_sides, g0, g1, g2)
        implicit none (type, external)
        type(type_law_form), intent(in) :: forms(2)
        integer(int32), intent(in) :: num_sides
        real(real64), intent(inout) :: g0(:, :)
        real(real64), intent(inout) :: g1(:, :, :)
        real(real64), intent(inout) :: g2(:, :, :)

        integer(int32) :: law, side, shift, i, c

        do side = 1, num_sides
            shift = (side - 1)*side_stride(forms, size(g0, 1, kind=int32), num_sides)
            do law = 1, size(forms, kind=int32)
                if (forms(law)%constant == 0) cycle
                i = forms(law)%potential + shift
                c = forms(law)%constant + shift
                g0(c, :) = g0(i, :)
                g1(:, c, :) = g1(:, i, :)
            end do
        end do
        do side = 1, num_sides
            shift = (side - 1)*side_stride(forms, size(g0, 1, kind=int32), num_sides)
            do law = 1, size(forms, kind=int32)
                if (forms(law)%constant == 0) cycle
                i = forms(law)%potential + shift
                c = forms(law)%constant + shift
                g0(:, c) = g0(:, i)
                g2(:, :, c) = g2(:, :, i)
            end do
        end do
    end subroutine unfold_slopes

    !> Add the slopes of the resistance \(\mathbf K^{-1}\mathbf q/a\) of a mixed pair over \(\varphi_s\) to its
    !> flux rows: in the flux, and through \(\partial_w(1/a)=-\partial_w\ln a/a\) in the potentials.
    pure subroutine add_resistance_slopes(layout, law, state, values, g0)
        implicit none (type, external)
        class(type_law_layout), intent(in) :: layout
        integer(int32), intent(in) :: law
        type(type_point_state), intent(in) :: state
        type(type_point_law), intent(in) :: values
        real(real64), intent(inout) :: g0(:, :)

        real(real64) :: response(MAX_DIMENSION)
        integer(int32) :: w, d, j, last

        associate (form => layout%forms(law), n => layout%dimension)
            last = form%flux + n - 1
            response = -apply_tensor(values%tensor/values%coefficient, state%fluxes(:, law))/form%potential_scale
            do w = 1, size(layout%forms, kind=int32)
                j = layout%forms(w)%potential
                if (j == 0) cycle
                g0(form%flux:last, j) = values%coefficient_slopes(w)*layout%forms(w)%potential_scale*response(:n)
            end do
            do d = 1, n
                g0(form%flux:last, form%flux + d - 1) = values%tensor(:n, d)/values%coefficient*form%flux_scale/form%potential_scale
            end do
        end associate
    end subroutine add_resistance_slopes

    !> \(\mathbf A\mathbf v\).
    pure function apply_tensor(tensor, vector) result(product)
        implicit none (type, external)
        real(real64), intent(in) :: tensor(MAX_DIMENSION, MAX_DIMENSION)
        real(real64), intent(in) :: vector(MAX_DIMENSION)
        real(real64) :: product(MAX_DIMENSION)

        integer(int32) :: d

        product = 0.0_real64
        do d = 1, MAX_DIMENSION
            product = product + tensor(:, d)*vector(d)
        end do
    end function apply_tensor

end module physics_governing_weak_form
