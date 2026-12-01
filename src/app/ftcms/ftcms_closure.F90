#include <petsc/finclude/petscsys.h>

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
!> freezing closure rather than a second statement of it. Nothing here restates a retention curve, a freezing curve, an impedance
!> law or a storage formula.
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
!> ## Ownership
!>
!> The governing models, the material table, every per-point history and the
!> boundary conditions are components of one `type_ftcms_physics`, which the
!> engine owns. The engine's own cell and face loops hand that object to the
!> integrands, so nothing here is module state: two solvers hold two closures.
!>
!> ## Repetition
!>
!> Every quadrature point, and every node of a nodal pressure, owns one
!> `type_closure_point`: the state published there and what was evaluated of it.
!> A state is published once, and each part of the response (flow, stored water,
!> enthalpy, heat conduction, carried heat) is evaluated once and only when an
!> equation reads it, so the Jacobian continues from the split its residual
!> solved and adds the tangents. A point forgets its state when it is asked for
!> another one. The stored water and enthalpy of the accepted states a BDF rate
!> differences are kept per quadrature point and shifted when a step is accepted.
module app_ftcms_closure
    use, intrinsic :: iso_fortran_env, only: int32, int64, real64
    use, intrinsic :: iso_c_binding, only: c_double, c_int, c_int32_t, c_ptr, c_null_ptr
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    use :: core_physical_constants, only:gravity_acceleration
    use :: module_core, only:type_state, type_config_hcf, type_config_bc
    use :: module_input, only:type_input, input_translator
    use :: constitutive_constants, only:celsius_to_kelvin, tangent_pressure, tangent_temperature, &
        rh_gas_constant => universal_gas_constant, rh_molar_mass_water => molar_mass_water, &
        rh_reference_water_density => reference_water_density
    use :: physics_governing_thermal, only:type_thermal
    use :: physics_governing_hydraulic, only:type_hydraulic
    use :: module_boundary, only:type_bc_manager, type_bc_result, BC_DATA_SIZE
    use :: governing_atmosphere, only:type_assimilation_controller
    use :: core_interop_petscfe_volume, only:abst_point_physics, type_face_assembler
    use :: core_constants_ids, only: PHYSICS_TYPES_COUNT
    use :: app_ftcms_darcy, only:PLANE_DIMENSION
    implicit none (type, external)
    private

    public :: type_ftcms_physics

    ! Auxiliary fields, in the order PETSc numbers them from one.
    integer(int32), parameter, public :: AUX_INVERSE_MOBILITY = 1 !< Saturated inverse mobility, row major, P0.
    integer(int32), parameter, public :: AUX_MATERIAL = 2         !< Slot in the closure's material table, P0.
    integer(int32), parameter, public :: AUX_SOURCE = 3           !< Water source, 1/s, P0.
    integer(int32), parameter, public :: AUX_TEMPERATURE_OLD = 4  !< Accepted temperature, C.
    integer(int32), parameter, public :: AUX_PRESSURE_OLD = 5     !< Accepted pore pressure, Pa.
    integer(int32), parameter, public :: AUX_TEMPERATURE_OLDER = 6 !< Temperature before the accepted one, C.
    integer(int32), parameter, public :: AUX_PRESSURE_OLDER = 7    !< Pore pressure before the accepted one, Pa.
    integer(int32), parameter, public :: NUM_AUX_FIELDS = 7

    ! The same fields as components of the interpolated auxiliary vector `a`.
    integer(int32), parameter :: A_INVERSE_MOBILITY = 1
    integer(int32), parameter :: A_MATERIAL = A_INVERSE_MOBILITY + PLANE_DIMENSION*PLANE_DIMENSION
    integer(int32), parameter :: A_SOURCE = A_MATERIAL + 1
    integer(int32), parameter :: A_TEMPERATURE_OLD = A_SOURCE + 1
    integer(int32), parameter :: A_PRESSURE_OLD = A_TEMPERATURE_OLD + 1
    integer(int32), parameter :: A_TEMPERATURE_OLDER = A_PRESSURE_OLD + 1
    integer(int32), parameter :: A_PRESSURE_OLDER = A_TEMPERATURE_OLDER + 1

    !> How many (equation, boundary) pairs one run may register.
    integer(int32), parameter, public :: MAX_BOUNDARY_SLOTS = 64

    ! What a boundary slot does to the weak form.
    integer(int32), parameter, public :: SLOT_ESSENTIAL_POTENTIAL = 1 !< Prescribed potential, essential.
    integer(int32), parameter, public :: SLOT_ESSENTIAL_FLUX = 2      !< Prescribed normal flux of an H(div) field.
    integer(int32), parameter, public :: SLOT_INFLOW = 3              !< Inflow on a potential row, natural.
    integer(int32), parameter, public :: SLOT_POTENTIAL = 4           !< Prescribed potential on a flux row, natural.
    integer(int32), parameter, public :: SLOT_SEEPAGE = 5             !< Potential flux of a seepage face, natural.

    !> The largest number of nodes of a cell, and of quadrature points.
    integer(int32), parameter :: MAX_NODES = 4
    integer(int32), parameter :: MAX_QUADRATURE_POINTS = 32

    !> Installation probe pressure, Pa; not a conductivity normalisation state.
    real(real64), parameter :: REFERENCE_PRESSURE = 0.0_real64
    !> Installation probe temperature, C. No unfrozen-state guarantee is assumed.
    real(real64), parameter :: REFERENCE_TEMPERATURE = 20.0_real64
    !> Relative departure from isotropy a thermal conductivity tensor may carry.
    real(real64), parameter :: ISOTROPY_TOLERANCE = 1.0e-12_real64

    ! The parts of a response, each evaluated on its own.
    integer(int32), parameter :: PART_FLOW = 1     !< \(k_r\), with \(\ln k_r\)'s tangents.
    integer(int32), parameter :: PART_WATER = 2    !< \(W\).
    integer(int32), parameter :: PART_ENTHALPY = 3 !< \(U\).
    integer(int32), parameter :: PART_HEAT = 4     !< \(\lambda\).
    integer(int32), parameter :: PART_CARRIED = 5  !< \(\rho_wc_w\).
    integer(int32), parameter :: NUM_PARTS = 5
    logical, parameter :: ALL_PARTS(NUM_PARTS) = .true.
    logical, parameter :: NO_PARTS(NUM_PARTS) = .false.

    !> What one cell's state is, at one \((T,p_w)\).
    type :: type_closure_response
        private
        !> \(W\), total stored water per unit bulk volume, dimensionless.
        real(real64) :: stored_water = 0.0_real64
        !> \(U\), enthalpy density, J/m3.
        real(real64) :: enthalpy = 0.0_real64
        !> \(p_l=-\psi_{\mathrm{eff}}\), the pressure the liquid flux follows, Pa.
        real(real64) :: liquid_pressure = 0.0_real64
        !> \(k_r\), relative conductivity, dimensionless and positive.
        real(real64) :: relative_conductivity = 0.0_real64
        !> \(\lambda\), bulk thermal conductivity, W/(m K): the scalar of an
        !> isotropic tensor, which the closure refuses to report otherwise.
        real(real64) :: thermal_conductivity = 0.0_real64
        !> \(\theta_w\), liquid water content.
        real(real64) :: liquid_content = 0.0_real64
        !> \(\theta_i\), ice content.
        real(real64) :: ice_content = 0.0_real64
        !> \(\theta_v\), vapour content.
        real(real64) :: vapor_content = 0.0_real64
        !> \(\rho_w c_w\), J/(m3 K): what a unit of liquid flux carries per kelvin.
        real(real64) :: liquid_heat_capacity = 0.0_real64
        !> \(\partial p_l/\partial p_w\) and \(\partial p_l/\partial T\), from the
        !> same phase split.
        real(real64) :: liquid_dpressure = 0.0_real64
        real(real64) :: liquid_dtemperature = 0.0_real64
    end type type_closure_response

    !> The tangents of that state in both unknowns.
    type :: type_closure_tangents
        private
        !> \(\partial W/\partial p_w\), 1/Pa.
        real(real64) :: dwater_dpressure = 0.0_real64
        !> \(\partial W/\partial T\), 1/K.
        real(real64) :: dwater_dtemperature = 0.0_real64
        !> \(\partial U/\partial T\), the apparent heat capacity, J/(m3 K).
        real(real64) :: denthalpy_dtemperature = 0.0_real64
        !> \(\partial U/\partial p_w\), J/(m3 Pa).
        real(real64) :: denthalpy_dpressure = 0.0_real64
        !> \(\partial p_l/\partial p_w\), dimensionless.
        real(real64) :: dliquid_dpressure = 0.0_real64
        !> \(\partial p_l/\partial T\), Pa/K.
        real(real64) :: dliquid_dtemperature = 0.0_real64
        !> \(\partial\ln k_r/\partial p_w\), 1/Pa.
        real(real64) :: dlog_conductivity_dpressure = 0.0_real64
        !> \(\partial\ln k_r/\partial T\), 1/K.
        real(real64) :: dlog_conductivity_dtemperature = 0.0_real64
        !> \(\partial\lambda/\partial p_w\), W/(m K Pa).
        real(real64) :: dthermal_dpressure = 0.0_real64
        !> \(\partial\lambda/\partial T\), W/(m K K).
        real(real64) :: dthermal_dtemperature = 0.0_real64
    end type type_closure_tangents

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
        !> The parts evaluated at the published state, and those with their tangents.
        logical :: has_value(NUM_PARTS) = .false.
        logical :: has_tangent(NUM_PARTS) = .false.
        type(type_closure_response) :: response
        type(type_closure_tangents) :: tangents
    end type type_closure_point

    !> The governing models of a run and the material table they are evaluated for.
    type :: type_closure
        private
        type(type_hydraulic) :: hydraulic
        type(type_thermal) :: thermal
        !> The "Cell Sets" value of each slot's material.
        integer(int32), allocatable :: material_ids(:)
        !> The porosity of each slot.
        real(real64), allocatable :: porosity(:)
        !> The saturated hydraulic conductivity of each slot, m/s.
        real(real64), allocatable :: saturated_conductivity(:)
        !> Evaluations asked for without and with tangents, and phase splits solved.
        integer(int64) :: evaluations = 0_int64
        integer(int64) :: tangent_evaluations = 0_int64
        integer(int64) :: publications = 0_int64
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_closure
        procedure, public, pass(self) :: destroy => destroy_closure
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: evaluate => evaluate_closure
        procedure, private, pass(self) :: publish => publish_closure_state
        procedure, private, pass(self) :: evaluate_flow
        procedure, private, pass(self) :: evaluate_water
        procedure, private, pass(self) :: evaluate_enthalpy
        procedure, private, pass(self) :: evaluate_heat
        procedure, private, pass(self) :: evaluate_carried_heat
        ! ---- Getter ----
        procedure, public, pass(self) :: get_saturated_conductivity
        procedure, public, pass(self) :: get_work => get_closure_work
        procedure, public, pass(self) :: get_num_materials
    end type type_closure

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
        !> Gradients of the temperature unknown and of the pressure unknown, in their units per m.
        real(real64) :: temperature_unknown_gradient(PLANE_DIMENSION) = 0.0_real64
        real(real64) :: pressure_unknown_gradient(PLANE_DIMENSION) = 0.0_real64
        !> The flux unknown and its divergence, in its unit and its unit per m.
        real(real64) :: flux_unknown(PLANE_DIMENSION) = 0.0_real64
        real(real64) :: flux_unknown_divergence = 0.0_real64
        !> Saturated inverse mobility, row major, and the water source, 1/s.
        real(real64) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION) = 0.0_real64
        real(real64) :: source = 0.0_real64
        !> The accepted states the BDF rate differences.
        real(real64) :: temperature_old = 0.0_real64
        real(real64) :: pressure_old = 0.0_real64
        real(real64) :: temperature_older = 0.0_real64
        real(real64) :: pressure_older = 0.0_real64
        !> The closure at the point, and its tangents when a Jacobian asks for them.
        type(type_closure_response) :: response
        type(type_closure_tangents) :: tangents
    end type type_point_state

    !> The liquid flux at one point and its slopes.
    type :: type_advection_point
        private
        !> \(C_l\), J/(m3 K).
        real(real64) :: capacity = 0.0_real64
        !> \(\nabla T\), K/m, and \(\mathbf q_l\), m/s.
        real(real64) :: temperature_gradient(PLANE_DIMENSION) = 0.0_real64
        real(real64) :: flux(PLANE_DIMENSION) = 0.0_real64
        !> \(\partial q_i/\partial(\nabla T)_d\) and \(\partial q_i/\partial(\nabla p_w)_d\).
        real(real64) :: dflux_dtemperature_gradient(PLANE_DIMENSION, PLANE_DIMENSION) = 0.0_real64
        real(real64) :: dflux_dpressure_gradient(PLANE_DIMENSION, PLANE_DIMENSION) = 0.0_real64
    end type type_advection_point

    !> One registered boundary condition.
    type :: type_boundary_slot
        private
        !> This slot's own number, so a callback context leads back to it.
        integer(int32) :: slot = 0
        !> `SLOT_*`: what the condition does to the weak form.
        integer(int32) :: kind = 0
        !> `PHYSICS_TYPES` id of the equation the condition belongs to.
        integer(int32) :: physics_id = 0
        !> Index of the condition in that equation's manager.
        integer(int32) :: condition = 0
        !> Zero-based field number the condition reads its unknown from, and the
        !> component of the state vector it starts at, from 1.
        integer(int32) :: field = -1
        integer(int32) :: component = 0
        !> Physical value of the unknown per unit of it.
        real(real64) :: unknown_scale = 1.0_real64
        !> What the physical inflow is multiplied by in the residual row.
        real(real64) :: row_scale = 1.0_real64
        !> The label and value whose faces the condition holds on.
        character(len=32) :: label = ""
        integer(int32) :: label_value = 0
        !> The physics that owns the slot, for an essential callback's context.
        type(c_ptr) :: owner = c_null_ptr
        !> End points and outward unit normals of the slot's local facets, for an
        !> essential normal flux: PETSc's point callbacks carry no normal.
        real(real64), allocatable :: starts(:, :)
        real(real64), allocatable :: ends(:, :)
        real(real64), allocatable :: normals(:, :)
    end type type_boundary_slot

    !> A nodal Lagrange pressure's Darcy term and the reference basis it is integrated with.
    type :: type_nodal_flux
        private
        logical :: active = .false.
        !> The DMs and the local auxiliary vector the flux reads, as C handles.
        type(c_ptr) :: dm = c_null_ptr
        type(c_ptr) :: aux_dm = c_null_ptr
        type(c_ptr) :: auxiliary = c_null_ptr
        !> Basis functions per field and quadrature points per cell.
        integer(int32) :: num_basis = 0
        integer(int32) :: num_points = 0
        !> Reference quadrature weights, basis values at (i, q) and reference gradients at (e, i, q).
        real(real64), allocatable :: weights(:)
        real(real64), allocatable :: values(:, :)
        real(real64), allocatable :: gradients(:, :, :)
        !> PETSc's number of the first local cell.
        integer(int32) :: first_cell = 0
        !> Material slot of each cell, and the closure point of each of its nodes at (i, cell).
        integer(int32), allocatable :: slot(:)
        integer(int32), allocatable :: node(:, :)
        !> \(K_{ji}\) at (j, i, cell) and \(b_j\) at (j, cell).
        real(real64), allocatable :: matrix(:, :, :)
        real(real64), allocatable :: load(:, :)
        !> The closure at every (material slot, vertex) a cell holds.
        type(type_closure_point), allocatable :: nodes(:)
    end type type_nodal_flux

    !> The weak form of the heat and water equations, with everything it evaluates.
    !>
    !> Volume integrands for `type_volume_assembler`, boundary integrands for
    !> `type_face_assembler`, the essential callbacks PETSc evaluates the
    !> constrained values with, and the nodal Darcy term of a `nodal` water field.
    type, extends(abst_point_physics) :: type_ftcms_physics
        private
        type(type_closure) :: closure
        ! ---- Layout ----
        !> Component of the state vector of T, of the first flux component and of
        !> p_w, from 1; zero for a field the run does not solve.
        integer(int32) :: temperature_component = 0
        integer(int32) :: flux_component = 0
        integer(int32) :: pressure_component = 0
        !> The first component of each zero-based field number; zero for none.
        integer(int32) :: field_offset(0:2) = 0
        !> Whether heat is carried by the liquid.
        logical :: heat_advection = .false.
        !> Whether the Darcy term of a Lagrange pressure is the nodal one.
        logical :: nodal_layout = .false.
        !> The parts a quadrature point reads, and those its storage history reads.
        logical :: point_parts(NUM_PARTS) = .false.
        logical :: history_parts(NUM_PARTS) = .false.
        ! ---- Scales and constants ----
        real(real64) :: dt = 0.0_real64                 !< Time step, s.
        real(real64) :: flux_scale = 1.0_real64         !< Flux unit of the unknown, m/s.
        real(real64) :: pressure_scale = 1.0_real64     !< Pressure unit of the unknown, Pa.
        real(real64) :: length_scale = 1.0_real64       !< Length the conservation row is scaled by, m.
        real(real64) :: density = 1000.0_real64        !< Reference liquid density, kg/m3.
        real(real64) :: gravity(PLANE_DIMENSION) = 0.0_real64 !< Gravity in the intrinsic plane, m/s2.
        real(real64) :: temperature_scale = 1.0_real64  !< Temperature unit of the unknown, K.
        real(real64) :: thermal_scale = 1.0_real64      !< The heat row's divisor, W/m3.
        real(real64) :: fixed_temperature = 0.0_real64  !< Temperature of a run without a heat equation, C.
        real(real64) :: fixed_pressure = 0.0_real64     !< Pore pressure of a run without a water equation, Pa.
        !> BDF weights of the current, accepted and older storage: the rate is
        !> (c0 X + c1 X^n + c2 X^(n-1))/dt, so backward Euler is (1, -1, 0).
        real(real64) :: bdf(3) = [1.0_real64, -1.0_real64, 0.0_real64]
        ! ---- Points ----
        !> The closure at every quadrature point, at (q, cell).
        type(type_closure_point), allocatable :: points(:, :)
        !> The closure at a point no field owns: output, a boundary, an offset state.
        type(type_closure_point) :: free_point
        ! ---- History ----
        !> \(W\) and \(U\) at the accepted and older states of every point, at (q, cell).
        real(real64), allocatable :: accepted_water(:, :)
        real(real64), allocatable :: accepted_enthalpy(:, :)
        real(real64), allocatable :: older_water(:, :)
        real(real64), allocatable :: older_enthalpy(:, :)
        !> Whether the accepted and older storage of a point is known, at (q, cell).
        logical, allocatable :: accepted_known(:, :)
        logical, allocatable :: older_known(:, :)
        ! ---- Fault ----
        !> The first state the closure could not answer since the last clear.
        logical :: fault = .false.
        integer(int32) :: fault_slot = 0
        real(real64) :: fault_temperature = 0.0_real64
        real(real64) :: fault_pressure = 0.0_real64
        ! ---- Boundary conditions ----
        type(type_bc_manager) :: managers(PHYSICS_TYPES_COUNT)
        type(type_boundary_slot) :: slots(MAX_BOUNDARY_SLOTS)
        integer(int32) :: num_slots = 0
        !> Time of the state being solved for, s: PETSc hands SNES callbacks no time.
        real(real64) :: time = 0.0_real64
        ! ---- Nodal flux ----
        type(type_nodal_flux) :: nodal
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_physics
        procedure, public, pass(self) :: destroy => destroy_physics
        procedure, public, pass(self) :: allocate_points
        procedure, public, pass(self) :: install_boundary_conditions
        procedure, public, pass(self) :: install_nodal_flux
        ! ---- Setter ----
        procedure, public, pass(self) :: set_layout
        procedure, public, pass(self) :: set_scales
        procedure, public, pass(self) :: set_step
        procedure, public, pass(self) :: set_time
        procedure, public, pass(self) :: add_boundary_slot
        procedure, public, pass(self) :: set_facets
        procedure, public, pass(self) :: register_essential
        procedure, public, pass(self) :: register_closed_boundary
        procedure, public, pass(self) :: shift_storage_history
        procedure, public, pass(self) :: clear_fault
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: compute_point_residual
        procedure, public, pass(self) :: compute_point_jacobian
        procedure, public, pass(self) :: compute_face_residual
        procedure, public, pass(self) :: compute_face_jacobian
        procedure, public, pass(self) :: compute_boundary_residual
        procedure, public, pass(self) :: compute_boundary_jacobian
        procedure, public, pass(self) :: add_cell_residual
        procedure, public, pass(self) :: add_cell_jacobian
        procedure, public, pass(self) :: compute_darcy_flux
        procedure, public, pass(self) :: compute_nodal_cell_flux
        procedure, public, pass(self) :: describe_state
        procedure, public, pass(self) :: assimilate
        procedure, private, pass(self) :: read_point
        procedure, private, pass(self) :: evaluate_point
        procedure, private, pass(self) :: read_history
        procedure, private, pass(self) :: storage_rate
        procedure, private, pass(self) :: note_fault
        procedure, private, pass(self) :: add_mixed_residual
        procedure, private, pass(self) :: add_mixed_jacobian
        procedure, private, pass(self) :: add_lagrange_residual
        procedure, private, pass(self) :: add_lagrange_jacobian
        procedure, private, pass(self) :: add_advection_residual
        procedure, private, pass(self) :: add_advection_jacobian
        procedure, private, pass(self) :: evaluate_slot
        ! ---- Getter ----
        procedure, public, pass(self) :: has_fault
        procedure, public, pass(self) :: get_fault
        procedure, public, pass(self) :: get_work
        procedure, public, pass(self) :: get_saturated_conductivity => get_physics_saturated_conductivity
        procedure, public, pass(self) :: get_boundary_count
        procedure, public, pass(self) :: get_boundary_id
        procedure, public, pass(self) :: get_boundary_data
        procedure, public, pass(self) :: is_natural
    end type type_ftcms_physics

    interface
        ! ---- ftcms_kernels: lifecycle, setters and the volume integrands ----

        !> Build the closure of every material, in slot order. Fails by `error stop`
        !> as `type_closure%initialize` does.
        module subroutine initialize_physics(self, input, ids, porosities)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
            !> The project input the governing models are built from.
            type(type_input), intent(in) :: input
            !> The "Cell Sets" value of each material, in slot order.
            integer(int32), intent(in) :: ids(:)
            !> The porosity of each material, in slot order.
            real(real64), intent(in) :: porosities(:)
        end subroutine initialize_physics

        !> Release the closure, the history and every boundary condition. Costs \(O(1)\) per slot.
        module subroutine destroy_physics(self)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
        end subroutine destroy_physics

        !> Size the per-point closure and storage history to the assembly. \(O(N_q N_K)\) memory.
        module subroutine allocate_points(self, num_points, num_cells)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
            !> Quadrature points per cell.
            integer(int32), intent(in) :: num_points
            !> Local cells.
            integer(int32), intent(in) :: num_cells
        end subroutine allocate_points

        !> Name the fields of the state, as zero-based field numbers, -1 when absent.
        !>
        !> The fields are numbered as the DS numbers them; a temperature and a
        !> pressure carry one component and a flux `PLANE_DIMENSION`.
        module subroutine set_layout(self, temperature_field, flux_field, pressure_field, heat_advection, nodal)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
            integer(int32), intent(in) :: temperature_field
            integer(int32), intent(in) :: flux_field
            integer(int32), intent(in) :: pressure_field
            !> Whether heat is carried by the liquid.
            logical, intent(in) :: heat_advection
            !> Whether a Lagrange pressure's Darcy term is the nodal one.
            logical, intent(in) :: nodal
        end subroutine set_layout

        !> Set the units of the unknowns and rows and the run's physical constants.
        module subroutine set_scales(self, flux_scale, pressure_scale, length_scale, temperature_scale, thermal_scale, &
                                     density, gravity, fixed_temperature, fixed_pressure)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
            real(real64), intent(in) :: flux_scale, pressure_scale, length_scale, temperature_scale, thermal_scale
            real(real64), intent(in) :: density
            real(real64), intent(in) :: gravity(PLANE_DIMENSION)
            real(real64), intent(in) :: fixed_temperature, fixed_pressure
        end subroutine set_scales

        !> Set the step the next solve takes and its BDF weights.
        module subroutine set_step(self, dt, bdf)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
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
            class(type_ftcms_physics), intent(inout) :: self
        end subroutine shift_storage_history

        !> Forget any closure fault a previous trial recorded.
        module subroutine clear_fault(self)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
        end subroutine clear_fault

        !> Whether an integrand could not evaluate the closure since the last clear.
        module function has_fault(self) result(recorded)
            implicit none (type, external)
            class(type_ftcms_physics), intent(in) :: self
            logical :: recorded
        end function has_fault

        !> What the recorded fault was; slot zero when none was recorded.
        module subroutine get_fault(self, slot, temperature, pressure)
            implicit none (type, external)
            class(type_ftcms_physics), intent(in) :: self
            integer(int32), intent(inout) :: slot
            real(real64), intent(inout) :: temperature, pressure
        end subroutine get_fault

        !> Record the first state the closure could not answer.
        module subroutine note_fault(self, slot, temperature, pressure)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
            integer(int32), intent(in) :: slot
            real(real64), intent(in) :: temperature, pressure
        end subroutine note_fault

        !> How much constitutive work the run did, on this rank.
        module subroutine get_work(self, evaluations, tangent_evaluations, publications)
            implicit none (type, external)
            class(type_ftcms_physics), intent(in) :: self
            !> Evaluations asked for a value, and for a value and its tangents.
            integer(int64), intent(inout) :: evaluations, tangent_evaluations
            !> Phase splits solved.
            integer(int64), intent(inout) :: publications
        end subroutine get_work

        !> The saturated hydraulic conductivity of one slot, m/s.
        module function get_physics_saturated_conductivity(self, slot) result(value)
            implicit none (type, external)
            class(type_ftcms_physics), intent(in) :: self
            integer(int32), intent(in) :: slot
            real(real64) :: value
        end function get_physics_saturated_conductivity

        !> What the closure gives at one state, for output.
        !>
        !> `values` is \(\theta_w\), \(\theta_i\), \(\theta_v\), \(\lambda\),
        !> \(\partial U/\partial T\) and \(k_r K_s\). Fails with `ok = .false.`.
        module subroutine describe_state(self, slot, temperature, pressure, values, ok)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
            integer(int32), intent(in) :: slot
            real(real64), intent(in) :: temperature, pressure
            real(real64), intent(inout) :: values(6)
            logical, intent(inout) :: ok
        end subroutine describe_state

        !> The residual integrands of every field at one quadrature point.
        module subroutine compute_point_residual(self, cell, point, x, u, u_x, a, f0, f1, ok)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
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
            class(type_ftcms_physics), intent(inout) :: self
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
            class(type_ftcms_physics), intent(in) :: self
            integer(int32), intent(in) :: cell
            integer(int32), intent(in) :: point
            real(real64), intent(in) :: u(:)
            real(real64), intent(in) :: u_x(:, :)
            real(real64), intent(in) :: a(:)
            type(type_point_state), intent(inout) :: state
        end subroutine read_point

        !> Evaluate the closure at a point, with its tangents when asked; records a fault.
        module subroutine evaluate_point(self, state, with_tangents, ok)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
            type(type_point_state), intent(inout) :: state
            logical, intent(in) :: with_tangents
            logical, intent(inout) :: ok
        end subroutine evaluate_point

        !> Make the stored water and enthalpy of the accepted states known at a point.
        !>
        !> Call before the point's own state is evaluated: the point still holds
        !> the accepted state then, when the step that was accepted ended on it.
        !> Records a fault and fails with `ok = .false.` when the closure cannot
        !> answer at a history state.
        module subroutine read_history(self, state, ok)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
            type(type_point_state), intent(in) :: state
            logical, intent(inout) :: ok
        end subroutine read_history

        !> \((c_0X+c_1X^n+c_2X^{n-1})/\Delta t\) of the stored water or enthalpy at a point.
        module function storage_rate(self, state, enthalpy) result(rate)
            implicit none (type, external)
            class(type_ftcms_physics), intent(in) :: self
            type(type_point_state), intent(in) :: state
            !> True for the enthalpy, false for the stored water.
            logical, intent(in) :: enthalpy
            real(real64) :: rate
        end function storage_rate

        !> The heat row and a mixed water field's rows at one point.
        module subroutine add_mixed_residual(self, state, f0, f1)
            implicit none (type, external)
            class(type_ftcms_physics), intent(in) :: self
            type(type_point_state), intent(in) :: state
            real(real64), intent(inout) :: f0(:)
            real(real64), intent(inout) :: f1(:, :)
        end subroutine add_mixed_residual

        !> The Jacobian of `add_mixed_residual`.
        module subroutine add_mixed_jacobian(self, state, u_x, g0, g1, g2, g3)
            implicit none (type, external)
            class(type_ftcms_physics), intent(in) :: self
            type(type_point_state), intent(in) :: state
            real(real64), intent(in) :: u_x(:, :)
            real(real64), intent(inout) :: g0(:, :)
            real(real64), intent(inout) :: g1(:, :, :)
            real(real64), intent(inout) :: g2(:, :, :)
            real(real64), intent(inout) :: g3(:, :, :, :)
        end subroutine add_mixed_jacobian

        ! ---- ftcms_kernels_lagrange: a Lagrange water field ----

        !> A Lagrange pressure's conservation row at one point.
        module subroutine add_lagrange_residual(self, state, f0, f1)
            implicit none (type, external)
            class(type_ftcms_physics), intent(in) :: self
            type(type_point_state), intent(in) :: state
            real(real64), intent(inout) :: f0(:)
            real(real64), intent(inout) :: f1(:, :)
        end subroutine add_lagrange_residual

        !> The Jacobian of `add_lagrange_residual`.
        module subroutine add_lagrange_jacobian(self, state, g0, g2, g3)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
            type(type_point_state), intent(in) :: state
            real(real64), intent(inout) :: g0(:, :)
            real(real64), intent(inout) :: g2(:, :, :)
            real(real64), intent(inout) :: g3(:, :, :, :)
        end subroutine add_lagrange_jacobian

        !> Darcy's law from the pressure gradient at one state, m/s, for output.
        module subroutine compute_darcy_flux(self, slot, temperature, pressure, temperature_gradient, &
                                             pressure_gradient, inverse_mobility, flux, ok)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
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

        ! ---- ftcms_kernels_advection: heat carried by the liquid ----

        !> \(C_l\,\mathbf q_l\cdot\nabla T/R_T\) added to the heat row at one point.
        module subroutine add_advection_residual(self, state, f0)
            implicit none (type, external)
            class(type_ftcms_physics), intent(in) :: self
            type(type_point_state), intent(in) :: state
            real(real64), intent(inout) :: f0(:)
        end subroutine add_advection_residual

        !> The Jacobian of `add_advection_residual`.
        module subroutine add_advection_jacobian(self, state, g0, g1)
            implicit none (type, external)
            class(type_ftcms_physics), intent(in) :: self
            type(type_point_state), intent(in) :: state
            real(real64), intent(inout) :: g0(:, :)
            real(real64), intent(inout) :: g1(:, :, :)
        end subroutine add_advection_jacobian

        ! ---- ftcms_boundary_registry: boundary conditions ----

        !> Build the strategy of every condition of one equation.
        module subroutine install_boundary_conditions(self, physics_id, configs)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
            integer(int32), intent(in) :: physics_id
            type(type_config_bc), intent(in) :: configs(:)
        end subroutine install_boundary_conditions

        !> How many conditions one equation carries.
        module function get_boundary_count(self, physics_id) result(count)
            implicit none (type, external)
            class(type_ftcms_physics), intent(in) :: self
            integer(int32), intent(in) :: physics_id
            integer(int32) :: count
        end function get_boundary_count

        !> The "Face Sets" value condition `condition` of one equation is keyed by.
        module function get_boundary_id(self, physics_id, condition) result(boundary_id)
            implicit none (type, external)
            class(type_ftcms_physics), intent(in) :: self
            integer(int32), intent(in) :: physics_id
            integer(int32), intent(in) :: condition
            integer(int32) :: boundary_id
        end function get_boundary_id

        !> Register one condition and return its slot. Fails by `error stop` once
        !> `MAX_BOUNDARY_SLOTS` slots are taken.
        module function add_boundary_slot(self, kind, physics_id, condition, field, unknown_scale, row_scale, label, &
                                          label_value) result(slot)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout), target :: self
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

        !> Keep the facets of one slot: their end points and outward unit normals.
        module subroutine set_facets(self, slot, starts, ends, normals)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
            integer(int32), intent(in) :: slot
            real(real64), intent(in) :: starts(:, :), ends(:, :), normals(:, :)
        end subroutine set_facets

        !> Register an essential slot with PETSc, keyed by `name`.
        !>
        !> The callback context is the slot itself, which leads back to this
        !> physics: it must not move while the DM lives.
        module subroutine register_essential(self, dm, slot, name, ierr)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout), target :: self
            !> The solve DM, as its C handle.
            type(c_ptr), intent(in) :: dm
            integer(int32), intent(in) :: slot
            character(len=*), intent(in) :: name
            integer(c_int), intent(inout) :: ierr
        end subroutine register_essential

        !> Hold every component of `field` at zero on the faces of one label value.
        module subroutine register_closed_boundary(self, dm, label, label_value, field, ierr)
            implicit none (type, external)
            class(type_ftcms_physics), intent(in) :: self
            type(c_ptr), intent(in) :: dm
            character(len=*), intent(in) :: label
            integer(int32), intent(in) :: label_value
            !> Zero-based field number.
            integer(int32), intent(in) :: field
            integer(c_int), intent(inout) :: ierr
        end subroutine register_closed_boundary

        !> Set the time every condition is evaluated at, s.
        module subroutine set_time(self, time)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
            real(real64), intent(in) :: time
        end subroutine set_time

        !> The provider data of slot `slot` at the time being solved for.
        module subroutine get_boundary_data(self, slot, values)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
            integer(int32), intent(in) :: slot
            real(real64), intent(inout) :: values(BC_DATA_SIZE)
        end subroutine get_boundary_data

        !> Whether slot `slot` is integrated over its faces.
        module function is_natural(self, slot) result(natural)
            implicit none (type, external)
            class(type_ftcms_physics), intent(in) :: self
            integer(int32), intent(in) :: slot
            logical :: natural
        end function is_natural

        !> Evaluate slot `slot` at the physical unknown `value`.
        module subroutine evaluate_slot(self, slot, value, result)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
            integer(int32), intent(in) :: slot
            real(real64), intent(in) :: value
            type(type_bc_result), intent(inout) :: result
        end subroutine evaluate_slot

        !> Run one assimilation cycle on the thermal and hydraulic conditions.
        module subroutine assimilate(self, controller, time, day)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
            type(type_assimilation_controller), intent(inout) :: controller
            !> Time, s, and fractional day of the cycle.
            real(real64), intent(in) :: time, day
        end subroutine assimilate

        !> The boundary residual integrand of slot `boundary` at one face point.
        module subroutine compute_face_residual(self, boundary, x, normal, u, u_x, a, f0, ok)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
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
            class(type_ftcms_physics), intent(inout) :: self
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
            class(type_ftcms_physics), intent(inout) :: self
            type(type_face_assembler), intent(inout) :: faces
            type(c_ptr), intent(in) :: local_x, local_f
            logical, intent(inout) :: ok
            integer(c_int), intent(inout) :: ierr
            type(c_ptr), intent(in) :: local_a
        end subroutine compute_boundary_residual

        !> Add the boundary Jacobian of every natural slot to a matrix, unassembled.
        module subroutine compute_boundary_jacobian(self, faces, local_x, matrix, ok, ierr, local_a)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
            type(type_face_assembler), intent(inout) :: faces
            type(c_ptr), intent(in) :: local_x, matrix
            logical, intent(inout) :: ok
            integer(c_int), intent(inout) :: ierr
            type(c_ptr), intent(in) :: local_a
        end subroutine compute_boundary_jacobian

        !> Essential value of a potential: the prescribed value in units of the unknown.
        module function essential_potential(dim, time, x, num_components, u, ctx) &
            bind(C, name="ftcms_bc_essential_potential") result(ierr)
            implicit none (type, external)
            PetscInt, value :: dim
            PetscReal, value :: time
            PetscReal, intent(in) :: x(*)
            PetscInt, value :: num_components
            PetscScalar, intent(inout) :: u(*)
            type(c_ptr), value :: ctx
            PetscErrorCode :: ierr
        end function essential_potential

        !> Essential normal flux of an H(div) field, \(\mathbf q=-q_\mathrm{in}\,\mathbf n\).
        !>
        !> Only the normal component reaches the facet degrees of freedom, so the
        !> tangential part of the value is irrelevant. The outward normal at `x` is
        !> that of the slot's facet nearest to `x`.
        module function essential_normal_flux(dim, time, x, num_components, u, ctx) &
            bind(C, name="ftcms_bc_essential_normal_flux") result(ierr)
            implicit none (type, external)
            PetscInt, value :: dim
            PetscReal, value :: time
            PetscReal, intent(in) :: x(*)
            PetscInt, value :: num_components
            PetscScalar, intent(inout) :: u(*)
            type(c_ptr), value :: ctx
            PetscErrorCode :: ierr
        end function essential_normal_flux

        !> Essential zero of every component: the closed default of a mixed field.
        module function essential_zero(dim, time, x, num_components, u, ctx) &
            bind(C, name="ftcms_bc_essential_zero") result(ierr)
            implicit none (type, external)
            PetscInt, value :: dim
            PetscReal, value :: time
            PetscReal, intent(in) :: x(*)
            PetscInt, value :: num_components
            PetscScalar, intent(inout) :: u(*)
            type(c_ptr), value :: ctx
            PetscErrorCode :: ierr
        end function essential_zero

        ! ---- ftcms_nodal_flux: the nodal Darcy term ----

        !> Tabulate the reference basis of the first field and keep the DMs the flux reads.
        module subroutine install_nodal_flux(self, dm, aux_dm, auxiliary, ierr)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
            type(c_ptr), intent(in) :: dm, aux_dm, auxiliary
            integer(c_int), intent(inout) :: ierr
        end subroutine install_nodal_flux

        !> Add the nodal Darcy rows of one cell to its element vector.
        module subroutine add_cell_residual(self, cell, coefficients, element, ok)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
            integer(int32), intent(in) :: cell
            real(real64), intent(in) :: coefficients(:)
            real(real64), intent(inout) :: element(:)
            logical, intent(inout) :: ok
        end subroutine add_cell_residual

        !> Add the exact derivative of the nodal Darcy rows to a cell's element matrix.
        module subroutine add_cell_jacobian(self, cell, coefficients, element, ok)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
            integer(int32), intent(in) :: cell
            real(real64), intent(in) :: coefficients(:)
            real(real64), intent(inout) :: element(:)
            logical, intent(inout) :: ok
        end subroutine add_cell_jacobian

        !> The cell-average liquid flux of the nodal form, m/s.
        module subroutine compute_nodal_cell_flux(self, local_state, cell, flux, ok, ierr)
            implicit none (type, external)
            class(type_ftcms_physics), intent(inout) :: self
            type(c_ptr), intent(in) :: local_state
            integer(c_int), intent(in) :: cell
            real(real64), intent(inout) :: flux(PLANE_DIMENSION)
            logical, intent(inout) :: ok
            integer(c_int), intent(inout) :: ierr
        end subroutine compute_nodal_cell_flux
    end interface

contains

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
        ok = .false.
        call self%evaluate(reference, 1_int32, REFERENCE_TEMPERATURE, REFERENCE_PRESSURE, ALL_PARTS, .false., ok)
        if (.not. ok) error stop "The closure could not evaluate its own reference state"
    end subroutine initialize_closure

    !> Release the governing models and the table. Costs \(O(1)\).
    subroutine destroy_closure(self)
        implicit none (type, external)
        class(type_closure), intent(inout) :: self

        if (allocated(self%material_ids)) then
            call self%hydraulic%destroy()
            call self%thermal%destroy()
            deallocate (self%material_ids, self%porosity, self%saturated_conductivity)
        end if
        self%evaluations = 0_int64
        self%tangent_evaluations = 0_int64
        self%publications = 0_int64
    end subroutine destroy_closure

    !> Make the asked parts of one slot's response known at one state of a point.
    !>
    !> \[
    !>   (T,p_w)\longmapsto(p_l,\ W,\ U,\ k_r,\ \lambda,\dots),
    !> \]
    !> with \(k_r\) normalised by the slot's saturated conductivity, and with
    !> `with_tangents` the analytic tangents from the same phase split. The phase
    !> split is solved once per state of a point, and each part once; a state or
    !> part the point already holds costs \(O(1)\). The liquid pressure, its
    !> slopes and the contents come with the split and belong to no part.
    !>
    !> Fails with `ok = .false.` for a slot outside the table, a state outside
    !> the freezing model's domain, a conductivity that is not positive and
    !> finite, an anisotropic thermal conductivity, and a value or tangent that
    !> is not finite. A failed part stays unknown.
    subroutine evaluate_closure(self, point, slot, temperature, pressure, parts, with_tangents, ok)
        implicit none (type, external)
        class(type_closure), intent(inout) :: self
        !> The point the state belongs to; holds the response on return.
        type(type_closure_point), intent(inout) :: point
        !> One-based index into the material table.
        integer(int32), intent(in) :: slot
        !> Temperature, C.
        real(real64), intent(in) :: temperature
        !> Total-water-equivalent pore pressure \(p_w\), Pa.
        real(real64), intent(in) :: pressure
        !> The parts asked for, by `PART_*`.
        logical, intent(in) :: parts(NUM_PARTS)
        !> Whether their tangents are asked for too.
        logical, intent(in) :: with_tangents
        !> True when every model supplied a usable value.
        logical, intent(inout) :: ok

        logical :: missing(NUM_PARTS)

        if (with_tangents) then
            self%tangent_evaluations = self%tangent_evaluations + 1_int64
        else
            self%evaluations = self%evaluations + 1_int64
        end if
        call self%publish(point, slot, temperature, pressure, ok)
        if (.not. ok) return
        if (with_tangents) then
            missing = parts .and. .not. point%has_tangent
        else
            missing = parts .and. .not. point%has_value
        end if
        if (missing(PART_FLOW)) call self%evaluate_flow(point, with_tangents, ok)
        if (ok .and. missing(PART_HEAT)) call self%evaluate_heat(point, with_tangents, ok)
        if (ok .and. missing(PART_WATER)) call self%evaluate_water(point, with_tangents, ok)
        if (ok .and. missing(PART_ENTHALPY)) call self%evaluate_enthalpy(point, with_tangents, ok)
        if (ok .and. missing(PART_CARRIED)) call self%evaluate_carried_heat(point, with_tangents, ok)
    end subroutine evaluate_closure

    !> Publish the phase split of one slot at one state onto a point, unless it holds it.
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

        ok = point%published
        if (ok) ok = point%slot == slot .and. point%temperature == temperature .and. point%pressure == pressure
        if (ok) return
        point%published = .false.
        if (.not. allocated(self%material_ids)) return
        if (slot < 1 .or. slot > size(self%material_ids)) return
        if (.not. state_is_admissible(temperature, pressure)) return
        self%publications = self%publications + 1_int64
        point%slot = slot
        point%temperature = temperature
        point%pressure = pressure
        point%has_value(:) = .false.
        point%has_tangent(:) = .false.
        ! Full freezing physics: this path runs no homotopy continuation.
        call point%state%set(temperature=temperature, pressure=pressure, porosity=self%porosity(slot), &
                             continuation_lambda=1.0_real64)
        call self%hydraulic%update_water_phases(self%material_ids(slot), point%state)
        associate (response => point%response, tangents => point%tangents)
            call point%state%get(effective_suction=suction, dSeff_dP=suction_dpressure, dSeff_dT=suction_dtemperature, &
                                 water_content=response%liquid_content, ice_content=response%ice_content, &
                                 vapor_content=response%vapor_content)
            response%liquid_pressure = -suction
            response%liquid_dpressure = -suction_dpressure
            response%liquid_dtemperature = -suction_dtemperature
            tangents%dliquid_dpressure = response%liquid_dpressure
            tangents%dliquid_dtemperature = response%liquid_dtemperature
            ok = ieee_is_finite(response%liquid_pressure)
        end associate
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
        point%response%relative_conductivity = value
        point%has_value(PART_FLOW) = .true.
        if (.not. with_tangents) return
        point%tangents%dlog_conductivity_dpressure = tangent(tangent_pressure)
        point%tangents%dlog_conductivity_dtemperature = tangent(tangent_temperature)
        point%has_tangent(PART_FLOW) = .true.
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

        if (.not. point%has_value(PART_HEAT)) then
            ok = .false.
            tensor(:, :) = 0.0_real64
            call self%thermal%compute_diffusion_term(self%material_ids(point%slot), point%state, tensor)
            scale = max(abs(tensor(1, 1)), abs(tensor(2, 2)))
            if (.not. ieee_is_finite(scale)) return
            if (scale <= 0.0_real64) return
            if (abs(tensor(1, 1) - tensor(2, 2)) > ISOTROPY_TOLERANCE*scale) return
            if (max(abs(tensor(1, 2)), abs(tensor(2, 1))) > ISOTROPY_TOLERANCE*scale) return
            point%response%thermal_conductivity = tensor(1, 1)
            point%has_value(PART_HEAT) = .true.
        end if
        ok = .true.
        if (.not. with_tangents) return
        ! The tensor is isotropic, so its tangent is the scalar's.
        call self%thermal%compute_conductivity_tangent(self%material_ids(point%slot), point%state, tangent)
        ok = ieee_is_finite(sum(tangent))
        if (.not. ok) return
        point%tangents%dthermal_dpressure = tangent(tangent_pressure)
        point%tangents%dthermal_dtemperature = tangent(tangent_temperature)
        point%has_tangent(PART_HEAT) = .true.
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
        point%response%stored_water = value
        point%has_value(PART_WATER) = .true.
        if (.not. with_tangents) return
        point%tangents%dwater_dpressure = tangent(tangent_pressure)
        point%tangents%dwater_dtemperature = tangent(tangent_temperature)
        point%has_tangent(PART_WATER) = .true.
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
        point%response%enthalpy = value
        point%has_value(PART_ENTHALPY) = .true.
        if (.not. with_tangents) return
        point%tangents%denthalpy_dpressure = tangent(tangent_pressure)
        point%tangents%denthalpy_dtemperature = tangent(tangent_temperature)
        point%has_tangent(PART_ENTHALPY) = .true.
    end subroutine evaluate_enthalpy

    !> \(\rho_wc_w\) of the published state. The advection lags it, so it has no tangent.
    subroutine evaluate_carried_heat(self, point, with_tangents, ok)
        implicit none (type, external)
        class(type_closure), intent(inout) :: self
        type(type_closure_point), intent(inout) :: point
        logical, intent(in) :: with_tangents
        logical, intent(inout) :: ok

        real(real64) :: density, specific_heat

        if (.not. point%has_value(PART_CARRIED)) then
            call self%thermal%calc_density_water(point%state, density)
            call self%thermal%calc_specific_heat_water(point%state, specific_heat)
            point%response%liquid_heat_capacity = density*specific_heat
        end if
        ok = ieee_is_finite(point%response%liquid_heat_capacity)
        point%has_value(PART_CARRIED) = ok
        point%has_tangent(PART_CARRIED) = ok .and. with_tangents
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

end module app_ftcms_closure
