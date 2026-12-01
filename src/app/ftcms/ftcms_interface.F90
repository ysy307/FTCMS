#include <petsc/finclude/petscdmplex.h>
#include <petsc/finclude/petscsnes.h>

!> The FTCMS engine: one PETSc system built from the project input.
!>
!> The input decides everything the system is. Which governing equations are
!> solved comes from `analysis_controls`, the space each one is discretised in
!> from `discretization_settings`, the materials from `Basic.json`, the
!> boundary and initial conditions and the time window from `Conditions.json`,
!> and what is written from `Output.json`. The engine turns the discretisation
!> into a field table, and the table alone decides the fields of the DM, the
!> pointwise kernels, the role of every boundary condition, the field numbers
!> the kernels read, and what is written.
!>
!> ## Field table
!>
!> Equations enter in `PHYSICS_TYPES` order. A `lagrange` equation contributes
!> one field, its potential; a `mixed` one contributes its flux and then its
!> potential. A combination without kernels is refused by name at setup, never
!> replaced by another one.
!>
!> ## Time integration
!>
!> Backward Euler, with the storage terms differenced at the quadrature points
!> from the accepted state held in auxiliary fields. The step length follows
!> the iteration-count controller of `Conditions.json`: a refused step is
!> retried shorter from the accepted state.
!>
!> ## Ownership
!>
!> The weak form belongs to the engine, and PETSc reaches it through the engine's
!> own address: an engine must be a target and must not move between
!> `initialize` and `destroy`.
module app_ftcms
    use, intrinsic :: iso_c_binding, only: c_double, c_int, c_int32_t, c_null_ptr, c_ptr
    use :: petscsnes, only: dmclone, dmcreateds, dmcreateglobalvector, dmcreatelabel, dmcreatelocalvector, dmdestroy, &
            dmgetboundingbox, dmgetcoordinatedim, dmgetcoordinatedm, dmgetcoordinatesection, dmgetcoordinateslocal, &
            dmgetdimension, dmgetfield, dmgetglobalvector, dmgetlabel, dmgetlabelvalue, dmgetlocalsection, &
            dmgetlocalvector, DMGetStratumIS, DMGetStratumSize, dmglobaltolocalbegin, dmglobaltolocalend, dmlabelclearvalue, &
            dmlocaltoglobalbegin, dmlocaltoglobalend, dmrestoreglobalvector, dmrestorelocalvector, dmsetauxiliaryvec, &
            dmsetfield, dmsetlabelvalue, dmview, ePetscFileMode, eSNESConvergedReason, file_mode_write, insert_values, &
            isdestroy, isgetindices, isrestoreindices, kspreset, matzeroentries, norm_2, &
            norm_infinity, petsc_comm_world, petsc_false, petsc_infinity, petsc_ninfinity, petsc_null_character, &
            petsc_null_dmlabel, petsc_null_integer, petsc_null_options, petsc_null_vec, petsc_true, petsc_viewer_hdf5_viz, &
            petscfecopyquadrature, petscfecreatedefault, petscfecreatelagrange, petscfedestroy, &
            petscobjectcast, petscobjectsetname, petscoptionshasname, petscoptionssetvalue, petscsectiongetchart, &
            petscsectiongetfielddof, petscsectiongetfieldoffset, petscsectiongetoffset, petscviewerdestroy, &
            petscviewerpopformat, petscviewerpushformat, petscviewervtkopen, snes_diverged_linear_solve, snescreate, &
            snesdestroy, snesgetconvergedreason, snesgetiterationnumber, snesgetksp, snessetdm, snessetfromoptions, &
            snessetoptionsprefix, snessolve, snesvisetvariablebounds, tDM, tDMLabel, tIS, tKSP, tMat, tPetscFE, &
            tPetscObject, tPetscSection, tPetscViewer, tSNES, tVec, vecabs, vecaypx, veccopy, vecdestroy, vecduplicate, &
            vecgetarray, vecgetarrayread, vecnorm, vecpointwisedivide, vecpointwisemax, vecpointwisemult, vecrestorearray, &
            vecrestorearrayread, vecscale, vecset, vecsum, vecview, vecwaxpy, veczeroentries
    use :: petscdmplex, only: dmplexcomputecellgeometryfvm, dmplexgetcone, dmplexgetheightstratum, dmplexgetpointglobal, &
            dmplexgetsupport, dmplexgettransitiveclosure, dmplexinsertboundaryvalues, dmplexissimplex, dmplexmarkboundaryfaces, &
            dmplexrestorecone, dmplexrestoresupport, dmplexrestoretransitiveclosure, dmplexvecgetclosure, &
            dmplexvecrestoreclosure
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use :: module_core, only:PHYSICS_TYPES
    use :: core_parallel_mpi, only: type_communicator
    use :: module_input, only:type_input
    use :: core_interop_petscfe_volume, only:type_face_assembler, type_volume_assembler
    use :: module_weak_form, only: MAX_BOUNDARY_SLOTS, PLANE_DIMENSION, type_weak_form
    use :: governing_atmosphere, only:type_assimilation_controller
    use :: core_constants_ids, only: PHYSICS_TYPES_COUNT
    implicit none (type, external)
    private

    public :: type_ftcms

    !> What a field of the table carries for its equation.
    integer(int32), parameter, public :: ROLE_POTENTIAL = 1
    integer(int32), parameter, public :: ROLE_FLUX = 2

    !> How many fields one table may hold: a flux and a potential per equation.
    integer(int32), parameter :: MAX_FIELDS = 2*4

    !> How many observation points one run may write.
    integer(int32), parameter, public :: MAX_OBSERVATIONS = 64

    !> One field of the system.
    type :: type_field_entry
        private
        !> `PHYSICS_TYPES` id of the equation the field belongs to.
        integer(int32) :: physics_id = 0
        !> `ROLE_POTENTIAL` or `ROLE_FLUX`.
        integer(int32) :: role = 0
        !> The name PETSc and the output give the field.
        character(len=32) :: name = ""
        !> Zero-based field number in the DM.
        PetscInt :: number = -1
    end type type_field_entry

    !> How the length of the next step is chosen.
    type :: type_step_control
        private
        !> The length the first step is attempted at, the floor and the cap, s.
        real(real64) :: initial = 300.0_real64
        real(real64) :: minimum = 1.0_real64
        real(real64) :: maximum = 30000.0_real64
        !> Iteration counts a step is kept between.
        integer(int32) :: iterations_low = 5
        integer(int32) :: iterations_high = 16
        !> Factors on an easy step, a laboured step and a refusal.
        real(real64) :: grow = 1.25_real64
        real(real64) :: shrink = 0.8_real64
        real(real64) :: retry = 0.5_real64
    end type type_step_control

    !> The local-error control of `Conditions.json`.
    type :: type_error_control
        private
        logical :: active = .false.
        real(real64) :: relative_tolerance = 1.0e-2_real64
        real(real64) :: temperature_tolerance = 1.0e-3_real64
        real(real64) :: pressure_tolerance = 10.0_real64
        real(real64) :: proportional_gain = 0.2_real64
        real(real64) :: integral_gain = 0.15_real64
        real(real64) :: safety = 0.9_real64
        real(real64) :: max_growth = 2.0_real64
        !> The error of the last accepted step, and whether the last attempt was refused.
        real(real64) :: previous_error = 1.0_real64
        logical :: after_rejection = .false.
    end type type_error_control

    !> One observation point and where it lies in the local mesh.
    type :: type_observation
        private
        !> Physical coordinates (x, y, z) as `Output.json` gives them, m.
        real(real64) :: coordinate(3) = 0.0_real64
        !> The same point in the two intrinsic coordinates, m.
        real(real64) :: plane(2) = 0.0_real64
        !> The local cell holding the point, -1 when another rank holds it.
        PetscInt :: cell = -1
    end type type_observation

    !> One time series of `Output.json` written at the observation points.
    type :: type_history_series
        private
        !> The `Output.json` variable name.
        character(len=32) :: variable = ""
        !> Fortran unit of its file on rank 0, -1 elsewhere.
        integer(int32) :: unit = -1
        !> Values per observation: 1 for a scalar, 3 for a vector.
        integer(int32) :: width = 1
    end type type_history_series

    !> The C handles an assembly is called with.
    type :: type_assembly_handles
        private
        type(c_ptr) :: dm = c_null_ptr
        type(c_ptr) :: aux_dm = c_null_ptr
        type(c_ptr) :: auxiliary = c_null_ptr
    end type type_assembly_handles

    !> What an essential callback of PETSc is called with.
    type :: type_essential_context
        private
        !> The engine that registered the condition, and the condition's slot.
        type(c_ptr) :: engine = c_null_ptr
        integer(int32) :: slot = 0
    end type type_essential_context

    !> The reference quadrature the nodal Darcy term is integrated with.
    type :: type_nodal_quadrature
        private
        !> PETSc's number of the first local cell.
        integer(int32) :: first_cell = 0
        !> Weights, and reference basis gradients at (e, i, q).
        real(real64), allocatable :: weights(:)
        real(real64), allocatable :: gradients(:, :, :)
    end type type_nodal_quadrature

    type :: type_ftcms
        private
        !> The project the engine was built from.
        type(type_input) :: input

        ! ---- Problem ----
        !> Which governing equations are solved, by `PHYSICS_TYPES` id.
        logical :: is_active(PHYSICS_TYPES_COUNT) = .false.
        !> The discretisation of each equation, by `PHYSICS_TYPES` id.
        integer(int32) :: space(PHYSICS_TYPES_COUNT) = 0
        integer(int32) :: degree(PHYSICS_TYPES_COUNT) = 0
        integer(int32) :: evaluation(PHYSICS_TYPES_COUNT) = 0
        !> `COMP_TYPES` id of the analysis.
        integer(int32) :: computation_type = 0
        !> The field table.
        type(type_field_entry) :: fields(MAX_FIELDS)
        integer(int32) :: num_fields = 0
        !> Zero-based field numbers the kernels read, -1 for an absent field.
        PetscInt :: temperature_field = -1
        PetscInt :: flux_field = -1
        PetscInt :: pressure_field = -1
        !> "Cell Sets" value of each closure slot.
        integer(int32), allocatable :: material_ids(:)

        ! ---- Scales and physics ----
        real(real64) :: flux_scale = 1.0_real64
        real(real64) :: pressure_scale = 1.0_real64
        real(real64) :: length_scale = 1.0_real64
        real(real64) :: temperature_scale = 1.0_real64
        real(real64) :: thermal_scale = 1.0_real64
        real(real64) :: density = 1000.0_real64
        real(real64) :: gravity(2) = 0.0_real64
        !> The potential of an equation the run does not solve, C and Pa.
        real(real64) :: fixed_temperature = 0.0_real64
        real(real64) :: fixed_pressure = 0.0_real64
        real(real64) :: initial_temperature = 0.0_real64
        real(real64) :: initial_pressure = 0.0_real64

        !> The weak form and the cell and face loops that integrate it.
        type(type_weak_form) :: physics
        type(type_volume_assembler) :: volume
        type(type_face_assembler) :: faces

        ! ---- PETSc objects ----
        !> PETSc's communicator.
        type(type_communicator) :: comm
        DM :: dm
        DM :: aux_dm
        Vec :: solution
        Vec :: old_solution
        Vec :: local_solution
        Vec :: auxiliary
        Vec :: accepted_auxiliary
        !> The constrained entries of a local state and the essential values the
        !> step being solved holds them at.
        integer(int32), allocatable :: essential_dofs(:)
        real(real64), allocatable :: essential_values(:)
        SNES :: snes
        !> Seepage faces: their slots and "Face Sets" values, and the variable
        !> bounds the solve holds their pressure between.
        integer(int32) :: seepage_slots(MAX_BOUNDARY_SLOTS) = 0
        integer(int32) :: seepage_ids(MAX_BOUNDARY_SLOTS) = 0
        integer(int32) :: num_seepage = 0
        Vec :: lower_bound
        Vec :: upper_bound
        logical :: nodal_flux = .false.
        type(type_nodal_quadrature) :: nodal
        !> The contexts of the essential conditions, by slot.
        type(type_essential_context) :: essential(MAX_BOUNDARY_SLOTS)

        ! ---- Time ----
        !> Time of the accepted state, s.
        real(real64) :: time = 0.0_real64
        real(real64) :: start_time = 0.0_real64
        real(real64) :: end_time = 0.0_real64
        !> Length of the last attempted step and the next one, s.
        real(real64) :: dt = 0.0_real64
        real(real64) :: next_step = 0.0_real64
        type(type_step_control) :: step_control
        type(type_error_control) :: error_control
        !> The BDF order asked for in `Basic.json`, and the weights of the step being solved.
        integer(int32) :: target_order = 1
        integer(int32) :: order = 1
        real(real64) :: bdf_weights(3) = [1.0_real64, -1.0_real64, 0.0_real64]
        !> Accepted solutions before the current one, and the steps between them, s:
        !> `old_solution` is y_n, `older_solution` y_(n-1), `oldest_solution` y_(n-2).
        Vec :: older_solution
        Vec :: oldest_solution
        real(real64) :: history_steps(2) = 0.0_real64
        integer(int32) :: history_depth = 0
        !> Per-dof absolute tolerance of the error estimate, and 1 on the potentials.
        Vec :: error_tolerance
        Vec :: error_mask
        integer(int32) :: accepted_steps = 0
        integer(int32) :: rejected_steps = 0
        integer(int32) :: total_iterations = 0

        ! ---- Output ----
        character(len=:), allocatable :: output_directory
        !> Field output: interval, s (zero for none), next time, count, format.
        real(real64) :: field_interval = 0.0_real64
        real(real64) :: next_field_time = 0.0_real64
        integer(int32) :: field_count = 0
        character(len=8) :: field_format = ""
        character(len=32), allocatable :: field_variables(:)
        !> Seconds per output time unit.
        real(real64) :: field_time_unit = 1.0_real64
        DM :: output_dm
        logical :: has_output_dm = .false.
        !> Time of the last field file and the output times of all of them.
        real(real64) :: last_field_time = 0.0_real64
        real(real64), allocatable :: collection_times(:)
        !> History output at the observation points.
        real(real64) :: history_interval = 0.0_real64
        real(real64) :: next_history_time = 0.0_real64
        real(real64) :: history_time_unit = 1.0_real64
        real(real64) :: last_history_time = 0.0_real64
        logical :: history_written = .false.
        type(type_observation) :: observations(MAX_OBSERVATIONS)
        integer(int32) :: num_observations = 0
        type(type_history_series), allocatable :: series(:)
        !> Seconds between progress lines; zero for none.
        real(real64) :: progress_interval = 0.0_real64
        real(real64) :: next_progress_time = 0.0_real64

        ! ---- Assimilation ----
        type(type_assimilation_controller) :: assimilation
        logical :: assimilation_enabled = .false.
        !> The "Face Sets" value the atmosphere exchanges with the soil across.
        integer(int32) :: surface_boundary = -1

        logical :: ready = .false.
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_ftcms
        procedure, public, pass(self) :: destroy => destroy_ftcms
        ! ---- Algorithm ----
        procedure, public, pass(self) :: run => run_ftcms
    end type type_ftcms

    ! PETSc 3.25 builds the Fortran stub of this routine but leaves its interface
    ! out of its modules; this follows the interface PETSc generates.
    interface
        subroutine PetscViewerHDF5Open(comm, name, type, hdf5v, ierr)
            use, intrinsic :: iso_c_binding, only: c_int32_t
            import :: ePetscFileMode, tPetscViewer
            implicit none (type, external)
            MPIU_Comm, intent(in) :: comm
            character(*), intent(in) :: name
            PetscFileMode, intent(in) :: type
            PetscViewer, intent(inout) :: hdf5v
            PetscErrorCode, intent(inout) :: ierr
        end subroutine PetscViewerHDF5Open
    end interface

    interface
        ! ---- ftcms_setup ----
        module subroutine initialize_ftcms(self)
            implicit none (type, external)
            class(type_ftcms), intent(inout), target :: self
        end subroutine initialize_ftcms

        module subroutine destroy_ftcms(self)
            implicit none (type, external)
            class(type_ftcms), intent(inout) :: self
        end subroutine destroy_ftcms

        module subroutine store_constants(self, ierr)
            implicit none (type, external)
            class(type_ftcms), intent(inout) :: self
            PetscErrorCode, intent(inout) :: ierr
        end subroutine store_constants

        !> DMSNES local boundary: the essential values of the step into a local state.
        module function insert_essential(dm, local_x, context) bind(C, name="ftcms_insert_essential") result(ierr)
            implicit none (type, external)
            type(c_ptr), value :: dm
            type(c_ptr), value :: local_x
            type(c_ptr), value :: context
            PetscErrorCode :: ierr
        end function insert_essential

        !> DMSNES local residual: the volume, the boundary and the cell terms.
        module function assemble_residual(dm, local_x, local_f, context) &
            bind(C, name="ftcms_assemble_residual") result(ierr)
            implicit none (type, external)
            type(c_ptr), value :: dm
            type(c_ptr), value :: local_x
            type(c_ptr), value :: local_f
            type(c_ptr), value :: context
            PetscErrorCode :: ierr
        end function assemble_residual

        !> DMSNES local Jacobian, into the preconditioning matrix and, where PETSc
        !> was asked for a separate one, into the Jacobian matrix too.
        module function assemble_jacobian(dm, local_x, jacobian, preconditioner, context) &
            bind(C, name="ftcms_assemble_jacobian") result(ierr)
            implicit none (type, external)
            type(c_ptr), value :: dm
            type(c_ptr), value :: local_x
            type(c_ptr), value :: jacobian
            type(c_ptr), value :: preconditioner
            type(c_ptr), value :: context
            PetscErrorCode :: ierr
        end function assemble_jacobian

        !> The closure slot and saturated inverse mobility of one cell, row major.
        module subroutine cell_coefficients(self, cell, slot, inverse_mobility)
            implicit none (type, external)
            class(type_ftcms), intent(inout) :: self
            PetscInt, intent(in) :: cell
            integer(int32), intent(inout) :: slot
            real(real64), intent(inout) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION)
        end subroutine cell_coefficients

        ! ---- ftcms_boundary_registry ----

        !> Register an essential slot of the weak form with PETSc.
        module subroutine register_essential(self, slot, kind, field, label, label_value)
            implicit none (type, external)
            class(type_ftcms), intent(inout), target :: self
            integer(int32), intent(in) :: slot
            !> `SLOT_ESSENTIAL_POTENTIAL` or `SLOT_ESSENTIAL_FLUX`.
            integer(int32), intent(in) :: kind
            !> Zero-based field number.
            integer(int32), intent(in) :: field
            !> The label and value of the condition's faces.
            character(len=*), intent(in) :: label
            integer(int32), intent(in) :: label_value
        end subroutine register_essential

        !> Hold every component of the flux field at zero on the faces of one label value.
        module subroutine register_closed_boundary(self, label, label_value)
            implicit none (type, external)
            class(type_ftcms), intent(inout) :: self
            character(len=*), intent(in) :: label
            integer(int32), intent(in) :: label_value
        end subroutine register_closed_boundary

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
        !> tangential part of the value is irrelevant.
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

        ! ---- ftcms_nodal_flux ----

        !> Integrate the nodal Darcy term of every local cell.
        module subroutine install_nodal_flux(self, ierr)
            implicit none (type, external)
            class(type_ftcms), intent(inout) :: self
            PetscErrorCode, intent(inout) :: ierr
        end subroutine install_nodal_flux

        !> The cell-average liquid flux of the nodal form at the local solution, m/s.
        module subroutine compute_nodal_cell_flux(self, cell, flux, ok)
            implicit none (type, external)
            class(type_ftcms), intent(inout) :: self
            PetscInt, intent(in) :: cell
            real(real64), intent(inout) :: flux(PLANE_DIMENSION)
            logical, intent(inout) :: ok
        end subroutine compute_nodal_cell_flux

        ! ---- ftcms_step ----
        module subroutine run_ftcms(self)
            implicit none (type, external)
            class(type_ftcms), intent(inout) :: self
        end subroutine run_ftcms

        module subroutine publish_accepted_state(self, ierr)
            implicit none (type, external)
            class(type_ftcms), intent(inout) :: self
            PetscErrorCode, intent(inout) :: ierr
        end subroutine publish_accepted_state

        ! ---- ftcms_assimilation ----
        module subroutine initialize_assimilation(self)
            implicit none (type, external)
            class(type_ftcms), intent(inout) :: self
        end subroutine initialize_assimilation

        module subroutine assimilate(self)
            implicit none (type, external)
            class(type_ftcms), intent(inout) :: self
        end subroutine assimilate

        ! ---- ftcms_output ----
        module subroutine initialize_output(self)
            implicit none (type, external)
            class(type_ftcms), intent(inout) :: self
        end subroutine initialize_output

        module subroutine write_output(self, force)
            implicit none (type, external)
            class(type_ftcms), intent(inout) :: self
            !> Write both outputs now, whatever their schedule says.
            logical, intent(in) :: force
        end subroutine write_output

        module subroutine destroy_output(self)
            implicit none (type, external)
            class(type_ftcms), intent(inout) :: self
        end subroutine destroy_output
    end interface

contains

    !> Whether this rank holds no point of "Face Sets" value `value`.
    !>
    !> Asked before `DMGetStratumIS`: on a rank without such points the IS it
    !> returns is not one the Fortran null object compares equal to.
    function stratum_is_empty(dm, value) result(empty)
        implicit none (type, external)
        DM, intent(in) :: dm
        integer(int32), intent(in) :: value
        logical :: empty

        PetscInt :: count
        PetscErrorCode :: ierr

        call DMGetStratumSize(dm, "Face Sets", value, count, ierr)
        if (ierr /= 0) error stop "PETSc could not count a boundary"
        empty = count == 0
    end function stratum_is_empty

end module app_ftcms
