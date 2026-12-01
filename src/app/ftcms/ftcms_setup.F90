#include <petsc/finclude/petscdmplex.h>
#include <petsc/finclude/petscsnes.h>

!> Building the engine from the input, and taking it down again.
submodule(app_ftcms) ftcms_setup
    use, intrinsic :: iso_c_binding, only: c_int, c_ptr, c_funloc, c_null_ptr, c_bool, c_double, c_int32_t, c_loc, &
            c_f_pointer, c_associated
    use :: stdlib_logger, only:global_logger, information_level, warning_level
    use :: module_core, only:FE_SPACES, COEFFICIENT_EVALUATIONS, COMP_TYPES, IC_TARGETS, IC_METHODS, &
                              type_config_ic, type_config_bc, type_config_time, type_config_time_ats, &
                              THERMAL_BC_TYPES, HYDRAULIC_BC_TYPES
    use :: core_physical_constants, only:gravity_acceleration, reference_water_density
    use :: module_input, only:input_translator
    use :: core_interop_petscds, only: type_petscdm_hooks
    use :: app_ftcms_darcy, only:PLANE_DIMENSION
    use :: app_ftcms_closure, only: AUX_INVERSE_MOBILITY, AUX_MATERIAL, AUX_PRESSURE_OLD, AUX_PRESSURE_OLDER, AUX_SOURCE, &
            AUX_TEMPERATURE_OLD, AUX_TEMPERATURE_OLDER, SLOT_ESSENTIAL_FLUX, SLOT_ESSENTIAL_POTENTIAL, SLOT_INFLOW, &
            SLOT_POTENTIAL, SLOT_SEEPAGE
    use :: core_constants_ids, only: COEFFICIENT_EVALUATIONS_NODAL, COEFFICIENT_EVALUATIONS_QUADRATURE, COMP_TYPES_XZ_2D, &
            FE_SPACES_LAGRANGE, FE_SPACES_MIXED, HYDRAULIC_BC_TYPES_DIRICHLET, HYDRAULIC_BC_TYPES_FLUX, &
            HYDRAULIC_BC_TYPES_SEEPAGE, IC_METHODS_UNIFORM, IC_TARGETS_HYDRAULIC, IC_TARGETS_POROSITY, IC_TARGETS_THERMAL, &
            PHYSICS_TYPES_COUNT, PHYSICS_TYPES_HYDRAULIC, PHYSICS_TYPES_THERMAL, THERMAL_BC_TYPES_DIRICHLET, &
            THERMAL_BC_TYPES_FLUX
    implicit none (type, external)

    !> The quadrature every field and auxiliary field shares: the RT mass
    !> integral needs order two on an affine cell.
    PetscInt, parameter :: QUADRATURE_ORDER = 2

    !> The options prefix of the nonlinear solver and everything inside it.
    character(len=*), parameter :: SOLVER_PREFIX = "ftcms_"

    !> The label the closed default of a mixed field is built on.
    character(len=*), parameter :: CLOSED_LABEL = "ftcms_closed_boundary"

    !> The role a condition plays: a prescribed potential, an inflow, or a switch between them.
    integer(int32), parameter :: CONDITION_POTENTIAL = 1
    integer(int32), parameter :: CONDITION_FLUX = 2
    integer(int32), parameter :: CONDITION_SWITCHING = 3

    ! PetscFPTrapPush/Pop have no Fortran module interface; these are the C
    ! stubs every PETSc Fortran call goes through. Building the trimmed (RT)
    ! dual space touches an inert floating point exception inside PETSc, which
    ! a build that unmasks traps would turn fatal.
    integer(c_int), parameter :: PETSC_FP_TRAP_OFF_LOCAL = 0_c_int
    interface
        subroutine petscfptrappush_(trap, trap_ierr) bind(c, name="petscfptrappush_")
            import :: c_int
            implicit none (type, external)
            integer(c_int), intent(in) :: trap
            integer(c_int), intent(inout) :: trap_ierr
        end subroutine petscfptrappush_
        subroutine petscfptrappop_(trap_ierr) bind(c, name="petscfptrappop_")
            import :: c_int
            implicit none (type, external)
            integer(c_int), intent(inout) :: trap_ierr
        end subroutine petscfptrappop_
    end interface

contains

    module subroutine initialize_ftcms(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout), target :: self

        PetscErrorCode :: ierr
        logical :: print_progress
        real(real64) :: progress_interval
        character(len=:), allocatable :: progress_unit

        call self%input%initialize()
        call self%input%display()
        ! Information is global and comes from rank 0; a warning is about one rank's own cells.
        call self%comm%initialize(PETSC_COMM_WORLD)
        call self%input%get_progress(print_progress, progress_interval, progress_unit)
        if (print_progress .and. self%comm%get_rank() == 0) then
            call global_logger%configure(level=information_level, time_stamp=.true., max_width=0)
        else
            call global_logger%configure(level=warning_level, time_stamp=.true., max_width=0)
        end if

        call choose_discretization(self)
        call build_field_table(self)
        call build_dm(self)
        call install_materials(self)
        call choose_scales(self)
        call build_fields(self)
        call set_physics_layout(self)
        ierr = 0
        call store_constants(self, ierr)
        call build_auxiliary(self)
        call add_boundaries(self)
        call read_time_controls(self)
        call set_initial_state(self)
        call build_solver(self)
        self%ready = .true.

        call initialize_assimilation(self)
        call initialize_output(self)
        call write_output(self, force=.true.)
    end subroutine initialize_ftcms

    !> Read which equations are solved and how each is discretised.
    !>
    !> Fails by `error stop` on vapour transport, which is designed later and
    !> must not be ignored silently, and on a combination without kernels.
    subroutine choose_discretization(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        integer(int32) :: id
        logical :: is_given

        self%computation_type = self%input%get_computation_type()
        do id = 1, PHYSICS_TYPES_COUNT
            self%is_active(id) = self%input%is_active(id)
        end do
        call self%input%get_discretization(self%space, self%degree, self%evaluation, is_given)
        if (.not. is_given) then
            call global_logger%log_information("discretization_settings absent: every equation is lagrange, "// &
                                               "degree 1, quadrature")
        end if
        if (self%input%is_vapor_transport_enabled()) then
            error stop "Vapour transport is not implemented in this engine; set enable_vapor_transport false"
        end if
        ! The segregation sink and its latent heat (ice-lens growth) have
        ! no kernels; a material asking for them must not run without them.
        do id = 1, self%input%get_num_materials()
            if (self%input%is_segregating(id)) then
                error stop "Segregation (ice-lens growth) is not implemented in this engine; set segregation false"
            end if
        end do

        do id = 1, PHYSICS_TYPES_COUNT
            if (.not. self%is_active(id)) cycle
            if (.not. is_implemented(self, id)) then
                write (*, '(a)') "Not implemented: "//PHYSICS_TYPES%to_name(id)//" in "// &
                    FE_SPACES%to_name(self%space(id))//" of degree "//to_text(self%degree(id))//" with "// &
                    COEFFICIENT_EVALUATIONS%to_name(self%evaluation(id))//" coefficients"
                error stop "The discretisation_settings name a combination without kernels"
            end if
        end do
        if (.not. (self%is_active(PHYSICS_TYPES_THERMAL) .or. self%is_active(PHYSICS_TYPES_HYDRAULIC))) then
            error stop "Kernels exist for the heat and water equations only"
        end if
    end subroutine choose_discretization

    !> Whether kernels exist for equation `id` in its chosen discretisation.
    logical function is_implemented(self, id)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        integer(int32), intent(in) :: id

        logical :: lagrange_one, quadrature

        lagrange_one = self%space(id) == FE_SPACES_LAGRANGE .and. self%degree(id) == 1
        quadrature = self%evaluation(id) == COEFFICIENT_EVALUATIONS_QUADRATURE
        is_implemented = .false.
        if (id == PHYSICS_TYPES_THERMAL) then
            is_implemented = lagrange_one .and. quadrature
        else if (id == PHYSICS_TYPES_HYDRAULIC) then
            is_implemented = (self%space(id) == FE_SPACES_MIXED .and. self%degree(id) == 0 .and. quadrature) &
                             .or. (lagrange_one .and. quadrature) &
                             ! The nodal flux takes the nodal temperature with the pressure.
                             .or. (lagrange_one .and. self%evaluation(id) == COEFFICIENT_EVALUATIONS_NODAL &
                                   .and. self%is_active(PHYSICS_TYPES_THERMAL))
        end if
    end function is_implemented

    !> One table entry per field, equations in `PHYSICS_TYPES` order.
    subroutine build_field_table(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        integer(int32) :: id

        self%num_fields = 0
        do id = 1, PHYSICS_TYPES_COUNT
            if (.not. self%is_active(id)) cycle
            if (self%space(id) == FE_SPACES_MIXED) call add_field(self, id, ROLE_FLUX)
            call add_field(self, id, ROLE_POTENTIAL)
        end do
        self%nodal_flux = self%is_active(PHYSICS_TYPES_HYDRAULIC) .and. &
                          self%evaluation(PHYSICS_TYPES_HYDRAULIC) == COEFFICIENT_EVALUATIONS_NODAL
    end subroutine build_field_table

    subroutine add_field(self, id, role)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        integer(int32), intent(in) :: id
        integer(int32), intent(in) :: role

        character(len=32) :: name

        name = field_name(id, role)
        self%num_fields = self%num_fields + 1
        self%fields(self%num_fields) = type_field_entry(id, role, name, self%num_fields - 1)
        if (id == PHYSICS_TYPES_THERMAL .and. role == ROLE_POTENTIAL) self%temperature_field = self%num_fields - 1
        if (id == PHYSICS_TYPES_HYDRAULIC .and. role == ROLE_POTENTIAL) self%pressure_field = self%num_fields - 1
        if (id == PHYSICS_TYPES_HYDRAULIC .and. role == ROLE_FLUX) self%flux_field = self%num_fields - 1
    end subroutine add_field

    !> The name of a field, which is also its options prefix and output name.
    pure function field_name(id, role) result(name)
        implicit none (type, external)
        integer(int32), intent(in) :: id
        integer(int32), intent(in) :: role
        character(len=32) :: name

        if (id == PHYSICS_TYPES_THERMAL) then
            name = merge("temperature ", "heat_flux   ", role == ROLE_POTENTIAL)
        else if (id == PHYSICS_TYPES_HYDRAULIC) then
            name = merge("pressure    ", "water_flux  ", role == ROLE_POTENTIAL)
        else
            name = PHYSICS_TYPES%to_name(id)
        end if
    end function field_name

    !> The solve DM: a clone of the input's mesh, which must be intrinsic 2D.
    subroutine build_dm(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        PetscInt :: dimension, coordinate_dimension
        PetscErrorCode :: ierr

        associate (mesh => self%input%get_mesh())
        call DMGetDimension(mesh%get_dm(), dimension, ierr)
        if (ierr == 0) call DMGetCoordinateDim(mesh%get_dm(), coordinate_dimension, ierr)
        if (ierr /= 0) error stop "PETSc could not report the mesh dimensions"
        if (dimension /= PLANE_DIMENSION .or. dimension /= coordinate_dimension) then
            error stop "Kernels exist for two-dimensional analyses only"
        end if
        call DMClone(mesh%get_dm(), self%dm, ierr)
        if (ierr /= 0) error stop "PETSc could not clone the mesh"
        end associate
    end subroutine build_dm

    !> Build the closure from the materials of `Basic.json`.
    !>
    !> One slot per material, in input order; the porosity is the porosity
    !> initial condition, which must be uniform.
    subroutine install_materials(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        type(type_config_ic) :: porosity
        real(real64), allocatable :: porosities(:)
        integer(int32) :: m, count
        PetscInt :: c_start, c_end
        PetscErrorCode :: ierr
        integer(int32) :: ic_kind
        real(real64) :: uniform

        call input_translator%execute(self%input, IC_TARGETS_POROSITY, porosity)
        call porosity%get_values(ic_kind=ic_kind, value=uniform)
        if (.not. (ic_kind == IC_METHODS_UNIFORM)) error stop "The porosity initial condition must be uniform"

        count = self%input%get_num_materials()
        allocate (self%material_ids(count), porosities(count))
        do m = 1, count
            self%material_ids(m) = self%input%get_material_id(m)
        end do
        porosities = uniform
        call self%physics%initialize(self%input, self%material_ids, porosities)
    end subroutine install_materials

    !> The units the unknowns and rows are measured in, from the problem itself.
    !>
    !> Length: the largest extent of the mesh. Flux: the largest saturated
    !> conductivity. Pressure: the initial pore pressure, or the hydrostatic
    !> head over the length when that is larger. The heat row is divided by
    !> \(R_T=1/L^2\) so its conduction term is of the order of the conductivity.
    subroutine choose_scales(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        type(type_config_ic) :: initial
        PetscReal :: low(3), high(3)
        PetscErrorCode :: ierr
        integer(int32) :: m
        integer(int32) :: ic_kind

        call DMGetBoundingBox(self%dm, low, high, ierr)
        if (ierr /= 0) error stop "PETSc could not measure the mesh"
        self%length_scale = maxval(high(1:PLANE_DIMENSION) - low(1:PLANE_DIMENSION))
        if (.not. (self%length_scale > 0.0_real64)) error stop "The mesh has no extent"

        self%flux_scale = 0.0_real64
        do m = 1, size(self%material_ids)
            self%flux_scale = max(self%flux_scale, self%physics%get_saturated_conductivity(m))
        end do

        self%density = reference_water_density
        self%gravity = 0.0_real64
        if (self%computation_type == COMP_TYPES_XZ_2D) self%gravity(2) = -gravity_acceleration

        self%initial_temperature = 0.0_real64
        self%initial_pressure = 0.0_real64
        if (self%is_active(PHYSICS_TYPES_THERMAL)) then
            call input_translator%execute(self%input, IC_TARGETS_THERMAL, initial)
            call initial%get_values(ic_kind=ic_kind, value=self%initial_temperature)
            if (.not. (ic_kind == IC_METHODS_UNIFORM)) error stop "The thermal initial condition must be uniform"
        end if
        if (self%is_active(PHYSICS_TYPES_HYDRAULIC)) then
            call input_translator%execute(self%input, IC_TARGETS_HYDRAULIC, initial)
            call initial%get_values(ic_kind=ic_kind, value=self%initial_pressure)
            if (.not. (ic_kind == IC_METHODS_UNIFORM)) error stop "The hydraulic initial condition must be uniform"
        end if
        ! The potential of an equation that is not solved is held at the
        ! initial value Conditions.json states for it.
        self%fixed_temperature = self%initial_temperature
        self%fixed_pressure = self%initial_pressure
        if (.not. self%is_active(PHYSICS_TYPES_THERMAL)) then
            self%fixed_temperature = stated_initial_value(self, IC_TARGETS_THERMAL, "thermal")
        end if
        if (.not. self%is_active(PHYSICS_TYPES_HYDRAULIC)) then
            self%fixed_pressure = stated_initial_value(self, IC_TARGETS_HYDRAULIC, "hydraulic")
        end if

        self%pressure_scale = max(abs(self%initial_pressure), self%density*gravity_acceleration*self%length_scale)
        self%temperature_scale = 1.0_real64
        self%thermal_scale = 1.0_real64/self%length_scale**2
    end subroutine choose_scales

    !> The uniform initial value `Conditions.json` states for an equation not solved.
    !>
    !> Fails by `error stop` when there is none: the closure needs a value for
    !> every potential, and none is assumed.
    function stated_initial_value(self, target, name) result(value)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        integer(int32), intent(in) :: target
        character(len=*), intent(in) :: name
        real(real64) :: value

        character(len=:), allocatable :: method
        logical :: stated

        value = 0.0_real64
        call self%input%get_initial_condition(target, method, value, stated)
        if (.not. stated) then
            write (*, '(a)') "The "//name//" equation is not solved, so initial_conditions."//name// &
                " must give the value it is held at"
            error stop "An equation that is not solved needs a uniform initial value"
        end if
        if (method /= IC_METHODS%to_name(IC_METHODS_UNIFORM)) error stop "A held potential must be uniform"
    end function stated_initial_value

    !> Create one PetscFE per table entry and attach it to the DM.
    subroutine build_fields(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        PetscFE :: fe, first
        PetscBool :: is_simplex
        PetscErrorCode :: ierr
        integer(int32) :: f
        integer(c_int) :: cerr

        call DMPlexIsSimplex(self%dm, is_simplex, ierr)
        if (ierr /= 0) error stop "PETSc could not read the cell shape"
        if ((is_simplex .neqv. PETSC_TRUE) .and. self%flux_field >= 0) call verify_rectangular_cells(self%dm)

        do f = 1, self%num_fields
            associate (entry => self%fields(f))
                call petscfptrappush_(PETSC_FP_TRAP_OFF_LOCAL, cerr)
                if (entry%role == ROLE_FLUX) then
                    call set_flux_space_options(trim(entry%name)//"_", is_simplex)
                    call PetscFECreateDefault(PETSC_COMM_WORLD, PLANE_DIMENSION, &
                                              PLANE_DIMENSION, is_simplex, &
                                              trim(entry%name)//"_", QUADRATURE_ORDER, fe, ierr)
                else
                    call PetscFECreateLagrange(PETSC_COMM_WORLD, PLANE_DIMENSION, &
                                               1, is_simplex, &
                                               self%degree(entry%physics_id), &
                                               QUADRATURE_ORDER, fe, ierr)
                end if
                call petscfptrappop_(cerr)
                if (ierr /= 0) error stop "PETSc could not build the basis of a field"
                if (f == 1) then
                    first = fe
                else
                    call PetscFECopyQuadrature(first, fe, ierr)
                    if (ierr /= 0) error stop "PETSc could not share the quadrature between fields"
                end if
                call PetscObjectSetName(PetscObjectCast(fe), trim(entry%name), ierr)
                if (ierr == 0) call DMSetField(self%dm, entry%number, PETSC_NULL_DMLABEL, PetscObjectCast(fe), ierr)
                if (ierr /= 0) error stop "PETSc could not attach a field"
                if (f > 1) call PetscFEDestroy(fe, ierr)
            end associate
        end do
        call PetscFEDestroy(first, ierr)

        call DMCreateDS(self%dm, ierr)
        if (ierr /= 0) error stop "PETSc could not build the discrete system"
    end subroutine build_fields

    !> The options of a lowest-order Raviart-Thomas space under `prefix`.
    !>
    !> PETSc's `snes/tutorials/ex24.c` spaces: the trimmed polynomial space on
    !> a simplex, and the sum of two tensor-product spaces on a quadrilateral.
    !> Each is set only when the run has not named it, so a command line can
    !> still change it.
    subroutine set_flux_space_options(prefix, is_simplex)
        implicit none (type, external)
        character(len=*), intent(in) :: prefix
        PetscBool, intent(in) :: is_simplex

        if (is_simplex .eqv. PETSC_TRUE) then
            call set_default_option("-"//prefix//"petscspace_type", "ptrimmed")
            call set_default_option("-"//prefix//"petscspace_degree", "0")
            call set_default_option("-"//prefix//"petscspace_components", "2")
            call set_default_option("-"//prefix//"petscspace_ptrimmed_form_degree", "-1")
        else
            call set_default_option("-"//prefix//"petscspace_type", "sum")
            call set_default_option("-"//prefix//"petscspace_degree", "1")
            call set_default_option("-"//prefix//"petscspace_variables", "2")
            call set_default_option("-"//prefix//"petscspace_components", "2")
            call set_default_option("-"//prefix//"petscspace_sum_spaces", "2")
            call set_default_option("-"//prefix//"petscspace_sum_concatenate", "true")
            ! The first component: degree one in x, zero in z; the second the reverse.
            call set_default_option("-"//prefix//"sumcomp_0_petscspace_variables", "2")
            call set_default_option("-"//prefix//"sumcomp_0_petscspace_type", "tensor")
            call set_default_option("-"//prefix//"sumcomp_0_petscspace_tensor_spaces", "2")
            call set_default_option("-"//prefix//"sumcomp_0_petscspace_tensor_uniform", "false")
            call set_default_option("-"//prefix//"sumcomp_0_tensorcomp_0_petscspace_degree", "1")
            call set_default_option("-"//prefix//"sumcomp_0_tensorcomp_1_petscspace_degree", "0")
            call set_default_option("-"//prefix//"sumcomp_1_petscspace_variables", "2")
            call set_default_option("-"//prefix//"sumcomp_1_petscspace_type", "tensor")
            call set_default_option("-"//prefix//"sumcomp_1_petscspace_tensor_spaces", "2")
            call set_default_option("-"//prefix//"sumcomp_1_petscspace_tensor_uniform", "false")
            call set_default_option("-"//prefix//"sumcomp_1_tensorcomp_0_petscspace_degree", "0")
            call set_default_option("-"//prefix//"sumcomp_1_tensorcomp_1_petscspace_degree", "1")
        end if
        call set_default_option("-"//prefix//"petscdualspace_type", "lagrange")
        call set_default_option("-"//prefix//"petscdualspace_order", "1")
        call set_default_option("-"//prefix//"petscdualspace_form_degree", "-1")
        call set_default_option("-"//prefix//"petscdualspace_lagrange_trimmed", "true")
        call set_default_option("-"//prefix//"petscdualspace_lagrange_continuity", "true")
    end subroutine set_flux_space_options

    !> Refuse any cell that is not an axis-aligned rectangle of positive area.
    !>
    !> The facet-flux reconstruction and the RT pushforward assume one affine
    !> map per cell with a diagonal Jacobian; a warped quadrilateral has none.
    subroutine verify_rectangular_cells(dm)
        implicit none (type, external)
        DM, intent(in) :: dm

        PetscScalar, pointer :: cell_coordinates(:)
        PetscSection :: coordinate_section
        Vec :: coordinates
        DM :: coordinate_dm
        PetscInt :: cell, c_start, c_end, closure_size
        PetscErrorCode :: ierr
        real(real64) :: corners(PLANE_DIMENSION, 4), edge_a(PLANE_DIMENSION), edge_b(PLANE_DIMENSION)
        real(real64) :: tolerance
        integer(int32) :: v

        call DMPlexGetHeightStratum(dm, 0, c_start, c_end, ierr)
        if (ierr == 0) call DMGetCoordinateDM(dm, coordinate_dm, ierr)
        if (ierr == 0) call DMGetCoordinatesLocal(dm, coordinates, ierr)
        if (ierr == 0) call DMGetCoordinateSection(dm, coordinate_section, ierr)
        if (ierr /= 0) error stop "PETSc could not read the cell coordinates"

        do cell = c_start, c_end - 1
            nullify (cell_coordinates)
            closure_size = 0
            call DMPlexVecGetClosure(coordinate_dm, coordinate_section, coordinates, cell, &
                                     closure_size, cell_coordinates, ierr)
            if (ierr /= 0 .or. closure_size /= 4*PLANE_DIMENSION) then
                error stop "A mixed field on quadrilaterals needs cells of four vertices"
            end if
            do v = 1, 4
                corners(:, v) = cell_coordinates((v - 1)*PLANE_DIMENSION + 1:v*PLANE_DIMENSION)
            end do
            call DMPlexVecRestoreClosure(coordinate_dm, coordinate_section, coordinates, cell, &
                                         closure_size, cell_coordinates, ierr)
            edge_a = corners(:, 2) - corners(:, 1)
            edge_b = corners(:, 4) - corners(:, 1)
            ! A geometric tolerance: mesh files carry coordinates rounded near 1e-14.
            tolerance = 1.0e-9_real64*max(norm2(edge_a), norm2(edge_b))
            if (maxval(abs(corners(:, 3) - (corners(:, 1) + edge_a + edge_b))) > tolerance &
                .or. edge_a(1)*edge_b(2) - edge_a(2)*edge_b(1) <= 0.0_real64 &
                .or. .not. ((abs(edge_a(2)) <= tolerance .and. abs(edge_b(1)) <= tolerance) .or. &
                            (abs(edge_a(1)) <= tolerance .and. abs(edge_b(2)) <= tolerance))) then
                error stop "A mixed field on quadrilaterals needs axis-aligned rectangles"
            end if
        end do
    end subroutine verify_rectangular_cells

    !> Tell the physics which components of a point are which field.
    !>
    !> Heat is conducted, and carried by the liquid wherever water moves unless
    !> the input turns that advection off. A `nodal` water field assembles its
    !> Darcy term outside the cell loop.
    subroutine set_physics_layout(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        call self%physics%set_layout(int(self%temperature_field, int32), int(self%flux_field, int32), &
                                     int(self%pressure_field, int32), self%input%is_heat_advection_enabled(), &
                                     self%nodal_flux)
    end subroutine set_physics_layout

    module subroutine store_constants(self, ierr)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        PetscErrorCode, intent(inout) :: ierr

        call self%physics%set_scales(self%flux_scale, self%pressure_scale, self%length_scale, self%temperature_scale, &
                                     self%thermal_scale, self%density, self%gravity, self%fixed_temperature, &
                                     self%fixed_pressure)
        call self%physics%set_step(self%dt, self%bdf_weights)
        ierr = 0
    end subroutine store_constants

    !> The cell-wise coefficients and the accepted state, as auxiliary fields.
    subroutine build_auxiliary(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        PetscFE :: first
        PetscObject :: discretisation
        PetscErrorCode :: ierr
        PetscInt :: temperature_order, pressure_order

        call DMGetField(self%dm, 0, PETSC_NULL_DMLABEL, discretisation, ierr)
        if (ierr /= 0) error stop "PETSc could not read the first field"
        first%v = discretisation%v

        temperature_order = 0
        if (self%temperature_field >= 0) temperature_order = self%degree(PHYSICS_TYPES_THERMAL)
        pressure_order = 0
        if (self%pressure_field >= 0 .and. self%flux_field < 0) then
            pressure_order = self%degree(PHYSICS_TYPES_HYDRAULIC)
        end if

        call DMClone(self%dm, self%aux_dm, ierr)
        if (ierr /= 0) error stop "PETSc could not clone the mesh for the auxiliary fields"
        call add_aux_field(self%aux_dm, AUX_INVERSE_MOBILITY, "inverse_mobility", PLANE_DIMENSION**2, &
                           0, first)
        call add_aux_field(self%aux_dm, AUX_MATERIAL, "material", 1, 0, first)
        call add_aux_field(self%aux_dm, AUX_SOURCE, "source", 1, 0, first)
        call add_aux_field(self%aux_dm, AUX_TEMPERATURE_OLD, "temperature_old", 1, temperature_order, first)
        call add_aux_field(self%aux_dm, AUX_PRESSURE_OLD, "pressure_old", 1, pressure_order, first)
        call add_aux_field(self%aux_dm, AUX_TEMPERATURE_OLDER, "temperature_older", 1, temperature_order, first)
        call add_aux_field(self%aux_dm, AUX_PRESSURE_OLDER, "pressure_older", 1, pressure_order, first)

        call DMCreateDS(self%aux_dm, ierr)
        if (ierr == 0) call DMCreateLocalVector(self%aux_dm, self%auxiliary, ierr)
        if (ierr == 0) call VecSet(self%auxiliary, 0.0_real64, ierr)
        if (ierr == 0) call DMSetAuxiliaryVec(self%dm, PETSC_NULL_DMLABEL, 0, 0, &
                                              self%auxiliary, ierr)
        if (ierr /= 0) error stop "PETSc could not build the auxiliary vector"

        call store_materials(self)

        call DMCreateLocalVector(self%aux_dm, self%accepted_auxiliary, ierr)
        if (ierr == 0) call VecCopy(self%auxiliary, self%accepted_auxiliary, ierr)
        if (ierr /= 0) error stop "PETSc could not copy the auxiliary vector"
    end subroutine build_auxiliary

    subroutine add_aux_field(dm, field, name, num_components, order, first)
        implicit none (type, external)
        DM, intent(inout) :: dm
        integer(int32), intent(in) :: field
        character(len=*), intent(in) :: name
        integer(int32), intent(in) :: num_components
        PetscInt, intent(in) :: order
        PetscFE, intent(in) :: first

        PetscFE :: fe
        PetscBool :: is_simplex
        PetscErrorCode :: ierr
        integer(c_int) :: cerr

        call DMPlexIsSimplex(dm, is_simplex, ierr)
        call petscfptrappush_(PETSC_FP_TRAP_OFF_LOCAL, cerr)
        call PetscFECreateLagrange(PETSC_COMM_WORLD, PLANE_DIMENSION, &
                                   num_components, is_simplex, order, QUADRATURE_ORDER, fe, ierr)
        call petscfptrappop_(cerr)
        if (ierr == 0) call PetscFECopyQuadrature(first, fe, ierr)
        if (ierr == 0) call PetscObjectSetName(PetscObjectCast(fe), name, ierr)
        if (ierr == 0) call DMSetField(dm, field - 1, PETSC_NULL_DMLABEL, PetscObjectCast(fe), ierr)
        if (ierr /= 0) error stop "PETSc could not build an auxiliary field"
        call PetscFEDestroy(fe, ierr)
    end subroutine add_aux_field

    !> Write each cell's closure slot and saturated inverse mobility.
    subroutine store_materials(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        PetscSection :: section
        PetscScalar, pointer :: raw(:)
        PetscInt :: cell, c_start, c_end, offset, material
        PetscErrorCode :: ierr
        real(real64) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION), conductivity(PLANE_DIMENSION, PLANE_DIMENSION)
        integer(int32) :: slot, k
        logical :: ok

        call DMGetLocalSection(self%aux_dm, section, ierr)
        if (ierr == 0) call DMPlexGetHeightStratum(self%aux_dm, 0, c_start, c_end, ierr)
        if (ierr == 0) call VecGetArray(self%auxiliary, raw, ierr)
        if (ierr /= 0) error stop "PETSc could not open the auxiliary vector"

        do cell = c_start, c_end - 1
            call DMGetLabelValue(self%aux_dm, "Cell Sets", cell, material, ierr)
            slot = findloc(self%material_ids, material, dim=1)
            if (slot == 0 .and. size(self%material_ids) == 1) slot = 1
            if (slot == 0) error stop "A mesh cell carries a region no material of Basic.json defines"

            conductivity = 0.0_real64
            do k = 1, PLANE_DIMENSION
                conductivity(k, k) = self%physics%get_saturated_conductivity(slot)
            end do
            ! A run without gravity still needs the mobility's units.
            call invert_mobility(conductivity, self%density, gravity_acceleration, inverse_mobility, ok)
            if (.not. ok) error stop "An impermeable region is a different model, not a small conductivity"

            call PetscSectionGetFieldOffset(section, cell, AUX_INVERSE_MOBILITY - 1, offset, ierr)
            raw(offset + 1:offset + PLANE_DIMENSION**2) = inverse_mobility
            call PetscSectionGetFieldOffset(section, cell, AUX_MATERIAL - 1, offset, ierr)
            raw(offset + 1) = real(slot, real64)
            call PetscSectionGetFieldOffset(section, cell, AUX_SOURCE - 1, offset, ierr)
            raw(offset + 1) = 0.0_real64
        end do
        call VecRestoreArray(self%auxiliary, raw, ierr)
    end subroutine store_materials

    !> \(\Lambda^{-1}=\rho g\,K^{-1}\), row major, from a saturated conductivity \(K\) in m/s.
    !>
    !> Fails by returning `ok = .false.` on a nonpositive density or gravity, or
    !> a tensor that is not symmetric positive definite.
    subroutine invert_mobility(conductivity, density, gravity_magnitude, inverse_mobility, ok)
        implicit none (type, external)
        real(real64), intent(in) :: conductivity(PLANE_DIMENSION, PLANE_DIMENSION)
        real(real64), intent(in) :: density
        real(real64), intent(in) :: gravity_magnitude
        real(real64), intent(inout) :: inverse_mobility(PLANE_DIMENSION*PLANE_DIMENSION)
        logical, intent(inout) :: ok

        real(real64) :: determinant, weight, asymmetry, scale

        ok = .false.
        if (density <= 0.0_real64 .or. gravity_magnitude <= 0.0_real64) return
        scale = maxval(abs(conductivity))
        if (scale <= 0.0_real64) return
        asymmetry = abs(conductivity(1, 2) - conductivity(2, 1))
        if (asymmetry > 1.0e-12_real64*scale) return
        determinant = conductivity(1, 1)*conductivity(2, 2) - conductivity(1, 2)*conductivity(2, 1)
        if (conductivity(1, 1) <= 0.0_real64 .or. conductivity(2, 2) <= 0.0_real64) return
        if (determinant <= 0.0_real64) return
        weight = density*gravity_magnitude/determinant
        inverse_mobility(1) = weight*conductivity(2, 2)
        inverse_mobility(2) = -weight*conductivity(1, 2)
        inverse_mobility(3) = -weight*conductivity(2, 1)
        inverse_mobility(4) = weight*conductivity(1, 1)
        ok = .true.
    end subroutine invert_mobility

    !> Register every condition of `Conditions.json` in the role its space gives it.
    !>
    !> Fails by `error stop` naming the condition when its role has no
    !> implementation in that space: a state-dependent flux on a mixed field,
    !> and seepage.
    subroutine add_boundaries(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout), target :: self

        type(type_config_bc), allocatable :: configs(:)
        integer(int32) :: id, condition, slot, boundary_id
        logical :: mixed
        integer(int32) :: bc_kind

        do id = 1, PHYSICS_TYPES_COUNT
            if (.not. self%is_active(id)) cycle
            call input_translator%execute(self%input, id, configs)
            if (.not. allocated(configs)) allocate (configs(0))
            call self%physics%install_boundary_conditions(id, configs)
            call copy_boundary_label(self, id, configs)
            mixed = self%space(id) == FE_SPACES_MIXED
            if (mixed) call close_unlisted_boundary(self, configs)

            do condition = 1, size(configs)
                call configs(condition)%get_values(boundary_id=boundary_id, bc_kind=bc_kind)
                call report_boundary(self, id, boundary_id)
                select case (role_of(bc_kind))
                case (CONDITION_POTENTIAL)
                    if (mixed) then
                        ! The natural condition of the flux row, integrated by the face assembly.
                        slot = add_slot(self, id, condition, ROLE_POTENTIAL, SLOT_POTENTIAL, boundary_id)
                    else
                        slot = add_slot(self, id, condition, ROLE_POTENTIAL, SLOT_ESSENTIAL_POTENTIAL, boundary_id)
                        call add_essential(self, slot)
                    end if
                case (CONDITION_FLUX)
                    if (mixed) then
                        if (.not. is_constant_flux(bc_kind)) call refuse(id, boundary_id)
                        slot = add_slot(self, id, condition, ROLE_FLUX, SLOT_ESSENTIAL_FLUX, boundary_id)
                        call record_facet_normals(self, boundary_id, slot)
                        call add_essential(self, slot)
                    else
                        slot = add_slot(self, id, condition, ROLE_POTENTIAL, SLOT_INFLOW, boundary_id)
                    end if
                case (CONDITION_SWITCHING)
                    ! A seepage face of a Lagrange pressure: its flux enters naturally
                    ! and the variable bounds of the solve switch it to a pressure.
                    if (mixed .or. id /= PHYSICS_TYPES_HYDRAULIC) call refuse(id, boundary_id)
                    slot = add_slot(self, id, condition, ROLE_POTENTIAL, SLOT_SEEPAGE, boundary_id)
                    self%num_seepage = self%num_seepage + 1
                    self%seepage_slots(self%num_seepage) = slot
                    self%seepage_ids(self%num_seepage) = boundary_id
                case default
                    call refuse(id, boundary_id)
                end select
            end do
            deallocate (configs)
        end do
    contains
        subroutine refuse(physics_id, boundary)
            implicit none (type, external)
            integer(int32), intent(in) :: physics_id, boundary
            write (*, '(a,i0)') "Not implemented: this "//PHYSICS_TYPES%to_name(physics_id)// &
                " condition in its space, on boundary ", boundary
            error stop "A boundary condition has no implementation in the space of its equation"
        end subroutine refuse
    end subroutine add_boundaries

    !> Log how many facets of the whole mesh carry a condition's boundary id.
    !>
    !> A condition on an id the mesh does not carry would otherwise do nothing
    !> without saying so.
    subroutine report_boundary(self, id, boundary_id)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        integer(int32), intent(in) :: id, boundary_id

        PetscInt :: local, total
        PetscErrorCode :: ierr

        call DMGetStratumSize(self%dm, "Face Sets", boundary_id, local, ierr)
        if (ierr /= 0) error stop "PETSc could not count a boundary"
        total = local
        call self%comm%compute_global_sum(total, ierr)
        if (ierr /= 0) error stop "MPI could not count a boundary"
        call global_logger%log_information(trim(PHYSICS_TYPES%to_name(id))//" condition on boundary "//to_text(boundary_id)// &
                                           ": "//to_text(total)//" facets")
        if (total == 0) error stop "A condition of Conditions.json names a boundary the mesh does not carry"
    end subroutine report_boundary

    !> Whether a condition prescribes the potential, an inflow, or switches between them.
    pure integer(int32) function role_of(kind)
        implicit none (type, external)
        integer(int32), intent(in) :: kind

        if (kind == THERMAL_BC_TYPES_DIRICHLET .or. kind == HYDRAULIC_BC_TYPES_DIRICHLET) then
            role_of = CONDITION_POTENTIAL
        else if (kind == HYDRAULIC_BC_TYPES_SEEPAGE) then
            role_of = CONDITION_SWITCHING
        else
            role_of = CONDITION_FLUX
        end if
    end function role_of

    !> Whether an inflow condition does not depend on the state.
    pure logical function is_constant_flux(kind)
        implicit none (type, external)
        integer(int32), intent(in) :: kind

        is_constant_flux = (kind == THERMAL_BC_TYPES_FLUX .or. kind == HYDRAULIC_BC_TYPES_FLUX)
    end function is_constant_flux

    !> The zero-based number of the table field of equation `id` and `role`.
    function field_of(self, id, role) result(number)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        integer(int32), intent(in) :: id, role
        integer(int32) :: number

        integer(int32) :: f

        do f = 1, self%num_fields
            if (self%fields(f)%physics_id == id .and. self%fields(f)%role == role) then
                number = self%fields(f)%number
                return
            end if
        end do
        error stop "The field table has no such field"
    end function field_of

    !> Register a condition's slot with the scales of the field it reads and the row it enters.
    function add_slot(self, id, condition, role, kind, boundary_id) result(slot)
        implicit none (type, external)
        class(type_ftcms), intent(inout), target :: self
        integer(int32), intent(in) :: id, condition, role
        !> `SLOT_*`: what the condition does to the weak form.
        integer(int32), intent(in) :: kind
        !> The "Face Sets" value of the condition.
        integer(int32), intent(in) :: boundary_id
        integer(int32) :: slot

        real(real64) :: unknown_scale, row_scale

        if (id == PHYSICS_TYPES_THERMAL) then
            unknown_scale = self%temperature_scale
            row_scale = 1.0_real64/self%thermal_scale
        else if (role == ROLE_FLUX) then
            unknown_scale = self%flux_scale
            row_scale = 1.0_real64
        else
            unknown_scale = self%pressure_scale
            row_scale = self%length_scale/self%flux_scale
        end if
        slot = self%physics%add_boundary_slot(kind, id, condition, field_of(self, id, role), unknown_scale, row_scale, &
                                              boundary_label(id), boundary_id)
    end function add_slot

    !> Hand an essential slot to PETSc, which constrains its degrees of freedom.
    subroutine add_essential(self, slot)
        implicit none (type, external)
        class(type_ftcms), intent(inout), target :: self
        integer(int32), intent(in) :: slot

        integer(c_int) :: cerr

        cerr = 0
        call self%physics%register_essential(transfer(self%dm%v, c_null_ptr), slot, boundary_name(slot), cerr)
        if (cerr /= 0) error stop "PETSc rejected an essential boundary condition"
    end subroutine add_essential

    !> Hand the registry the end points and outward unit normals of a boundary's local facets.
    !>
    !> The outward side is the one away from the facet's single cell.
    subroutine record_facet_normals(self, boundary_id, slot)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        integer(int32), intent(in) :: boundary_id, slot

        IS :: facets
        Vec :: coordinates
        PetscSection :: coordinate_section
        PetscScalar, pointer :: xyz(:)
        PetscInt, pointer :: points(:), cone(:), support(:)
        PetscInt :: k, offset
        PetscReal :: volume, centroid(3), normal(3)
        PetscErrorCode :: ierr
        real(real64), allocatable :: starts(:, :), ends(:, :), normals(:, :)
        real(real64) :: tangent(PLANE_DIMENSION), outward(PLANE_DIMENSION)
        integer(int32) :: count

        allocate (starts(PLANE_DIMENSION, 0), ends(PLANE_DIMENSION, 0), normals(PLANE_DIMENSION, 0))
        if (.not. stratum_is_empty(self%dm, boundary_id)) then
            call DMGetStratumIS(self%dm, "Face Sets", boundary_id, facets, ierr)
            if (ierr /= 0) error stop "PETSc could not read a boundary"
            call DMGetCoordinatesLocal(self%dm, coordinates, ierr)
            call DMGetCoordinateSection(self%dm, coordinate_section, ierr)
            call VecGetArrayRead(coordinates, xyz, ierr)
            call ISGetIndices(facets, points, ierr)
            deallocate (starts, ends, normals)
            allocate (starts(PLANE_DIMENSION, size(points)), ends(PLANE_DIMENSION, size(points)), &
                      normals(PLANE_DIMENSION, size(points)))
            count = 0
            do k = 1, size(points)
                call DMPlexGetSupport(self%dm, points(k), support, ierr)
                if (size(support) /= 1) cycle
                count = count + 1
                call DMPlexGetCone(self%dm, points(k), cone, ierr)
                call PetscSectionGetOffset(coordinate_section, cone(1), offset, ierr)
                starts(:, count) = xyz(offset + 1:offset + PLANE_DIMENSION)
                call PetscSectionGetOffset(coordinate_section, cone(2), offset, ierr)
                ends(:, count) = xyz(offset + 1:offset + PLANE_DIMENSION)
                call DMPlexComputeCellGeometryFVM(self%dm, support(1), volume, centroid, normal, ierr)
                call DMPlexRestoreCone(self%dm, points(k), cone, ierr)
                call DMPlexRestoreSupport(self%dm, points(k), support, ierr)
                tangent = ends(:, count) - starts(:, count)
                outward = [tangent(2), -tangent(1)]/norm2(tangent)
                if (dot_product(outward, starts(:, count) - centroid(1:PLANE_DIMENSION)) < 0.0_real64) then
                    outward = -outward
                end if
                normals(:, count) = outward
            end do
            call ISRestoreIndices(facets, points, ierr)
            call ISDestroy(facets, ierr)
            call VecRestoreArrayRead(coordinates, xyz, ierr)
            starts = starts(:, :count)
            ends = ends(:, :count)
            normals = normals(:, :count)
        end if
        call self%physics%set_facets(slot, starts, ends, normals)
    end subroutine record_facet_normals

    !> Close to flow every boundary facet no condition of a mixed equation names.
    !>
    !> In a mixed space the natural condition is a zero potential, not a zero
    !> flux, so the boundary a project leaves unstated would otherwise drain.
    !> This keeps an unstated boundary closed, as it is for a `lagrange` field.
    subroutine close_unlisted_boundary(self, configs)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        type(type_config_bc), intent(in) :: configs(:)

        DMLabel :: closed
        IS :: listed
        PetscInt, pointer :: points(:)
        PetscInt :: k
        PetscErrorCode :: ierr
        integer(int32) :: condition
        integer(c_int) :: cerr
        integer(int32) :: boundary_id

        call DMCreateLabel(self%dm, CLOSED_LABEL, ierr)
        if (ierr == 0) call DMGetLabel(self%dm, CLOSED_LABEL, closed, ierr)
        if (ierr == 0) call DMPlexMarkBoundaryFaces(self%dm, 1, closed, ierr)
        if (ierr /= 0) error stop "PETSc could not mark the boundary"
        do condition = 1, size(configs)
            call configs(condition)%get_values(boundary_id=boundary_id)
            if (stratum_is_empty(self%dm, boundary_id)) cycle
            call DMGetStratumIS(self%dm, "Face Sets", boundary_id, listed, ierr)
            if (ierr /= 0) error stop "PETSc could not read a boundary"
            call ISGetIndices(listed, points, ierr)
            do k = 1, size(points)
                call DMLabelClearValue(closed, points(k), 1, ierr)
            end do
            call ISRestoreIndices(listed, points, ierr)
            call ISDestroy(listed, ierr)
        end do
        cerr = 0
        call self%physics%register_closed_boundary(transfer(self%dm%v, c_null_ptr), CLOSED_LABEL, 1_int32, &
                                                   int(self%flux_field, int32), cerr)
        if (cerr /= 0) error stop "PETSc rejected the closed boundary"
    end subroutine close_unlisted_boundary

    !> The boundary label of one equation: a copy of "Face Sets" for its conditions.
    !>
    !> PETSc keys a boundary's auxiliary vector by (label, value) alone, so two
    !> equations with conditions on the same boundary id need two labels for
    !> their kernels to find their own slots.
    pure function boundary_label(id) result(name)
        implicit none (type, external)
        integer(int32), intent(in) :: id
        character(len=:), allocatable :: name

        name = trim(PHYSICS_TYPES%to_name(id))//"_boundaries"
    end function boundary_label

    !> Copy the "Face Sets" points of every listed boundary id into the equation's label.
    subroutine copy_boundary_label(self, id, configs)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        integer(int32), intent(in) :: id
        type(type_config_bc), intent(in) :: configs(:)

        IS :: points
        PetscInt, pointer :: indices(:)
        PetscInt :: k, value
        PetscErrorCode :: ierr
        integer(int32) :: condition

        call DMCreateLabel(self%dm, boundary_label(id), ierr)
        if (ierr /= 0) error stop "PETSc could not create a boundary label"
        do condition = 1, size(configs)
            call configs(condition)%get_values(boundary_id=value)
            if (stratum_is_empty(self%dm, value)) cycle
            call DMGetStratumIS(self%dm, "Face Sets", value, points, ierr)
            if (ierr /= 0) error stop "PETSc could not read a boundary"
            call ISGetIndices(points, indices, ierr)
            do k = 1, size(indices)
                call DMSetLabelValue(self%dm, boundary_label(id), indices(k), value, ierr)
            end do
            call ISRestoreIndices(points, indices, ierr)
            call ISDestroy(points, ierr)
        end do
    end subroutine copy_boundary_label

    pure function boundary_name(slot) result(name)
        implicit none (type, external)
        integer(int32), intent(in) :: slot
        character(len=24) :: name

        write (name, '(a,i0)') "condition-", slot
    end function boundary_name

    !> The uniform initial state, published as the accepted one.
    subroutine set_initial_state(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        PetscSection :: section
        PetscScalar, pointer :: raw(:)
        PetscInt :: point, p_start, p_end, offset, num_dofs
        PetscErrorCode :: ierr
        Vec :: local

        call DMCreateGlobalVector(self%dm, self%solution, ierr)
        if (ierr == 0) call PetscObjectSetName(PetscObjectCast(self%solution), "solution", ierr)
        if (ierr == 0) call DMCreateGlobalVector(self%dm, self%old_solution, ierr)
        if (ierr == 0) call DMCreateLocalVector(self%dm, self%local_solution, ierr)
        if (ierr == 0) call DMGetLocalVector(self%dm, local, ierr)
        if (ierr == 0) call VecZeroEntries(local, ierr)
        if (ierr == 0) call DMGetLocalSection(self%dm, section, ierr)
        if (ierr == 0) call PetscSectionGetChart(section, p_start, p_end, ierr)
        if (ierr == 0) call VecGetArray(local, raw, ierr)
        if (ierr /= 0) error stop "PETSc could not create the solution"

        do point = p_start, p_end - 1
            if (self%temperature_field >= 0) then
                call PetscSectionGetFieldDof(section, point, self%temperature_field, num_dofs, ierr)
                if (num_dofs > 0) then
                    call PetscSectionGetFieldOffset(section, point, self%temperature_field, offset, ierr)
                    raw(offset + 1:offset + num_dofs) = self%initial_temperature/self%temperature_scale
                end if
            end if
            if (self%pressure_field >= 0) then
                call PetscSectionGetFieldDof(section, point, self%pressure_field, num_dofs, ierr)
                if (num_dofs > 0) then
                    call PetscSectionGetFieldOffset(section, point, self%pressure_field, offset, ierr)
                    raw(offset + 1:offset + num_dofs) = self%initial_pressure/self%pressure_scale
                end if
            end if
        end do
        call VecRestoreArray(local, raw, ierr)

        call DMLocalToGlobalBegin(self%dm, local, INSERT_VALUES, self%solution, ierr)
        if (ierr == 0) call DMLocalToGlobalEnd(self%dm, local, INSERT_VALUES, self%solution, ierr)
        call DMRestoreLocalVector(self%dm, local, ierr)
        if (ierr == 0) call VecCopy(self%solution, self%old_solution, ierr)
        if (ierr /= 0) error stop "PETSc could not set the initial state"

        self%time = self%start_time
        call self%physics%set_time(self%time)
        call publish_accepted_state(self, ierr)
        ! The initial state is its own history.
        if (ierr == 0) call publish_accepted_state(self, ierr)
        if (ierr == 0) call VecCopy(self%auxiliary, self%accepted_auxiliary, ierr)
        if (ierr == 0) call VecDuplicate(self%solution, self%older_solution, ierr)
        if (ierr == 0) call VecDuplicate(self%solution, self%oldest_solution, ierr)
        if (ierr == 0) call VecCopy(self%solution, self%older_solution, ierr)
        if (ierr == 0) call VecCopy(self%solution, self%oldest_solution, ierr)
        if (ierr /= 0) error stop "PETSc could not publish the initial state"
        call build_error_weights(self)
    end subroutine set_initial_state

    !> The absolute tolerance of each potential's dofs, in units of the unknown.
    !>
    !> Flux dofs carry a zero mask: the error control measures the potentials,
    !> as `Conditions.json` states its tolerances for temperature and pressure.
    subroutine build_error_weights(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        PetscSection :: section
        PetscScalar, pointer :: tolerance_raw(:), mask_raw(:)
        PetscInt :: point, p_start, p_end, offset, num_dofs
        PetscErrorCode :: ierr
        Vec :: tolerance_local, mask_local

        call VecDuplicate(self%solution, self%error_tolerance, ierr)
        if (ierr == 0) call VecDuplicate(self%solution, self%error_mask, ierr)
        if (ierr == 0) call DMGetLocalVector(self%dm, tolerance_local, ierr)
        if (ierr == 0) call DMGetLocalVector(self%dm, mask_local, ierr)
        if (ierr == 0) call VecSet(tolerance_local, 1.0_real64, ierr)
        if (ierr == 0) call VecSet(mask_local, 0.0_real64, ierr)
        if (ierr == 0) call DMGetLocalSection(self%dm, section, ierr)
        if (ierr == 0) call PetscSectionGetChart(section, p_start, p_end, ierr)
        if (ierr == 0) call VecGetArray(tolerance_local, tolerance_raw, ierr)
        if (ierr == 0) call VecGetArray(mask_local, mask_raw, ierr)
        if (ierr /= 0) error stop "PETSc could not build the error weights"
        do point = p_start, p_end - 1
            if (self%temperature_field >= 0) then
                call PetscSectionGetFieldDof(section, point, self%temperature_field, num_dofs, ierr)
                if (num_dofs > 0) then
                    call PetscSectionGetFieldOffset(section, point, self%temperature_field, offset, ierr)
                    tolerance_raw(offset + 1:offset + num_dofs) = self%error_control%temperature_tolerance &
                                                                  /self%temperature_scale
                    mask_raw(offset + 1:offset + num_dofs) = 1.0_real64
                end if
            end if
            if (self%pressure_field >= 0) then
                call PetscSectionGetFieldDof(section, point, self%pressure_field, num_dofs, ierr)
                if (num_dofs > 0) then
                    call PetscSectionGetFieldOffset(section, point, self%pressure_field, offset, ierr)
                    tolerance_raw(offset + 1:offset + num_dofs) = self%error_control%pressure_tolerance &
                                                                  /self%pressure_scale
                    mask_raw(offset + 1:offset + num_dofs) = 1.0_real64
                end if
            end if
        end do
        call VecRestoreArray(tolerance_local, tolerance_raw, ierr)
        call VecRestoreArray(mask_local, mask_raw, ierr)
        call DMLocalToGlobalBegin(self%dm, tolerance_local, INSERT_VALUES, self%error_tolerance, ierr)
        call DMLocalToGlobalEnd(self%dm, tolerance_local, INSERT_VALUES, self%error_tolerance, ierr)
        call DMLocalToGlobalBegin(self%dm, mask_local, INSERT_VALUES, self%error_mask, ierr)
        call DMLocalToGlobalEnd(self%dm, mask_local, INSERT_VALUES, self%error_mask, ierr)
        call DMRestoreLocalVector(self%dm, tolerance_local, ierr)
        call DMRestoreLocalVector(self%dm, mask_local, ierr)
        if (ierr /= 0) error stop "PETSc could not build the error weights"
    end subroutine build_error_weights

    !> The nonlinear solver, configured from `Basic.json` under one prefix.
    !>
    !> JSON options are inserted under `SOLVER_PREFIX` only where the command
    !> line did not name them, so a command line overrides the project. The
    !> defaults are a direct solve with MUMPS and Deuflhard's `nleqerr` line
    !> search, which measures a trial step in the norm of the Newton correction:
    !> across a freezing front the latent rows dwarf their neighbours, and a
    !> residual-norm search shrinks steps that reduce the error.
    subroutine build_solver(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout), target :: self

        PetscErrorCode :: ierr
        character(len=16) :: count
        character(len=:), allocatable :: petsc_options
        integer(int32) :: max_iterations

        call self%input%get_solver_options(petsc_options, max_iterations)
        call insert_prefixed_options(petsc_options)
        write (count, '(i0)') max_iterations
        if (max_iterations > 0) call set_default_option("-"//SOLVER_PREFIX//"snes_max_it", trim(count))
        if (self%num_seepage > 0) then
            ! Seepage faces are bounds on the pressure: a variational inequality.
            call set_default_option("-"//SOLVER_PREFIX//"snes_type", "vinewtonrsls")
        else
            call set_default_option("-"//SOLVER_PREFIX//"snes_linesearch_type", "nleqerr")
        end if
        if (.not. option_is_set("-"//SOLVER_PREFIX//"pc_type")) then
            call set_default_option("-"//SOLVER_PREFIX//"ksp_type", "preonly")
            call set_default_option("-"//SOLVER_PREFIX//"pc_type", "lu")
            call set_default_option("-"//SOLVER_PREFIX//"pc_factor_mat_solver_type", "mumps")
        end if

        call SNESCreate(PETSC_COMM_WORLD, self%snes, ierr)
        if (ierr == 0) call SNESSetOptionsPrefix(self%snes, SOLVER_PREFIX, ierr)
        if (ierr == 0) call SNESSetDM(self%snes, self%dm, ierr)
        if (ierr == 0) call SNESSetFromOptions(self%snes, ierr)
        if (ierr /= 0) error stop "PETSc could not set up the nonlinear solver"
        call install_assembly(self)
        if (self%num_seepage > 0) then
            call VecDuplicate(self%solution, self%lower_bound, ierr)
            if (ierr == 0) call VecDuplicate(self%solution, self%upper_bound, ierr)
            if (ierr /= 0) error stop "PETSc could not create the variable bounds"
        end if
    end subroutine build_solver

    !> Size the assembly to the discretisation and hand it to the nonlinear solver.
    !>
    !> The callbacks' context is this engine, which therefore must not move while
    !> the solver lives.
    subroutine install_assembly(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout), target :: self

        type(type_assembly_handles) :: handles
        type(type_petscdm_hooks) :: hooks
        type(c_ptr) :: context
        PetscInt :: c_start, c_end
        PetscErrorCode :: ierr
        integer(c_int) :: cerr

        handles = handles_of(self)
        cerr = 0
        call self%volume%initialize(handles%dm, cerr, handles%aux_dm)
        if (cerr == 0) call self%faces%initialize(handles%dm, cerr, handles%aux_dm)
        if (cerr /= 0) error stop "The assembly does not support this discretisation"
        call DMPlexGetHeightStratum(self%dm, 0, c_start, c_end, ierr)
        if (ierr /= 0) error stop "PETSc could not count the cells"
        call self%physics%allocate_points(self%volume%get_num_points(), int(c_end - c_start, int32))
        if (self%nodal_flux) then
            call self%physics%install_nodal_flux(handles%dm, handles%aux_dm, handles%auxiliary, cerr)
            if (cerr /= 0) error stop "PETSc rejected the nodal flux"
        end if

        context = c_null_ptr
        select type (engine => self)
        type is (type_ftcms)
            context = c_loc(engine)
        class default
            error stop "The assembly is installed on a type_ftcms"
        end select
        call hooks%initialize(handles%dm)
        call hooks%set_snes_local_boundary(c_funloc(insert_essential), context, cerr)
        if (cerr == 0) call hooks%set_snes_local_residual(c_funloc(assemble_residual), context, cerr)
        if (cerr == 0) call hooks%set_snes_local_jacobian(c_funloc(assemble_jacobian), context, cerr)
        if (cerr /= 0) error stop "PETSc rejected the assembly callbacks"
    end subroutine install_assembly

    !> The C handles of the DMs and of the auxiliary vector an assembly reads.
    function handles_of(self) result(handles)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        type(type_assembly_handles) :: handles

        handles%dm = transfer(self%dm%v, c_null_ptr)
        handles%aux_dm = transfer(self%aux_dm%v, c_null_ptr)
        handles%auxiliary = transfer(self%auxiliary%v, c_null_ptr)
    end function handles_of

    module procedure insert_essential
        type(type_ftcms), pointer :: engine
        Vec :: local
        PetscScalar, pointer :: raw(:)
        integer(int32) :: k

        call c_f_pointer(context, engine)
        ierr = 0
        if (size(engine%essential_dofs) == 0) return
        local%v = transfer(local_x, local%v)
        call VecGetArray(local, raw, ierr)
        if (ierr /= 0) return
        do k = 1, size(engine%essential_dofs, kind=int32)
            raw(engine%essential_dofs(k)) = engine%essential_values(k)
        end do
        call VecRestoreArray(local, raw, ierr)
    end procedure insert_essential

    module procedure assemble_residual
        type(type_ftcms), pointer :: engine
        type(type_assembly_handles) :: handles
        logical :: ok

        call c_f_pointer(context, engine)
        handles = handles_of(engine)
        ierr = 0
        ok = .true.
        if (.not. c_associated(dm, handles%dm)) error stop "The assembly was installed for a different mesh"
        call engine%volume%compute_residual(engine%physics, local_x, local_f, ok, ierr, handles%auxiliary)
        if (ierr == 0) call engine%physics%compute_boundary_residual(engine%faces, local_x, local_f, ok, ierr, &
                                                                     handles%auxiliary)
    end procedure assemble_residual

    module procedure assemble_jacobian
        type(type_ftcms), pointer :: engine

        call c_f_pointer(context, engine)
        ierr = 0
        call fill_jacobian(engine, dm, local_x, preconditioner, ierr)
        if (ierr == 0 .and. .not. c_associated(jacobian, preconditioner)) then
            call fill_jacobian(engine, dm, local_x, jacobian, ierr)
        end if
    end procedure assemble_jacobian

    !> Overwrite one matrix with the Jacobian at a local state, assembled.
    subroutine fill_jacobian(engine, dm, local_x, matrix, ierr)
        implicit none (type, external)
        type(type_ftcms), intent(inout) :: engine
        type(c_ptr), intent(in) :: dm
        type(c_ptr), intent(in) :: local_x
        type(c_ptr), intent(in) :: matrix
        PetscErrorCode, intent(inout) :: ierr

        Mat :: target_matrix
        type(type_assembly_handles) :: handles
        logical :: ok

        handles = handles_of(engine)
        ok = .true.
        if (.not. c_associated(dm, handles%dm)) error stop "The assembly was installed for a different mesh"
        target_matrix%v = transfer(matrix, target_matrix%v)
        call MatZeroEntries(target_matrix, ierr)
        ! The boundary terms are left unassembled: the volume terms that follow finish the matrix.
        if (ierr == 0) call engine%physics%compute_boundary_jacobian(engine%faces, local_x, matrix, ok, ierr, &
                                                                     handles%auxiliary)
        if (ierr == 0) call engine%volume%compute_jacobian(engine%physics, local_x, matrix, ok, ierr, handles%auxiliary)
    end subroutine fill_jacobian

    !> Insert `-key value` pairs under the solver prefix, where not already set.
    subroutine insert_prefixed_options(options)
        implicit none (type, external)
        character(len=*), intent(in) :: options

        integer(int32) :: start, finish, next
        character(len=:), allocatable :: key, value

        start = 1
        do
            call next_token(options, start, finish)
            if (finish < start) exit
            key = options(start:finish)
            next = finish + 1
            if (key(1:1) /= "-") error stop "A PETSc option of Basic.json does not start with a dash"
            value = ""
            call next_token(options, next, finish)
            if (finish >= next) then
                if (options(next:next) /= "-") then
                    value = options(next:finish)
                    next = finish + 1
                end if
            end if
            call set_default_option("-"//SOLVER_PREFIX//key(2:), value)
            start = next
        end do
    end subroutine insert_prefixed_options

    !> The next blank-separated token of `text` from `start`: text(start:finish).
    pure subroutine next_token(text, start, finish)
        implicit none (type, external)
        character(len=*), intent(in) :: text
        integer(int32), intent(inout) :: start
        integer(int32), intent(inout) :: finish

        do while (start <= len(text))
            if (text(start:start) /= " ") exit
            start = start + 1
        end do
        finish = start - 1
        do while (finish < len(text))
            if (text(finish + 1:finish + 1) == " ") exit
            finish = finish + 1
        end do
    end subroutine next_token

    logical function option_is_set(key)
        implicit none (type, external)
        character(len=*), intent(in) :: key

        PetscBool :: found
        PetscErrorCode :: ierr

        call PetscOptionsHasName(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, key, found, ierr)
        option_is_set = (ierr == 0 .and. (found .eqv. PETSC_TRUE))
    end function option_is_set

    !> Set one option unless the run already carries it.
    subroutine set_default_option(key, value)
        implicit none (type, external)
        character(len=*), intent(in) :: key
        !> The value; empty for a flag, which PETSc then reads as given without one.
        character(len=*), intent(in) :: value

        PetscErrorCode :: ierr

        if (option_is_set(key)) return
        if (len(value) == 0) then
            ! A flag such as -snes_test_jacobian takes an optional number, so "true" would be read as a bad one.
            call PetscOptionsSetValue(PETSC_NULL_OPTIONS, key, PETSC_NULL_CHARACTER, ierr)
        else
            call PetscOptionsSetValue(PETSC_NULL_OPTIONS, key, value, ierr)
        end if
        if (ierr /= 0) error stop "PETSc rejected an option"
    end subroutine set_default_option

    !> The time window and the step controller of `Conditions.json`.
    subroutine read_time_controls(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        type(type_config_time) :: time
        type(type_config_time_ats) :: adaptive
        integer(int32) :: order
        logical :: adaptive_active, use_error_control

        call input_translator%execute(self%input, time)
        call input_translator%execute(self%input, adaptive)
        call time%get_values(start_time=self%start_time, end_time=self%end_time, target_bdf_order=order)
        self%target_order = min(max(order, 1), 2)
        call adaptive%get_values(active=adaptive_active, use_error_control=use_error_control)

        associate (error => self%error_control)
            error%active = adaptive_active .and. use_error_control
            call adaptive%get_values(error_rtol=error%relative_tolerance, error_atol_temperature=error%temperature_tolerance, &
                                     error_atol_pressure=error%pressure_tolerance, pi_k_p=error%proportional_gain, &
                                     pi_k_i=error%integral_gain, safety_factor=error%safety, &
                                     max_growth_rate=error%max_growth)
        end associate

        associate (control => self%step_control)
            call time%get_values(initial_step=control%initial)
            if (adaptive_active) then
                call adaptive%get_values(dt_min=control%minimum, dt_max=control%maximum, iter_min=control%iterations_low, &
                                         iter_max=control%iterations_high, scale_up=control%grow, &
                                         scale_down=control%shrink, scale_retry=control%retry)
            else
                control%minimum = control%initial
                control%maximum = control%initial
                control%grow = 1.0_real64
                control%shrink = 1.0_real64
            end if
            if (.not. (control%initial > 0.0_real64) .or. .not. (control%minimum > 0.0_real64) &
                .or. control%maximum < control%minimum) then
                error stop "The time steps of Conditions.json need positive, ordered bounds"
            end if
            if (control%grow < 1.0_real64 .or. control%shrink > 1.0_real64 .or. .not. (control%shrink > 0.0_real64) &
                .or. .not. (control%retry > 0.0_real64 .and. control%retry < 1.0_real64)) then
                error stop "The step factors of Conditions.json need growth at least one and reductions below it"
            end if
            if (control%iterations_low > control%iterations_high) then
                error stop "The iteration window of Conditions.json is not ordered"
            end if
            self%next_step = min(max(control%initial, control%minimum), control%maximum)
        end associate
        self%dt = self%next_step
    end subroutine read_time_controls

    pure function to_text(value) result(text)
        implicit none (type, external)
        integer(int32), intent(in) :: value
        character(len=:), allocatable :: text

        character(len=16) :: buffer

        write (buffer, '(i0)') value
        text = trim(buffer)
    end function to_text

    module subroutine destroy_ftcms(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        PetscErrorCode :: ierr

        if (.not. self%ready) return
        if (self%assimilation_enabled) call self%assimilation%destroy()
        call destroy_output(self)
        call SNESDestroy(self%snes, ierr)
        call VecDestroy(self%accepted_auxiliary, ierr)
        call VecDestroy(self%auxiliary, ierr)
        call VecDestroy(self%local_solution, ierr)
        call VecDestroy(self%old_solution, ierr)
        call VecDestroy(self%older_solution, ierr)
        call VecDestroy(self%oldest_solution, ierr)
        call VecDestroy(self%error_tolerance, ierr)
        call VecDestroy(self%error_mask, ierr)
        if (self%num_seepage > 0) then
            call VecDestroy(self%lower_bound, ierr)
            call VecDestroy(self%upper_bound, ierr)
        end if
        call VecDestroy(self%solution, ierr)
        call DMDestroy(self%aux_dm, ierr)
        call DMDestroy(self%dm, ierr)
        call self%faces%destroy()
        call self%volume%destroy()
        call self%physics%destroy()
        call self%input%destroy_mesh()
        self%ready = .false.
    end subroutine destroy_ftcms

end submodule ftcms_setup
