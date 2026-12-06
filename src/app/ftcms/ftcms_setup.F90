#include <petsc/finclude/petscdmplex.h>
#include <petsc/finclude/petscsnes.h>

!> Building the engine from the input, and taking it down again.
submodule(app_ftcms) ftcms_setup
    use, intrinsic :: iso_c_binding, only: c_int, c_ptr, c_funloc, c_null_ptr, c_bool, c_double, c_int32_t, c_loc, &
            c_f_pointer, c_associated
    use :: stdlib_logger, only:global_logger, information_level, warning_level
    use :: module_core, only:IC_TARGETS, IC_METHODS, &
                              type_config_ic, type_config_bc, type_config_time, type_config_time_ats, &
                              THERMAL_BC_TYPES, HYDRAULIC_BC_TYPES
    use :: core_physical_constants, only:gravity_acceleration, reference_water_density
    use :: module_input, only: BOUNDARY_TRANSLATOR, INITIAL_TRANSLATOR, TIME_TRANSLATOR
    use :: core_interop_petscds, only: type_petscdm_hooks
    use :: core_interop_petscfe_assembly, only: PETSCFE_ASSEMBLY
    use :: core_interop_petscfe_space, only: scalar_element
    use :: core_interop_petscplex, only: couple_plex
    use :: core_constants_ids, only: HYDRAULIC_BC_TYPES_DIRICHLET, &
            HYDRAULIC_BC_TYPES_SEEPAGE, IC_METHODS_UNIFORM, IC_TARGETS_HYDRAULIC, IC_TARGETS_POROSITY, IC_TARGETS_THERMAL, &
            PHYSICS_TYPES_COUNT, PHYSICS_TYPES_HYDRAULIC, PHYSICS_TYPES_THERMAL, THERMAL_BC_TYPES_DIRICHLET, &
            AUX_INVERSE_MOBILITY, AUX_MATERIAL, AUX_PRESSURE_OLD, AUX_PRESSURE_OLDER, &
            AUX_PRESSURE_OLDER_CONSTANT, AUX_PRESSURE_OLD_CONSTANT, AUX_SOURCE, AUX_TEMPERATURE_OLD, &
            AUX_TEMPERATURE_OLDER, AUX_TEMPERATURE_OLDER_CONSTANT, AUX_TEMPERATURE_OLD_CONSTANT, SLOT_ESSENTIAL_FLUX, &
            SLOT_ESSENTIAL_POTENTIAL, SLOT_FACE_INFLOW, SLOT_FACE_SEEPAGE, SLOT_INFLOW, SLOT_OPEN_FLUX, SLOT_POTENTIAL, &
            SLOT_SEEPAGE, SLOT_WEAK_POTENTIAL, FLUX_SPACES_BREZZI_DOUGLAS_MARINI
    use :: core_validation_check_status, only: check_status
    implicit none (type, external)

    !> The options prefix of the nonlinear solver and everything inside it.
    character(len=*), parameter :: SOLVER_PREFIX = "ftcms_"

    !> What the label of an equation's closed default ends in.
    character(len=*), parameter :: CLOSED_LABEL = "_closed_boundary"

    !> The role a condition plays: a prescribed potential, an inflow, or a switch between them.
    integer(int32), parameter :: CONDITION_POTENTIAL = 1
    integer(int32), parameter :: CONDITION_FLUX = 2
    integer(int32), parameter :: CONDITION_SWITCHING = 3

contains

    module subroutine initialize_ftcms(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout), target :: self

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
        call build_dm(self)
        call build_field_table(self)
        call install_materials(self)
        call choose_scales(self)
        call build_fields(self)
        call set_physics_layout(self)
        call store_constants(self)
        call build_auxiliary(self)
        call add_boundaries(self)
        call pin_constants(self)
        call build_section(self)
        call read_time_controls(self)
        call set_initial_state(self)
        call build_solver(self)
        self%ready = .true.

        call initialize_output(self)
        call initialize_assimilation(self)
        call write_output(self, force=.true.)
    end subroutine initialize_ftcms

    !> The solve DM: a copy of the input's mesh, whose cells are of the dimension of its coordinates, with the
    !> neighbours of this rank's cells where unknowns are coupled across faces.
    subroutine build_dm(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        DM :: mesh
        PetscInt :: dimension, coordinate_dimension
        PetscErrorCode :: ierr
        type(c_ptr) :: handle
        integer(c_int) :: cerr

        mesh%v = transfer(self%input%get_mesh_handle(), mesh%v)
        call DMGetDimension(mesh, dimension, ierr)
        call check_status(ierr, "PETSc could not report the mesh dimension")
        call DMGetCoordinateDim(mesh, coordinate_dimension, ierr)
        call check_status(ierr, "PETSc could not report the coordinate dimension")
        if (dimension /= coordinate_dimension) error stop "The cells are not of the dimension of their coordinates"
        self%dimension = dimension
        if (self%coupled) then
            call couple_plex(transfer(mesh%v, c_null_ptr), handle, cerr)
            call check_status(cerr, "PETSc could not copy the mesh")
            self%dm%v = transfer(handle, self%dm%v)
        else
            call DMClone(mesh, self%dm, ierr)
            call check_status(ierr, "PETSc could not copy the mesh")
        end if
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

        call INITIAL_TRANSLATOR%execute(self%input, IC_TARGETS_POROSITY, porosity)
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
    !> head over the length when that is larger. Heat flux: one kelvin over the
    !> length in a unit conductivity, so conduction is of the order of the conductivity.
    subroutine choose_scales(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        PetscReal :: low(3), high(3)
        PetscErrorCode :: ierr
        integer(int32) :: m
        integer(int32), allocatable :: axes(:)

        call DMGetBoundingBox(self%dm, low, high, ierr)
        if (ierr /= 0) error stop "PETSc could not measure the mesh"
        self%length_scale = maxval(high(1:self%dimension) - low(1:self%dimension))
        if (.not. (self%length_scale > 0.0_real64)) error stop "The mesh has no extent"

        self%flux_scale = 0.0_real64
        do m = 1, size(self%material_ids)
            self%flux_scale = max(self%flux_scale, self%physics%get_saturated_conductivity(m))
        end do

        self%density = reference_water_density
        ! Gravity acts along the z of the mesh file.
        self%gravity = 0.0_real64
        allocate (axes, source=self%input%get_computation_axes())
        where (axes == 3) self%gravity(:size(axes)) = -gravity_acceleration

        call read_initial_potentials(self)
        self%pressure_scale = max(abs(self%initial_pressure), self%density*gravity_acceleration*self%length_scale)
        self%temperature_scale = 1.0_real64
        self%heat_flux_scale = self%temperature_scale/self%length_scale
    end subroutine choose_scales

    !> The uniform initial potentials, and the potentials an equation not solved is held at.
    subroutine read_initial_potentials(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        type(type_config_ic) :: initial
        integer(int32) :: ic_kind

        self%initial_temperature = 0.0_real64
        self%initial_pressure = 0.0_real64
        if (self%is_active(PHYSICS_TYPES_THERMAL)) then
            call INITIAL_TRANSLATOR%execute(self%input, IC_TARGETS_THERMAL, initial)
            call initial%get_values(ic_kind=ic_kind, value=self%initial_temperature)
            if (.not. (ic_kind == IC_METHODS_UNIFORM)) error stop "The thermal initial condition must be uniform"
        end if
        if (self%is_active(PHYSICS_TYPES_HYDRAULIC)) then
            call INITIAL_TRANSLATOR%execute(self%input, IC_TARGETS_HYDRAULIC, initial)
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
    end subroutine read_initial_potentials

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

    module subroutine store_constants(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        call self%physics%set_scales(self%flux_scale, self%pressure_scale, self%heat_flux_scale, self%temperature_scale, &
                                     self%length_scale, self%density, self%gravity, self%fixed_temperature, &
                                     self%fixed_pressure)
        call self%physics%set_step(self%dt, self%bdf_weights)
    end subroutine store_constants

    !> The cell-wise coefficients and the accepted state, as auxiliary fields.
    subroutine build_auxiliary(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        type(type_petscfe_space) :: space
        type(type_element_description) :: temperature, pressure
        PetscErrorCode :: ierr
        integer(c_int) :: cerr
        integer(int32) :: field

        ! A history field takes its solution field's unknowns as they are.
        temperature = scalar_element(0_int32)
        pressure = scalar_element(0_int32)
        do field = 1, self%field_table%num_fields
            associate (entry => self%field_table%fields(field))
                if (entry%number == self%temperature_field) temperature = entry%element
                if (entry%number == self%pressure_field) pressure = entry%element
            end associate
        end do

        call DMClone(self%dm, self%aux_dm, ierr)
        call check_status(ierr, "PETSc could not clone the mesh for the auxiliary fields")
        cerr = 0
        call space%initialize(transfer(self%aux_dm%v, c_null_ptr), cerr)
        call check_status(cerr, "PETSc could not read the cell shapes of the auxiliary mesh")
        ! In `AUX` order.
        call space%add_field("inverse_mobility", scalar_element(0_int32, components=MAX_DIMENSION**2))
        call space%add_field("material", scalar_element(0_int32))
        call space%add_field("source", scalar_element(0_int32))
        call space%add_field("temperature_old", temperature)
        call space%add_field("pressure_old", pressure)
        call space%add_field("temperature_older", temperature)
        call space%add_field("pressure_older", pressure)
        if (any(self%field_numbers(ROLE_CONSTANT, :) >= 0)) then
            do field = AUX_TEMPERATURE_OLD_CONSTANT, AUX_PRESSURE_OLDER_CONSTANT
                call space%add_field("constant_"//to_text(field), scalar_element(0_int32))
            end do
        end if
        call space%attach(self%quadrature_order, cerr)
        call check_status(cerr, "PETSc could not build the auxiliary fields")
        call space%build_section(cerr)
        call check_status(cerr, "PETSc could not build the auxiliary fields")
        call DMCreateLocalVector(self%aux_dm, self%auxiliary, ierr)
        call check_status(ierr, "PETSc could not build the auxiliary vector")
        call VecSet(self%auxiliary, 0.0_real64, ierr)
        call check_status(ierr, "PETSc could not build the auxiliary vector")
        call DMSetAuxiliaryVec(self%dm, PETSC_NULL_DMLABEL, 0, 0, self%auxiliary, ierr)
        call check_status(ierr, "PETSc could not build the auxiliary vector")

        call store_materials(self)

        call DMCreateLocalVector(self%aux_dm, self%accepted_auxiliary, ierr)
        call check_status(ierr, "PETSc could not copy the auxiliary vector")
        call VecCopy(self%auxiliary, self%accepted_auxiliary, ierr)
        call check_status(ierr, "PETSc could not copy the auxiliary vector")
    end subroutine build_auxiliary

    !> Write each cell's closure slot and saturated inverse mobility.
    subroutine store_materials(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        PetscSection :: section
        PetscScalar, pointer :: raw(:)
        PetscInt :: cell, c_start, c_end, offset, material
        PetscErrorCode :: ierr
        real(real64) :: inverse_mobility(MAX_DIMENSION*MAX_DIMENSION)
        integer(int32) :: slot
        logical :: ok

        call DMGetLocalSection(self%aux_dm, section, ierr)
        if (ierr == 0) call DMPlexGetHeightStratum(self%aux_dm, 0, c_start, c_end, ierr)
        if (ierr == 0) call VecGetArray(self%auxiliary, raw, ierr)
        if (ierr /= 0) error stop "PETSc could not open the auxiliary vector"

        do cell = c_start, c_end - 1
            call DMGetLabelValue(self%aux_dm, "Cell Sets", cell, material, ierr)
            call check_status(ierr, "PETSc could not read the region of a cell")
            slot = findloc(self%material_ids, material, dim=1)
            if (slot == 0 .and. size(self%material_ids) == 1) slot = 1
            if (slot == 0) error stop "A mesh cell carries a region no material of Basic.json defines"

            call self%physics%compute_inverse_mobility(slot, inverse_mobility, ok)
            if (.not. ok) error stop "An impermeable region is a different model, not a small conductivity"

            call PetscSectionGetFieldOffset(section, cell, AUX_INVERSE_MOBILITY - 1, offset, ierr)
            call check_status(ierr, "PETSc could not locate a cell coefficient")
            raw(offset + 1:offset + MAX_DIMENSION**2) = inverse_mobility
            call PetscSectionGetFieldOffset(section, cell, AUX_MATERIAL - 1, offset, ierr)
            call check_status(ierr, "PETSc could not locate a cell coefficient")
            raw(offset + 1) = real(slot, real64)
            call PetscSectionGetFieldOffset(section, cell, AUX_SOURCE - 1, offset, ierr)
            call check_status(ierr, "PETSc could not locate a cell coefficient")
            raw(offset + 1) = 0.0_real64
        end do
        call VecRestoreArray(self%auxiliary, raw, ierr)
        call check_status(ierr, "PETSc could not close the auxiliary vector")
    end subroutine store_materials

    module procedure cell_coefficients
        PetscSection :: section
        PetscScalar, pointer :: raw(:)
        PetscInt :: offset
        PetscErrorCode :: ierr

        call DMGetLocalSection(self%aux_dm, section, ierr)
        if (ierr == 0) call VecGetArrayRead(self%accepted_auxiliary, raw, ierr)
        if (ierr /= 0) error stop "PETSc could not read the auxiliary vector"
        call PetscSectionGetFieldOffset(section, cell, AUX_MATERIAL - 1, offset, ierr)
        call check_status(ierr, "PETSc could not locate a cell coefficient")
        slot = nint(raw(offset + 1), int32)
        call PetscSectionGetFieldOffset(section, cell, AUX_INVERSE_MOBILITY - 1, offset, ierr)
        call check_status(ierr, "PETSc could not locate a cell coefficient")
        inverse_mobility = raw(offset + 1:offset + MAX_DIMENSION**2)
        call VecRestoreArrayRead(self%accepted_auxiliary, raw, ierr)
        call check_status(ierr, "PETSc could not close the auxiliary vector")
    end procedure cell_coefficients

    !> Register every condition of `Conditions.json` in the role its space gives it.
    !>
    !> A condition that needs a potential on its faces which the unknowns of the
    !> space do not hold there gets face unknowns on its faces; a hybridized
    !> equation has them on every face.
    subroutine add_boundaries(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        type(type_config_bc), allocatable :: configs(:)
        integer(int32) :: id, condition, boundary_id, bc_kind
        integer(c_int) :: ierr

        do id = 1, PHYSICS_TYPES_COUNT
            if (.not. self%is_active(id)) cycle
            call BOUNDARY_TRANSLATOR%execute(self%input, id, configs)
            if (.not. allocated(configs)) allocate (configs(0))
            call self%physics%install_boundary_conditions(id, configs)
            call copy_boundary_label(self, id, configs)
            if (self%space(id) == FE_SPACES_HYBRIDIZED) then
                ierr = 0
                ! PETSc's depth label holds every face at the value of their dimension.
                call self%field_table%elements%place(field_of(self, id, ROLE_FACE) - self%field_table%num_fields, "depth", &
                                                     self%dimension - 1_int32, ierr)
                if (ierr /= 0) error stop "PETSc could not place the face unknowns of a hybridized equation"
            end if
            if (has_flux(self, id) .or. any(self%space(id) == [FE_SPACES_LOCAL_DISCONTINUOUS, FE_SPACES_HYBRIDIZED])) then
                call close_unlisted_boundary(self, id, configs)
            end if

            do condition = 1, size(configs)
                call configs(condition)%get_values(boundary_id=boundary_id, bc_kind=bc_kind)
                call report_boundary(self, id, boundary_id)
                select case (role_of(bc_kind))
                case (CONDITION_POTENTIAL)
                    call add_potential_condition(self, id, condition, boundary_id)
                case (CONDITION_FLUX)
                    call add_flux_condition(self, id, condition, bc_kind, boundary_id)
                case (CONDITION_SWITCHING)
                    call add_seepage_condition(self, id, condition, boundary_id)
                end select
            end do
            deallocate (configs)
        end do
    end subroutine add_boundaries

    !> A prescribed potential: the natural condition of a flux row, a weak
    !> condition across a face, or an essential one.
    subroutine add_potential_condition(self, id, condition, boundary_id)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        integer(int32), intent(in) :: id, condition, boundary_id

        integer(int32) :: slot

        if (has_flux(self, id)) then
            ! The natural condition of the flux row, integrated by the face assembly.
            slot = add_slot(self, id, condition, ROLE_POTENTIAL, SLOT_POTENTIAL, boundary_label(id), boundary_id)
        else if (has_jumps(self, id)) then
            slot = add_slot(self, id, condition, ROLE_POTENTIAL, SLOT_WEAK_POTENTIAL, boundary_label(id), boundary_id)
        else
            slot = add_slot(self, id, condition, ROLE_POTENTIAL, SLOT_ESSENTIAL_POTENTIAL, boundary_label(id), boundary_id)
            call add_essential(self, slot, SLOT_ESSENTIAL_POTENTIAL, field_of(self, id, ROLE_POTENTIAL), &
                               boundary_label(id), boundary_id)
        end if
    end subroutine add_potential_condition

    !> An inflow: the row of a face unknown where it needs one, an essential value of
    !> the flux where the flux is an unknown, otherwise a term of the potential's row.
    subroutine add_flux_condition(self, id, condition, bc_kind, boundary_id)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        integer(int32), intent(in) :: id, condition, bc_kind, boundary_id

        integer(int32) :: slot

        if (takes_face_unknown(self, id, bc_kind)) then
            slot = add_face_slot(self, id, condition, SLOT_FACE_INFLOW, boundary_id)
        else if (has_flux(self, id)) then
            slot = add_slot(self, id, condition, ROLE_FLUX, SLOT_ESSENTIAL_FLUX, boundary_label(id), boundary_id)
            call add_essential(self, slot, SLOT_ESSENTIAL_FLUX, field_of(self, id, ROLE_FLUX), &
                               boundary_label(id), boundary_id)
        else if (self%space(id) == FE_SPACES_LOCAL_DISCONTINUOUS) then
            slot = add_slot(self, id, condition, ROLE_POTENTIAL, SLOT_OPEN_FLUX, boundary_label(id), boundary_id)
        else
            slot = add_slot(self, id, condition, ROLE_POTENTIAL, SLOT_INFLOW, boundary_label(id), boundary_id)
        end if
    end subroutine add_flux_condition

    !> A seepage face: its flux enters naturally, the potential flux on the row of
    !> the pressure or of its face unknowns, and the variable bounds of the solve hold
    !> the unknowns on the face between the bounds.
    subroutine add_seepage_condition(self, id, condition, boundary_id)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        integer(int32), intent(in) :: id, condition, boundary_id

        integer(int32) :: slot

        if (takes_face_unknown(self, id, HYDRAULIC_BC_TYPES_SEEPAGE)) then
            slot = add_face_slot(self, id, condition, SLOT_FACE_SEEPAGE, boundary_id)
        else
            slot = add_slot(self, id, condition, ROLE_POTENTIAL, SLOT_SEEPAGE, boundary_label(id), boundary_id)
        end if
        self%num_seepage = self%num_seepage + 1
        self%seepage_slots(self%num_seepage) = slot
        self%seepage_ids(self%num_seepage) = boundary_id
    end subroutine add_seepage_condition

    !> Register a condition on the face unknowns of its equation, and give them unknowns on its faces.
    function add_face_slot(self, id, condition, kind, boundary_id) result(slot)
        implicit none (type, external)
        class(type_ftcms), intent(inout), target :: self
        integer(int32), intent(in) :: id, condition
        !> `SLOT_FACE_*`.
        integer(int32), intent(in) :: kind
        integer(int32), intent(in) :: boundary_id
        integer(int32) :: slot

        integer(c_int) :: ierr

        slot = add_slot(self, id, condition, ROLE_FACE, kind, boundary_label(id), boundary_id)
        ierr = 0
        call self%field_table%elements%place(field_of(self, id, ROLE_FACE) - self%field_table%num_fields, boundary_label(id), &
                                             boundary_id, ierr)
        if (ierr /= 0) error stop "PETSc could not place the face unknowns of a boundary condition"
    end function add_face_slot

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

    !> The zero-based number of the table field of equation `id` and `role`.
    function field_of(self, id, role) result(number)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        integer(int32), intent(in) :: id, role
        integer(int32) :: number

        number = self%field_numbers(role, id)
        if (number < 0) error stop "The field table has no such field"
    end function field_of

    !> Register a condition's slot with the scales of the field it reads and the row it enters.
    function add_slot(self, id, condition, role, kind, label, label_value) result(slot)
        implicit none (type, external)
        class(type_ftcms), intent(inout), target :: self
        integer(int32), intent(in) :: id, condition, role
        !> `SLOT_*`: what the condition does to the weak form.
        integer(int32), intent(in) :: kind
        !> The label and value of the condition's faces.
        character(len=*), intent(in) :: label
        integer(int32), intent(in) :: label_value
        integer(int32) :: slot

        real(real64) :: unknown_scale, row_scale

        real(real64) :: flux_scale

        if (id == PHYSICS_TYPES_THERMAL) then
            unknown_scale = self%temperature_scale
            flux_scale = self%heat_flux_scale
        else
            unknown_scale = self%pressure_scale
            flux_scale = self%flux_scale
        end if
        row_scale = self%length_scale/flux_scale
        if (role == ROLE_FLUX) unknown_scale = flux_scale
        slot = self%physics%add_boundary_slot(kind, id, condition, field_of(self, id, role), unknown_scale, row_scale, &
                                              label, label_value)
    end function add_slot

    !> Close every boundary facet no condition of an equation with a flux names.
    !>
    !> With the flux an unknown the natural condition is a zero potential, not a zero
    !> flux, so the boundary a project leaves unstated would otherwise drain.
    !> This keeps an unstated boundary closed, as it is for a `lagrange` field: a
    !> hybridized equation by the row of its face unknowns there.
    subroutine close_unlisted_boundary(self, id, configs)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        integer(int32), intent(in) :: id
        type(type_config_bc), intent(in) :: configs(:)

        character(len=:), allocatable :: label

        DMLabel :: closed
        IS :: listed
        PetscInt, pointer :: points(:)
        PetscInt :: k
        PetscErrorCode :: ierr
        integer(int32) :: condition, slot
        integer(int32) :: boundary_id

        allocate (label, source=trim(PHYSICS_TYPES%to_name(id))//CLOSED_LABEL)
        call DMCreateLabel(self%dm, label, ierr)
        if (ierr == 0) call DMGetLabel(self%dm, label, closed, ierr)
        if (ierr == 0) call DMPlexMarkBoundaryFaces(self%dm, 1, closed, ierr)
        if (ierr /= 0) error stop "PETSc could not mark the boundary"
        do condition = 1, size(configs)
            call configs(condition)%get_values(boundary_id=boundary_id)
            if (stratum_is_empty(self%dm, boundary_id)) cycle
            call DMGetStratumIS(self%dm, "Face Sets", boundary_id, listed, ierr)
            call check_status(ierr, "PETSc could not read a boundary")
            call ISGetIndices(listed, points, ierr)
            if (ierr /= 0) error stop "PETSc could not read a boundary"
            do k = 1, size(points)
                call DMLabelClearValue(closed, points(k), 1, ierr)
                call check_status(ierr, "PETSc could not open a boundary facet")
            end do
            call ISRestoreIndices(listed, points, ierr)
            call check_status(ierr, "PETSc could not release a boundary")
            call ISDestroy(listed, ierr)
            call check_status(ierr, "PETSc could not release a boundary")
        end do
        if (has_flux(self, id)) then
            call add_essential(self, 0_int32, SLOT_ESSENTIAL_FLUX, field_of(self, id, ROLE_FLUX), label, 1_int32)
        else if (self%space(id) == FE_SPACES_HYBRIDIZED) then
            slot = add_slot(self, id, 0_int32, ROLE_FACE, SLOT_FACE_INFLOW, label, 1_int32)
        else
            slot = add_slot(self, id, 0_int32, ROLE_POTENTIAL, SLOT_OPEN_FLUX, label, 1_int32)
        end if
    end subroutine close_unlisted_boundary

    !> The constants are in both parts of an enriched potential, so one number per cell
    !> is held at zero: the first cell's of the last rank that has one.
    module procedure pin_constants
        character(len=*), parameter :: LABEL = "ftcms_pinned_cell"
        PetscInt :: c_start, c_end, cell
        PetscErrorCode :: ierr
        logical, allocatable :: owned(:)
        integer(int32) :: id, chosen
        integer(c_int) :: cerr, k

        if (all(self%field_numbers(ROLE_CONSTANT, :) < 0)) return
        call DMCreateLabel(self%dm, LABEL, ierr)
        call check_status(ierr, "PETSc could not create the label of the pinned cell")
        call DMPlexGetHeightStratum(self%dm, 0, c_start, c_end, ierr)
        call check_status(ierr, "PETSc could not count the cells")
        call PETSCFE_ASSEMBLY%get_owned(transfer(self%dm%v, c_null_ptr), &
                                        [(k, k=int(c_start, c_int), int(c_end, c_int) - 1_c_int)], owned, cerr)
        call check_status(cerr, "PETSc could not tell which cells this rank owns")
        chosen = -1
        if (any(owned)) chosen = self%comm%get_rank()
        call self%comm%compute_global_max(chosen, ierr)
        call check_status(ierr, "MPI could not choose a cell")
        if (chosen == self%comm%get_rank()) then
            cell = c_start + findloc(owned, .true., dim=1) - 1
            call DMSetLabelValue(self%dm, LABEL, cell, 1, ierr)
            call check_status(ierr, "PETSc could not mark a cell")
        end if
        do id = 1, PHYSICS_TYPES_COUNT
            if (self%field_numbers(ROLE_CONSTANT, id) < 0) cycle
            call add_essential(self, 0_int32, SLOT_ESSENTIAL_POTENTIAL, self%field_numbers(ROLE_CONSTANT, id), LABEL, 1_int32)
        end do
    end procedure pin_constants

    !> The boundary label of one equation: a copy of "Face Sets" for its conditions.
    !>
    !> PETSc keys a boundary's auxiliary vector by (label, value) alone, so two
    !> equations with conditions on the same boundary id need two labels for
    !> their kernels to find their own slots.
    pure function boundary_label(id) result(name)
        implicit none (type, external)
        integer(int32), intent(in) :: id
        character(len=:), allocatable :: name

        allocate (name, source=trim(PHYSICS_TYPES%to_name(id))//"_boundaries")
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
            call check_status(ierr, "PETSc could not read a boundary")
            call ISGetIndices(points, indices, ierr)
            if (ierr /= 0) error stop "PETSc could not read a boundary"
            do k = 1, size(indices)
                call DMSetLabelValue(self%dm, boundary_label(id), indices(k), value, ierr)
                call check_status(ierr, "PETSc could not label a boundary facet")
            end do
            call ISRestoreIndices(points, indices, ierr)
            call check_status(ierr, "PETSc could not release a boundary")
            call ISDestroy(points, ierr)
            call check_status(ierr, "PETSc could not release a boundary")
        end do
    end subroutine copy_boundary_label

    !> The uniform initial state, published as the accepted one.
    subroutine set_initial_state(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        character(len=*), parameter :: FAILED = "PETSc could not set the initial state"
        PetscSection :: section
        PetscScalar, pointer :: raw(:)
        PetscErrorCode :: ierr
        Vec :: local

        call DMCreateGlobalVector(self%dm, self%solution, ierr)
        call check_status(ierr, FAILED)
        call PetscObjectSetName(PetscObjectCast(self%solution), "solution", ierr)
        call check_status(ierr, FAILED)
        call DMCreateGlobalVector(self%dm, self%old_solution, ierr)
        call check_status(ierr, FAILED)
        call DMCreateLocalVector(self%dm, self%local_solution, ierr)
        call check_status(ierr, FAILED)
        call DMGetLocalVector(self%dm, local, ierr)
        call check_status(ierr, FAILED)
        call VecZeroEntries(local, ierr)
        call check_status(ierr, FAILED)
        call DMGetLocalSection(self%dm, section, ierr)
        call check_status(ierr, FAILED)
        call VecGetArray(local, raw, ierr)
        if (ierr /= 0) error stop FAILED
        call fill_field(section, self%temperature_field, self%initial_temperature/self%temperature_scale, raw)
        call fill_field(section, self%pressure_field, self%initial_pressure/self%pressure_scale, raw)
        call fill_field(section, self%field_numbers(ROLE_FACE, PHYSICS_TYPES_THERMAL), &
                        self%initial_temperature/self%temperature_scale, raw)
        call fill_field(section, self%field_numbers(ROLE_FACE, PHYSICS_TYPES_HYDRAULIC), &
                        self%initial_pressure/self%pressure_scale, raw)
        call VecRestoreArray(local, raw, ierr)
        call check_status(ierr, FAILED)
        call DMLocalToGlobalBegin(self%dm, local, INSERT_VALUES, self%solution, ierr)
        call check_status(ierr, FAILED)
        call DMLocalToGlobalEnd(self%dm, local, INSERT_VALUES, self%solution, ierr)
        call check_status(ierr, FAILED)
        call DMRestoreLocalVector(self%dm, local, ierr)
        call check_status(ierr, FAILED)
        call VecCopy(self%solution, self%old_solution, ierr)
        call check_status(ierr, FAILED)

        self%time = self%start_time
        call self%physics%set_time(self%time)
        call publish_accepted_state(self)
        ! The initial state is its own history.
        call publish_accepted_state(self)
        call VecCopy(self%auxiliary, self%accepted_auxiliary, ierr)
        call check_status(ierr, FAILED)
        call VecDuplicate(self%solution, self%older_solution, ierr)
        call check_status(ierr, FAILED)
        call VecDuplicate(self%solution, self%oldest_solution, ierr)
        call check_status(ierr, FAILED)
        call VecCopy(self%solution, self%older_solution, ierr)
        call check_status(ierr, FAILED)
        call VecCopy(self%solution, self%oldest_solution, ierr)
        call check_status(ierr, FAILED)
        call build_error_weights(self)
    end subroutine set_initial_state

    !> Give every unknown of one field of a local state one value; nothing for an absent field.
    subroutine fill_field(section, field, value, raw)
        implicit none (type, external)
        PetscSection, intent(in) :: section
        !> Zero-based field number, negative for an absent field
        PetscInt, intent(in) :: field
        real(real64), intent(in) :: value
        !> The local state
        PetscScalar, intent(inout) :: raw(:)

        character(len=*), parameter :: FAILED = "PETSc could not locate the unknowns of a field"
        PetscInt :: point, p_start, p_end, offset, num_dofs
        PetscErrorCode :: ierr

        if (field < 0) return
        call PetscSectionGetChart(section, p_start, p_end, ierr)
        call check_status(ierr, FAILED)
        do point = p_start, p_end - 1
            call PetscSectionGetFieldDof(section, point, field, num_dofs, ierr)
            call check_status(ierr, FAILED)
            if (num_dofs <= 0) cycle
            call PetscSectionGetFieldOffset(section, point, field, offset, ierr)
            call check_status(ierr, FAILED)
            raw(offset + 1:offset + num_dofs) = value
        end do
    end subroutine fill_field

    !> The absolute tolerance of each potential's dofs, in units of the unknown.
    !>
    !> Flux dofs carry a zero mask: the error control measures the potentials,
    !> as `Conditions.json` states its tolerances for temperature and pressure.
    subroutine build_error_weights(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        character(len=*), parameter :: FAILED = "PETSc could not build the error weights"
        PetscSection :: section
        PetscScalar, pointer :: tolerance_raw(:), mask_raw(:)
        PetscErrorCode :: ierr
        Vec :: tolerance_local, mask_local

        call VecDuplicate(self%solution, self%error_tolerance, ierr)
        call check_status(ierr, FAILED)
        call VecDuplicate(self%solution, self%error_mask, ierr)
        call check_status(ierr, FAILED)
        call DMGetLocalVector(self%dm, tolerance_local, ierr)
        call check_status(ierr, FAILED)
        call DMGetLocalVector(self%dm, mask_local, ierr)
        call check_status(ierr, FAILED)
        call VecSet(tolerance_local, 1.0_real64, ierr)
        call check_status(ierr, FAILED)
        call VecSet(mask_local, 0.0_real64, ierr)
        call check_status(ierr, FAILED)
        call DMGetLocalSection(self%dm, section, ierr)
        call check_status(ierr, FAILED)
        call VecGetArray(tolerance_local, tolerance_raw, ierr)
        if (ierr /= 0) error stop FAILED
        call VecGetArray(mask_local, mask_raw, ierr)
        if (ierr /= 0) error stop FAILED
        call fill_field(section, self%temperature_field, self%step_control%error%temperature_tolerance/self%temperature_scale, &
                        tolerance_raw)
        call fill_field(section, self%temperature_field, 1.0_real64, mask_raw)
        call fill_field(section, self%pressure_field, self%step_control%error%pressure_tolerance/self%pressure_scale, &
                        tolerance_raw)
        call fill_field(section, self%pressure_field, 1.0_real64, mask_raw)
        call VecRestoreArray(tolerance_local, tolerance_raw, ierr)
        call check_status(ierr, FAILED)
        call VecRestoreArray(mask_local, mask_raw, ierr)
        call check_status(ierr, FAILED)
        call DMLocalToGlobalBegin(self%dm, tolerance_local, INSERT_VALUES, self%error_tolerance, ierr)
        call check_status(ierr, FAILED)
        call DMLocalToGlobalEnd(self%dm, tolerance_local, INSERT_VALUES, self%error_tolerance, ierr)
        call check_status(ierr, FAILED)
        call DMLocalToGlobalBegin(self%dm, mask_local, INSERT_VALUES, self%error_mask, ierr)
        call check_status(ierr, FAILED)
        call DMLocalToGlobalEnd(self%dm, mask_local, INSERT_VALUES, self%error_mask, ierr)
        call check_status(ierr, FAILED)
        call DMRestoreLocalVector(self%dm, tolerance_local, ierr)
        call check_status(ierr, FAILED)
        call DMRestoreLocalVector(self%dm, mask_local, ierr)
        call check_status(ierr, FAILED)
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
        integer(c_int) :: cerr
        character(len=16) :: count
        ! The options of the solver of the faces of a condensed system follow this, after the solver's prefix.
        character(len=*), parameter :: FACES_PREFIX = "condensed_"
        character(len=:), allocatable :: petsc_options
        character(len=len(SOLVER_PREFIX) + len(FACES_PREFIX)) :: direct
        integer(int32) :: max_iterations
        logical :: condensed

        call self%input%get_solver_options(petsc_options, max_iterations)
        call insert_prefixed_options(petsc_options)
        write (count, '(i0)') max_iterations
        if (max_iterations > 0) call set_default_option("-"//SOLVER_PREFIX//"snes_max_it", trim(count))
        if (self%num_seepage > 0) then
            ! Seepage faces are bounds on the pressure: a variational inequality. Its own convergence test has no test
            ! of the step length, so a step that starts at its solution never gets its residual below rtol times a
            ! residual that is already round-off.
            call set_default_option("-"//SOLVER_PREFIX//"snes_convergence_test", "default")
            if (self%field_numbers(ROLE_FACE, PHYSICS_TYPES_HYDRAULIC) >= 0) then
                ! The reduced-space method takes a bound as active by the row of the unknown it holds, and the row of
                ! a face unknown of a law whose flux is an unknown does not hold it: the semismooth method needs none.
                call set_default_option("-"//SOLVER_PREFIX//"snes_type", "vinewtonssls")
            else
                call set_default_option("-"//SOLVER_PREFIX//"snes_type", "vinewtonrsls")
            end if
        else
            call set_default_option("-"//SOLVER_PREFIX//"snes_linesearch_type", "nleqerr")
        end if
        condensed = .false.
        if (.not. option_is_set("-"//SOLVER_PREFIX//"pc_type")) then
            ! Cells that meet through unknowns on faces alone are eliminated one by one, and the faces solved directly.
            condensed = all(.not. self%is_active .or. self%space == FE_SPACES_HYBRIDIZED)
            direct = SOLVER_PREFIX
            if (condensed) direct = SOLVER_PREFIX//FACES_PREFIX
            call set_default_option("-"//SOLVER_PREFIX//"ksp_type", "preonly")
            call set_default_option("-"//trim(direct)//"ksp_type", "preonly")
            call set_default_option("-"//trim(direct)//"pc_type", "lu")
            call set_default_option("-"//trim(direct)//"pc_factor_mat_solver_type", "mumps")
            ! The rows of the cell values of a mixed form hold on their diagonal only the storage over the step, near
            ! zero in a long step: MUMPS delays their pivots, which its estimate of the workspace leaves out. Room for
            ! the delayed pivots to double the factors.
            call set_default_option("-"//trim(direct)//"mat_mumps_icntl_14", "100")
        end if

        call SNESCreate(PETSC_COMM_WORLD, self%snes, ierr)
        call check_status(ierr, "PETSc could not set up the nonlinear solver")
        call SNESSetOptionsPrefix(self%snes, SOLVER_PREFIX, ierr)
        call check_status(ierr, "PETSc could not set up the nonlinear solver")
        call SNESSetDM(self%snes, self%dm, ierr)
        call check_status(ierr, "PETSc could not set up the nonlinear solver")
        cerr = 0
        call self%field_table%elements%give_matrix(transfer(self%snes%v, c_null_ptr), cerr)
        call check_status(cerr, "PETSc could not give the nonlinear solver its matrix")
        call SNESSetFromOptions(self%snes, ierr)
        call check_status(ierr, "PETSc could not set up the nonlinear solver")
        if (condensed) then
            call self%field_table%elements%condense(transfer(self%snes%v, c_null_ptr), cerr)
            call check_status(cerr, "PETSc could not condense the linear systems onto the faces")
            call global_logger%log_information("linear systems: the unknowns of each cell are eliminated, the faces solved")
        end if
        call install_assembly(self)
        if (self%num_seepage > 0) then
            call VecDuplicate(self%solution, self%lower_bound, ierr)
            call check_status(ierr, "PETSc could not create the variable bounds")
            call VecDuplicate(self%solution, self%upper_bound, ierr)
            call check_status(ierr, "PETSc could not create the variable bounds")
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
        logical :: vertices

        handles = handles_of(self)
        cerr = 0
        ! A nodal flux has its resistance at the vertices of the cells.
        vertices = self%nodal_flux .and. has_flux(self, PHYSICS_TYPES_HYDRAULIC)
        call self%assembly%volume%initialize(handles%dm, cerr, handles%aux_dm, vertices)
        call check_status(cerr, "The assembly does not support this discretisation")
        if (vertices .and. self%flux_space(PHYSICS_TYPES_HYDRAULIC) == FLUX_SPACES_BREZZI_DOUGLAS_MARINI) then
            call refuse_twisted_cells(self)
        end if
        call self%assembly%faces%initialize(handles%dm, cerr, handles%aux_dm)
        call check_status(cerr, "The assembly does not support this discretisation")
        if (self%coupled) call install_faces(self, handles)
        call DMPlexGetHeightStratum(self%dm, 0, c_start, c_end, ierr)
        call check_status(ierr, "PETSc could not count the cells")
        call self%physics%allocate_points(self%assembly%volume%get_num_points(), int(c_end - c_start, int32))
        if (self%nodal_flux .and. .not. vertices) call install_nodal_flux(self)

        context = c_null_ptr
        select type (engine => self)
        type is (type_ftcms)
            context = c_loc(engine)
        class default
            error stop "The assembly is installed on a type_ftcms"
        end select
        call hooks%initialize(handles%dm)
        call hooks%set_snes_local_boundary(c_funloc(insert_essential), context, cerr)
        call check_status(cerr, "PETSc rejected the assembly callbacks")
        call hooks%set_snes_local_residual(c_funloc(assemble_residual), context, cerr)
        call check_status(cerr, "PETSc rejected the assembly callbacks")
        call hooks%set_snes_local_jacobian(c_funloc(assemble_jacobian), context, cerr)
        call check_status(cerr, "PETSc rejected the assembly callbacks")
    end subroutine install_assembly

    !> Size the face assembly to the discretisation.
    subroutine install_faces(self, handles)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        type(type_assembly_handles), intent(in) :: handles

        real(real64), parameter :: STRAIGHT = 1.0e-6_real64
        integer(c_int) :: cerr

        call self%assembly%interior%initialize(handles%dm, cerr, handles%aux_dm)
        if (cerr /= 0) error stop "The face assembly does not support this discretisation"
        call self%physics%allocate_face_points(self%assembly%interior%get_num_points(), self%assembly%interior%get_num_faces())
        if (any(self%is_active .and. self%space == FE_SPACES_FINITE_VOLUME) .and. &
            self%assembly%interior%get_skewness() > STRAIGHT) then
            call global_logger%log_warning("finite_volume: the lines between the centres of neighbouring cells are not "// &
                                           "normal to their faces on this mesh, and a two-point flux does not converge there")
        end if
    end subroutine install_faces

    !> Refuse BDM_1 resisting at the vertices of a cell that is no parallelogram.
    !>
    !> The vertex rule integrates BDM_1's quadratic functions on parallelograms only:
    !> elsewhere the flux of the two-layer flow is 9-11% off on quadrilaterals
    !> distorted by a quarter of their size, while RT0 stays exact.
    subroutine refuse_twisted_cells(self)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self

        !> A spread of the vertex weights this small is the round-off of a parallelogram.
        real(real64), parameter :: PARALLEL = 1.0e-6_real64
        integer(int32) :: twisted, ierr

        twisted = merge(1_int32, 0_int32, self%assembly%volume%get_twist() > PARALLEL)
        call self%comm%compute_global_max(twisted, ierr)
        call check_status(ierr, "MPI could not compare the cells")
        if (twisted == 0) return
        write (*, '(a)') "Not implemented: brezzi_douglas_marini with nodal coefficients on quadrilaterals that are "// &
            "not parallelograms; use raviart_thomas"
        error stop "The vertex rule integrates BDM_1 on parallelograms only"
    end subroutine refuse_twisted_cells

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

        call c_f_pointer(context, engine)
        local%v = transfer(local_x, local%v)
        call insert_essential_values(engine, local)
        ierr = 0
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
        call engine%assembly%volume%compute_residual(engine%physics, local_x, local_f, ok, ierr, handles%auxiliary)
        if (ierr == 0) call engine%physics%compute_boundary_residual(engine%assembly%faces, local_x, local_f, ok, ierr, &
                                                                     handles%auxiliary)
        if (ierr == 0 .and. engine%coupled) then
            call engine%assembly%interior%compute_residual(engine%physics, local_x, local_f, ok, ierr, handles%auxiliary)
        end if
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
        if (ierr == 0) call engine%physics%compute_boundary_jacobian(engine%assembly%faces, local_x, matrix, ok, ierr, &
                                                                     handles%auxiliary)
        if (ierr == 0 .and. engine%coupled) then
            call engine%assembly%interior%compute_jacobian(engine%physics, local_x, matrix, ok, ierr, handles%auxiliary)
        end if
        if (ierr == 0) call engine%assembly%volume%compute_jacobian(engine%physics, local_x, matrix, ok, ierr, handles%auxiliary)
    end subroutine fill_jacobian

    !> Insert `-key value` pairs under the solver prefix, where not already set.
    subroutine insert_prefixed_options(options)
        implicit none (type, external)
        character(len=*), intent(in) :: options

        integer(int32) :: start, finish, next, value_start, value_finish

        start = 1
        do
            call next_token(options, start, finish)
            if (finish < start) exit
            if (options(start:start) /= "-") error stop "A PETSc option of Basic.json does not start with a dash"
            next = finish + 1
            ! A flag is followed by the next key, or by nothing.
            value_start = next
            call next_token(options, value_start, value_finish)
            if (value_finish < value_start) then
                value_finish = value_start - 1
            else if (options(value_start:value_start) == "-") then
                value_finish = value_start - 1
            else
                next = value_finish + 1
            end if
            call set_default_option("-"//SOLVER_PREFIX//options(start + 1:finish), options(value_start:value_finish))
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

        call TIME_TRANSLATOR%execute(self%input, time)
        call TIME_TRANSLATOR%execute(self%input, adaptive)
        call time%get_values(start_time=self%start_time, end_time=self%end_time, target_bdf_order=order)
        self%target_order = min(max(order, 1), 2)
        call adaptive%get_values(adaptive_active, use_error_control)

        associate (error => self%step_control%error)
            error%active = adaptive_active .and. use_error_control
            call adaptive%get_error_control(error_rtol=error%relative_tolerance, &
                                            error_atol_temperature=error%temperature_tolerance, &
                                            error_atol_pressure=error%pressure_tolerance, pi_k_p=error%proportional_gain, &
                                            pi_k_i=error%integral_gain, safety_factor=error%safety, &
                                            max_growth_rate=error%max_growth)
        end associate

        associate (control => self%step_control)
            call time%get_values(initial_step=control%initial)
            if (adaptive_active) then
                call adaptive%get_step_control(dt_min=control%minimum, dt_max=control%maximum, iter_min=control%iterations_low, &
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

    module subroutine destroy_ftcms(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        character(len=*), parameter :: FAILED = "PETSc could not release the engine"
        PetscErrorCode :: ierr

        if (.not. self%ready) return
        if (self%assimilation_enabled) call self%assimilation%destroy()
        if (self%has_output_dm) then
            call DMDestroy(self%output_dm, ierr)
            call check_status(ierr, FAILED)
            self%has_output_dm = .false.
        end if
        call self%writers%destroy()
        call SNESDestroy(self%snes, ierr)
        call check_status(ierr, FAILED)
        call VecDestroy(self%accepted_auxiliary, ierr)
        call check_status(ierr, FAILED)
        call VecDestroy(self%auxiliary, ierr)
        call check_status(ierr, FAILED)
        call VecDestroy(self%local_solution, ierr)
        call check_status(ierr, FAILED)
        call VecDestroy(self%old_solution, ierr)
        call check_status(ierr, FAILED)
        call VecDestroy(self%older_solution, ierr)
        call check_status(ierr, FAILED)
        call VecDestroy(self%oldest_solution, ierr)
        call check_status(ierr, FAILED)
        call VecDestroy(self%error_tolerance, ierr)
        call check_status(ierr, FAILED)
        call VecDestroy(self%error_mask, ierr)
        call check_status(ierr, FAILED)
        if (self%num_seepage > 0) then
            call VecDestroy(self%lower_bound, ierr)
            call check_status(ierr, FAILED)
            call VecDestroy(self%upper_bound, ierr)
            call check_status(ierr, FAILED)
        end if
        call VecDestroy(self%solution, ierr)
        call check_status(ierr, FAILED)
        call DMDestroy(self%aux_dm, ierr)
        call check_status(ierr, FAILED)
        call DMDestroy(self%dm, ierr)
        call check_status(ierr, FAILED)
        call self%assembly%destroy()
        call self%physics%destroy()
        call self%input%destroy_mesh()
        self%ready = .false.
    end subroutine destroy_ftcms

end submodule ftcms_setup
