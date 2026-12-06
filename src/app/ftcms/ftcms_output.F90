#include <petsc/finclude/petscdmplex.h>

!> Evaluating what `Output.json` asks for at the accepted state.
!>
!> What is written, when and in which file is the output layer's. The engine
!> supplies the values: a potential in a continuous space as point data,
!> everything else as cell data evaluated at the cell's reference centroid, and
!> a sample of the state at every observation point.
submodule(app_ftcms) ftcms_output
    use, intrinsic :: iso_c_binding, only: c_bool, c_double, c_int, c_int32_t, c_null_ptr, c_ptr
    use :: module_core, only: TIME_UNITS
    use :: core_constants_ids, only: FE_SPACES_LAGRANGE, PHYSICS_TYPES_HYDRAULIC, PHYSICS_TYPES_THERMAL, &
            SAMPLE_COUNT, SAMPLE_FLUX, SAMPLE_FLUX_THIRD, SAMPLE_HEAT_CAPACITY, SAMPLE_HYDRAULIC_CONDUCTIVITY, SAMPLE_ICE, &
            SAMPLE_PRESSURE, SAMPLE_TEMPERATURE, SAMPLE_THERMAL_CONDUCTIVITY, SAMPLE_VAPOR, SAMPLE_WATER
    use :: core_interop_petscfe, only: type_petscfe_probe
    use :: core_interop_petscfe_assembly, only: PETSCFE_ASSEMBLY
    use :: core_interop_petscfe_space, only: scalar_element
    use :: petscdmplex, only: DMPlexGetConeSize
    use :: module_output, only: type_output_quantity
    use :: core_validation_check_status, only: check_status
    implicit none (type, external)

contains

    module subroutine initialize_output(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        logical :: print_progress, available(SAMPLE_COUNT)
        real(real64) :: progress_interval
        real(real64), allocatable :: points(:, :)
        character(len=:), allocatable :: progress_unit

        available = .true.
        available(SAMPLE_FLUX:) = self%pressure_field >= 0

        call self%writers%directory%initialize(self%comm)
        call self%writers%fields%initialize(self%input, self%writers%directory, available, self%time)
        if (self%writers%fields%is_active()) call build_output_dm(self)
        call self%writers%history%initialize(self%input, self%writers%directory, available, &
                                             self%input%get_computation_axes(), self%time)
        allocate (points, source=self%writers%history%get_points())
        call locate_observations(self, points)

        call self%input%get_progress(print_progress, progress_interval, progress_unit)
        if (print_progress) self%progress_interval = progress_interval*TIME_UNITS%value(TIME_UNITS%to_id(progress_unit))
        self%next_progress_time = self%time + self%progress_interval
    end subroutine initialize_output

    module subroutine write_output(self, force)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        logical, intent(in) :: force

        logical :: due

        call self%writers%fields%check(self%time, force, due)
        if (due) call write_fields(self)
        call self%writers%history%check(self%time, force, due)
        if (due) call write_history(self)
    end subroutine write_output

    !> The output DM: one field per requested quantity, P1 or P0.
    subroutine build_output_dm(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        type(type_petscfe_space) :: space
        type(type_output_quantity), allocatable :: quantities(:)
        PetscErrorCode :: ierr
        integer(int32) :: v, degree
        integer(c_int) :: cerr

        call DMClone(self%dm, self%output_dm, ierr)
        if (ierr /= 0) error stop "PETSc could not clone the mesh for output"
        cerr = 0
        call space%initialize(transfer(self%output_dm%v, c_null_ptr), cerr)
        if (cerr /= 0) error stop "PETSc could not read the cell shapes of the output mesh"
        allocate (quantities, source=self%writers%fields%get_quantities())
        do v = 1, size(quantities, kind=int32)
            degree = 0
            if (is_point_field(self, quantities(v))) degree = 1
            call space%add_field(quantities(v)%get_name(), scalar_element(degree, components=quantities(v)%get_width()))
        end do
        call space%attach(1_int32, cerr)
        if (cerr == 0) call space%build_section(cerr)
        if (cerr /= 0) error stop "PETSc could not build the output fields"
        self%has_output_dm = .true.
    end subroutine build_output_dm

    !> A potential in a continuous space is written where it lives, on the points.
    logical function is_point_field(self, quantity)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        type(type_output_quantity), intent(in) :: quantity

        select case (quantity%get_first())
        case (SAMPLE_TEMPERATURE)
            is_point_field = self%temperature_field >= 0 .and. self%space(PHYSICS_TYPES_THERMAL) == FE_SPACES_LAGRANGE
        case (SAMPLE_PRESSURE)
            is_point_field = self%pressure_field >= 0 .and. self%space(PHYSICS_TYPES_HYDRAULIC) == FE_SPACES_LAGRANGE
        case default
            is_point_field = .false.
        end select
    end function is_point_field

    !> One field file at the accepted state.
    subroutine write_fields(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        Vec :: local, global
        PetscErrorCode :: ierr

        call DMGetLocalVector(self%output_dm, local, ierr)
        if (ierr /= 0) error stop "PETSc could not create an output vector"
        call fill_output(self, local)
        call DMGetGlobalVector(self%output_dm, global, ierr)
        call check_status(ierr, "PETSc could not create an output vector")
        call DMLocalToGlobalBegin(self%output_dm, local, INSERT_VALUES, global, ierr)
        call check_status(ierr, "PETSc could not gather the output vector")
        call DMLocalToGlobalEnd(self%output_dm, local, INSERT_VALUES, global, ierr)
        call check_status(ierr, "PETSc could not gather the output vector")
        call DMRestoreLocalVector(self%output_dm, local, ierr)
        call check_status(ierr, "PETSc could not release the output vectors")
        call self%writers%fields%write(transfer(self%output_dm%v, c_null_ptr), transfer(global%v, c_null_ptr), self%time)
        call DMRestoreGlobalVector(self%output_dm, global, ierr)
        if (ierr /= 0) error stop "PETSc could not release the output vectors"
    end subroutine write_fields

    !> Fill the output vector: point fields from the solution, cell fields sampled.
    subroutine fill_output(self, local)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        Vec, intent(inout) :: local

        PetscSection :: section
        PetscScalar, pointer :: raw(:)
        PetscErrorCode :: ierr
        type(type_output_quantity), allocatable :: quantities(:)
        integer(int32) :: v

        call refresh_local_solution(self)
        call DMGetLocalSection(self%output_dm, section, ierr)
        if (ierr == 0) call VecGetArray(local, raw, ierr)
        if (ierr /= 0) error stop "PETSc could not open the output vector"
        raw = 0.0_real64
        allocate (quantities, source=self%writers%fields%get_quantities())
        do v = 1, size(quantities, kind=int32)
            if (.not. is_point_field(self, quantities(v))) cycle
            if (quantities(v)%get_first() == SAMPLE_TEMPERATURE) then
                call fill_points(self, section, v - 1, self%temperature_field, self%temperature_scale, raw)
            else
                call fill_points(self, section, v - 1, self%pressure_field, self%pressure_scale, raw)
            end if
        end do
        call fill_cells(self, section, quantities, raw)
        call VecRestoreArray(local, raw, ierr)
        if (ierr /= 0) error stop "PETSc could not close the output vector"
    end subroutine fill_output

    !> Sample every cell at its reference centroid for the quantities that are cell data.
    subroutine fill_cells(self, section, quantities, raw)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        !> The local section of the output DM, one field per quantity.
        PetscSection, intent(in) :: section
        type(type_output_quantity), intent(in) :: quantities(:)
        real(real64), intent(inout) :: raw(:)

        PetscInt :: cell, c_start, c_end, offset
        PetscErrorCode :: ierr
        real(real64) :: sample(SAMPLE_COUNT), reference(self%dimension)
        integer(int32) :: v, first, width
        logical :: ok

        call DMPlexGetHeightStratum(self%dm, 0, c_start, c_end, ierr)
        if (ierr /= 0) error stop "PETSc could not count the cells"
        do cell = c_start, c_end - 1
            reference = reference_centroid(self, cell)
            call sample_state(self, cell, reference, sample, ok)
            if (.not. ok) sample = ieee_nan()
            do v = 1, size(quantities, kind=int32)
                if (is_point_field(self, quantities(v))) cycle
                first = quantities(v)%get_first()
                width = quantities(v)%get_width()
                call PetscSectionGetFieldOffset(section, cell, v - 1, offset, ierr)
                call check_status(ierr, "PETSc could not locate an output value")
                raw(offset + 1:offset + width) = sample(first:first + width - 1)
            end do
        end do
    end subroutine fill_cells

    !> Copy a potential's nodal values into a point field of the output vector.
    subroutine fill_points(self, section, output_field, field, scale, raw)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        !> The local section of the output DM and the field of it that is filled.
        PetscSection, intent(in) :: section
        integer(int32), intent(in) :: output_field
        !> The field of the solution and its unit.
        PetscInt, intent(in) :: field
        real(real64), intent(in) :: scale
        real(real64), intent(inout) :: raw(:)

        PetscSection :: solution_section
        PetscScalar, pointer :: solution(:)
        PetscInt :: point, p_start, p_end, offset, solution_offset, num_dofs
        PetscErrorCode :: ierr

        call DMGetLocalSection(self%dm, solution_section, ierr)
        if (ierr == 0) call PetscSectionGetChart(section, p_start, p_end, ierr)
        if (ierr == 0) call VecGetArrayRead(self%local_solution, solution, ierr)
        if (ierr /= 0) error stop "PETSc could not open the accepted state"
        do point = p_start, p_end - 1
            call PetscSectionGetFieldDof(section, point, output_field, num_dofs, ierr)
            call check_status(ierr, "PETSc could not locate an output value")
            if (num_dofs <= 0) cycle
            call PetscSectionGetFieldOffset(section, point, output_field, offset, ierr)
            call check_status(ierr, "PETSc could not locate an output value")
            call PetscSectionGetFieldOffset(solution_section, point, field, solution_offset, ierr)
            call check_status(ierr, "PETSc could not locate an unknown")
            raw(offset + 1) = scale*solution(solution_offset + 1)
        end do
        call VecRestoreArrayRead(self%local_solution, solution, ierr)
        call check_status(ierr, "PETSc could not close the accepted state")
    end subroutine fill_points

    function ieee_nan() result(value)
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
        implicit none (type, external)
        real(real64) :: value

        value = ieee_value(1.0_real64, ieee_quiet_nan)
    end function ieee_nan

    !> The centroid of the reference cell PETSc maps a cell from: \(-(d-1)/(d+1)\) in every coordinate of a simplex,
    !> zero in a product of segments.
    function reference_centroid(self, cell) result(reference)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        PetscInt, intent(in) :: cell
        real(real64) :: reference(self%dimension)

        reference = 0.0_real64
        if (is_simplex(self, cell)) reference = -real(self%dimension - 1, real64)/real(self%dimension + 1, real64)
    end function reference_centroid

    !> Whether a cell has one face more than its dimension; the others are products of segments.
    function is_simplex(self, cell) result(simplex)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        PetscInt, intent(in) :: cell
        logical :: simplex

        PetscInt :: num_faces
        PetscErrorCode :: ierr

        call DMPlexGetConeSize(self%dm, cell, num_faces, ierr)
        if (ierr /= 0) error stop "PETSc could not read a cell"
        simplex = num_faces == self%dimension + 1
    end function is_simplex

    !> The accepted state as a local vector with its boundary values.
    subroutine refresh_local_solution(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        PetscErrorCode :: ierr

        call DMGlobalToLocalBegin(self%dm, self%old_solution, INSERT_VALUES, self%local_solution, ierr)
        call check_status(ierr, "PETSc could not read the accepted state")
        call DMGlobalToLocalEnd(self%dm, self%old_solution, INSERT_VALUES, self%local_solution, ierr)
        call check_status(ierr, "PETSc could not read the accepted state")
        call hold_essential_values(self)
        call insert_essential_values(self, self%local_solution)
        if (self%pressure_field >= 0 .and. self%space(PHYSICS_TYPES_HYDRAULIC) == FE_SPACES_FINITE_VOLUME) then
            call refresh_cell_fluxes(self)
        end if
    end subroutine refresh_local_solution

    !> The flux every cell has by what its faces carry, where the pressure has no gradient to tell it.
    subroutine refresh_cell_fluxes(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        PetscInt :: cell, c_start, c_end
        PetscReal :: volume, centroid(3), normal(3)
        PetscErrorCode :: ierr
        integer(c_int) :: cerr
        logical :: ok

        call DMPlexGetHeightStratum(self%dm, 0, c_start, c_end, ierr)
        if (ierr /= 0) error stop "PETSc could not count the cells"
        if (.not. allocated(self%cell_fluxes)) allocate (self%cell_fluxes(self%dimension, c_end - c_start))
        self%cell_fluxes(:, :) = 0.0_real64
        ok = .true.
        cerr = 0
        call self%physics%add_flux_moments(self%assembly%faces, self%assembly%interior, &
                                           transfer(self%local_solution%v, c_null_ptr), self%cell_fluxes, ok, cerr, &
                                           transfer(self%auxiliary%v, c_null_ptr))
        if (cerr /= 0) error stop "PETSc could not integrate the fluxes of the faces"
        do cell = c_start, c_end - 1
            call PETSCFE_ASSEMBLY%get_point_geometry(transfer(self%dm%v, c_null_ptr), int(cell, c_int), volume, centroid, &
                                                     normal, cerr)
            if (cerr /= 0) error stop "PETSc could not measure a cell"
            self%cell_fluxes(:, cell - c_start + 1) = self%cell_fluxes(:, cell - c_start + 1)/volume
        end do
        if (.not. ok) self%cell_fluxes(:, :) = ieee_nan()
    end subroutine refresh_cell_fluxes

    !> Every output quantity at one reference point of one cell.
    subroutine sample_state(self, cell, reference, sample, ok)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        PetscInt, intent(in) :: cell
        real(real64), intent(in) :: reference(self%dimension)
        real(real64), intent(inout) :: sample(SAMPLE_COUNT)
        logical, intent(inout) :: ok

        real(real64) :: description(6)
        type(c_ptr) :: dm, local
        type(type_petscfe_probe) :: probe
        real(c_double) :: points(self%dimension, 1), values(self%dimension, 1), divergence(1)
        real(c_double) :: gradients(self%dimension, 1, 1)
        real(real64) :: temperature_gradient(MAX_DIMENSION), pressure_gradient(MAX_DIMENSION)
        real(real64) :: inverse_mobility(MAX_DIMENSION*MAX_DIMENSION), flux(MAX_DIMENSION)
        integer(int32) :: slot
        integer(c_int) :: cerr
        PetscInt :: first_cell, last_cell
        PetscErrorCode :: ierr

        sample = 0.0_real64
        ok = .false.
        call DMPlexGetHeightStratum(self%dm, 0, first_cell, last_cell, ierr)
        call check_status(ierr, "PETSc could not count the cells")
        dm = transfer(self%dm%v, dm)
        call probe%initialize(dm)
        local = transfer(self%local_solution%v, local)
        points(:, 1) = reference
        cerr = 0
        temperature_gradient = 0.0_real64
        pressure_gradient = 0.0_real64

        sample(SAMPLE_TEMPERATURE) = self%fixed_temperature
        if (self%temperature_field >= 0) then
            call probe%evaluate_cell_gradient(local, int(self%temperature_field, c_int), int(cell, c_int), &
                                                points, values(1:1, :), gradients, cerr)
            sample(SAMPLE_TEMPERATURE) = self%temperature_scale*values(1, 1)
            temperature_gradient(:self%dimension) = self%temperature_scale*gradients(:, 1, 1)
            call add_constant(PHYSICS_TYPES_THERMAL, self%temperature_scale, sample(SAMPLE_TEMPERATURE))
        end if
        sample(SAMPLE_PRESSURE) = self%fixed_pressure
        if (cerr == 0 .and. self%pressure_field >= 0) then
            call probe%evaluate_cell_gradient(local, int(self%pressure_field, c_int), int(cell, c_int), &
                                                points, values(1:1, :), gradients, cerr)
            sample(SAMPLE_PRESSURE) = self%pressure_scale*values(1, 1)
            pressure_gradient(:self%dimension) = self%pressure_scale*gradients(:, 1, 1)
            call add_constant(PHYSICS_TYPES_HYDRAULIC, self%pressure_scale, sample(SAMPLE_PRESSURE))
        end if
        if (cerr /= 0) return

        call cell_coefficients(self, cell, slot, inverse_mobility)
        description = 0.0_real64
        call self%physics%describe_state(slot, sample(SAMPLE_TEMPERATURE), sample(SAMPLE_PRESSURE), description, ok)
        if (.not. ok) return
        sample(SAMPLE_WATER) = description(1)
        sample(SAMPLE_ICE) = description(2)
        sample(SAMPLE_VAPOR) = description(3)
        sample(SAMPLE_THERMAL_CONDUCTIVITY) = description(4)
        sample(SAMPLE_HEAT_CAPACITY) = description(5)
        sample(SAMPLE_HYDRAULIC_CONDUCTIVITY) = description(6)

        ! Where the temperature is discontinuous, its gradient is the one its flux conducts down.
        if (self%field_numbers(ROLE_FLUX, PHYSICS_TYPES_THERMAL) >= 0) then
            call read_flux(PHYSICS_TYPES_THERMAL, self%heat_flux_scale, temperature_gradient)
            temperature_gradient = -temperature_gradient/description(4)
        end if
        flux = 0.0_real64
        if (self%field_numbers(ROLE_FLUX, PHYSICS_TYPES_HYDRAULIC) >= 0) then
            call read_flux(PHYSICS_TYPES_HYDRAULIC, self%flux_scale, flux)
        else if (self%nodal_flux) then
            call compute_nodal_cell_flux(self, cell, flux, ok)
        else if (self%pressure_field >= 0 .and. self%space(PHYSICS_TYPES_HYDRAULIC) == FE_SPACES_FINITE_VOLUME) then
            flux(:self%dimension) = self%cell_fluxes(:, cell - first_cell + 1)
        else if (self%pressure_field >= 0) then
            call self%physics%compute_darcy_flux(slot, sample(SAMPLE_TEMPERATURE), sample(SAMPLE_PRESSURE), temperature_gradient, &
                                                 pressure_gradient, inverse_mobility, flux, ok)
        end if
        sample(SAMPLE_FLUX:SAMPLE_FLUX_THIRD) = flux
    contains
        !> Add the number per cell one potential is the sum with, if it is one.
        subroutine add_constant(id, scale, value)
            implicit none (type, external)
            integer(int32), intent(in) :: id
            real(real64), intent(in) :: scale
            real(real64), intent(inout) :: value

            if (self%field_numbers(ROLE_CONSTANT, id) < 0 .or. cerr /= 0) return
            call probe%evaluate_cell(local, int(self%field_numbers(ROLE_CONSTANT, id), c_int), int(cell, c_int), points, &
                                     values(1:1, :), divergence, cerr)
            value = value + scale*values(1, 1)
        end subroutine add_constant

        !> The flux unknown of one equation at the point.
        subroutine read_flux(id, scale, value)
            implicit none (type, external)
            integer(int32), intent(in) :: id
            real(real64), intent(in) :: scale
            real(real64), intent(inout) :: value(MAX_DIMENSION)

            call probe%evaluate_cell(local, int(self%field_numbers(ROLE_FLUX, id), c_int), int(cell, c_int), points, values, &
                                     divergence, cerr)
            value(:self%dimension) = scale*values(:, 1)
            ok = ok .and. cerr == 0
        end subroutine read_flux
    end subroutine sample_state

    !> Every owned cell that holds an observation point, and the point it holds.
    !>
    !> A point on a face between cells is held by each of them, so that its samples, averaged in
    !> `write_history`, do not depend on how the cells are numbered or shared among ranks. A brute-force
    !> test of every local cell against its map, once to count and once to record; the observation points are few
    !> and located once.
    subroutine locate_observations(self, points)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        real(real64), intent(in) :: points(:, :)

        type(type_petscfe_probe) :: probe
        PetscInt :: cell, c_start, c_end
        PetscErrorCode :: ierr
        real(c_double) :: reference(self%dimension, 1)
        logical, allocatable :: owned(:)
        integer(c_int) :: cerr, k
        integer(int32) :: point, pass, found

        call DMPlexGetHeightStratum(self%dm, 0, c_start, c_end, ierr)
        if (ierr /= 0) error stop "PETSc could not count the cells"
        call probe%initialize(transfer(self%dm%v, c_null_ptr))
        call PETSCFE_ASSEMBLY%get_owned(transfer(self%dm%v, c_null_ptr), &
                                        [(k, k=int(c_start, c_int), int(c_end, c_int) - 1_c_int)], owned, cerr)
        if (cerr /= 0) error stop "PETSc could not tell which cells this rank owns"
        do pass = 1, 2
            found = 0
            do cell = c_start, c_end - 1
                if (.not. owned(cell - c_start + 1)) cycle
                do point = 1, size(points, 2, kind=int32)
                    call probe%compute_reference_coordinates(int(cell, c_int), points(:, point:point), reference, cerr)
                    if (cerr /= 0) cycle
                    if (.not. holds(self, cell, reference(:, 1))) cycle
                    found = found + 1
                    if (pass == 1) cycle
                    self%observation_cells(found) = cell
                    self%observed_points(found) = point
                end do
            end do
            if (pass == 1) allocate (self%observation_cells(found), self%observed_points(found))
        end do
    end subroutine locate_observations

    !> Whether a point of reference coordinates `reference` lies in a cell, to a slack.
    function holds(self, cell, reference) result(inside)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        PetscInt, intent(in) :: cell
        real(real64), intent(in) :: reference(self%dimension)
        logical :: inside

        real(real64), parameter :: SLACK = 1.0e-10_real64

        ! A reference simplex has its corners at -1 and the unit vectors from there, the other cells are [-1, 1]^d.
        if (is_simplex(self, cell)) then
            inside = all(reference >= -1.0_real64 - SLACK) .and. sum(reference) <= real(2 - self%dimension, real64) + SLACK
        else
            inside = all(abs(reference) <= 1.0_real64 + SLACK)
        end if
    end function holds

    !> One row per series: each observation the mean of the samples of every cell that holds it.
    subroutine write_history(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        type(type_petscfe_probe) :: probe
        real(real64), allocatable :: local(:, :), total(:, :), held(:), holders(:), points(:, :)
        real(real64) :: reference(self%dimension, 1), sample(SAMPLE_COUNT)
        integer(int32) :: k, n, mpi_ierr
        integer(c_int) :: cerr
        logical :: ok

        call refresh_local_solution(self)
        allocate (points, source=self%writers%history%get_points())
        n = size(points, 2, kind=int32)
        allocate (local(SAMPLE_COUNT, n), total(SAMPLE_COUNT, n), held(n), holders(n), source=0.0_real64)
        call probe%initialize(transfer(self%dm%v, c_null_ptr))
        do k = 1, size(self%observation_cells, kind=int32)
            associate (cell => self%observation_cells(k), point => self%observed_points(k))
                call probe%compute_reference_coordinates(int(cell, c_int), points(:, point:point), reference, cerr)
                sample = 0.0_real64
                call sample_state(self, cell, reference(:, 1), sample, ok)
                if (.not. ok) sample = ieee_nan()
                local(:, point) = local(:, point) + sample
                held(point) = held(point) + 1.0_real64
            end associate
        end do
        call self%comm%compute_root_sum(local, total, 0, mpi_ierr)
        if (mpi_ierr == 0) call self%comm%compute_root_sum(held, holders, 0, mpi_ierr)
        if (mpi_ierr /= 0) error stop "MPI could not gather the history samples"
        if (self%comm%get_rank() /= 0) return

        do k = 1, n
            if (holders(k) > 0.0_real64) total(:, k) = total(:, k)/holders(k)
            if (holders(k) <= 0.0_real64) total(:, k) = ieee_nan()
        end do
        call self%writers%history%write(self%time, total)
    end subroutine write_history

end submodule ftcms_output
