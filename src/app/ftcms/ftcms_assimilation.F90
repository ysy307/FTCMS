#include <petsc/finclude/petscdmplex.h>

!> Coupling the atmospheric ensemble (ETKF) to the soil.
!>
!> At the start and after every accepted step, the surface means of \(T\) and
!> \(p_w\) over the boundary `DataAssimilation.json` names are computed as
!> boundary integrals, reduced over all ranks, and handed to the controller.
!> The controller's analysis goes back through the dynamic data providers of
!> the conditions on that boundary, which the boundary kernels evaluate at the
!> next solve.
submodule(app_ftcms) ftcms_assimilation
    use, intrinsic :: iso_c_binding, only: c_int, c_double, c_null_ptr, c_ptr, c_int32_t
    use :: stdlib_logger, only:global_logger
    use :: governing_atmosphere, only:type_da_config
    use :: module_input, only: type_assimilation_settings
    use :: core_interop_petscfe, only: type_petscfe_probe
    use :: core_interop_petscfe_assembly, only: PETSCFE_ASSEMBLY
    use :: core_constants_ids, only: PHYSICS_TYPES_HYDRAULIC, PHYSICS_TYPES_THERMAL
    use :: core_validation_check_status, only: check_status
    implicit none (type, external)

contains

    module subroutine initialize_assimilation(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        type(type_da_config) :: config
        type(type_assimilation_settings) :: settings
        logical :: enabled
        integer(int32) :: ensemble_size, num_nodes
        real(real64) :: max_height, interval_seconds, sigma_T, sigma_q, sigma_U, z0, albedo, emissivity, Pmin, Pmax
        real(real64) :: lambda_soil, stomatal_resistance, latitude, longitude, tau_atm, utc_offset_hours
        character(len=:), allocatable :: csv_file, upper_bc_file, reference_datetime

        settings = self%input%get_assimilation()
        call settings%get_values(enabled=enabled, surface_boundary=self%surface_boundary, &
                                 ensemble_size=ensemble_size, max_height=max_height, num_nodes=num_nodes, &
                                 csv_file=csv_file, upper_bc_file=upper_bc_file, interval_seconds=interval_seconds, &
                                 sigma_T=sigma_T, sigma_q=sigma_q, sigma_U=sigma_U, z0=z0, albedo=albedo, &
                                 emissivity=emissivity, Pmin=Pmin, Pmax=Pmax, lambda_soil=lambda_soil, &
                                 stomatal_resistance=stomatal_resistance, reference_datetime=reference_datetime, &
                                 latitude=latitude, longitude=longitude, tau_atm=tau_atm, &
                                 utc_offset_hours=utc_offset_hours)
        self%assimilation_enabled = enabled
        if (.not. enabled) return
        if (.not. (self%is_active(PHYSICS_TYPES_THERMAL) .and. self%is_active(PHYSICS_TYPES_HYDRAULIC))) then
            error stop "Assimilation exchanges heat and water with the surface: both equations must be solved"
        end if
        call config%set_values(ensemble_size=ensemble_size, max_height=max_height, num_nodes=num_nodes, &
                               csv_file=csv_file, upper_bc_file=upper_bc_file, interval_seconds=interval_seconds, &
                               sigma_T=sigma_T, sigma_q=sigma_q, sigma_U=sigma_U, z0=z0, albedo=albedo, &
                               emissivity=emissivity, Pmin=Pmin, Pmax=Pmax, lambda_soil=lambda_soil, &
                               stomatal_resistance=stomatal_resistance, reference_datetime=reference_datetime, &
                               latitude=latitude, longitude=longitude, tau_atm=tau_atm, &
                               utc_offset_hours=utc_offset_hours)
        call self%assimilation%initialize(config, bc_entity_thermal=self%surface_boundary, &
                                          bc_entity_hydraulic=self%surface_boundary, &
                                          directory=self%writers%directory)
        call global_logger%log_information("Data assimilation on boundary "//trim(int_text(self%surface_boundary)))
    end subroutine initialize_assimilation

    module subroutine assimilate(self)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self

        real(real64) :: temperature, pressure

        if (.not. self%assimilation_enabled) return
        call surface_means(self, temperature, pressure)
        call self%assimilation%set_surface_state(temperature, pressure)
        call self%physics%assimilate(self%assimilation, self%time, 1.0_real64 + self%time/86400.0_real64)
    end subroutine assimilate

    !> \(\int_\Gamma T\,ds/|\Gamma|\) and the same for \(p_w\), over all ranks.
    !>
    !> Each owned facet contributes its length times the field at its centroid,
    !> evaluated in the facet's one cell.
    subroutine surface_means(self, temperature, pressure)
        implicit none (type, external)
        class(type_ftcms), intent(inout) :: self
        real(real64), intent(inout) :: temperature, pressure

        character(len=*), parameter :: FAILED = "PETSc could not read the surface boundary"
        IS :: facets
        PetscInt, pointer :: points(:), support(:)
        PetscInt :: k, global_start, global_end
        PetscErrorCode :: ierr
        real(real64) :: local(3), total(3)
        type(c_ptr) :: dm, solution
        type(type_petscfe_probe) :: probe

        call DMGlobalToLocalBegin(self%dm, self%old_solution, INSERT_VALUES, self%local_solution, ierr)
        call check_status(ierr, "PETSc could not read the accepted state")
        call DMGlobalToLocalEnd(self%dm, self%old_solution, INSERT_VALUES, self%local_solution, ierr)
        call check_status(ierr, "PETSc could not read the accepted state")
        call hold_essential_values(self)
        call insert_essential_values(self, self%local_solution)
        dm = transfer(self%dm%v, dm)
        call probe%initialize(dm)
        solution = transfer(self%local_solution%v, solution)

        local = 0.0_real64
        if (.not. stratum_is_empty(self%dm, self%surface_boundary)) then
            call DMGetStratumIS(self%dm, "Face Sets", self%surface_boundary, facets, ierr)
            call check_status(ierr, FAILED)
            call ISGetIndices(facets, points, ierr)
            if (ierr /= 0) error stop FAILED
            do k = 1, size(points)
                call DMPlexGetPointGlobal(self%dm, points(k), global_start, global_end, ierr)
                call check_status(ierr, FAILED)
                if (global_start < 0) cycle
                call DMPlexGetSupport(self%dm, points(k), support, ierr)
                if (ierr /= 0) error stop FAILED
                if (size(support) == 1) call add_facet(self, probe, solution, points(k), support(1), local)
                call DMPlexRestoreSupport(self%dm, points(k), support, ierr)
                call check_status(ierr, FAILED)
            end do
            call ISRestoreIndices(facets, points, ierr)
            call check_status(ierr, FAILED)
            call ISDestroy(facets, ierr)
            call check_status(ierr, FAILED)
        end if
        total = local
        call self%comm%compute_global_sum(total, ierr)
        call check_status(ierr, "MPI could not sum the surface means")
        if (.not. (total(3) > 0.0_real64)) error stop "The surface boundary of DataAssimilation.json has no facets"
        temperature = total(1)/total(3)
        pressure = total(2)/total(3)
    end subroutine surface_means

    !> Add one facet's length, and its length times \(T\) and \(p_w\) at its
    !> centroid, evaluated in its one cell.
    subroutine add_facet(self, probe, solution, facet, cell, sums)
        implicit none (type, external)
        class(type_ftcms), intent(in) :: self
        type(type_petscfe_probe), intent(in) :: probe
        !> The local state
        type(c_ptr), intent(in) :: solution
        PetscInt, intent(in) :: facet, cell
        !> The length and the two integrals so far
        real(real64), intent(inout) :: sums(3)

        PetscReal :: area, centroid(3), normal(3)
        real(c_double) :: plane(self%dimension, 1), reference(self%dimension, 1), values(self%dimension, 1)
        real(c_double) :: divergence(1)
        integer(c_int) :: cerr

        call PETSCFE_ASSEMBLY%get_point_geometry(transfer(self%dm%v, c_null_ptr), int(facet, c_int), area, centroid, normal, &
                                                 cerr)
        call check_status(cerr, "PETSc could not measure a surface facet")
        plane(:, 1) = real(centroid(1:self%dimension), c_double)
        call probe%compute_reference_coordinates(int(cell, c_int), plane, reference, cerr)
        call check_status(cerr, "PETSc could not locate a surface facet in its cell")
        call probe%evaluate_cell(solution, int(self%temperature_field, c_int), int(cell, c_int), &
                                 reference, values(1:1, :), divergence, cerr)
        call check_status(cerr, "PETSc could not evaluate the surface temperature")
        sums(1) = sums(1) + area*self%temperature_scale*values(1, 1)
        call probe%evaluate_cell(solution, int(self%pressure_field, c_int), int(cell, c_int), &
                                 reference, values(1:1, :), divergence, cerr)
        call check_status(cerr, "PETSc could not evaluate the surface pressure")
        sums(2) = sums(2) + area*self%pressure_scale*values(1, 1)
        sums(3) = sums(3) + area
    end subroutine add_facet

    pure function int_text(value) result(text)
        implicit none (type, external)
        integer(int32), intent(in) :: value
        character(len=16) :: text

        write (text, '(i0)') value
    end function int_text

end submodule ftcms_assimilation
