submodule(io_input) input_conditions_boundary
    use :: core_constants_ids, only: BC_DATA_PROVIDERS_CONSTANT, BC_DATA_PROVIDERS_TABLE, HYDRAULIC_BC_TYPES_ATMOSPHERIC, &
            HYDRAULIC_BC_TYPES_COUNT, HYDRAULIC_BC_TYPES_DIRICHLET, HYDRAULIC_BC_TYPES_FLUX, HYDRAULIC_BC_TYPES_ROBIN, &
            PHYSICS_TYPES_COUNT, &
            PHYSICS_TYPES_HYDRAULIC, PHYSICS_TYPES_MECHANICAL, PHYSICS_TYPES_THERMAL, THERMAL_BC_TYPES_ATMOSPHERIC, &
            THERMAL_BC_TYPES_CONVECTIVE, THERMAL_BC_TYPES_COUNT, THERMAL_BC_TYPES_DIRICHLET, THERMAL_BC_TYPES_FLUX, &
            THERMAL_BC_TYPES_RADIATION, THERMAL_BC_TYPES_ROBIN
    use :: core_constants_error, only: ERROR_CODES_VAR_INVALID
    implicit none (type, external)
    !------------------------------------------------------------------------------------------------------------------------------
    ! JSON key names for boundary conditions
    !------------------------------------------------------------------------------------------------------------------------------
    character(*), parameter :: boundary_conditions = "boundary_conditions"
    character(*), parameter :: id = "id"
    character(*), parameter :: calculate_thermal = "calculate_thermal"
    character(*), parameter :: calculate_hydraulic = "calculate_hydraulic"
    character(*), parameter :: calculate_mechanical = "calculate_mechanical"
    character(*), parameter :: type = "type"
    character(*), parameter :: value_type = "value_type"
    character(*), parameter :: is_uniform = "is_uniform"
    character(*), parameter :: values = "values"
    character(len=16), parameter :: valid_thermal_bc_types(THERMAL_BC_TYPES_COUNT) = &
                                 [character(len=16) :: "dirichlet", "flux", "robin", "convective", "radiation", "atmospheric"]
    character(len=16), parameter :: valid_hydraulic_bc_types(HYDRAULIC_BC_TYPES_COUNT) = &
                                 [character(len=16) :: "dirichlet", "flux", "robin", "seepage", "atmospheric"]

contains

    module subroutine read_conditions_bc(self, json, is_active)
        implicit none (type, external)
        class(type_conditions), intent(inout) :: self
        type(type_json_document), intent(inout) :: json
        logical, intent(in) :: is_active(:)

        logical :: found
        integer(int32) :: i, j
        character(256) :: buffer(2)

        integer(int32) :: physics_type
        integer(int32) :: idx

        idx = 1

        call json%info(boundary_conditions, found=found, n_children=self%num_boundaries)
        if (.not. found .or. self%num_boundaries <= 0) then
            call ERROR%raise(ERROR_CODES_VAR_INVALID, opt=boundary_conditions)
        end if

        if (allocated(self%boundary_conditions)) deallocate (self%boundary_conditions)
        allocate (self%boundary_conditions(self%num_boundaries))

        do i = 1, self%num_boundaries
            buffer(idx) = boundary_conditions//"("//to_string(i)//")"
            idx = idx + 1
            buffer(idx) = id
            call json%get_value(json%join(buffer(1:idx)), self%boundary_conditions(i)%ID, is_required=.true.)

            do j = 1, PHYSICS_TYPES_COUNT
                if (is_active(j)) then
                    physics_type = j

                    select case (physics_type)
                    case (PHYSICS_TYPES_THERMAL)
                        buffer(idx) = calculate_thermal
                    case (PHYSICS_TYPES_HYDRAULIC)
                        buffer(idx) = calculate_hydraulic
                    case (PHYSICS_TYPES_MECHANICAL)
                        buffer(idx) = calculate_mechanical
                    end select
                    call json%get_value(json%join(buffer(1:idx)), self%boundary_conditions(i)%physics(j)%is_active, &
                                        is_required=.true.)

                    if (self%boundary_conditions(i)%physics(j)%is_active) then
                        physics_type = j
                        select case (physics_type)
                        case (PHYSICS_TYPES_THERMAL)
                            buffer(idx) = thermal
                        case (PHYSICS_TYPES_HYDRAULIC)
                            buffer(idx) = hydraulic
                        case (PHYSICS_TYPES_MECHANICAL)
                            buffer(idx) = mechanical
                        end select

                        call read_conditions_bc_local(self%boundary_conditions(i)%physics(j), json, buffer, idx, physics_type)
                    end if
                end if
            end do

            idx = idx - 1

        end do

    end subroutine read_conditions_bc

    module subroutine read_conditions_bc_local(self, json, buffer_in, end_index, physics_type)
        implicit none (type, external)
        class(type_boundary_local), intent(inout) :: self
        type(type_json_document), intent(inout) :: json
        character(*), intent(in) :: buffer_in(:)
        integer(int32), intent(in) :: end_index
        integer(int32), intent(in) :: physics_type

        character(len=256), allocatable :: local_buffer(:)
        integer(int32) :: bc_kind
        integer(int32) :: idx

        ! idx is the base path depth (e.g., "boundary_conditions(1)", "thermal" = 2 elements)
        idx = end_index
        allocate (local_buffer(size(buffer_in) + 2))
        local_buffer(1:idx) = buffer_in(1:idx)

        ! Path: ...thermal.type
        local_buffer(idx + 1) = type
        bc_kind = -1
        select case (physics_type)
        case (PHYSICS_TYPES_THERMAL)
            local_buffer(idx) = thermal
            call json%get_value(json%join(local_buffer(1:idx + 1)), self%bc_type, is_required=.true., &
                                valid_list=valid_thermal_bc_types)
            bc_kind = THERMAL_BC_TYPES%to_id(self%bc_type)
        case (PHYSICS_TYPES_HYDRAULIC)
            local_buffer(idx) = hydraulic
            call json%get_value(json%join(local_buffer(1:idx + 1)), self%bc_type, is_required=.true., &
                                valid_list=valid_hydraulic_bc_types)
            bc_kind = HYDRAULIC_BC_TYPES%to_id(self%bc_type)
        case default
            call json%get_value(json%join(local_buffer(1:idx + 1)), self%bc_type, is_required=.true.)
        end select

        ! Atmospheric BC: values are set dynamically by the solver; skip provider config.
        if (bc_kind == THERMAL_BC_TYPES_ATMOSPHERIC .or. &
            bc_kind == HYDRAULIC_BC_TYPES_ATMOSPHERIC) then
            call allocate_array(self%bc_value_type, 'constant')
            self%num_time_points = 0
            return
        end if

        ! Path: ...thermal.value_type
        local_buffer(idx + 1) = value_type
        call json%get_value(json%join(local_buffer(1:idx + 1)), self%bc_value_type, is_required=.true.)

        if (allocated(self%values)) deallocate (self%values)
        local_buffer(idx + 1) = values
        select case (BC_DATA_PROVIDERS%to_id(self%bc_value_type))
        case (BC_DATA_PROVIDERS_CONSTANT)
            call read_constant_values(self, json, local_buffer(1:idx + 1), bc_kind)
        case (BC_DATA_PROVIDERS_TABLE)
            call read_table_values(self, json, local_buffer(1:idx + 2), bc_kind)
        end select
    end subroutine read_conditions_bc_local

    !> Whether a condition of this kind is one value at each time, a Dirichlet or a flux one.
    pure logical function is_scalar_condition(bc_kind)
        implicit none (type, external)
        integer(int32), intent(in) :: bc_kind

        is_scalar_condition = any(bc_kind == [THERMAL_BC_TYPES_DIRICHLET, THERMAL_BC_TYPES_FLUX, &
                                              HYDRAULIC_BC_TYPES_DIRICHLET, HYDRAULIC_BC_TYPES_FLUX])
    end function is_scalar_condition

    !> The values of a constant condition, at ...values.
    subroutine read_constant_values(boundary, json, path, bc_kind)
        implicit none (type, external)
        type(type_boundary_local), intent(inout) :: boundary
        type(type_json_document), intent(inout) :: json
        !> The path of the values
        character(len=*), intent(in) :: path(:)
        integer(int32), intent(in) :: bc_kind

        boundary%num_time_points = 1
        allocate (boundary%values(boundary%num_time_points))
        call json%get_value(json%join(path), boundary%values(1)%values, is_required=.true.)
        ! For Dirichlet/Flux, copy first array element as scalar value
        if (is_scalar_condition(bc_kind) .and. size(boundary%values(1)%values) > 0) then
            boundary%values(1)%value = boundary%values(1)%values(1)
        end if
    end subroutine read_constant_values

    !> The times and values of a tabulated condition, at ...values(i).time and ...values(i).value.
    subroutine read_table_values(boundary, json, path, bc_kind)
        implicit none (type, external)
        type(type_boundary_local), intent(inout) :: boundary
        type(type_json_document), intent(inout) :: json
        !> The path of the values, and room for one more key
        character(len=*), intent(inout) :: path(:)
        integer(int32), intent(in) :: bc_kind

        logical :: found, found_time_real, found_time_string
        integer(int32) :: i, n

        n = size(path)
        call json%info(json%join(path(1:n - 1)), found=found, n_children=boundary%num_time_points)
        if (.not. found .or. boundary%num_time_points <= 0) then
            call ERROR%raise(ERROR_CODES_VAR_INVALID, opt=json%join(path(1:n - 1)))
        end if
        allocate (boundary%values(boundary%num_time_points))
        if (.not. (is_scalar_condition(bc_kind) .or. any(bc_kind == [THERMAL_BC_TYPES_ROBIN, THERMAL_BC_TYPES_CONVECTIVE, &
                                                                     THERMAL_BC_TYPES_RADIATION, HYDRAULIC_BC_TYPES_ROBIN]))) return

        do i = 1, boundary%num_time_points
            path(n - 1) = values//"("//to_string(i)//")"
            path(n) = "time"
            call json%get_value(json%join(path), boundary%values(i)%time, found=found_time_real, is_required=.false.)
            call json%get_value(json%join(path), boundary%values(i)%time_iso, found=found_time_string, is_required=.false.)
            if (.not. (found_time_real .or. found_time_string)) call ERROR%raise(ERROR_CODES_VAR_INVALID, opt=json%join(path))
            path(n) = "value"
            if (is_scalar_condition(bc_kind)) then
                call json%get_value(json%join(path), boundary%values(i)%value, is_required=.true.)
            else
                call json%get_value(json%join(path), boundary%values(i)%values, is_required=.true.)
            end if
        end do
    end subroutine read_table_values

    module subroutine display_boundary_conditions(self)
        implicit none (type, external)
        class(type_boundary_conditions), intent(in) :: self

        !! TODO: Display separately per physics type
    end subroutine display_boundary_conditions

    subroutine display_boundary_local(boundary, title, target_physics)
        implicit none (type, external)
        type(type_boundary_local), intent(in) :: boundary(:)
        character(*), intent(in) :: title
        integer(int32), intent(in) :: target_physics

        !! TODO: Display separately per physics type
    end subroutine display_boundary_local

end submodule input_conditions_boundary
