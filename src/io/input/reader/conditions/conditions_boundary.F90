submodule(io_input) input_conditions_boundary
    use :: core_constants_ids, only: BC_DATA_PROVIDERS_CONSTANT, BC_DATA_PROVIDERS_TABLE, HYDRAULIC_BC_TYPES_ATMOSPHERIC, &
            HYDRAULIC_BC_TYPES_COUNT, HYDRAULIC_BC_TYPES_DIRICHLET, HYDRAULIC_BC_TYPES_FLUX, PHYSICS_TYPES_COUNT, &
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

    module subroutine read_conditions_bc(self, json, input)
        implicit none (type, external)
        class(type_conditions), intent(inout) :: self
        type(type_json_document), intent(inout) :: json
        class(abst_input), intent(in) :: input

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

        select type (p => input)
        type is (type_input)
            do i = 1, self%num_boundaries
                buffer(idx) = boundary_conditions//"("//to_string(i)//")"
                idx = idx + 1
                buffer(idx) = id
                call json%get_value(json%join(buffer(1:idx)), self%boundary_conditions(i)%ID, is_required=.true.)

                do j = 1, PHYSICS_TYPES_COUNT
                    if (p%basic%analysis_controls%is_active(j)) then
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
        end select

    end subroutine read_conditions_bc

    module subroutine read_conditions_bc_local(self, json, buffer_in, end_index, physics_type)
        implicit none (type, external)
        class(type_boundary_local), intent(inout) :: self
        type(type_json_document), intent(inout) :: json
        character(*), intent(in) :: buffer_in(:)
        integer(int32), intent(in) :: end_index
        integer(int32), intent(in) :: physics_type

        character(len=256), allocatable :: local_buffer(:)
        character(len=16), allocatable :: valid_list(:)

        integer(int32) :: bc_kind
        integer(int32) :: bc_value_type

        logical :: found
        logical :: found_time_real, found_time_string
        integer(int32) :: i
        integer(int32) :: idx

        ! idx is the base path depth (e.g., "boundary_conditions(1)", "thermal" = 2 elements)

        idx = end_index

        allocate (local_buffer(size(buffer_in) + 2))
        local_buffer(1:idx) = buffer_in(1:idx)

        select case (physics_type)
        case (PHYSICS_TYPES_THERMAL)
            valid_list = valid_thermal_bc_types
            local_buffer(idx) = thermal
        case (PHYSICS_TYPES_HYDRAULIC)
            valid_list = valid_hydraulic_bc_types
            local_buffer(idx) = hydraulic
        end select

        ! Path: ...thermal.type
        local_buffer(idx + 1) = type
        call json%get_value(json%join(local_buffer(1:idx + 1)), self%bc_type, is_required=.true., valid_list=valid_list)

        select case (physics_type)
        case (PHYSICS_TYPES_THERMAL)
            bc_kind = THERMAL_BC_TYPES%to_id(self%bc_type)
        case (PHYSICS_TYPES_HYDRAULIC)
            bc_kind = HYDRAULIC_BC_TYPES%to_id(self%bc_type)
        end select

        ! Atmospheric BC: values are set dynamically by the solver; skip provider config.
        if (bc_kind == THERMAL_BC_TYPES_ATMOSPHERIC .or. &
            bc_kind == HYDRAULIC_BC_TYPES_ATMOSPHERIC) then
            self%bc_value_type = 'constant'
            self%num_time_points = 0
            return
        end if

        ! Path: ...thermal.value_type
        local_buffer(idx + 1) = value_type
        call json%get_value(json%join(local_buffer(1:idx + 1)), self%bc_value_type, is_required=.true.)
        bc_value_type = BC_DATA_PROVIDERS%to_id(self%bc_value_type)

        if (allocated(self%values)) deallocate (self%values)
        select case (bc_value_type)
        case (BC_DATA_PROVIDERS_CONSTANT)
            self%num_time_points = 1
            allocate (self%values(self%num_time_points))

            ! Path: ...thermal.values
            local_buffer(idx + 1) = values
            call json%get_value(json%join(local_buffer(1:idx + 1)), self%values(1)%values, is_required=.true.)

            ! For Dirichlet/Flux, copy first array element as scalar value
            select case (bc_kind)
            case (THERMAL_BC_TYPES_DIRICHLET, THERMAL_BC_TYPES_FLUX, &
                  HYDRAULIC_BC_TYPES_DIRICHLET, HYDRAULIC_BC_TYPES_FLUX)
                if (allocated(self%values(1)%values)) then
                    if (size(self%values(1)%values) > 0) then
                        self%values(1)%value = self%values(1)%values(1)
                    end if
                end if
            end select

        case (BC_DATA_PROVIDERS_TABLE)
            ! Path: ...thermal.values
            local_buffer(idx + 1) = values
            call json%info(json%join(local_buffer(1:idx + 1)), found=found, n_children=self%num_time_points)
            if (.not. found .or. self%num_time_points <= 0) then
                call ERROR%raise(ERROR_CODES_VAR_INVALID, opt=json%join(local_buffer(1:idx + 1)))
            end if

            allocate (self%values(self%num_time_points))

            select case (bc_kind)
            case (THERMAL_BC_TYPES_DIRICHLET, THERMAL_BC_TYPES_FLUX, &
                  HYDRAULIC_BC_TYPES_DIRICHLET, HYDRAULIC_BC_TYPES_FLUX)
                do i = 1, self%num_time_points
                    ! Path: ...thermal.values(i)
                    local_buffer(idx + 1) = values//"("//to_string(i)//")"

                    ! Path: ...thermal.values(i).time
                    local_buffer(idx + 2) = "time"
                    call json%get_value(json%join(local_buffer(1:idx + 2)), self%values(i)%time, &
                                        found=found_time_real, is_required=.false.)
                    call json%get_value(json%join(local_buffer(1:idx + 2)), self%values(i)%time_iso, &
                                        found=found_time_string, is_required=.false.)

                    if (.not. (found_time_real .or. found_time_string)) then
                        call ERROR%raise(ERROR_CODES_VAR_INVALID, opt=json%join(local_buffer(1:idx + 2)))
                    end if

                    ! Path: ...thermal.values(i).value
                    local_buffer(idx + 2) = "value"
                    call json%get_value(json%join(local_buffer(1:idx + 2)), self%values(i)%value, is_required=.true.)
                end do
            case (THERMAL_BC_TYPES_ROBIN, THERMAL_BC_TYPES_CONVECTIVE, THERMAL_BC_TYPES_RADIATION)
                do i = 1, self%num_time_points
                    ! Path: ...thermal.values(i)
                    local_buffer(idx + 1) = values//"("//to_string(i)//")"

                    ! Path: ...thermal.values(i).time
                    local_buffer(idx + 2) = "time"
                    call json%get_value(json%join(local_buffer(1:idx + 2)), self%values(i)%time, &
                                        found=found_time_real, is_required=.false.)
                    call json%get_value(json%join(local_buffer(1:idx + 2)), self%values(i)%time_iso, &
                                        found=found_time_string, is_required=.false.)

                    if (.not. (found_time_real .or. found_time_string)) then
                        call ERROR%raise(ERROR_CODES_VAR_INVALID, opt=json%join(local_buffer(1:idx + 2)))
                    end if

                    ! Path: ...thermal.values(i).value
                    local_buffer(idx + 2) = "value"
                    call json%get_value(json%join(local_buffer(1:idx + 2)), self%values(i)%values, is_required=.true.)
                end do
            end select
        end select

    end subroutine read_conditions_bc_local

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
