submodule(io_input) input_geometry_base
    use :: core_constants_ids, only: IC_METHODS_FROM_FILE, IC_TARGETS_COUNT
    implicit none (type, external)
contains
!================================================================!
    ! Main initialization subroutine
    !================================================================!
    module subroutine initialize_type_input_geometry(self, input)
        implicit none (type, external)
        class(type_input_geometry), intent(inout) :: self
        class(abst_input), intent(in) :: input

        character(len=256), allocatable :: fields_to_read(:)

        character(len=256) :: fullpath
        integer(int32) :: num_nodes, num_cells

        select type (p => input)
        type is (type_input)

            call self%collect_fields_from_conditions(input, fields_to_read)

            fullpath = trim(p%input_path)//trim(p%basic%geometry_settings%file_name)

            if (.not. ends_with(p%basic%geometry_settings%file_name, '.msh')) then
                call global_logger%log_error("Only Gmsh .msh meshes are read; got " &
                                             //strip(p%basic%geometry_settings%file_name))
                error stop "Unsupported mesh file"
            end if

            ! Node fields carried in the mesh file are not read: PETSc's Gmsh
            ! reader takes the mesh, not the data blocks written beside it.
            if (size(fields_to_read) > 0) then
                call global_logger%log_error("Initial conditions cannot be read from the mesh file: " &
                                             //strip(fields_to_read(1)))
                error stop "Unsupported initial condition source"
            end if

            call self%mesh%load(strip(fullpath), p%basic%simulation_settings%calculate_type)

            call self%mesh%get_size(num_nodes, num_cells)
            call global_logger%log_message("Mesh read: nodes="//to_string(num_nodes)//", cells="//to_string(num_cells))

            ! Always deallocate here
            if (allocated(fields_to_read)) deallocate (fields_to_read)

        end select

    end subroutine initialize_type_input_geometry

    module subroutine collect_fields_from_conditions(self, input, field_list)
        implicit none (type, external)
        class(type_input_geometry), intent(inout) :: self
        class(abst_input), intent(in) :: input
        character(len=256), allocatable, intent(inout) :: field_list(:)

        character(len=256) :: temp_list(IC_TARGETS_COUNT)
        character(len=256) :: current_field_name

        integer(int32) :: num_fields, i, k
        logical :: is_duplicate

        ! The list is replaced, not appended to.
        if (allocated(field_list)) deallocate (field_list)
        num_fields = 0

        select type (p => input)
        type is (type_input)
            ! Loop over all initial conditions by index
            do i = 1, IC_TARGETS_COUNT

                ! Skip if this analysis type is not active
                if (.not. p%basic%analysis_controls%is_active(i)) cycle

                ! Process only if initial condition reads from file
                if (p%conditions%initial_conditions%physics(i)%type == IC_METHODS%to_name(IC_METHODS_FROM_FILE)) then

                    ! Check if field name is assigned
                    if (allocated(p%conditions%initial_conditions%physics(i)%field_name)) then
                        current_field_name = p%conditions%initial_conditions%physics(i)%field_name

                        ! Check for duplicates
                        is_duplicate = .false.
                        do k = 1, num_fields
                            if (trim(temp_list(k)) == trim(current_field_name)) then
                                is_duplicate = .true.
                                exit
                            end if
                        end do

                        ! Add to list if not a duplicate
                        if (.not. is_duplicate) then
                            num_fields = num_fields + 1
                            temp_list(num_fields) = current_field_name
                        end if
                    end if
                end if
            end do

            ! Allocate return array with collected field names
            if (num_fields > 0) then
                allocate (field_list(num_fields))
                field_list = temp_list(1:num_fields)
            else
                ! If none found, allocate size-0 array and return
                allocate (field_list(0))
            end if
        end select
    end subroutine collect_fields_from_conditions

end submodule input_geometry_base
