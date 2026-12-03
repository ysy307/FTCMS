submodule(io_input) input_conditions_base
    use :: core_parallel_mpi, only: type_communicator
    implicit none (type, external)
contains
    module subroutine initialize_type_conditions(self, file_name, is_active)
        implicit none (type, external)
        class(type_conditions), intent(inout), target :: self
        character(len=*), intent(in) :: file_name
        logical, intent(in) :: is_active(:)
        type(type_json_document) :: json

        call allocate_array(self%file_name, file_name)
        call json%initialize()
        call json%load(filename=self%file_name)
        call json%print_error_message(output_unit)

        call self%read_time_controls(json)
        call self%read_boundary_conditions(json, is_active)
        call self%read_initial_conditions(json, is_active)

        call json%destroy()
        call json%print_error_message(output_unit)


    end subroutine initialize_type_conditions

    module subroutine display_conditions(self)
        implicit none (type, external)
        class(type_conditions), intent(in) :: self

        integer(int32) :: i
        type(type_communicator) :: world

        if (world%get_rank() == 0) then
            write (*, '(A)') "=== Time Controls ==="
            call self%time_control%display()
            write (*, '(A)') "=== Boundary Conditions ==="
            do i = 1, self%num_boundaries
                call self%boundary_conditions(i)%display()
            end do
            write (*, '(A)') "=== Initial Conditions ==="
            call self%initial_conditions%display()
        end if
    end subroutine display_conditions

end submodule input_conditions_base
