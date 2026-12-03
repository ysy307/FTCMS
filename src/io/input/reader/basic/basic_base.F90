submodule(io_input) input_basic_base
    use :: core_parallel_mpi, only: type_communicator
    implicit none (type, external)
contains

    module subroutine initialize_type_input_basic(self, file_name)
        !< Load the input parameters from the JSON file
        implicit none (type, external)
        class(type_input_basic), intent(inout) :: self
        character(len=*), intent(in) :: file_name
        type(type_json_document) :: json

        call allocate_array(self%file_name, file_name)
        call json%initialize()

        call json%load(filename=self%file_name)
        call json%print_error_message(output_unit)

        call self%read_simulation_settings(json)
        call self%read_analysis_controls(json)
        call self%read_geometry_settings(json)
        call self%read_materials(json)
        call self%read_solver_settings(json)
        call self%discretization_settings%read(json, self%analysis_controls%is_active)

        call json%destroy()
        call json%print_error_message(output_unit)

    end subroutine initialize_type_input_basic

    module subroutine display_input_basic(self)
        implicit none (type, external)
        class(type_input_basic), intent(in) :: self

        integer(int32) :: i
        type(type_communicator) :: world

        if (world%get_rank() == 0) then
            write (*, '(A)') "=== Simulation Settings ==="
            call self%simulation_settings%display()
            write (*, '(A)') "=== Analysis Controls ==="
            call self%analysis_controls%display()
            write (*, '(A)') "=== Geometry Settings ==="
            call self%geometry_settings%display()
            write (*, '(A)') "=== Material Settings ==="
            do i = 1, self%num_materials
                call self%materials(i)%display()
            end do
            write (*, '(A)') "=== Solver Settings ==="
            call self%solver_settings%display()
            write (*, '(A)') "=== Discretization Settings ==="
            call self%discretization_settings%display(self%analysis_controls%is_active)
        end if
    end subroutine display_input_basic

end submodule input_basic_base
