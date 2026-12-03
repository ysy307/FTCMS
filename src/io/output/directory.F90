!> Where a run writes its output.
module io_output_directory
    use, intrinsic :: iso_fortran_env, only: int32
    use :: core_parallel_mpi, only: type_communicator
    use :: core_allocate, only: allocate_array
    implicit none (type, external)
    private

    public :: type_output_directory

    !> The `Output/` directory of the project, and which rank writes its text files.
    type :: type_output_directory
        private
        !> The directory, with a trailing slash.
        character(len=:), allocatable :: path
        logical :: root = .false.
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_output_directory
        ! ---- Inquiry ----
        procedure, public, pass(self) :: is_root => is_directory_root
        ! ---- Getter ----
        procedure, public, pass(self) :: get_path => get_directory_path
    end type type_output_directory

contains

    !> Create `Output/Files/` of the project `FTCMS_PROJECT_PATH` names, collectively.
    !>
    !> Fails by `error stop` when the variable is not set.
    subroutine initialize_output_directory(self, comm)
        implicit none (type, external)
        class(type_output_directory), intent(inout) :: self
        !> The communicator of the run.
        type(type_communicator), intent(in) :: comm

        character(len=4096) :: project
        integer(int32) :: length, status, mpi_ierr

        call get_environment_variable("FTCMS_PROJECT_PATH", project, length, status)
        if (status /= 0) error stop "FTCMS_PROJECT_PATH is not set"
        if (project(length:length) /= "/") then
            project(length + 1:length + 1) = "/"
            length = length + 1
        end if
        call allocate_array(self%path, project(:length)//"Output/")
        self%root = comm%get_rank() == 0
        if (self%root) call execute_command_line("mkdir -p '"//self%path//"Files'", exitstat=status)
        call comm%barrier(mpi_ierr)
        if (mpi_ierr /= 0) error stop "MPI could not wait for the output directory"
    end subroutine initialize_output_directory

    !> Whether this rank writes the text files.
    pure function is_directory_root(self) result(root)
        implicit none (type, external)
        class(type_output_directory), intent(in) :: self
        logical :: root

        root = allocated(self%path) .and. self%root
    end function is_directory_root

    !> The directory, with a trailing slash.
    pure function get_directory_path(self) result(path)
        implicit none (type, external)
        class(type_output_directory), intent(in) :: self
        character(len=:), allocatable :: path

        allocate (path, source=self%path)
    end function get_directory_path

end module io_output_directory
