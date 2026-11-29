module core_utils_system_env
    use, intrinsic :: iso_fortran_env, only: int32
    use :: core_parallel_mpi, only: type_communicator
    implicit none (type, external)
    private
    public :: get_env_string

contains

    subroutine get_env_string(env_var_name, value, status)
        implicit none (type, external)
        character(len=*), intent(in) :: env_var_name
        character(len=:), allocatable, intent(inout) :: value
        integer(int32), intent(inout), optional :: status

        character(len=2048) :: buffer
        integer(int32) :: nulpos
        integer(int32) :: stat
        integer(int32) :: ierr
        type(type_communicator) :: world

        if (allocated(value)) deallocate (value)

        ! Initialize variables
        buffer = ''
        stat = 0

        ! Rank 0 reads the environment variable and every rank gets its answer.
        if (world%get_rank() == 0) then
            call get_environment_variable(env_var_name, buffer, status=stat)
            if (stat /= 0) buffer = ''
        end if
        call world%broadcast(stat, 0, ierr)
        if (ierr == 0) call world%broadcast(buffer, 0, ierr)
        if (ierr /= 0) error stop "MPI could not broadcast an environment variable"

        ! Set optional status uniformly across all ranks
        if (present(status)) status = stat

        ! Trim the result and allocate the output string
        if (len_trim(buffer) > 0) then
            nulpos = scan(buffer, achar(0))
            if (nulpos > 0) then
                allocate (character(len=nulpos - 1) :: value)
                value = buffer(1:nulpos - 1)
            else
                allocate (character(len=len_trim(buffer)) :: value)
                value = buffer(1:len_trim(buffer))
            end if
        else
            value = ''
        end if

    end subroutine get_env_string

end module core_utils_system_env
