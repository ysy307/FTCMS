!> The status check of a library call.
module core_validation_check_status
    use, intrinsic :: iso_c_binding, only: c_int
    implicit none (type, external)
    private

    public :: check_status

contains

    !> Stop with a message unless a PETSc or MPI call returned success.
    subroutine check_status(status, message)
        implicit none (type, external)
        !> Status the call returned, 0 on success
        integer(c_int), intent(in) :: status
        !> What failed
        character(len=*), intent(in) :: message

        if (status /= 0) error stop message
    end subroutine check_status

end module core_validation_check_status
