!> Darcy's law in the intrinsic plane: the dimension every integrand works in.
module app_ftcms_darcy
    use, intrinsic :: iso_fortran_env, only: int32
    implicit none (type, external)
    private

    public :: PLANE_DIMENSION

    !> The weak form is solved in the two intrinsic coordinates of the analysis plane.
    integer(int32), parameter :: PLANE_DIMENSION = 2
end module app_ftcms_darcy
