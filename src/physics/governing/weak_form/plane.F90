!> The analysis plane: the dimension every integrand works in.
module physics_governing_weak_form_plane
    use, intrinsic :: iso_fortran_env, only: int32
    implicit none (type, external)
    private

    public :: PLANE_DIMENSION

    !> The weak form is solved in the two intrinsic coordinates of the analysis plane.
    integer(int32), parameter :: PLANE_DIMENSION = 2
end module physics_governing_weak_form_plane
