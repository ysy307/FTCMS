!> Sizes that fix the shape of arrays shared between layers.
module core_constants_sizes
    use, intrinsic :: iso_fortran_env, only: int32
    implicit none (type, external)
    private

    !> Components of a vector or tensor shared between layers; those past the dimension
    !> of the cells are zero.
    integer(int32), parameter, public :: MAX_DIMENSION = 3
    !> How many numbers one boundary condition's data carries at one time.
    integer(int32), parameter, public :: BC_DATA_SIZE = 5
    !> How many (equation, boundary) pairs one run may register.
    integer(int32), parameter, public :: MAX_BOUNDARY_SLOTS = 64
    !> Length of the name of a boundary label.
    integer(int32), parameter, public :: BOUNDARY_LABEL_LENGTH = 32
end module core_constants_sizes
