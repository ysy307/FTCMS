module core_types_physics_state_thc
    use, intrinsic :: iso_fortran_env, only: real64, int32
    implicit none (type, external)
    private

    public :: type_state_thc

    type :: type_state_thc
        private
        real(real64) :: lambda_xx = 0.0_real64
        real(real64) :: lambda_yy = 0.0_real64
        real(real64) :: lambda_zz = 0.0_real64
        real(real64) :: lambda_xy = 0.0_real64
        real(real64) :: lambda_yz = 0.0_real64
        real(real64) :: lambda_zx = 0.0_real64
    contains
        procedure, pass(self), public :: reset => reset_thc_dispersivity
        procedure, pass(self), public :: set_tensor => set_tensor_thc_dispersivity
        procedure, pass(self), public :: get_matrix => get_matrix_thc_dispersivity
    end type type_state_thc

contains

    pure subroutine reset_thc_dispersivity(self)
        implicit none (type, external)
        class(type_state_thc), intent(inout) :: self

        self%lambda_xx = 0.0_real64
        self%lambda_yy = 0.0_real64
        self%lambda_zz = 0.0_real64
        self%lambda_xy = 0.0_real64
        self%lambda_yz = 0.0_real64
        self%lambda_zx = 0.0_real64
    end subroutine reset_thc_dispersivity

    !> Set every entry of the symmetric tensor.
    pure subroutine set_tensor_thc_dispersivity(self, xx, yy, zz, xy, yz, zx)
        implicit none (type, external)
        class(type_state_thc), intent(inout) :: self
        real(real64), intent(in) :: xx, yy, zz, xy, yz, zx

        self%lambda_xx = xx
        self%lambda_yy = yy
        self%lambda_zz = zz
        self%lambda_xy = xy
        self%lambda_yz = yz
        self%lambda_zx = zx
    end subroutine set_tensor_thc_dispersivity

    !> The tensor as a symmetric 3 by 3 matrix in (x, y, z).
    pure function get_matrix_thc_dispersivity(self) result(matrix)
        implicit none (type, external)
        class(type_state_thc), intent(in) :: self
        real(real64) :: matrix(3, 3)

        matrix(:, 1) = [self%lambda_xx, self%lambda_xy, self%lambda_zx]
        matrix(:, 2) = [self%lambda_xy, self%lambda_yy, self%lambda_yz]
        matrix(:, 3) = [self%lambda_zx, self%lambda_yz, self%lambda_zz]
    end function get_matrix_thc_dispersivity

end module core_types_physics_state_thc
