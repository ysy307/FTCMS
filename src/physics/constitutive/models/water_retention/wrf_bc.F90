submodule(models_wrf) wrf_bc
    implicit none (type, external)
contains

    pure module subroutine calculate_wrf_bc(self, h, Qw)
        implicit none (type, external)
        class(type_wrf_bc), intent(in) :: self
        real(real64), intent(in) :: h
        real(real64), intent(inout) :: Qw

        if (h < self%alpha1) then
            Qw = self%theta_r + (self%theta_s - self%theta_r) * (self%alpha1 / h)**self%n1
        else
            Qw = self%theta_s
        end if

    end subroutine calculate_wrf_bc

    pure module subroutine calculate_wrf_bc_derivative(self, h, dQw_dh)
        implicit none (type, external)
        class(type_wrf_bc), intent(in) :: self
        real(real64), intent(in) :: h
        real(real64), intent(inout) :: dQw_dh

        !@note alpha1 must be negative
        if (h < self%alpha1) then
            dQw_dh = -(self%theta_s - self%theta_r) * self%n1 &
                     * (self%alpha1 / h)**(self%n1 + 1.0_real64) / self%alpha1
        else
            dQw_dh = 0.0_real64
        end if
    end subroutine calculate_wrf_bc_derivative

end submodule wrf_bc
