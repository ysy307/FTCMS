submodule(models_wrf) wrf_mvg
    implicit none (type, external)
contains
    pure module subroutine calculate_wrf_mvg(self, h, Qw)
        implicit none (type, external)
        class(type_wrf_mvg), intent(in) :: self
        real(real64), intent(in) :: h
        real(real64), intent(inout) :: Qw

        if (h < self%h_crit) then
            Qw = self%theta_r + (self%theta_s - self%theta_r) * &
                 (1.0_real64 + abs(self%alpha1 * h)**self%n1)**(-self%m1)
        else
            Qw = self%theta_s
        end if

    end subroutine calculate_wrf_mvg

    pure module subroutine calculate_wrf_mvg_derivative(self, h, dQw_dh)
        implicit none (type, external)
        class(type_wrf_mvg), intent(in) :: self
        real(real64), intent(in) :: h
        real(real64), intent(inout) :: dQw_dh

        if (h < self%h_crit) then
            dQw_dh = (self%theta_s - self%theta_r) * &
                     self%alpha1**self%n1 * self%m1 * self%n1 * (-h)**(self%n1 - 1.0_real64) * &
                     (1.0_real64 + (-self%alpha1 * h)**self%n1)**(-self%m1 - 1.0_real64)
        else
            dQw_dh = 0.0_real64
        end if

    end subroutine calculate_wrf_mvg_derivative

end submodule wrf_mvg
