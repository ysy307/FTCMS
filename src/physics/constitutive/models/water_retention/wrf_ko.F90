submodule(models_wrf) wrf_ko
    implicit none (type, external)
contains
    pure module subroutine calculate_wrf_ko(self, h, Qw)
        implicit none (type, external)
        class(type_wrf_ko), intent(in) :: self
        real(real64), intent(in) :: h
        real(real64), intent(inout) :: Qw

        if (h < 0.0_real64) then
            Qw = self%theta_r + (self%theta_s - self%theta_r) &
                 * 0.5_real64 * erfc(log(h / self%alpha1) / (self%n1 * sqrt(2.0_real64)))
        else
            Qw = self%theta_s
        end if

    end subroutine calculate_wrf_ko

    pure module subroutine calculate_wrf_ko_derivative(self, h, dQw_dh)
        implicit none (type, external)
        class(type_wrf_ko), intent(in) :: self
        real(real64), intent(in) :: h
        real(real64), intent(inout) :: dQw_dh

        if (h < 0.0_real64) then
            dqw_dh = -(self%theta_s - self%theta_r) * &
                     exp(-(log(h / self%alpha1))**2.0_real64 / (2.0_real64 * self%n1**2.0_real64)) / &
                     (sqrt(2.0_real64 * pi) * h * self%n1)
        else
            dqw_dh = 0.0_real64
        end if
    end subroutine calculate_wrf_ko_derivative

end submodule wrf_ko
