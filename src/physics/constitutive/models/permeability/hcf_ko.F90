submodule(models_hcf) hcf_ko
    use :: constitutive_laws, only:KR_KOSUGI
    implicit none (type, external)
contains
    pure module subroutine calc_kr_base_ko(self, h, kr, dkr_dh)
        implicit none (type, external)
        class(type_hcf_base_ko), intent(in) :: self
        real(real64), intent(in) :: h
        real(real64), intent(inout) :: kr
        real(real64), intent(inout), optional :: dkr_dh

        real(real64) :: dkr(1)

        associate (params => self%parameters)
            if (.not. (h < 0.0_real64)) then
                ! A non-negative head is saturated: k_r = 1.
                kr = 1.0_real64
                if (present(dkr_dh)) dkr_dh = 0.0_real64
            else if (present(dkr_dh)) then
                call KR_KOSUGI%evaluate_tangent(params%alpha1, params%n1, params%l, h, [1.0_real64], kr, dkr)
                dkr_dh = dkr(1)
            else
                call KR_KOSUGI%evaluate(params%alpha1, params%n1, params%l, h, kr)
            end if
        end associate
    end subroutine calc_kr_base_ko

end submodule hcf_ko
