submodule(models_hcf) hcf_dvgch
    use :: constitutive_laws, only:KR_DURNER
    implicit none (type, external)
contains
    !> The Durner law with one inverse air-entry head shared by both pore systems.
    pure module subroutine calc_kr_base_dvgch(self, h, kr, dkr_dh)
        implicit none (type, external)
        class(type_hcf_base_dvgch), intent(in) :: self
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
                call KR_DURNER%evaluate_tangent(params%alpha1, params%n1, params%m1, params%alpha1, params%n2, params%m2, &
                                                params%w1, params%w2, params%l, h, [1.0_real64], kr, dkr)
                dkr_dh = dkr(1)
            else
                call KR_DURNER%evaluate(params%alpha1, params%n1, params%m1, params%alpha1, params%n2, params%m2, &
                                        params%w1, params%w2, params%l, h, kr)
            end if
        end associate
    end subroutine calc_kr_base_dvgch

end submodule hcf_dvgch
