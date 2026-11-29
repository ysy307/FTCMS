submodule(models_hcf) hcf_impedance
    use :: constitutive_laws, only:ICE_IMPEDANCE
    implicit none (type, external)
contains

    module subroutine calc_impedance_exp(self, Qice, kr, dkr_dQ)
        implicit none (type, external)
        class(type_hcf_impedance_exp), intent(in) :: self
        real(real64), intent(in) :: Qice
        real(real64), intent(inout) :: kr
        real(real64), intent(inout), optional :: dkr_dQ

        real(real64) :: dkr(1)

        associate (params => self%parameters)
            if (present(dkr_dQ)) then
                call ICE_IMPEDANCE%evaluate_tangent(params%omega, Qice, [1.0_real64], kr, dkr)
                dkr_dQ = dkr(1)
            else
                call ICE_IMPEDANCE%evaluate(params%omega, Qice, kr)
            end if
        end associate

    end subroutine calc_impedance_exp

end submodule hcf_impedance
