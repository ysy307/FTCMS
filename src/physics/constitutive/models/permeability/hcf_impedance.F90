submodule(models_hcf) hcf_impedance
    use :: constitutive_laws, only:ICE_IMPEDANCE, ICE_IMPEDANCE_RATIO
    use :: core_constants_ids, only: tangent_pressure, tangent_temperature
    implicit none (type, external)
contains

    !> Impedance factor of Hansson et al. (2004):
    !> \( Q = \theta_\mathrm{ice} / (\theta_\mathrm{T} - \theta_\mathrm{r}) \), the ice fraction of the
    !> total (minus residual) water content.  The impedance \(10^{-\Omega Q}\)
    !> with \(\Omega = 7\) was calibrated against the Mizoguchi columns using
    !> THIS definition; passing the raw volumetric ice content instead changes
    !> the meaning (and effective strength) of the calibrated factor.
    pure module subroutine calc_ratio_impedance(self, state, ratio, tangent)
        implicit none (type, external)
        class(abst_hcf_impedance), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: ratio
        real(real64), intent(inout), optional :: tangent(2)

        real(real64) :: Qw, Qi, denom
        real(real64) :: dQw(2), dQi(2)

        call state%get(water_content=Qw, ice_content=Qi)
        if (present(tangent)) tangent(:) = 0.0_real64
        denom = Qw + Qi - self%parameters%theta_r
        if (.not. (denom > tiny(1.0_real64) .and. Qi > 0.0_real64)) then
            ratio = 0.0_real64
            return
        end if

        if (present(tangent)) then
            call state%get(dQw_dP=dQw(tangent_pressure), dQw_dT=dQw(tangent_temperature), &
                           dQi_dP=dQi(tangent_pressure), dQi_dT=dQi(tangent_temperature))
            call ICE_IMPEDANCE_RATIO%evaluate_tangent(self%parameters%theta_r, Qw, dQw, Qi, dQi, ratio, tangent)
        else
            call ICE_IMPEDANCE_RATIO%evaluate(self%parameters%theta_r, Qw, Qi, ratio)
        end if
        ! The cap is a branch of its own, constant in both unknowns.
        if (ratio > 1.0_real64) then
            ratio = 1.0_real64
            if (present(tangent)) tangent(:) = 0.0_real64
        end if
    end subroutine calc_ratio_impedance

    pure module subroutine calc_impedance_exp(self, Qice, kr, dkr_dQ)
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
