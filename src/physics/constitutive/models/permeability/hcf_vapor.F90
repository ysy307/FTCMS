!> This implementation based on:
!> Saito, H., Šimůnek, J. and Mohanty, B.P. (2006)
!> Numerical analysis of coupled water, vapor, and heat transport in the vadose zone, Vadose zone journal: VZJ, 5(2), pp. 784–800.
submodule(models_hcf) hcf_vapor
    implicit none (type, external)
contains

    !> Da is the diffusivity of water vapor in air (m2 s2 1) at tem- perature T (K) in Eq. (16)
    !> \(D_a = 2.12 \times 10^{-5} \left(\frac{T}{273.15}\right)^2 \)
    module subroutine calc_diffusivity_vapor_in_air(self, temperature, Da)
        implicit none (type, external)
        !> HCF object
        class(type_hcf_vapor), intent(in) :: self
        !> Temperature [degrees C]
        real(real64), intent(in) :: temperature
        !> Diffusivity of water vapor in air [m^2/s]
        real(real64), intent(inout) :: Da

        real(real64) :: relative_temp

        relative_temp = (temperature + TtoK) / 273.15_real64

        Da = 2.12e-5_real64 * relative_temp * relative_temp

    end subroutine calc_diffusivity_vapor_in_air

    !> Reference: Eq. (15)
    module subroutine calc_tortuosity_factor_vapor(self, Qa, Qs, tau)
        implicit none (type, external)
        class(type_hcf_vapor), intent(in) :: self
        !> Air-filled porosity [-]
        real(real64), intent(in) :: Qa
        !> Saturated water content [-]
        real(real64), intent(in) :: Qs
        !> Tortuosity factor [-]
        real(real64), intent(inout) :: tau

        if (Qa <= 0.0_real64 .or. Qs <= epsilon(0.0_real64)) then
            tau = 0.0_real64
            return
        end if

        tau = Qa**(10.0_real64 / 3.0_real64) / Qs**2.0_real64

    end subroutine calc_tortuosity_factor_vapor

    !> Reference: Eq. (19)
    module subroutine calc_enhancement_factor_vapor(self, Qw, Qs, fc, eta)
        implicit none (type, external)
        !> HCF object
        class(type_hcf_vapor), intent(in) :: self
        !> Water content [-]
        real(real64), intent(in) :: Qw
        !> Saturated water content [-]
        real(real64), intent(in) :: Qs
        !> Mass fraction of clay [-]
        real(real64), intent(in) :: fc
        !> Enhancement factor [-]
        real(real64), intent(inout) :: eta

        real(real64) :: Qw_ratio

        if (fc <= 0.0_real64 .or. Qs <= epsilon(0.0_real64)) then
            eta = 1.0_real64
            return
        end if

        Qw_ratio = Qw / Qs

        eta = 9.5_real64 + 3.0_real64 * Qw_ratio - 8.5_real64 * exp(-((1.0_real64 + 2.6_real64 / sqrt(fc)) * Qw_ratio)**4)

    end subroutine calc_enhancement_factor_vapor

    module subroutine calc_Kvh_vapor(self, state, Kvh)
        implicit none (type, external)
        class(type_hcf_vapor), intent(in) :: self
        !> `Temperature`, `Pressure`, `Air_content`, `Porosity`, `Relative_humidity`
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: Kvh

        real(real64) :: Dv, Da, tau
        real(real64) :: rho_water, rho_vapor_sat
        real(real64) :: temperature, pressure, air_content, porosity, rh

        call state%get(air_content=air_content)
        call state%get(porosity=porosity)

        if (air_content <= 0.0_real64 .or. porosity <= 0.0_real64) then
            Kvh = 0.0_real64
            return
        end if

        call state%get(temperature=temperature)
        call state%get(pressure=pressure)
        call state%get(relative_humidity=rh)

        call self%calc_diffusivity(temperature, Da)
        call self%calc_tortuosity_factor(air_content, porosity, tau)
        call self%calc_rho_water(state, rho_water)
        call self%calc_rho_vapor_saturation(state, rho_vapor_sat)

        Dv = Da * tau
        Kvh = Dv * rho_vapor_sat * Mw * g * rh / (Rg * (TtoK + temperature) * rho_water)

    end subroutine calc_Kvh_vapor

    module subroutine calc_KvT_vapor(self, state, KvT)
        implicit none (type, external)
        class(type_hcf_vapor), intent(in) :: self
        !> `Temperature`, `Pressure`, `Air_content`, `Porosity`, `Water_content`, `Relative_humidity`, `Mass_fraction_clay`
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: KvT

        real(real64) :: Dv, Da, tau, eta
        real(real64) :: rho_water, drho_vapor_sat_dT
        real(real64) :: temperature, pressure, air_content, porosity, water_content, mass_fraction_clay, rh

        call state%get(air_content=air_content)
        call state%get(porosity=porosity)

        if (air_content <= 0.0_real64 .or. porosity <= 0.0_real64) then
            KvT = 0.0_real64
            return
        end if

        call state%get(temperature=temperature)
        call state%get(pressure=pressure)
        call state%get(water_content=water_content)
        call state%get(relative_humidity=rh)
        call state%get(mass_fraction_clay=mass_fraction_clay)

        call self%calc_diffusivity(temperature, Da)
        call self%calc_tortuosity_factor(air_content, porosity, tau)
        call self%calc_enhancement_factor(water_content, porosity, &
                                          mass_fraction_clay, eta)
        call self%calc_rho_water(state, rho_water)
        call self%calc_drho_vapor_saturation_dT(state, drho_vapor_sat_dT)

        Dv = Da * tau * eta
        KvT = Dv * rh * drho_vapor_sat_dT / rho_water

    end subroutine calc_KvT_vapor

end submodule hcf_vapor
