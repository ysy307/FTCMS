submodule(materials_heat_capacity) heat_capacity_multiphase
    implicit none (type, external)
contains
    pure module subroutine calc_vhc_gp_1phase(self, state, vhc)
        implicit none (type, external)
        class(type_vhc_1phase), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: vhc

        vhc = self%get_constant(1)
    end subroutine calc_vhc_gp_1phase

    pure module subroutine calc_vhc_gp_2phase(self, state, vhc)
        implicit none (type, external)
        class(type_vhc_2phase), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: vhc

        real(real64) :: phi1, phi2
        real(real64) :: sph_water
        real(real64) :: density_water
        real(real64) :: vhc_water

        call self%get_phi(state, phi1, phi2)

        call self%calc_water_density(state, density_water)
        call self%calc_water_cp(state, sph_water)
        vhc_water = density_water * sph_water

        call calc_vhc_2(self%get_constant(1), phi1, vhc_water, phi2, vhc)
    end subroutine calc_vhc_gp_2phase

    pure module subroutine calc_vhc_gp_3phase(self, state, vhc)
        implicit none (type, external)
        class(type_vhc_3phase), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: vhc

        real(real64) :: phi1, phi2, phi3
        real(real64) :: sph_water, sph_ice
        real(real64) :: density_water, density_ice
        real(real64) :: vhc_water, vhc_ice
        real(real64) :: latent_heat_fusion, dQi_dT

        call self%get_phi(state, phi1, phi2, phi3)

        call self%calc_water_density(state, density_water)
        call self%calc_ice_density(state, density_ice)

        call self%calc_water_cp(state, sph_water)
        call self%calc_ice_cp(state, sph_ice)

        vhc_water = density_water * sph_water
        vhc_ice = density_ice * sph_ice

        call state%get(latent_heat_fusion=latent_heat_fusion)
        call state%get(dQi_dT=dQi_dT)

        call calc_vhc_3a(self%get_constant(1), phi1, vhc_water, phi2, vhc_ice, phi3, &
                         density_ice, latent_heat_fusion, dQi_dT, vhc)
    end subroutine calc_vhc_gp_3phase

    pure module subroutine calc_vhc_gp_4phase(self, state, vhc)
        implicit none (type, external)
        class(type_vhc_4phase), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: vhc

        real(real64) :: phi1, phi2, phi3, phi4
        real(real64) :: sph_water, sph_ice, sph_vapor
        real(real64) :: density_water, density_ice, density_vapor
        real(real64) :: vhc_water, vhc_ice, vhc_vapor
        real(real64) :: latent_heat_fusion, dQi_dT
        real(real64) :: latent_heat_vaporization, dQv_dT

        call self%get_phi(state, phi1, phi2, phi3, phi4)

        call self%calc_water_density(state, density_water)
        call self%calc_ice_density(state, density_ice)
        call self%calc_vapor_density(state, density_vapor)

        call self%calc_water_cp(state, sph_water)
        call self%calc_ice_cp(state, sph_ice)
        call self%calc_vapor_cp(state, sph_vapor)

        vhc_water = density_water * sph_water
        vhc_ice = density_ice * sph_ice
        ! Qv is liquid-equivalent water content, so use water density
        vhc_vapor = density_water * sph_vapor

        call state%get(latent_heat_fusion=latent_heat_fusion)
        call state%get(dQi_dT=dQi_dT)
        call state%get(latent_heat_vaporization=latent_heat_vaporization)
        call state%get(dQv_dT=dQv_dT)

        call calc_vhc_4a(self%get_constant(1), phi1, vhc_water, phi2, vhc_ice, phi3, vhc_vapor, phi4, density_water, &
                         density_ice, latent_heat_fusion, dQi_dT, latent_heat_vaporization, dQv_dT, vhc)
    end subroutine calc_vhc_gp_4phase

end submodule heat_capacity_multiphase
