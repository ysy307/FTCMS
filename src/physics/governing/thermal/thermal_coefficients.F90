!> Implementation overview
!>
!> Algorithm:
!> - Calculates thermal coefficients and governing equation terms
!> - Assembles enthalpy, transient, mass, diffusion, advection, and latent terms
submodule(physics_governing_thermal) thermal_coefficients
    use :: constitutive_laws, only:ENTHALPY_DENSITY
    use :: core_constants_ids, only: COMP_TYPES_XY_2D, COMP_TYPES_XYZ_3D, COMP_TYPES_XZ_2D, tangent_pressure, &
            tangent_temperature
    implicit none (type, external)

contains

    !> Calculate enthalpy (internal energy) density per unit volume
    !>
    !> Mathematical definition:
    !> - Equation of state: \( U = f(T, \phi, \dots) \)
    pure module subroutine calc_enthalpy_density_thermal(self, material_id, state, U, tangent)
        implicit none (type, external)
        !> Thermal governing equation object
        class(type_thermal), intent(in) :: self
        !> Material identifier
        integer(int32), intent(in) :: material_id
        !> Thermodynamic state
        type(type_state), intent(in) :: state
        !> Enthalpy density \( U \) [J/m3]
        !> Overwritten on exit
        real(real64), intent(inout) :: U
        !> \((\partial U/\partial p_w,\partial U/\partial T)\) [J/(m3 Pa), J/(m3 K)]
        !> Overwritten on exit when present
        real(real64), intent(inout), optional :: tangent(2)

        ! Local variables
        real(real64) :: temperature
        real(real64) :: porosity, Qw, Qi, Qv
        real(real64) :: rho_s, rho_w, rho_i
        real(real64) :: c_s, c_w, c_i, c_v
        real(real64) :: Lf, Lv, solid_heat_capacity
        real(real64) :: dT(2), dQw(2), dQi(2), dQv(2)
        real(real64) :: drho_w(2), dc_w(2), drho_i(2), dc_i(2), dc_v(2), dLv(2)
        logical :: with_tangent, has_water, has_ice, has_vapor

        call state%get(temperature=temperature, porosity=porosity, water_content=Qw, ice_content=Qi, vapor_content=Qv)

        with_tangent = present(tangent)
        dT = [0.0_real64, 0.0_real64]
        dT(tangent_temperature) = 1.0_real64
        dQw(:) = 0.0_real64
        dQi(:) = 0.0_real64
        dQv(:) = 0.0_real64
        if (with_tangent) then
            call state%get(dQw_dP=dQw(tangent_pressure), dQw_dT=dQw(tangent_temperature), &
                           dQi_dP=dQi(tangent_pressure), dQi_dT=dQi(tangent_temperature), &
                           dQv_dP=dQv(tangent_pressure), dQv_dT=dQv(tangent_temperature))
        end if

        ! A phase contributes once it is present, or once its content moves:
        ! the term's partial in that content is needed even at zero content.
        has_water = Qw > 0.0_real64 .or. any(dQw /= 0.0_real64)
        has_ice = Qi > 0.0_real64 .or. any(dQi /= 0.0_real64)
        has_vapor = Qv > 0.0_real64 .or. any(dQv /= 0.0_real64)

        ! Properties of an absent phase multiply a zero content and stay zero.
        solid_heat_capacity = 0.0_real64
        rho_w = 0.0_real64
        c_w = 0.0_real64
        rho_i = 0.0_real64
        c_i = 0.0_real64
        c_v = 0.0_real64
        Lf = 0.0_real64
        Lv = 0.0_real64
        drho_w(:) = 0.0_real64
        dc_w(:) = 0.0_real64
        drho_i(:) = 0.0_real64
        dc_i(:) = 0.0_real64
        dc_v(:) = 0.0_real64
        dLv(:) = 0.0_real64

        ! Solid phase
        if (porosity > 0.0_real64) then
            call self%physics%get_density_solid(material_id, rho_s)
            call self%physics%get_specific_heat_solid(material_id, c_s)
            solid_heat_capacity = rho_s * c_s * (1.0_real64 - porosity)
        end if

        ! Water phase; vapour is liquid-equivalent, so it carries the liquid density.
        if (has_water .or. has_vapor) then
            if (with_tangent) then
                call self%physics%calc_density_water(state, rho_w, drho_w)
            else
                call self%physics%calc_density_water(state, rho_w)
            end if
        end if
        if (has_water) then
            if (with_tangent) then
                call self%physics%calc_specific_heat_water(state, c_w, dc_w)
            else
                call self%physics%calc_specific_heat_water(state, c_w)
            end if
        end if

        ! Ice phase, with the latent heat of fusion. Additional segregation-sink
        ! latent heat is handled by an explicit source term. The fusion model's
        ! latent heat is a constant, so it carries no tangent.
        if (has_ice) then
            if (with_tangent) then
                call self%physics%calc_density_ice(state, rho_i, drho_i)
                call self%physics%calc_specific_heat_ice(state, c_i, dc_i)
            else
                call self%physics%calc_density_ice(state, rho_i)
                call self%physics%calc_specific_heat_ice(state, c_i)
            end if
            call self%physics%calc_latent_heat_fusion(material_id, state, Lf)
        end if

        ! Vapor phase, with the latent heat of vaporization.
        if (has_vapor) then
            if (with_tangent) then
                call self%physics%calc_specific_heat_vapor(state, c_v, dc_v)
                call self%physics%calc_latent_heat_vaporization(material_id, state, Lv, dLv)
            else
                call self%physics%calc_specific_heat_vapor(state, c_v)
                call self%physics%calc_latent_heat_vaporization(material_id, state, Lv)
            end if
        end if

        if (with_tangent) then
            call ENTHALPY_DENSITY%evaluate_tangent(solid_heat_capacity, Lf, temperature, dT, Qw, dQw, Qi, dQi, Qv, dQv, &
                                                   rho_w, drho_w, c_w, dc_w, rho_i, drho_i, c_i, dc_i, c_v, dc_v, &
                                                   Lv, dLv, U, tangent)
        else
            call ENTHALPY_DENSITY%evaluate(solid_heat_capacity, Lf, temperature, Qw, Qi, Qv, rho_w, c_w, rho_i, c_i, &
                                           c_v, Lv, U)
        end if

    end subroutine calc_enthalpy_density_thermal

    ! --------------------------------------------------------------------------
    ! Helper Wrappers
    ! --------------------------------------------------------------------------

    !> Wrapper to calculate water density
    pure module subroutine calc_density_water_thermal(self, state, rho_water)
        implicit none (type, external)
        !> Thermal governing equation object
        class(type_thermal), intent(in) :: self
        !> Thermodynamic state
        type(type_state), intent(in) :: state
        !> Water density
        !> Overwritten on exit
        real(real64), intent(inout) :: rho_water

        call self%physics%calc_density_water(state, rho_water)
    end subroutine calc_density_water_thermal

    !> Wrapper to calculate ice density
    pure module subroutine calc_density_ice_thermal(self, state, rho_ice)
        implicit none (type, external)
        !> Thermal governing equation object
        class(type_thermal), intent(in) :: self
        !> Thermodynamic state
        type(type_state), intent(in) :: state
        !> Ice density
        !> Overwritten on exit
        real(real64), intent(inout) :: rho_ice

        call self%physics%calc_density_ice(state, rho_ice)
    end subroutine calc_density_ice_thermal

    !> Wrapper to update water phases
    pure module subroutine update_water_phases_thermal(self, material_id, state)
        implicit none (type, external)
        !> Thermal governing equation object
        class(type_thermal), intent(in) :: self
        !> Material identifier
        integer(int32), intent(in) :: material_id
        !> Thermodynamic state
        !> Overwritten on exit
        type(type_state), intent(inout) :: state

        call self%physics%update_water_phases(material_id, state)
    end subroutine update_water_phases_thermal

    ! ==========================================================================
    ! Transient / Mass Terms (Refactored for NR & Picard)
    ! ==========================================================================

    ! ==========================================================================
    ! Flux Terms (Diffusion / Advection / Latent Source)
    ! ==========================================================================

    !> Calculate diffusion term matrix
    !>
    !> Mathematical definition:
    !> - Assembles thermal conductivity tensor based on spatial dimensions
    pure module subroutine compute_diffusion_term_thermal(self, material_id, state, D_TT, isotropic_tangent)
        implicit none (type, external)
        !> Thermal governing equation object
        class(type_thermal), intent(in) :: self
        !> Material identifier
        integer(int32), intent(in) :: material_id
        !> Thermodynamic state
        !> Overwritten on exit
        type(type_state), intent(inout) :: state
        !> Diffusion matrix components
        !> Overwritten on exit
        real(real64), intent(inout) :: D_TT(:, :)
        !> \((\partial\lambda_0/\partial p_w,\partial\lambda_0/\partial T)\) of the isotropic conductivity
        !> the tensor is built from; overwritten on exit when present
        real(real64), intent(inout), optional :: isotropic_tangent(2)

        type(type_state_thc) :: lambda
        real(real64) :: lambda_0
        real(real64) :: tensor(3, 3)

        call self%physics%calc_thermal_conductivity(material_id, state, lambda)
        ! Dispersion is driven by the flux, which no (p_w,T) tangent moves.
        if (present(isotropic_tangent)) then
            call self%physics%calc_thermal_conductivity(material_id, state, lambda_0, isotropic_tangent)
        end if

        D_TT(:, :) = 0.0_real64
        tensor = lambda%get_matrix()
        select case (self%computation_type)
        case (COMP_TYPES_XY_2D)
            D_TT(1:2, 1:2) = tensor([1, 2], [1, 2])
        case (COMP_TYPES_XZ_2D)
            D_TT(1:2, 1:2) = tensor([1, 3], [1, 3])
        case (COMP_TYPES_XYZ_3D)
            D_TT(1:3, 1:3) = tensor
        end select
    end subroutine compute_diffusion_term_thermal

    !> \((\partial\lambda_0/\partial p_w,\partial\lambda_0/\partial T)\) of the isotropic conductivity
    !> alone, for a caller that holds the tensor already.
    pure module subroutine compute_conductivity_tangent_thermal(self, material_id, state, isotropic_tangent)
        implicit none (type, external)
        class(type_thermal), intent(in) :: self
        integer(int32), intent(in) :: material_id
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: isotropic_tangent(2)

        real(real64) :: lambda_0

        call self%physics%calc_thermal_conductivity(material_id, state, lambda_0, isotropic_tangent)
    end subroutine compute_conductivity_tangent_thermal

    pure module subroutine calc_specific_heat_water_thermal(self, state, c_w)
        implicit none (type, external)
        class(type_thermal), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: c_w
        call self%physics%calc_specific_heat_water(state, c_w)
    end subroutine calc_specific_heat_water_thermal

end submodule thermal_coefficients
