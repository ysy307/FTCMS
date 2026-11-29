module materials_base
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use :: iapws, only:type_iapws97, type_iapws06
    use :: module_core, only:type_state, type_config_constitutive
    use :: constitutive_constants, only:TtoK => celsius_to_kelvin, P_atm => standard_atmospheric_pressure
    use :: physics_constitutive_base, only:abst_constitutive
    implicit none (type, external)
    private

    public :: abst_material

    type, extends(abst_constitutive), abstract :: abst_material
        private
        integer(int32) :: material_id = -1
        real(real64) :: material1 = 0.0_real64 !! like a soil or a rock, a concrete
        real(real64) :: material2 = 0.0_real64 !! like a water
        real(real64) :: material3 = 0.0_real64 !! like a ice
        real(real64) :: material4 = 0.0_real64 !! like a gas
    contains
        ! ---- Lifecycle ----
        ! initialize, destroy, reset, etc.
        procedure, pass(self), public :: initialize => initialize_abst_material
        !> The part every material initializes, for an extension's own `initialize`.
        procedure, pass(self), public, non_overridable :: initialize_material => initialize_abst_material

        ! ---- Mutator ----
        ! set_XXX, increment_XXX, update_XXX, etc.

        ! ---- Algorithm / Operation ----
        ! compute_XXX, check_XXX, solve_XXX, etc.
        procedure, pass(self), public :: calc_water_density => calc_water_density_abst_material
        procedure, pass(self), public :: calc_ice_density => calc_ice_density_abst_material
        procedure, pass(self), public :: calc_vapor_density => calc_vapor_density_abst_material
        procedure, pass(self), public :: calc_water_cp => calc_water_cp_abst_material
        procedure, pass(self), public :: calc_ice_cp => calc_ice_cp_abst_material
        procedure, pass(self), public :: calc_vapor_cp => calc_vapor_cp_abst_material

        ! ---- Inquiry ----
        ! is_XXX, has_XXX, should_XXX, etc.

        ! ---- Getter ----
        ! get_XXX, etc.
        procedure, pass(self), public :: get_phi => get_material_phi
        procedure, pass(self), public :: get_solid => get_solid_abst_material
        procedure, pass(self), public, non_overridable :: get_constant => get_constant_abst_material

        ! ---- Meta / Utility ----
        ! display, to_string, etc.

        ! ---- Operator ----
    end type abst_material

contains

    subroutine initialize_abst_material(self, material_id, constitutive_info, water, ice)
        implicit none (type, external)
        class(abst_material), intent(inout) :: self
        integer(int32), intent(in) :: material_id
        type(type_config_constitutive), intent(in) :: constitutive_info
        type(type_iapws97), intent(in), target :: water
        type(type_iapws06), intent(in), target :: ice

        self%material_id = material_id

        call constitutive_info%get_values(solid=self%material1, water=self%material2, ice=self%material3, &
                                          vapor=self%material4)

        call self%set_iapws(water, ice)

        call self%mark_initialized()
    end subroutine initialize_abst_material

    subroutine get_material_phi(self, state, phi1, phi2, phi3, phi4)
        implicit none (type, external)
        class(abst_material), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: phi1
        real(real64), intent(inout) :: phi2
        real(real64), intent(inout), optional :: phi3
        real(real64), intent(inout), optional :: phi4

        real(real64) :: porosity, water_content, ice_content

        call state%get(porosity=porosity)
        call state%get(water_content=water_content)
        call state%get(ice_content=ice_content)

        phi1 = 1.0_real64 - porosity
        phi2 = water_content
        if (present(phi3)) phi3 = ice_content
        if (present(phi4)) phi4 = 1.0_real64 - phi1 - phi2 - phi3

    end subroutine get_material_phi

    subroutine get_solid_abst_material(self, solid)
        implicit none (type, external)
        class(abst_material), intent(in) :: self
        real(real64), intent(inout) :: solid

        solid = self%material1

    end subroutine get_solid_abst_material

    subroutine calc_water_density_abst_material(self, state, density)
        implicit none (type, external)
        class(abst_material), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: density

        if (self%has_iapws()) then
            call self%calc_rho_water(state, density)
        else
            density = self%material2
        end if

    end subroutine calc_water_density_abst_material

    subroutine calc_ice_density_abst_material(self, state, density)
        implicit none (type, external)
        class(abst_material), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: density

        if (self%has_ice_iapws()) then
            call self%calc_rho_ice(state, density)
        else
            density = self%material3
        end if

    end subroutine calc_ice_density_abst_material

    subroutine calc_vapor_density_abst_material(self, state, density)
        implicit none (type, external)
        class(abst_material), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: density

        if (self%has_iapws()) then
            call self%calc_rho_vapor(state, density)
        else
            density = self%material4
        end if

    end subroutine calc_vapor_density_abst_material

    subroutine calc_water_cp_abst_material(self, state, cp)
        implicit none (type, external)
        class(abst_material), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: cp

        if (self%has_iapws()) then
            call self%calc_cp_water(state, cp)
        else
            cp = self%material2
        end if

    end subroutine calc_water_cp_abst_material

    subroutine calc_ice_cp_abst_material(self, state, cp)
        implicit none (type, external)
        class(abst_material), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: cp

        if (self%has_ice_iapws()) then
            call self%calc_cp_ice(state, cp)
        else
            cp = self%material3
        end if

    end subroutine calc_ice_cp_abst_material

    subroutine calc_vapor_cp_abst_material(self, state, cp)
        implicit none (type, external)
        class(abst_material), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: cp

        if (self%has_iapws()) then
            call self%calc_cp_vapor(state, cp)
        else
            cp = self%material4
        end if

    end subroutine calc_vapor_cp_abst_material

    !> The constant of phase `phase`: 1 the solid, 2 the liquid, 3 the ice, 4 the gas.
    pure function get_constant_abst_material(self, phase) result(value)
        implicit none (type, external)
        class(abst_material), intent(in) :: self
        integer(int32), intent(in) :: phase
        real(real64) :: value

        select case (phase)
        case (1)
            value = self%material1
        case (2)
            value = self%material2
        case (3)
            value = self%material3
        case default
            value = self%material4
        end select
    end function get_constant_abst_material

end module materials_base
