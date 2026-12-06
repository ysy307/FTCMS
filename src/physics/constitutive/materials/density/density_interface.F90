module materials_density
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use :: iapws, only:type_iapws97, type_iapws06
    use :: module_core, only:type_state, type_config_constitutive
    use :: constitutive_constants, only:TtoK => celsius_to_kelvin
    use :: materials_base, only:abst_material
    implicit none (type, external)
    private

    public :: holder_dens
    public :: abst_den
    public :: type_den_1phase
    public :: type_den_2phase
    public :: type_den_3phase
    public :: type_den_4phase

    type :: holder_dens
        private
        class(abst_den), allocatable :: p
    contains
        procedure, public, pass(self) :: initialize => initialize_holder_dens
        procedure, public, pass(self) :: calc => calc_holder_dens
        procedure, public, pass(self) :: get_solid => get_solid_holder_dens
        procedure, public, pass(self) :: calc_drho_water_dt => calc_drho_water_dt_holder_dens
        procedure, public, pass(self) :: calc_drho_water_dp => calc_drho_water_dp_holder_dens
        procedure, public, pass(self) :: calc_drho_ice_dt => calc_drho_ice_dt_holder_dens
        procedure, public, pass(self) :: calc_drho_ice_dp => calc_drho_ice_dp_holder_dens
        procedure, public, pass(self) :: calc_drho_vapor_dt => calc_drho_vapor_dt_holder_dens
        procedure, public, pass(self) :: calc_drho_vapor_dp => calc_drho_vapor_dp_holder_dens
    end type holder_dens

    interface
        module subroutine initialize_holder_dens(self, material_id, constitutive_info, water, ice)
            implicit none (type, external)
            class(holder_dens), intent(inout) :: self
            integer(int32), intent(in) :: material_id
            type(type_config_constitutive), intent(in) :: constitutive_info
            type(type_iapws97), intent(in), target :: water
            type(type_iapws06), intent(in), target :: ice

        end subroutine initialize_holder_dens
    end interface

    type, extends(abst_material), abstract :: abst_den
    contains
        procedure(abst_calc_den_gp), pass(self), public, deferred :: calc
    end type abst_den

    abstract interface
        pure subroutine abst_calc_den_gp(self, state, density)
            import :: abst_den, type_state, type_iapws97, type_iapws06, real64
            implicit none (type, external)
            class(abst_den), intent(in) :: self
            type(type_state), intent(in) :: state
            real(real64), intent(inout) :: density
        end subroutine abst_calc_den_gp
    end interface

    type, extends(abst_den) :: type_den_1phase
    contains
        procedure, public, pass(self) :: calc => calc_den_gp_1phase
    end type type_den_1phase

    interface
        pure module subroutine calc_den_gp_1phase(self, state, density)
            implicit none (type, external)
            class(type_den_1phase), intent(in) :: self
            type(type_state), intent(in) :: state
            real(real64), intent(inout) :: density
        end subroutine calc_den_gp_1phase
    end interface

    type, extends(abst_den) :: type_den_2phase
    contains
        procedure, public, pass(self) :: calc => calc_den_gp_2phase
    end type type_den_2phase

    interface
        pure module subroutine calc_den_gp_2phase(self, state, density)
            implicit none (type, external)
            class(type_den_2phase), intent(in) :: self
            type(type_state), intent(in) :: state
            real(real64), intent(inout) :: density
        end subroutine calc_den_gp_2phase
    end interface

    type, extends(abst_den) :: type_den_3phase
    contains
        procedure, public, pass(self) :: calc => calc_den_gp_3phase
    end type type_den_3phase

    interface
        pure module subroutine calc_den_gp_3phase(self, state, density)
            implicit none (type, external)
            class(type_den_3phase), intent(in) :: self
            type(type_state), intent(in) :: state
            real(real64), intent(inout) :: density
        end subroutine calc_den_gp_3phase
    end interface

    type, extends(abst_den) :: type_den_4phase
    contains
        procedure, public, pass(self) :: calc => calc_den_gp_4phase
    end type type_den_4phase

    interface
        pure module subroutine calc_den_gp_4phase(self, state, density)
            implicit none (type, external)
            class(type_den_4phase), intent(in) :: self
            type(type_state), intent(in) :: state
            real(real64), intent(inout) :: density
        end subroutine calc_den_gp_4phase
    end interface

    ! ------------------------------------------------------------------------------
    ! Function interfaces for density calculation
    ! ------------------------------------------------------------------------------
    interface
        pure module subroutine calc_den_2(density_soil, phi_soil, &
                                     density_water, phi_water, density)
            implicit none (type, external)
            real(real64), intent(in) :: density_soil
            real(real64), intent(in) :: phi_soil
            real(real64), intent(in) :: density_water
            real(real64), intent(in) :: phi_water
            real(real64), intent(inout) :: density

        end subroutine calc_den_2

        pure module subroutine calc_den_3(density_soil, phi_soil, &
                                     density_water, phi_water, &
                                     density_ice, phi_ice, density)
            implicit none (type, external)
            real(real64), intent(in) :: density_soil
            real(real64), intent(in) :: phi_soil
            real(real64), intent(in) :: density_water
            real(real64), intent(in) :: phi_water
            real(real64), intent(in) :: density_ice
            real(real64), intent(in) :: phi_ice
            real(real64), intent(inout) :: density

        end subroutine calc_den_3

        pure module subroutine calc_den_4(density_soil, phi_soil, &
                                     density_water, phi_water, &
                                     density_ice, phi_ice, &
                                     density_vapor, phi_vapor, density)
            implicit none (type, external)
            real(real64), intent(in) :: density_soil
            real(real64), intent(in) :: phi_soil
            real(real64), intent(in) :: density_water
            real(real64), intent(in) :: phi_water
            real(real64), intent(in) :: density_ice
            real(real64), intent(in) :: phi_ice
            real(real64), intent(in) :: density_vapor
            real(real64), intent(in) :: phi_vapor
            real(real64), intent(inout) :: density

        end subroutine calc_den_4
    end interface

contains

    !> `calc` of the model this holder holds.
    pure subroutine calc_holder_dens(self, state, density)
        implicit none (type, external)
        class(holder_dens), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: density

        call self%p%calc(state, density)
    end subroutine calc_holder_dens

    !> `get_solid` of the model this holder holds.
    pure subroutine get_solid_holder_dens(self, solid)
        implicit none (type, external)
        class(holder_dens), intent(in) :: self
        real(real64), intent(inout) :: solid

        call self%p%get_solid(solid)
    end subroutine get_solid_holder_dens

    !> `calc_drho_water_dt` of the model this holder holds.
    pure subroutine calc_drho_water_dt_holder_dens(self, state, deriv_density)
        implicit none (type, external)
        class(holder_dens), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: deriv_density

        call self%p%calc_drho_water_dt(state, deriv_density)
    end subroutine calc_drho_water_dt_holder_dens

    !> `calc_drho_water_dp` of the model this holder holds.
    pure subroutine calc_drho_water_dp_holder_dens(self, state, deriv_density)
        implicit none (type, external)
        class(holder_dens), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: deriv_density

        call self%p%calc_drho_water_dp(state, deriv_density)
    end subroutine calc_drho_water_dp_holder_dens

    !> `calc_drho_ice_dt` of the model this holder holds.
    pure subroutine calc_drho_ice_dt_holder_dens(self, state, deriv_density)
        implicit none (type, external)
        class(holder_dens), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: deriv_density

        call self%p%calc_drho_ice_dt(state, deriv_density)
    end subroutine calc_drho_ice_dt_holder_dens

    !> `calc_drho_ice_dp` of the model this holder holds.
    pure subroutine calc_drho_ice_dp_holder_dens(self, state, deriv_density)
        implicit none (type, external)
        class(holder_dens), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: deriv_density

        call self%p%calc_drho_ice_dp(state, deriv_density)
    end subroutine calc_drho_ice_dp_holder_dens

    !> `calc_drho_vapor_dt` of the model this holder holds.
    subroutine calc_drho_vapor_dt_holder_dens(self, state, deriv_density)
        implicit none (type, external)
        class(holder_dens), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: deriv_density

        call self%p%calc_drho_vapor_dt(state, deriv_density)
    end subroutine calc_drho_vapor_dt_holder_dens

    !> `calc_drho_vapor_dp` of the model this holder holds.
    subroutine calc_drho_vapor_dp_holder_dens(self, state, deriv_density)
        implicit none (type, external)
        class(holder_dens), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: deriv_density

        call self%p%calc_drho_vapor_dp(state, deriv_density)
    end subroutine calc_drho_vapor_dp_holder_dens

end module materials_density
