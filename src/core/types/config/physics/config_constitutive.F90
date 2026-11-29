module types_config_physics_constitutive
    use, intrinsic :: iso_fortran_env, only: real64
    use :: core_types_config_base, only:abst_config
    use :: core_deallocate, only: deallocate_array
    use :: types_config_physics_base, only:abst_config_physics_material
    implicit none (type, external)
    private

    public :: type_config_constitutive

    type, extends(abst_config_physics_material) :: type_config_constitutive
        private
        real(real64) :: solid = 0.0_real64
        real(real64) :: water = 0.0_real64
        real(real64) :: ice = 0.0_real64
        real(real64) :: vapor = 0.0_real64
        real(real64), allocatable :: dispersivity(:)
        real(real64), allocatable :: params(:)
    contains
        procedure, pass(self), public :: copy => copy_config_constitutive
        procedure, pass(self), public :: reset => reset_config_constitutive
        procedure, public, pass(self) :: set_values => set_values_config_constitutive
        procedure, public, pass(self) :: get_values => get_values_config_constitutive
    end type type_config_constitutive

contains
    subroutine copy_config_constitutive(self, source)
        implicit none (type, external)
        class(type_config_constitutive), intent(inout) :: self
        class(abst_config), intent(in) :: source

        call self%copy_base(source)
        select type (source)
        type is (type_config_constitutive)
            call self%set(self%solid, source%solid)
            call self%set(self%water, source%water)
            call self%set(self%ice, source%ice)
            call self%set(self%vapor, source%vapor)
            call self%set(self%dispersivity, source%dispersivity)
            call self%set(self%params, source%params)
        end select
    end subroutine copy_config_constitutive

    subroutine reset_config_constitutive(self)
        implicit none (type, external)
        class(type_config_constitutive), intent(inout) :: self

        call self%reset_base()

        self%solid = 0.0_real64
        self%water = 0.0_real64
        self%ice = 0.0_real64
        self%vapor = 0.0_real64

        call deallocate_array(self%dispersivity)
        call deallocate_array(self%params)

    end subroutine reset_config_constitutive

    !> Set any of the components given.
    subroutine set_values_config_constitutive(self, solid, water, ice, vapor, dispersivity, params)
        implicit none (type, external)
        class(type_config_constitutive), intent(inout) :: self
        real(real64), intent(in), optional :: solid
        real(real64), intent(in), optional :: water
        real(real64), intent(in), optional :: ice
        real(real64), intent(in), optional :: vapor
        real(real64), intent(in), optional :: dispersivity(:)
        real(real64), intent(in), optional :: params(:)

        if (present(solid)) self%solid = solid
        if (present(water)) self%water = water
        if (present(ice)) self%ice = ice
        if (present(vapor)) self%vapor = vapor
        if (present(dispersivity)) self%dispersivity = dispersivity
        if (present(params)) self%params = params
    end subroutine set_values_config_constitutive

    !> Copy out any of the components asked for.
    subroutine get_values_config_constitutive(self, solid, water, ice, vapor, dispersivity, params)
        implicit none (type, external)
        class(type_config_constitutive), intent(in) :: self
        real(real64), intent(inout), optional :: solid
        real(real64), intent(inout), optional :: water
        real(real64), intent(inout), optional :: ice
        real(real64), intent(inout), optional :: vapor
        real(real64), allocatable, intent(inout), optional :: dispersivity(:)
        real(real64), allocatable, intent(inout), optional :: params(:)

        if (present(solid)) solid = self%solid
        if (present(water)) water = self%water
        if (present(ice)) ice = self%ice
        if (present(vapor)) vapor = self%vapor
        if (present(dispersivity)) then
            if (allocated(self%dispersivity)) dispersivity = self%dispersivity
        end if
        if (present(params)) then
            if (allocated(self%params)) params = self%params
        end if
    end subroutine get_values_config_constitutive

end module types_config_physics_constitutive
