module types_config_conditions_initial
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use :: core_types_config_base, only:abst_config
    use :: core_allocate, only: allocate_array
    implicit none (type, external)
    private

    public :: type_config_ic

    type, extends(abst_config) :: type_config_ic
        private
        logical :: active = .false.
        !> Physics type (e.g. heat transfer, moisture transfer)
        integer(int32) :: physics_type = -1
        !> Initial condition type
        integer(int32) :: ic_kind = -1
        !> Initial condition value (for uniform type)
        real(real64) :: value
        !> Per-node values read from VTU (for file type)
        real(real64), allocatable :: values(:)
    contains

        procedure, public, pass(self) :: reset => reset_config_ic

        procedure, public, pass(self) :: set_values => set_values_config_ic
        procedure, public, pass(self) :: get_values => get_values_config_ic
    end type type_config_ic

contains

    subroutine reset_config_ic(self)
        implicit none (type, external)
        class(type_config_ic), intent(inout) :: self

        self%active = .false.
        self%physics_type = -1
        self%ic_kind = -1
        self%value = 0.0_real64
        if (allocated(self%values)) deallocate (self%values)

    end subroutine reset_config_ic

    !> Set any of the components given.
    subroutine set_values_config_ic(self, active, physics_type, ic_kind, value, values)
        implicit none (type, external)
        class(type_config_ic), intent(inout) :: self
        logical, intent(in), optional :: active
        integer(int32), intent(in), optional :: physics_type
        integer(int32), intent(in), optional :: ic_kind
        real(real64), intent(in), optional :: value
        real(real64), intent(in), optional :: values(:)

        if (present(active)) self%active = active
        if (present(physics_type)) self%physics_type = physics_type
        if (present(ic_kind)) self%ic_kind = ic_kind
        if (present(value)) self%value = value
        if (present(values)) call allocate_array(self%values, values)
    end subroutine set_values_config_ic

    !> Copy out any of the components asked for.
    subroutine get_values_config_ic(self, active, physics_type, ic_kind, value, values)
        implicit none (type, external)
        class(type_config_ic), intent(in) :: self
        logical, intent(inout), optional :: active
        integer(int32), intent(inout), optional :: physics_type
        integer(int32), intent(inout), optional :: ic_kind
        real(real64), intent(inout), optional :: value
        real(real64), allocatable, intent(inout), optional :: values(:)

        if (present(active)) active = self%active
        if (present(physics_type)) physics_type = self%physics_type
        if (present(ic_kind)) ic_kind = self%ic_kind
        if (present(value)) value = self%value
        if (present(values)) then
            if (allocated(self%values)) call allocate_array(values, self%values)
        end if
    end subroutine get_values_config_ic

end module types_config_conditions_initial
