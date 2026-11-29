module types_config_physics_gcc
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use :: core_constants, only: ERROR_CODES
    use :: core_types_config_base, only:abst_config
    use :: types_config_physics_base, only:abst_config_physics_model
    implicit none (type, external)
    private

    public :: type_config_gcc

    type, extends(abst_config_physics_model) :: type_config_gcc
        private
        !> GCC model identification
        integer(int32) :: gcc_model = -1
        !> Segregation potential SP0 [m/(s*K)], 0 = disabled
        real(real64) :: segregation_potential = 0.0_real64
        !> Lower bound of freezing fringe [deg C]
        real(real64) :: T_fringe_low = -1.0_real64
        !> Upper bound of freezing fringe [deg C]
        real(real64) :: T_fringe_high = 0.0_real64
    contains
        procedure, public, pass(self) :: copy => copy_config_gcc
        procedure, public, pass(self) :: reset => reset_config_gcc
        procedure, public, pass(self) :: set_values => set_values_config_gcc
        procedure, public, pass(self) :: get_values => get_values_config_gcc
    end type type_config_gcc

contains

    subroutine copy_config_gcc(self, source)
        implicit none (type, external)
        class(type_config_gcc), intent(inout) :: self
        class(abst_config), intent(in) :: source

        call self%copy_base(source)
        select type (source)
        type is (type_config_gcc)
            call self%set(self%gcc_model, source%gcc_model)
            self%segregation_potential = source%segregation_potential
            self%T_fringe_low = source%T_fringe_low
            self%T_fringe_high = source%T_fringe_high
        end select
    end subroutine copy_config_gcc

    subroutine reset_config_gcc(self)
        implicit none (type, external)
        class(type_config_gcc), intent(inout) :: self

        call self%reset_base()
        self%gcc_model = -1
        self%segregation_potential = 0.0_real64
        self%T_fringe_low = -1.0_real64
        self%T_fringe_high = 0.0_real64
    end subroutine reset_config_gcc

    !> Set any of the components given.
    subroutine set_values_config_gcc(self, gcc_model, segregation_potential, T_fringe_low, T_fringe_high)
        implicit none (type, external)
        class(type_config_gcc), intent(inout) :: self
        integer(int32), intent(in), optional :: gcc_model
        real(real64), intent(in), optional :: segregation_potential
        real(real64), intent(in), optional :: T_fringe_low
        real(real64), intent(in), optional :: T_fringe_high

        if (present(gcc_model)) self%gcc_model = gcc_model
        if (present(segregation_potential)) self%segregation_potential = segregation_potential
        if (present(T_fringe_low)) self%T_fringe_low = T_fringe_low
        if (present(T_fringe_high)) self%T_fringe_high = T_fringe_high
    end subroutine set_values_config_gcc

    !> Copy out any of the components asked for.
    subroutine get_values_config_gcc(self, gcc_model, segregation_potential, T_fringe_low, T_fringe_high)
        implicit none (type, external)
        class(type_config_gcc), intent(in) :: self
        integer(int32), intent(inout), optional :: gcc_model
        real(real64), intent(inout), optional :: segregation_potential
        real(real64), intent(inout), optional :: T_fringe_low
        real(real64), intent(inout), optional :: T_fringe_high

        if (present(gcc_model)) gcc_model = self%gcc_model
        if (present(segregation_potential)) segregation_potential = self%segregation_potential
        if (present(T_fringe_low)) T_fringe_low = self%T_fringe_low
        if (present(T_fringe_high)) T_fringe_high = self%T_fringe_high
    end subroutine get_values_config_gcc

end module types_config_physics_gcc
