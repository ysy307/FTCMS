module types_config_physics_base
    use, intrinsic :: iso_fortran_env, only: int32
    use :: core_constants, only:ERROR_CODES
    use :: core_types_config_base, only:abst_config
    implicit none (type, external)
    private

    public :: abst_config_physics_model
    public :: abst_config_physics_material

    type, abstract, extends(abst_config) :: abst_config_physics_model
        private
        integer(int32) :: material_id = 0
    contains
        procedure, public, pass(self) :: copy => copy_config_physics_model
        procedure, public, pass(self) :: reset => reset_config_physics_model
        !> The part every model carries, for an extension's own `copy` and `reset`.
        procedure, public, pass(self), non_overridable :: copy_base => copy_config_physics_model
        procedure, public, pass(self), non_overridable :: reset_base => reset_config_physics_model
        procedure, public, pass(self) :: set_base_values => set_base_values_abst_config_physics_model
        procedure, public, pass(self) :: get_base_values => get_base_values_abst_config_physics_model
    end type abst_config_physics_model

    type, abstract, extends(abst_config) :: abst_config_physics_material
        private
        integer(int32) :: material_id = 0
        integer(int32) :: num_phases = 0
    contains
        procedure, public, pass(self) :: copy => copy_config_physics_material
        procedure, public, pass(self) :: reset => reset_config_physics_material
        !> The part every material carries, for an extension's own `copy` and `reset`.
        procedure, public, pass(self), non_overridable :: copy_base => copy_config_physics_material
        procedure, public, pass(self), non_overridable :: reset_base => reset_config_physics_material
        procedure, public, pass(self) :: set_base_values => set_base_values_abst_config_physics_material
        procedure, public, pass(self) :: get_base_values => get_base_values_abst_config_physics_material
    end type abst_config_physics_material

contains

    subroutine copy_config_physics_model(self, source)
        implicit none (type, external)
        class(abst_config_physics_model), intent(inout) :: self
        class(abst_config), intent(in) :: source

        select type (source)
        class is (abst_config_physics_model)
            call self%set(self%material_id, source%material_id)
        end select
    end subroutine copy_config_physics_model

    subroutine reset_config_physics_model(self)
        implicit none (type, external)
        class(abst_config_physics_model), intent(inout) :: self
        self%material_id = 0
    end subroutine reset_config_physics_model

    subroutine copy_config_physics_material(self, source)
        implicit none (type, external)
        class(abst_config_physics_material), intent(inout) :: self
        class(abst_config), intent(in) :: source

        select type (source)
        class is (abst_config_physics_material)
            call self%set(self%material_id, source%material_id)
            call self%set(self%num_phases, source%num_phases)
        end select
    end subroutine copy_config_physics_material

    subroutine reset_config_physics_material(self)
        implicit none (type, external)
        class(abst_config_physics_material), intent(inout) :: self
        self%material_id = 0
        self%num_phases = 0
    end subroutine reset_config_physics_material
    !> Set any of the components given.
    subroutine set_base_values_abst_config_physics_model(self, material_id)
        implicit none (type, external)
        class(abst_config_physics_model), intent(inout) :: self
        integer(int32), intent(in), optional :: material_id

        if (present(material_id)) self%material_id = material_id
    end subroutine set_base_values_abst_config_physics_model

    !> Copy out any of the components asked for.
    subroutine get_base_values_abst_config_physics_model(self, material_id)
        implicit none (type, external)
        class(abst_config_physics_model), intent(in) :: self
        integer(int32), intent(inout), optional :: material_id

        if (present(material_id)) material_id = self%material_id
    end subroutine get_base_values_abst_config_physics_model

    !> Set any of the components given.
    subroutine set_base_values_abst_config_physics_material(self, material_id, num_phases)
        implicit none (type, external)
        class(abst_config_physics_material), intent(inout) :: self
        integer(int32), intent(in), optional :: material_id
        integer(int32), intent(in), optional :: num_phases

        if (present(material_id)) self%material_id = material_id
        if (present(num_phases)) self%num_phases = num_phases
    end subroutine set_base_values_abst_config_physics_material

    !> Copy out any of the components asked for.
    subroutine get_base_values_abst_config_physics_material(self, material_id, num_phases)
        implicit none (type, external)
        class(abst_config_physics_material), intent(in) :: self
        integer(int32), intent(inout), optional :: material_id
        integer(int32), intent(inout), optional :: num_phases

        if (present(material_id)) material_id = self%material_id
        if (present(num_phases)) num_phases = self%num_phases
    end subroutine get_base_values_abst_config_physics_material

end module types_config_physics_base
