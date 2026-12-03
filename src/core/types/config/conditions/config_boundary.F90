module types_config_conditions_boundary
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use :: stdlib_optval, only: optval
    use :: core_types_config_base, only:abst_config
    use :: core_allocate, only: allocate_array
    implicit none (type, external)
    private

    public :: type_config_bc

    type, extends(abst_config) :: type_config_bc
        private
        !> Target boundary ID
        integer(int32) :: boundary_id = -1
        !> Physics type (e.g. heat transfer, moisture transfer)
        integer(int32) :: physics_type = -1
        !> Boundary condition type (e.g. Dirichlet, Neumann)
        integer(int32) :: bc_kind = -1
        integer(int32) :: bc_data_kind = -1

        real(real64), allocatable :: time_points(:)
        real(real64), allocatable :: values(:, :) ! (component, time)

        integer(int32) :: num_variables = 0
    contains

        procedure, public, pass(self) :: reset => reset_config_bc

        procedure, public, pass(self) :: set_values => set_values_config_bc
        procedure, public, pass(self) :: get_values => get_values_config_bc
        procedure, public, pass(self) :: get_series => get_series_config_bc
    end type type_config_bc

contains

    subroutine reset_config_bc(self)
        implicit none (type, external)
        class(type_config_bc), intent(inout) :: self

        self%boundary_id = -1
        self%physics_type = -1
        self%bc_kind = -1
        self%bc_data_kind = -1
        if (allocated(self%time_points)) deallocate (self%time_points)
        if (allocated(self%values)) deallocate (self%values)
        self%num_variables = 0
    end subroutine reset_config_bc

    !> Set any of the components given.
    subroutine set_values_config_bc(self, boundary_id, physics_type, bc_kind, bc_data_kind, time_points, values, &
                                    num_variables)
        implicit none (type, external)
        class(type_config_bc), intent(inout) :: self
        integer(int32), intent(in), optional :: boundary_id
        integer(int32), intent(in), optional :: physics_type
        integer(int32), intent(in), optional :: bc_kind
        integer(int32), intent(in), optional :: bc_data_kind
        real(real64), intent(in), optional :: time_points(:)
        real(real64), intent(in), optional :: values(:, :)
        integer(int32), intent(in), optional :: num_variables

        self%boundary_id = optval(boundary_id, self%boundary_id)
        self%physics_type = optval(physics_type, self%physics_type)
        self%bc_kind = optval(bc_kind, self%bc_kind)
        self%bc_data_kind = optval(bc_data_kind, self%bc_data_kind)
        if (present(time_points)) call allocate_array(self%time_points, time_points)
        if (present(values)) call allocate_array(self%values, values)
        self%num_variables = optval(num_variables, self%num_variables)
    end subroutine set_values_config_bc

    !> Copy out any of the scalars asked for.
    subroutine get_values_config_bc(self, boundary_id, physics_type, bc_kind, bc_data_kind, num_variables)
        implicit none (type, external)
        class(type_config_bc), intent(in) :: self
        integer(int32), intent(inout), optional :: boundary_id
        integer(int32), intent(inout), optional :: physics_type
        integer(int32), intent(inout), optional :: bc_kind
        integer(int32), intent(inout), optional :: bc_data_kind
        integer(int32), intent(inout), optional :: num_variables

        if (present(boundary_id)) boundary_id = self%boundary_id
        if (present(physics_type)) physics_type = self%physics_type
        if (present(bc_kind)) bc_kind = self%bc_kind
        if (present(bc_data_kind)) bc_data_kind = self%bc_data_kind
        if (present(num_variables)) num_variables = self%num_variables
    end subroutine get_values_config_bc

    !> Copy out the times and the (variable, time) values, where they are set.
    subroutine get_series_config_bc(self, time_points, values)
        implicit none (type, external)
        class(type_config_bc), intent(in) :: self
        real(real64), allocatable, intent(inout), optional :: time_points(:)
        real(real64), allocatable, intent(inout), optional :: values(:, :)

        if (present(time_points)) then
            if (allocated(self%time_points)) call allocate_array(time_points, self%time_points)
        end if
        if (present(values)) then
            if (allocated(self%values)) call allocate_array(values, self%values)
        end if
    end subroutine get_series_config_bc

end module types_config_conditions_boundary
