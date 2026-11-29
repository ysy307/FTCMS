module types_config_conditions_boundary
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use :: core_types_config_base, only:abst_config
    use :: core_types_utils_datetime, only:type_datetime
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

        type(type_datetime), allocatable :: datetime_points(:)
        real(real64), allocatable :: time_points(:)
        real(real64), allocatable :: values(:, :) ! (component, time)

        integer(int32) :: num_time_points = 0
        integer(int32) :: num_variables = 0
    contains

        procedure, public, pass(self) :: copy => copy_config_bc
        procedure, public, pass(self) :: reset => reset_config_bc

        procedure, public, pass(self) :: set_values => set_values_config_bc
        procedure, public, pass(self) :: get_values => get_values_config_bc
    end type type_config_bc

contains

    subroutine copy_config_bc(self, source)
        implicit none (type, external)
        class(type_config_bc), intent(inout) :: self
        class(abst_config), intent(in) :: source

        select type (source)
        type is (type_config_bc)

            call self%set(self%boundary_id, source%boundary_id)
            call self%set(self%physics_type, source%physics_type)
            call self%set(self%bc_kind, source%bc_kind)
            call self%set(self%bc_data_kind, source%bc_data_kind)

            call self%set(self%num_time_points, source%num_time_points)
            call self%set(self%num_variables, source%num_variables)
            
            call self%set(self%datetime_points, source%datetime_points)
            call self%set(self%time_points, source%time_points)
            call self%set(self%values, source%values)
        class default
            call self%reset()
        end select
    end subroutine copy_config_bc

    subroutine reset_config_bc(self)
        implicit none (type, external)
        class(type_config_bc), intent(inout) :: self

        self%boundary_id = -1
        self%physics_type = -1
        self%bc_kind = -1
        self%bc_data_kind = -1
        
        if (allocated(self%datetime_points)) deallocate (self%datetime_points)
        if (allocated(self%time_points)) deallocate (self%time_points)
        if (allocated(self%values)) deallocate (self%values)

        self%num_time_points = 0
        self%num_variables = 0
    end subroutine reset_config_bc

    !> Set any of the components given.
    subroutine set_values_config_bc(self, boundary_id, physics_type, bc_kind, bc_data_kind, datetime_points, &
            time_points, values, num_time_points, num_variables)
        implicit none (type, external)
        class(type_config_bc), intent(inout) :: self
        integer(int32), intent(in), optional :: boundary_id
        integer(int32), intent(in), optional :: physics_type
        integer(int32), intent(in), optional :: bc_kind
        integer(int32), intent(in), optional :: bc_data_kind
        type(type_datetime), intent(in), optional :: datetime_points(:)
        real(real64), intent(in), optional :: time_points(:)
        real(real64), intent(in), optional :: values(:, :)
        integer(int32), intent(in), optional :: num_time_points
        integer(int32), intent(in), optional :: num_variables

        if (present(boundary_id)) self%boundary_id = boundary_id
        if (present(physics_type)) self%physics_type = physics_type
        if (present(bc_kind)) self%bc_kind = bc_kind
        if (present(bc_data_kind)) self%bc_data_kind = bc_data_kind
        if (present(datetime_points)) self%datetime_points = datetime_points
        if (present(time_points)) self%time_points = time_points
        if (present(values)) self%values = values
        if (present(num_time_points)) self%num_time_points = num_time_points
        if (present(num_variables)) self%num_variables = num_variables
    end subroutine set_values_config_bc

    !> Copy out any of the components asked for.
    subroutine get_values_config_bc(self, boundary_id, physics_type, bc_kind, bc_data_kind, datetime_points, &
            time_points, values, num_time_points, num_variables)
        implicit none (type, external)
        class(type_config_bc), intent(in) :: self
        integer(int32), intent(inout), optional :: boundary_id
        integer(int32), intent(inout), optional :: physics_type
        integer(int32), intent(inout), optional :: bc_kind
        integer(int32), intent(inout), optional :: bc_data_kind
        type(type_datetime), allocatable, intent(inout), optional :: datetime_points(:)
        real(real64), allocatable, intent(inout), optional :: time_points(:)
        real(real64), allocatable, intent(inout), optional :: values(:, :)
        integer(int32), intent(inout), optional :: num_time_points
        integer(int32), intent(inout), optional :: num_variables

        if (present(boundary_id)) boundary_id = self%boundary_id
        if (present(physics_type)) physics_type = self%physics_type
        if (present(bc_kind)) bc_kind = self%bc_kind
        if (present(bc_data_kind)) bc_data_kind = self%bc_data_kind
        if (present(datetime_points)) then
            if (allocated(self%datetime_points)) datetime_points = self%datetime_points
        end if
        if (present(time_points)) then
            if (allocated(self%time_points)) time_points = self%time_points
        end if
        if (present(values)) then
            if (allocated(self%values)) values = self%values
        end if
        if (present(num_time_points)) num_time_points = self%num_time_points
        if (present(num_variables)) num_variables = self%num_variables
    end subroutine get_values_config_bc

end module types_config_conditions_boundary
