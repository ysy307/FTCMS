submodule(io_input) input_basic_simulation_setting
    implicit none (type, external)
    !!------------------------------------------------------------------------------------------------------------------------------
    ! JSON key names for simulation settings
    !!------------------------------------------------------------------------------------------------------------------------------
    character(*), parameter :: simulation_settings = "simulation_settings"
    character(*), parameter :: title = "title"
    character(*), parameter :: calculate_type = "calculate_type"
    character(*), parameter :: axes = "axes"
    integer(int32), parameter :: valid_calculation_types(2) = [1, 3]
contains
    module subroutine read_simulation_settings(self, json)
        implicit none (type, external)
        class(type_input_basic), intent(inout) :: self
        type(type_json_document), intent(inout) :: json

        character(256) :: buffer(2)
        character(:), allocatable :: names
        integer(int32) :: k

        buffer = [character(256) :: simulation_settings, ""]

        buffer(2) = title
        call json%get_value(json%join(buffer), self%simulation_settings%title, default_value="FTCMS Simulation")

        buffer(2) = calculate_type
        call json%get_value(json%join(buffer), self%simulation_settings%calculate_type, &
                            is_required=.true., valid_range=valid_calculation_types)

        ! The type is the dimension; a line or a plane names the coordinates of the mesh file it is in.
        self%simulation_settings%calculate_dimension = self%simulation_settings%calculate_type
        buffer(2) = axes
        select case (self%simulation_settings%calculate_type)
        case (1)
            call json%get_value(json%join(buffer), names, is_required=.true., valid_list=["x", "y", "z"])
        case (2)
            call json%get_value(json%join(buffer), names, is_required=.true., valid_list=["xy", "xz", "yz"])
        case default
            call json%get_value(json%join(buffer), names, is_required=.false., default_value="xyz", valid_list=["xyz"])
        end select
        allocate (self%simulation_settings%axes(len(names)))
        do k = 1, len(names, kind=int32)
            self%simulation_settings%axes(k) = index("xyz", names(k:k), kind=int32)
        end do

    end subroutine read_simulation_settings

    module subroutine display_simulation_settings(self)
        implicit none (type, external)
        class(type_simulation_settings), intent(in) :: self

        integer(int32) :: k

        write (*, '(a)') "Title: "//strip(self%title)
        write (*, '(a)') "Calculation Type: "//to_string(self%calculate_type)
        write (*, '(a)') "Calculation Dimension: "//to_string(self%calculate_dimension)
        write (*, '(a,*(a))') "Axes: ", ("xyz"(self%axes(k):self%axes(k)), k=1, size(self%axes))

    end subroutine display_simulation_settings
end submodule input_basic_simulation_setting
