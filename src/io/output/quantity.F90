!> What a run can write, and where each quantity lies in a sample of the state.
module io_output_quantity
    use, intrinsic :: iso_fortran_env, only: int32
    implicit none (type, external)
    private

    public :: type_output_quantity

    ! One sample of the state at a point carries these entries, in SI units and degrees C.
    integer(int32), parameter, public :: SAMPLE_TEMPERATURE = 1
    integer(int32), parameter, public :: SAMPLE_PRESSURE = 2
    integer(int32), parameter, public :: SAMPLE_WATER = 3
    integer(int32), parameter, public :: SAMPLE_ICE = 4
    integer(int32), parameter, public :: SAMPLE_VAPOR = 5
    integer(int32), parameter, public :: SAMPLE_THERMAL_CONDUCTIVITY = 6
    integer(int32), parameter, public :: SAMPLE_HEAT_CAPACITY = 7
    integer(int32), parameter, public :: SAMPLE_HYDRAULIC_CONDUCTIVITY = 8
    integer(int32), parameter, public :: SAMPLE_FLUX = 9 !< The first of the two components in the plane.
    integer(int32), parameter, public :: NUM_SAMPLES = 10

    !> How many quantities there are, in the order of the tables below.
    integer(int32), parameter :: NUM_QUANTITIES = 9
    character(len=*), parameter :: NAMES(NUM_QUANTITIES) = [character(len=32) :: &
                                                            "temperature", "pressure", "water_content", "ice_content", &
                                                            "vapor_content", "thermal_conductivity", &
                                                            "volumetric_heat_capacity", "hydraulic_conductivity", "water_flux"]
    integer(int32), parameter :: FIRST_ENTRIES(NUM_QUANTITIES) = &
                                 [SAMPLE_TEMPERATURE, SAMPLE_PRESSURE, SAMPLE_WATER, SAMPLE_ICE, SAMPLE_VAPOR, &
                                  SAMPLE_THERMAL_CONDUCTIVITY, SAMPLE_HEAT_CAPACITY, SAMPLE_HYDRAULIC_CONDUCTIVITY, SAMPLE_FLUX]
    integer(int32), parameter :: WIDTHS(NUM_QUANTITIES) = [1, 1, 1, 1, 1, 1, 1, 1, 2]
    ! The file code and the unit, as the post-processing names them.
    character(len=*), parameter :: CODES(NUM_QUANTITIES) = [character(len=8) :: &
                                                            "T", "P", "Qw", "Qi", "Qv", "TC", "C", "K", "Flux"]
    character(len=*), parameter :: UNITS(NUM_QUANTITIES) = [character(len=16) :: &
                                                            "deg C", "Pa", "m3/m3", "m3/m3", "m3/m3", "W/m/K", "J/m3/K", &
                                                            "m/s", "m/s"]

    !> One quantity of `Output.json`.
    type :: type_output_quantity
        private
        !> Position in the tables; zero for none.
        integer(int32) :: position = 0
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_output_quantity
        ! ---- Inquiry ----
        procedure, public, pass(self) :: is_known => is_quantity_known
        ! ---- Getter ----
        procedure, public, pass(self) :: get_name => get_quantity_name
        procedure, public, pass(self) :: get_first => get_quantity_first
        procedure, public, pass(self) :: get_width => get_quantity_width
        procedure, public, pass(self) :: get_code => get_quantity_code
        procedure, public, pass(self) :: get_unit => get_quantity_unit
    end type type_output_quantity

contains

    !> Find a quantity by its `Output.json` name; an unknown name leaves it unknown.
    pure subroutine initialize_output_quantity(self, name)
        implicit none (type, external)
        class(type_output_quantity), intent(inout) :: self
        character(len=*), intent(in) :: name

        self%position = findloc(NAMES, name, dim=1)
    end subroutine initialize_output_quantity

    !> Whether the name given to `initialize` is a quantity.
    pure function is_quantity_known(self) result(known)
        implicit none (type, external)
        class(type_output_quantity), intent(in) :: self
        logical :: known

        known = self%position > 0
    end function is_quantity_known

    !> The `Output.json` name.
    pure function get_quantity_name(self) result(name)
        implicit none (type, external)
        class(type_output_quantity), intent(in) :: self
        character(len=:), allocatable :: name

        name = trim(NAMES(self%position))
    end function get_quantity_name

    !> The entry of a sample the quantity starts at.
    pure function get_quantity_first(self) result(first)
        implicit none (type, external)
        class(type_output_quantity), intent(in) :: self
        integer(int32) :: first

        first = FIRST_ENTRIES(self%position)
    end function get_quantity_first

    !> How many entries of a sample the quantity takes: one, or two for a vector in the plane.
    pure function get_quantity_width(self) result(width)
        implicit none (type, external)
        class(type_output_quantity), intent(in) :: self
        integer(int32) :: width

        width = WIDTHS(self%position)
    end function get_quantity_width

    !> What names the quantity's history file.
    pure function get_quantity_code(self) result(code)
        implicit none (type, external)
        class(type_output_quantity), intent(in) :: self
        character(len=:), allocatable :: code

        code = trim(CODES(self%position))
    end function get_quantity_code

    !> The unit of the quantity, as the history file states it.
    pure function get_quantity_unit(self) result(unit)
        implicit none (type, external)
        class(type_output_quantity), intent(in) :: self
        character(len=:), allocatable :: unit

        unit = trim(UNITS(self%position))
    end function get_quantity_unit

end module io_output_quantity
