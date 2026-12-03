!> Base module for date and time management.
!>
!> This module defines the base class for handling date and time.
!> It provides methods to set, get, and format datetime information.
module core_types_utils_datetime
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use :: stdlib_optval, only:optval
    implicit none (type, external)
    private

    public :: type_datetime

    !> A class to hold and manipulate date and time information.
    !>
    !> Manages year, month, day, hour, minute, second, millisecond, and timezone offset.
    type :: type_datetime
        private
        !> Year
        integer(int32) :: year = 1970
        !> Month
        integer(int32) :: month = 1
        !> Day
        integer(int32) :: day = 1
        !> Hour
        integer(int32) :: hour = 0
        !> Minute
        integer(int32) :: minute = 0
        !> Second
        integer(int32) :: second = 0
        !> Millisecond
        integer(int32) :: millisecond = 0
        !> Timezone offset from UTC in minutes
        integer(int32) :: timezone_offset = 0
    contains
        !> Sets the date and time manually.
        procedure, private, pass(self) :: set_datetime
        !> Sets the date and time from an ISO 8601 string.
        procedure, private, pass(self) :: set_from_iso_string
        !> Sets the current system time.
        procedure, private, pass(self) :: set_now_datetime
        generic, public :: set => set_datetime, set_from_iso_string, set_now_datetime

        !> Validates if a string is in a supported ISO 8601 format.
        procedure, public, pass(self) :: is_iso => is_iso_string_datetime
        !> Returns the date and time as an ISO 8601 string.
        procedure, public, pass(self) :: format => format_iso_datetime
        !> Gets the component values.
        procedure, public, pass(self) :: get => get_datetime_components
    end type type_datetime

contains

    !> Manually sets the date and time components.
    subroutine set_datetime(self, year, month, day, hour, minute, second, millisecond, timezone_offset)
        implicit none (type, external)
        !> The type_datetime instance
        class(type_datetime), intent(inout) :: self
        !> Year
        integer(int32), intent(in) :: year
        !> Month
        integer(int32), intent(in) :: month
        !> Day
        integer(int32), intent(in) :: day
        !> Hour
        integer(int32), intent(in), optional :: hour
        !> Minute
        integer(int32), intent(in), optional :: minute
        !> Second
        integer(int32), intent(in), optional :: second
        !> Millisecond
        integer(int32), intent(in), optional :: millisecond
        !> Timezone offset in minutes
        integer(int32), intent(in), optional :: timezone_offset

        self%year = year
        self%month = month
        self%day = day
        self%hour = optval(hour, 0)
        self%minute = optval(minute, 0)
        self%second = optval(second, 0)
        self%millisecond = optval(millisecond, 0)
        self%timezone_offset = optval(timezone_offset, 0)
    end subroutine set_datetime

    !> Parses an ISO 8601 string and updates the object.
    subroutine set_from_iso_string(self, iso_str, stat)
        implicit none (type, external)
        !> The type_datetime instance
        class(type_datetime), intent(inout) :: self
        !> ISO 8601 formatted string
        character(len=*), intent(in) :: iso_str
        !> Status flag (0: success, non-zero: error). Optional.
        integer(int32), intent(inout), optional :: stat

        integer(int32) :: length, ios, tzh, tzm
        character(len=1) :: sig

        if (present(stat)) stat = 0
        if (.not. self%is_iso(iso_str)) then
            if (present(stat)) stat = -1
            return
        end if
        length = len_trim(iso_str)
        self%hour = 0
        self%minute = 0
        self%second = 0
        self%millisecond = 0
        self%timezone_offset = 0

        ! YYYY-MM-DD, then hh:mm, ss and a zone, Z or +/-HH:MM, as far as the string goes.
        read (iso_str(1:10), '(i4, 1x, i2, 1x, i2)', iostat=ios) self%year, self%month, self%day
        if (ios == 0 .and. length >= 16) read (iso_str(12:16), '(i2, 1x, i2)', iostat=ios) self%hour, self%minute
        if (ios == 0 .and. length >= 19) read (iso_str(18:19), '(i2)', iostat=ios) self%second
        if (ios == 0 .and. index(iso_str, 'Z') == 0 .and. length >= 25) then
            read (iso_str(20:25), '(a1, i2, 1x, i2)', iostat=ios) sig, tzh, tzm
            if (ios == 0) self%timezone_offset = merge(-1_int32, 1_int32, sig == '-')*(tzh*60 + tzm)
        end if
        if (present(stat)) stat = ios
    end subroutine set_from_iso_string

    !> Sets components using the system clock.
    subroutine set_now_datetime(self)
        implicit none (type, external)
        !> The type_datetime instance
        class(type_datetime), intent(inout) :: self

        integer(int32) :: values(8)

        ! date_and_time returns: [year, month, day, diff(min), hour, min, sec, millisecond]
        call date_and_time(values=values)

        self%year = values(1)
        self%month = values(2)
        self%day = values(3)
        self%timezone_offset = values(4)
        self%hour = values(5)
        self%minute = values(6)
        self%second = values(7)
        self%millisecond = values(8)
    end subroutine set_now_datetime

    !> Validates ISO 8601 format (pure function for safety).
    pure function is_iso_string_datetime(self, iso_str) result(is_iso)
        implicit none (type, external)
        !> The type_datetime instance
        class(type_datetime), intent(in) :: self
        !> ISO 8601 formatted string
        character(len=*), intent(in) :: iso_str
        !> Result flag
        logical :: is_iso

        integer(int32) :: length

        ! YYYY-MM-DD, then T or a blank, hh:mm, :ss and a zone, each one only as far as the string goes.
        length = len_trim(iso_str)
        is_iso = length >= 10
        if (.not. is_iso) return
        is_iso = iso_str(5:5) == '-' .and. iso_str(8:8) == '-' .and. reads_in(iso_str(1:4), -9999_int32, 9999_int32) &
                 .and. reads_in(iso_str(6:7), 1_int32, 12_int32) .and. reads_in(iso_str(9:10), 1_int32, 31_int32)
        if (length == 10 .or. .not. is_iso) return
        is_iso = scan(iso_str(11:11), 'T ') == 1
        if (length >= 16) is_iso = is_iso .and. iso_str(14:14) == ':' .and. reads_in(iso_str(12:13), 0_int32, 23_int32) &
                                   .and. reads_in(iso_str(15:16), 0_int32, 59_int32)
        if (length >= 19) is_iso = is_iso .and. iso_str(17:17) == ':' .and. reads_in(iso_str(18:19), 0_int32, 59_int32)
        if (length > 19) is_iso = is_iso .and. scan(iso_str(20:20), 'Z+-') == 1
    end function is_iso_string_datetime

    !> Whether a few digits read as an integer from `low` to `high`.
    pure logical function reads_in(text, low, high)
        implicit none (type, external)
        character(len=*), intent(in) :: text
        integer(int32), intent(in) :: low, high

        integer(int32) :: value, ios

        read (text, '(i10)', iostat=ios) value
        reads_in = ios == 0
        if (reads_in) reads_in = value >= low .and. value <= high
    end function reads_in

    !> Outputs the state as a full ISO 8601 string.
    function format_iso_datetime(self) result(formatted_strings)
        implicit none (type, external)
        !> The type_datetime instance
        class(type_datetime), intent(in) :: self
        !> The formatted string (length 25)
        character(len=25) :: formatted_strings

        character(len=1) :: sign
        integer(int32) :: abs_tz, tz_h, tz_m

        !> Determine the sign for the timezone offset
        if (self%timezone_offset >= 0) then
            sign = '+'
        else
            sign = '-'
        end if

        ! Calculate timezone hours and minutes
        abs_tz = abs(self%timezone_offset)
        tz_h = abs_tz / 60
        tz_m = mod(abs_tz, 60)

        write (formatted_strings, '(i4.4, "-", i2.2, "-", i2.2, "T", i2.2, ":", i2.2, ":", i2.2, A, i2.2, ":", i2.2)') &
            self%year, self%month, self%day, self%hour, self%minute, self%second, sign, tz_h, tz_m
    end function format_iso_datetime

    !> Returns components via arguments.
    pure subroutine get_datetime_components(self, y, m, d, h, min, sec, tz)
        implicit none (type, external)
        !> The type_datetime instance
        class(type_datetime), intent(in) :: self
        !> Year component
        integer(int32), intent(inout) :: y
        !> Month component
        integer(int32), intent(inout) :: m
        !> Day component
        integer(int32), intent(inout) :: d
        !> Hour component
        integer(int32), intent(inout) :: h
        !> Minute component
        integer(int32), intent(inout) :: min
        !> Second component
        integer(int32), intent(inout) :: sec
        !> Timezone offset component
        integer(int32), intent(inout) :: tz
        
        y = self%year
        m = self%month
        d = self%day
        h = self%hour
        min = self%minute
        sec = self%second
        tz = self%timezone_offset
    end subroutine get_datetime_components

end module core_types_utils_datetime
