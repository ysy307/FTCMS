!>
!> String utilities shared by every layer.
!>
module core_utils_string_utils
    use, intrinsic :: iso_fortran_env, only: int32
    use :: stdlib_strings, only:strip
    implicit none (type, external)
    private

    public :: join

contains

    !>
    !> Joins an array of strings into a single string using a delimiter.
    !> Any empty or blank strings in the input array are ignored and excluded
    !> from the result.
    !>
    function join(strings, delimiter) result(key)
        implicit none (type, external)
        !> An array of strings to join.
        character(*), intent(in) :: strings(:)
        !> The character(s) to place between elements. If not provided or blank, defaults to ".".
        character(*), intent(in), optional :: delimiter
        !> The resulting joined string.
        character(:), allocatable :: key

        integer(int32) :: i, n, total_len, current_pos
        integer(int32) :: length_strings
        character(:), allocatable :: effective_delimiter
        integer(int32) :: length_delimiter
        logical :: is_first_element

        ! Determine the delimiter to use
        if (present(delimiter)) then
            effective_delimiter = strip(delimiter)
            ! Use default "." if the provided delimiter is blank
            if (len(effective_delimiter) == 0) then
                effective_delimiter = "."
            end if
        else
            effective_delimiter = "."
        end if
        length_delimiter = len(effective_delimiter)

        n = size(strings)
        if (n == 0) then
            key = ""
            return
        end if

        ! ==========================================================
        ! Pass 1: Calculate the total length of the final string
        ! ==========================================================
        total_len = 0
        is_first_element = .true.
        do i = 1, n
            length_strings = len_trim(strings(i))
            ! Only process non-empty strings
            if (length_strings > 0) then
                if (is_first_element) then
                    ! For the first valid element, add its length
                    total_len = length_strings
                    is_first_element = .false.
                else
                    ! For subsequent elements, add delimiter length and string length
                    total_len = total_len + length_delimiter + length_strings
                end if
            end if
        end do

        ! Handle case where all input strings were empty
        if (total_len == 0) then
            key = ""
            return
        end if

        ! ==========================================================
        ! Pass 2: Allocate and build the final string
        ! ==========================================================
        allocate (character(len=total_len) :: key)

        current_pos = 1
        is_first_element = .true.
        do i = 1, n
            length_strings = len_trim(strings(i))
            if (length_strings > 0) then
                if (is_first_element) then
                    is_first_element = .false.
                else
                    ! Add the delimiter before the next valid element
                    key(current_pos:current_pos + length_delimiter - 1) = effective_delimiter
                    current_pos = current_pos + length_delimiter
                end if

                ! Write the string content
                key(current_pos:current_pos + length_strings - 1) = strip(strings(i))
                current_pos = current_pos + length_strings
            end if
        end do

    end function join

end module core_utils_string_utils
