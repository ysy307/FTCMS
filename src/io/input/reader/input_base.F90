!> Base module for JSON input operations
!>
!> Provides a unified interface for extracting and validating
!> various data types from a parsed JSON structure.
module io_input_base
    use, intrinsic :: iso_fortran_env, only: int32, output_unit, real64
    use :: stdlib_strings, only:strip
    use :: stdlib_optval, only:optval
    use :: json_module, only:json_file
    use :: module_core, only: ERROR, ERROR_CODES
    use :: core_constants_error, only: ERROR_CODES_MISSING_REQ_ARG, ERROR_CODES_PARAM_RANGE
    implicit none (type, external)
    private

    public :: abst_input
    public :: type_json_document

    !> Abstract base type for input handlers
    type, abstract :: abst_input
    end type abst_input

    !> A parsed JSON file, read with the validation every input key needs.
    type :: type_json_document
        private
        type(json_file) :: file
        !> What separates the keys of a path, for json-fortran and for `join` alike.
        character(len=1) :: separator = "."
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_json_document
        procedure, public, pass(self) :: load => load_json_document
        procedure, public, pass(self) :: destroy => destroy_json_document
        ! ---- Inquiry ----
        procedure, public, pass(self) :: failed => failed_json_document
        procedure, public, pass(self) :: info => info_json_document
        ! ---- Meta / Utility ----
        procedure, public, pass(self) :: print_error_message => print_error_message_json_document
        ! ---- Getter ----
        !> Read a value, checking presence, range and the list of valid values.
        generic, public :: get_value => get_json_integer32, get_json_real64, get_json_logical, get_json_string, &
            get_json_integer32_array, get_json_real64_array, get_json_string_array
        !> The JSON path of the nonblank parts, joined by dots.
        procedure, public, pass(self) :: join => join_json_document
        procedure, private, pass(self) :: get_json_integer32
        procedure, private, pass(self) :: get_json_real64
        procedure, private, pass(self) :: get_json_logical
        procedure, private, pass(self) :: get_json_string
        procedure, private, pass(self) :: get_json_integer32_array
        procedure, private, pass(self) :: get_json_real64_array
        procedure, private, pass(self) :: get_json_string_array
    end type type_json_document

contains

    ! ==========================================================================
    ! Integer Scalar
    ! ==========================================================================

    !> Retrieve an integer value from a JSON object
    !>
    !> This routine extracts a scalar integer associated with the specified key.
    !> - If the key is missing and `default_value` is provided, the target is set to the default.
    !> - If the key is missing and `is_required` is true, it raises an error.
    !> - If the value is found, it is validated against `valid_range` and `valid_list` (if provided).
    subroutine get_json_integer32(self, key, target_var, found, is_required, &
                                  default_value, valid_range, valid_list)
        implicit none (type, external)
        !> JSON file object
        class(type_json_document), intent(inout) :: self
        !> Target key string
        character(len=*), intent(in) :: key
        !> Extracted value
        integer(int32), intent(inout) :: target_var
        !> True if variable was found in JSON
        logical, intent(inout), optional :: found
        !> True if the key is mandatory
        logical, intent(in), optional :: is_required
        !> Fallback value if the key is missing
        integer(int32), intent(in), optional :: default_value
        !> Array of size 2 defining [min, max] allowed values
        integer(int32), intent(in), optional :: valid_range(:)
        !> Array of explicitly allowed values
        integer(int32), intent(in), optional :: valid_list(:)

        logical :: var_found
        logical :: required

        required = optval(is_required, .false.)

        call self%file%get(key, target_var, var_found)
        call self%file%print_error_message(output_unit)
        if (present(found)) found = var_found

        if (.not. var_found) then
            if (present(default_value)) then
                target_var = default_value
            else if (required) then
                call ERROR%raise(ERROR_CODES_MISSING_REQ_ARG, opt=strip(key))
            end if
        else
            if (present(valid_range)) then
                if (target_var < valid_range(1) .or. target_var > valid_range(2)) then
                    call ERROR%raise(ERROR_CODES_PARAM_RANGE, opt=strip(key))
                end if
            end if
            if (present(valid_list)) then
                if (.not. any(valid_list == target_var)) then
                    call ERROR%raise(ERROR_CODES_PARAM_RANGE, opt=strip(key))
                end if
            end if
        end if
    end subroutine get_json_integer32

    ! ==========================================================================
    ! Real Scalar
    ! ==========================================================================

    !> Retrieve a real value from a JSON object
    !>
    !> This routine extracts a scalar floating-point number associated with the specified key.
    !> - If the key is missing and `default_value` is provided, the target is set to the default.
    !> - If the key is missing and `is_required` is true, it raises an error.
    !> - If the value is found, it is validated against `valid_range` (if provided).
    subroutine get_json_real64(self, key, target_var, found, is_required, &
                               default_value, valid_range)
        implicit none (type, external)
        !> JSON file object
        class(type_json_document), intent(inout) :: self
        !> Target key string
        character(len=*), intent(in) :: key
        !> Extracted value
        real(real64), intent(inout) :: target_var
        !> True if variable was found in JSON
        logical, intent(inout), optional :: found
        !> True if the key is mandatory
        logical, intent(in), optional :: is_required
        !> Fallback value if the key is missing
        real(real64), intent(in), optional :: default_value
        !> Array of size 2 defining [min, max] allowed values
        real(real64), intent(in), optional :: valid_range(:)

        logical :: var_found
        logical :: required

        required = optval(is_required, .false.)

        call self%file%get(key, target_var, var_found)
        call self%file%print_error_message(output_unit)
        if (present(found)) found = var_found

        if (.not. var_found) then
            if (present(default_value)) then
                target_var = default_value
            else if (required) then
                call ERROR%raise(ERROR_CODES_MISSING_REQ_ARG, opt=strip(key))
            end if
        else
            if (present(valid_range)) then
                if (target_var < valid_range(1) .or. target_var > valid_range(2)) then
                    call ERROR%raise(ERROR_CODES_PARAM_RANGE, opt=strip(key))
                end if
            end if
        end if
    end subroutine get_json_real64

    ! ==========================================================================
    ! Logical Scalar
    ! ==========================================================================

    !> Retrieve a boolean value from a JSON object
    !>
    !> This routine extracts a logical value associated with the specified key.
    !> - If the key is missing and `default_value` is provided, the target is set to the default.
    !> - If the key is missing and `is_required` is true, it raises an error.
    subroutine get_json_logical(self, key, target_var, found, is_required, &
                                default_value)
        implicit none (type, external)
        !> JSON file object
        class(type_json_document), intent(inout) :: self
        !> Target key string
        character(len=*), intent(in) :: key
        !> Extracted value
        logical, intent(inout) :: target_var
        !> True if variable was found in JSON
        logical, intent(inout), optional :: found
        !> True if the key is mandatory
        logical, intent(in), optional :: is_required
        !> Fallback value if the key is missing
        logical, intent(in), optional :: default_value

        logical :: var_found
        logical :: required

        required = optval(is_required, .false.)

        call self%file%get(key, target_var, var_found)
        call self%file%print_error_message(output_unit)
        if (present(found)) found = var_found

        if (.not. var_found) then
            if (present(default_value)) then
                target_var = default_value
            end if
        end if
    end subroutine get_json_logical

    ! ==========================================================================
    ! String Scalar
    ! ==========================================================================

    !> Retrieve a string value from a JSON object
    !>
    !> This routine extracts a character sequence associated with the specified key.
    !> - If the key is missing and `default_value` is provided, the target is set to the default.
    !> - If the key is missing and `is_required` is true, it raises an error.
    !> - If the value is found, it is validated against `valid_list` (if provided).
    subroutine get_json_string(self, key, target_var, found, is_required, &
                               default_value, valid_list)
        implicit none (type, external)
        !> JSON file object
        class(type_json_document), intent(inout) :: self
        !> Target key string
        character(len=*), intent(in) :: key
        !> Extracted string value
        character(len=:), allocatable, intent(inout) :: target_var
        !> True if variable was found in JSON
        logical, intent(inout), optional :: found
        !> True if the key is mandatory
        logical, intent(in), optional :: is_required
        !> Fallback string if the key is missing
        character(len=*), intent(in), optional :: default_value
        !> Array of explicitly allowed strings
        character(len=*), intent(in), optional :: valid_list(:)

        logical :: var_found
        logical :: required
        integer(int32) :: i
        logical :: is_in_list

        required = optval(is_required, .false.)

        call self%file%get(key, target_var, var_found)
        call self%file%print_error_message(output_unit)
        if (present(found)) found = var_found

        if (.not. var_found) then
            if (present(default_value)) then
                target_var = default_value
            else if (required) then
                call ERROR%raise(ERROR_CODES_MISSING_REQ_ARG, opt=strip(key))
            end if
        else
            if (present(valid_list)) then
                is_in_list = .false.
                do i = 1, size(valid_list)
                    if (strip(valid_list(i)) == strip(target_var)) then
                        is_in_list = .true.
                        exit
                    end if
                end do
                if (.not. is_in_list) then
                    call ERROR%raise(ERROR_CODES_PARAM_RANGE, opt=strip(key))
                end if
            end if
        end if
    end subroutine get_json_string

    ! ==========================================================================
    ! Integer Array
    ! ==========================================================================

    !> Retrieve an array of integers from a JSON object
    !>
    !> This routine extracts a vector of integers associated with the specified key.
    !> - If the key is missing, it falls back to `default_value` or allocates a zero-sized array.
    !> - Raises an error if `is_required` is true and the key is missing.
    !> - Validates the array size against `array_size` if provided.
    !> - Validates all elements against `valid_range` and `valid_list` if provided.
    subroutine get_json_integer32_array(self, key, target_var, found, is_required, &
                                        default_value, valid_range, valid_list, array_size)
        implicit none (type, external)
        !> JSON file object
        class(type_json_document), intent(inout) :: self
        !> Target key string
        character(len=*), intent(in) :: key
        !> Extracted array of values
        integer(int32), allocatable, dimension(:), intent(inout) :: target_var
        !> True if variable was found in JSON
        logical, intent(inout), optional :: found
        !> True if the key is mandatory
        logical, intent(in), optional :: is_required
        !> Fallback array if the key is missing
        integer(int32), intent(in), optional :: default_value(:)
        !> Array of size 2 defining [min, max] allowed values for all elements
        integer(int32), intent(in), optional :: valid_range(:)
        !> Array of explicitly allowed values for all elements
        integer(int32), intent(in), optional :: valid_list(:)
        !> Expected number of elements in the array
        integer(int32), intent(in), optional :: array_size

        logical :: var_found
        logical :: required
        integer(int32) :: i

        required = optval(is_required, .false.)

        call self%file%get(key, target_var, var_found)
        call self%file%print_error_message(output_unit)
        if (present(found)) found = var_found

        if (.not. var_found) then
            if (present(default_value)) then
                target_var = default_value
            else if (required) then
                call ERROR%raise(ERROR_CODES_MISSING_REQ_ARG, opt=strip(key))
            else
                if (allocated(target_var)) deallocate (target_var)
                allocate (target_var(0))
            end if
        else
            if (present(array_size)) then
                if (size(target_var) /= array_size) then
                    call ERROR%raise(ERROR_CODES_PARAM_RANGE, opt=strip(key))
                end if
            end if
            if (present(valid_range)) then
                if (any(target_var < valid_range(1)) .or. any(target_var > valid_range(2))) then
                    call ERROR%raise(ERROR_CODES_PARAM_RANGE, opt=strip(key))
                end if
            end if
            if (present(valid_list)) then
                if (.not. all(merge(.true., .false., [(any(valid_list == target_var(i)), i=1, size(target_var))]))) then
                    call ERROR%raise(ERROR_CODES_PARAM_RANGE, opt=strip(key))
                end if
            end if
        end if

    end subroutine get_json_integer32_array

    ! ==========================================================================
    ! Real Array
    ! ==========================================================================

    !> Retrieve an array of real values from a JSON object
    !>
    !> This routine extracts a vector of floating-point numbers associated with the specified key.
    !> - If the key is missing, it falls back to `default_value` or allocates a zero-sized array.
    !> - Raises an error if `is_required` is true and the key is missing.
    !> - Validates the array size against `array_size` if provided.
    !> - Validates all elements against `valid_range` and `valid_list` if provided.
    subroutine get_json_real64_array(self, key, target_var, found, is_required, &
                                     default_value, valid_range, valid_list, array_size)
        implicit none (type, external)
        !> JSON file object
        class(type_json_document), intent(inout) :: self
        !> Target key string
        character(len=*), intent(in) :: key
        !> Extracted array of values
        real(real64), allocatable, dimension(:), intent(inout) :: target_var
        !> True if variable was found in JSON
        logical, intent(inout), optional :: found
        !> True if the key is mandatory
        logical, intent(in), optional :: is_required
        !> Fallback array if the key is missing
        real(real64), intent(in), optional :: default_value(:)
        !> Array of size 2 defining [min, max] allowed values for all elements
        real(real64), intent(in), optional :: valid_range(:)
        !> Array of explicitly allowed values for all elements
        real(real64), intent(in), optional :: valid_list(:)
        !> Expected number of elements in the array
        integer(int32), intent(in), optional :: array_size

        logical :: var_found
        logical :: required
        integer(int32) :: i

        required = optval(is_required, .false.)

        call self%file%get(key, target_var, var_found)
        call self%file%print_error_message(output_unit)
        if (present(found)) found = var_found

        if (.not. var_found) then
            if (present(default_value)) then
                target_var = default_value
            else if (required) then
                call ERROR%raise(ERROR_CODES_MISSING_REQ_ARG, opt=strip(key))
            else
                if (allocated(target_var)) deallocate (target_var)
                allocate (target_var(0))
            end if
        else
            if (present(array_size)) then
                if (size(target_var) /= array_size) then
                    call ERROR%raise(ERROR_CODES_PARAM_RANGE, opt=strip(key))
                end if
            end if
            if (present(valid_range)) then
                if (any(target_var < valid_range(1)) .or. any(target_var > valid_range(2))) then
                    call ERROR%raise(ERROR_CODES_PARAM_RANGE, opt=strip(key))
                end if
            end if
            if (present(valid_list)) then
                if (.not. all(merge(.true., .false., [(any(valid_list == target_var(i)), i=1, size(target_var))]))) then
                    call ERROR%raise(ERROR_CODES_PARAM_RANGE, opt=strip(key))
                end if
            end if
        end if

    end subroutine get_json_real64_array

    ! ==========================================================================
    ! String Array
    ! ==========================================================================

    !> Retrieve an array of strings from a JSON object
    !>
    !> This routine extracts a vector of character sequences associated with the specified key.
    !> - If the key is missing, it falls back to `default_value` or allocates a zero-sized array.
    !> - Raises an error if `is_required` is true and the key is missing.
    !> - Validates the array size against `array_size` if provided.
    !> - Validates all elements against `valid_list` if provided.
    subroutine get_json_string_array(self, key, target_var, found, is_required, &
                                     default_value, valid_list, array_size)
        implicit none (type, external)
        !> JSON file object
        class(type_json_document), intent(inout) :: self
        !> Target key string
        character(len=*), intent(in) :: key
        !> Extracted array of string values
        character(len=:), allocatable, intent(inout) :: target_var(:)
        !> True if variable was found in JSON
        logical, intent(inout), optional :: found
        !> True if the key is mandatory
        logical, intent(in), optional :: is_required
        !> Fallback array of strings if the key is missing
        character(len=*), intent(in), optional :: default_value(:)
        !> Array of explicitly allowed strings for all elements
        character(len=*), intent(in), optional :: valid_list(:)
        !> Expected number of elements in the array
        integer(int32), intent(in), optional :: array_size

        character(len=256), allocatable :: tmp(:)

        logical :: var_found
        logical :: required
        integer(int32) :: i

        required = optval(is_required, .false.)

        call self%file%get(key, tmp, var_found)
        call self%file%print_error_message(output_unit)
        if (present(found)) found = var_found

        if (.not. var_found) then
            if (present(default_value)) then
                if (allocated(target_var)) deallocate (target_var)
                allocate (character(len=len(default_value(1))) :: target_var(size(default_value)))
                target_var = default_value
            else if (required) then
                call ERROR%raise(ERROR_CODES_MISSING_REQ_ARG, opt=strip(key))
            else
                if (allocated(target_var)) deallocate (target_var)
                allocate (character(len=0) :: target_var(0))
            end if
        else
            if (allocated(target_var)) deallocate (target_var)
            if (size(tmp) > 0) then
                allocate (character(len=len(tmp(1))) :: target_var(size(tmp)))
                do i = 1, size(tmp)
                    target_var(i) = strip(tmp(i))
                end do
            else
                allocate (character(len=0) :: target_var(0))
            end if

            if (present(array_size)) then
                if (size(target_var) /= array_size) then
                    call ERROR%raise(ERROR_CODES_PARAM_RANGE, opt=strip(key))
                end if
            end if

            if (present(valid_list)) then
                block
                    integer(int32) :: j
                    logical :: found
                    do i = 1, size(target_var)
                        found = .false.
                        do j = 1, size(valid_list)
                            if (strip(valid_list(j)) == strip(target_var(i))) then
                                found = .true.
                                exit
                            end if
                        end do
                        if (.not. found) then
                            call ERROR%raise(ERROR_CODES_PARAM_RANGE, opt=strip(key))
                        end if
                    end do
                end block
            end if
        end if

    end subroutine get_json_string_array

    !>
    !> Joins an array of strings into a single string using a delimiter.
    !> Any empty or blank strings in the input array are ignored and excluded
    !> from the result.
    !>
    function join_json_document(self, strings, delimiter) result(key)
        implicit none (type, external)
        !> The document the path is in.
        class(type_json_document), intent(in) :: self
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
                effective_delimiter = self%separator
            end if
        else
            effective_delimiter = self%separator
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

    end function join_json_document

    subroutine initialize_json_document(self)
        implicit none (type, external)
        class(type_json_document), intent(inout) :: self

        call self%file%initialize(path_separator=self%separator)
    end subroutine initialize_json_document

    subroutine load_json_document(self, filename)
        implicit none (type, external)
        class(type_json_document), intent(inout) :: self
        character(len=*), intent(in) :: filename

        call self%file%load(filename=filename)
    end subroutine load_json_document

    subroutine destroy_json_document(self)
        implicit none (type, external)
        class(type_json_document), intent(inout) :: self

        call self%file%destroy()
    end subroutine destroy_json_document

    !> Whether an error has occurred reading the file.
    logical function failed_json_document(self)
        implicit none (type, external)
        class(type_json_document), intent(inout) :: self

        failed_json_document = self%file%failed()
    end function failed_json_document

    !> Whether `path` is present, and how many children it has.
    subroutine info_json_document(self, path, found, n_children)
        implicit none (type, external)
        class(type_json_document), intent(inout) :: self
        character(len=*), intent(in) :: path
        logical, intent(inout), optional :: found
        integer(int32), intent(inout), optional :: n_children

        call self%file%info(path, found=found, n_children=n_children)
    end subroutine info_json_document

    subroutine print_error_message_json_document(self, unit)
        implicit none (type, external)
        class(type_json_document), intent(inout) :: self
        integer(int32), intent(in) :: unit

        call self%file%print_error_message(unit)
    end subroutine print_error_message_json_document

end module io_input_base
