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
    use :: core_allocate, only: allocate_array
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

    !> The checks of a value read for an input key; each stops naming the key.
    type :: type_value_checks
    contains
        procedure, public, pass(self) :: require_absent
        procedure, public, pass(self) :: check_size
        procedure, public, pass(self) :: check_integers
        procedure, public, pass(self) :: check_reals
        procedure, public, pass(self) :: check_strings
    end type type_value_checks

    type(type_value_checks), parameter :: CHECKS = type_value_checks()

contains

    ! ==========================================================================
    ! Getters
    ! ==========================================================================
    !
    ! Each reads the key, then checks a value found against the size, range and
    ! list given. A key not found takes `default_value`, stops when
    ! `is_required`, and otherwise leaves a scalar as it was and an array empty.

    subroutine get_json_integer32(self, key, target_var, found, is_required, &
                                  default_value, valid_range, valid_list)
        implicit none (type, external)
        class(type_json_document), intent(inout) :: self
        !> Target key string
        character(len=*), intent(in) :: key
        integer(int32), intent(inout) :: target_var
        !> True if variable was found in JSON
        logical, intent(inout), optional :: found
        logical, intent(in), optional :: is_required
        integer(int32), intent(in), optional :: default_value
        !> [min, max] allowed
        integer(int32), intent(in), optional :: valid_range(:)
        integer(int32), intent(in), optional :: valid_list(:)

        logical :: var_found

        call self%file%get(key, target_var, var_found)
        call self%file%print_error_message(output_unit)
        if (present(found)) found = var_found
        if (var_found) then
            call CHECKS%check_integers(key, [target_var], valid_range, valid_list)
        else if (present(default_value)) then
            target_var = default_value
        else
            call CHECKS%require_absent(key, is_required)
        end if
    end subroutine get_json_integer32

    subroutine get_json_real64(self, key, target_var, found, is_required, &
                               default_value, valid_range)
        implicit none (type, external)
        class(type_json_document), intent(inout) :: self
        character(len=*), intent(in) :: key
        real(real64), intent(inout) :: target_var
        logical, intent(inout), optional :: found
        logical, intent(in), optional :: is_required
        real(real64), intent(in), optional :: default_value
        !> [min, max] allowed
        real(real64), intent(in), optional :: valid_range(:)

        logical :: var_found

        call self%file%get(key, target_var, var_found)
        call self%file%print_error_message(output_unit)
        if (present(found)) found = var_found
        if (var_found) then
            call CHECKS%check_reals(key, [target_var], valid_range)
        else if (present(default_value)) then
            target_var = default_value
        else
            call CHECKS%require_absent(key, is_required)
        end if
    end subroutine get_json_real64

    !> A logical key is never required: one not found keeps its value unless a default is given.
    subroutine get_json_logical(self, key, target_var, found, is_required, &
                                default_value)
        implicit none (type, external)
        class(type_json_document), intent(inout) :: self
        character(len=*), intent(in) :: key
        logical, intent(inout) :: target_var
        logical, intent(inout), optional :: found
        logical, intent(in), optional :: is_required
        logical, intent(in), optional :: default_value

        logical :: var_found

        call self%file%get(key, target_var, var_found)
        call self%file%print_error_message(output_unit)
        if (present(found)) found = var_found
        if (.not. var_found .and. present(default_value)) target_var = default_value
    end subroutine get_json_logical

    subroutine get_json_string(self, key, target_var, found, is_required, &
                               default_value, valid_list)
        implicit none (type, external)
        class(type_json_document), intent(inout) :: self
        character(len=*), intent(in) :: key
        character(len=:), allocatable, intent(inout) :: target_var
        logical, intent(inout), optional :: found
        logical, intent(in), optional :: is_required
        character(len=*), intent(in), optional :: default_value
        character(len=*), intent(in), optional :: valid_list(:)

        logical :: var_found

        call self%file%get(key, target_var, var_found)
        call self%file%print_error_message(output_unit)
        if (present(found)) found = var_found
        if (var_found) then
            call CHECKS%check_strings(key, [target_var], valid_list)
        else if (present(default_value)) then
            call allocate_array(target_var, default_value)
        else
            call CHECKS%require_absent(key, is_required)
        end if
    end subroutine get_json_string

    subroutine get_json_integer32_array(self, key, target_var, found, is_required, &
                                        default_value, valid_range, valid_list, array_size)
        implicit none (type, external)
        class(type_json_document), intent(inout) :: self
        character(len=*), intent(in) :: key
        integer(int32), allocatable, dimension(:), intent(inout) :: target_var
        logical, intent(inout), optional :: found
        logical, intent(in), optional :: is_required
        integer(int32), intent(in), optional :: default_value(:)
        !> [min, max] allowed for every element
        integer(int32), intent(in), optional :: valid_range(:)
        integer(int32), intent(in), optional :: valid_list(:)
        !> Expected number of elements
        integer(int32), intent(in), optional :: array_size

        logical :: var_found

        call self%file%get(key, target_var, var_found)
        call self%file%print_error_message(output_unit)
        if (present(found)) found = var_found
        if (var_found) then
            call CHECKS%check_size(key, size(target_var, kind=int32), array_size)
            call CHECKS%check_integers(key, target_var, valid_range, valid_list)
        else if (present(default_value)) then
            call allocate_array(target_var, default_value)
        else
            call CHECKS%require_absent(key, is_required)
            call allocate_array(target_var, [integer(int32) ::])
        end if
    end subroutine get_json_integer32_array

    subroutine get_json_real64_array(self, key, target_var, found, is_required, &
                                     default_value, valid_range, valid_list, array_size)
        implicit none (type, external)
        class(type_json_document), intent(inout) :: self
        character(len=*), intent(in) :: key
        real(real64), allocatable, dimension(:), intent(inout) :: target_var
        logical, intent(inout), optional :: found
        logical, intent(in), optional :: is_required
        real(real64), intent(in), optional :: default_value(:)
        !> [min, max] allowed for every element
        real(real64), intent(in), optional :: valid_range(:)
        real(real64), intent(in), optional :: valid_list(:)
        !> Expected number of elements
        integer(int32), intent(in), optional :: array_size

        logical :: var_found

        call self%file%get(key, target_var, var_found)
        call self%file%print_error_message(output_unit)
        if (present(found)) found = var_found
        if (var_found) then
            call CHECKS%check_size(key, size(target_var, kind=int32), array_size)
            call CHECKS%check_reals(key, target_var, valid_range, valid_list)
        else if (present(default_value)) then
            call allocate_array(target_var, default_value)
        else
            call CHECKS%require_absent(key, is_required)
            call allocate_array(target_var, [real(real64) ::])
        end if
    end subroutine get_json_real64_array

    subroutine get_json_string_array(self, key, target_var, found, is_required, &
                                     default_value, valid_list, array_size)
        implicit none (type, external)
        class(type_json_document), intent(inout) :: self
        character(len=*), intent(in) :: key
        character(len=:), allocatable, intent(inout) :: target_var(:)
        logical, intent(inout), optional :: found
        logical, intent(in), optional :: is_required
        character(len=*), intent(in), optional :: default_value(:)
        character(len=*), intent(in), optional :: valid_list(:)
        !> Expected number of elements
        integer(int32), intent(in), optional :: array_size

        character(len=256), allocatable :: values(:)
        logical :: var_found
        integer(int32) :: i

        call self%file%get(key, values, var_found)
        call self%file%print_error_message(output_unit)
        if (present(found)) found = var_found
        if (allocated(target_var)) deallocate (target_var)
        if (var_found) then
            allocate (character(len=len(values)) :: target_var(size(values)))
            do i = 1, size(values, kind=int32)
                target_var(i) = strip(values(i))
            end do
            call CHECKS%check_size(key, size(target_var, kind=int32), array_size)
            call CHECKS%check_strings(key, target_var, valid_list)
        else if (present(default_value)) then
            allocate (target_var, source=default_value)
        else
            call CHECKS%require_absent(key, is_required)
            allocate (character(len=0) :: target_var(0))
        end if
    end subroutine get_json_string_array

    !> The parts that are not blank, stripped and joined by `delimiter`, or by
    !> the separator of the paths when it is absent or blank.
    function join_json_document(self, strings, delimiter) result(key)
        implicit none (type, external)
        class(type_json_document), intent(in) :: self
        character(*), intent(in) :: strings(:)
        character(*), intent(in), optional :: delimiter
        character(:), allocatable :: key

        character(len=:), allocatable :: separator
        integer(int32) :: i, position

        if (len(strip(optval(delimiter, ""))) > 0) then
            allocate (separator, source=strip(delimiter))
        else
            allocate (separator, source=self%separator)
        end if
        allocate (character(len=sum(len_trim(strings)) + len(separator)*max(count(len_trim(strings) > 0) - 1, 0)) :: key)
        position = 0
        do i = 1, size(strings, kind=int32)
            if (len_trim(strings(i)) == 0) cycle
            if (position > 0) then
                key(position + 1:position + len(separator)) = separator
                position = position + len(separator)
            end if
            key(position + 1:position + len_trim(strings(i))) = strip(strings(i))
            position = position + len_trim(strings(i))
        end do
    end function join_json_document

    ! ==========================================================================
    ! Checks
    ! ==========================================================================

    !> Stop when a key that was not found is required.
    subroutine require_absent(self, key, is_required)
        implicit none (type, external)
        class(type_value_checks), intent(in) :: self
        character(len=*), intent(in) :: key
        logical, intent(in), optional :: is_required

        if (optval(is_required, .false.)) call ERROR%raise(ERROR_CODES_MISSING_REQ_ARG, opt=strip(key))
    end subroutine require_absent

    !> Stop when an array does not have the size asked for.
    subroutine check_size(self, key, length, array_size)
        implicit none (type, external)
        class(type_value_checks), intent(in) :: self
        character(len=*), intent(in) :: key
        integer(int32), intent(in) :: length
        integer(int32), intent(in), optional :: array_size

        if (.not. present(array_size)) return
        if (length /= array_size) call ERROR%raise(ERROR_CODES_PARAM_RANGE, opt=strip(key))
    end subroutine check_size

    !> Stop when a value is outside [min, max] or not in the list.
    subroutine check_integers(self, key, values, valid_range, valid_list)
        implicit none (type, external)
        class(type_value_checks), intent(in) :: self
        character(len=*), intent(in) :: key
        integer(int32), intent(in) :: values(:)
        integer(int32), intent(in), optional :: valid_range(:)
        integer(int32), intent(in), optional :: valid_list(:)

        integer(int32) :: i

        if (present(valid_range)) then
            if (any(values < valid_range(1)) .or. any(values > valid_range(2))) then
                call ERROR%raise(ERROR_CODES_PARAM_RANGE, opt=strip(key))
            end if
        end if
        if (present(valid_list)) then
            if (.not. all([(any(valid_list == values(i)), i=1, size(values))])) then
                call ERROR%raise(ERROR_CODES_PARAM_RANGE, opt=strip(key))
            end if
        end if
    end subroutine check_integers

    !> Stop when a value is outside [min, max] or not in the list.
    subroutine check_reals(self, key, values, valid_range, valid_list)
        implicit none (type, external)
        class(type_value_checks), intent(in) :: self
        character(len=*), intent(in) :: key
        real(real64), intent(in) :: values(:)
        real(real64), intent(in), optional :: valid_range(:)
        real(real64), intent(in), optional :: valid_list(:)

        integer(int32) :: i

        if (present(valid_range)) then
            if (any(values < valid_range(1)) .or. any(values > valid_range(2))) then
                call ERROR%raise(ERROR_CODES_PARAM_RANGE, opt=strip(key))
            end if
        end if
        if (present(valid_list)) then
            if (.not. all([(any(valid_list == values(i)), i=1, size(values))])) then
                call ERROR%raise(ERROR_CODES_PARAM_RANGE, opt=strip(key))
            end if
        end if
    end subroutine check_reals

    !> Stop when a value, stripped, is not one of the list's.
    subroutine check_strings(self, key, values, valid_list)
        implicit none (type, external)
        class(type_value_checks), intent(in) :: self
        character(len=*), intent(in) :: key
        character(len=*), intent(in) :: values(:)
        character(len=*), intent(in), optional :: valid_list(:)

        integer(int32) :: i, j
        logical :: listed

        if (.not. present(valid_list)) return
        do i = 1, size(values, kind=int32)
            listed = .false.
            do j = 1, size(valid_list, kind=int32)
                listed = listed .or. strip(valid_list(j)) == strip(values(i))
            end do
            if (.not. listed) call ERROR%raise(ERROR_CODES_PARAM_RANGE, opt=strip(key))
        end do
    end subroutine check_strings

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
