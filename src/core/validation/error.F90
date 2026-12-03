!>
!> Module for error handling implementation
!> Uses error constants defined in core_constants_error
!>
module core_validation_error
    use, intrinsic :: iso_fortran_env, only: int32, error_unit
    use :: stdlib_strings, only:to_string, strip
    use :: core_constants_error, only: ERROR_CODES
    implicit none (type, external)
    private

    !> Reports an error code with its message and stops execution.
    type, public :: type_error
    contains
        procedure, public, pass(self) :: raise => raise_error
    end type type_error

    !> The error reporter.
    type(type_error), parameter, public :: ERROR = type_error()

contains

    !> Raise an error, format the message, and stop execution.
    !>
    !> Usage:
    !>   call ERROR%raise(ERROR_CODES_FILE_MISSING, opt="data.txt", scope="mod:sub", line=__LINE__)
    !>
    subroutine raise_error(self, code, opt, scope, line)
        implicit none (type, external)
        !> The error reporter
        class(type_error), intent(in) :: self
        !> The error code (e.g. ERROR_CODES_FILE_MISSING)
        integer(int32), intent(in) :: code
        !> String to replace '{}' in the message template
        character(*), optional, intent(in) :: opt
        !> Scope name (e.g. 'module_name:procedure_name')
        character(*), optional, intent(in) :: scope
        !> Line number where the error occurred (usually __LINE__)
        integer(int32), optional, intent(in) :: line

        character(:), allocatable :: msg_body
        character(2048) :: full_msg
        character(20) :: line_str

        ! 1. Base Message Construction
        if (present(opt)) then
            ! replace_placeholder now handles stripming correctly
            allocate (msg_body, source=replace_placeholder(ERROR_CODES%message(code), opt))
        else
            allocate (msg_body, source=strip(ERROR_CODES%message(code)))
        end if

        ! 2. Start constructing the full message
        ! Format: "# 901(INPUT_DIR_MISSING): Message body"
        full_msg = "# "//strip(to_string(code))// &
                   "("//ERROR_CODES%to_name(code)//"): "//msg_body

        ! 3. Add Scope and Line info
        ! Format: " [scope:line]" or " [scope]" or " [Line:line]"
        if (present(scope) .or. present(line)) then
            full_msg = strip(full_msg)//" ["

            if (present(scope)) then
                full_msg = strip(full_msg)//strip(scope)
                if (present(line)) then
                    full_msg = strip(full_msg)//":"
                end if
            end if

            if (present(line)) then
                if (.not. present(scope)) then
                    full_msg = strip(full_msg)//"Line:"
                end if
                line_str = to_string(line)
                full_msg = strip(full_msg)//strip(line_str)
            end if

            full_msg = strip(full_msg)//"]"
        end if

        ! 4. Print detailed context and stop execution
        write (error_unit, '(A)') strip(full_msg)
        flush (error_unit)
        error stop code

    end subroutine raise_error

    ! --------------------------------------------------------------------------
    ! Internal Helpers
    ! --------------------------------------------------------------------------

    !> Simple Pure placeholder replacer for '{}'
    !> Returns an allocated string of the exact required length.
    pure function replace_placeholder(tmpl, val) result(res)
        implicit none (type, external)
        character(*), intent(in) :: tmpl, val
        character(:), allocatable :: res
        integer(int32) :: idx
        character(*), parameter :: PH = '{}'

        idx = index(tmpl, PH)
        if (idx > 0) then
            ! Replace first occurrence of {}
            ! Critical: strip(tmpl(idx+2:)) prevents including huge trailing spaces from fixed-length strings
            allocate (res, source=tmpl(1:idx - 1)//strip(val)//strip(tmpl(idx + 2:)))
        else
            allocate (res, source=strip(tmpl))
        end if
    end function replace_placeholder

end module core_validation_error
