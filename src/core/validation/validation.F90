module core_validation
    use :: core_validation_error, only: ERROR
    use :: core_check_nan, only: &
        has_nan
    use :: core_check_range, only: &
        value_in_range
    use :: core_check_length, only: &
        check_match_length
    use :: core_validation_check_io, only: &
        check_unit_writable
    implicit none (type, external)
    private
    public :: ERROR, has_nan, value_in_range, check_match_length, check_unit_writable
end module core_validation
