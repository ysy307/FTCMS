module core_utils
    use :: core_utils_string_utils, only: &
        join, &
        filter, &
        modify_path_format
    use :: core_unique, only: &
        unique
    use :: core_utils_system_env, only: &
        get_env_string
    use :: core_findings, only: &
        binary_find
    implicit none (type, external)
    private
    public :: join, filter, modify_path_format, unique, get_env_string, binary_find
end module core_utils
