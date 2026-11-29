module core_memory
    use :: core_allocate, only: &
        allocate_array
    use :: core_deallocate, only: &
        deallocate_array
    implicit none (type, external)
    private
    public :: allocate_array, deallocate_array
end module core_memory
