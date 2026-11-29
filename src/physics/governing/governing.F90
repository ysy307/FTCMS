module module_governing
    use :: physics_governing_thermal, only: &
        type_thermal
    use :: physics_governing_hydraulic, only: &
        type_hydraulic
    implicit none (type, external)
    private
    public :: type_thermal, type_hydraulic
end module module_governing
