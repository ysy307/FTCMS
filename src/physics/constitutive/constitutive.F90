module module_constitutive
    use :: constitutive_constants, only: gravity_acceleration, reference_water_density
    use :: physics_constitutive_manager, only: type_constitutive_manager

    implicit none (type, external)
    private
    public :: gravity_acceleration, reference_water_density, type_constitutive_manager

end module module_constitutive
