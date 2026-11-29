module module_constitutive
    use :: constitutive_constants, only: gravity_acceleration, reference_water_density, tangent_pressure, tangent_temperature
    use :: physics_constitutive_manager, only: type_constitutive_manager

    implicit none (type, external)
    private
    public :: gravity_acceleration, reference_water_density, tangent_pressure, tangent_temperature, type_constitutive_manager

end module module_constitutive
