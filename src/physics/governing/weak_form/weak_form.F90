module module_weak_form
    use :: physics_governing_weak_form, only: AUX_INVERSE_MOBILITY, AUX_MATERIAL, AUX_PRESSURE_OLD, AUX_PRESSURE_OLDER, &
            AUX_SOURCE, AUX_TEMPERATURE_OLD, AUX_TEMPERATURE_OLDER, type_weak_form
    use :: physics_governing_weak_form_boundary, only: MAX_BOUNDARY_SLOTS, SLOT_ESSENTIAL_FLUX, SLOT_ESSENTIAL_POTENTIAL, &
            SLOT_INFLOW, SLOT_POTENTIAL, SLOT_SEEPAGE
    use :: physics_governing_weak_form_plane, only: PLANE_DIMENSION
    implicit none (type, external)
    private

    public :: type_weak_form
    public :: AUX_INVERSE_MOBILITY, AUX_MATERIAL, AUX_PRESSURE_OLD, AUX_PRESSURE_OLDER, AUX_SOURCE, AUX_TEMPERATURE_OLD, &
            AUX_TEMPERATURE_OLDER
    public :: MAX_BOUNDARY_SLOTS, SLOT_ESSENTIAL_FLUX, SLOT_ESSENTIAL_POTENTIAL, SLOT_INFLOW, SLOT_POTENTIAL, SLOT_SEEPAGE
    public :: PLANE_DIMENSION
end module module_weak_form
