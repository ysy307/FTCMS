module module_input
    use :: io_input, only: BOUNDARY_TRANSLATOR, INITIAL_TRANSLATOR, MODEL_TRANSLATOR, OUTPUT_TRANSLATOR, PROPERTY_TRANSLATOR, &
        TIME_TRANSLATOR, type_assimilation_settings, type_input
    implicit none (type, external)
    private

    public :: type_input
    public :: BOUNDARY_TRANSLATOR, INITIAL_TRANSLATOR, MODEL_TRANSLATOR, OUTPUT_TRANSLATOR, PROPERTY_TRANSLATOR, TIME_TRANSLATOR
    public :: type_assimilation_settings

end module module_input
