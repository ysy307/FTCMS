module module_input
    use :: io_input, only: input_translator, type_assimilation_settings, type_input
    implicit none (type, external)
    private

    public :: type_input
    public :: input_translator
    public :: type_assimilation_settings

end module module_input
