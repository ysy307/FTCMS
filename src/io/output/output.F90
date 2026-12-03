module module_output
    use :: io_output_directory, only: type_output_directory
    use :: io_output_fields, only: type_field_writer
    use :: io_output_history, only: type_history_writer
    use :: io_output_quantity, only: type_output_quantity
    implicit none (type, external)
    private

    public :: type_output_directory, type_field_writer, type_history_writer, type_output_quantity
end module module_output
