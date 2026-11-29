module io_input_geometry
    use, intrinsic :: iso_fortran_env, only: int32
    use :: stdlib_strings, only:to_string, strip, ends_with
    use :: stdlib_logger, only: global_logger
    use :: module_core, only: ic_methods, ic_targets
    use :: domain_mesh_plex, only:type_mesh_plex
    use :: io_input_base, only:type_json_document, abst_input
    implicit none (type, external)
    private

    public :: type_input_geometry

    character(*), parameter :: thermal = "thermal"
    character(*), parameter :: calculate_thermal = "calculate_thermal"
    character(*), parameter :: hydraulic = "hydraulic"
    character(*), parameter :: calculate_hydraulic = "calculate_hydraulic"
    character(*), parameter :: mechanical = "mechanical"
    character(*), parameter :: calculate_mechanical = "calculate_mechanical"

    type :: type_input_geometry
        !> The mesh itself, held as a PETSc DM. Nothing is copied out of it.
        type(type_mesh_plex) :: mesh
        character(:), allocatable :: point_data_names(:)
    contains
        procedure, pass(self), public :: initialize => initialize_type_input_geometry
        procedure, pass(self), private :: collect_fields_from_conditions
    end type type_input_geometry

    interface
        module subroutine initialize_type_input_geometry(self, input)
            implicit none (type, external)
            class(type_input_geometry), intent(inout) :: self
            !> The input the mesh is named in.
            class(abst_input), intent(in) :: input
        end subroutine initialize_type_input_geometry

        module subroutine collect_fields_from_conditions(self, input, field_list)
            implicit none (type, external)
            class(type_input_geometry), intent(inout) :: self
            class(abst_input), intent(in) :: input
            character(len=256), allocatable, intent(inout) :: field_list(:)
        end subroutine collect_fields_from_conditions

        ! module subroutine display_input_geometry(self)
        !     implicit none
        !     class(type_input_geometry), intent(in) :: self
        ! end subroutine display_input_geometry
    end interface

end module io_input_geometry
