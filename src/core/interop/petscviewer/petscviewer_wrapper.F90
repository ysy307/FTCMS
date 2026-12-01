!> Fortran access to PETSc's file viewers.
!>
!> PETSc objects reach C as their opaque handle: a Fortran DM or Vec keeps the
!> address in its %v component, so the caller passes transfer(dm%v, handle).
module core_interop_petscviewer
    use, intrinsic :: iso_c_binding, only: c_char, c_int, c_null_char, c_null_ptr, c_ptr
    implicit none (type, external)
    private

    public :: type_petsc_field_file

    !> Files holding the fields of one DM.
    type :: type_petsc_field_file
        private
        !> The DM handle, `transfer(dm%v, c_null_ptr)`.
        type(c_ptr) :: dm = c_null_ptr
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_type_petsc_field_file
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: write => write_petsc_field_file
    end type type_petsc_field_file

    interface
        function ftcms_viewer_write_fields(dm, fields, path, hdf5) bind(c, name="ftcms_viewer_write_fields") result(ierr)
            import :: c_char, c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            type(c_ptr), value :: fields
            character(kind=c_char), intent(in) :: path(*)
            integer(c_int), value :: hdf5
            integer(c_int) :: ierr
        end function ftcms_viewer_write_fields
    end interface

contains

    !> Choose the DM whose fields are written.
    subroutine initialize_type_petsc_field_file(self, dm)
        implicit none (type, external)
        class(type_petsc_field_file), intent(inout) :: self
        !> The DM handle, `transfer(dm%v, c_null_ptr)`.
        type(c_ptr), intent(in) :: dm

        self%dm = dm
    end subroutine initialize_type_petsc_field_file

    !> Write one global vector of the DM to `path`, collectively.
    !>
    !> Fails with a nonzero `ierr`, the PETSc error code.
    subroutine write_petsc_field_file(self, fields, path, hdf5, ierr)
        implicit none (type, external)
        class(type_petsc_field_file), intent(in) :: self
        !> The vector handle, `transfer(vec%v, c_null_ptr)`; it is renamed.
        type(c_ptr), intent(in) :: fields
        !> The file, overwritten.
        character(len=*), intent(in) :: path
        !> HDF5 in PETSc's visualisation layout instead of VTU.
        logical, intent(in) :: hdf5
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_viewer_write_fields(self%dm, fields, trim(path)//c_null_char, merge(1_c_int, 0_c_int, hdf5))
    end subroutine write_petsc_field_file

end module core_interop_petscviewer
