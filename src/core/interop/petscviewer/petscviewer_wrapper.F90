!> Fortran access to field files: PETSc's VTU viewer, and HDF5 in a layout of FTCMS.
!>
!> PETSc objects reach C as their opaque handle: a Fortran DM or Vec keeps the
!> address in its %v component, so the caller passes transfer(dm%v, handle).
module core_interop_petscviewer
    use, intrinsic :: iso_c_binding, only: c_char, c_double, c_int, c_null_char, c_null_ptr, c_ptr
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
        procedure, public, pass(self) :: write_vtu => write_vtu_file
        procedure, public, pass(self) :: write_step => write_hdf5_step
    end type type_petsc_field_file

    interface
        function ftcms_viewer_write_vtu(dm, fields, path) bind(c, name="ftcms_viewer_write_vtu") result(ierr)
            import :: c_char, c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            type(c_ptr), value :: fields
            character(kind=c_char), intent(in) :: path(*)
            integer(c_int) :: ierr
        end function ftcms_viewer_write_vtu

        function ftcms_viewer_write_step(dm, fields, path, step, time, num_points, num_cells, length, on_points) &
            bind(c, name="ftcms_viewer_write_step") result(ierr)
            import :: c_char, c_double, c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            type(c_ptr), value :: fields
            character(kind=c_char), intent(in) :: path(*)
            integer(c_int), value :: step
            real(c_double), value :: time
            integer(c_int), intent(inout) :: num_points
            integer(c_int), intent(inout) :: num_cells
            integer(c_int), intent(inout) :: length
            integer(c_int), intent(inout) :: on_points(*)
            integer(c_int) :: ierr
        end function ftcms_viewer_write_step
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

    !> Write one global vector of the DM to a VTU file, collectively.
    !>
    !> Fails with a nonzero `ierr`, the PETSc error code.
    subroutine write_vtu_file(self, fields, path, ierr)
        implicit none (type, external)
        class(type_petsc_field_file), intent(in) :: self
        !> The vector handle, `transfer(vec%v, c_null_ptr)`; it is renamed.
        type(c_ptr), intent(in) :: fields
        !> The file, overwritten.
        character(len=*), intent(in) :: path
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_viewer_write_vtu(self%dm, fields, trim(path)//c_null_char)
    end subroutine write_vtu_file

    !> Write one global vector of the DM as one step of an HDF5 file, collectively.
    !>
    !> Step 0 replaces the file and writes the mesh; `length` is set by it
    !> alone. Fails with a nonzero `ierr`, the PETSc error code.
    subroutine write_hdf5_step(self, fields, path, step, time, num_points, num_cells, length, on_points, ierr)
        implicit none (type, external)
        class(type_petsc_field_file), intent(in) :: self
        !> The vector handle, `transfer(vec%v, c_null_ptr)`.
        type(c_ptr), intent(in) :: fields
        character(len=*), intent(in) :: path
        !> The number of the step, from zero without gaps, and its time.
        integer(c_int), intent(in) :: step
        real(c_double), intent(in) :: time
        !> The size of the mesh, and the length of the dataset of its cells.
        integer(c_int), intent(inout) :: num_points
        integer(c_int), intent(inout) :: num_cells
        integer(c_int), intent(inout) :: length
        !> Per field of the DM, whether it is on the points; else it is on the cells.
        logical, intent(inout) :: on_points(:)
        integer(c_int), intent(inout) :: ierr

        integer(c_int) :: flags(size(on_points))

        flags = 0
        ierr = ftcms_viewer_write_step(self%dm, fields, trim(path)//c_null_char, step, time, num_points, num_cells, length, flags)
        on_points = flags /= 0
    end subroutine write_hdf5_step

end module core_interop_petscviewer
