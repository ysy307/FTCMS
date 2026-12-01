!> Fortran access to the fields of a DM inside its cells.
module core_interop_petscfe
    use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_null_ptr
    implicit none (type, external)
    private

    public :: type_petscfe_probe

    !> The fields of a DM, evaluated inside its cells.
    type :: type_petscfe_probe
        private
        !> The DM handle, `transfer(dm%v, c_null_ptr)`.
        type(c_ptr) :: dm = c_null_ptr
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_type_petscfe_probe
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: evaluate_cell => evaluate_cell_petscfe_probe
        procedure, public, pass(self) :: evaluate_cell_gradient => evaluate_cell_gradient_petscfe_probe
        procedure, public, pass(self) :: compute_reference_coordinates => compute_reference_coordinates_petscfe_probe
    end type type_petscfe_probe

    interface
        function ftcms_petscfe_evaluate_cell(dm, local_x, field, cell, num_points, ref_points, &
                                             values, divergence) &
            bind(c, name="ftcms_petscfe_evaluate_cell") result(ierr)
            import :: c_int, c_double, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            type(c_ptr), value :: local_x
            integer(c_int), value :: field
            integer(c_int), value :: cell
            integer(c_int), value :: num_points
            real(c_double), intent(in) :: ref_points(*)
            real(c_double), intent(inout) :: values(*)
            real(c_double), intent(inout) :: divergence(*)
            integer(c_int) :: ierr
        end function ftcms_petscfe_evaluate_cell

        function ftcms_petscfe_evaluate_cell_gradient(dm, local_x, field, cell, num_points, ref_points, &
                                                      values, gradients) &
            bind(c, name="ftcms_petscfe_evaluate_cell_gradient") result(ierr)
            import :: c_int, c_double, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            type(c_ptr), value :: local_x
            integer(c_int), value :: field
            integer(c_int), value :: cell
            integer(c_int), value :: num_points
            real(c_double), intent(in) :: ref_points(*)
            real(c_double), intent(inout) :: values(*)
            real(c_double), intent(inout) :: gradients(*)
            integer(c_int) :: ierr
        end function ftcms_petscfe_evaluate_cell_gradient

        function ftcms_petscfe_reference_coordinates(dm, cell, num_points, points, ref_points) &
            bind(c, name="ftcms_petscfe_reference_coordinates") result(ierr)
            import :: c_int, c_double, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: cell
            integer(c_int), value :: num_points
            real(c_double), intent(in) :: points(*)
            real(c_double), intent(inout) :: ref_points(*)
            integer(c_int) :: ierr
        end function ftcms_petscfe_reference_coordinates
    end interface

contains

    !> Hold the DM `dm`, passed as `transfer(dm%v, c_null_ptr)`.
    subroutine initialize_type_petscfe_probe(self, dm)
        implicit none (type, external)
        class(type_petscfe_probe), intent(inout) :: self
        type(c_ptr), intent(in) :: dm

        self%dm = dm
    end subroutine initialize_type_petscfe_probe

    !> Physical value and divergence of one field at points of one cell.
    !>
    !> ref_points is (dim, num_points) on the reference cell; values is
    !> (num_components, num_points); divergence is (num_points). The mapping
    !> from the reference cell is PETSc's own pushforward, which is the
    !> contravariant Piola map for an H(div) field.
    subroutine evaluate_cell_petscfe_probe(self, local_x, field, cell, ref_points, values, divergence, ierr)
        implicit none (type, external)
        class(type_petscfe_probe), intent(in) :: self
        type(c_ptr), intent(in) :: local_x
        integer(c_int), intent(in) :: field
        integer(c_int), intent(in) :: cell
        real(c_double), intent(in), contiguous :: ref_points(:, :)
        real(c_double), intent(inout), contiguous :: values(:, :)
        real(c_double), intent(inout), contiguous :: divergence(:)
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_petscfe_evaluate_cell(self%dm, local_x, field, cell, int(size(ref_points, 2), c_int), &
                                           ref_points, values, divergence)
    end subroutine evaluate_cell_petscfe_probe

    !> One field's values and physical gradients at reference points of one cell.
    !>
    !> values is (Nc, num_points) and gradients (dim, Nc, num_points).
    subroutine evaluate_cell_gradient_petscfe_probe(self, local_x, field, cell, ref_points, values, gradients, ierr)
        implicit none (type, external)
        class(type_petscfe_probe), intent(in) :: self
        type(c_ptr), intent(in) :: local_x
        integer(c_int), intent(in) :: field
        integer(c_int), intent(in) :: cell
        real(c_double), intent(in), contiguous :: ref_points(:, :)
        real(c_double), intent(inout), contiguous :: values(:, :)
        real(c_double), intent(inout), contiguous :: gradients(:, :, :)
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_petscfe_evaluate_cell_gradient(self%dm, local_x, field, cell, int(size(ref_points, 2), c_int), &
                                                    ref_points, values, gradients)
    end subroutine evaluate_cell_gradient_petscfe_probe

    !> Reference coordinates of physical points inside one cell.
    !>
    !> Huge for a point that is not in the bounding box of a cell that is not affine.
    !> points and ref_points are both (dim, num_points).
    subroutine compute_reference_coordinates_petscfe_probe(self, cell, points, ref_points, ierr)
        implicit none (type, external)
        class(type_petscfe_probe), intent(in) :: self
        integer(c_int), intent(in) :: cell
        real(c_double), intent(in), contiguous :: points(:, :)
        real(c_double), intent(inout), contiguous :: ref_points(:, :)
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_petscfe_reference_coordinates(self%dm, cell, int(size(points, 2), c_int), points, ref_points)
    end subroutine compute_reference_coordinates_petscfe_probe

end module core_interop_petscfe
