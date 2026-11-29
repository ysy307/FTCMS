!> Fortran access to a PetscFE's basis tabulation.
!>
!> PetscFE can tabulate its basis at any reference point, but the generated
!> Fortran binding hands back a descriptor it never builds, so the values
!> cannot be read from Fortran. The C side of this module does the call and
!> copies the result into arrays the caller owns.
module core_interop_petscfe
    use, intrinsic :: iso_c_binding, only: c_int, c_double, c_ptr, c_null_ptr
    implicit none (type, external)
    private

    public :: type_petscfe_basis
    public :: type_petscfe_probe

    !> A PetscFE, for tabulating its basis.
    type :: type_petscfe_basis
        private
        !> The PetscFE handle, `transfer(fe%v, c_null_ptr)`.
        type(c_ptr) :: fe = c_null_ptr
    contains

        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_type_petscfe_basis
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: compute_tabulation => compute_tabulation_petscfe_basis
    end type type_petscfe_basis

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
        procedure, public, pass(self) :: compute_quadrature => compute_quadrature_petscfe_probe
        procedure, public, pass(self) :: compute_reference_coordinates => compute_reference_coordinates_petscfe_probe
        ! ---- Getter ----
        procedure, public, pass(self) :: get_field_size => get_field_size_petscfe_probe
    end type type_petscfe_probe

    interface
        function ftcms_petscfe_tabulate(fe, num_points, points, values, gradients) &
            bind(c, name="ftcms_petscfe_tabulate") result(ierr)
            import :: c_int, c_double, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: fe
            integer(c_int), value :: num_points
            real(c_double), intent(in) :: points(*)
            real(c_double), intent(inout) :: values(*)
            real(c_double), intent(inout) :: gradients(*)
            integer(c_int) :: ierr
        end function ftcms_petscfe_tabulate

        function ftcms_petscfe_field_size(dm, field, num_basis, num_components) &
            bind(c, name="ftcms_petscfe_field_size") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: field
            integer(c_int), intent(inout) :: num_basis
            integer(c_int), intent(inout) :: num_components
            integer(c_int) :: ierr
        end function ftcms_petscfe_field_size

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

        function ftcms_petscfe_quadrature(dm, field, max_points, num_points, order, points, weights) &
            bind(c, name="ftcms_petscfe_quadrature") result(ierr)
            import :: c_int, c_double, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            integer(c_int), value :: field
            integer(c_int), value :: max_points
            integer(c_int), intent(inout) :: num_points
            integer(c_int), intent(inout) :: order
            real(c_double), intent(inout) :: points(*)
            real(c_double), intent(inout) :: weights(*)
            integer(c_int) :: ierr
        end function ftcms_petscfe_quadrature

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

    !> Hold the PetscFE `fe`, passed as `transfer(fe%v, c_null_ptr)`.
    subroutine initialize_type_petscfe_basis(self, fe)
        implicit none (type, external)
        class(type_petscfe_basis), intent(inout) :: self
        type(c_ptr), intent(in) :: fe

        self%fe = fe
    end subroutine initialize_type_petscfe_basis

    !> Hold the DM `dm`, passed as `transfer(dm%v, c_null_ptr)`.
    subroutine initialize_type_petscfe_probe(self, dm)
        implicit none (type, external)
        class(type_petscfe_probe), intent(inout) :: self
        type(c_ptr), intent(in) :: dm

        self%dm = dm
    end subroutine initialize_type_petscfe_probe

    !> Basis values and reference gradients at the given reference points.
    !>
    !> points is (dim, num_points); values is (num_basis, num_points);
    !> gradients is (dim, num_basis, num_points).
    subroutine compute_tabulation_petscfe_basis(self, points, values, gradients, ierr)
        implicit none (type, external)
        class(type_petscfe_basis), intent(in) :: self
        ! The C side reads and writes these in place, so a copy made on the way
        ! in would be both wasted work and, for the results, wrong.
        real(c_double), intent(in), contiguous :: points(:, :)
        real(c_double), intent(inout), contiguous :: values(:, :)
        real(c_double), intent(inout), contiguous :: gradients(:, :, :)
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_petscfe_tabulate(self%fe, int(size(points, 2), c_int), points, values, gradients)
    end subroutine compute_tabulation_petscfe_basis

    !> Number of basis functions and components of one field of a DM.
    !>
    !> One degree of freedom per basis function, so num_basis is also the
    !> number of entries this field contributes to a cell closure.
    subroutine get_field_size_petscfe_probe(self, field, num_basis, num_components, ierr)
        implicit none (type, external)
        class(type_petscfe_probe), intent(in) :: self
        integer(c_int), intent(in) :: field
        integer(c_int), intent(inout) :: num_basis
        integer(c_int), intent(inout) :: num_components
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_petscfe_field_size(self%dm, field, num_basis, num_components)
    end subroutine get_field_size_petscfe_probe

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

    !> The quadrature rule one field of a DM is integrated with.
    !>
    !> points is (dim, max_points) and weights is (max_points) on entry; the
    !> first num_points entries of each are filled, the weights summing to the
    !> reference cell's volume. The rule is read from the PetscFE the DS holds,
    !> so it is the rule the element loop uses and not the degree it was asked
    !> for. Fails with a PETSc size error when the rule has more points than the
    !> arrays hold.
    subroutine compute_quadrature_petscfe_probe(self, field, points, weights, num_points, order, ierr)
        implicit none (type, external)
        class(type_petscfe_probe), intent(in) :: self
        integer(c_int), intent(in) :: field
        real(c_double), intent(inout), contiguous :: points(:, :)
        real(c_double), intent(inout), contiguous :: weights(:)
        integer(c_int), intent(inout) :: num_points
        integer(c_int), intent(inout) :: order
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_petscfe_quadrature(self%dm, field, int(size(weights), c_int), num_points, order, points, weights)
    end subroutine compute_quadrature_petscfe_probe

    !> Reference coordinates of physical points inside one affine cell.
    !>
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
