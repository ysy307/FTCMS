!> Fortran access to a DMPlex whose cells need not have one shape.
module core_interop_petscplex
    use, intrinsic :: iso_c_binding, only: c_double, c_int, c_null_ptr, c_ptr
    implicit none (type, external)
    private

    public :: create_plex_from_cells
    public :: refine_plex
    public :: carry_plex_coordinates
    public :: couple_plex

    interface
        function ftcms_plex_from_cells(dim, num_cells, num_vertices, corners, cells, cdim, coordinates, dm) &
            bind(c, name="ftcms_plex_from_cells") result(ierr)
            import :: c_double, c_int, c_ptr
            implicit none (type, external)
            integer(c_int), value :: dim
            integer(c_int), value :: num_cells
            integer(c_int), value :: num_vertices
            integer(c_int), intent(in) :: corners(*)
            integer(c_int), intent(in) :: cells(*)
            integer(c_int), value :: cdim
            real(c_double), intent(in) :: coordinates(*)
            type(c_ptr), intent(inout) :: dm
            integer(c_int) :: ierr
        end function ftcms_plex_from_cells

        function ftcms_plex_refine(dm) bind(c, name="ftcms_plex_refine") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), intent(inout) :: dm
            integer(c_int) :: ierr
        end function ftcms_plex_refine

        function ftcms_plex_carry_coordinates(source, target, numbers, num_axes, axes) &
            bind(c, name="ftcms_plex_carry_coordinates") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: source
            type(c_ptr), value :: target
            integer(c_int), intent(in) :: numbers(*)
            integer(c_int), value :: num_axes
            integer(c_int), intent(in) :: axes(*)
            integer(c_int) :: ierr
        end function ftcms_plex_carry_coordinates

        function ftcms_plex_couple(dm, coupled) bind(c, name="ftcms_plex_couple") result(ierr)
            import :: c_int, c_ptr
            implicit none (type, external)
            type(c_ptr), value :: dm
            type(c_ptr), intent(inout) :: coupled
            integer(c_int) :: ierr
        end function ftcms_plex_couple
    end interface

contains

    !> An interpolated mesh of the first rank's cells. Collective.
    !>
    !> Every rank but the first passes no cells and no vertices. Cells of one shape
    !> must follow each other, which refinement relies on.
    subroutine create_plex_from_cells(dim, corners, cells, cdim, num_vertices, coordinates, dm, ierr)
        implicit none (type, external)
        !> Dimension of the cells and of their coordinates.
        integer(c_int), intent(in) :: dim
        !> Vertices of each cell.
        integer(c_int), intent(in), contiguous :: corners(:)
        !> Their vertices from zero, cell after cell.
        integer(c_int), intent(in), contiguous :: cells(:)
        integer(c_int), intent(in) :: cdim
        !> How many vertices the coordinates are of.
        integer(c_int), intent(in) :: num_vertices
        !> Coordinates, vertex after vertex.
        real(c_double), intent(in), contiguous :: coordinates(:)
        !> The new DM, as its C handle.
        type(c_ptr), intent(inout) :: dm
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        dm = c_null_ptr
        ierr = ftcms_plex_from_cells(dim, size(corners, kind=c_int), num_vertices, corners, cells, cdim, coordinates, dm)
    end subroutine create_plex_from_cells

    !> Halve the length of every cell. Collective.
    subroutine refine_plex(dm, ierr)
        implicit none (type, external)
        !> The DM, as its C handle; replaced by the refined one.
        type(c_ptr), intent(inout) :: dm
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_plex_refine(dm)
    end subroutine refine_plex

    !> Give `target` the curved map of `source`: Lagrange coordinates of its degree, shared by
    !> neighbouring cells. Collective.
    !>
    !> The target is the source rebuilt from the same vertices in the same order, or the source
    !> itself, whose coordinates of one cell each are then made continuous. Leaves straight cells,
    !> and continuous ones in place, as they are.
    subroutine carry_plex_coordinates(source, target, numbers, axes, ierr)
        implicit none (type, external)
        !> The mesh whose map is carried, as its C handle.
        type(c_ptr), intent(in) :: source
        !> The mesh given it, as its C handle.
        type(c_ptr), intent(in) :: target
        !> The target cell of each source cell, from zero; unread in place.
        integer(c_int), intent(in), contiguous :: numbers(:)
        !> The source coordinates the target keeps, from zero, one per target coordinate.
        integer(c_int), intent(in), contiguous :: axes(:)
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        ierr = ftcms_plex_carry_coordinates(source, target, numbers, size(axes, kind=c_int), axes)
    end subroutine carry_plex_coordinates

    !> A copy of a mesh on which unknowns may be coupled across faces. Collective.
    !>
    !> Every rank holds the cells that touch its own besides them, and a matrix takes
    !> its nonzeros from its first assembly.
    subroutine couple_plex(dm, coupled, ierr)
        implicit none (type, external)
        !> The DM, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> The copy, as its C handle.
        type(c_ptr), intent(inout) :: coupled
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr

        coupled = c_null_ptr
        ierr = ftcms_plex_couple(dm, coupled)
    end subroutine couple_plex

end module core_interop_petscplex
