#include <petsc/finclude/petscdmplex.h>

!> The mesh, held as a PETSc DMPlex.
!>
!> There is no second copy of the mesh here: the engine works from the DM PETSc
!> read, converted once to the analysis plane and distributed.
module domain_mesh_plex
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use, intrinsic :: iso_c_binding, only: c_bool, c_double, c_int, c_int32_t, c_null_ptr, c_ptr
    use petscdmplex, only: DMCreateLabel, DMDestroy, DMGetCoordinateDim, DMGetCoordinateSection, DMGetCoordinatesLocal, &
            DMGetDimension, DMGetLabelValue, DMHasLabel, DMPlexCreateFromFile, DMPlexDistribute, &
            DMPlexGetCone, DMPlexGetConeSize, DMPlexGetDepthStratum, DMPlexGetHeightStratum, DMPlexGetJoin, &
            DMPlexGetPartitioner, DMPlexRestoreCone, DMPlexRestoreJoin, DMSetLabelValue, PetscHasExternalPackage, &
            PETSC_COMM_WORLD, PETSC_FALSE, PETSC_NULL_CHARACTER, PETSC_NULL_DM, PETSC_NULL_OPTIONS, &
            PETSC_NULL_SF, PETSC_TRUE, PetscInitialize, PetscInitialized, PetscOptionsClearValue, PetscOptionsGetInt, &
            PetscOptionsHasName, PetscOptionsSetValue, PETSCPARTITIONERPARMETIS, PetscPartitionerSetFromOptions, &
            PetscPartitionerSetType, PetscSectionGetDof, PetscSectionGetOffset, tDM, tPetscPartitioner, tPetscSection, tVec, &
            VecGetArrayRead, VecRestoreArrayRead
    use :: core_parallel_mpi, only: type_communicator
    use :: core_interop_petscplex, only: create_plex_from_cells, refine_plex
    use :: core_validation_check_status, only: check_status
    implicit none (type, external)
    private

    public :: type_mesh_plex

    type :: type_mesh_plex
        private
        DM :: dm
        logical :: loaded = .false.
        integer(int32) :: dimension = 0
        !> Vertices and cells of this rank's part of the mesh.
        integer(int32) :: num_nodes = 0
        integer(int32) :: num_cells = 0
    contains
        procedure, public :: load => load_mesh_plex
        procedure, public :: destroy => destroy_mesh_plex
        procedure, public, pass(self) :: get_handle => get_handle_mesh_plex
        procedure, public, pass(self) :: get_size => get_size_mesh_plex
    end type type_mesh_plex

contains

    !> Read a Gmsh file and distribute it. PETSc chooses the partition and keeps
    !> the physical groups as the "Cell Sets" and "Face Sets" labels.
    subroutine load_mesh_plex(self, file_name, axes)
        implicit none (type, external)
        class(type_mesh_plex), intent(inout) :: self
        character(*), intent(in) :: file_name
        !> Which of the file's x, y and z the analysis is in, one per dimension of its cells.
        integer(int32), intent(in) :: axes(:)

        PetscErrorCode :: ierr
        PetscBool :: ready, spacedim_given
        PetscInt :: raw_dimension, p_start, p_end

        call PetscInitialized(ready, ierr)
        call check_status(ierr, "PETSc could not report whether it has started")
        if (ready .eqv. PETSC_FALSE) then
            call PetscInitialize(ierr)
            call check_status(ierr, "PETSc could not start")
        end if

        ! Read every coordinate the file carries, not just the first ones.
        !
        ! A two-dimensional analysis of downward flow is meshed in the x-z
        ! plane, because gravity has to act along a coordinate the solve
        ! carries. Left to itself the reader keeps the first two coordinates of
        ! such a file, which are x and a y that never varies, and every cell
        ! comes out flat. Read in three, the mesh is the surface it actually
        ! is, and PETSc measures it with the metric of that surface -- so an
        ! x-y mesh and an x-z mesh both mean what they say.
        call PetscOptionsHasName(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, "-dm_plex_gmsh_spacedim", &
                                 spacedim_given, ierr)
        call check_status(ierr, "PETSc rejected the mesh reader options")
        if (.not. (spacedim_given .eqv. PETSC_TRUE)) then
            call PetscOptionsSetValue(PETSC_NULL_OPTIONS, "-dm_plex_gmsh_spacedim", "3", ierr)
            call check_status(ierr, "PETSc rejected the mesh reader options")
        end if

        ! interpolate = TRUE builds the faces the boundary labels hang off.
        call DMPlexCreateFromFile(PETSC_COMM_WORLD, trim(file_name), "mesh", PETSC_TRUE, self%dm, ierr)
        call check_status(ierr, "DMPlex could not read the mesh")
        ! The Gmsh reader reads its options unprefixed; leave none behind.
        if (.not. (spacedim_given .eqv. PETSC_TRUE)) then
            call PetscOptionsClearValue(PETSC_NULL_OPTIONS, "-dm_plex_gmsh_spacedim", ierr)
            call check_status(ierr, "PETSc could not clear the mesh reader options")
        end if

        ! A mesh whose coordinates PETSc can only hold one set per cell has no
        ! shared node set to solve on, and is refused rather than bent into one.
        call reject_unsupported_coordinates(self, file_name)

        call convert_to_axes(self, axes)
        call refine_mesh(self)
        call distribute_mesh(self)

        call DMGetDimension(self%dm, raw_dimension, ierr)
        call check_status(ierr, "PETSc could not report the mesh dimension")
        self%dimension = raw_dimension
        call DMPlexGetDepthStratum(self%dm, 0, p_start, p_end, ierr)
        call check_status(ierr, "PETSc could not report the mesh vertices")
        self%num_nodes = p_end - p_start
        call DMPlexGetHeightStratum(self%dm, 0, p_start, p_end, ierr)
        call check_status(ierr, "PETSc could not report the mesh cells")
        self%num_cells = p_end - p_start

        self%loaded = .true.
    end subroutine load_mesh_plex

    !> Uniform refinement of the mesh as read, for mesh-dependence studies
    !> that must not touch the mesh file: -ftcms_refine <levels> halves every
    !> cell's length scale that many times. PETSc carries "Cell Sets" and
    !> "Face Sets" onto the children, and the embedding dimension with them,
    !> so materials, boundaries and an x-z plane survive. It runs before the
    !> distribution and before any index is built from the mesh.
    subroutine refine_mesh(self)
        implicit none (type, external)
        class(type_mesh_plex), intent(inout) :: self

        PetscErrorCode :: ierr
        PetscBool :: refine_found
        PetscInt :: refine_levels, level
        type(c_ptr) :: handle
        integer(c_int) :: cerr

        refine_levels = 0
        call PetscOptionsGetInt(PETSC_NULL_OPTIONS, PETSC_NULL_CHARACTER, "-ftcms_refine", &
                                refine_levels, refine_found, ierr)
        call check_status(ierr, "PETSc could not read -ftcms_refine")
        if (refine_levels <= 0) return
        handle = transfer(self%dm%v, c_null_ptr)
        do level = 1, refine_levels
            call refine_plex(handle, cerr)
            call check_status(cerr, "DMPlex could not refine the mesh")
        end do
        self%dm%v = transfer(handle, self%dm%v)
    end subroutine refine_mesh

    !> Share the mesh out over the ranks of a parallel run.
    subroutine distribute_mesh(self)
        implicit none (type, external)
        class(type_mesh_plex), intent(inout) :: self

        DM :: distributed
        PetscErrorCode :: ierr
        type(type_communicator) :: world

        call world%initialize(PETSC_COMM_WORLD)
        if (world%get_size() <= 1) return
        call choose_partitioner(self%dm)
        call DMPlexDistribute(self%dm, 0, PETSC_NULL_SF, distributed, ierr)
        call check_status(ierr, "DMPlex could not distribute the mesh")
        if (distributed%v == PETSC_NULL_DM%v) return
        call DMDestroy(self%dm, ierr)
        call check_status(ierr, "PETSc could not release the undistributed mesh")
        self%dm = distributed
    end subroutine distribute_mesh

    !> ParMETIS unless the run names another partitioner.
    !>
    !> `-petscpartitioner_type` still overrides it, and a PETSc built without
    !> ParMETIS keeps its own default.
    subroutine choose_partitioner(dm)
        implicit none (type, external)
        DM, intent(inout) :: dm

        PetscPartitioner :: partitioner
        PetscBool :: has_parmetis
        PetscErrorCode :: ierr

        call DMPlexGetPartitioner(dm, partitioner, ierr)
        call check_status(ierr, "PETSc could not report the mesh partitioner")
        call PetscHasExternalPackage("parmetis", has_parmetis, ierr)
        call check_status(ierr, "PETSc could not report its packages")
        if (has_parmetis .eqv. PETSC_TRUE) then
            call PetscPartitionerSetType(partitioner, PETSCPARTITIONERPARMETIS, ierr)
            call check_status(ierr, "PETSc could not choose ParMETIS")
        end if
        call PetscPartitionerSetFromOptions(partitioner, ierr)
        call check_status(ierr, "PETSc rejected the partitioner options")
    end subroutine choose_partitioner

    !> Rebuild a surface or a line read in three coordinates as a mesh in its own coordinates.
    !>
    !> A 2D analysis is meshed in its own plane (x-y or x-z), a 1D one along one
    !> axis, and read with all three coordinates, so that an x-z mesh keeps its
    !> vertical coordinate. The discretisation needs a mesh whose coordinate
    !> dimension is its dimension: this keeps the analysis' coordinates, orients
    !> every cell counterclockwise in a plane and along the axis on a line, and
    !> carries "Cell Sets", "Face Sets" and "Vertex Sets" over. The mesh is still
    !> serial here, before distribution, so the cell list is built on the rank
    !> that read the file.
    !>
    !> Leaves a 3D analysis and a mesh already in its own coordinates untouched.
    !> Fails by `error stop` on a mesh of another dimension than its analysis,
    !> vertices off its plane or axis, a cell that is neither a segment, a
    !> triangle nor a quadrilateral, a cell of no size, or a failing PETSc call.
    subroutine convert_to_axes(self, axes)
        implicit none (type, external)
        class(type_mesh_plex), intent(inout) :: self
        !> Which of the file's x, y and z the analysis is in
        integer(int32), intent(in) :: axes(:)

        DM :: rebuilt
        PetscInt, allocatable :: cell_vertices(:), corners(:), numbers(:)
        PetscReal, allocatable :: xyz(:, :), points(:)
        PetscInt :: dimension, coordinate_dimension, v_start, v_end, new_v_start, new_v_end
        PetscErrorCode :: ierr
        type(c_ptr) :: rebuilt_handle
        integer(c_int) :: cerr

        call DMGetDimension(self%dm, dimension, ierr)
        call check_status(ierr, "PETSc could not report the mesh dimension")
        call DMGetCoordinateDim(self%dm, coordinate_dimension, ierr)
        call check_status(ierr, "PETSc could not report the coordinate dimension")
        if (dimension /= size(axes)) error stop "The mesh is not of the dimension of its analysis"
        if (coordinate_dimension == dimension) return

        call read_coordinates(self%dm, xyz)
        call keep_axes(xyz, axes, points)
        call list_cells(self%dm, points, corners, cell_vertices, numbers)
        call DMPlexGetDepthStratum(self%dm, 0, v_start, v_end, ierr)
        call check_status(ierr, "PETSc could not report the mesh vertices")
        call create_plex_from_cells(dimension, corners, cell_vertices(:sum(corners)), dimension, v_end - v_start, points, &
                                    rebuilt_handle, cerr)
        call check_status(cerr, "PETSc could not rebuild the mesh in its own coordinates")
        rebuilt%v = transfer(rebuilt_handle, rebuilt%v)
        call DMPlexGetDepthStratum(rebuilt, 0, new_v_start, new_v_end, ierr)
        call check_status(ierr, "PETSc could not report the vertices of the rebuilt mesh")
        if (new_v_end - new_v_start /= v_end - v_start) error stop "The rebuilt mesh does not have the file's vertices"

        call carry_labels(self%dm, rebuilt, dimension, numbers, new_v_start - v_start)
        call DMDestroy(self%dm, ierr)
        call check_status(ierr, "PETSc could not release the mesh as read")
        self%dm = rebuilt
    end subroutine convert_to_axes

    !> The three coordinates of every vertex.
    subroutine read_coordinates(dm, xyz)
        implicit none (type, external)
        DM, intent(in) :: dm
        !> The coordinates of vertex k, counted from 0, at (:, k + 1)
        PetscReal, allocatable, intent(inout) :: xyz(:, :)

        Vec :: coordinates
        PetscSection :: coordinate_section
        PetscScalar, pointer :: values(:)
        PetscInt :: v_start, v_end, point, offset
        PetscErrorCode :: ierr

        call DMPlexGetDepthStratum(dm, 0, v_start, v_end, ierr)
        call check_status(ierr, "PETSc could not report the mesh vertices")
        call DMGetCoordinatesLocal(dm, coordinates, ierr)
        call check_status(ierr, "PETSc could not report the mesh coordinates")
        call DMGetCoordinateSection(dm, coordinate_section, ierr)
        call check_status(ierr, "PETSc could not report where the mesh keeps its coordinates")

        allocate (xyz(3, v_end - v_start))
        call VecGetArrayRead(coordinates, values, ierr)
        if (ierr /= 0) error stop "PETSc could not read the mesh coordinates"
        do point = v_start, v_end - 1
            call PetscSectionGetOffset(coordinate_section, point, offset, ierr)
            call check_status(ierr, "PETSc could not locate a vertex coordinate")
            xyz(:, point - v_start + 1) = values(offset + 1:offset + 3)
        end do
        call VecRestoreArrayRead(coordinates, values, ierr)
        call check_status(ierr, "PETSc could not release the mesh coordinates")
    end subroutine read_coordinates

    !> The coordinates of the vertices along `axes`, once every other one is
    !> found to be the same on all of them.
    subroutine keep_axes(xyz, axes, points)
        implicit none (type, external)
        !> The three coordinates of each vertex, as `read_coordinates` gives them
        PetscReal, intent(in) :: xyz(:, :)
        !> The coordinates kept among the three read
        integer(int32), intent(in) :: axes(:)
        !> The kept coordinates of vertex k, counted from 0, from size(axes)*k + 1 on
        PetscReal, allocatable, intent(inout) :: points(:)

        integer(int32) :: k
        real(real64) :: extent

        extent = max(maxval(abs(xyz(axes, :))), 1.0_real64)
        do k = 1, size(xyz, 1, kind=int32)
            if (any(axes == k) .or. size(xyz, 2) == 0) cycle
            if (any(abs(xyz(k, :) - xyz(k, 1)) > 1.0e-9_real64*extent)) then
                error stop "The mesh has vertices off the plane or axis of its analysis"
            end if
        end do
        allocate (points, source=[xyz(axes, :)])
    end subroutine keep_axes

    !> The cells as lists of their vertices, along the axis or counterclockwise in
    !> the plane: the segments, the triangles, then the quadrilaterals, each in the
    !> file's order.
    subroutine list_cells(dm, points, corners, cell_vertices, numbers)
        implicit none (type, external)
        DM, intent(in) :: dm
        !> The kept coordinates of the vertices, as `keep_axes` gives them
        PetscReal, intent(in) :: points(:)
        !> Number of vertices of each listed cell
        PetscInt, allocatable, intent(inout) :: corners(:)
        !> The vertices of the listed cells, counted from 0, cell after cell
        PetscInt, allocatable, intent(inout) :: cell_vertices(:)
        !> Where each cell of the mesh is listed, counted from 0
        PetscInt, allocatable, intent(inout) :: numbers(:)

        PetscInt :: c_start, c_end, v_start, v_end, point, cone_size
        PetscErrorCode :: ierr
        integer(int32) :: listed(4), sides, filled, placed

        call DMPlexGetHeightStratum(dm, 0, c_start, c_end, ierr)
        call check_status(ierr, "PETSc could not report the mesh cells")
        call DMPlexGetDepthStratum(dm, 0, v_start, v_end, ierr)
        call check_status(ierr, "PETSc could not report the mesh vertices")
        allocate (cell_vertices(max(1, 4*(c_end - c_start))), corners(c_end - c_start), numbers(c_start:c_end - 1))
        filled = 0
        placed = 0
        ! Cells of one shape follow each other, in the file's order.
        do sides = 2, 4
            do point = c_start, c_end - 1
                call DMPlexGetConeSize(dm, point, cone_size, ierr)
                call check_status(ierr, "PETSc could not read a cell cone")
                if (cone_size < 2 .or. cone_size > 4) then
                    error stop "The mesh has cells other than segments, triangles and quadrilaterals"
                end if
                if (cone_size /= sides) cycle
                call order_cell_vertices(dm, point, v_start, points, listed(1:cone_size))
                numbers(point) = placed
                placed = placed + 1
                corners(placed) = cone_size
                cell_vertices(filled + 1:filled + cone_size) = listed(1:cone_size)
                filled = filled + cone_size
            end do
        end do
    end subroutine list_cells

    !> The vertices of one cell, counted from the first vertex of the mesh: those
    !> of a segment along the axis, those of a polygon in cyclic order and
    !> counterclockwise in the plane.
    !>
    !> Chains a polygon's edges through their shared vertices, so the vertices
    !> come out in cyclic order without relying on how the closure or the edge
    !> orientations are ordered.
    subroutine order_cell_vertices(dm, cell, v_start, points, listed)
        implicit none (type, external)
        DM, intent(in) :: dm
        PetscInt, intent(in) :: cell
        !> The first vertex of the mesh
        PetscInt, intent(in) :: v_start
        !> The kept coordinates of the vertices, as `keep_axes` gives them
        PetscReal, intent(in) :: points(:)
        !> One entry for each edge of the cell
        integer(int32), intent(inout) :: listed(:)

        PetscInt, pointer :: cone(:), edge(:)
        PetscErrorCode :: ierr
        integer(int32) :: edge_vertices(2, 4), k, l, found
        real(real64) :: area

        found = size(listed)
        call DMPlexGetCone(dm, cell, cone, ierr)
        if (ierr /= 0) error stop "PETSc could not read a cell cone"
        if (found == 2) then
            ! A segment's cone is its two vertices.
            listed = cone(1:2) - v_start
            call DMPlexRestoreCone(dm, cell, cone, ierr)
            call check_status(ierr, "PETSc could not release a cell cone")
            if (points(listed(1) + 1) == points(listed(2) + 1)) error stop "The mesh has a cell of no length on its axis"
            if (points(listed(1) + 1) > points(listed(2) + 1)) listed = listed(2:1:-1)
            return
        end if
        do k = 1, found
            call DMPlexGetCone(dm, cone(k), edge, ierr)
            if (ierr /= 0) error stop "PETSc could not read an edge of a cell"
            edge_vertices(:, k) = edge(1:2) - v_start
            call DMPlexRestoreCone(dm, cone(k), edge, ierr)
            call check_status(ierr, "PETSc could not release an edge of a cell")
        end do
        call DMPlexRestoreCone(dm, cell, cone, ierr)
        call check_status(ierr, "PETSc could not release a cell cone")

        call chain_edges(edge_vertices(:, 1:found), listed)
        area = 0.0_real64
        do k = 1, found
            l = mod(k, found) + 1
            area = area + points(2*listed(k) + 1)*points(2*listed(l) + 2) &
                   - points(2*listed(l) + 1)*points(2*listed(k) + 2)
        end do
        if (area == 0.0_real64) error stop "The mesh has a cell of no area in its plane"
        if (area < 0.0_real64) listed(2:found) = listed(found:2:-1)
    end subroutine order_cell_vertices

    !> The vertices of a closed chain of edges, in the order the chain passes them.
    pure subroutine chain_edges(edge_vertices, listed)
        implicit none (type, external)
        !> The two vertices of each edge
        integer(int32), intent(in) :: edge_vertices(:, :)
        !> One entry for each edge
        integer(int32), intent(inout) :: listed(:)

        integer(int32) :: k, l
        logical :: used(size(listed))

        used = .false.
        used(1) = .true.
        listed(1:2) = edge_vertices(:, 1)
        do k = 3, size(listed)
            do l = 2, size(listed)
                if (used(l)) cycle
                if (edge_vertices(1, l) == listed(k - 1)) then
                    listed(k) = edge_vertices(2, l)
                else if (edge_vertices(2, l) == listed(k - 1)) then
                    listed(k) = edge_vertices(1, l)
                else
                    cycle
                end if
                used(l) = .true.
                exit
            end do
        end do
    end subroutine chain_edges

    !> Carry "Cell Sets", "Face Sets" and "Vertex Sets" over to the rebuilt mesh.
    !>
    !> Only the rank that read the file has labels; the others must still agree
    !> on which exist.
    subroutine carry_labels(dm, plane, dimension, numbers, vertex_shift)
        implicit none (type, external)
        !> The mesh as read
        DM, intent(in) :: dm
        !> The rebuilt mesh
        DM, intent(inout) :: plane
        !> Of the cells: the faces of a line are its vertices
        PetscInt, intent(in) :: dimension
        !> Where each cell of the mesh as read is in the rebuilt one
        PetscInt, allocatable, intent(in) :: numbers(:)
        !> How far the rebuilt mesh moves the vertex numbers
        PetscInt, intent(in) :: vertex_shift

        character(len=*), parameter :: LABELS(3) = [character(len=11) :: "Cell Sets", "Face Sets", "Vertex Sets"]
        PetscBool :: has_label
        PetscErrorCode :: ierr
        integer(int32) :: l, labelled
        type(type_communicator) :: world

        call world%initialize(PETSC_COMM_WORLD)
        do l = 1, size(LABELS)
            call DMHasLabel(dm, trim(LABELS(l)), has_label, ierr)
            call check_status(ierr, "PETSc could not query a mesh label")
            labelled = merge(1_int32, 0_int32, has_label .eqv. PETSC_TRUE)
            call world%compute_global_max(labelled, ierr)
            call check_status(ierr, "MPI could not agree on the mesh labels")
            if (labelled == 0) cycle
            call DMCreateLabel(plane, trim(LABELS(l)), ierr)
            call check_status(ierr, "PETSc could not create a label on the rebuilt mesh")
            if (has_label .neqv. PETSC_TRUE) cycle
            select case (l)
            case (1)
                call carry_cell_label(dm, plane, trim(LABELS(l)), numbers)
            case (2)
                if (dimension == 1) then
                    call carry_vertex_label(dm, plane, trim(LABELS(l)), vertex_shift)
                else
                    call carry_face_label(dm, plane, trim(LABELS(l)), vertex_shift)
                end if
            case (3)
                call carry_vertex_label(dm, plane, trim(LABELS(l)), vertex_shift)
            end select
        end do
    end subroutine carry_labels

    !> Carry a label of the cells over to the rebuilt mesh.
    subroutine carry_cell_label(dm, plane, name, numbers)
        implicit none (type, external)
        DM, intent(in) :: dm
        DM, intent(inout) :: plane
        character(len=*), intent(in) :: name
        !> Where each cell of the mesh as read is in the rebuilt one
        PetscInt, allocatable, intent(in) :: numbers(:)

        PetscInt :: point, value
        PetscErrorCode :: ierr

        do point = lbound(numbers, 1), ubound(numbers, 1)
            call DMGetLabelValue(dm, name, point, value, ierr)
            call check_status(ierr, "PETSc could not read a mesh label")
            if (value < 0) cycle
            call DMSetLabelValue(plane, name, numbers(point), value, ierr)
            call check_status(ierr, "PETSc could not carry a label to the rebuilt mesh")
        end do
    end subroutine carry_cell_label

    !> Carry a label of the edges over to the rebuilt mesh, by the edge's two vertices.
    subroutine carry_face_label(dm, plane, name, vertex_shift)
        implicit none (type, external)
        DM, intent(in) :: dm
        DM, intent(inout) :: plane
        character(len=*), intent(in) :: name
        !> How far the rebuilt mesh moves the vertex numbers
        PetscInt, intent(in) :: vertex_shift

        PetscInt, pointer :: cone(:), join(:)
        PetscInt :: f_start, f_end, point, value, join_size, ends(2)
        PetscErrorCode :: ierr

        call DMPlexGetHeightStratum(dm, 1, f_start, f_end, ierr)
        call check_status(ierr, "PETSc could not report the mesh edges")
        do point = f_start, f_end - 1
            call DMGetLabelValue(dm, name, point, value, ierr)
            call check_status(ierr, "PETSc could not read a mesh label")
            if (value < 0) cycle
            call DMPlexGetCone(dm, point, cone, ierr)
            if (ierr /= 0) error stop "PETSc could not read the vertices of an edge"
            ends = cone(1:2) + vertex_shift
            call DMPlexRestoreCone(dm, point, cone, ierr)
            call check_status(ierr, "PETSc could not release the vertices of an edge")
            call DMPlexGetJoin(plane, 2, ends, join_size, join, ierr)
            if (ierr /= 0) error stop "PETSc could not find an edge in the rebuilt mesh"
            if (join_size /= 1) error stop "A labelled facet has no edge in the rebuilt mesh"
            call DMSetLabelValue(plane, name, join(1), value, ierr)
            call check_status(ierr, "PETSc could not carry a label to the rebuilt mesh")
            call DMPlexRestoreJoin(plane, 2, ends, join_size, join, ierr)
            call check_status(ierr, "PETSc could not release an edge of the rebuilt mesh")
        end do
    end subroutine carry_face_label

    !> Carry a label of the vertices over to the rebuilt mesh.
    subroutine carry_vertex_label(dm, plane, name, vertex_shift)
        implicit none (type, external)
        DM, intent(in) :: dm
        DM, intent(inout) :: plane
        character(len=*), intent(in) :: name
        !> How far the rebuilt mesh moves the vertex numbers
        PetscInt, intent(in) :: vertex_shift

        PetscInt :: v_start, v_end, point, value
        PetscErrorCode :: ierr

        call DMPlexGetDepthStratum(dm, 0, v_start, v_end, ierr)
        call check_status(ierr, "PETSc could not report the mesh vertices")
        do point = v_start, v_end - 1
            call DMGetLabelValue(dm, name, point, value, ierr)
            call check_status(ierr, "PETSc could not read a mesh label")
            if (value < 0) cycle
            call DMSetLabelValue(plane, name, point + vertex_shift, value, ierr)
            call check_status(ierr, "PETSc could not carry a label to the rebuilt mesh")
        end do
    end subroutine carry_vertex_label

    !> Stop on a mesh whose coordinates PETSc cannot hold continuously.
    !>
    !> PETSc reads a high-order simplex mesh with its coordinates held one set
    !> per cell, because the permutation from its own closure ordering to the
    !> Gmsh one is not implemented for simplices
    !> (src/dm/impls/plex/plexgmsh.c: "XXX FIXME Requires
    !> DMPlexSetClosurePermutationLexicographic()"). Tensor cells have that
    !> permutation and are read continuously.
    !>
    !> Forcing continuity through
    !> -dm_plex_gmsh_project_petscdualspace_lagrange_continuity overrides the
    !> guard rather than supplying the permutation: the node count comes out
    !> right but vertices and edges receive coefficients belonging to other
    !> cells, so the elements are silently wrong. A mesh that cannot be read
    !> correctly is refused here instead.
    subroutine reject_unsupported_coordinates(self, file_name)
        implicit none (type, external)
        class(type_mesh_plex), intent(inout) :: self
        character(*), intent(in) :: file_name

        PetscErrorCode :: ierr
        PetscSection :: section
        PetscInt :: v_start, v_end, c_start, c_end, dof, coord_dim
        integer(int32) :: nodes_on_cell

        ! Every query is checked: a mesh this routine cannot inspect must not be
        ! waved through, since being waved through is what lets a broken one run.
        call DMGetCoordinateSection(self%dm, section, ierr)
        call check_status(ierr, "PETSc could not report where the mesh keeps its coordinates")
        call DMGetCoordinateDim(self%dm, coord_dim, ierr)
        call check_status(ierr, "PETSc could not report the coordinate dimension")
        if (coord_dim <= 0) error stop "PETSc could not report the coordinate dimension"
        call DMPlexGetDepthStratum(self%dm, 0, v_start, v_end, ierr)
        call check_status(ierr, "PETSc could not report the mesh vertices")
        call DMPlexGetHeightStratum(self%dm, 0, c_start, c_end, ierr)
        call check_status(ierr, "PETSc could not report the mesh cells")
        if (c_end <= c_start .or. v_end <= v_start) return

        ! Coordinates on the vertices mean the set is continuous, which is what
        ! every supported mesh gives.
        call PetscSectionGetDof(section, v_start, dof, ierr)
        call check_status(ierr, "PETSc could not report the coordinates held on a vertex")
        if (dof > 0) return

        call PetscSectionGetDof(section, c_start, dof, ierr)
        call check_status(ierr, "PETSc could not report the coordinates held on a cell")
        nodes_on_cell = dof/coord_dim

        write (*, '(A)') "This mesh cannot be read with a continuous set of nodes:"
        write (*, '(A,A)') "   file            : ", trim(file_name)
        write (*, '(A,I0,A)') "   coordinates are held per cell, ", nodes_on_cell, " to a cell"
        write (*, '(A)') "   PETSc reads a high-order simplex mesh this way because the"
        write (*, '(A)') "   ordering it would need for a shared node set is not implemented"
        write (*, '(A)') "   for simplices in this version; tensor cells are read continuously."
        write (*, '(A)') "   Use a linear simplex mesh, or a quadrilateral or hexahedral mesh"
        write (*, '(A)') "   of any order, or a PETSc that carries the simplex ordering."
        error stop "Unsupported mesh: high-order simplex"
    end subroutine reject_unsupported_coordinates

    subroutine destroy_mesh_plex(self)
        implicit none (type, external)
        class(type_mesh_plex), intent(inout) :: self
        PetscErrorCode :: ierr

        if (.not. self%loaded) return
        call DMDestroy(self%dm, ierr)
        call check_status(ierr, "PETSc could not release the mesh")
        self%loaded = .false.
    end subroutine destroy_mesh_plex

    !> The C handle of the DM, which the mesh keeps owning.
    function get_handle_mesh_plex(self) result(handle)
        implicit none (type, external)
        class(type_mesh_plex), intent(in) :: self
        type(c_ptr) :: handle

        handle = transfer(self%dm%v, c_null_ptr)
    end function get_handle_mesh_plex

    !> Vertices and cells of this rank's part of the mesh.
    subroutine get_size_mesh_plex(self, num_nodes, num_cells)
        implicit none (type, external)
        class(type_mesh_plex), intent(in) :: self
        integer(int32), intent(inout) :: num_nodes, num_cells

        num_nodes = self%num_nodes
        num_cells = self%num_cells
    end subroutine get_size_mesh_plex

end module domain_mesh_plex
