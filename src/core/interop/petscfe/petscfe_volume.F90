!> Cell-major assembly of the volume terms of a weak form on a DMPlex.
!>
!> PETSc's pointwise assembly integrates one pair of fields over every cell
!> before it begins the next pair. A constitutive law that every pair needs is
!> therefore evaluated once per pair at the same quadrature point. This module
!> inverts that loop. It visits every cell once, interpolates the fields once
!> at each quadrature point, and asks the physics once for the integrands of
!> every field and every pair, so nothing has to be cached between calls.
!>
!> What the mesh alone decides -- the closure's positions and orientations, the
!> physical basis, the coordinates and the measure -- is read from PETSc once,
!> when the assembler is initialised, and kept per element.
!>
!> The boundary terms of the same weak form are integrated the same way, face
!> by face of a label value, from the closure of each face's cell, and the terms
!> two cells share face by face between them, from the closures of both as one
!> element. Auxiliary fields on a second DM over the same cells are interpolated
!> at the same points and handed to the physics beside the state.
!>
!> Cells of one shape have one closure layout and one quadrature, so a mesh is
!> assembled shape by shape. A mesh of one shape is one block.
module core_interop_petscfe_volume
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use, intrinsic :: iso_c_binding, only: c_double, c_int, c_null_ptr, c_ptr
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use :: core_interop_petscfe_assembly, only: PETSCFE_ASSEMBLY
    implicit none (type, external)
    private

    public :: abst_point_physics
    public :: type_volume_assembler
    public :: type_face_assembler
    public :: type_interior_assembler

    !> The most unknowns one face field may have on a face.
    integer(c_int), parameter :: MAX_FACE_UNKNOWNS = 16_c_int
    !> Gauss-Newton steps and their size at which the coordinates of a point on a quadrilateral face are found.
    integer(int32), parameter :: MAX_INVERSION_STEPS = 50
    real(real64), parameter :: INVERSION_TOLERANCE = 1.0e-14_real64

    !> Pointwise integrands of a weak form, requested once per quadrature point.
    !>
    !> For the components \(u_1,\dots,u_n\) of every field, numbered field by
    !> field, the residual tested by the \(i\)-th component of a test function
    !> \(v\) is
    !> \[
    !>   R_i(v)=\int_\Omega v_i\,f_{0,i}+\sum_d \partial_d v_i\,f_{1,di}\,dx,
    !> \]
    !> A boundary face also holds the components of the fields of unknowns on faces
    !> alone, one per field after those of the elements; a field without unknowns on
    !> the face has its component zero there, and it has none inside cells.
    !>
    !> An assembler initialised with the vertices asks for the integrands of the
    !> vertex quadrature of a cell after those of its quadrature points, with the
    !> points numbered on.
    !>
    !> Its Jacobian is assembled from
    !> \(g_{0,ij}=\partial f_{0,i}/\partial u_j\),
    !> \(g_{1,dij}=\partial f_{0,i}/\partial(\partial_d u_j)\),
    !> \(g_{2,eij}=\partial f_{1,ei}/\partial u_j\) and
    !> \(g_{3,edij}=\partial f_{1,ei}/\partial(\partial_d u_j)\).
    type, abstract :: abst_point_physics
    contains
        ! ---- Algorithm / Operation ----
        procedure(abst_point_residual), public, pass(self), deferred :: compute_point_residual
        procedure(abst_point_jacobian), public, pass(self), deferred :: compute_point_jacobian
        procedure, public, pass(self) :: compute_face_residual => compute_no_face_residual
        procedure, public, pass(self) :: compute_face_jacobian => compute_no_face_jacobian
        procedure, public, pass(self) :: compute_interior_residual => compute_no_interior_residual
        procedure, public, pass(self) :: compute_interior_jacobian => compute_no_interior_jacobian
        procedure, public, pass(self) :: add_cell_residual => add_no_cell_residual
        procedure, public, pass(self) :: add_cell_jacobian => add_no_cell_jacobian
        procedure, public, pass(self) :: compute_vertex_residual => compute_no_vertex_residual
        procedure, public, pass(self) :: compute_vertex_jacobian => compute_no_vertex_jacobian
    end type abst_point_physics

    abstract interface
        !> The residual integrands \(f_0\) and \(f_1\) at one quadrature point.
        subroutine abst_point_residual(self, cell, point, x, u, u_x, a, f0, f1, ok)
            import :: abst_point_physics, int32, real64
            implicit none (type, external)
            !> The physics, which may record what it evaluated at this point.
            class(abst_point_physics), intent(inout) :: self
            !> Ordinal of the cell among the local cells, from 1.
            integer(int32), intent(in) :: cell
            !> Ordinal of the quadrature point in the cell, from 1.
            integer(int32), intent(in) :: point
            !> Physical coordinates of the point, size dim.
            real(real64), intent(in) :: x(:)
            !> Every field component at the point, field by field, size n.
            real(real64), intent(in) :: u(:)
            !> \(\partial_d u_j\) at (d, j), shape (dim, n).
            real(real64), intent(in) :: u_x(:, :)
            !> Every auxiliary component at the point, field by field; empty without an auxiliary DM.
            real(real64), intent(in) :: a(:)
            !> \(f_{0,i}\), size n; zero on entry.
            real(real64), intent(inout) :: f0(:)
            !> \(f_{1,di}\) at (d, i), shape (dim, n); zero on entry.
            real(real64), intent(inout) :: f1(:, :)
            !> Set false when the state cannot be evaluated; true on entry.
            logical, intent(inout) :: ok
        end subroutine abst_point_residual

        !> The Jacobian integrands \(g_0\) to \(g_3\) at one quadrature point.
        subroutine abst_point_jacobian(self, cell, point, x, u, u_x, a, g0, g1, g2, g3, ok)
            import :: abst_point_physics, int32, real64
            implicit none (type, external)
            !> The physics, which may record what it evaluated at this point.
            class(abst_point_physics), intent(inout) :: self
            !> Ordinal of the cell among the local cells, from 1.
            integer(int32), intent(in) :: cell
            !> Ordinal of the quadrature point in the cell, from 1.
            integer(int32), intent(in) :: point
            !> Physical coordinates of the point, size dim.
            real(real64), intent(in) :: x(:)
            !> Every field component at the point, field by field, size n.
            real(real64), intent(in) :: u(:)
            !> \(\partial_d u_j\) at (d, j), shape (dim, n).
            real(real64), intent(in) :: u_x(:, :)
            !> Every auxiliary component at the point, field by field; empty without an auxiliary DM.
            real(real64), intent(in) :: a(:)
            !> \(g_{0,ij}\) at (i, j), shape (n, n); zero on entry.
            real(real64), intent(inout) :: g0(:, :)
            !> \(g_{1,dij}\) at (d, i, j), shape (dim, n, n); zero on entry.
            real(real64), intent(inout) :: g1(:, :, :)
            !> \(g_{2,eij}\) at (e, i, j), shape (dim, n, n); zero on entry.
            real(real64), intent(inout) :: g2(:, :, :)
            !> \(g_{3,edij}\) at (e, d, i, j), shape (dim, dim, n, n); zero on entry.
            real(real64), intent(inout) :: g3(:, :, :, :)
            !> Set false when the state cannot be evaluated; true on entry.
            logical, intent(inout) :: ok
        end subroutine abst_point_jacobian
    end interface

    !> The closure layout of one cell shape: which components each closure dof carries.
    type :: type_closure_layout
        private
        !> Degrees of freedom in a cell closure, every field together.
        integer(int32) :: num_dofs = 0
        !> Field components at a point, every field together.
        integer(int32) :: num_components = 0
        !> Components of the field with the most.
        integer(int32) :: max_components = 0
        !> Components before the field of each closure dof, size num_dofs.
        integer(int32), allocatable :: dof_offset(:)
        !> Components of the field of each closure dof, size num_dofs.
        integer(int32), allocatable :: dof_components(:)
    end type type_closure_layout

    !> What the mesh decides about a set of cells or faces, read once.
    type :: type_element_table
        private
        !> Cells or faces, and quadrature points of each.
        integer(int32) :: num_elements = 0
        integer(int32) :: num_points = 0
        !> Ordinal of each element's cell among the local cells, from 1.
        integer(int32), allocatable :: ordinals(:)
        !> Physical coordinates of the points at (d, q, e).
        real(real64), allocatable :: coordinates(:, :, :)
        !> Quadrature weight times the area element at (q, e).
        real(real64), allocatable :: measure(:, :)
        !> Unit normals out of the cell, or out of the first of two, at (d, q, e); of faces only.
        real(real64), allocatable :: normals(:, :, :)
        !> Ordinals among the local cells, from 1, and centroids of the cells of a face, at
        !> (side, e) and (d, side, e); of faces only.
        integer(int32), allocatable :: neighbors(:, :)
        real(real64), allocatable :: centers(:, :, :)
        !> Mean measure of the cells of a face per measure of the face; of faces only.
        real(real64), allocatable :: extents(:)
        !> Whether a face is this rank's to assemble; of faces only.
        logical, allocatable :: assembled(:)
        !> Physical basis values at (c, k, q, e).
        real(real64), allocatable :: values(:, :, :, :)
        !> Physical basis gradients \(\partial\phi/\partial x_d\) at (d, c, k, q, e).
        real(real64), allocatable :: gradients(:, :, :, :, :)
        !> Position in a local vector, orientation factor and matrix row of every
        !> closure dof at (k, e).
        integer(c_int), allocatable :: dofs(:, :)
        real(real64), allocatable :: signs(:, :)
        integer(c_int), allocatable :: rows(:, :)
        !> Basis values of the auxiliary fields at (c, k, q, e), with one e when
        !> they are the same on every element.
        real(real64), allocatable :: aux_values(:, :, :, :)
        integer(c_int), allocatable :: aux_dofs(:, :)
        real(real64), allocatable :: aux_signs(:, :)
    end type type_element_table

    !> The cells, or the faces of one label value, whose cells have one shape.
    type :: type_element_block
        private
        !> Polytope number of the shape.
        integer(c_int) :: shape = 0
        !> Quadrature points of each element, and of them the last that are its vertices.
        integer(int32) :: num_points = 0
        integer(int32) :: num_vertices = 0
        !> Layout of the state DM.
        type(type_closure_layout) :: state
        !> Layout of the auxiliary DM; no dofs without one.
        type(type_closure_layout) :: aux
        type(type_element_table) :: elements
    end type type_element_block

    !> The cell loops that integrate a physics over a DM, shape by shape.
    type :: type_volume_assembler
        private
        !> Cell dimension.
        integer(int32) :: dim = 0
        !> Whether an auxiliary DM is integrated beside the state.
        logical :: has_aux = .false.
        !> The local cells of each shape.
        type(type_element_block), allocatable :: blocks(:)
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_volume_assembler
        procedure, public, pass(self) :: destroy => destroy_volume_assembler
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: compute_residual => compute_volume_residual
        procedure, public, pass(self) :: compute_jacobian => compute_volume_jacobian
        ! ---- Getter ----
        procedure, public, pass(self) :: get_num_points
        procedure, public, pass(self) :: get_num_components
        procedure, public, pass(self) :: get_twist
    end type type_volume_assembler

    !> The faces of one label value.
    type :: type_face_set
        private
        character(len=:), allocatable :: label
        integer(int32) :: value = 0
        !> The faces by the shape of their cells.
        type(type_element_block), allocatable :: blocks(:)
    end type type_face_set

    !> The face loops that integrate the boundary terms of a physics over one label value.
    type :: type_face_assembler
        private
        !> Cell dimension.
        integer(int32) :: dim = 0
        !> The layouts the faces of every label value are read with, by shape and without elements.
        type(type_element_block), allocatable :: layouts(:)
        !> The DMs the faces are read from, as their C handles.
        type(c_ptr) :: dm = c_null_ptr
        type(c_ptr) :: aux_dm = c_null_ptr
        !> Whether an auxiliary DM is integrated beside the state.
        logical :: has_aux = .false.
        !> The label values integrated so far.
        type(type_face_set), allocatable :: sets(:)
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_face_assembler
        procedure, public, pass(self) :: destroy => destroy_face_assembler
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: compute_residual => compute_face_residual_terms
        procedure, public, pass(self) :: compute_jacobian => compute_face_jacobian_terms
        procedure, public, pass(self) :: add_moments => add_face_moments
        procedure, private, pass(self) :: find_set
    end type type_face_assembler

    !> The face loops that integrate what two cells share over the faces between them.
    !>
    !> A face is an element whose closure is that of its first cell and then that of
    !> its second, and whose components are numbered likewise: those of the second
    !> cell follow the \(n\) of the first.
    type :: type_interior_assembler
        private
        !> Cell dimension.
        integer(int32) :: dim = 0
        !> Whether an auxiliary DM is integrated beside the state.
        logical :: has_aux = .false.
        !> The faces this rank holds, its own and those it only reads.
        integer(int32) :: num_faces = 0
        !> How far a line between the centroids of two cells turns off the normal of
        !> their face: the largest of one minus its cosine.
        real(real64) :: skewness = 0.0_real64
        !> The faces by the shapes of their two cells.
        type(type_element_block), allocatable :: blocks(:)
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_interior_assembler
        procedure, public, pass(self) :: destroy => destroy_interior_assembler
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: compute_residual => compute_interior_residual_terms
        procedure, public, pass(self) :: compute_jacobian => compute_interior_jacobian_terms
        procedure, public, pass(self) :: add_moments => add_interior_moments
        ! ---- Getter ----
        procedure, public, pass(self) :: get_num_faces
        procedure, public, pass(self) :: get_num_points => get_num_interior_points
        procedure, public, pass(self) :: get_skewness
    end type type_interior_assembler

    interface
        ! ---- petscfe_interior ----

        !> Read the faces between two cells and the closures of both. \(O(N_F N_q N_{dof} n_c d)\) memory.
        !>
        !> Assumes what `type_volume_assembler%initialize` assumes, and that this rank
        !> holds both cells of every face it owns and of every face of a cell it owns.
        module subroutine initialize_interior_assembler(self, dm, ierr, aux_dm)
            implicit none (type, external)
            class(type_interior_assembler), intent(inout) :: self
            !> A DM whose elements and section are set up, as its C handle.
            type(c_ptr), intent(in) :: dm
            !> PETSc error code; zero on success.
            integer(c_int), intent(inout) :: ierr
            !> A DM of auxiliary fields over the same cells, as its C handle.
            type(c_ptr), intent(in), optional :: aux_dm
        end subroutine initialize_interior_assembler

        !> Forget the faces. Costs \(O(1)\).
        module subroutine destroy_interior_assembler(self)
            implicit none (type, external)
            class(type_interior_assembler), intent(inout) :: self
        end subroutine destroy_interior_assembler

        !> Add the residual of the faces this rank owns to a local vector.
        !>
        !> \(F_k\mathrel{+}=\sum_q w_q\det J_{e,q}\sum_i(\phi_{k,i}f_{0,i}+\nabla\phi_{k,i}\cdot\mathbf f_{1,i})\)
        !> over the closure dofs of both cells, the basis of a cell being zero in the
        !> other. A face with a point the physics refuses contributes NaN and `ok` is
        !> set false. PETSc failures return its code.
        module subroutine compute_interior_residual_terms(self, physics, local_x, local_f, ok, ierr, local_a)
            implicit none (type, external)
            class(type_interior_assembler), intent(in) :: self
            !> The integrands.
            class(abst_point_physics), intent(inout) :: physics
            !> Local state, with essential values inserted.
            type(c_ptr), intent(in) :: local_x
            !> Local residual the terms are added to.
            type(c_ptr), intent(in) :: local_f
            !> Set false when the physics refuses a point; left unchanged otherwise.
            logical, intent(inout) :: ok
            !> PETSc error code; zero on success.
            integer(c_int), intent(inout) :: ierr
            !> Local auxiliary vector of the auxiliary DM.
            type(c_ptr), intent(in), optional :: local_a
        end subroutine compute_interior_residual_terms

        !> Add the Jacobian of `compute_residual` to a matrix, unassembled.
        module subroutine compute_interior_jacobian_terms(self, physics, local_x, matrix, ok, ierr, local_a)
            implicit none (type, external)
            class(type_interior_assembler), intent(in) :: self
            !> The integrands.
            class(abst_point_physics), intent(inout) :: physics
            !> Local state, with essential values inserted.
            type(c_ptr), intent(in) :: local_x
            !> Matrix the terms are added to.
            type(c_ptr), intent(in) :: matrix
            !> Set false when the physics refuses a point; left unchanged otherwise.
            logical, intent(inout) :: ok
            !> PETSc error code; zero on success.
            integer(c_int), intent(inout) :: ierr
            !> Local auxiliary vector of the auxiliary DM.
            type(c_ptr), intent(in), optional :: local_a
        end subroutine compute_interior_jacobian_terms

        !> Add \(\int_e f_{0,i}(\mathbf x-\mathbf x_K)\) of every face to both its cells.
        !>
        !> With \(f_0\) the flux out of a cell, the sum over its faces is the integral
        !> of the flux over the cell, exactly for a flux that is constant.
        module subroutine add_interior_moments(self, physics, component, local_x, moments, ok, ierr, local_a)
            implicit none (type, external)
            class(type_interior_assembler), intent(in) :: self
            !> The integrands.
            class(abst_point_physics), intent(inout) :: physics
            !> The component \(i\), among those of one cell.
            integer(int32), intent(in) :: component
            !> Local state, with essential values inserted.
            type(c_ptr), intent(in) :: local_x
            !> The sums at (d, ordinal of the local cell).
            real(real64), intent(inout) :: moments(:, :)
            !> Set false when the physics refuses a point; left unchanged otherwise.
            logical, intent(inout) :: ok
            !> PETSc error code; zero on success.
            integer(c_int), intent(inout) :: ierr
            !> Local auxiliary vector of the auxiliary DM.
            type(c_ptr), intent(in), optional :: local_a
        end subroutine add_interior_moments

        !> Faces this rank holds. Costs \(O(1)\).
        module function get_num_faces(self) result(num_faces)
            implicit none (type, external)
            class(type_interior_assembler), intent(in) :: self
            integer(int32) :: num_faces
        end function get_num_faces

        !> Quadrature points per face. Costs \(O(1)\).
        module function get_num_interior_points(self) result(num_points)
            implicit none (type, external)
            class(type_interior_assembler), intent(in) :: self
            integer(int32) :: num_points
        end function get_num_interior_points

        !> The largest of one minus the cosine between a face's normal and the line between its cells' centroids.
        module function get_skewness(self) result(skewness)
            implicit none (type, external)
            class(type_interior_assembler), intent(in) :: self
            real(real64) :: skewness
        end function get_skewness
    end interface

contains

    ! ---- Default boundary integrands ----

    !> No boundary residual: a physics without boundary terms leaves \(f_0\) and \(f_1\) zero.
    subroutine compute_no_face_residual(self, boundary, x, normal, center, extent, u, u_x, a, f0, f1, ok)
        implicit none (type, external)
        class(abst_point_physics), intent(inout) :: self
        !> The caller's key of the boundary being integrated.
        integer(int32), intent(in) :: boundary
        !> Physical coordinates of the face point, size dim.
        real(real64), intent(in) :: x(:)
        !> Unit normal out of the domain, size dim.
        real(real64), intent(in) :: normal(:)
        !> Centroid of the face's cell, size dim, and its measure per measure of the face.
        real(real64), intent(in) :: center(:)
        real(real64), intent(in) :: extent
        !> Every field component at the point, size n.
        real(real64), intent(in) :: u(:)
        !> \(\partial_d u_j\) at (d, j), shape (dim, n).
        real(real64), intent(in) :: u_x(:, :)
        !> Every auxiliary component at the point; empty without an auxiliary DM.
        real(real64), intent(in) :: a(:)
        !> \(f_{0,i}\), size n; zero on entry.
        real(real64), intent(inout) :: f0(:)
        !> \(f_{1,di}\) at (d, i), shape (dim, n); zero on entry.
        real(real64), intent(inout) :: f1(:, :)
        !> Set false when the state cannot be evaluated; true on entry.
        logical, intent(inout) :: ok
    end subroutine compute_no_face_residual

    !> No boundary Jacobian: a physics without boundary terms leaves \(g_0\) to \(g_3\) zero.
    subroutine compute_no_face_jacobian(self, boundary, x, normal, center, extent, u, u_x, a, g0, g1, g2, g3, ok)
        implicit none (type, external)
        class(abst_point_physics), intent(inout) :: self
        !> The caller's key of the boundary being integrated.
        integer(int32), intent(in) :: boundary
        !> Physical coordinates of the face point, size dim.
        real(real64), intent(in) :: x(:)
        !> Unit normal out of the domain, size dim.
        real(real64), intent(in) :: normal(:)
        !> Centroid of the face's cell, size dim, and its measure per measure of the face.
        real(real64), intent(in) :: center(:)
        real(real64), intent(in) :: extent
        !> Every field component at the point, size n.
        real(real64), intent(in) :: u(:)
        !> \(\partial_d u_j\) at (d, j), shape (dim, n).
        real(real64), intent(in) :: u_x(:, :)
        !> Every auxiliary component at the point; empty without an auxiliary DM.
        real(real64), intent(in) :: a(:)
        !> \(g_{0,ij}\) at (i, j), shape (n, n); zero on entry.
        real(real64), intent(inout) :: g0(:, :)
        !> \(g_{1,dij}\) at (d, i, j), shape (dim, n, n); zero on entry.
        real(real64), intent(inout) :: g1(:, :, :)
        !> \(g_{2,eij}\) at (e, i, j), shape (dim, n, n); zero on entry.
        real(real64), intent(inout) :: g2(:, :, :)
        !> \(g_{3,edij}\) at (e, d, i, j), shape (dim, dim, n, n); zero on entry.
        real(real64), intent(inout) :: g3(:, :, :, :)
        !> Set false when the state cannot be evaluated; true on entry.
        logical, intent(inout) :: ok
    end subroutine compute_no_face_jacobian

    !> No residual between cells: a physics whose fields need none leaves \(f_0\) and \(f_1\) zero.
    subroutine compute_no_interior_residual(self, face, point, x, normal, centers, extent, u, u_x, a, f0, f1, ok)
        implicit none (type, external)
        class(abst_point_physics), intent(inout) :: self
        !> Ordinals of the face among the local ones and of the point in it, from 1.
        integer(int32), intent(in) :: face
        integer(int32), intent(in) :: point
        !> Physical coordinates of the face point, size dim.
        real(real64), intent(in) :: x(:)
        !> Unit normal out of the first cell, size dim.
        real(real64), intent(in) :: normal(:)
        !> Centroids of the two cells at (d, side), and their mean measure per measure of the face.
        real(real64), intent(in) :: centers(:, :)
        real(real64), intent(in) :: extent
        !> Every field component at the point, those of the first cell and then those of the second, size 2n.
        real(real64), intent(in) :: u(:)
        !> \(\partial_d u_j\) at (d, j), shape (dim, 2n).
        real(real64), intent(in) :: u_x(:, :)
        !> Every auxiliary component at the point, of the first cell and then of the second.
        real(real64), intent(in) :: a(:)
        !> \(f_{0,i}\), size 2n; zero on entry.
        real(real64), intent(inout) :: f0(:)
        !> \(f_{1,di}\) at (d, i), shape (dim, 2n); zero on entry.
        real(real64), intent(inout) :: f1(:, :)
        !> Set false when the state cannot be evaluated; true on entry.
        logical, intent(inout) :: ok
    end subroutine compute_no_interior_residual

    !> No Jacobian between cells: a physics whose fields need none leaves \(g_0\) to \(g_3\) zero.
    subroutine compute_no_interior_jacobian(self, face, point, x, normal, centers, extent, u, u_x, a, g0, g1, g2, g3, ok)
        implicit none (type, external)
        class(abst_point_physics), intent(inout) :: self
        !> Ordinals of the face among the local ones and of the point in it, from 1.
        integer(int32), intent(in) :: face
        integer(int32), intent(in) :: point
        !> Physical coordinates of the face point, size dim.
        real(real64), intent(in) :: x(:)
        !> Unit normal out of the first cell, size dim.
        real(real64), intent(in) :: normal(:)
        !> Centroids of the two cells at (d, side), and their mean measure per measure of the face.
        real(real64), intent(in) :: centers(:, :)
        real(real64), intent(in) :: extent
        !> Every field component at the point, those of the first cell and then those of the second, size 2n.
        real(real64), intent(in) :: u(:)
        !> \(\partial_d u_j\) at (d, j), shape (dim, 2n).
        real(real64), intent(in) :: u_x(:, :)
        !> Every auxiliary component at the point, of the first cell and then of the second.
        real(real64), intent(in) :: a(:)
        !> \(g_{0,ij}\) at (i, j), shape (2n, 2n); zero on entry.
        real(real64), intent(inout) :: g0(:, :)
        !> \(g_{1,dij}\) at (d, i, j), shape (dim, 2n, 2n); zero on entry.
        real(real64), intent(inout) :: g1(:, :, :)
        !> \(g_{2,eij}\) at (e, i, j), shape (dim, 2n, 2n); zero on entry.
        real(real64), intent(inout) :: g2(:, :, :)
        !> \(g_{3,edij}\) at (e, d, i, j), shape (dim, dim, 2n, 2n); zero on entry.
        real(real64), intent(inout) :: g3(:, :, :, :)
        !> Set false when the state cannot be evaluated; true on entry.
        logical, intent(inout) :: ok
    end subroutine compute_no_interior_jacobian

    !> No cell residual: a physics of integrands alone adds nothing to the element.
    subroutine add_no_cell_residual(self, cell, coefficients, values, gradients, measures, element, ok)
        implicit none (type, external)
        class(abst_point_physics), intent(inout) :: self
        !> Ordinal of the cell among the local ones, from 1.
        integer(int32), intent(in) :: cell
        !> Closure coefficients of the state, size num_dofs.
        real(real64), intent(in) :: coefficients(:)
        !> The cell's basis at its quadrature points, as the integrands see it: values at (c, k, q),
        !> \(\partial\phi/\partial x_d\) at (d, c, k, q), and \(w_q\det J_q\) at q.
        real(real64), intent(in) :: values(:, :, :)
        real(real64), intent(in) :: gradients(:, :, :, :)
        real(real64), intent(in) :: measures(:)
        !> Element vector, size num_dofs.
        real(real64), intent(inout) :: element(:)
        !> Set false when the state cannot be evaluated; true on entry.
        logical, intent(inout) :: ok
    end subroutine add_no_cell_residual

    !> No cell Jacobian: a physics of integrands alone adds nothing to the element.
    subroutine add_no_cell_jacobian(self, cell, coefficients, values, gradients, measures, element, ok)
        implicit none (type, external)
        class(abst_point_physics), intent(inout) :: self
        !> Ordinal of the cell among the local ones, from 1.
        integer(int32), intent(in) :: cell
        !> Closure coefficients of the state, size num_dofs.
        real(real64), intent(in) :: coefficients(:)
        !> The cell's basis at its quadrature points, as `add_cell_residual` has it.
        real(real64), intent(in) :: values(:, :, :)
        real(real64), intent(in) :: gradients(:, :, :, :)
        real(real64), intent(in) :: measures(:)
        !> Element matrix, row k and column l at (k - 1) N + l.
        real(real64), intent(inout) :: element(:)
        !> Set false when the state cannot be evaluated; true on entry.
        logical, intent(inout) :: ok
    end subroutine add_no_cell_jacobian

    !> No vertex residual: a physics that integrates nothing at the vertices leaves \(f_0\) and \(f_1\) zero.
    subroutine compute_no_vertex_residual(self, cell, point, x, u, u_x, a, f0, f1, ok)
        implicit none (type, external)
        class(abst_point_physics), intent(inout) :: self
        !> Ordinal of the cell among the local cells, and of the point in it after its quadrature points, from 1.
        integer(int32), intent(in) :: cell
        integer(int32), intent(in) :: point
        !> Physical coordinates of the vertex, size dim.
        real(real64), intent(in) :: x(:)
        !> Every field component at the vertex, field by field, size n.
        real(real64), intent(in) :: u(:)
        !> \(\partial_d u_j\) at (d, j), shape (dim, n).
        real(real64), intent(in) :: u_x(:, :)
        !> Every auxiliary component at the vertex, field by field.
        real(real64), intent(in) :: a(:)
        !> \(f_{0,i}\), size n; zero on entry.
        real(real64), intent(inout) :: f0(:)
        !> \(f_{1,di}\) at (d, i), shape (dim, n); zero on entry.
        real(real64), intent(inout) :: f1(:, :)
        !> Set false when the state cannot be evaluated; true on entry.
        logical, intent(inout) :: ok
    end subroutine compute_no_vertex_residual

    !> No vertex Jacobian: a physics that integrates nothing at the vertices leaves \(g_0\) to \(g_3\) zero.
    subroutine compute_no_vertex_jacobian(self, cell, point, x, u, u_x, a, g0, g1, g2, g3, ok)
        implicit none (type, external)
        class(abst_point_physics), intent(inout) :: self
        !> Ordinal of the cell among the local cells, and of the point in it after its quadrature points, from 1.
        integer(int32), intent(in) :: cell
        integer(int32), intent(in) :: point
        !> Physical coordinates of the vertex, size dim.
        real(real64), intent(in) :: x(:)
        !> Every field component at the vertex, field by field, size n.
        real(real64), intent(in) :: u(:)
        !> \(\partial_d u_j\) at (d, j), shape (dim, n).
        real(real64), intent(in) :: u_x(:, :)
        !> Every auxiliary component at the vertex, field by field.
        real(real64), intent(in) :: a(:)
        !> \(g_{0,ij}\) at (i, j), shape (n, n); zero on entry.
        real(real64), intent(inout) :: g0(:, :)
        !> \(g_{1,dij}\) at (d, i, j), shape (dim, n, n); zero on entry.
        real(real64), intent(inout) :: g1(:, :, :)
        !> \(g_{2,eij}\) at (e, i, j), shape (dim, n, n); zero on entry.
        real(real64), intent(inout) :: g2(:, :, :)
        !> \(g_{3,edij}\) at (e, d, i, j), shape (dim, dim, n, n); zero on entry.
        real(real64), intent(inout) :: g3(:, :, :, :)
        !> Set false when the state cannot be evaluated; true on entry.
        logical, intent(inout) :: ok
    end subroutine compute_no_vertex_jacobian

    ! ---- Lifecycle ----

    !> Read the closure layouts of the DM, and of the auxiliary DM when given, and the cells this rank owns.
    !>
    !> Assumes every field is a PetscFE and that all of one shape, auxiliary
    !> fields included, hold one quadrature, as `type_petscfe_space` arranges, and
    !> that the mesh does not move afterwards. Costs
    !> \(O(N_K N_q N_{dof} n_c d)\) memory and work for \(N_K\) cells.
    !>
    !> Returns PETSc's error code when PETSc fails or the layout is not one the
    !> assembly supports.
    subroutine initialize_volume_assembler(self, dm, ierr, aux_dm, vertices)
        implicit none (type, external)
        class(type_volume_assembler), intent(inout) :: self
        !> A DM whose elements and section are set up, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr
        !> A DM of auxiliary fields over the same cells, as its C handle.
        type(c_ptr), intent(in), optional :: aux_dm
        !> Whether a cell's vertices follow its quadrature points as points of their own; not when absent.
        logical, intent(in), optional :: vertices

        integer(c_int), allocatable :: local_cells(:), cells(:), shapes(:)
        logical, allocatable :: owned(:)
        integer(c_int) :: c_start, c_end
        integer(int32) :: b, e

        call self%destroy()
        self%has_aux = present(aux_dm)
        call read_layouts(dm, self%dim, self%blocks, ierr, aux_dm)
        if (ierr == 0) call PETSCFE_ASSEMBLY%get_cells(dm, c_start, c_end, ierr)
        if (ierr /= 0) return
        if (present(vertices)) then
            if (vertices) call append_vertices(self%blocks, ierr)
        end if
        allocate (local_cells, source=[(int(e, c_int), e=c_start, c_end - 1)])
        ! Where the mesh overlaps, a cell is integrated by the rank that owns it.
        call PETSCFE_ASSEMBLY%get_owned(dm, local_cells, owned, ierr)
        if (ierr /= 0) return
        allocate (cells, source=pack(local_cells, owned))
        allocate (shapes(size(cells)))
        call PETSCFE_ASSEMBLY%get_cell_shapes(dm, cells, shapes, ierr)
        do b = 1, size(self%blocks, kind=int32)
            if (ierr /= 0) return
            call read_elements(dm, self%dim, c_start, self%blocks(b), pack(cells, shapes == self%blocks(b)%shape), ierr, aux_dm)
        end do
    end subroutine initialize_volume_assembler

    !> Forget the layouts and the cells. Costs \(O(1)\).
    subroutine destroy_volume_assembler(self)
        implicit none (type, external)
        class(type_volume_assembler), intent(inout) :: self

        if (allocated(self%blocks)) deallocate (self%blocks)
        self%has_aux = .false.
        self%dim = 0
    end subroutine destroy_volume_assembler

    !> Read the face layouts of the DM, and of the auxiliary DM when given.
    !>
    !> Assumes what `type_volume_assembler%initialize` assumes; the face
    !> quadrature is the one the fields of a shape share. Costs \(O(N_{dof})\).
    subroutine initialize_face_assembler(self, dm, ierr, aux_dm)
        implicit none (type, external)
        class(type_face_assembler), intent(inout) :: self
        !> A DM whose elements and section are set up, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr
        !> A DM of auxiliary fields over the same cells, as its C handle.
        type(c_ptr), intent(in), optional :: aux_dm

        integer(c_int) :: num_points, aux_points
        integer(int32) :: b

        call self%destroy()
        self%dm = dm
        self%has_aux = present(aux_dm)
        if (present(aux_dm)) self%aux_dm = aux_dm
        allocate (self%sets(0))
        call read_layouts(dm, self%dim, self%layouts, ierr, aux_dm)
        if (ierr /= 0) return
        do b = 1, size(self%layouts, kind=int32)
            num_points = 0
            call PETSCFE_ASSEMBLY%get_face_sizes(dm, self%layouts(b)%shape, num_points, ierr)
            if (ierr == 0 .and. present(aux_dm)) then
                call PETSCFE_ASSEMBLY%get_face_sizes(aux_dm, self%layouts(b)%shape, aux_points, ierr)
                if (ierr == 0 .and. aux_points /= num_points) then
                    error stop "The auxiliary DM is not integrated with the state's face quadrature"
                end if
            end if
            if (ierr /= 0) return
            self%layouts(b)%num_points = num_points
        end do
    end subroutine initialize_face_assembler

    !> Forget the layouts and the faces. Costs \(O(1)\).
    subroutine destroy_face_assembler(self)
        implicit none (type, external)
        class(type_face_assembler), intent(inout) :: self

        if (allocated(self%layouts)) deallocate (self%layouts)
        if (allocated(self%sets)) deallocate (self%sets)
        self%has_aux = .false.
        self%dm = c_null_ptr
        self%aux_dm = c_null_ptr
        self%dim = 0
    end subroutine destroy_face_assembler

    ! ---- Algorithm / Operation ----

    !> Add the volume residual of a physics to a local vector.
    !>
    !> For every local cell and every closure dof \(k\),
    !> \[
    !>   F_k \mathrel{+}= \sum_q w_q \det J_q \sum_i
    !>   \bigl(\phi_{k,i}f_{0,i}+\nabla\phi_{k,i}\cdot\mathbf f_{1,i}\bigr)(x_q),
    !> \]
    !> and whatever the physics adds to the cell as a whole, from its basis at the
    !> quadrature points, after its points. Assumes `local_a` is given exactly when
    !> `initialize` had an auxiliary DM. The physics is asked exactly once per
    !> quadrature point, and per vertex where `initialize` counted them, whose \(w_q\)
    !> is an equal share of the reference cell. Costs
    !> \(O(N_K N_q N_{dof} n_c d)\) work for \(N_K\) cells.
    !>
    !> A cell with a point the physics refuses contributes NaN, so the residual
    !> norm refuses the step, and `ok` is set false. PETSc failures return its code.
    subroutine compute_volume_residual(self, physics, local_x, local_f, ok, ierr, local_a)
        implicit none (type, external)
        class(type_volume_assembler), intent(in) :: self
        !> The integrands.
        class(abst_point_physics), intent(inout) :: physics
        !> Local state, with essential values inserted.
        type(c_ptr), intent(in) :: local_x
        !> Local residual the volume terms are added to.
        type(c_ptr), intent(in) :: local_f
        !> Set false when the physics refuses a point; left unchanged otherwise.
        logical, intent(inout) :: ok
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr
        !> Local auxiliary vector of the auxiliary DM.
        type(c_ptr), intent(in), optional :: local_a

        real(c_double), pointer, contiguous :: x(:), f(:), a_values(:)
        type(c_ptr) :: x_handle, f_handle, a_handle
        integer(int32) :: b

        call check_aux(self%has_aux, present(local_a))
        call open_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
        if (ierr /= 0) return
        call PETSCFE_ASSEMBLY%open(local_f, f_handle, f, ierr)
        if (ierr /= 0) return
        do b = 1, size(self%blocks, kind=int32)
            call add_cells_residual(self%blocks(b), self%dim, physics, x, a_values, f, ok)
        end do
        call PETSCFE_ASSEMBLY%close(local_f, f_handle, f, ierr)
        if (ierr == 0) call close_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
    end subroutine compute_volume_residual

    !> Add the residual of the cells of one shape.
    subroutine add_cells_residual(block, dim, physics, x, a_values, f, ok)
        implicit none (type, external)
        type(type_element_block), intent(in) :: block
        integer(int32), intent(in) :: dim
        class(abst_point_physics), intent(inout) :: physics
        real(c_double), intent(in), contiguous :: x(:)
        real(c_double), pointer, contiguous, intent(in) :: a_values(:)
        real(c_double), intent(inout), contiguous :: f(:)
        logical, intent(inout) :: ok

        real(real64) :: coefficients(block%state%num_dofs), aux_coefficients(block%aux%num_dofs), element(block%state%num_dofs)
        real(real64) :: u(block%state%num_components), u_x(dim, block%state%num_components)
        real(real64) :: a(block%aux%num_components)
        real(real64) :: f0(block%state%num_components), f1(dim, block%state%num_components)
        integer(int32) :: e, q, cell
        logical :: cell_ok, point_ok

        associate (cells => block%elements)
            do e = 1, cells%num_elements
                cell = cells%ordinals(e)
                coefficients = cells%signs(:, e)*x(cells%dofs(:, e))
                if (block%aux%num_dofs > 0) aux_coefficients = cells%aux_signs(:, e)*a_values(cells%aux_dofs(:, e))
                element(:) = 0.0_real64
                cell_ok = .true.
                do q = 1, block%num_points
                    call interpolate_state(block%state, coefficients, cells%values(:, :, q, e), &
                                           cells%gradients(:, :, :, q, e), u, u_x)
                    call interpolate_aux(block%aux, aux_coefficients, cells, q, e, a)
                    f0(:) = 0.0_real64
                    f1(:, :) = 0.0_real64
                    point_ok = .true.
                    if (q > block%num_points - block%num_vertices) then
                        call physics%compute_vertex_residual(cell, q, cells%coordinates(:, q, e), u, u_x, a, f0, f1, point_ok)
                    else
                        call physics%compute_point_residual(cell, q, cells%coordinates(:, q, e), u, u_x, a, f0, f1, point_ok)
                    end if
                    cell_ok = cell_ok .and. point_ok
                    call add_point_residual(block%state, cells%values(:, :, q, e), cells%gradients(:, :, :, q, e), &
                                            cells%measure(q, e), f0, f1, element)
                end do
                point_ok = .true.
                associate (q_end => block%num_points - block%num_vertices)
                    call physics%add_cell_residual(cell, coefficients, cells%values(:, :, :q_end, e), &
                                                   cells%gradients(:, :, :, :q_end, e), cells%measure(:q_end, e), element, point_ok)
                end associate
                if (.not. (cell_ok .and. point_ok)) then
                    element(:) = ieee_value(1.0_real64, ieee_quiet_nan)
                    ok = .false.
                end if
                call scatter_element(cells%dofs(:, e), cells%signs(:, e), element, f)
            end do
        end associate
    end subroutine add_cells_residual

    !> Add the volume Jacobian of a physics to a matrix, and assemble it.
    !>
    !> For test dof \(k\) and trial dof \(l\),
    !> \[
    !>   A_{kl} \mathrel{+}= \sum_q w_q \det J_q \sum_{i,j}\bigl(
    !>   \phi_{k,i}g_{0,ij}\phi_{l,j}+\phi_{k,i}\,\mathbf g_{1,ij}\cdot\nabla\phi_{l,j}
    !>   +\nabla\phi_{k,i}\cdot\mathbf g_{2,ij}\,\phi_{l,j}
    !>   +\nabla\phi_{k,i}\cdot\mathsf g_{3,ij}\nabla\phi_{l,j}\bigr)(x_q),
    !> \]
    !> and whatever the physics adds to the cell as a whole. Assumes what
    !> `compute_residual` assumes and that the matrix comes from DMCreateMatrix on
    !> the DM. The physics is asked exactly once per quadrature point and vertex. Costs
    !> \(O(N_K N_q (N_{dof}^2 n_c d + N_{dof} n_c n d^2))\) work and
    !> \(O(N_{dof}^2 + n^2 d^2)\) memory.
    !>
    !> A cell with a point the physics refuses contributes NaN and `ok` is set
    !> false. PETSc failures return its code.
    subroutine compute_volume_jacobian(self, physics, local_x, matrix, ok, ierr, local_a)
        implicit none (type, external)
        class(type_volume_assembler), intent(in) :: self
        !> The integrands.
        class(abst_point_physics), intent(inout) :: physics
        !> Local state, with essential values inserted.
        type(c_ptr), intent(in) :: local_x
        !> Matrix the volume terms are added to; assembled on return.
        type(c_ptr), intent(in) :: matrix
        !> Set false when the physics refuses a point; left unchanged otherwise.
        logical, intent(inout) :: ok
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr
        !> Local auxiliary vector of the auxiliary DM.
        type(c_ptr), intent(in), optional :: local_a

        real(c_double), pointer, contiguous :: x(:), a_values(:)
        type(c_ptr) :: x_handle, a_handle
        integer(int32) :: b

        call check_aux(self%has_aux, present(local_a))
        call open_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
        do b = 1, size(self%blocks, kind=int32)
            if (ierr /= 0) return
            call add_cells_jacobian(self%blocks(b), self%dim, physics, x, a_values, matrix, ok, ierr)
        end do
        if (ierr == 0) call close_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
        if (ierr == 0) call PETSCFE_ASSEMBLY%finish_matrix(matrix, ierr)
    end subroutine compute_volume_jacobian

    !> Add the Jacobian of the cells of one shape, unassembled.
    subroutine add_cells_jacobian(block, dim, physics, x, a_values, matrix, ok, ierr)
        implicit none (type, external)
        type(type_element_block), intent(in) :: block
        integer(int32), intent(in) :: dim
        class(abst_point_physics), intent(inout) :: physics
        real(c_double), intent(in), contiguous :: x(:)
        real(c_double), pointer, contiguous, intent(in) :: a_values(:)
        type(c_ptr), intent(in) :: matrix
        logical, intent(inout) :: ok
        integer(c_int), intent(inout) :: ierr

        real(real64) :: coefficients(block%state%num_dofs), aux_coefficients(block%aux%num_dofs)
        real(real64) :: u(block%state%num_components), u_x(dim, block%state%num_components)
        real(real64) :: a(block%aux%num_components)
        real(real64), allocatable :: g0(:, :), g1(:, :, :), g2(:, :, :), g3(:, :, :, :), element(:)
        integer(int32) :: e, q, n, cell
        logical :: cell_ok, point_ok

        n = block%state%num_components
        allocate (g0(n, n), g1(dim, n, n), g2(dim, n, n), g3(dim, dim, n, n))
        allocate (element(block%state%num_dofs*block%state%num_dofs))
        associate (cells => block%elements)
            do e = 1, cells%num_elements
                cell = cells%ordinals(e)
                coefficients = cells%signs(:, e)*x(cells%dofs(:, e))
                if (block%aux%num_dofs > 0) aux_coefficients = cells%aux_signs(:, e)*a_values(cells%aux_dofs(:, e))
                element(:) = 0.0_real64
                cell_ok = .true.
                do q = 1, block%num_points
                    call interpolate_state(block%state, coefficients, cells%values(:, :, q, e), &
                                           cells%gradients(:, :, :, q, e), u, u_x)
                    call interpolate_aux(block%aux, aux_coefficients, cells, q, e, a)
                    g0(:, :) = 0.0_real64
                    g1(:, :, :) = 0.0_real64
                    g2(:, :, :) = 0.0_real64
                    g3(:, :, :, :) = 0.0_real64
                    point_ok = .true.
                    if (q > block%num_points - block%num_vertices) then
                        call physics%compute_vertex_jacobian(cell, q, cells%coordinates(:, q, e), u, u_x, a, g0, g1, g2, g3, &
                                                             point_ok)
                    else
                        call physics%compute_point_jacobian(cell, q, cells%coordinates(:, q, e), u, u_x, a, g0, g1, g2, g3, &
                                                            point_ok)
                    end if
                    cell_ok = cell_ok .and. point_ok
                    call add_point_jacobian(block%state, dim, cells%values(:, :, q, e), cells%gradients(:, :, :, q, e), &
                                            cells%measure(q, e), g0, g1, g2, g3, element)
                end do
                point_ok = .true.
                associate (q_end => block%num_points - block%num_vertices)
                    call physics%add_cell_jacobian(cell, coefficients, cells%values(:, :, :q_end, e), &
                                                   cells%gradients(:, :, :, :q_end, e), cells%measure(:q_end, e), element, point_ok)
                end associate
                if (.not. (cell_ok .and. point_ok)) then
                    element(:) = ieee_value(1.0_real64, ieee_quiet_nan)
                    ok = .false.
                end if
                call orient_matrix(cells%signs(:, e), element)
                call PETSCFE_ASSEMBLY%add_matrix(matrix, cells%rows(:, e), element, ierr)
                if (ierr /= 0) return
            end do
        end associate
    end subroutine add_cells_jacobian

    !> Add the boundary residual of a physics on the faces of one label value.
    !>
    !> For every face \(e\) of the value, with \(K\) its cell, and every closure
    !> dof \(k\) of \(K\),
    !> \[
    !>   F_k \mathrel{+}= \sum_q w_q \det J_{e,q} \sum_i \bigl(\phi_{k,i}f^\partial_{0,i}
    !>   +\nabla\phi_{k,i}\cdot\mathbf f^\partial_{1,i}\bigr)(x_q,\mathbf n).
    !> \]
    !> The physics is asked once per face point with `boundary` as its key.
    !> Assumes what the volume assembly assumes. Costs \(O(N_F N_q N_{dof} n_c d)\)
    !> for the \(N_F\) faces of the value, which are read from PETSc the first time.
    !>
    !> A face with a point the physics refuses contributes NaN and `ok` is set
    !> false. PETSc failures return its code.
    subroutine compute_face_residual_terms(self, physics, boundary, label_name, label_value, local_x, local_f, ok, ierr, local_a)
        implicit none (type, external)
        class(type_face_assembler), intent(inout) :: self
        !> The integrands.
        class(abst_point_physics), intent(inout) :: physics
        !> The key the physics is asked with.
        integer(int32), intent(in) :: boundary
        !> Label whose value selects the faces.
        character(len=*), intent(in) :: label_name
        !> Label value of the faces.
        integer(int32), intent(in) :: label_value
        !> Local state, with essential values inserted.
        type(c_ptr), intent(in) :: local_x
        !> Local residual the boundary terms are added to.
        type(c_ptr), intent(in) :: local_f
        !> Set false when the physics refuses a point; left unchanged otherwise.
        logical, intent(inout) :: ok
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr
        !> Local auxiliary vector of the auxiliary DM.
        type(c_ptr), intent(in), optional :: local_a

        real(c_double), pointer, contiguous :: x(:), f(:), a_values(:)
        type(c_ptr) :: x_handle, f_handle, a_handle
        integer(int32) :: b, s

        call check_aux(self%has_aux, present(local_a))
        call self%find_set(label_name, label_value, s, ierr)
        if (ierr /= 0) return
        call open_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
        if (ierr /= 0) return
        call PETSCFE_ASSEMBLY%open(local_f, f_handle, f, ierr)
        if (ierr /= 0) return
        do b = 1, size(self%sets(s)%blocks, kind=int32)
            call add_faces_residual(self%sets(s)%blocks(b), self%dim, physics, boundary, x, a_values, f, ok)
        end do
        call PETSCFE_ASSEMBLY%close(local_f, f_handle, f, ierr)
        if (ierr == 0) call close_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
    end subroutine compute_face_residual_terms

    !> Add the residual of the faces whose cells have one shape.
    subroutine add_faces_residual(block, dim, physics, boundary, x, a_values, f, ok)
        implicit none (type, external)
        type(type_element_block), intent(in) :: block
        integer(int32), intent(in) :: dim
        class(abst_point_physics), intent(inout) :: physics
        integer(int32), intent(in) :: boundary
        real(c_double), intent(in), contiguous :: x(:)
        real(c_double), pointer, contiguous, intent(in) :: a_values(:)
        real(c_double), intent(inout), contiguous :: f(:)
        logical, intent(inout) :: ok

        real(real64) :: coefficients(block%state%num_dofs), aux_coefficients(block%aux%num_dofs), element(block%state%num_dofs)
        real(real64) :: u(block%state%num_components), u_x(dim, block%state%num_components)
        real(real64) :: a(block%aux%num_components)
        real(real64) :: f0(block%state%num_components), f1(dim, block%state%num_components)
        integer(int32) :: e, q
        logical :: face_ok

        associate (faces => block%elements)
            do e = 1, faces%num_elements
                if (.not. faces%assembled(e)) cycle
                coefficients = faces%signs(:, e)*x(faces%dofs(:, e))
                if (block%aux%num_dofs > 0) aux_coefficients = faces%aux_signs(:, e)*a_values(faces%aux_dofs(:, e))
                element(:) = 0.0_real64
                face_ok = .true.
                do q = 1, block%num_points
                    call interpolate_state(block%state, coefficients, faces%values(:, :, q, e), &
                                           faces%gradients(:, :, :, q, e), u, u_x)
                    call interpolate_aux(block%aux, aux_coefficients, faces, q, e, a)
                    call ask_face_residual(faces, physics, boundary, q, e, u, u_x, a, f0, f1, face_ok)
                    call add_point_residual(block%state, faces%values(:, :, q, e), faces%gradients(:, :, :, q, e), &
                                            faces%measure(q, e), f0, f1, element)
                end do
                if (.not. face_ok) then
                    element(:) = ieee_value(1.0_real64, ieee_quiet_nan)
                    ok = .false.
                end if
                call scatter_element(faces%dofs(:, e), faces%signs(:, e), element, f)
            end do
        end associate
    end subroutine add_faces_residual

    !> Ask the physics for the residual integrands of one face point, of the boundary or between two cells.
    subroutine ask_face_residual(faces, physics, boundary, q, e, u, u_x, a, f0, f1, ok)
        implicit none (type, external)
        type(type_element_table), intent(in) :: faces
        class(abst_point_physics), intent(inout) :: physics
        integer(int32), intent(in) :: boundary
        integer(int32), intent(in) :: q
        integer(int32), intent(in) :: e
        real(real64), intent(in), contiguous :: u(:)
        real(real64), intent(in), contiguous :: u_x(:, :)
        real(real64), intent(in), contiguous :: a(:)
        real(real64), intent(inout), contiguous :: f0(:)
        real(real64), intent(inout), contiguous :: f1(:, :)
        !> Left false where it is.
        logical, intent(inout) :: ok

        logical :: point_ok

        f0(:) = 0.0_real64
        f1(:, :) = 0.0_real64
        point_ok = .true.
        if (size(faces%centers, 2) == 2) then
            call physics%compute_interior_residual(faces%ordinals(e), q, faces%coordinates(:, q, e), faces%normals(:, q, e), &
                                                   faces%centers(:, :, e), faces%extents(e), u, u_x, a, f0, f1, point_ok)
        else
            call physics%compute_face_residual(boundary, faces%coordinates(:, q, e), faces%normals(:, q, e), &
                                               faces%centers(:, 1, e), faces%extents(e), u, u_x, a, f0, f1, point_ok)
        end if
        ok = ok .and. point_ok
    end subroutine ask_face_residual

    !> Add \(\int_e f_{0,i}(\mathbf x-\mathbf x_K)\) of every face of a block to its cells.
    subroutine add_faces_moments(block, dim, physics, boundary, component, x, a_values, moments, ok)
        implicit none (type, external)
        type(type_element_block), intent(in) :: block
        integer(int32), intent(in) :: dim
        class(abst_point_physics), intent(inout) :: physics
        integer(int32), intent(in) :: boundary
        integer(int32), intent(in) :: component
        real(c_double), intent(in), contiguous :: x(:)
        real(c_double), pointer, contiguous, intent(in) :: a_values(:)
        real(real64), intent(inout) :: moments(:, :)
        logical, intent(inout) :: ok

        real(real64) :: coefficients(block%state%num_dofs), aux_coefficients(block%aux%num_dofs)
        real(real64) :: u(block%state%num_components), u_x(dim, block%state%num_components)
        real(real64) :: a(block%aux%num_components)
        real(real64) :: f0(block%state%num_components), f1(dim, block%state%num_components)
        integer(int32) :: e, q, side, i, cell

        associate (faces => block%elements)
            do e = 1, faces%num_elements
                coefficients = faces%signs(:, e)*x(faces%dofs(:, e))
                if (block%aux%num_dofs > 0) aux_coefficients = faces%aux_signs(:, e)*a_values(faces%aux_dofs(:, e))
                do q = 1, block%num_points
                    call interpolate_state(block%state, coefficients, faces%values(:, :, q, e), &
                                           faces%gradients(:, :, :, q, e), u, u_x)
                    call interpolate_aux(block%aux, aux_coefficients, faces, q, e, a)
                    call ask_face_residual(faces, physics, boundary, q, e, u, u_x, a, f0, f1, ok)
                    do side = 1, size(faces%centers, 2, kind=int32)
                        i = component + (side - 1)*(block%state%num_components/size(faces%centers, 2, kind=int32))
                        cell = faces%neighbors(side, e)
                        moments(:, cell) = moments(:, cell) &
                                           + faces%measure(q, e)*f0(i)*(faces%coordinates(:, q, e) - faces%centers(:, side, e))
                    end do
                end do
            end do
        end associate
    end subroutine add_faces_moments

    !> Add \(\int_e f_{0,i}(\mathbf x-\mathbf x_K)\) of every face of one label value to its cell.
    subroutine add_face_moments(self, physics, boundary, label_name, label_value, component, local_x, moments, ok, ierr, local_a)
        implicit none (type, external)
        class(type_face_assembler), intent(inout) :: self
        !> The integrands.
        class(abst_point_physics), intent(inout) :: physics
        !> The key the physics is asked with.
        integer(int32), intent(in) :: boundary
        !> Label whose value selects the faces.
        character(len=*), intent(in) :: label_name
        !> Label value of the faces.
        integer(int32), intent(in) :: label_value
        !> The component \(i\).
        integer(int32), intent(in) :: component
        !> Local state, with essential values inserted.
        type(c_ptr), intent(in) :: local_x
        !> The sums at (d, ordinal of the local cell).
        real(real64), intent(inout) :: moments(:, :)
        !> Set false when the physics refuses a point; left unchanged otherwise.
        logical, intent(inout) :: ok
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr
        !> Local auxiliary vector of the auxiliary DM.
        type(c_ptr), intent(in), optional :: local_a

        real(c_double), pointer, contiguous :: x(:), a_values(:)
        type(c_ptr) :: x_handle, a_handle
        integer(int32) :: b, s

        call check_aux(self%has_aux, present(local_a))
        call self%find_set(label_name, label_value, s, ierr)
        if (ierr /= 0) return
        call open_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
        if (ierr /= 0) return
        do b = 1, size(self%sets(s)%blocks, kind=int32)
            call add_faces_moments(self%sets(s)%blocks(b), self%dim, physics, boundary, component, x, a_values, moments, ok)
        end do
        call close_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
    end subroutine add_face_moments

    !> Add the boundary Jacobian of a physics on the faces of one label value.
    !>
    !> The integrals of `compute_volume_jacobian` over the faces of the value. The
    !> matrix is left unassembled: the volume Jacobian assembles it.
    !> Costs \(O(N_F N_q N_{dof}^2 n_c)\).
    !>
    !> A face with a point the physics refuses contributes NaN and `ok` is set
    !> false. PETSc failures return its code.
    subroutine compute_face_jacobian_terms(self, physics, boundary, label_name, label_value, local_x, matrix, ok, ierr, local_a)
        implicit none (type, external)
        class(type_face_assembler), intent(inout) :: self
        !> The integrands.
        class(abst_point_physics), intent(inout) :: physics
        !> The key the physics is asked with.
        integer(int32), intent(in) :: boundary
        !> Label whose value selects the faces.
        character(len=*), intent(in) :: label_name
        !> Label value of the faces.
        integer(int32), intent(in) :: label_value
        !> Local state, with essential values inserted.
        type(c_ptr), intent(in) :: local_x
        !> Matrix the boundary terms are added to.
        type(c_ptr), intent(in) :: matrix
        !> Set false when the physics refuses a point; left unchanged otherwise.
        logical, intent(inout) :: ok
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr
        !> Local auxiliary vector of the auxiliary DM.
        type(c_ptr), intent(in), optional :: local_a

        real(c_double), pointer, contiguous :: x(:), a_values(:)
        type(c_ptr) :: x_handle, a_handle
        integer(int32) :: b, s

        call check_aux(self%has_aux, present(local_a))
        call self%find_set(label_name, label_value, s, ierr)
        if (ierr /= 0) return
        call open_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
        do b = 1, size(self%sets(s)%blocks, kind=int32)
            if (ierr /= 0) return
            call add_faces_jacobian(self%sets(s)%blocks(b), self%dim, physics, boundary, x, a_values, matrix, ok, ierr)
        end do
        if (ierr == 0) call close_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
    end subroutine compute_face_jacobian_terms

    !> Add the Jacobian of the faces whose cells have one shape, unassembled.
    subroutine add_faces_jacobian(block, dim, physics, boundary, x, a_values, matrix, ok, ierr)
        implicit none (type, external)
        type(type_element_block), intent(in) :: block
        integer(int32), intent(in) :: dim
        class(abst_point_physics), intent(inout) :: physics
        integer(int32), intent(in) :: boundary
        real(c_double), intent(in), contiguous :: x(:)
        real(c_double), pointer, contiguous, intent(in) :: a_values(:)
        type(c_ptr), intent(in) :: matrix
        logical, intent(inout) :: ok
        integer(c_int), intent(inout) :: ierr

        real(real64) :: coefficients(block%state%num_dofs), aux_coefficients(block%aux%num_dofs)
        real(real64) :: u(block%state%num_components), u_x(dim, block%state%num_components)
        real(real64) :: a(block%aux%num_components)
        real(real64), allocatable :: g0(:, :), g1(:, :, :), g2(:, :, :), g3(:, :, :, :), element(:)
        integer(int32) :: e, q, n
        logical :: face_ok, point_ok

        n = block%state%num_components
        allocate (g0(n, n), g1(dim, n, n), g2(dim, n, n), g3(dim, dim, n, n))
        allocate (element(block%state%num_dofs*block%state%num_dofs))
        associate (faces => block%elements)
            do e = 1, faces%num_elements
                if (.not. faces%assembled(e)) cycle
                coefficients = faces%signs(:, e)*x(faces%dofs(:, e))
                if (block%aux%num_dofs > 0) aux_coefficients = faces%aux_signs(:, e)*a_values(faces%aux_dofs(:, e))
                element(:) = 0.0_real64
                face_ok = .true.
                do q = 1, block%num_points
                    call interpolate_state(block%state, coefficients, faces%values(:, :, q, e), &
                                           faces%gradients(:, :, :, q, e), u, u_x)
                    call interpolate_aux(block%aux, aux_coefficients, faces, q, e, a)
                    g0(:, :) = 0.0_real64
                    g1(:, :, :) = 0.0_real64
                    g2(:, :, :) = 0.0_real64
                    g3(:, :, :, :) = 0.0_real64
                    point_ok = .true.
                    if (size(faces%centers, 2) == 2) then
                        call physics%compute_interior_jacobian(faces%ordinals(e), q, faces%coordinates(:, q, e), &
                                                               faces%normals(:, q, e), faces%centers(:, :, e), &
                                                               faces%extents(e), u, u_x, a, g0, g1, g2, g3, point_ok)
                    else
                        call physics%compute_face_jacobian(boundary, faces%coordinates(:, q, e), faces%normals(:, q, e), &
                                                           faces%centers(:, 1, e), faces%extents(e), u, u_x, a, &
                                                           g0, g1, g2, g3, point_ok)
                    end if
                    face_ok = face_ok .and. point_ok
                    call add_point_jacobian(block%state, dim, faces%values(:, :, q, e), faces%gradients(:, :, :, q, e), &
                                            faces%measure(q, e), g0, g1, g2, g3, element)
                end do
                if (.not. face_ok) then
                    element(:) = ieee_value(1.0_real64, ieee_quiet_nan)
                    ok = .false.
                end if
                call orient_matrix(faces%signs(:, e), element)
                call PETSCFE_ASSEMBLY%add_matrix(matrix, faces%rows(:, e), element, ierr)
                if (ierr /= 0) return
            end do
        end associate
    end subroutine add_faces_jacobian

    !> The position of a label value's faces, read from PETSc when asked for first.
    subroutine find_set(self, label_name, label_value, position, ierr)
        implicit none (type, external)
        class(type_face_assembler), intent(inout) :: self
        character(len=*), intent(in) :: label_name
        integer(int32), intent(in) :: label_value
        integer(int32), intent(inout) :: position
        integer(c_int), intent(inout) :: ierr

        type(type_face_set), allocatable :: grown(:)
        integer(c_int), allocatable :: faces(:), cells(:), shapes(:)
        integer(c_int) :: c_start, c_end
        integer(int32) :: b, k

        if (.not. allocated(self%sets)) error stop "An assembler is used before it is initialised"
        ierr = 0
        do position = 1, size(self%sets, kind=int32)
            if (self%sets(position)%value == label_value .and. self%sets(position)%label == label_name) return
        end do
        allocate (grown(position))
        do k = 1, position - 1
            grown(k) = self%sets(k)
        end do
        allocate (grown(position)%label, source=label_name)
        grown(position)%value = label_value
        allocate (grown(position)%blocks, source=self%layouts)
        call PETSCFE_ASSEMBLY%get_label_faces(self%dm, label_name, int(label_value, c_int), faces, cells, ierr)
        if (ierr == 0) call PETSCFE_ASSEMBLY%get_cells(self%dm, c_start, c_end, ierr)
        if (ierr /= 0) return
        allocate (shapes(size(cells)))
        call PETSCFE_ASSEMBLY%get_cell_shapes(self%dm, cells, shapes, ierr)
        do b = 1, size(self%layouts, kind=int32)
            if (ierr /= 0) return
            associate (block => grown(position)%blocks(b))
                if (self%has_aux) then
                    call read_elements(self%dm, self%dim, c_start, block, pack(cells, shapes == block%shape), ierr, &
                                       self%aux_dm, pack(faces, shapes == block%shape))
                else
                    call read_elements(self%dm, self%dim, c_start, block, pack(cells, shapes == block%shape), ierr, &
                                       faces=pack(faces, shapes == block%shape))
                end if
                if (ierr == 0) call add_face_unknowns(self%dm, block, pack(faces, shapes == block%shape), ierr)
            end associate
        end do
        call move_alloc(grown, self%sets)
    end subroutine find_set

    ! ---- Helpers ----

    !> Append to the faces of a block the unknowns the face fields have on them.
    !>
    !> Each face field adds one component after those of the elements, so that a
    !> component is the same on every face, and its basis on a face is the Lagrange
    !> polynomials of the points its unknowns are the values at. Faces no face field
    !> holds are left as they are. Costs \(O(N_F N_q n)\) for \(n\) unknowns per face.
    subroutine add_face_unknowns(dm, block, faces, ierr)
        implicit none (type, external)
        type(c_ptr), intent(in) :: dm
        type(type_element_block), intent(inout) :: block
        !> PETSc point numbers of the block's faces.
        integer(c_int), intent(in), contiguous :: faces(:)
        integer(c_int), intent(inout) :: ierr

        integer(c_int) :: first, num_fields, field, count, num_corners, positions(MAX_FACE_UNKNOWNS), rows(MAX_FACE_UNKNOWNS)
        integer(c_int), allocatable :: counts(:)
        real(c_double) :: corners(size(block%elements%coordinates, 1), 4)
        integer(int32) :: e, q, k, base

        first = 0
        num_fields = 0
        call PETSCFE_ASSEMBLY%get_face_fields(dm, first, num_fields, ierr)
        if (ierr /= 0 .or. num_fields == 0 .or. size(faces) == 0) return
        allocate (counts(num_fields), source=0_c_int)
        do field = 1, num_fields
            call PETSCFE_ASSEMBLY%get_face_unknowns(dm, faces(1), first + field - 1_c_int, counts(field), positions, rows, &
                                                    num_corners, corners, ierr)
            if (ierr /= 0) return
        end do
        if (sum(counts) == 0) return
        base = block%state%num_dofs
        call grow_layout(block%state, counts)
        call grow_table(block%elements, block%state%num_dofs)
        associate (table => block%elements)
            do e = 1, table%num_elements
                k = base
                do field = 1, num_fields
                    if (counts(field) == 0) cycle
                    call PETSCFE_ASSEMBLY%get_face_unknowns(dm, faces(e), first + field - 1_c_int, count, positions, rows, &
                                                            num_corners, corners, ierr)
                    if (ierr /= 0) return
                    if (count /= counts(field)) error stop "A face field holds on some faces of a label value and not on others"
                    table%dofs(k + 1:k + count, e) = positions(1:count)
                    table%rows(k + 1:k + count, e) = rows(1:count)
                    do q = 1, table%num_points
                        table%values(1, k + 1:k + count, q, e) = lagrange_on_face(int(count, int32), &
                                                                                  corners(:, :num_corners), &
                                                                                  table%coordinates(:, q, e))
                    end do
                    k = k + count
                end do
            end do
        end associate
    end subroutine add_face_unknowns

    !> A closure layout with the unknowns of the face fields after its own: one component per field.
    pure subroutine grow_layout(layout, counts)
        implicit none (type, external)
        type(type_closure_layout), intent(inout) :: layout
        !> Unknowns of each face field on a face.
        integer(c_int), intent(in) :: counts(:)

        integer(int32), allocatable :: offsets(:), components(:)
        integer(int32) :: field, k

        allocate (offsets(layout%num_dofs + sum(counts)))
        allocate (components(layout%num_dofs + sum(counts)), source=1_int32)
        offsets(1:layout%num_dofs) = layout%dof_offset
        components(1:layout%num_dofs) = layout%dof_components
        k = layout%num_dofs
        do field = 1, size(counts, kind=int32)
            offsets(k + 1:k + counts(field)) = layout%num_components + field - 1_int32
            k = k + int(counts(field), int32)
        end do
        call move_alloc(offsets, layout%dof_offset)
        call move_alloc(components, layout%dof_components)
        layout%num_dofs = k
        layout%num_components = layout%num_components + size(counts, kind=int32)
        layout%max_components = max(layout%max_components, 1_int32)
    end subroutine grow_layout

    !> The arrays of a table, with room for more dofs per element: zero basis, unit signs.
    pure subroutine grow_table(table, num_dofs)
        implicit none (type, external)
        type(type_element_table), intent(inout) :: table
        integer(int32), intent(in) :: num_dofs

        real(real64), allocatable :: values(:, :, :, :), gradients(:, :, :, :, :), signs(:, :)
        integer(c_int), allocatable :: dofs(:, :), rows(:, :)
        integer(int32) :: n

        n = size(table%dofs, 1, kind=int32)
        allocate (values(size(table%values, 1), num_dofs, table%num_points, table%num_elements), source=0.0_real64)
        allocate (gradients(size(table%gradients, 1), size(table%gradients, 2), num_dofs, table%num_points, &
                            table%num_elements), source=0.0_real64)
        allocate (signs(num_dofs, table%num_elements), source=1.0_real64)
        allocate (dofs(num_dofs, table%num_elements), rows(num_dofs, table%num_elements), source=0_c_int)
        values(:, 1:n, :, :) = table%values
        gradients(:, :, 1:n, :, :) = table%gradients
        signs(1:n, :) = table%signs
        dofs(1:n, :) = table%dofs
        rows(1:n, :) = table%rows
        call move_alloc(values, table%values)
        call move_alloc(gradients, table%gradients)
        call move_alloc(signs, table%signs)
        call move_alloc(dofs, table%dofs)
        call move_alloc(rows, table%rows)
    end subroutine grow_table

    !> The Lagrange polynomials of the points spaced evenly on a face, at a point of it, or the one of its middle:
    !> `n` from the first corner of an edge to the second, those of a degree on a triangle, and on a quadrilateral the
    !> products of those along its first and its last side. A point of a face of a solid is given the coordinates its
    !> corners map from by least squares, so the cells of the face see one polynomial.
    pure function lagrange_on_face(n, corners, x) result(values)
        implicit none (type, external)
        integer(int32), intent(in) :: n
        !> The corners at (d, corner), in the order that goes round the face.
        real(c_double), intent(in) :: corners(:, :)
        real(real64), intent(in) :: x(:)
        real(real64) :: values(n)

        real(real64) :: along(2), step(2)
        real(real64), allocatable :: first(:), second(:)
        integer(int32) :: degree, iteration

        values = 1.0_real64
        if (n == 1) return
        select case (size(corners, 2))
        case (2)
            along(1) = dot_product(x - corners(:, 1), corners(:, 2) - corners(:, 1))/sum((corners(:, 2) - corners(:, 1))**2)
            values = lagrange_on_segment(n - 1_int32, along(1))
        case (3)
            degree = nint((sqrt(8.0_real64*real(n, real64) + 1.0_real64) - 3.0_real64)/2.0_real64, int32)
            along = solve_least_squares(corners(:, 2) - corners(:, 1), corners(:, 3) - corners(:, 1), x - corners(:, 1))
            values = lagrange_on_triangle(degree, [1.0_real64 - sum(along), along])
        case default
            ! The bilinear map of the corners, inverted by Gauss-Newton from the middle.
            along = 0.5_real64
            do iteration = 1, MAX_INVERSION_STEPS
                associate (twist => corners(:, 1) - corners(:, 2) + corners(:, 3) - corners(:, 4))
                    step = solve_least_squares(corners(:, 2) - corners(:, 1) + twist*along(2), &
                                               corners(:, 4) - corners(:, 1) + twist*along(1), &
                                               x - corners(:, 1) - (corners(:, 2) - corners(:, 1))*along(1) - &
                                               (corners(:, 4) - corners(:, 1))*along(2) - twist*along(1)*along(2))
                end associate
                along = along + step
                if (maxval(abs(step)) <= INVERSION_TOLERANCE) exit
            end do
            degree = nint(sqrt(real(n, real64)), int32) - 1_int32
            allocate (first, source=lagrange_on_segment(degree, along(1)))
            allocate (second, source=lagrange_on_segment(degree, along(2)))
            values = reshape(spread(first, 2, degree + 1)*spread(second, 1, degree + 1), [n])
        end select
    end function lagrange_on_face

    !> The Lagrange polynomials of the `degree + 1` points spaced evenly over [0, 1], at `along`.
    pure function lagrange_on_segment(degree, along) result(values)
        implicit none (type, external)
        integer(int32), intent(in) :: degree
        real(real64), intent(in) :: along
        real(real64) :: values(degree + 1)

        real(real64) :: nodes(degree + 1)
        integer(int32) :: j, m

        values = 1.0_real64
        nodes = [(real(j - 1, real64)/real(degree, real64), j=1, degree + 1)]
        do j = 1, degree + 1
            do m = 1, degree + 1
                if (m /= j) values(j) = values(j)*(along - nodes(m))/(nodes(j) - nodes(m))
            end do
        end do
    end function lagrange_on_segment

    !> The Lagrange polynomials of the points of a triangle whose barycentric coordinates are multiples of
    !> 1 / `degree`, at the point of barycentric coordinates `barycentric`.
    pure function lagrange_on_triangle(degree, barycentric) result(values)
        implicit none (type, external)
        integer(int32), intent(in) :: degree
        real(real64), intent(in) :: barycentric(3)
        real(real64) :: values((degree + 1)*(degree + 2)/2)

        integer(int32) :: i, j, c, m, node, multiples(3)

        node = 0
        do j = 0, degree
            do i = 0, degree - j
                node = node + 1
                multiples = [degree - i - j, i, j]
                values(node) = 1.0_real64
                ! Zero at every other point, which is fewer multiples along some coordinate.
                do c = 1, 3
                    do m = 0, multiples(c) - 1
                        values(node) = values(node)*(real(degree, real64)*barycentric(c) - real(m, real64))/ &
                                       real(multiples(c) - m, real64)
                    end do
                end do
            end do
        end do
    end function lagrange_on_triangle

    !> The coefficients of `u` and `v` that come closest to `r`.
    pure function solve_least_squares(u, v, r) result(coefficients)
        implicit none (type, external)
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: v(:)
        real(real64), intent(in) :: r(:)
        real(real64) :: coefficients(2)

        real(real64) :: uu, uv, vv

        uu = dot_product(u, u)
        uv = dot_product(u, v)
        vv = dot_product(v, v)
        coefficients = [vv*dot_product(u, r) - uv*dot_product(v, r), uu*dot_product(v, r) - uv*dot_product(u, r)]/ &
                       (uu*vv - uv**2)
    end function solve_least_squares

    !> Read the closure layout and the cell quadrature of every shape, with no elements.
    subroutine read_layouts(dm, dim, blocks, ierr, aux_dm)
        implicit none (type, external)
        type(c_ptr), intent(in) :: dm
        integer(int32), intent(inout) :: dim
        type(type_element_block), allocatable, intent(inout) :: blocks(:)
        integer(c_int), intent(inout) :: ierr
        type(c_ptr), intent(in), optional :: aux_dm

        integer(c_int), allocatable :: shapes(:)
        integer(int32) :: b, aux_dim, aux_points

        call PETSCFE_ASSEMBLY%get_shapes(dm, shapes, ierr)
        if (ierr /= 0) return
        allocate (blocks(size(shapes)))
        do b = 1, size(shapes, kind=int32)
            blocks(b)%shape = shapes(b)
            call read_layout(dm, shapes(b), dim, blocks(b)%num_points, blocks(b)%state, ierr)
            if (ierr /= 0) return
            if (.not. present(aux_dm)) cycle
            call read_layout(aux_dm, shapes(b), aux_dim, aux_points, blocks(b)%aux, ierr)
            if (ierr /= 0) return
            if (aux_dim /= dim .or. aux_points /= blocks(b)%num_points) then
                error stop "The auxiliary DM is not integrated with the state's quadrature"
            end if
        end do
    end subroutine read_layouts

    !> Count the vertices of every shape among its points, after its quadrature points.
    subroutine append_vertices(blocks, ierr)
        implicit none (type, external)
        type(type_element_block), intent(inout) :: blocks(:)
        integer(c_int), intent(inout) :: ierr

        integer(c_int) :: count
        integer(int32) :: b

        do b = 1, size(blocks, kind=int32)
            if (ierr /= 0) return
            call PETSCFE_ASSEMBLY%get_vertices(blocks(b)%shape, count, ierr)
            blocks(b)%num_vertices = count
            blocks(b)%num_points = blocks(b)%num_points + count
        end do
    end subroutine append_vertices

    !> Read the closure layout and quadrature size of one shape.
    subroutine read_layout(dm, shape, dim, num_points, layout, ierr)
        implicit none (type, external)
        type(c_ptr), intent(in) :: dm
        integer(c_int), intent(in) :: shape
        integer(int32), intent(inout) :: dim
        integer(int32), intent(inout) :: num_points
        type(type_closure_layout), intent(inout) :: layout
        integer(c_int), intent(inout) :: ierr

        call PETSCFE_ASSEMBLY%get_sizes(dm, shape, dim, num_points, layout%num_dofs, layout%num_components, &
                                        layout%max_components, ierr)
        if (ierr /= 0) return
        allocate (layout%dof_offset(layout%num_dofs), layout%dof_components(layout%num_dofs))
        call PETSCFE_ASSEMBLY%get_dofs(dm, shape, layout%dof_offset, layout%dof_components, ierr)
    end subroutine read_layout

    !> Stop when the auxiliary arguments do not match the layouts the assembler read.
    subroutine check_aux(has_aux, given)
        implicit none (type, external)
        logical, intent(in) :: has_aux
        logical, intent(in) :: given

        if (has_aux .neqv. given) then
            error stop "An assembly needs the auxiliary vector exactly when it was initialised with one"
        end if
    end subroutine check_aux

    !> Read from PETSc what the mesh decides about some cells of a block's shape, or about one face of each.
    subroutine read_elements(dm, dim, first_cell, block, cells, ierr, aux_dm, faces)
        implicit none (type, external)
        type(c_ptr), intent(in) :: dm
        integer(int32), intent(in) :: dim
        !> PETSc point number of the first local cell.
        integer(c_int), intent(in) :: first_cell
        !> The shape's layouts, whose elements are replaced.
        type(type_element_block), intent(inout) :: block
        !> PETSc point numbers of the cells.
        integer(c_int), intent(in), contiguous :: cells(:)
        integer(c_int), intent(inout) :: ierr
        !> The auxiliary DM, exactly when the auxiliary layout has dofs.
        type(c_ptr), intent(in), optional :: aux_dm
        !> PETSc point numbers of the faces; the cells' own points without them.
        integer(c_int), intent(in), optional :: faces(:)

        real(real64), allocatable :: aux_values(:, :, :), aux_gradients(:, :, :, :), separate(:, :, :, :)
        integer(int32) :: e, n, s

        if (block%state%num_dofs == 0) error stop "An assembler is used before it is initialised"
        n = size(cells, kind=int32)
        associate (table => block%elements, state => block%state, aux => block%aux, num_points => block%num_points)
            table%num_elements = n
            table%num_points = num_points
            allocate (table%ordinals, source=int(cells - first_cell, int32) + 1_int32)
            allocate (table%coordinates(dim, num_points, n), table%measure(num_points, n))
            allocate (table%normals(dim, num_points, merge(n, 0_int32, present(faces))))
            allocate (table%centers(dim, 1, size(table%normals, 3)), table%extents(size(table%normals, 3)))
            allocate (table%assembled(size(table%normals, 3)), source=.true.)
            allocate (table%neighbors, source=reshape(table%ordinals, [1_int32, n]))
            allocate (table%values(state%max_components, state%num_dofs, num_points, n))
            allocate (table%gradients(dim, state%max_components, state%num_dofs, num_points, n))
            allocate (table%dofs(state%num_dofs, n), table%signs(state%num_dofs, n), table%rows(state%num_dofs, n))
            allocate (table%aux_values(aux%max_components, aux%num_dofs, num_points, 1), source=0.0_real64)
            allocate (aux_values(aux%max_components, aux%num_dofs, num_points), source=0.0_real64)
            allocate (table%aux_dofs(aux%num_dofs, n), table%aux_signs(aux%num_dofs, n))
            allocate (aux_gradients(dim, aux%max_components, aux%num_dofs, num_points))
            call PETSCFE_ASSEMBLY%get_closure_map(dm, cells, table%dofs, table%signs, ierr, table%rows)
            if (ierr == 0 .and. present(aux_dm)) then
                call PETSCFE_ASSEMBLY%get_closure_map(aux_dm, cells, table%aux_dofs, table%aux_signs, ierr)
            end if
            if (ierr /= 0) return
            do e = 1, n
                call read_basis(dm, cells, e, table, aux_values, aux_gradients, ierr, aux_dm, faces)
                if (ierr /= 0) return
                ! A field mapped by its value alone has one table for every cell: the
                ! table is kept per element only once an element differs from the first.
                if (e == 1) then
                    table%aux_values(:, :, :, 1) = aux_values
                else if (size(table%aux_values, 4) == n) then
                    table%aux_values(:, :, :, e) = aux_values
                else if (any(abs(aux_values - table%aux_values(:, :, :, 1)) > 0.0_real64)) then
                    allocate (separate(aux%max_components, aux%num_dofs, num_points, n))
                    do s = 1, e - 1
                        separate(:, :, :, s) = table%aux_values(:, :, :, 1)
                    end do
                    separate(:, :, :, e) = aux_values
                    call move_alloc(separate, table%aux_values)
                end if
            end do
        end associate
    end subroutine read_elements

    !> The basis of element `e` of a table, on its cell or on its face, and the auxiliary basis there.
    subroutine read_basis(dm, cells, e, table, aux_values, aux_gradients, ierr, aux_dm, faces)
        implicit none (type, external)
        type(c_ptr), intent(in) :: dm
        !> PETSc point numbers of the cells of the table.
        integer(c_int), intent(in), contiguous :: cells(:)
        integer(int32), intent(in) :: e
        type(type_element_table), intent(inout) :: table
        real(real64), intent(inout) :: aux_values(:, :, :), aux_gradients(:, :, :, :)
        integer(c_int), intent(inout) :: ierr
        !> The auxiliary DM, exactly when the auxiliary layout has dofs.
        type(c_ptr), intent(in), optional :: aux_dm
        !> PETSc point numbers of the faces; the cells' own points without them.
        integer(c_int), intent(in), optional :: faces(:)

        real(real64) :: coordinates(size(table%coordinates, 1), size(table%coordinates, 2))
        real(real64) :: normals(size(table%coordinates, 1), size(table%coordinates, 2)), measure(size(table%measure, 1))

        if (present(faces)) then
            call PETSCFE_ASSEMBLY%get_face_basis(dm, faces(e), cells(e), table%coordinates(:, :, e), &
                                                 table%normals(:, :, e), table%measure(:, e), table%values(:, :, :, e), &
                                                 table%gradients(:, :, :, :, e), ierr)
            if (ierr == 0) call PETSCFE_ASSEMBLY%get_face_geometry(dm, faces(e), cells(e:e), table%centers(:, :, e), &
                                                                   table%extents(e), ierr)
            if (ierr == 0 .and. present(aux_dm)) then
                call PETSCFE_ASSEMBLY%get_face_basis(aux_dm, faces(e), cells(e), coordinates, normals, measure, &
                                                     aux_values, aux_gradients, ierr)
            end if
        else
            call PETSCFE_ASSEMBLY%get_basis(dm, cells(e), table%coordinates(:, :, e), table%measure(:, e), &
                                            table%values(:, :, :, e), table%gradients(:, :, :, :, e), ierr)
            if (ierr == 0 .and. present(aux_dm)) then
                call PETSCFE_ASSEMBLY%get_basis(aux_dm, cells(e), coordinates, measure, aux_values, aux_gradients, ierr)
            end if
        end if
    end subroutine read_basis

    !> Open the state and, when given, the auxiliary vector for reading.
    subroutine open_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
        implicit none (type, external)
        type(c_ptr), intent(in) :: local_x
        type(c_ptr), intent(inout) :: x_handle, a_handle
        real(c_double), pointer, contiguous, intent(inout) :: x(:), a_values(:)
        integer(c_int), intent(inout) :: ierr
        type(c_ptr), intent(in), optional :: local_a

        a_handle = c_null_ptr
        nullify (a_values)
        call PETSCFE_ASSEMBLY%open_read(local_x, x_handle, x, ierr)
        if (ierr == 0 .and. present(local_a)) call PETSCFE_ASSEMBLY%open_read(local_a, a_handle, a_values, ierr)
    end subroutine open_state

    !> Close what `open_state` opened.
    subroutine close_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
        implicit none (type, external)
        type(c_ptr), intent(in) :: local_x
        type(c_ptr), intent(inout) :: x_handle, a_handle
        real(c_double), pointer, contiguous, intent(inout) :: x(:), a_values(:)
        integer(c_int), intent(inout) :: ierr
        type(c_ptr), intent(in), optional :: local_a

        call PETSCFE_ASSEMBLY%close_read(local_x, x_handle, x, ierr)
        if (ierr == 0 .and. present(local_a)) call PETSCFE_ASSEMBLY%close_read(local_a, a_handle, a_values, ierr)
    end subroutine close_state

    !> Add an element vector to a local vector, orientation undone.
    pure subroutine scatter_element(dofs, signs, element, f)
        implicit none (type, external)
        integer(c_int), intent(in), contiguous :: dofs(:)
        real(real64), intent(in), contiguous :: signs(:)
        real(real64), intent(in), contiguous :: element(:)
        real(real64), intent(inout), contiguous :: f(:)

        integer(int32) :: k

        do k = 1, size(dofs, kind=int32)
            f(dofs(k)) = f(dofs(k)) + signs(k)*element(k)
        end do
    end subroutine scatter_element

    !> Undo the orientation of the rows and columns of a row-major element matrix.
    pure subroutine orient_matrix(signs, element)
        implicit none (type, external)
        real(real64), intent(in), contiguous :: signs(:)
        real(real64), intent(inout), contiguous :: element(:)

        integer(int32) :: k, n

        n = size(signs, kind=int32)
        do k = 1, n
            element((k - 1)*n + 1:k*n) = signs(k)*signs*element((k - 1)*n + 1:k*n)
        end do
    end subroutine orient_matrix

    !> The state and its physical gradient at one point.
    pure subroutine interpolate_state(layout, coefficients, values, gradients, u, u_x)
        implicit none (type, external)
        type(type_closure_layout), intent(in) :: layout
        real(real64), intent(in), contiguous :: coefficients(:)
        real(real64), intent(in), contiguous :: values(:, :)
        real(real64), intent(in), contiguous :: gradients(:, :, :)
        real(real64), intent(inout), contiguous :: u(:)
        real(real64), intent(inout), contiguous :: u_x(:, :)

        integer(int32) :: k, c, i

        u(:) = 0.0_real64
        u_x(:, :) = 0.0_real64
        do k = 1, layout%num_dofs
            do c = 1, layout%dof_components(k)
                i = layout%dof_offset(k) + c
                u(i) = u(i) + coefficients(k)*values(c, k)
                u_x(:, i) = u_x(:, i) + coefficients(k)*gradients(:, c, k)
            end do
        end do
    end subroutine interpolate_state

    !> The auxiliary fields at one point of one element.
    pure subroutine interpolate_aux(layout, coefficients, table, q, e, a)
        implicit none (type, external)
        type(type_closure_layout), intent(in) :: layout
        real(real64), intent(in), contiguous :: coefficients(:)
        type(type_element_table), intent(in) :: table
        integer(int32), intent(in) :: q
        integer(int32), intent(in) :: e
        real(real64), intent(inout), contiguous :: a(:)

        integer(int32) :: k, c, i, s

        a(:) = 0.0_real64
        if (layout%num_dofs == 0) return
        s = min(e, size(table%aux_values, 4, kind=int32))
        do k = 1, layout%num_dofs
            do c = 1, layout%dof_components(k)
                i = layout%dof_offset(k) + c
                a(i) = a(i) + coefficients(k)*table%aux_values(c, k, q, s)
            end do
        end do
    end subroutine interpolate_aux

    !> Add one quadrature point's residual integrands to the element vector.
    pure subroutine add_point_residual(layout, values, gradients, measure, f0, f1, element)
        implicit none (type, external)
        type(type_closure_layout), intent(in) :: layout
        real(real64), intent(in), contiguous :: values(:, :)
        real(real64), intent(in), contiguous :: gradients(:, :, :)
        real(real64), intent(in) :: measure
        real(real64), intent(in), contiguous :: f0(:)
        real(real64), intent(in), contiguous :: f1(:, :)
        real(real64), intent(inout), contiguous :: element(:)

        real(real64) :: total
        integer(int32) :: k, c, i

        do k = 1, layout%num_dofs
            total = 0.0_real64
            do c = 1, layout%dof_components(k)
                i = layout%dof_offset(k) + c
                total = total + values(c, k)*f0(i) + dot_product(gradients(:, c, k), f1(:, i))
            end do
            element(k) = element(k) + measure*total
        end do
    end subroutine add_point_residual

    !> Add one quadrature point's Jacobian integrands to the row-major element matrix.
    !>
    !> Each test dof's row is first contracted with \(g\) into the coefficients of
    !> the trial values and gradients, so the dof-by-dof loop costs \(O(n_c d)\).
    pure subroutine add_point_jacobian(layout, dim, values, gradients, measure, g0, g1, g2, g3, element)
        implicit none (type, external)
        type(type_closure_layout), intent(in) :: layout
        integer(int32), intent(in) :: dim
        real(real64), intent(in), contiguous :: values(:, :)
        real(real64), intent(in), contiguous :: gradients(:, :, :)
        real(real64), intent(in) :: measure
        real(real64), intent(in), contiguous :: g0(:, :)
        real(real64), intent(in), contiguous :: g1(:, :, :)
        real(real64), intent(in), contiguous :: g2(:, :, :)
        real(real64), intent(in), contiguous :: g3(:, :, :, :)
        real(real64), intent(inout), contiguous :: element(:)

        ! Coefficients of the trial value u_j and of the trial gradient (d, j).
        real(real64) :: by_value(layout%num_components), by_gradient(dim, layout%num_components)
        real(real64) :: total
        integer(int32) :: k, l, c, i, j, e, row

        do k = 1, layout%num_dofs
            by_value(:) = 0.0_real64
            by_gradient(:, :) = 0.0_real64
            do c = 1, layout%dof_components(k)
                i = layout%dof_offset(k) + c
                do j = 1, layout%num_components
                    by_value(j) = by_value(j) + values(c, k)*g0(i, j)
                    by_gradient(:, j) = by_gradient(:, j) + values(c, k)*g1(:, i, j)
                    do e = 1, dim
                        by_value(j) = by_value(j) + gradients(e, c, k)*g2(e, i, j)
                        by_gradient(:, j) = by_gradient(:, j) + gradients(e, c, k)*g3(e, :, i, j)
                    end do
                end do
            end do
            row = (k - 1)*layout%num_dofs
            do l = 1, layout%num_dofs
                total = 0.0_real64
                do c = 1, layout%dof_components(l)
                    j = layout%dof_offset(l) + c
                    total = total + by_value(j)*values(c, l) + dot_product(by_gradient(:, j), gradients(:, c, l))
                end do
                element(row + l) = element(row + l) + measure*total
            end do
        end do
    end subroutine add_point_jacobian

    ! ---- Getter ----

    !> Points per cell, vertices counted, of the shape with the most. Costs \(O(1)\).
    pure function get_num_points(self) result(num_points)
        implicit none (type, external)
        class(type_volume_assembler), intent(in) :: self
        !> Zero before `initialize`.
        integer(int32) :: num_points

        integer(int32) :: b

        num_points = 0
        if (.not. allocated(self%blocks)) return
        do b = 1, size(self%blocks, kind=int32)
            num_points = max(num_points, self%blocks(b)%num_points)
        end do
    end function get_num_points

    !> State components at a point, every field together. Costs \(O(1)\).
    pure function get_num_components(self) result(num_components)
        implicit none (type, external)
        class(type_volume_assembler), intent(in) :: self
        !> Zero before `initialize`.
        integer(int32) :: num_components

        num_components = 0
        if (allocated(self%blocks)) num_components = self%blocks(1)%state%num_components
    end function get_num_components

    !> How far this rank's cells are from parallelograms: the largest of
    !> \(\max_vw_v/\min_vw_v-1\) over the weights of a cell's vertices. A bilinear
    !> map's \(\det J\) is affine in the reference coordinates, so it is equal at
    !> the four vertices exactly when it is constant, on a parallelogram. Zero on
    !> simplices, and without vertices counted. Costs \(O(N_K)\).
    pure function get_twist(self) result(twist)
        implicit none (type, external)
        class(type_volume_assembler), intent(in) :: self
        real(real64) :: twist

        integer(int32) :: b, e

        twist = 0.0_real64
        if (.not. allocated(self%blocks)) return
        do b = 1, size(self%blocks, kind=int32)
            associate (block => self%blocks(b))
                if (block%num_vertices == 0) cycle
                do e = 1, block%elements%num_elements
                    associate (weights => block%elements%measure(block%num_points - block%num_vertices + 1:block%num_points, e))
                        twist = max(twist, maxval(weights)/minval(weights) - 1.0_real64)
                    end associate
                end do
            end associate
        end do
    end function get_twist

end module core_interop_petscfe_volume
