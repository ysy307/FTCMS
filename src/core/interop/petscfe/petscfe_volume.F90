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
!> by face of a label value, from the closure of each face's cell. Auxiliary
!> fields on a second DM over the same cells are interpolated at the same
!> points and handed to the physics beside the state.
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

    !> Pointwise integrands of a weak form, requested once per quadrature point.
    !>
    !> For the components \(u_1,\dots,u_n\) of every field, numbered field by
    !> field, the residual tested by the \(i\)-th component of a test function
    !> \(v\) is
    !> \[
    !>   R_i(v)=\int_\Omega v_i\,f_{0,i}+\sum_d \partial_d v_i\,f_{1,di}\,dx,
    !> \]
    !> and its Jacobian is assembled from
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
        procedure, public, pass(self) :: add_cell_residual => add_no_cell_residual
        procedure, public, pass(self) :: add_cell_jacobian => add_no_cell_jacobian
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

    !> The closure layout of one DS: which components each closure dof carries.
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
        !> Physical coordinates of the points at (d, q, e).
        real(real64), allocatable :: coordinates(:, :, :)
        !> Quadrature weight times the area element at (q, e).
        real(real64), allocatable :: measure(:, :)
        !> Unit normals out of the cell at (d, q, e); of faces only.
        real(real64), allocatable :: normals(:, :, :)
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

    !> The closure layout of a DS, and the cell loops that integrate a physics over it.
    type :: type_volume_assembler
        private
        !> Cell dimension.
        integer(int32) :: dim = 0
        !> Quadrature points per cell.
        integer(int32) :: num_points = 0
        !> Layout of the state DM.
        type(type_closure_layout) :: state
        !> Layout of the auxiliary DM; no dofs without one.
        type(type_closure_layout) :: aux
        !> The local cells.
        type(type_element_table) :: cells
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
    end type type_volume_assembler

    !> The faces of one label value.
    type :: type_face_set
        private
        character(len=:), allocatable :: label
        integer(int32) :: value = 0
        type(type_element_table) :: faces
    end type type_face_set

    !> The face loops that integrate the boundary terms of a physics over one label value.
    type :: type_face_assembler
        private
        !> Cell dimension.
        integer(int32) :: dim = 0
        !> Quadrature points per face.
        integer(int32) :: num_points = 0
        !> Layout of the state DM.
        type(type_closure_layout) :: state
        !> Layout of the auxiliary DM; no dofs without one.
        type(type_closure_layout) :: aux
        !> The DMs the faces are read from, as their C handles.
        type(c_ptr) :: dm = c_null_ptr
        type(c_ptr) :: aux_dm = c_null_ptr
        !> The label values integrated so far.
        type(type_face_set), allocatable :: sets(:)
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_face_assembler
        procedure, public, pass(self) :: destroy => destroy_face_assembler
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: compute_residual => compute_face_residual_terms
        procedure, public, pass(self) :: compute_jacobian => compute_face_jacobian_terms
        procedure, private, pass(self) :: find_set
    end type type_face_assembler

contains

    ! ---- Default boundary integrands ----

    !> No boundary residual: a physics without boundary terms leaves \(f_0\) zero.
    subroutine compute_no_face_residual(self, boundary, x, normal, u, u_x, a, f0, ok)
        implicit none (type, external)
        class(abst_point_physics), intent(inout) :: self
        !> The caller's key of the boundary being integrated.
        integer(int32), intent(in) :: boundary
        !> Physical coordinates of the face point, size dim.
        real(real64), intent(in) :: x(:)
        !> Unit normal out of the domain, size dim.
        real(real64), intent(in) :: normal(:)
        !> Every field component at the point, size n.
        real(real64), intent(in) :: u(:)
        !> \(\partial_d u_j\) at (d, j), shape (dim, n).
        real(real64), intent(in) :: u_x(:, :)
        !> Every auxiliary component at the point; empty without an auxiliary DM.
        real(real64), intent(in) :: a(:)
        !> \(f_{0,i}\), size n; zero on entry.
        real(real64), intent(inout) :: f0(:)
        !> Set false when the state cannot be evaluated; true on entry.
        logical, intent(inout) :: ok
    end subroutine compute_no_face_residual

    !> No boundary Jacobian: a physics without boundary terms leaves \(g_0\) zero.
    subroutine compute_no_face_jacobian(self, boundary, x, normal, u, u_x, a, g0, ok)
        implicit none (type, external)
        class(abst_point_physics), intent(inout) :: self
        !> The caller's key of the boundary being integrated.
        integer(int32), intent(in) :: boundary
        !> Physical coordinates of the face point, size dim.
        real(real64), intent(in) :: x(:)
        !> Unit normal out of the domain, size dim.
        real(real64), intent(in) :: normal(:)
        !> Every field component at the point, size n.
        real(real64), intent(in) :: u(:)
        !> \(\partial_d u_j\) at (d, j), shape (dim, n).
        real(real64), intent(in) :: u_x(:, :)
        !> Every auxiliary component at the point; empty without an auxiliary DM.
        real(real64), intent(in) :: a(:)
        !> \(g_{0,ij}\) at (i, j), shape (n, n); zero on entry.
        real(real64), intent(inout) :: g0(:, :)
        !> Set false when the state cannot be evaluated; true on entry.
        logical, intent(inout) :: ok
    end subroutine compute_no_face_jacobian

    !> No cell residual: a physics of integrands alone adds nothing to the element.
    subroutine add_no_cell_residual(self, cell, coefficients, element, ok)
        implicit none (type, external)
        class(abst_point_physics), intent(inout) :: self
        !> Ordinal of the cell among the local ones, from 1.
        integer(int32), intent(in) :: cell
        !> Closure coefficients of the state, size num_dofs.
        real(real64), intent(in) :: coefficients(:)
        !> Element vector, size num_dofs.
        real(real64), intent(inout) :: element(:)
        !> Set false when the state cannot be evaluated; true on entry.
        logical, intent(inout) :: ok
    end subroutine add_no_cell_residual

    !> No cell Jacobian: a physics of integrands alone adds nothing to the element.
    subroutine add_no_cell_jacobian(self, cell, coefficients, element, ok)
        implicit none (type, external)
        class(abst_point_physics), intent(inout) :: self
        !> Ordinal of the cell among the local ones, from 1.
        integer(int32), intent(in) :: cell
        !> Closure coefficients of the state, size num_dofs.
        real(real64), intent(in) :: coefficients(:)
        !> Element matrix, row k and column l at (k - 1) N + l.
        real(real64), intent(inout) :: element(:)
        !> Set false when the state cannot be evaluated; true on entry.
        logical, intent(inout) :: ok
    end subroutine add_no_cell_jacobian

    ! ---- Lifecycle ----

    !> Read the closure layout of the DM's DS, and of the auxiliary DM's when given.
    !>
    !> Assumes every field is a PetscFE and that all of them, auxiliary fields
    !> included, hold one quadrature object, as the engine's setup arranges with
    !> PetscFECopyQuadrature, and that the mesh does not move afterwards. Costs
    !> \(O(N_K N_q N_{dof} n_c d)\) memory and work for \(N_K\) cells.
    !>
    !> Returns PETSc's error code when PETSc fails or the layout is not one the
    !> assembly supports.
    subroutine initialize_volume_assembler(self, dm, ierr, aux_dm)
        implicit none (type, external)
        class(type_volume_assembler), intent(inout) :: self
        !> A DM whose DS is set up, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr
        !> A DM of auxiliary fields over the same cells, as its C handle.
        type(c_ptr), intent(in), optional :: aux_dm

        integer(int32) :: aux_dim, aux_points, e
        integer(c_int) :: c_start, c_end

        call self%destroy()
        call read_layout(dm, self%dim, self%num_points, self%state, ierr)
        if (ierr /= 0) return
        if (present(aux_dm)) then
            call read_layout(aux_dm, aux_dim, aux_points, self%aux, ierr)
            if (ierr /= 0) return
            if (aux_dim /= self%dim .or. aux_points /= self%num_points) then
                error stop "The auxiliary DM is not integrated with the state's quadrature"
            end if
        end if
        call PETSCFE_ASSEMBLY%get_cells(dm, c_start, c_end, ierr)
        if (ierr /= 0) return
        call read_elements(dm, self%dim, self%num_points, self%state, self%aux, [(int(e, c_int), e=c_start, c_end - 1)], &
                           self%cells, ierr, aux_dm)
    end subroutine initialize_volume_assembler

    !> Forget the layout. Costs \(O(1)\).
    subroutine destroy_volume_assembler(self)
        implicit none (type, external)
        class(type_volume_assembler), intent(inout) :: self

        self%state = type_closure_layout()
        self%aux = type_closure_layout()
        self%cells = type_element_table()
        self%dim = 0
        self%num_points = 0
    end subroutine destroy_volume_assembler

    !> Read the face layout of the DM's DS, and of the auxiliary DM's when given.
    !>
    !> Assumes what `type_volume_assembler%initialize` assumes; the face
    !> quadrature is the one the fields share. Costs \(O(N_{dof})\).
    subroutine initialize_face_assembler(self, dm, ierr, aux_dm)
        implicit none (type, external)
        class(type_face_assembler), intent(inout) :: self
        !> A DM whose DS is set up, as its C handle.
        type(c_ptr), intent(in) :: dm
        !> PETSc error code; zero on success.
        integer(c_int), intent(inout) :: ierr
        !> A DM of auxiliary fields over the same cells, as its C handle.
        type(c_ptr), intent(in), optional :: aux_dm

        integer(int32) :: cell_points, aux_dim, aux_points
        integer(c_int) :: num_points

        call self%destroy()
        self%dm = dm
        allocate (self%sets(0))
        call read_layout(dm, self%dim, cell_points, self%state, ierr)
        if (ierr /= 0) return
        num_points = 0
        call PETSCFE_ASSEMBLY%get_face_sizes(dm, num_points, ierr)
        self%num_points = num_points
        if (ierr /= 0 .or. .not. present(aux_dm)) return
        self%aux_dm = aux_dm
        call read_layout(aux_dm, aux_dim, aux_points, self%aux, ierr)
        if (ierr == 0) call PETSCFE_ASSEMBLY%get_face_sizes(aux_dm, num_points, ierr)
        if (ierr == 0 .and. (aux_dim /= self%dim .or. num_points /= self%num_points)) then
            error stop "The auxiliary DM is not integrated with the state's face quadrature"
        end if
    end subroutine initialize_face_assembler

    !> Forget the layout. Costs \(O(1)\).
    subroutine destroy_face_assembler(self)
        implicit none (type, external)
        class(type_face_assembler), intent(inout) :: self

        self%state = type_closure_layout()
        self%aux = type_closure_layout()
        self%dm = c_null_ptr
        self%aux_dm = c_null_ptr
        if (allocated(self%sets)) deallocate (self%sets)
        self%dim = 0
        self%num_points = 0
    end subroutine destroy_face_assembler

    ! ---- Algorithm / Operation ----

    !> Add the volume residual of a physics to a local vector.
    !>
    !> For every local cell and every closure dof \(k\),
    !> \[
    !>   F_k \mathrel{+}= \sum_q w_q \det J_q \sum_i
    !>   \bigl(\phi_{k,i}f_{0,i}+\nabla\phi_{k,i}\cdot\mathbf f_{1,i}\bigr)(x_q),
    !> \]
    !> and whatever the physics adds to the cell as a whole. Assumes `local_a` is
    !> given exactly when `initialize` had an auxiliary DM. The physics is asked
    !> exactly once per quadrature point. Costs \(O(N_K N_q N_{dof} n_c d)\) work
    !> for \(N_K\) cells.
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
        real(real64) :: coefficients(self%state%num_dofs), aux_coefficients(self%aux%num_dofs), element(self%state%num_dofs)
        real(real64) :: u(self%state%num_components), u_x(self%dim, self%state%num_components)
        real(real64) :: a(self%aux%num_components)
        real(real64) :: f0(self%state%num_components), f1(self%dim, self%state%num_components)
        type(c_ptr) :: x_handle, f_handle, a_handle
        integer(int32) :: e, q
        logical :: cell_ok, point_ok

        call check_aux(self%aux, present(local_a))
        call open_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
        if (ierr == 0) call PETSCFE_ASSEMBLY%open(local_f, f_handle, f, ierr)
        if (ierr /= 0) return
        do e = 1, self%cells%num_elements
            coefficients = self%cells%signs(:, e)*x(self%cells%dofs(:, e))
            if (self%aux%num_dofs > 0) aux_coefficients = self%cells%aux_signs(:, e)*a_values(self%cells%aux_dofs(:, e))
            element(:) = 0.0_real64
            cell_ok = .true.
            do q = 1, self%num_points
                call interpolate_state(self%state, coefficients, self%cells%values(:, :, q, e), &
                                       self%cells%gradients(:, :, :, q, e), u, u_x)
                call interpolate_aux(self%aux, aux_coefficients, self%cells, q, e, a)
                f0(:) = 0.0_real64
                f1(:, :) = 0.0_real64
                point_ok = .true.
                call physics%compute_point_residual(e, q, self%cells%coordinates(:, q, e), u, u_x, a, f0, f1, point_ok)
                cell_ok = cell_ok .and. point_ok
                call add_point_residual(self%state, self%cells%values(:, :, q, e), self%cells%gradients(:, :, :, q, e), &
                                        self%cells%measure(q, e), f0, f1, element)
            end do
            point_ok = .true.
            call physics%add_cell_residual(e, coefficients, element, point_ok)
            if (.not. (cell_ok .and. point_ok)) then
                element(:) = ieee_value(1.0_real64, ieee_quiet_nan)
                ok = .false.
            end if
            call scatter_element(self%cells%dofs(:, e), self%cells%signs(:, e), element, f)
        end do
        call PETSCFE_ASSEMBLY%close(local_f, f_handle, f, ierr)
        if (ierr == 0) call close_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
    end subroutine compute_volume_residual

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
    !> the DM. The physics is asked exactly once per quadrature point. Costs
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
        real(real64) :: coefficients(self%state%num_dofs), aux_coefficients(self%aux%num_dofs)
        real(real64) :: u(self%state%num_components), u_x(self%dim, self%state%num_components)
        real(real64) :: a(self%aux%num_components)
        real(real64), allocatable :: g0(:, :), g1(:, :, :), g2(:, :, :), g3(:, :, :, :), element(:)
        type(c_ptr) :: x_handle, a_handle
        integer(int32) :: e, q, n, d
        logical :: cell_ok, point_ok

        call check_aux(self%aux, present(local_a))
        call open_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
        if (ierr /= 0) return
        n = self%state%num_components
        d = self%dim
        allocate (g0(n, n), g1(d, n, n), g2(d, n, n), g3(d, d, n, n))
        allocate (element(self%state%num_dofs*self%state%num_dofs))
        do e = 1, self%cells%num_elements
            coefficients = self%cells%signs(:, e)*x(self%cells%dofs(:, e))
            if (self%aux%num_dofs > 0) aux_coefficients = self%cells%aux_signs(:, e)*a_values(self%cells%aux_dofs(:, e))
            element(:) = 0.0_real64
            cell_ok = .true.
            do q = 1, self%num_points
                call interpolate_state(self%state, coefficients, self%cells%values(:, :, q, e), &
                                       self%cells%gradients(:, :, :, q, e), u, u_x)
                call interpolate_aux(self%aux, aux_coefficients, self%cells, q, e, a)
                g0(:, :) = 0.0_real64
                g1(:, :, :) = 0.0_real64
                g2(:, :, :) = 0.0_real64
                g3(:, :, :, :) = 0.0_real64
                point_ok = .true.
                call physics%compute_point_jacobian(e, q, self%cells%coordinates(:, q, e), u, u_x, a, g0, g1, g2, g3, point_ok)
                cell_ok = cell_ok .and. point_ok
                call add_point_jacobian(self%state, d, self%cells%values(:, :, q, e), self%cells%gradients(:, :, :, q, e), &
                                        self%cells%measure(q, e), g0, g1, g2, g3, element)
            end do
            point_ok = .true.
            call physics%add_cell_jacobian(e, coefficients, element, point_ok)
            if (.not. (cell_ok .and. point_ok)) then
                element(:) = ieee_value(1.0_real64, ieee_quiet_nan)
                ok = .false.
            end if
            call orient_matrix(self%cells%signs(:, e), element)
            call PETSCFE_ASSEMBLY%add_matrix(matrix, self%cells%rows(:, e), element, ierr)
            if (ierr /= 0) return
        end do
        call close_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
        if (ierr == 0) call PETSCFE_ASSEMBLY%finish_matrix(matrix, ierr)
    end subroutine compute_volume_jacobian

    !> Add the boundary residual of a physics on the faces of one label value.
    !>
    !> For every face \(e\) of the value, with \(K\) its cell, and every closure
    !> dof \(k\) of \(K\),
    !> \[
    !>   F_k \mathrel{+}= \sum_q w_q \det J_{e,q} \sum_i \phi_{k,i}f^\partial_{0,i}(x_q,\mathbf n).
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
        real(real64) :: coefficients(self%state%num_dofs), aux_coefficients(self%aux%num_dofs), element(self%state%num_dofs)
        real(real64) :: u(self%state%num_components), u_x(self%dim, self%state%num_components)
        real(real64) :: a(self%aux%num_components)
        real(real64) :: f0(self%state%num_components), f1(self%dim, self%state%num_components)
        type(c_ptr) :: x_handle, f_handle, a_handle
        integer(int32) :: e, q, s
        logical :: face_ok, point_ok

        call check_aux(self%aux, present(local_a))
        call self%find_set(label_name, label_value, s, ierr)
        if (ierr /= 0) return
        call open_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
        if (ierr == 0) call PETSCFE_ASSEMBLY%open(local_f, f_handle, f, ierr)
        if (ierr /= 0) return
        f1(:, :) = 0.0_real64
        associate (faces => self%sets(s)%faces)
            do e = 1, faces%num_elements
                coefficients = faces%signs(:, e)*x(faces%dofs(:, e))
                if (self%aux%num_dofs > 0) aux_coefficients = faces%aux_signs(:, e)*a_values(faces%aux_dofs(:, e))
                element(:) = 0.0_real64
                face_ok = .true.
                do q = 1, self%num_points
                    call interpolate_state(self%state, coefficients, faces%values(:, :, q, e), &
                                           faces%gradients(:, :, :, q, e), u, u_x)
                    call interpolate_aux(self%aux, aux_coefficients, faces, q, e, a)
                    f0(:) = 0.0_real64
                    point_ok = .true.
                    call physics%compute_face_residual(boundary, faces%coordinates(:, q, e), faces%normals(:, q, e), &
                                                       u, u_x, a, f0, point_ok)
                    face_ok = face_ok .and. point_ok
                    call add_point_residual(self%state, faces%values(:, :, q, e), faces%gradients(:, :, :, q, e), &
                                            faces%measure(q, e), f0, f1, element)
                end do
                if (.not. face_ok) then
                    element(:) = ieee_value(1.0_real64, ieee_quiet_nan)
                    ok = .false.
                end if
                call scatter_element(faces%dofs(:, e), faces%signs(:, e), element, f)
            end do
        end associate
        call PETSCFE_ASSEMBLY%close(local_f, f_handle, f, ierr)
        if (ierr == 0) call close_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
    end subroutine compute_face_residual_terms

    !> Add the boundary Jacobian of a physics on the faces of one label value.
    !>
    !> \(A_{kl}\mathrel{+}=\sum_q w_q\det J_{e,q}\sum_{i,j}\phi_{k,i}g^\partial_{0,ij}\phi_{l,j}\)
    !> over the faces of the value. The matrix is left unassembled: the volume
    !> Jacobian assembles it. Costs \(O(N_F N_q N_{dof}^2 n_c)\).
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
        real(real64) :: coefficients(self%state%num_dofs), aux_coefficients(self%aux%num_dofs)
        real(real64) :: u(self%state%num_components), u_x(self%dim, self%state%num_components)
        real(real64) :: a(self%aux%num_components)
        real(real64), allocatable :: g0(:, :), g1(:, :, :), g2(:, :, :), g3(:, :, :, :), element(:)
        type(c_ptr) :: x_handle, a_handle
        integer(int32) :: e, q, s, n, d
        logical :: face_ok, point_ok

        call check_aux(self%aux, present(local_a))
        call self%find_set(label_name, label_value, s, ierr)
        if (ierr /= 0) return
        call open_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
        if (ierr /= 0) return
        n = self%state%num_components
        d = self%dim
        allocate (g0(n, n))
        allocate (g1(d, n, n), g2(d, n, n), g3(d, d, n, n), source=0.0_real64)
        allocate (element(self%state%num_dofs*self%state%num_dofs))
        associate (faces => self%sets(s)%faces)
            do e = 1, faces%num_elements
                coefficients = faces%signs(:, e)*x(faces%dofs(:, e))
                if (self%aux%num_dofs > 0) aux_coefficients = faces%aux_signs(:, e)*a_values(faces%aux_dofs(:, e))
                element(:) = 0.0_real64
                face_ok = .true.
                do q = 1, self%num_points
                    call interpolate_state(self%state, coefficients, faces%values(:, :, q, e), &
                                           faces%gradients(:, :, :, q, e), u, u_x)
                    call interpolate_aux(self%aux, aux_coefficients, faces, q, e, a)
                    g0(:, :) = 0.0_real64
                    point_ok = .true.
                    call physics%compute_face_jacobian(boundary, faces%coordinates(:, q, e), faces%normals(:, q, e), &
                                                       u, u_x, a, g0, point_ok)
                    face_ok = face_ok .and. point_ok
                    call add_point_jacobian(self%state, d, faces%values(:, :, q, e), faces%gradients(:, :, :, q, e), &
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
        call close_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
    end subroutine compute_face_jacobian_terms

    !> The position of a label value's faces, read from PETSc when asked for first.
    subroutine find_set(self, label_name, label_value, position, ierr)
        implicit none (type, external)
        class(type_face_assembler), intent(inout) :: self
        character(len=*), intent(in) :: label_name
        integer(int32), intent(in) :: label_value
        integer(int32), intent(inout) :: position
        integer(c_int), intent(inout) :: ierr

        type(type_face_set), allocatable :: grown(:)
        integer(c_int), allocatable :: faces(:), cells(:)
        integer(int32) :: k

        if (.not. allocated(self%sets)) error stop "An assembler is used before it is initialised"
        ierr = 0
        do position = 1, size(self%sets, kind=int32)
            if (self%sets(position)%value == label_value .and. self%sets(position)%label == label_name) return
        end do
        allocate (grown(position))
        do k = 1, position - 1
            grown(k) = self%sets(k)
        end do
        grown(position)%label = label_name
        grown(position)%value = label_value
        call PETSCFE_ASSEMBLY%get_label_faces(self%dm, label_name, int(label_value, c_int), faces, cells, ierr)
        if (ierr /= 0) return
        if (self%aux%num_dofs > 0) then
            call read_elements(self%dm, self%dim, self%num_points, self%state, self%aux, cells, grown(position)%faces, ierr, &
                               self%aux_dm, faces)
        else
            call read_elements(self%dm, self%dim, self%num_points, self%state, self%aux, cells, grown(position)%faces, ierr, &
                               faces=faces)
        end if
        call move_alloc(grown, self%sets)
    end subroutine find_set

    ! ---- Helpers ----

    !> Read the closure layout and quadrature size of a DM's DS.
    subroutine read_layout(dm, dim, num_points, layout, ierr)
        implicit none (type, external)
        type(c_ptr), intent(in) :: dm
        integer(int32), intent(inout) :: dim
        integer(int32), intent(inout) :: num_points
        type(type_closure_layout), intent(inout) :: layout
        integer(c_int), intent(inout) :: ierr

        call PETSCFE_ASSEMBLY%get_sizes(dm, dim, num_points, layout%num_dofs, layout%num_components, &
                                        layout%max_components, ierr)
        if (ierr /= 0) return
        allocate (layout%dof_offset(layout%num_dofs), layout%dof_components(layout%num_dofs))
        call PETSCFE_ASSEMBLY%get_dofs(dm, layout%dof_offset, layout%dof_components, ierr)
    end subroutine read_layout

    !> Stop when the auxiliary arguments do not match the layout the assembler read.
    subroutine check_aux(aux, given)
        implicit none (type, external)
        type(type_closure_layout), intent(in) :: aux
        logical, intent(in) :: given

        if ((aux%num_dofs > 0) .neqv. given) then
            error stop "An assembly needs the auxiliary vector exactly when it was initialised with one"
        end if
    end subroutine check_aux

    !> Read from PETSc what the mesh decides about some cells, or about one face of each.
    subroutine read_elements(dm, dim, num_points, state, aux, cells, table, ierr, aux_dm, faces)
        implicit none (type, external)
        type(c_ptr), intent(in) :: dm
        integer(int32), intent(in) :: dim
        integer(int32), intent(in) :: num_points
        type(type_closure_layout), intent(in) :: state
        type(type_closure_layout), intent(in) :: aux
        !> PETSc point numbers of the cells.
        integer(c_int), intent(in), contiguous :: cells(:)
        type(type_element_table), intent(inout) :: table
        integer(c_int), intent(inout) :: ierr
        !> The auxiliary DM, exactly when the auxiliary layout has dofs.
        type(c_ptr), intent(in), optional :: aux_dm
        !> PETSc point numbers of the faces; the cells' own points without them.
        integer(c_int), intent(in), optional :: faces(:)

        real(real64) :: coordinates(dim, num_points), normals(dim, num_points), measure(num_points)
        real(real64), allocatable :: aux_values(:, :, :), aux_gradients(:, :, :, :), separate(:, :, :, :)
        integer(int32) :: e, n, s

        if (state%num_dofs == 0) error stop "An assembler is used before it is initialised"
        n = size(cells, kind=int32)
        table%num_elements = n
        table%num_points = num_points
        allocate (table%coordinates(dim, num_points, n), table%measure(num_points, n))
        allocate (table%normals(dim, num_points, merge(n, 0_int32, present(faces))))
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
            if (present(faces)) then
                call PETSCFE_ASSEMBLY%get_face_basis(dm, faces(e), cells(e), table%coordinates(:, :, e), &
                                                     table%normals(:, :, e), table%measure(:, e), table%values(:, :, :, e), &
                                                     table%gradients(:, :, :, :, e), ierr)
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
    end subroutine read_elements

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

    !> Quadrature points per cell. Costs \(O(1)\).
    pure function get_num_points(self) result(num_points)
        implicit none (type, external)
        class(type_volume_assembler), intent(in) :: self
        !> Zero before `initialize`.
        integer(int32) :: num_points

        num_points = self%num_points
    end function get_num_points

    !> State components at a point, every field together. Costs \(O(1)\).
    pure function get_num_components(self) result(num_components)
        implicit none (type, external)
        class(type_volume_assembler), intent(in) :: self
        !> Zero before `initialize`.
        integer(int32) :: num_components

        num_components = self%state%num_components
    end function get_num_components

end module core_interop_petscfe_volume
