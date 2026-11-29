!> Cell-major assembly of the volume terms of a weak form on a DMPlex.
!>
!> PETSc's pointwise assembly integrates one pair of fields over every cell
!> before it begins the next pair. A constitutive law that every pair needs is
!> therefore evaluated once per pair at the same quadrature point. This module
!> inverts that loop. It visits every cell once, interpolates the fields once
!> at each quadrature point, and asks the physics once for the integrands of
!> every field and every pair, so nothing has to be cached between calls.
!>
!> The boundary terms of the same weak form are integrated the same way, face
!> by face of a label value, from the closure of each face's cell. Auxiliary
!> fields on a second DM over the same cells are interpolated at the same
!> points and handed to the physics beside the state.
module core_interop_petscfe_volume
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use, intrinsic :: iso_c_binding, only: c_int, c_ptr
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
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_face_assembler
        procedure, public, pass(self) :: destroy => destroy_face_assembler
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: compute_residual => compute_face_residual_terms
        procedure, public, pass(self) :: compute_jacobian => compute_face_jacobian_terms
    end type type_face_assembler

    !> One cell's closures and physical basis at every quadrature point.
    type :: type_cell_data
        private
        !> Closure coefficients of the state, size num_dofs.
        real(real64), allocatable :: coefficients(:)
        !> Physical coordinates of the points at (d, q).
        real(real64), allocatable :: coordinates(:, :)
        !> Quadrature weight times the Jacobian determinant, size num_points.
        real(real64), allocatable :: measure(:)
        !> Physical basis values at (c, k, q).
        real(real64), allocatable :: values(:, :, :)
        !> Physical basis gradients \(\partial\phi/\partial x_d\) at (d, c, k, q).
        real(real64), allocatable :: gradients(:, :, :, :)
        !> Unit normal out of the cell, size dim; on a face only.
        real(real64), allocatable :: normal(:)
        !> Closure coefficients of the auxiliary fields.
        real(real64), allocatable :: aux_coefficients(:)
        !> Physical basis values of the auxiliary fields at (c, k, q).
        real(real64), allocatable :: aux_values(:, :, :)
        !> Physical basis gradients of the auxiliary fields at (d, c, k, q).
        real(real64), allocatable :: aux_gradients(:, :, :, :)
    end type type_cell_data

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

    ! ---- Lifecycle ----

    !> Read the closure layout of the DM's DS, and of the auxiliary DM's when given.
    !>
    !> Assumes every field is a PetscFE and that all of them, auxiliary fields
    !> included, hold one quadrature object, as the engine's setup arranges with
    !> PetscFECopyQuadrature. Costs \(O(N_{dof})\) memory and work.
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

        integer(int32) :: aux_dim, aux_points

        call self%destroy()
        call read_layout(dm, self%dim, self%num_points, self%state, ierr)
        if (ierr /= 0 .or. .not. present(aux_dm)) return
        call read_layout(aux_dm, aux_dim, aux_points, self%aux, ierr)
        if (ierr == 0 .and. (aux_dim /= self%dim .or. aux_points /= self%num_points)) then
            error stop "The auxiliary DM is not integrated with the state's quadrature"
        end if
    end subroutine initialize_volume_assembler

    !> Forget the layout. Costs \(O(1)\).
    subroutine destroy_volume_assembler(self)
        implicit none (type, external)
        class(type_volume_assembler), intent(inout) :: self

        self%state = type_closure_layout()
        self%aux = type_closure_layout()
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
        call read_layout(dm, self%dim, cell_points, self%state, ierr)
        if (ierr /= 0) return
        num_points = 0
        call PETSCFE_ASSEMBLY%get_face_sizes(dm, num_points, ierr)
        self%num_points = num_points
        if (ierr /= 0 .or. .not. present(aux_dm)) return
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
        self%dim = 0
        self%num_points = 0
    end subroutine destroy_face_assembler

    ! ---- Algorithm / Operation ----

    !> Add the volume residual of a physics to a local vector.
    !>
    !> For every local cell and every closure dof \(k\),
    !> \[
    !>   F_k \mathrel{+}= \sum_q w_q \det J_q \sum_i
    !>   \bigl(\phi_{k,i}f_{0,i}+\nabla\phi_{k,i}\cdot\mathbf f_{1,i}\bigr)(x_q).
    !> \]
    !> Assumes `initialize` was called with this DM, and with `aux_dm` exactly
    !> when `aux_dm` and `local_a` are given here. The physics is asked exactly
    !> once per quadrature point. Costs \(O(N_K N_q N_{dof} n_c d)\) work and
    !> \(O(N_q N_{dof} n_c d)\) memory for \(N_K\) cells.
    !>
    !> A cell with a point the physics refuses contributes NaN, so the residual
    !> norm refuses the step, and `ok` is set false. PETSc failures return its code.
    subroutine compute_volume_residual(self, dm, physics, local_x, local_f, ok, ierr, aux_dm, local_a)
        implicit none (type, external)
        class(type_volume_assembler), intent(in) :: self
        !> The DM the assembler was initialised with, as its C handle.
        type(c_ptr), intent(in) :: dm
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
        !> The auxiliary DM the assembler was initialised with.
        type(c_ptr), intent(in), optional :: aux_dm
        !> Local auxiliary vector of `aux_dm`.
        type(c_ptr), intent(in), optional :: local_a

        type(type_cell_data) :: cell_data
        real(real64), allocatable :: u(:), u_x(:, :), a(:), f0(:), f1(:, :), element(:)
        integer(c_int) :: cell, c_start, c_end
        integer(int32) :: q, n
        logical :: cell_ok, point_ok

        call check_aux(self%aux, present(aux_dm) .and. present(local_a))
        call PETSCFE_ASSEMBLY%get_cells(dm, c_start, c_end, ierr)
        if (ierr /= 0) return
        call allocate_cell(self%state, self%aux, self%dim, self%num_points, cell_data)
        n = self%state%num_components
        allocate (u(n), u_x(self%dim, n), a(self%aux%num_components), f0(n), f1(self%dim, n))
        allocate (element(self%state%num_dofs))

        do cell = c_start, c_end - 1
            call read_cell(dm, local_x, cell, cell_data, ierr)
            if (ierr == 0 .and. self%aux%num_dofs > 0) call read_aux_cell(aux_dm, local_a, cell, cell_data, ierr)
            if (ierr /= 0) return
            element(:) = 0.0_real64
            cell_ok = .true.
            do q = 1, self%num_points
                call interpolate_point(self%state, self%aux, cell_data, q, u, u_x, a)
                f0(:) = 0.0_real64
                f1(:, :) = 0.0_real64
                point_ok = .true.
                call physics%compute_point_residual(cell - c_start + 1, q, cell_data%coordinates(:, q), u, u_x, a, &
                                                    f0, f1, point_ok)
                cell_ok = cell_ok .and. point_ok
                call add_point_residual(self%state, cell_data, q, f0, f1, element)
            end do
            if (.not. cell_ok) then
                element(:) = ieee_value(1.0_real64, ieee_quiet_nan)
                ok = .false.
            end if
            call PETSCFE_ASSEMBLY%add_vector(dm, local_f, cell, element, ierr)
            if (ierr /= 0) return
        end do
    end subroutine compute_volume_residual

    !> Add the volume Jacobian of a physics to a matrix, and assemble it.
    !>
    !> For test dof \(k\) and trial dof \(l\),
    !> \[
    !>   A_{kl} \mathrel{+}= \sum_q w_q \det J_q \sum_{i,j}\bigl(
    !>   \phi_{k,i}g_{0,ij}\phi_{l,j}+\phi_{k,i}\,\mathbf g_{1,ij}\cdot\nabla\phi_{l,j}
    !>   +\nabla\phi_{k,i}\cdot\mathbf g_{2,ij}\,\phi_{l,j}
    !>   +\nabla\phi_{k,i}\cdot\mathsf g_{3,ij}\nabla\phi_{l,j}\bigr)(x_q).
    !> \]
    !> Assumes what `compute_residual` assumes and that the matrix comes from
    !> DMCreateMatrix on the DM. The physics is asked exactly once per quadrature
    !> point. Costs \(O(N_K N_q (N_{dof}^2 n_c d + N_{dof} n_c n d^2))\) work and
    !> \(O(N_{dof}^2 + n^2 d^2)\) memory.
    !>
    !> A cell with a point the physics refuses contributes NaN and `ok` is set
    !> false. PETSc failures return its code.
    subroutine compute_volume_jacobian(self, dm, physics, local_x, matrix, ok, ierr, aux_dm, local_a)
        implicit none (type, external)
        class(type_volume_assembler), intent(in) :: self
        !> The DM the assembler was initialised with, as its C handle.
        type(c_ptr), intent(in) :: dm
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
        !> The auxiliary DM the assembler was initialised with.
        type(c_ptr), intent(in), optional :: aux_dm
        !> Local auxiliary vector of `aux_dm`.
        type(c_ptr), intent(in), optional :: local_a

        type(type_cell_data) :: cell_data
        real(real64), allocatable :: u(:), u_x(:, :), a(:), g0(:, :), g1(:, :, :), g2(:, :, :), g3(:, :, :, :)
        real(real64), allocatable :: element(:)
        integer(c_int) :: cell, c_start, c_end
        integer(int32) :: q, n, d
        logical :: cell_ok, point_ok

        call check_aux(self%aux, present(aux_dm) .and. present(local_a))
        call PETSCFE_ASSEMBLY%get_cells(dm, c_start, c_end, ierr)
        if (ierr /= 0) return
        call allocate_cell(self%state, self%aux, self%dim, self%num_points, cell_data)
        n = self%state%num_components
        d = self%dim
        allocate (u(n), u_x(d, n), a(self%aux%num_components), g0(n, n), g1(d, n, n), g2(d, n, n), g3(d, d, n, n))
        allocate (element(self%state%num_dofs*self%state%num_dofs))

        do cell = c_start, c_end - 1
            call read_cell(dm, local_x, cell, cell_data, ierr)
            if (ierr == 0 .and. self%aux%num_dofs > 0) call read_aux_cell(aux_dm, local_a, cell, cell_data, ierr)
            if (ierr /= 0) return
            element(:) = 0.0_real64
            cell_ok = .true.
            do q = 1, self%num_points
                call interpolate_point(self%state, self%aux, cell_data, q, u, u_x, a)
                g0(:, :) = 0.0_real64
                g1(:, :, :) = 0.0_real64
                g2(:, :, :) = 0.0_real64
                g3(:, :, :, :) = 0.0_real64
                point_ok = .true.
                call physics%compute_point_jacobian(cell - c_start + 1, q, cell_data%coordinates(:, q), u, u_x, a, &
                                                    g0, g1, g2, g3, point_ok)
                cell_ok = cell_ok .and. point_ok
                call add_point_jacobian(self%state, d, cell_data, q, g0, g1, g2, g3, element)
            end do
            if (.not. cell_ok) then
                element(:) = ieee_value(1.0_real64, ieee_quiet_nan)
                ok = .false.
            end if
            call PETSCFE_ASSEMBLY%add_matrix(dm, matrix, cell, element, ierr)
            if (ierr /= 0) return
        end do
        call PETSCFE_ASSEMBLY%finish_matrix(matrix, ierr)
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
    !> for the \(N_F\) faces of the value.
    !>
    !> A face with a point the physics refuses contributes NaN and `ok` is set
    !> false. PETSc failures return its code.
    subroutine compute_face_residual_terms(self, dm, physics, boundary, label_name, label_value, local_x, local_f, ok, &
                                           ierr, aux_dm, local_a)
        implicit none (type, external)
        class(type_face_assembler), intent(in) :: self
        !> The DM the assembler was initialised with, as its C handle.
        type(c_ptr), intent(in) :: dm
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
        !> The auxiliary DM the assembler was initialised with.
        type(c_ptr), intent(in), optional :: aux_dm
        !> Local auxiliary vector of `aux_dm`.
        type(c_ptr), intent(in), optional :: local_a

        type(type_cell_data) :: cell_data
        real(real64), allocatable :: u(:), u_x(:, :), a(:), f0(:), f1(:, :), element(:)
        integer(c_int), allocatable :: faces(:), cells(:)
        integer(int32) :: e, q, n
        logical :: face_ok, point_ok

        call check_aux(self%aux, present(aux_dm) .and. present(local_a))
        call PETSCFE_ASSEMBLY%get_label_faces(dm, label_name, int(label_value, c_int), faces, cells, ierr)
        if (ierr /= 0) return
        call allocate_cell(self%state, self%aux, self%dim, self%num_points, cell_data)
        n = self%state%num_components
        allocate (u(n), u_x(self%dim, n), a(self%aux%num_components), f0(n), f1(self%dim, n))
        allocate (element(self%state%num_dofs))
        f1(:, :) = 0.0_real64

        do e = 1, size(faces)
            call read_face(dm, local_x, faces(e), cells(e), cell_data, ierr)
            if (ierr == 0 .and. self%aux%num_dofs > 0) call read_aux_face(aux_dm, local_a, faces(e), cells(e), &
                                                                          cell_data, ierr)
            if (ierr /= 0) return
            element(:) = 0.0_real64
            face_ok = .true.
            do q = 1, self%num_points
                call interpolate_point(self%state, self%aux, cell_data, q, u, u_x, a)
                f0(:) = 0.0_real64
                point_ok = .true.
                call physics%compute_face_residual(boundary, cell_data%coordinates(:, q), cell_data%normal, u, u_x, a, &
                                                   f0, point_ok)
                face_ok = face_ok .and. point_ok
                call add_point_residual(self%state, cell_data, q, f0, f1, element)
            end do
            if (.not. face_ok) then
                element(:) = ieee_value(1.0_real64, ieee_quiet_nan)
                ok = .false.
            end if
            call PETSCFE_ASSEMBLY%add_vector(dm, local_f, cells(e), element, ierr)
            if (ierr /= 0) return
        end do
    end subroutine compute_face_residual_terms

    !> Add the boundary Jacobian of a physics on the faces of one label value.
    !>
    !> \(A_{kl}\mathrel{+}=\sum_q w_q\det J_{e,q}\sum_{i,j}\phi_{k,i}g^\partial_{0,ij}\phi_{l,j}\)
    !> over the faces of the value. The matrix is left unassembled: the volume
    !> Jacobian assembles it. Costs \(O(N_F N_q N_{dof}^2 n_c)\).
    !>
    !> A face with a point the physics refuses contributes NaN and `ok` is set
    !> false. PETSc failures return its code.
    subroutine compute_face_jacobian_terms(self, dm, physics, boundary, label_name, label_value, local_x, matrix, ok, &
                                           ierr, aux_dm, local_a)
        implicit none (type, external)
        class(type_face_assembler), intent(in) :: self
        !> The DM the assembler was initialised with, as its C handle.
        type(c_ptr), intent(in) :: dm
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
        !> The auxiliary DM the assembler was initialised with.
        type(c_ptr), intent(in), optional :: aux_dm
        !> Local auxiliary vector of `aux_dm`.
        type(c_ptr), intent(in), optional :: local_a

        type(type_cell_data) :: cell_data
        real(real64), allocatable :: u(:), u_x(:, :), a(:), g0(:, :), g1(:, :, :), g2(:, :, :), g3(:, :, :, :)
        real(real64), allocatable :: element(:)
        integer(c_int), allocatable :: faces(:), cells(:)
        integer(int32) :: e, q, n, d
        logical :: face_ok, point_ok

        call check_aux(self%aux, present(aux_dm) .and. present(local_a))
        call PETSCFE_ASSEMBLY%get_label_faces(dm, label_name, int(label_value, c_int), faces, cells, ierr)
        if (ierr /= 0) return
        call allocate_cell(self%state, self%aux, self%dim, self%num_points, cell_data)
        n = self%state%num_components
        d = self%dim
        allocate (u(n), u_x(d, n), a(self%aux%num_components), g0(n, n), g1(d, n, n), g2(d, n, n), g3(d, d, n, n))
        allocate (element(self%state%num_dofs*self%state%num_dofs))
        g1(:, :, :) = 0.0_real64
        g2(:, :, :) = 0.0_real64
        g3(:, :, :, :) = 0.0_real64

        do e = 1, size(faces)
            call read_face(dm, local_x, faces(e), cells(e), cell_data, ierr)
            if (ierr == 0 .and. self%aux%num_dofs > 0) call read_aux_face(aux_dm, local_a, faces(e), cells(e), &
                                                                          cell_data, ierr)
            if (ierr /= 0) return
            element(:) = 0.0_real64
            face_ok = .true.
            do q = 1, self%num_points
                call interpolate_point(self%state, self%aux, cell_data, q, u, u_x, a)
                g0(:, :) = 0.0_real64
                point_ok = .true.
                call physics%compute_face_jacobian(boundary, cell_data%coordinates(:, q), cell_data%normal, u, u_x, a, &
                                                   g0, point_ok)
                face_ok = face_ok .and. point_ok
                call add_point_jacobian(self%state, d, cell_data, q, g0, g1, g2, g3, element)
            end do
            if (.not. face_ok) then
                element(:) = ieee_value(1.0_real64, ieee_quiet_nan)
                ok = .false.
            end if
            call PETSCFE_ASSEMBLY%add_matrix(dm, matrix, cells(e), element, ierr)
            if (ierr /= 0) return
        end do
    end subroutine compute_face_jacobian_terms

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
            error stop "An assembly needs the auxiliary DM and vector exactly when it was initialised with one"
        end if
    end subroutine check_aux

    !> Size a cell's work data to the layouts.
    subroutine allocate_cell(state, aux, dim, num_points, cell_data)
        implicit none (type, external)
        type(type_closure_layout), intent(in) :: state
        type(type_closure_layout), intent(in) :: aux
        integer(int32), intent(in) :: dim
        integer(int32), intent(in) :: num_points
        type(type_cell_data), intent(inout) :: cell_data

        if (state%num_dofs == 0) error stop "An assembler is used before it is initialised"
        allocate (cell_data%coefficients(state%num_dofs))
        allocate (cell_data%coordinates(dim, num_points), cell_data%measure(num_points), cell_data%normal(dim))
        allocate (cell_data%values(state%max_components, state%num_dofs, num_points))
        allocate (cell_data%gradients(dim, state%max_components, state%num_dofs, num_points))
        allocate (cell_data%aux_coefficients(aux%num_dofs))
        allocate (cell_data%aux_values(aux%max_components, aux%num_dofs, num_points))
        allocate (cell_data%aux_gradients(dim, aux%max_components, aux%num_dofs, num_points))
    end subroutine allocate_cell

    !> Read a cell's state closure and its physical basis.
    subroutine read_cell(dm, local_x, cell, cell_data, ierr)
        implicit none (type, external)
        type(c_ptr), intent(in) :: dm
        type(c_ptr), intent(in) :: local_x
        integer(c_int), intent(in) :: cell
        type(type_cell_data), intent(inout) :: cell_data
        integer(c_int), intent(inout) :: ierr

        call PETSCFE_ASSEMBLY%get_closure(dm, local_x, cell, cell_data%coefficients, ierr)
        if (ierr == 0) call PETSCFE_ASSEMBLY%get_basis(dm, cell, cell_data%coordinates, cell_data%measure, &
                                                       cell_data%values, cell_data%gradients, ierr)
    end subroutine read_cell

    !> Read a cell's auxiliary closure and the auxiliary basis at its points.
    subroutine read_aux_cell(aux_dm, local_a, cell, cell_data, ierr)
        implicit none (type, external)
        type(c_ptr), intent(in) :: aux_dm
        type(c_ptr), intent(in) :: local_a
        integer(c_int), intent(in) :: cell
        type(type_cell_data), intent(inout) :: cell_data
        integer(c_int), intent(inout) :: ierr

        real(real64) :: coordinates(size(cell_data%coordinates, 1), size(cell_data%coordinates, 2))
        real(real64) :: measure(size(cell_data%measure))

        call PETSCFE_ASSEMBLY%get_closure(aux_dm, local_a, cell, cell_data%aux_coefficients, ierr)
        if (ierr == 0) call PETSCFE_ASSEMBLY%get_basis(aux_dm, cell, coordinates, measure, cell_data%aux_values, &
                                                       cell_data%aux_gradients, ierr)
    end subroutine read_aux_cell

    !> Read a face's cell closure and the cell's physical basis at the face points.
    subroutine read_face(dm, local_x, face, cell, cell_data, ierr)
        implicit none (type, external)
        type(c_ptr), intent(in) :: dm
        type(c_ptr), intent(in) :: local_x
        integer(c_int), intent(in) :: face
        integer(c_int), intent(in) :: cell
        type(type_cell_data), intent(inout) :: cell_data
        integer(c_int), intent(inout) :: ierr

        call PETSCFE_ASSEMBLY%get_closure(dm, local_x, cell, cell_data%coefficients, ierr)
        if (ierr == 0) call PETSCFE_ASSEMBLY%get_face_basis(dm, face, cell, cell_data%coordinates, cell_data%normal, &
                                                            cell_data%measure, cell_data%values, cell_data%gradients, ierr)
    end subroutine read_face

    !> Read a face's auxiliary cell closure and the auxiliary basis at the face points.
    subroutine read_aux_face(aux_dm, local_a, face, cell, cell_data, ierr)
        implicit none (type, external)
        type(c_ptr), intent(in) :: aux_dm
        type(c_ptr), intent(in) :: local_a
        integer(c_int), intent(in) :: face
        integer(c_int), intent(in) :: cell
        type(type_cell_data), intent(inout) :: cell_data
        integer(c_int), intent(inout) :: ierr

        real(real64) :: coordinates(size(cell_data%coordinates, 1), size(cell_data%coordinates, 2))
        real(real64) :: normal(size(cell_data%normal)), measure(size(cell_data%measure))

        call PETSCFE_ASSEMBLY%get_closure(aux_dm, local_a, cell, cell_data%aux_coefficients, ierr)
        if (ierr == 0) call PETSCFE_ASSEMBLY%get_face_basis(aux_dm, face, cell, coordinates, normal, measure, &
                                                            cell_data%aux_values, cell_data%aux_gradients, ierr)
    end subroutine read_aux_face

    !> The state, its physical gradient and the auxiliary fields at one point.
    subroutine interpolate_point(state, aux, cell_data, q, u, u_x, a)
        implicit none (type, external)
        type(type_closure_layout), intent(in) :: state
        type(type_closure_layout), intent(in) :: aux
        type(type_cell_data), intent(in) :: cell_data
        integer(int32), intent(in) :: q
        real(real64), intent(inout) :: u(:)
        real(real64), intent(inout) :: u_x(:, :)
        real(real64), intent(inout) :: a(:)

        integer(int32) :: k, c, i

        u(:) = 0.0_real64
        u_x(:, :) = 0.0_real64
        do k = 1, state%num_dofs
            do c = 1, state%dof_components(k)
                i = state%dof_offset(k) + c
                u(i) = u(i) + cell_data%coefficients(k)*cell_data%values(c, k, q)
                u_x(:, i) = u_x(:, i) + cell_data%coefficients(k)*cell_data%gradients(:, c, k, q)
            end do
        end do
        a(:) = 0.0_real64
        do k = 1, aux%num_dofs
            do c = 1, aux%dof_components(k)
                i = aux%dof_offset(k) + c
                a(i) = a(i) + cell_data%aux_coefficients(k)*cell_data%aux_values(c, k, q)
            end do
        end do
    end subroutine interpolate_point

    !> Add one quadrature point's residual integrands to the element vector.
    subroutine add_point_residual(state, cell_data, q, f0, f1, element)
        implicit none (type, external)
        type(type_closure_layout), intent(in) :: state
        type(type_cell_data), intent(in) :: cell_data
        integer(int32), intent(in) :: q
        real(real64), intent(in) :: f0(:)
        real(real64), intent(in) :: f1(:, :)
        real(real64), intent(inout) :: element(:)

        real(real64) :: total
        integer(int32) :: k, c, i

        do k = 1, state%num_dofs
            total = 0.0_real64
            do c = 1, state%dof_components(k)
                i = state%dof_offset(k) + c
                total = total + cell_data%values(c, k, q)*f0(i) + dot_product(cell_data%gradients(:, c, k, q), f1(:, i))
            end do
            element(k) = element(k) + cell_data%measure(q)*total
        end do
    end subroutine add_point_residual

    !> Add one quadrature point's Jacobian integrands to the row-major element matrix.
    !>
    !> Each test dof's row is first contracted with \(g\) into the coefficients of
    !> the trial values and gradients, so the dof-by-dof loop costs \(O(n_c d)\).
    subroutine add_point_jacobian(state, dim, cell_data, q, g0, g1, g2, g3, element)
        implicit none (type, external)
        type(type_closure_layout), intent(in) :: state
        integer(int32), intent(in) :: dim
        type(type_cell_data), intent(in) :: cell_data
        integer(int32), intent(in) :: q
        real(real64), intent(in) :: g0(:, :)
        real(real64), intent(in) :: g1(:, :, :)
        real(real64), intent(in) :: g2(:, :, :)
        real(real64), intent(in) :: g3(:, :, :, :)
        real(real64), intent(inout) :: element(:)

        ! Coefficients of the trial value u_j and of the trial gradient (d, j).
        real(real64) :: by_value(state%num_components), by_gradient(dim, state%num_components)
        real(real64) :: total
        integer(int32) :: k, l, c, i, j, e, row

        do k = 1, state%num_dofs
            by_value(:) = 0.0_real64
            by_gradient(:, :) = 0.0_real64
            do c = 1, state%dof_components(k)
                i = state%dof_offset(k) + c
                by_value(:) = by_value(:) + cell_data%values(c, k, q)*g0(i, :)
                by_gradient(:, :) = by_gradient(:, :) + cell_data%values(c, k, q)*g1(:, i, :)
                do e = 1, dim
                    by_value(:) = by_value(:) + cell_data%gradients(e, c, k, q)*g2(e, i, :)
                    by_gradient(:, :) = by_gradient(:, :) + cell_data%gradients(e, c, k, q)*g3(e, :, i, :)
                end do
            end do
            row = (k - 1)*state%num_dofs
            do l = 1, state%num_dofs
                total = 0.0_real64
                do c = 1, state%dof_components(l)
                    j = state%dof_offset(l) + c
                    total = total + by_value(j)*cell_data%values(c, l, q) &
                            + dot_product(by_gradient(:, j), cell_data%gradients(:, c, l, q))
                end do
                element(row + l) = element(row + l) + cell_data%measure(q)*total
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
