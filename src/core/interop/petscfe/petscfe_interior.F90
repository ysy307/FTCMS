!> The faces between two cells, as elements that hold the closures of both.
!>
!> The points of a face are those of its first cell's face quadrature, and the
!> second cell is evaluated at the same physical points, which it finds in its own
!> reference cell. The layouts of the two cells are joined, so the loops that add a
!> boundary face to a vector and a matrix add a face between cells unchanged; the
!> unknowns face fields have on the face follow both, as on the boundary.
submodule(core_interop_petscfe_volume) petscfe_interior
    implicit none (type, external)

contains

    module procedure initialize_interior_assembler
        type(type_element_block), allocatable :: shapes(:)
        integer(c_int), allocatable :: faces(:), cells(:, :), face_shapes(:, :)
        logical, allocatable :: assembled(:)
        integer(c_int) :: c_start, c_end
        integer(int32) :: first, second, b, e

        call self%destroy()
        self%has_aux = present(aux_dm)
        call read_layouts(dm, self%dim, shapes, ierr, aux_dm)
        if (ierr == 0) call read_face_points(dm, shapes, ierr)
        if (ierr == 0) call PETSCFE_ASSEMBLY%get_cells(dm, c_start, c_end, ierr)
        if (ierr == 0) call PETSCFE_ASSEMBLY%get_interior_faces(dm, faces, cells, assembled, ierr)
        if (ierr /= 0) return
        self%num_faces = size(faces, kind=int32)
        allocate (face_shapes(2, self%num_faces))
        do e = 1, 2
            if (ierr == 0) call PETSCFE_ASSEMBLY%get_cell_shapes(dm, cells(e, :), face_shapes(e, :), ierr)
        end do
        allocate (self%blocks(size(shapes)**2))
        b = 0
        do first = 1, size(shapes, kind=int32)
            do second = 1, size(shapes, kind=int32)
                if (ierr /= 0) return
                b = b + 1
                self%blocks(b)%num_points = shapes(first)%num_points
                call join_layouts(shapes(first)%state, shapes(second)%state, self%blocks(b)%state)
                call join_layouts(shapes(first)%aux, shapes(second)%aux, self%blocks(b)%aux)
                call read_pairs(self, dm, c_start, b, shapes(first), shapes(second), faces, cells, assembled, &
                                pack([(e, e=1, self%num_faces)], face_shapes(1, :) == shapes(first)%shape &
                                     .and. face_shapes(2, :) == shapes(second)%shape), ierr, aux_dm)
            end do
        end do
    end procedure initialize_interior_assembler

    !> Give every shape's block the points of its face quadrature, which all shapes share.
    subroutine read_face_points(dm, shapes, ierr)
        implicit none (type, external)
        type(c_ptr), intent(in) :: dm
        type(type_element_block), intent(inout) :: shapes(:)
        integer(c_int), intent(inout) :: ierr

        integer(c_int) :: num_points
        integer(int32) :: b

        do b = 1, size(shapes, kind=int32)
            num_points = 0
            call PETSCFE_ASSEMBLY%get_face_sizes(dm, shapes(b)%shape, num_points, ierr)
            if (ierr /= 0) return
            shapes(b)%num_points = num_points
            if (num_points /= shapes(1)%num_points) error stop "The cell shapes of the mesh have different face quadratures"
        end do
    end subroutine read_face_points

    !> The layout of two closures one after the other, the components of the second after those of the first.
    pure subroutine join_layouts(first, second, joined)
        implicit none (type, external)
        type(type_closure_layout), intent(in) :: first
        type(type_closure_layout), intent(in) :: second
        type(type_closure_layout), intent(inout) :: joined

        joined%num_dofs = first%num_dofs + second%num_dofs
        joined%num_components = first%num_components + second%num_components
        joined%max_components = max(first%max_components, second%max_components)
        allocate (joined%dof_offset(joined%num_dofs), joined%dof_components(joined%num_dofs))
        if (joined%num_dofs == 0) return
        joined%dof_offset(:first%num_dofs) = first%dof_offset
        joined%dof_offset(first%num_dofs + 1:) = second%dof_offset + first%num_components
        joined%dof_components(:first%num_dofs) = first%dof_components
        joined%dof_components(first%num_dofs + 1:) = second%dof_components
    end subroutine join_layouts

    !> Read from PETSc what the mesh decides about the faces whose cells have one pair of shapes,
    !> and the unknowns face fields have on them.
    subroutine read_pairs(self, dm, first_cell, b, first, second, faces, cells, assembled, chosen, ierr, aux_dm)
        implicit none (type, external)
        class(type_interior_assembler), intent(inout) :: self
        type(c_ptr), intent(in) :: dm
        !> PETSc point number of the first local cell.
        integer(c_int), intent(in) :: first_cell
        !> The block, whose layouts are known.
        integer(int32), intent(in) :: b
        !> The layouts of the two shapes.
        type(type_element_block), intent(in) :: first
        type(type_element_block), intent(in) :: second
        !> Every face of the rank, its cells at (side, face) and whether it is assembled here.
        integer(c_int), intent(in) :: faces(:)
        integer(c_int), intent(in) :: cells(:, :)
        logical, intent(in) :: assembled(:)
        !> The faces of the block among them.
        integer(int32), intent(in) :: chosen(:)
        integer(c_int), intent(inout) :: ierr
        !> The auxiliary DM, exactly when the auxiliary layouts have dofs.
        type(c_ptr), intent(in), optional :: aux_dm

        real(real64) :: line(self%dim)
        integer(int32) :: e, n

        n = size(chosen, kind=int32)
        associate (block => self%blocks(b), table => self%blocks(b)%elements)
            table%num_elements = n
            table%num_points = block%num_points
            allocate (table%ordinals, source=chosen)
            allocate (table%assembled, source=assembled(chosen))
            allocate (table%neighbors, source=int(cells(:, chosen) - first_cell, int32) + 1_int32)
            allocate (table%coordinates(self%dim, block%num_points, n), table%measure(block%num_points, n))
            allocate (table%normals(self%dim, block%num_points, n), table%centers(self%dim, 2, n), table%extents(n))
            allocate (table%values(block%state%max_components, block%state%num_dofs, block%num_points, n))
            allocate (table%gradients(self%dim, block%state%max_components, block%state%num_dofs, block%num_points, n))
            allocate (table%aux_values(block%aux%max_components, block%aux%num_dofs, block%num_points, max(n, 1)), &
                      source=0.0_real64)
            call read_maps(dm, cells(:, chosen), first%state%num_dofs, second%state%num_dofs, table%dofs, table%signs, ierr, &
                           table%rows)
            if (ierr == 0 .and. present(aux_dm)) then
                call read_maps(aux_dm, cells(:, chosen), first%aux%num_dofs, second%aux%num_dofs, table%aux_dofs, &
                               table%aux_signs, ierr)
            else
                allocate (table%aux_dofs(0, n), table%aux_signs(0, n))
            end if
            do e = 1, n
                if (ierr /= 0) return
                call read_traces(dm, self%dim, faces(chosen(e)), cells(:, chosen(e)), first%state%num_dofs, &
                                 table%coordinates(:, :, e), table%normals(:, :, e), table%measure(:, e), &
                                 table%values(:, :, :, e), table%gradients(:, :, :, :, e), ierr)
                if (ierr == 0 .and. present(aux_dm)) then
                    call read_aux_traces(aux_dm, self%dim, faces(chosen(e)), cells(:, chosen(e)), first%aux%num_dofs, &
                                         table%aux_values(:, :, :, e), ierr)
                end if
                if (ierr == 0) call PETSCFE_ASSEMBLY%get_face_geometry(dm, faces(chosen(e)), cells(:, chosen(e)), &
                                                                       table%centers(:, :, e), table%extents(e), ierr)
                line = table%centers(:, 2, e) - table%centers(:, 1, e)
                self%skewness = max(self%skewness, 1.0_real64 - dot_product(line, table%normals(:, 1, e))/norm2(line))
            end do
        end associate
        if (ierr == 0) call add_face_unknowns(dm, self%blocks(b), faces(chosen), ierr)
    end subroutine read_pairs

    !> Where the dofs of both closures of some faces are kept, those of the first cells first.
    subroutine read_maps(dm, cells, num_first, num_second, dofs, signs, ierr, rows)
        implicit none (type, external)
        type(c_ptr), intent(in) :: dm
        !> The cells of each face at (side, face).
        integer(c_int), intent(in) :: cells(:, :)
        !> Dofs of the closure of a first cell and of a second.
        integer(int32), intent(in) :: num_first
        integer(int32), intent(in) :: num_second
        !> Positions, factors and rows at (k, face); reallocated.
        integer(c_int), allocatable, intent(inout) :: dofs(:, :)
        real(real64), allocatable, intent(inout) :: signs(:, :)
        integer(c_int), intent(inout) :: ierr
        integer(c_int), allocatable, intent(inout), optional :: rows(:, :)

        integer(c_int) :: first_dofs(num_first, size(cells, 2)), second_dofs(num_second, size(cells, 2))
        integer(c_int) :: first_rows(num_first, size(cells, 2)), second_rows(num_second, size(cells, 2))
        real(real64) :: first_signs(num_first, size(cells, 2)), second_signs(num_second, size(cells, 2))
        integer(int32) :: n

        n = size(cells, 2, kind=int32)
        if (present(rows)) then
            call PETSCFE_ASSEMBLY%get_closure_map(dm, cells(1, :), first_dofs, first_signs, ierr, first_rows)
            if (ierr == 0) call PETSCFE_ASSEMBLY%get_closure_map(dm, cells(2, :), second_dofs, second_signs, ierr, second_rows)
            allocate (rows(num_first + num_second, n))
            rows(:num_first, :) = first_rows
            rows(num_first + 1:, :) = second_rows
        else
            call PETSCFE_ASSEMBLY%get_closure_map(dm, cells(1, :), first_dofs, first_signs, ierr)
            if (ierr == 0) call PETSCFE_ASSEMBLY%get_closure_map(dm, cells(2, :), second_dofs, second_signs, ierr)
        end if
        allocate (dofs(num_first + num_second, n), signs(num_first + num_second, n))
        dofs(:num_first, :) = first_dofs
        dofs(num_first + 1:, :) = second_dofs
        signs(:num_first, :) = first_signs
        signs(num_first + 1:, :) = second_signs
    end subroutine read_maps

    !> The bases of both cells at the points of their face.
    subroutine read_traces(dm, dim, face, cells, num_first, coordinates, normals, measure, values, gradients, ierr)
        implicit none (type, external)
        type(c_ptr), intent(in) :: dm
        integer(int32), intent(in) :: dim
        integer(c_int), intent(in) :: face
        integer(c_int), intent(in) :: cells(:)
        !> Dofs of the first cell, which come first.
        integer(int32), intent(in) :: num_first
        real(real64), intent(inout) :: coordinates(:, :)
        real(real64), intent(inout) :: normals(:, :)
        real(real64), intent(inout) :: measure(:)
        real(real64), intent(inout) :: values(:, :, :)
        real(real64), intent(inout) :: gradients(:, :, :, :)
        integer(c_int), intent(inout) :: ierr

        real(real64) :: first_values(size(values, 1), num_first, size(values, 3))
        real(real64) :: first_gradients(dim, size(values, 1), num_first, size(values, 3))
        real(real64) :: second_values(size(values, 1), size(values, 2) - num_first, size(values, 3))
        real(real64) :: second_gradients(dim, size(values, 1), size(values, 2) - num_first, size(values, 3))

        call PETSCFE_ASSEMBLY%get_face_basis(dm, face, cells(1), coordinates, normals, measure, first_values, &
                                             first_gradients, ierr)
        if (ierr == 0) call PETSCFE_ASSEMBLY%get_trace_basis(dm, cells(2), coordinates, second_values, second_gradients, ierr)
        values(:, :num_first, :) = first_values
        values(:, num_first + 1:, :) = second_values
        gradients(:, :, :num_first, :) = first_gradients
        gradients(:, :, num_first + 1:, :) = second_gradients
    end subroutine read_traces

    !> The auxiliary bases of both cells at the points of their face.
    subroutine read_aux_traces(dm, dim, face, cells, num_first, values, ierr)
        implicit none (type, external)
        type(c_ptr), intent(in) :: dm
        integer(int32), intent(in) :: dim
        integer(c_int), intent(in) :: face
        integer(c_int), intent(in) :: cells(:)
        integer(int32), intent(in) :: num_first
        real(real64), intent(inout) :: values(:, :, :)
        integer(c_int), intent(inout) :: ierr

        real(real64) :: coordinates(dim, size(values, 3)), normals(dim, size(values, 3)), measure(size(values, 3))
        real(real64) :: gradients(dim, size(values, 1), size(values, 2), size(values, 3))

        call read_traces(dm, dim, face, cells, num_first, coordinates, normals, measure, values, gradients, ierr)
    end subroutine read_aux_traces

    module procedure destroy_interior_assembler
        if (allocated(self%blocks)) deallocate (self%blocks)
        self%has_aux = .false.
        self%num_faces = 0
        self%skewness = 0.0_real64
        self%dim = 0
    end procedure destroy_interior_assembler

    module procedure compute_interior_residual_terms
        real(c_double), pointer, contiguous :: x(:), f(:), a_values(:)
        type(c_ptr) :: x_handle, f_handle, a_handle
        integer(int32) :: b

        call check_aux(self%has_aux, present(local_a))
        call open_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
        if (ierr /= 0) return
        call PETSCFE_ASSEMBLY%open(local_f, f_handle, f, ierr)
        if (ierr /= 0) return
        do b = 1, size(self%blocks, kind=int32)
            call add_faces_residual(self%blocks(b), self%dim, physics, 0_int32, x, a_values, f, ok)
        end do
        call PETSCFE_ASSEMBLY%close(local_f, f_handle, f, ierr)
        if (ierr == 0) call close_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
    end procedure compute_interior_residual_terms

    module procedure compute_interior_jacobian_terms
        real(c_double), pointer, contiguous :: x(:), a_values(:)
        type(c_ptr) :: x_handle, a_handle
        integer(int32) :: b

        call check_aux(self%has_aux, present(local_a))
        call open_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
        do b = 1, size(self%blocks, kind=int32)
            if (ierr /= 0) return
            call add_faces_jacobian(self%blocks(b), self%dim, physics, 0_int32, x, a_values, matrix, ok, ierr)
        end do
        if (ierr == 0) call close_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
    end procedure compute_interior_jacobian_terms

    module procedure add_interior_moments
        real(c_double), pointer, contiguous :: x(:), a_values(:)
        type(c_ptr) :: x_handle, a_handle
        integer(int32) :: b

        call check_aux(self%has_aux, present(local_a))
        call open_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
        if (ierr /= 0) return
        do b = 1, size(self%blocks, kind=int32)
            call add_faces_moments(self%blocks(b), self%dim, physics, 0_int32, component, x, a_values, moments, ok)
        end do
        call close_state(local_x, x_handle, x, a_handle, a_values, ierr, local_a)
    end procedure add_interior_moments

    module procedure get_num_faces
        num_faces = self%num_faces
    end procedure get_num_faces

    module procedure get_num_interior_points
        num_points = 0
        if (allocated(self%blocks)) num_points = self%blocks(1)%num_points
    end procedure get_num_interior_points

    module procedure get_skewness
        skewness = self%skewness
    end procedure get_skewness

end submodule petscfe_interior
