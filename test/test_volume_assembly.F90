#include <petsc/finclude/petscdmplex.h>

!> Checks the cell-major volume assembly against PETSc's own pointwise assembly.
!>
!> Two nonlinear weak forms are each assembled twice on the same state: by PETSc
!> from pointwise kernels, and by `core_interop_petscfe_volume` from one physics
!> that returns every integrand of a point at once. The Lagrange form has a P1
!> scalar, a P2 scalar and a P1 vector. The flux form has the engine's
!> lowest-order Raviart-Thomas flux, a P0 pressure and a P1 temperature, so its
!> flux is mapped by the contravariant Piola transform and its facet dofs carry
!> PETSc's orientation flips. Each form couples every kind of term (\(g_0\) to
!> \(g_3\), every off-diagonal block, an anisotropic \(g_3\), and the
!> coordinates), so a transposed index, a wrong offset or a wrong map shows up as
!> a difference. Both a simplicial mesh and a distorted quadrilateral mesh, whose
!> cells are not affine, are checked.
!>
!> The boundary terms are checked the same way, against a natural boundary of
!> PETSc on one side of the mesh whose integrand depends on the state, on the
!> normal and on the point.
module test_volume_assembly_suite
    use, intrinsic :: iso_fortran_env, only: int32, real64, output_unit
    use, intrinsic :: iso_c_binding, only: c_bool, c_int, c_int32_t, c_double, c_ptr, c_funloc, c_null_funptr, &
                                           c_null_ptr
    use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
    use :: petscdmplex, only: DM_BOUNDARY_NONE, NORM_FROBENIUS, NORM_INFINITY, PETSC_COMM_WORLD, PETSC_FALSE, &
                              PETSC_NULL_DMLABEL, PETSC_NULL_OPTIONS, PETSC_TRUE, SAME_NONZERO_PATTERN, DMCreateDS, &
                              DMCreateLocalVector, DMCreateMatrix, DMDestroy, DMGetCoordinatesLocal, DMGetDS, &
                              DMPLEXREFINETOSIMPLEX, DMPlexCreateBoxMesh, DMPlexGetHeightStratum, &
                              DMPlexTransformApply, DMPlexTransformCreate, DMPlexTransformDestroy, &
                              DMPlexTransformSetDM, DMPlexTransformSetType, DMPlexTransformSetUp, &
                              DMSetCoordinatesLocal, DMSetField, MatAXPY, &
                              MatDestroy, MatNorm, PetscFECopyQuadrature, PetscFECreateDefault, PetscFECreateLagrange, &
                              PetscFEDestroy, PetscObjectCast, PetscOptionsSetValue, VecAXPY, VecDestroy, VecDuplicate, &
                              VecGetArray, VecNorm, VecRestoreArray, VecZeroEntries, tDM, tDMPlexTransform, tMat, &
                              tPetscDS, tPetscFE, tVec
    use :: core_interop_petscds, only: type_petscdm_hooks, type_petscds_weak_form
    use :: core_interop_petscfe_volume, only: abst_point_physics, type_face_assembler, type_volume_assembler
    implicit none (type, external)
    private

    public :: type_volume_assembly_test_suite

    !> Cell dimension of the test meshes.
    integer(int32), parameter :: NDIM = 2
    !> Components of the three fields of either form together.
    integer(int32), parameter :: NUM_COMPONENTS = 4
    !> The two weak forms.
    integer(int32), parameter :: LAGRANGE_FORM = 1, FLUX_FORM = 2
    !> Field numbers, from 1, of the Lagrange form (a, b, c) and the flux form (q, p, t).
    integer(int32), parameter :: FIELD_A = 1, FIELD_B = 2, FIELD_C = 3
    integer(int32), parameter :: FIELD_Q = 1, FIELD_P = 2, FIELD_T = 3
    !> Components before and in each field, by field and form.
    integer(int32), parameter :: FIELD_OFFSET(3, 2) = reshape([0, 1, 2, 0, 2, 3], [3, 2])
    integer(int32), parameter :: FIELD_COMPONENTS(3, 2) = reshape([1, 1, 2, 2, 1, 1], [3, 2])
    !> Components of the pressure and the temperature in the flux form; the flux holds 1 and 2.
    integer(int32), parameter :: PRESSURE = 3, TEMPERATURE = 4
    !> The advection velocity of the couplings of either form.
    real(real64), parameter :: VELOCITY(NDIM) = [1.0_real64, 2.0_real64]
    !> Weight of the flux-gradient term of the flux form.
    real(real64), parameter :: FLUX_DIFFUSION = 0.3_real64
    !> Quadrature order of the flux form, whose rule every field of it shares.
    integer(int32), parameter :: FLUX_QUADRATURE_ORDER = 2
    !> The engine's lowest-order Raviart-Thomas spaces (`set_flux_space_options` of
    !> `app_ftcms_setup`, after PETSc's `snes/tutorials/ex24.c`) as option suffixes and
    !> values: the trimmed space on a simplex, the sum of two tensor spaces on a
    !> quadrilateral, and the dual space of both.
    character(*), parameter :: SIMPLEX_FLUX_OPTIONS(2, 4) = reshape([character(48) :: &
        "petscspace_type", "ptrimmed", "petscspace_degree", "0", &
        "petscspace_components", "2", "petscspace_ptrimmed_form_degree", "-1"], [2, 4])
    character(*), parameter :: QUADRILATERAL_FLUX_OPTIONS(2, 18) = reshape([character(48) :: &
        "petscspace_type", "sum", "petscspace_degree", "1", &
        "petscspace_variables", "2", "petscspace_components", "2", &
        "petscspace_sum_spaces", "2", "petscspace_sum_concatenate", "true", &
        "sumcomp_0_petscspace_variables", "2", "sumcomp_0_petscspace_type", "tensor", &
        "sumcomp_0_petscspace_tensor_spaces", "2", "sumcomp_0_petscspace_tensor_uniform", "false", &
        "sumcomp_0_tensorcomp_0_petscspace_degree", "1", "sumcomp_0_tensorcomp_1_petscspace_degree", "0", &
        "sumcomp_1_petscspace_variables", "2", "sumcomp_1_petscspace_type", "tensor", &
        "sumcomp_1_petscspace_tensor_spaces", "2", "sumcomp_1_petscspace_tensor_uniform", "false", &
        "sumcomp_1_tensorcomp_0_petscspace_degree", "0", "sumcomp_1_tensorcomp_1_petscspace_degree", "1"], [2, 18])
    character(*), parameter :: FLUX_DUAL_OPTIONS(2, 5) = reshape([character(48) :: &
        "petscdualspace_type", "lagrange", "petscdualspace_order", "1", &
        "petscdualspace_form_degree", "-1", "petscdualspace_lagrange_trimmed", "true", &
        "petscdualspace_lagrange_continuity", "true"], [2, 5])
    !> Relative difference the two assemblies may differ by: round-off only.
    real(real64), parameter :: TOLERANCE = 1.0e-12_real64
    !> The side of the mesh that carries the natural boundary, and the key its terms are asked with.
    character(*), parameter :: BOUNDARY_LABEL = "Face Sets"
    integer(int32), parameter :: BOUNDARY_VALUE = 1, BOUNDARY_KEY = 7

    !> Every integrand of the test form at one point.
    type :: type_test_point
        private
        real(real64) :: f0(NUM_COMPONENTS) = 0.0_real64
        real(real64) :: f1(NDIM, NUM_COMPONENTS) = 0.0_real64
        real(real64) :: g0(NUM_COMPONENTS, NUM_COMPONENTS) = 0.0_real64
        real(real64) :: g1(NDIM, NUM_COMPONENTS, NUM_COMPONENTS) = 0.0_real64
        real(real64) :: g2(NDIM, NUM_COMPONENTS, NUM_COMPONENTS) = 0.0_real64
        real(real64) :: g3(NDIM, NDIM, NUM_COMPONENTS, NUM_COMPONENTS) = 0.0_real64
    contains
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: evaluate => evaluate_test_point
        procedure, private, pass(self) :: add_lagrange_form
        procedure, private, pass(self) :: add_flux_form
    end type type_test_point

    !> One test form as an assembler physics, counting the points it is asked for.
    type, extends(abst_point_physics) :: type_test_physics
        private
        !> The weak form evaluated.
        integer(int32) :: form = LAGRANGE_FORM
        !> Points asked for since the last reset.
        integer(int32) :: calls = 0
        !> Cell ordinal whose points are refused; zero refuses none.
        integer(int32) :: refused_cell = 0
    contains
        ! ---- Mutator ----
        procedure, public, pass(self) :: reset => reset_test_physics
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: compute_point_residual => compute_test_residual
        procedure, public, pass(self) :: compute_point_jacobian => compute_test_jacobian
        procedure, public, pass(self) :: compute_face_residual => compute_test_face_residual
        procedure, public, pass(self) :: compute_face_jacobian => compute_test_face_jacobian
        ! ---- Getter ----
        procedure, public, pass(self) :: get_calls
    end type type_test_physics

    !> The suite.
    type :: type_volume_assembly_test_suite
        private
        !> Checks that failed.
        integer(int32) :: failures = 0
    contains
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: run => run_volume_assembly_tests
        procedure, private, pass(self) :: check_mesh
        procedure, private, pass(self) :: check_residual
        procedure, private, pass(self) :: check_jacobian
        procedure, private, pass(self) :: check_refusal
        procedure, private, pass(self) :: check_boundary
        procedure, private, pass(self) :: check_true
    end type type_volume_assembly_test_suite

contains

    ! ---- type_volume_assembly_test_suite ----

    !> Run every check of both forms on a simplicial and on a distorted quadrilateral mesh.
    subroutine run_volume_assembly_tests(self)
        implicit none (type, external)
        class(type_volume_assembly_test_suite), intent(inout) :: self

        integer(int32) :: form

        do form = LAGRANGE_FORM, FLUX_FORM
            call self%check_mesh(.true., form, .false.)
            call self%check_mesh(.false., form, .false.)
            call self%check_mesh(.true., form, .true.)
            call self%check_mesh(.false., form, .true.)
        end do
        if (self%failures > 0) then
            write (output_unit, '(a, i0, a)') "volume assembly: ", self%failures, " check(s) failed"
            error stop 1
        end if
        write (output_unit, '(a)') "volume assembly: all checks passed"
    end subroutine run_volume_assembly_tests

    !> Build one form's three-field problem on one mesh and compare both assemblies.
    subroutine check_mesh(self, simplex, form, with_side)
        implicit none (type, external)
        class(type_volume_assembly_test_suite), intent(inout) :: self
        !> Triangles when true, quadrilaterals otherwise.
        logical, intent(in) :: simplex
        !> `LAGRANGE_FORM` or `FLUX_FORM`.
        integer(int32), intent(in) :: form
        !> Give the problem a natural boundary and compare that; the volume terms otherwise.
        logical, intent(in) :: with_side

        type(type_volume_assembler) :: assembler
        type(type_test_physics) :: physics
        type(type_petscdm_hooks) :: hooks
        integer(c_int) :: index
        DM :: dm
        Vec :: state
        PetscErrorCode :: ierr
        integer(c_int) :: cerr
        character(32) :: label

        label = "Lagrange form on "
        if (form == FLUX_FORM) label = "flux form on "
        if (simplex) then
            label = trim(label)//" triangles"
        else
            label = trim(label)//" quadrilaterals"
        end if
        physics = type_test_physics(form=form)
        call build_problem(simplex, form, dm, ierr)
        call require(ierr, "build the test problem")
        cerr = 0
        if (with_side) then
            call hooks%initialize(transfer(dm%v, c_null_ptr))
            call hooks%add_boundary_natural("side", BOUNDARY_LABEL, int(BOUNDARY_VALUE, c_int), &
                                            int(merge(FIELD_Q, FIELD_C, form == FLUX_FORM) - 1, c_int), &
                                            c_funloc(bd_f0_side), c_funloc(bd_g0_side), index, cerr)
            call require(cerr, "add the natural boundary")
        end if
        call DMCreateLocalVector(dm, state, ierr)
        call require(ierr, "create the state")
        call fill_state(state)
        call assembler%initialize(transfer(dm%v, c_null_ptr), cerr)
        call require(cerr, "initialise the assembler")

        if (with_side) then
            call self%check_boundary(dm, state, assembler, physics, label)
        else
            call self%check_residual(dm, state, assembler, physics, label)
            call self%check_jacobian(dm, state, assembler, physics, label)
            call self%check_refusal(dm, state, assembler, physics, label)
        end if

        call assembler%destroy()
        call VecDestroy(state, ierr)
        call require(ierr, "destroy the state")
        call DMDestroy(dm, ierr)
        call require(ierr, "destroy the mesh")
    end subroutine check_mesh

    !> The volume residual equals PETSc's, and the physics is asked once per point.
    subroutine check_residual(self, dm, state, assembler, physics, label)
        implicit none (type, external)
        class(type_volume_assembly_test_suite), intent(inout) :: self
        DM, intent(in) :: dm
        Vec, intent(in) :: state
        type(type_volume_assembler), intent(in) :: assembler
        type(type_test_physics), intent(inout) :: physics
        character(*), intent(in) :: label

        Vec :: reference, assembled
        PetscErrorCode :: ierr
        PetscReal :: difference, magnitude
        integer(c_int) :: cerr
        logical :: ok
        type(type_petscdm_hooks) :: hooks

        call VecDuplicate(state, reference, ierr)
        call require(ierr, "create the reference residual")
        call VecDuplicate(state, assembled, ierr)
        call require(ierr, "create the assembled residual")
        call VecZeroEntries(reference, ierr)
        call require(ierr, "zero the reference residual")
        call VecZeroEntries(assembled, ierr)
        call require(ierr, "zero the assembled residual")

        cerr = 0
        call hooks%initialize(transfer(dm%v, c_null_ptr))
        call hooks%compute_snes_local_residual_fem(transfer(state%v, c_null_ptr), transfer(reference%v, c_null_ptr), &
                                                   c_null_ptr, cerr)
        call require(cerr, "assemble PETSc's residual")
        call physics%reset(0)
        ok = .true.
        call assembler%compute_residual(physics, transfer(state%v, c_null_ptr), &
                                        transfer(assembled%v, c_null_ptr), ok, cerr)
        call require(cerr, "assemble the residual")
        call self%check_true(ok, "the residual accepts every point", label)
        call self%check_true(physics%get_calls() == count_cells(dm)*assembler%get_num_points(), &
                             "the residual asks once per quadrature point", label)

        call VecNorm(reference, NORM_INFINITY, magnitude, ierr)
        call require(ierr, "measure the reference residual")
        call VecAXPY(assembled, -1.0_real64, reference, ierr)
        call require(ierr, "subtract the residuals")
        call VecNorm(assembled, NORM_INFINITY, difference, ierr)
        call require(ierr, "measure the residual difference")
        call self%check_true(magnitude > 0.0_real64 .and. difference <= TOLERANCE*magnitude, &
                             "the residual matches PETSc's", label)

        call VecDestroy(reference, ierr)
        call require(ierr, "destroy the reference residual")
        call VecDestroy(assembled, ierr)
        call require(ierr, "destroy the assembled residual")
    end subroutine check_residual

    !> The volume Jacobian equals PETSc's, and the physics is asked once per point.
    subroutine check_jacobian(self, dm, state, assembler, physics, label)
        implicit none (type, external)
        class(type_volume_assembly_test_suite), intent(inout) :: self
        DM, intent(in) :: dm
        Vec, intent(in) :: state
        type(type_volume_assembler), intent(in) :: assembler
        type(type_test_physics), intent(inout) :: physics
        character(*), intent(in) :: label

        Mat :: reference, assembled
        PetscErrorCode :: ierr
        PetscReal :: difference, magnitude
        integer(c_int) :: cerr
        logical :: ok
        type(type_petscdm_hooks) :: hooks

        call DMCreateMatrix(dm, reference, ierr)
        call require(ierr, "create the reference Jacobian")
        call DMCreateMatrix(dm, assembled, ierr)
        call require(ierr, "create the assembled Jacobian")

        cerr = 0
        call hooks%initialize(transfer(dm%v, c_null_ptr))
        call hooks%compute_snes_local_jacobian_fem(transfer(state%v, c_null_ptr), transfer(reference%v, c_null_ptr), &
                                                   transfer(reference%v, c_null_ptr), c_null_ptr, cerr)
        call require(cerr, "assemble PETSc's Jacobian")
        call physics%reset(0)
        ok = .true.
        call assembler%compute_jacobian(physics, transfer(state%v, c_null_ptr), &
                                        transfer(assembled%v, c_null_ptr), ok, cerr)
        call require(cerr, "assemble the Jacobian")
        call self%check_true(ok, "the Jacobian accepts every point", label)
        call self%check_true(physics%get_calls() == count_cells(dm)*assembler%get_num_points(), &
                             "the Jacobian asks once per quadrature point", label)

        call MatNorm(reference, NORM_FROBENIUS, magnitude, ierr)
        call require(ierr, "measure the reference Jacobian")
        call MatAXPY(assembled, -1.0_real64, reference, SAME_NONZERO_PATTERN, ierr)
        call require(ierr, "subtract the Jacobians")
        call MatNorm(assembled, NORM_FROBENIUS, difference, ierr)
        call require(ierr, "measure the Jacobian difference")
        call self%check_true(magnitude > 0.0_real64 .and. difference <= TOLERANCE*magnitude, &
                             "the Jacobian matches PETSc's", label)

        call MatDestroy(reference, ierr)
        call require(ierr, "destroy the reference Jacobian")
        call MatDestroy(assembled, ierr)
        call require(ierr, "destroy the assembled Jacobian")
    end subroutine check_jacobian

    !> With a natural boundary on one side, volume and face terms together equal PETSc's.
    !>
    !> The boundary is added to the DM here, so this check comes after the volume ones.
    subroutine check_boundary(self, dm, state, assembler, physics, label)
        implicit none (type, external)
        class(type_volume_assembly_test_suite), intent(inout) :: self
        DM, intent(in) :: dm
        Vec, intent(in) :: state
        type(type_volume_assembler), intent(in) :: assembler
        type(type_test_physics), intent(inout) :: physics
        character(*), intent(in) :: label

        type(type_face_assembler) :: faces
        type(type_petscdm_hooks) :: hooks
        type(c_ptr) :: dm_handle, state_handle
        Vec :: reference, assembled, without
        Mat :: reference_matrix, assembled_matrix
        PetscErrorCode :: ierr
        PetscReal :: difference, magnitude, boundary
        integer(c_int) :: cerr
        logical :: ok

        dm_handle = transfer(dm%v, c_null_ptr)
        state_handle = transfer(state%v, c_null_ptr)
        call VecDuplicate(state, reference, ierr)
        call require(ierr, "create the reference residual")
        call VecDuplicate(state, assembled, ierr)
        call require(ierr, "create the assembled residual")
        call VecDuplicate(state, without, ierr)
        call require(ierr, "create the volume residual")
        call VecZeroEntries(reference, ierr)
        call require(ierr, "zero the reference residual")
        call VecZeroEntries(assembled, ierr)
        call require(ierr, "zero the assembled residual")
        call VecZeroEntries(without, ierr)
        call require(ierr, "zero the volume residual")

        cerr = 0
        call hooks%initialize(dm_handle)
        call hooks%compute_snes_local_residual_fem(state_handle, transfer(reference%v, c_null_ptr), c_null_ptr, cerr)
        call require(cerr, "assemble PETSc's residual")
        call faces%initialize(dm_handle, cerr)
        call require(cerr, "initialise the face assembler")
        call physics%reset(0)
        ok = .true.
        call assembler%compute_residual(physics, state_handle, transfer(assembled%v, c_null_ptr), ok, cerr)
        call require(cerr, "assemble the volume residual")
        call VecAXPY(without, 1.0_real64, assembled, ierr)
        call require(ierr, "keep the volume residual")
        call faces%compute_residual(physics, BOUNDARY_KEY, BOUNDARY_LABEL, BOUNDARY_VALUE, state_handle, &
                                    transfer(assembled%v, c_null_ptr), ok, cerr)
        call require(cerr, "assemble the boundary residual")
        call self%check_true(ok, "the boundary accepts every point", label)
        call VecAXPY(without, -1.0_real64, reference, ierr)
        call require(ierr, "isolate PETSc's boundary residual")
        call VecNorm(without, NORM_INFINITY, boundary, ierr)
        call require(ierr, "measure the boundary residual")
        call VecNorm(reference, NORM_INFINITY, magnitude, ierr)
        call require(ierr, "measure the reference residual")
        call VecAXPY(assembled, -1.0_real64, reference, ierr)
        call require(ierr, "subtract the residuals")
        call VecNorm(assembled, NORM_INFINITY, difference, ierr)
        call require(ierr, "measure the residual difference")
        call self%check_true(boundary > 1.0e-3_real64*magnitude, "PETSc's boundary residual is not negligible", label)
        call self%check_true(difference <= TOLERANCE*magnitude, "the boundary residual matches PETSc's", label)

        call DMCreateMatrix(dm, reference_matrix, ierr)
        call require(ierr, "create the reference Jacobian")
        call DMCreateMatrix(dm, assembled_matrix, ierr)
        call require(ierr, "create the assembled Jacobian")
        call hooks%compute_snes_local_jacobian_fem(state_handle, transfer(reference_matrix%v, c_null_ptr), &
                                                   transfer(reference_matrix%v, c_null_ptr), c_null_ptr, cerr)
        call require(cerr, "assemble PETSc's Jacobian")
        call faces%compute_jacobian(physics, BOUNDARY_KEY, BOUNDARY_LABEL, BOUNDARY_VALUE, state_handle, &
                                    transfer(assembled_matrix%v, c_null_ptr), ok, cerr)
        call require(cerr, "assemble the boundary Jacobian")
        call assembler%compute_jacobian(physics, state_handle, transfer(assembled_matrix%v, c_null_ptr), ok, cerr)
        call require(cerr, "assemble the volume Jacobian")
        call MatNorm(reference_matrix, NORM_FROBENIUS, magnitude, ierr)
        call require(ierr, "measure the reference Jacobian")
        call MatAXPY(assembled_matrix, -1.0_real64, reference_matrix, SAME_NONZERO_PATTERN, ierr)
        call require(ierr, "subtract the Jacobians")
        call MatNorm(assembled_matrix, NORM_FROBENIUS, difference, ierr)
        call require(ierr, "measure the Jacobian difference")
        call self%check_true(ok .and. difference <= TOLERANCE*magnitude, "the boundary Jacobian matches PETSc's", label)

        call faces%destroy()
        call MatDestroy(reference_matrix, ierr)
        call require(ierr, "destroy the reference Jacobian")
        call MatDestroy(assembled_matrix, ierr)
        call require(ierr, "destroy the assembled Jacobian")
        call VecDestroy(without, ierr)
        call require(ierr, "destroy the volume residual")
        call VecDestroy(reference, ierr)
        call require(ierr, "destroy the reference residual")
        call VecDestroy(assembled, ierr)
        call require(ierr, "destroy the assembled residual")
    end subroutine check_boundary

    !> A refused point reports failure and poisons its cell's rows, and only those.
    subroutine check_refusal(self, dm, state, assembler, physics, label)
        implicit none (type, external)
        class(type_volume_assembly_test_suite), intent(inout) :: self
        DM, intent(in) :: dm
        Vec, intent(in) :: state
        type(type_volume_assembler), intent(in) :: assembler
        type(type_test_physics), intent(inout) :: physics
        character(*), intent(in) :: label

        Vec :: assembled
        PetscScalar, pointer :: raw(:)
        PetscErrorCode :: ierr
        integer(c_int) :: cerr
        integer(int32) :: poisoned, entries
        logical :: ok

        call VecDuplicate(state, assembled, ierr)
        call require(ierr, "create the residual")
        call VecZeroEntries(assembled, ierr)
        call require(ierr, "zero the residual")
        call physics%reset(1)
        ok = .true.
        cerr = 0
        call assembler%compute_residual(physics, transfer(state%v, c_null_ptr), &
                                        transfer(assembled%v, c_null_ptr), ok, cerr)
        call require(cerr, "assemble the refused residual")
        call self%check_true(.not. ok, "a refused point is reported", label)

        nullify (raw)
        call VecGetArray(assembled, raw, ierr)
        call require(ierr, "read the residual")
        if (.not. associated(raw)) error stop "PETSc gave no residual array"
        poisoned = count(ieee_is_nan(raw))
        entries = size(raw, kind=int32)
        call VecRestoreArray(assembled, raw, ierr)
        call require(ierr, "restore the residual")
        call self%check_true(poisoned > 0 .and. poisoned < entries, "only the refused cell's rows are NaN", label)
        call physics%reset(0)

        call VecDestroy(assembled, ierr)
        call require(ierr, "destroy the residual")
    end subroutine check_refusal

    !> Record one check.
    subroutine check_true(self, condition, what, label)
        implicit none (type, external)
        class(type_volume_assembly_test_suite), intent(inout) :: self
        logical, intent(in) :: condition
        character(*), intent(in) :: what
        !> The form and the mesh checked.
        character(*), intent(in) :: label

        if (condition) return
        self%failures = self%failures + 1
        write (output_unit, '(a, a, a, a)') "FAIL (", trim(label), "): ", what
    end subroutine check_true

    ! ---- type_test_physics ----

    !> Forget the calls and choose the cell to refuse.
    subroutine reset_test_physics(self, refused_cell)
        implicit none (type, external)
        class(type_test_physics), intent(inout) :: self
        !> Cell ordinal to refuse; zero refuses none.
        integer(int32), intent(in) :: refused_cell

        self%calls = 0
        self%refused_cell = refused_cell
    end subroutine reset_test_physics

    !> The residual integrands of the test form.
    subroutine compute_test_residual(self, cell, point, x, u, u_x, a, f0, f1, ok)
        implicit none (type, external)
        class(type_test_physics), intent(inout) :: self
        integer(int32), intent(in) :: cell
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: f0(:)
        real(real64), intent(inout) :: f1(:, :)
        logical, intent(inout) :: ok

        type(type_test_point) :: values

        if (point < 1) error stop "A quadrature point is numbered from 1"
        if (size(a) /= 0) error stop "The test assembly has no auxiliary fields"
        self%calls = self%calls + 1
        ok = cell /= self%refused_cell
        call values%evaluate(self%form, x, u, u_x)
        f0(:) = values%f0
        f1(:, :) = values%f1
    end subroutine compute_test_residual

    !> The Jacobian integrands of the test form.
    subroutine compute_test_jacobian(self, cell, point, x, u, u_x, a, g0, g1, g2, g3, ok)
        implicit none (type, external)
        class(type_test_physics), intent(inout) :: self
        integer(int32), intent(in) :: cell
        integer(int32), intent(in) :: point
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: g0(:, :)
        real(real64), intent(inout) :: g1(:, :, :)
        real(real64), intent(inout) :: g2(:, :, :)
        real(real64), intent(inout) :: g3(:, :, :, :)
        logical, intent(inout) :: ok

        type(type_test_point) :: values

        if (point < 1) error stop "A quadrature point is numbered from 1"
        if (size(a) /= 0) error stop "The test assembly has no auxiliary fields"
        self%calls = self%calls + 1
        ok = cell /= self%refused_cell
        call values%evaluate(self%form, x, u, u_x)
        g0(:, :) = values%g0
        g1(:, :, :) = values%g1
        g2(:, :, :) = values%g2
        g3(:, :, :, :) = values%g3
    end subroutine compute_test_jacobian

    !> The boundary residual integrand of the test form.
    subroutine compute_test_face_residual(self, boundary, x, normal, u, u_x, a, f0, ok)
        implicit none (type, external)
        class(type_test_physics), intent(inout) :: self
        integer(int32), intent(in) :: boundary
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: normal(:)
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: f0(:)
        logical, intent(inout) :: ok

        real(real64) :: slope(NDIM, NDIM)
        integer(int32) :: first, scalar

        ok = boundary == BOUNDARY_KEY .and. size(a) == 0 .and. size(u_x, 2) == NUM_COMPONENTS
        first = merge(0, 2, self%form == FLUX_FORM)
        scalar = merge(TEMPERATURE, 1, self%form == FLUX_FORM)
        call evaluate_side(u(first + 1:first + NDIM), u(scalar), normal, x, self%form == FLUX_FORM, &
                           f0(first + 1:first + NDIM), slope)
    end subroutine compute_test_face_residual

    !> The boundary Jacobian integrand of the test form: its same-field block,
    !> the only one PETSc's natural boundary is given here.
    subroutine compute_test_face_jacobian(self, boundary, x, normal, u, u_x, a, g0, ok)
        implicit none (type, external)
        class(type_test_physics), intent(inout) :: self
        integer(int32), intent(in) :: boundary
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: normal(:)
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)
        real(real64), intent(in) :: a(:)
        real(real64), intent(inout) :: g0(:, :)
        logical, intent(inout) :: ok

        real(real64) :: value(NDIM)
        integer(int32) :: first, scalar

        ok = boundary == BOUNDARY_KEY .and. size(a) == 0 .and. size(u_x, 2) == NUM_COMPONENTS
        first = merge(0, 2, self%form == FLUX_FORM)
        scalar = merge(TEMPERATURE, 1, self%form == FLUX_FORM)
        call evaluate_side(u(first + 1:first + NDIM), u(scalar), normal, x, self%form == FLUX_FORM, value, &
                           g0(first + 1:first + NDIM, first + 1:first + NDIM))
    end subroutine compute_test_face_jacobian

    !> Points asked for since the last reset.
    pure function get_calls(self) result(calls)
        implicit none (type, external)
        class(type_test_physics), intent(in) :: self
        integer(int32) :: calls

        calls = self%calls
    end function get_calls

    ! ---- type_test_point ----

    !> Every integrand of one form at one point.
    subroutine evaluate_test_point(self, form, x, u, u_x)
        implicit none (type, external)
        class(type_test_point), intent(inout) :: self
        !> `LAGRANGE_FORM` or `FLUX_FORM`.
        integer(int32), intent(in) :: form
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)

        self%f0(:) = 0.0_real64
        self%f1(:, :) = 0.0_real64
        self%g0(:, :) = 0.0_real64
        self%g1(:, :, :) = 0.0_real64
        self%g2(:, :, :) = 0.0_real64
        self%g3(:, :, :, :) = 0.0_real64
        if (form == FLUX_FORM) then
            call self%add_flux_form(x, u, u_x)
        else
            call self%add_lagrange_form(x, u, u_x)
        end if
    end subroutine evaluate_test_point

    !> The Lagrange form and its exact derivatives:
    !>
    !> \[
    !>   f_{0,a}=a^2b+\mathbf v\cdot\nabla b+c_1,\quad
    !>   \mathbf f_{1,a}=(1+a^2)\nabla a+(\partial_2a,0),
    !> \]
    !> \[
    !>   f_{0,b}=b-a+x_1,\quad \mathbf f_{1,b}=(2+a)\nabla b,\quad
    !>   f_{0,c_i}=c_ib,\quad \mathbf f_{1,c_i}=\nabla c_i.
    !> \]
    subroutine add_lagrange_form(self, x, u, u_x)
        implicit none (type, external)
        class(type_test_point), intent(inout) :: self
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)

        real(real64) :: a, b
        integer(int32) :: d, i

        a = u(1)
        b = u(2)
        self%f0(1) = a*a*b + dot_product(VELOCITY, u_x(:, 2)) + u(3)
        self%f1(:, 1) = (1.0_real64 + a*a)*u_x(:, 1)
        self%f1(1, 1) = self%f1(1, 1) + u_x(2, 1)
        self%g0(1, 1) = 2.0_real64*a*b
        self%g0(1, 2) = a*a
        self%g0(1, 3) = 1.0_real64
        self%g1(:, 1, 2) = VELOCITY
        self%g2(:, 1, 1) = 2.0_real64*a*u_x(:, 1)
        self%g3(1, 2, 1, 1) = 1.0_real64

        self%f0(2) = b - a + x(1)
        self%f1(:, 2) = (2.0_real64 + a)*u_x(:, 2)
        self%g0(2, 1) = -1.0_real64
        self%g0(2, 2) = 1.0_real64
        self%g2(:, 2, 1) = u_x(:, 2)

        do d = 1, NDIM
            self%g3(d, d, 1, 1) = self%g3(d, d, 1, 1) + 1.0_real64 + a*a
            self%g3(d, d, 2, 2) = 2.0_real64 + a
        end do
        do i = 3, NUM_COMPONENTS
            self%f0(i) = u(i)*b
            self%f1(:, i) = u_x(:, i)
            self%g0(i, i) = b
            self%g0(i, 2) = u(i)
            do d = 1, NDIM
                self%g3(d, d, i, i) = 1.0_real64
            end do
        end do
    end subroutine add_lagrange_form

    !> The flux form and its exact derivatives, with \(\varepsilon\) the flux diffusion:
    !>
    !> \[
    !>   \mathbf f_{0,q}=(1+p^2)\mathbf q+\mathbf v\,t,\quad
    !>   f_{1,q,ei}=-p\,\delta_{ei}+\varepsilon\left(\partial_eq_i+\tfrac12\partial_iq_e\right),
    !> \]
    !> \[
    !>   f_{0,p}=\nabla\cdot\mathbf q+pt+x_1,\quad
    !>   f_{0,t}=t-p+\mathbf v\cdot\mathbf q,\quad
    !>   \mathbf f_{1,t}=(2+p)\nabla t+t\,\mathbf q.
    !> \]
    !>
    !> The P0 pressure has no gradient, so it has no \(\mathbf f_1\).
    subroutine add_flux_form(self, x, u, u_x)
        implicit none (type, external)
        class(type_test_point), intent(inout) :: self
        real(real64), intent(in) :: x(:)
        real(real64), intent(in) :: u(:)
        real(real64), intent(in) :: u_x(:, :)

        real(real64) :: p, t
        integer(int32) :: e, i

        p = u(PRESSURE)
        t = u(TEMPERATURE)
        do i = 1, NDIM
            self%f0(i) = (1.0_real64 + p*p)*u(i) + VELOCITY(i)*t
            self%g0(i, i) = 1.0_real64 + p*p
            self%g0(i, PRESSURE) = 2.0_real64*p*u(i)
            self%g0(i, TEMPERATURE) = VELOCITY(i)
            do e = 1, NDIM
                self%f1(e, i) = FLUX_DIFFUSION*(u_x(e, i) + 0.5_real64*u_x(i, e))
                self%g3(e, e, i, i) = self%g3(e, e, i, i) + FLUX_DIFFUSION
                self%g3(e, i, i, e) = self%g3(e, i, i, e) + 0.5_real64*FLUX_DIFFUSION
            end do
            self%f1(i, i) = self%f1(i, i) - p
            self%g2(i, i, PRESSURE) = -1.0_real64

            self%f0(PRESSURE) = self%f0(PRESSURE) + u_x(i, i)
            self%g1(i, PRESSURE, i) = 1.0_real64

            self%g0(TEMPERATURE, i) = VELOCITY(i)
            self%g2(i, TEMPERATURE, i) = t
            self%g2(i, TEMPERATURE, PRESSURE) = u_x(i, TEMPERATURE)
            self%g2(i, TEMPERATURE, TEMPERATURE) = u(i)
            self%g3(i, i, TEMPERATURE, TEMPERATURE) = 2.0_real64 + p
        end do
        self%f0(PRESSURE) = self%f0(PRESSURE) + p*t + x(1)
        self%g0(PRESSURE, PRESSURE) = t
        self%g0(PRESSURE, TEMPERATURE) = p

        self%f0(TEMPERATURE) = t - p + dot_product(VELOCITY, u(:NDIM))
        self%f1(:, TEMPERATURE) = (2.0_real64 + p)*u_x(:, TEMPERATURE) + t*u(:NDIM)
        self%g0(TEMPERATURE, TEMPERATURE) = 1.0_real64
        self%g0(TEMPERATURE, PRESSURE) = -1.0_real64
    end subroutine add_flux_form

    ! ---- Problem set-up ----

    !> A 3 x 2 box of [0, 1] x [0, 0.7] with one form's three fields and PETSc's kernels.
    !>
    !> The quadrilateral mesh is bent by \(x\mapsto x+0.15xy,\ y\mapsto y+0.1x^2\)
    !> so that its cells are not parallelograms.
    subroutine build_problem(simplex, form, dm, ierr)
        implicit none (type, external)
        logical, intent(in) :: simplex
        !> `LAGRANGE_FORM` or `FLUX_FORM`.
        integer(int32), intent(in) :: form
        DM, intent(inout) :: dm
        PetscErrorCode, intent(inout) :: ierr

        PetscFE :: fe(3)
        PetscBool :: is_simplex
        integer(int32) :: f, source
        integer(int32), parameter :: FACES(NDIM) = [3, 2]
        real(real64), parameter :: LOWER(NDIM) = [0.0_real64, 0.0_real64], UPPER(NDIM) = [1.0_real64, 0.7_real64]

        is_simplex = PETSC_FALSE
        if (simplex) is_simplex = PETSC_TRUE
        call DMPlexCreateBoxMesh(PETSC_COMM_WORLD, NDIM, PETSC_FALSE, FACES, LOWER, UPPER, &
                                 [DM_BOUNDARY_NONE, DM_BOUNDARY_NONE], PETSC_TRUE, 0, PETSC_FALSE, dm, ierr)
        call require(ierr, "create the box mesh")
        if (simplex) then
            call split_quadrilaterals(dm)
        else
            call bend_coordinates(dm)
        end if

        ! The assembler needs one rule for every field: the flux's, or field b's,
        ! which integrates the other Lagrange fields exactly too.
        if (form == FLUX_FORM) then
            call create_flux_fields(is_simplex, fe)
            source = FIELD_Q
        else
            call create_lagrange_fields(is_simplex, fe)
            source = FIELD_B
        end if
        do f = 1, size(fe, kind=int32)
            if (f /= source) then
                call PetscFECopyQuadrature(fe(source), fe(f), ierr)
                call require(ierr, "share the quadrature")
            end if
            call DMSetField(dm, f - 1, PETSC_NULL_DMLABEL, PetscObjectCast(fe(f)), ierr)
            call require(ierr, "attach a field")
        end do
        do f = 1, size(fe, kind=int32)
            call PetscFEDestroy(fe(f), ierr)
            call require(ierr, "release a field")
        end do
        call DMCreateDS(dm, ierr)
        call require(ierr, "create the DS")
        call register_kernels(dm, form)
    end subroutine build_problem

    !> The Lagrange form's fields: a P1 scalar a, a P2 scalar b and a P1 vector c.
    subroutine create_lagrange_fields(is_simplex, fe)
        implicit none (type, external)
        PetscBool, intent(in) :: is_simplex
        PetscFE, intent(inout) :: fe(:)

        PetscErrorCode :: ierr

        call PetscFECreateLagrange(PETSC_COMM_WORLD, NDIM, 1, is_simplex, 1, -1, fe(FIELD_A), ierr)
        call require(ierr, "create field a")
        call PetscFECreateLagrange(PETSC_COMM_WORLD, NDIM, 1, is_simplex, 2, -1, fe(FIELD_B), ierr)
        call require(ierr, "create field b")
        call PetscFECreateLagrange(PETSC_COMM_WORLD, NDIM, NDIM, is_simplex, 1, -1, fe(FIELD_C), ierr)
        call require(ierr, "create field c")
    end subroutine create_lagrange_fields

    !> The flux form's fields: the engine's lowest-order Raviart-Thomas flux q, a
    !> P0 pressure p and a P1 temperature t.
    !>
    !> Each mesh kind has its own option prefix, so one run's space never leaks
    !> into the other's.
    subroutine create_flux_fields(is_simplex, fe)
        implicit none (type, external)
        PetscBool, intent(in) :: is_simplex
        PetscFE, intent(inout) :: fe(:)

        character(24) :: prefix
        PetscErrorCode :: ierr

        if (is_simplex .eqv. PETSC_TRUE) then
            prefix = "flux_triangle_"
            call set_options(trim(prefix), SIMPLEX_FLUX_OPTIONS)
        else
            prefix = "flux_quadrilateral_"
            call set_options(trim(prefix), QUADRILATERAL_FLUX_OPTIONS)
        end if
        call set_options(trim(prefix), FLUX_DUAL_OPTIONS)
        call PetscFECreateDefault(PETSC_COMM_WORLD, NDIM, NDIM, is_simplex, trim(prefix), FLUX_QUADRATURE_ORDER, &
                                  fe(FIELD_Q), ierr)
        call require(ierr, "create field q")
        call PetscFECreateLagrange(PETSC_COMM_WORLD, NDIM, 1, is_simplex, 0, -1, fe(FIELD_P), ierr)
        call require(ierr, "create field p")
        call PetscFECreateLagrange(PETSC_COMM_WORLD, NDIM, 1, is_simplex, 1, -1, fe(FIELD_T), ierr)
        call require(ierr, "create field t")
    end subroutine create_flux_fields

    !> Set the PETSc options `-<prefix><suffix> <value>` of a table of suffixes and values.
    subroutine set_options(prefix, options)
        implicit none (type, external)
        character(*), intent(in) :: prefix
        character(*), intent(in) :: options(:, :)

        PetscErrorCode :: ierr
        integer(int32) :: k

        do k = 1, size(options, 2, kind=int32)
            call PetscOptionsSetValue(PETSC_NULL_OPTIONS, "-"//prefix//trim(options(1, k)), trim(options(2, k)), ierr)
            call require(ierr, "set an option of the flux space")
        end do
    end subroutine set_options

    !> Split every quadrilateral into two triangles, keeping the labels.
    !>
    !> PETSc's own simplicial box mesh needs a triangulator, which the project's
    !> PETSc is not built with.
    subroutine split_quadrilaterals(dm)
        implicit none (type, external)
        DM, intent(inout) :: dm

        type(tDMPlexTransform) :: transform
        DM :: triangles
        PetscErrorCode :: ierr

        call DMPlexTransformCreate(PETSC_COMM_WORLD, transform, ierr)
        call require(ierr, "create the transform")
        call DMPlexTransformSetType(transform, DMPLEXREFINETOSIMPLEX, ierr)
        call require(ierr, "choose the transform")
        call DMPlexTransformSetDM(transform, dm, ierr)
        call require(ierr, "give the transform its mesh")
        call DMPlexTransformSetUp(transform, ierr)
        call require(ierr, "set the transform up")
        call DMPlexTransformApply(transform, dm, triangles, ierr)
        call require(ierr, "split the quadrilaterals")
        call DMPlexTransformDestroy(transform, ierr)
        call require(ierr, "destroy the transform")
        call DMDestroy(dm, ierr)
        call require(ierr, "destroy the quadrilateral mesh")
        dm = triangles
    end subroutine split_quadrilaterals

    !> Bend the mesh coordinates so that quadrilaterals are not parallelograms.
    subroutine bend_coordinates(dm)
        implicit none (type, external)
        DM, intent(inout) :: dm

        Vec :: coordinates
        PetscScalar, pointer :: raw(:)
        PetscErrorCode :: ierr
        real(real64) :: x, y
        integer(int32) :: v

        call DMGetCoordinatesLocal(dm, coordinates, ierr)
        call require(ierr, "read the coordinates")
        nullify (raw)
        call VecGetArray(coordinates, raw, ierr)
        call require(ierr, "open the coordinates")
        if (.not. associated(raw)) error stop "PETSc gave no array"
        do v = 1, size(raw, kind=int32)/NDIM
            x = raw(NDIM*(v - 1) + 1)
            y = raw(NDIM*(v - 1) + 2)
            raw(NDIM*(v - 1) + 1) = x + 0.15_real64*x*y
            raw(NDIM*(v - 1) + 2) = y + 0.1_real64*x*x
        end do
        call VecRestoreArray(coordinates, raw, ierr)
        call require(ierr, "close the coordinates")
        call DMSetCoordinatesLocal(dm, coordinates, ierr)
        call require(ierr, "set the coordinates")
    end subroutine bend_coordinates

    !> Register PETSc's pointwise kernels of one form.
    subroutine register_kernels(dm, form)
        implicit none (type, external)
        DM, intent(in) :: dm
        !> `LAGRANGE_FORM` or `FLUX_FORM`.
        integer(int32), intent(in) :: form

        PetscDS :: ds
        PetscErrorCode :: ierr
        type(type_petscds_weak_form) :: weak_form

        call DMGetDS(dm, ds, ierr)
        call require(ierr, "read the DS")
        call weak_form%initialize(transfer(ds%v, c_null_ptr))
        if (form == FLUX_FORM) then
            call register_flux_kernels(weak_form)
        else
            call register_lagrange_kernels(weak_form)
        end if
    end subroutine register_kernels

    !> Register the Lagrange form's kernels, block by block.
    subroutine register_lagrange_kernels(weak_form)
        implicit none (type, external)
        !> The DS's pointwise functions.
        type(type_petscds_weak_form), intent(in) :: weak_form

        integer(c_int) :: cerr

        cerr = 0
        call weak_form%set_residual(0, c_funloc(f0_a), c_funloc(f1_a), cerr)
        call require(cerr, "register the residual of a")
        call weak_form%set_residual(1, c_funloc(f0_b), c_funloc(f1_b), cerr)
        call require(cerr, "register the residual of b")
        call weak_form%set_residual(2, c_funloc(f0_c), c_funloc(f1_c), cerr)
        call require(cerr, "register the residual of c")
        call weak_form%set_jacobian(0, 0, c_funloc(g0_aa), c_null_funptr, c_funloc(g2_aa), c_funloc(g3_aa), cerr)
        call require(cerr, "register block (a, a)")
        call weak_form%set_jacobian(0, 1, c_funloc(g0_ab), c_funloc(g1_ab), c_null_funptr, c_null_funptr, cerr)
        call require(cerr, "register block (a, b)")
        call weak_form%set_jacobian(0, 2, c_funloc(g0_ac), c_null_funptr, c_null_funptr, c_null_funptr, cerr)
        call require(cerr, "register block (a, c)")
        call weak_form%set_jacobian(1, 0, c_funloc(g0_ba), c_null_funptr, c_funloc(g2_ba), c_null_funptr, cerr)
        call require(cerr, "register block (b, a)")
        call weak_form%set_jacobian(1, 1, c_funloc(g0_bb), c_null_funptr, c_null_funptr, c_funloc(g3_bb), cerr)
        call require(cerr, "register block (b, b)")
        call weak_form%set_jacobian(2, 1, c_funloc(g0_cb), c_null_funptr, c_null_funptr, c_null_funptr, cerr)
        call require(cerr, "register block (c, b)")
        call weak_form%set_jacobian(2, 2, c_funloc(g0_cc), c_null_funptr, c_null_funptr, c_funloc(g3_cc), cerr)
        call require(cerr, "register block (c, c)")
    end subroutine register_lagrange_kernels

    !> Register the flux form's kernels, block by block. The pressure has no \(f_1\).
    subroutine register_flux_kernels(weak_form)
        implicit none (type, external)
        !> The DS's pointwise functions.
        type(type_petscds_weak_form), intent(in) :: weak_form

        integer(c_int) :: cerr

        cerr = 0
        call weak_form%set_residual(0, c_funloc(f0_q), c_funloc(f1_q), cerr)
        call require(cerr, "register the residual of q")
        call weak_form%set_residual(1, c_funloc(f0_p), c_null_funptr, cerr)
        call require(cerr, "register the residual of p")
        call weak_form%set_residual(2, c_funloc(f0_t), c_funloc(f1_t), cerr)
        call require(cerr, "register the residual of t")
        call weak_form%set_jacobian(0, 0, c_funloc(g0_qq), c_null_funptr, c_null_funptr, c_funloc(g3_qq), cerr)
        call require(cerr, "register block (q, q)")
        call weak_form%set_jacobian(0, 1, c_funloc(g0_qp), c_null_funptr, c_funloc(g2_qp), c_null_funptr, cerr)
        call require(cerr, "register block (q, p)")
        call weak_form%set_jacobian(0, 2, c_funloc(g0_qt), c_null_funptr, c_null_funptr, c_null_funptr, cerr)
        call require(cerr, "register block (q, t)")
        call weak_form%set_jacobian(1, 0, c_null_funptr, c_funloc(g1_pq), c_null_funptr, c_null_funptr, cerr)
        call require(cerr, "register block (p, q)")
        call weak_form%set_jacobian(1, 1, c_funloc(g0_pp), c_null_funptr, c_null_funptr, c_null_funptr, cerr)
        call require(cerr, "register block (p, p)")
        call weak_form%set_jacobian(1, 2, c_funloc(g0_pt), c_null_funptr, c_null_funptr, c_null_funptr, cerr)
        call require(cerr, "register block (p, t)")
        call weak_form%set_jacobian(2, 0, c_funloc(g0_tq), c_null_funptr, c_funloc(g2_tq), c_null_funptr, cerr)
        call require(cerr, "register block (t, q)")
        call weak_form%set_jacobian(2, 1, c_funloc(g0_tp), c_null_funptr, c_funloc(g2_tp), c_null_funptr, cerr)
        call require(cerr, "register block (t, p)")
        call weak_form%set_jacobian(2, 2, c_funloc(g0_tt), c_null_funptr, c_funloc(g2_tt), c_funloc(g3_tt), cerr)
        call require(cerr, "register block (t, t)")
    end subroutine register_flux_kernels

    !> A smooth state with every dof distinct, so no term cancels by symmetry.
    subroutine fill_state(state)
        implicit none (type, external)
        Vec, intent(inout) :: state

        PetscScalar, pointer :: raw(:)
        PetscErrorCode :: ierr
        integer(int32) :: k

        nullify (raw)
        call VecGetArray(state, raw, ierr)
        call require(ierr, "open the state")
        if (.not. associated(raw)) error stop "PETSc gave no array"
        do k = 1, size(raw, kind=int32)
            raw(k) = 0.1_real64 + 0.3_real64*sin(1.7_real64*real(k, real64))
        end do
        call VecRestoreArray(state, raw, ierr)
        call require(ierr, "close the state")
    end subroutine fill_state

    !> Local cells of a mesh.
    function count_cells(dm) result(cells)
        implicit none (type, external)
        DM, intent(in) :: dm
        integer(int32) :: cells

        PetscInt :: c_start, c_end
        PetscErrorCode :: ierr

        call DMPlexGetHeightStratum(dm, 0, c_start, c_end, ierr)
        call require(ierr, "count the cells")
        cells = c_end - c_start
    end function count_cells

    !> Stop on a PETSc failure, naming what was being done.
    subroutine require(ierr, what)
        implicit none (type, external)
        integer(c_int32_t), intent(in) :: ierr
        character(*), intent(in) :: what

        if (ierr /= 0) then
            write (output_unit, '(a, a, a, i0)') "PETSc could not ", what, ": error ", ierr
            error stop 1
        end if
    end subroutine require

    ! ---- PETSc's pointwise kernels of the test forms ----

    !> One field's residual integrand in PETSc's layout: `order` 0 is \(f_0\), 1 is \(f_1\).
    subroutine put_residual(form, order, field, u, u_x, x, f)
        implicit none (type, external)
        integer(int32), intent(in) :: form
        integer(int32), intent(in) :: order
        integer(int32), intent(in) :: field
        PetscScalar, intent(in) :: u(*), u_x(*)
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: f(*)

        type(type_test_point) :: values
        integer(int32) :: c, d, i

        call values%evaluate(form, x(:NDIM), u(:NUM_COMPONENTS), reshape(u_x(:NDIM*NUM_COMPONENTS), [NDIM, NUM_COMPONENTS]))
        do c = 0, FIELD_COMPONENTS(field, form) - 1
            i = FIELD_OFFSET(field, form) + c + 1
            if (order == 0) f(c + 1) = values%f0(i)
            do d = 0, NDIM - 1
                if (order == 1) f(c*NDIM + d + 1) = values%f1(d + 1, i)
            end do
        end do
    end subroutine put_residual

    !> One block's Jacobian integrand in PETSc's layout, \(g_0\) to \(g_3\) by `order`.
    subroutine put_jacobian(form, order, test, trial, u, u_x, x, g)
        implicit none (type, external)
        integer(int32), intent(in) :: form
        integer(int32), intent(in) :: order
        integer(int32), intent(in) :: test
        integer(int32), intent(in) :: trial
        PetscScalar, intent(in) :: u(*), u_x(*)
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        type(type_test_point) :: values
        integer(int32) :: fc, gc, i, j, nj, pair

        call values%evaluate(form, x(:NDIM), u(:NUM_COMPONENTS), reshape(u_x(:NDIM*NUM_COMPONENTS), [NDIM, NUM_COMPONENTS]))
        nj = FIELD_COMPONENTS(trial, form)
        do fc = 0, FIELD_COMPONENTS(test, form) - 1
            do gc = 0, nj - 1
                i = FIELD_OFFSET(test, form) + fc + 1
                j = FIELD_OFFSET(trial, form) + gc + 1
                pair = fc*nj + gc
                select case (order)
                case (0)
                    g(pair + 1) = values%g0(i, j)
                case (1)
                    g(pair*NDIM + 1:pair*NDIM + NDIM) = values%g1(:, i, j)
                case (2)
                    g(pair*NDIM + 1:pair*NDIM + NDIM) = values%g2(:, i, j)
                case default
                    ! PETSc's g3 runs over the test derivative, then the trial one.
                    g(pair*NDIM*NDIM + 1:(pair + 1)*NDIM*NDIM) = reshape(transpose(values%g3(:, :, i, j)), [NDIM*NDIM])
                end select
            end do
        end do
    end subroutine put_jacobian

    !> \(f_i=(\mathbf w\cdot\mathbf w+s)n_i+x_iw_i\) and \(\partial f_i/\partial w_j\),
    !> or with `normal_trace` the same of \(\mathbf w=w_n\mathbf n\), along the normal only.
    !>
    !> A flux field is compared by its normal trace, the part an H(div) natural
    !> boundary acts on. PETSc's boundary term uses the cell's map at one point of
    !> the face for every point, so the tangential trace of a Piola-mapped field on
    !> a cell that is not affine is not a reference; the normal trace is exact.
    pure subroutine evaluate_side(w, s, normal, x, normal_trace, value, slope)
        implicit none (type, external)
        real(real64), intent(in) :: w(NDIM), s, normal(NDIM), x(NDIM)
        logical, intent(in) :: normal_trace
        real(real64), intent(inout) :: value(NDIM), slope(NDIM, NDIM)

        real(real64) :: along, weight
        integer(int32) :: i, j

        if (normal_trace) then
            along = dot_product(w, normal)
            weight = dot_product(x, normal*normal)
            value = (along*along + s + weight*along)*normal
            do j = 1, NDIM
                do i = 1, NDIM
                    slope(i, j) = (2.0_real64*along + weight)*normal(i)*normal(j)
                end do
            end do
            return
        end if
        value = (dot_product(w, w) + s)*normal + x*w
        do j = 1, NDIM
            do i = 1, NDIM
                slope(i, j) = 2.0_real64*w(j)*normal(i) + merge(x(i), 0.0_real64, i == j)
            end do
        end do
    end subroutine evaluate_side

    !> The natural boundary of either form: field c of the Lagrange form, field q
    !> of the flux form, told apart by where the second field starts.
    subroutine bd_f0_side(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, x, n, nc, c, f) &
        bind(C, name="test_assembly_bd_f0_side")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*)
        PetscReal, value :: time
        PetscReal, intent(in) :: x(*), n(*)
        PetscInt, value :: nc
        PetscScalar, intent(in) :: c(*)
        PetscScalar, intent(inout) :: f(*)

        real(real64) :: value(NDIM), slope(NDIM, NDIM)
        integer(int32) :: first, scalar

        first = merge(u_off(FIELD_C), u_off(FIELD_Q), u_off(2) == 1)
        scalar = merge(u_off(FIELD_A), u_off(FIELD_T), u_off(2) == 1) + 1
        call evaluate_side(u(first + 1:first + NDIM), u(scalar), n(1:NDIM), x(1:NDIM), u_off(2) /= 1, value, slope)
        f(1:NDIM) = value
    end subroutine bd_f0_side

    !> The same-field Jacobian of `bd_f0_side`, row major.
    subroutine bd_g0_side(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, u_t_shift, x, n, &
                          nc, c, g) bind(C, name="test_assembly_bd_g0_side")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*)
        PetscReal, value :: time, u_t_shift
        PetscReal, intent(in) :: x(*), n(*)
        PetscInt, value :: nc
        PetscScalar, intent(in) :: c(*)
        PetscScalar, intent(inout) :: g(*)

        real(real64) :: value(NDIM), slope(NDIM, NDIM)
        integer(int32) :: first, scalar, i

        first = merge(u_off(FIELD_C), u_off(FIELD_Q), u_off(2) == 1)
        scalar = merge(u_off(FIELD_A), u_off(FIELD_T), u_off(2) == 1) + 1
        call evaluate_side(u(first + 1:first + NDIM), u(scalar), n(1:NDIM), x(1:NDIM), u_off(2) /= 1, value, slope)
        do i = 1, NDIM
            g((i - 1)*NDIM + 1:i*NDIM) = slope(i, :)
        end do
    end subroutine bd_g0_side

    subroutine f0_a(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, x, nc, c, f) &
        bind(C, name="test_assembly_f0_a")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: f(*)

        call put_residual(LAGRANGE_FORM, 0, FIELD_A, u, u_x, x, f)
    end subroutine f0_a

    subroutine f1_a(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, x, nc, c, f) &
        bind(C, name="test_assembly_f1_a")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: f(*)

        call put_residual(LAGRANGE_FORM, 1, FIELD_A, u, u_x, x, f)
    end subroutine f1_a

    subroutine f0_b(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, x, nc, c, f) &
        bind(C, name="test_assembly_f0_b")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: f(*)

        call put_residual(LAGRANGE_FORM, 0, FIELD_B, u, u_x, x, f)
    end subroutine f0_b

    subroutine f1_b(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, x, nc, c, f) &
        bind(C, name="test_assembly_f1_b")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: f(*)

        call put_residual(LAGRANGE_FORM, 1, FIELD_B, u, u_x, x, f)
    end subroutine f1_b

    subroutine f0_c(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, x, nc, c, f) &
        bind(C, name="test_assembly_f0_c")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: f(*)

        call put_residual(LAGRANGE_FORM, 0, FIELD_C, u, u_x, x, f)
    end subroutine f0_c

    subroutine f1_c(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, x, nc, c, f) &
        bind(C, name="test_assembly_f1_c")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: f(*)

        call put_residual(LAGRANGE_FORM, 1, FIELD_C, u, u_x, x, f)
    end subroutine f1_c

    subroutine g0_aa(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g0_aa")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(LAGRANGE_FORM, 0, FIELD_A, FIELD_A, u, u_x, x, g)
    end subroutine g0_aa

    subroutine g2_aa(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g2_aa")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(LAGRANGE_FORM, 2, FIELD_A, FIELD_A, u, u_x, x, g)
    end subroutine g2_aa

    subroutine g3_aa(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g3_aa")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(LAGRANGE_FORM, 3, FIELD_A, FIELD_A, u, u_x, x, g)
    end subroutine g3_aa

    subroutine g0_ab(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g0_ab")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(LAGRANGE_FORM, 0, FIELD_A, FIELD_B, u, u_x, x, g)
    end subroutine g0_ab

    subroutine g1_ab(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g1_ab")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(LAGRANGE_FORM, 1, FIELD_A, FIELD_B, u, u_x, x, g)
    end subroutine g1_ab

    subroutine g0_ac(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g0_ac")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(LAGRANGE_FORM, 0, FIELD_A, FIELD_C, u, u_x, x, g)
    end subroutine g0_ac

    subroutine g0_ba(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g0_ba")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(LAGRANGE_FORM, 0, FIELD_B, FIELD_A, u, u_x, x, g)
    end subroutine g0_ba

    subroutine g2_ba(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g2_ba")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(LAGRANGE_FORM, 2, FIELD_B, FIELD_A, u, u_x, x, g)
    end subroutine g2_ba

    subroutine g0_bb(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g0_bb")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(LAGRANGE_FORM, 0, FIELD_B, FIELD_B, u, u_x, x, g)
    end subroutine g0_bb

    subroutine g3_bb(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g3_bb")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(LAGRANGE_FORM, 3, FIELD_B, FIELD_B, u, u_x, x, g)
    end subroutine g3_bb

    subroutine g0_cb(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g0_cb")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(LAGRANGE_FORM, 0, FIELD_C, FIELD_B, u, u_x, x, g)
    end subroutine g0_cb

    subroutine g0_cc(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g0_cc")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(LAGRANGE_FORM, 0, FIELD_C, FIELD_C, u, u_x, x, g)
    end subroutine g0_cc

    subroutine g3_cc(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g3_cc")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(LAGRANGE_FORM, 3, FIELD_C, FIELD_C, u, u_x, x, g)
    end subroutine g3_cc

    subroutine f0_q(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, x, nc, c, f) &
        bind(C, name="test_assembly_f0_q")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: f(*)

        call put_residual(FLUX_FORM, 0, FIELD_Q, u, u_x, x, f)
    end subroutine f0_q

    subroutine f1_q(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, x, nc, c, f) &
        bind(C, name="test_assembly_f1_q")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: f(*)

        call put_residual(FLUX_FORM, 1, FIELD_Q, u, u_x, x, f)
    end subroutine f1_q

    subroutine f0_p(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, x, nc, c, f) &
        bind(C, name="test_assembly_f0_p")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: f(*)

        call put_residual(FLUX_FORM, 0, FIELD_P, u, u_x, x, f)
    end subroutine f0_p

    subroutine f0_t(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, x, nc, c, f) &
        bind(C, name="test_assembly_f0_t")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: f(*)

        call put_residual(FLUX_FORM, 0, FIELD_T, u, u_x, x, f)
    end subroutine f0_t

    subroutine f1_t(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, x, nc, c, f) &
        bind(C, name="test_assembly_f1_t")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: f(*)

        call put_residual(FLUX_FORM, 1, FIELD_T, u, u_x, x, f)
    end subroutine f1_t

    subroutine g0_qq(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g0_qq")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(FLUX_FORM, 0, FIELD_Q, FIELD_Q, u, u_x, x, g)
    end subroutine g0_qq

    subroutine g3_qq(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g3_qq")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(FLUX_FORM, 3, FIELD_Q, FIELD_Q, u, u_x, x, g)
    end subroutine g3_qq

    subroutine g0_qp(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g0_qp")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(FLUX_FORM, 0, FIELD_Q, FIELD_P, u, u_x, x, g)
    end subroutine g0_qp

    subroutine g2_qp(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g2_qp")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(FLUX_FORM, 2, FIELD_Q, FIELD_P, u, u_x, x, g)
    end subroutine g2_qp

    subroutine g0_qt(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g0_qt")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(FLUX_FORM, 0, FIELD_Q, FIELD_T, u, u_x, x, g)
    end subroutine g0_qt

    subroutine g1_pq(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g1_pq")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(FLUX_FORM, 1, FIELD_P, FIELD_Q, u, u_x, x, g)
    end subroutine g1_pq

    subroutine g0_pp(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g0_pp")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(FLUX_FORM, 0, FIELD_P, FIELD_P, u, u_x, x, g)
    end subroutine g0_pp

    subroutine g0_pt(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g0_pt")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(FLUX_FORM, 0, FIELD_P, FIELD_T, u, u_x, x, g)
    end subroutine g0_pt

    subroutine g0_tq(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g0_tq")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(FLUX_FORM, 0, FIELD_T, FIELD_Q, u, u_x, x, g)
    end subroutine g0_tq

    subroutine g2_tq(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g2_tq")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(FLUX_FORM, 2, FIELD_T, FIELD_Q, u, u_x, x, g)
    end subroutine g2_tq

    subroutine g0_tp(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g0_tp")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(FLUX_FORM, 0, FIELD_T, FIELD_P, u, u_x, x, g)
    end subroutine g0_tp

    subroutine g2_tp(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g2_tp")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(FLUX_FORM, 2, FIELD_T, FIELD_P, u, u_x, x, g)
    end subroutine g2_tp

    subroutine g0_tt(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g0_tt")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(FLUX_FORM, 0, FIELD_T, FIELD_T, u, u_x, x, g)
    end subroutine g0_tt

    subroutine g2_tt(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g2_tt")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(FLUX_FORM, 2, FIELD_T, FIELD_T, u, u_x, x, g)
    end subroutine g2_tt

    subroutine g3_tt(dim, nf, nf_aux, u_off, u_off_x, u, u_t, u_x, a_off, a_off_x, a, a_t, a_x, time, shift, x, nc, c, &
                     g) bind(C, name="test_assembly_g3_tt")
        implicit none (type, external)
        PetscInt, value :: dim, nf, nf_aux, nc
        PetscInt, intent(in) :: u_off(*), u_off_x(*), a_off(*), a_off_x(*)
        PetscScalar, intent(in) :: u(*), u_t(*), u_x(*), a(*), a_t(*), a_x(*), c(*)
        PetscReal, value :: time, shift
        PetscReal, intent(in) :: x(*)
        PetscScalar, intent(inout) :: g(*)

        call put_jacobian(FLUX_FORM, 3, FIELD_T, FIELD_T, u, u_x, x, g)
    end subroutine g3_tt

end module test_volume_assembly_suite

program test_volume_assembly
    use, intrinsic :: iso_fortran_env, only: int32
    use :: petscsys, only: PetscFinalize, PetscInitialize
    use :: test_volume_assembly_suite, only: type_volume_assembly_test_suite
    implicit none (type, external)

    block
        type(type_volume_assembly_test_suite) :: suite
        integer(int32) :: ierr

        call PetscInitialize(ierr)
        if (ierr /= 0) error stop "PETSc could not be initialised"
        call suite%run()
        call PetscFinalize(ierr)
        if (ierr /= 0) error stop "PETSc could not be finalised"
    end block
end program test_volume_assembly
