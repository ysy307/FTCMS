#include <petsc/finclude/petscvec.h>

program petsc_smoke
    use, intrinsic :: iso_c_binding, only: c_double, c_int32_t
    use, intrinsic :: iso_fortran_env, only: real64
    use :: petscvec, only: NORM_2, PETSC_COMM_WORLD, PETSC_DECIDE, PetscFinalize, PetscInitialize, tVec, VecCreate, &
            VecDestroy, VecNorm, VecSet, VecSetFromOptions, VecSetSizes
    implicit none (type, external)

    ! The locals live in a block: a main program's own variables are implicitly saved.
    block
        PetscErrorCode :: ierr
        PetscInt :: n
        PetscScalar :: value
        PetscReal :: norm
        Vec :: x

        n = 10
        value = 2.0_real64

        ! PetscCallA expands past the 132-column limit, so each status is checked here.
        call PetscInitialize(ierr)
        if (ierr /= 0) error stop "PetscInitialize failed"

        call VecCreate(PETSC_COMM_WORLD, x, ierr)
        if (ierr /= 0) error stop "VecCreate failed"
        call VecSetSizes(x, PETSC_DECIDE, n, ierr)
        if (ierr /= 0) error stop "VecSetSizes failed"
        call VecSetFromOptions(x, ierr)
        if (ierr /= 0) error stop "VecSetFromOptions failed"

        call VecSet(x, value, ierr)
        if (ierr /= 0) error stop "VecSet failed"
        call VecNorm(x, NORM_2, norm, ierr)
        if (ierr /= 0) error stop "VecNorm failed"

        call VecDestroy(x, ierr)
        if (ierr /= 0) error stop "VecDestroy failed"
        call PetscFinalize(ierr)
        if (ierr /= 0) error stop "PetscFinalize failed"
    end block
end program petsc_smoke
