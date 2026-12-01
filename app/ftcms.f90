program main
    use, intrinsic :: iso_fortran_env, only: int32
    use :: petscsys, only:PetscInitialize, PetscFinalize
    use :: module_ftcms, only: type_ftcms

    implicit none (type, external)

    ! The locals live in a block: a main program's own variables are implicitly saved.
    block
        integer(int32) :: ierr
        ! PETSc calls back with this object's address.
        type(type_ftcms), target :: ftcms

        ! PETSc starts and stops MPI for the whole run.
        call PetscInitialize(ierr)
        if (ierr /= 0) error stop "PETSc could not be initialised"

        call ftcms%initialize()
        call ftcms%run()
        call ftcms%destroy()

        call PetscFinalize(ierr)
        if (ierr /= 0) error stop "PETSc could not be finalised"
    end block

end program main
