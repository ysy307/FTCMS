#include <petsc/finclude/petscdmplex.h>
#include <petsc/finclude/petscsnes.h>

!> The essential conditions of the weak form as PETSc's essential callbacks.
!>
!> A callback's context is one entry of the engine's table, which leads back to
!> the engine and to the slot of the weak form that holds the condition.
submodule(app_ftcms) ftcms_boundary_registry
    use, intrinsic :: iso_c_binding, only: c_f_pointer, c_funloc, c_loc
    use :: core_interop_petscds, only: type_petscdm_hooks
    use :: module_weak_form, only: SLOT_ESSENTIAL_FLUX, SLOT_ESSENTIAL_POTENTIAL
    implicit none (type, external)

contains

    module procedure register_essential
        type(type_petscdm_hooks) :: hooks
        character(len=24) :: name
        integer(c_int) :: index, ierr

        select type (engine => self)
        type is (type_ftcms)
            self%essential(slot)%engine = c_loc(engine)
        class default
            error stop "An essential condition is registered by a type_ftcms"
        end select
        self%essential(slot)%slot = slot
        write (name, '(a,i0)') "condition-", slot
        ierr = 0
        call hooks%initialize(transfer(self%dm%v, c_null_ptr))
        select case (kind)
        case (SLOT_ESSENTIAL_POTENTIAL)
            call hooks%add_boundary_essential(name, label, int(label_value, c_int), int(field, c_int), &
                                              c_funloc(essential_potential), c_loc(self%essential(slot)), index, ierr)
        case (SLOT_ESSENTIAL_FLUX)
            call hooks%add_boundary_essential(name, label, int(label_value, c_int), int(field, c_int), &
                                              c_funloc(essential_normal_flux), c_loc(self%essential(slot)), index, ierr)
        case default
            error stop "Only an essential slot is registered with PETSc"
        end select
        if (ierr /= 0) error stop "PETSc rejected an essential boundary condition"
    end procedure register_essential

    module procedure register_closed_boundary
        type(type_petscdm_hooks) :: hooks
        integer(c_int) :: index, ierr

        if (self%flux_field < 0) error stop "Only a flux field is closed by an essential zero"
        ierr = 0
        call hooks%initialize(transfer(self%dm%v, c_null_ptr))
        call hooks%add_boundary_essential("closed", label, int(label_value, c_int), int(self%flux_field, c_int), &
                                          c_funloc(essential_zero), c_null_ptr, index, ierr)
        if (ierr /= 0) error stop "PETSc rejected the closed boundary"
    end procedure register_closed_boundary

    ! ---- PETSc essential callbacks ----

    module procedure essential_potential
        type(type_essential_context), pointer :: context
        type(type_ftcms), pointer :: engine
        real(real64) :: value

        call c_f_pointer(ctx, context)
        call c_f_pointer(context%engine, engine)
        call engine%physics%compute_essential_potential(context%slot, value)
        u(1) = value
        ierr = 0
    end procedure essential_potential

    module procedure essential_normal_flux
        type(type_essential_context), pointer :: context
        type(type_ftcms), pointer :: engine
        real(real64) :: flux(PLANE_DIMENSION)
        integer(int32) :: d

        call c_f_pointer(ctx, context)
        call c_f_pointer(context%engine, engine)
        call engine%physics%compute_essential_flux(context%slot, [(x(d), d=1, PLANE_DIMENSION)], flux)
        do d = 1, PLANE_DIMENSION
            u(d) = flux(d)
        end do
        ierr = 0
    end procedure essential_normal_flux

    module procedure essential_zero
        integer(int32) :: c

        do c = 1, num_components
            u(c) = 0.0_real64
        end do
        ierr = 0
    end procedure essential_zero

end submodule ftcms_boundary_registry
