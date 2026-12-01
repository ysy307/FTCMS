!> The essential conditions of the weak form, as the unknowns they hold.
!>
!> The unknowns are constrained in the section, so they are no rows of the
!> system, and their values are written into every local state. An unknown is its
!> weight times the value of its condition: the weight of a point value is one,
!> that of a flux unknown is its functional of the unit outward normal, so the
!> value of a flux condition is the outward normal component.
submodule(app_ftcms) ftcms_boundary_registry
    use :: module_weak_form, only: SLOT_ESSENTIAL_FLUX, SLOT_ESSENTIAL_POTENTIAL
    implicit none (type, external)

contains

    module procedure add_essential
        integer(c_int) :: ierr

        associate (essential => self%essential)
            if (essential%num_conditions >= MAX_ESSENTIAL) error stop "More essential conditions than the engine can hold"
            if (kind /= SLOT_ESSENTIAL_POTENTIAL .and. kind /= SLOT_ESSENTIAL_FLUX) then
                error stop "Only an essential slot holds unknowns"
            end if
            essential%num_conditions = essential%num_conditions + 1
            essential%conditions(essential%num_conditions) = type_essential_condition(slot, kind)
            ierr = 0
            call self%elements%constrain(field, label, label_value, essential%num_conditions, ierr)
            if (ierr /= 0) error stop "PETSc rejected an essential boundary condition"
        end associate
    end procedure add_essential

    module procedure build_section
        integer(int32), allocatable :: dofs(:), numbers(:)
        real(real64), allocatable :: weights(:)
        integer(int32) :: f
        integer(c_int) :: ierr

        ierr = 0
        call self%elements%build_section(ierr)
        if (ierr /= 0) error stop "PETSc could not build the section of the fields"
        associate (essential => self%essential)
            allocate (essential%dofs(0), essential%numbers(0), essential%weights(0))
            do f = 1, self%num_fields
                call self%elements%get_constrained(f - 1_int32, dofs, numbers, weights, ierr)
                if (ierr /= 0) error stop "PETSc could not list the constrained unknowns"
                essential%dofs = [essential%dofs, dofs]
                essential%numbers = [essential%numbers, numbers]
                essential%weights = [essential%weights, weights]
            end do
            allocate (essential%values(size(essential%dofs)), source=0.0_real64)
        end associate
    end procedure build_section

    !> They follow the time alone, so one evaluation per condition serves every
    !> residual and Jacobian of a step.
    module procedure hold_essential_values
        real(real64) :: values(MAX_ESSENTIAL)
        integer(int32) :: k

        associate (essential => self%essential)
            do k = 1, essential%num_conditions
                values(k) = 0.0_real64
                if (essential%conditions(k)%slot < 1) cycle
                if (essential%conditions(k)%kind == SLOT_ESSENTIAL_POTENTIAL) then
                    call self%physics%compute_essential_potential(essential%conditions(k)%slot, values(k))
                else
                    call self%physics%compute_essential_flux(essential%conditions(k)%slot, values(k))
                end if
            end do
            do k = 1, size(essential%dofs, kind=int32)
                essential%values(k) = essential%weights(k)*values(essential%numbers(k))
            end do
        end associate
    end procedure hold_essential_values

end submodule ftcms_boundary_registry
