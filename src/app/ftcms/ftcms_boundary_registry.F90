#include <petsc/finclude/petscsys.h>

!> The boundary conditions of `Conditions.json`: boundary integrands and PETSc's
!> essential callbacks.
!>
!> Every condition is evaluated through its strategy's `evaluate`, which returns
!> either a prescribed value or an inflow and its derivative. The engine only
!> decides the role each condition plays in the space of its equation:
!>
!> | space      | prescribed potential (Dirichlet) | flux, Robin, atmospheric, ... |
!> | ---------- | -------------------------------- | ----------------------------- |
!> | `lagrange` | essential on the potential       | natural on the potential row  |
!> | `mixed`    | natural on the flux row          | essential on the flux (normal) |
!>
!> A natural condition is integrated by the engine's face assembly, which asks
!> for it by slot. An essential one is evaluated by PETSc through a callback
!> whose context is the slot, and the slot leads back to the physics that owns it.
!>
!> ## Sign and scale
!>
!> `flux_value` is the inflow per unit area, positive into the domain (heat in
!> W/m2, water in m/s). Each row is scaled by its slot's `row_scale` and each
!> unknown by its `unknown_scale`, so a natural condition contributes
!> \(f_0^\partial=-q_\mathrm{in}\,s_\mathrm{row}\) and
!> \(g_0^\partial=-(\partial q_\mathrm{in}/\partial u)\,s_u\,s_\mathrm{row}\).
submodule(app_ftcms_closure) ftcms_boundary_registry
    use, intrinsic :: iso_c_binding, only: c_loc, c_f_pointer, c_funloc
    use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
    use :: core_interop_petscds, only: type_petscdm_hooks
    use :: core_constants_ids, only: PHYSICS_TYPES_HYDRAULIC, PHYSICS_TYPES_THERMAL
    implicit none (type, external)

contains

    ! ---- Conditions ----

    module procedure install_boundary_conditions
        call self%managers(physics_id)%destroy()
        call self%managers(physics_id)%initialize(configs)
    end procedure install_boundary_conditions

    module procedure get_boundary_count
        count = 0
        call self%managers(physics_id)%get_num_boundaries(count)
    end procedure get_boundary_count

    module procedure get_boundary_id
        boundary_id = self%managers(physics_id)%get_boundary_id(condition)
    end procedure get_boundary_id

    module procedure add_boundary_slot
        integer(int32) :: component

        if (self%num_slots >= MAX_BOUNDARY_SLOTS) error stop "More boundary conditions than the registry can hold"
        component = 0
        if (field >= lbound(self%field_offset, 1) .and. field <= ubound(self%field_offset, 1)) then
            component = self%field_offset(field)
        end if
        if (component == 0) error stop "A boundary condition names a field the layout does not hold"
        self%num_slots = self%num_slots + 1
        slot = self%num_slots
        associate (entry => self%slots(slot))
            entry%slot = slot
            entry%kind = kind
            entry%physics_id = physics_id
            entry%condition = condition
            entry%field = field
            entry%component = component
            entry%unknown_scale = unknown_scale
            entry%row_scale = row_scale
            entry%label = label
            entry%label_value = label_value
        end associate
        select type (owner => self)
        type is (type_ftcms_physics)
            self%slots(slot)%owner = c_loc(owner)
        class default
            error stop "A boundary slot belongs to a type_ftcms_physics"
        end select
    end procedure add_boundary_slot

    module procedure set_facets
        self%slots(slot)%starts = starts
        self%slots(slot)%ends = ends
        self%slots(slot)%normals = normals
    end procedure set_facets

    module procedure register_essential
        type(type_petscdm_hooks) :: hooks
        integer(c_int) :: index

        call hooks%initialize(dm)
        associate (entry => self%slots(slot))
            select case (entry%kind)
            case (SLOT_ESSENTIAL_POTENTIAL)
                call hooks%add_boundary_essential(name, entry%label, int(entry%label_value, c_int), &
                                                  int(entry%field, c_int), c_funloc(essential_potential), &
                                                  c_loc(entry), index, ierr)
            case (SLOT_ESSENTIAL_FLUX)
                call hooks%add_boundary_essential(name, entry%label, int(entry%label_value, c_int), &
                                                  int(entry%field, c_int), c_funloc(essential_normal_flux), &
                                                  c_loc(entry), index, ierr)
            case default
                error stop "Only an essential slot is registered with PETSc"
            end select
        end associate
    end procedure register_essential

    module procedure register_closed_boundary
        type(type_petscdm_hooks) :: hooks
        integer(c_int) :: index

        if (self%flux_component == 0) error stop "Only a flux field is closed by an essential zero"
        call hooks%initialize(dm)
        call hooks%add_boundary_essential("closed", label, int(label_value, c_int), int(field, c_int), &
                                          c_funloc(essential_zero), c_null_ptr, index, ierr)
    end procedure register_closed_boundary

    module procedure set_time
        self%time = time
    end procedure set_time

    module procedure get_boundary_data
        call self%managers(self%slots(slot)%physics_id)%get_data(self%slots(slot)%condition, self%time, values)
    end procedure get_boundary_data

    module procedure is_natural
        natural = any(self%slots(slot)%kind == [SLOT_INFLOW, SLOT_POTENTIAL, SLOT_SEEPAGE])
    end procedure is_natural

    module procedure evaluate_slot
        call self%managers(self%slots(slot)%physics_id)%evaluate(self%slots(slot)%condition, self%time, value, result)
    end procedure evaluate_slot

    module procedure assimilate
        call controller%execute_assimilation_cycle(time, day, self%managers(PHYSICS_TYPES_THERMAL), &
                                                   self%managers(PHYSICS_TYPES_HYDRAULIC))
    end procedure assimilate

    ! ---- Boundary integrands ----

    !> \(f_0^\partial=-q_\mathrm{in}(u)\,s_\mathrm{row}\) of an inflow, the
    !> potential flux \(q_\mathrm{pot}\,s_\mathrm{row}\) of a seepage face, and
    !> \(p_l(T,p_D)\,\mathbf n/p_s\) on the flux row of a mixed field.
    !>
    !> A seepage face is held between its bounds by the variable bounds of the
    !> solve, not here: its flux is the same at every state, so the residual stays
    !> smooth and the bound alone switches the face. The prescribed potential on a
    !> flux row is the boundary term of \(-(p_l,\nabla\cdot\mathbf v)\) integrated by
    !> parts, with the liquid pressure the closure gives at the boundary
    !> temperature and the prescribed pore pressure; its tangent in \(T\) is not
    !> assembled, so Newton sees it lagged in \(T\).
    module procedure compute_face_residual
        type(type_bc_result) :: result
        type(type_closure_response) :: response
        real(real64) :: values(BC_DATA_SIZE), temperature
        integer(int32) :: material, d

        if (size(normal) /= PLANE_DIMENSION) error stop "The weak form is integrated in the intrinsic plane"
        associate (entry => self%slots(boundary))
            select case (entry%kind)
            case (SLOT_INFLOW)
                call self%evaluate_slot(boundary, entry%unknown_scale*u(entry%component), result)
                f0(entry%component) = -result%get_flux_value()*entry%row_scale
            case (SLOT_SEEPAGE)
                call self%get_boundary_data(boundary, values)
                f0(entry%component) = values(1)*entry%row_scale
            case (SLOT_POTENTIAL)
                call self%evaluate_slot(boundary, 0.0_real64, result)
                temperature = self%fixed_temperature
                if (self%temperature_component > 0) temperature = self%temperature_scale*u(self%temperature_component)
                material = nint(a(A_MATERIAL), int32)
                ok = .false.
                call self%closure%evaluate(material, temperature, result%get_prescribed_value(), response, ok)
                if (.not. ok) then
                    call self%note_fault(material, temperature, result%get_prescribed_value())
                    f0(entry%component:entry%component + PLANE_DIMENSION - 1) = ieee_value(1.0_real64, ieee_quiet_nan)
                    return
                end if
                do d = 1, PLANE_DIMENSION
                    f0(entry%component + d - 1) = response%liquid_pressure*normal(d)/self%pressure_scale
                end do
            case default
                error stop "An essential slot has no boundary integrand"
            end select
        end associate
    end procedure compute_face_residual

    !> \(g_0^\partial=-(\partial q_\mathrm{in}/\partial u)\,s_u\,s_\mathrm{row}\) of an
    !> inflow; the other natural conditions do not depend on the state.
    module procedure compute_face_jacobian
        type(type_bc_result) :: result

        associate (entry => self%slots(boundary))
            if (entry%kind /= SLOT_INFLOW) return
            call self%evaluate_slot(boundary, entry%unknown_scale*u(entry%component), result)
            g0(entry%component, entry%component) = -result%get_flux_derivative()*entry%unknown_scale*entry%row_scale
        end associate
    end procedure compute_face_jacobian

    module procedure compute_boundary_residual
        integer(int32) :: slot

        do slot = 1, self%num_slots
            if (.not. self%is_natural(slot)) cycle
            call faces%compute_residual(dm, self, slot, self%slots(slot)%label, self%slots(slot)%label_value, &
                                        local_x, local_f, ok, ierr, aux_dm, local_a)
            if (ierr /= 0) return
        end do
    end procedure compute_boundary_residual

    module procedure compute_boundary_jacobian
        integer(int32) :: slot

        do slot = 1, self%num_slots
            if (self%slots(slot)%kind /= SLOT_INFLOW) cycle
            call faces%compute_jacobian(dm, self, slot, self%slots(slot)%label, self%slots(slot)%label_value, &
                                        local_x, matrix, ok, ierr, aux_dm, local_a)
            if (ierr /= 0) return
        end do
    end procedure compute_boundary_jacobian

    ! ---- Helpers ----

    !> The outward normal of the slot's facet closest to `point`.
    pure function facet_normal_at(entry, point) result(normal)
        implicit none (type, external)
        type(type_boundary_slot), intent(in) :: entry
        real(real64), intent(in) :: point(PLANE_DIMENSION)
        real(real64) :: normal(PLANE_DIMENSION)

        real(real64) :: edge(PLANE_DIMENSION), offset(PLANE_DIMENSION), along, distance, nearest
        integer(int32) :: k

        normal = 0.0_real64
        nearest = huge(1.0_real64)
        if (.not. allocated(entry%normals)) return
        do k = 1, size(entry%normals, 2)
            edge = entry%ends(:, k) - entry%starts(:, k)
            along = min(max(dot_product(point - entry%starts(:, k), edge)/dot_product(edge, edge), &
                            0.0_real64), 1.0_real64)
            offset = point - (entry%starts(:, k) + along*edge)
            distance = dot_product(offset, offset)
            if (distance < nearest) then
                nearest = distance
                normal = entry%normals(:, k)
            end if
        end do
    end function facet_normal_at

    ! ---- PETSc essential callbacks ----

    !> Essential value of a potential: the prescribed value in units of the unknown.
    function essential_potential(dim, time, x, num_components, u, ctx) &
        bind(C, name="ftcms_bc_essential_potential") result(ierr)
        implicit none (type, external)
        PetscInt, value :: dim
        PetscReal, value :: time
        PetscReal, intent(in) :: x(*)
        PetscInt, value :: num_components
        PetscScalar, intent(inout) :: u(*)
        type(c_ptr), value :: ctx
        PetscErrorCode :: ierr

        type(type_boundary_slot), pointer :: entry
        type(type_ftcms_physics), pointer :: owner
        type(type_bc_result) :: result

        call c_f_pointer(ctx, entry)
        call c_f_pointer(entry%owner, owner)
        call owner%evaluate_slot(entry%slot, 0.0_real64, result)
        u(1) = result%get_prescribed_value()/entry%unknown_scale
        ierr = 0
    end function essential_potential

    !> Essential normal flux of an H(div) field, \(\mathbf q=-q_\mathrm{in}\,\mathbf n\).
    !>
    !> Only the normal component reaches the facet degrees of freedom, so the
    !> tangential part of the value is irrelevant. The outward normal at `x` is
    !> that of the slot's facet nearest to `x`.
    function essential_normal_flux(dim, time, x, num_components, u, ctx) &
        bind(C, name="ftcms_bc_essential_normal_flux") result(ierr)
        implicit none (type, external)
        PetscInt, value :: dim
        PetscReal, value :: time
        PetscReal, intent(in) :: x(*)
        PetscInt, value :: num_components
        PetscScalar, intent(inout) :: u(*)
        type(c_ptr), value :: ctx
        PetscErrorCode :: ierr

        type(type_boundary_slot), pointer :: entry
        type(type_ftcms_physics), pointer :: owner
        type(type_bc_result) :: result
        real(real64) :: outward(PLANE_DIMENSION)
        integer(int32) :: d

        call c_f_pointer(ctx, entry)
        call c_f_pointer(entry%owner, owner)
        call owner%evaluate_slot(entry%slot, 0.0_real64, result)
        outward = facet_normal_at(entry, [(x(d), d=1, PLANE_DIMENSION)])
        do d = 1, PLANE_DIMENSION
            u(d) = -result%get_flux_value()*outward(d)/entry%unknown_scale
        end do
        ierr = 0
    end function essential_normal_flux

    !> Essential zero of every component: the closed default of a mixed field.
    function essential_zero(dim, time, x, num_components, u, ctx) &
        bind(C, name="ftcms_bc_essential_zero") result(ierr)
        implicit none (type, external)
        PetscInt, value :: dim
        PetscReal, value :: time
        PetscReal, intent(in) :: x(*)
        PetscInt, value :: num_components
        PetscScalar, intent(inout) :: u(*)
        type(c_ptr), value :: ctx
        PetscErrorCode :: ierr

        integer(int32) :: c

        do c = 1, num_components
            u(c) = 0.0_real64
        end do
        ierr = 0
    end function essential_zero

end submodule ftcms_boundary_registry
