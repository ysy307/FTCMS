!> The boundary conditions of `Conditions.json` as terms of the weak form.
!>
!> Every condition is evaluated through its strategy's `evaluate`, which returns
!> either a prescribed value or an inflow and its derivative. A condition plays
!> one role in the space of its equation, and one slot holds it:
!>
!> | space      | prescribed potential (Dirichlet) | flux, Robin, atmospheric, ... |
!> | ---------- | -------------------------------- | ----------------------------- |
!> | `lagrange` | essential on the potential       | natural on the potential row  |
!> | `mixed`    | natural on the flux row          | essential on the flux (normal) |
!>
!> ## Sign and scale
!>
!> `flux_value` is the inflow per unit area, positive into the domain (heat in
!> W/m2, water in m/s). Each row is scaled by its slot's `row_scale` and each
!> unknown by its `unknown_scale`, so a natural condition contributes
!> \(f_0^\partial=-q_\mathrm{in}\,s_\mathrm{row}\) and
!> \(g_0^\partial=-(\partial q_\mathrm{in}/\partial u)\,s_u\,s_\mathrm{row}\).
module physics_governing_weak_form_boundary
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use :: module_core, only: type_config_bc
    use :: core_constants_ids, only: PHYSICS_TYPES_COUNT, PHYSICS_TYPES_HYDRAULIC, PHYSICS_TYPES_THERMAL
    use :: module_boundary, only: BC_DATA_SIZE, type_bc_manager, type_bc_result
    use :: governing_atmosphere, only: type_assimilation_controller
    use :: physics_governing_weak_form_plane, only: PLANE_DIMENSION
    implicit none (type, external)
    private

    public :: type_boundary_terms

    !> How many (equation, boundary) pairs one run may register.
    integer(int32), parameter, public :: MAX_BOUNDARY_SLOTS = 64
    !> Length of the name of a boundary label.
    integer(int32), parameter, public :: BOUNDARY_LABEL_LENGTH = 32

    ! What a boundary slot does to the weak form.
    integer(int32), parameter, public :: SLOT_ESSENTIAL_POTENTIAL = 1 !< Prescribed potential, essential.
    integer(int32), parameter, public :: SLOT_ESSENTIAL_FLUX = 2      !< Prescribed normal flux of an H(div) field.
    integer(int32), parameter, public :: SLOT_INFLOW = 3              !< Inflow on a potential row, natural.
    integer(int32), parameter, public :: SLOT_POTENTIAL = 4           !< Prescribed potential on a flux row, natural.
    integer(int32), parameter, public :: SLOT_SEEPAGE = 5             !< Potential flux of a seepage face, natural.

    !> One registered boundary condition.
    type :: type_boundary_slot
        private
        !> `SLOT_*`: what the condition does to the weak form.
        integer(int32) :: kind = 0
        !> `PHYSICS_TYPES` id of the equation the condition belongs to.
        integer(int32) :: physics_id = 0
        !> Index of the condition in that equation's manager.
        integer(int32) :: condition = 0
        !> Component of the state vector the condition's unknown starts at, from 1.
        integer(int32) :: component = 0
        !> Physical value of the unknown per unit of it.
        real(real64) :: unknown_scale = 1.0_real64
        !> What the physical inflow is multiplied by in the residual row.
        real(real64) :: row_scale = 1.0_real64
        !> The label and value whose faces the condition holds on.
        character(len=BOUNDARY_LABEL_LENGTH) :: label = ""
        integer(int32) :: label_value = 0
        !> End points and outward unit normals of the slot's local facets, for an
        !> essential normal flux, which is asked for at a point without a normal.
        real(real64), allocatable :: starts(:, :)
        real(real64), allocatable :: ends(:, :)
        real(real64), allocatable :: normals(:, :)
    end type type_boundary_slot

    !> Every boundary condition of a run, by slot, and the time they are evaluated at.
    type :: type_boundary_terms
        private
        type(type_bc_manager) :: managers(PHYSICS_TYPES_COUNT)
        type(type_boundary_slot) :: slots(MAX_BOUNDARY_SLOTS)
        integer(int32) :: num_slots = 0
        !> Time of the state being solved for, s.
        real(real64) :: time = 0.0_real64
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self), non_overridable :: initialize => initialize_boundary_terms
        procedure, public, pass(self), non_overridable :: destroy => destroy_boundary_terms
        ! ---- Mutator ----
        procedure, public, pass(self), non_overridable :: add_slot => add_boundary_slot
        procedure, public, pass(self), non_overridable :: set_facets => set_slot_facets
        procedure, public, pass(self), non_overridable :: set_time => set_boundary_time
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self), non_overridable :: compute_inflow
        procedure, public, pass(self), non_overridable :: compute_potential
        procedure, public, pass(self), non_overridable :: compute_essential_potential
        procedure, public, pass(self), non_overridable :: compute_essential_flux
        procedure, public, pass(self), non_overridable :: compute_seepage_flux
        procedure, public, pass(self), non_overridable :: read_data => read_slot_data
        procedure, public, pass(self), non_overridable :: assimilate => assimilate_boundary
        procedure, private, pass(self), non_overridable :: evaluate => evaluate_slot
        ! ---- Inquiry ----
        procedure, public, pass(self), non_overridable :: is_natural => is_slot_natural
        ! ---- Getter ----
        procedure, public, pass(self), non_overridable :: get_num_slots
        procedure, public, pass(self), non_overridable :: get_role => get_slot_role
        procedure, public, pass(self), non_overridable :: get_faces => get_slot_faces
    end type type_boundary_terms

contains

    !> Build the strategy of every condition of one equation. Costs \(O(n)\) constructions.
    subroutine initialize_boundary_terms(self, physics_id, configs)
        implicit none (type, external)
        class(type_boundary_terms), intent(inout) :: self
        !> `PHYSICS_TYPES` id of the equation.
        integer(int32), intent(in) :: physics_id
        type(type_config_bc), intent(in) :: configs(:)

        call self%managers(physics_id)%destroy()
        call self%managers(physics_id)%initialize(configs)
    end subroutine initialize_boundary_terms

    !> Release every condition. Costs \(O(1)\) per slot.
    subroutine destroy_boundary_terms(self)
        implicit none (type, external)
        class(type_boundary_terms), intent(inout) :: self

        integer(int32) :: id

        do id = 1, PHYSICS_TYPES_COUNT
            call self%managers(id)%destroy()
        end do
        self%slots(:) = type_boundary_slot()
        self%num_slots = 0
        self%time = 0.0_real64
    end subroutine destroy_boundary_terms

    !> Register one condition and return its slot.
    !>
    !> Fails by `error stop` once `MAX_BOUNDARY_SLOTS` slots are taken.
    function add_boundary_slot(self, kind, physics_id, condition, component, unknown_scale, row_scale, label, &
                               label_value) result(slot)
        implicit none (type, external)
        class(type_boundary_terms), intent(inout) :: self
        !> `SLOT_*`.
        integer(int32), intent(in) :: kind
        integer(int32), intent(in) :: physics_id
        !> Index of the condition in its equation's manager.
        integer(int32), intent(in) :: condition
        !> Component of the state vector the condition's unknown starts at, from 1.
        integer(int32), intent(in) :: component
        real(real64), intent(in) :: unknown_scale
        real(real64), intent(in) :: row_scale
        !> The label and value of the condition's faces.
        character(len=*), intent(in) :: label
        integer(int32), intent(in) :: label_value
        integer(int32) :: slot

        if (self%num_slots >= MAX_BOUNDARY_SLOTS) error stop "More boundary conditions than the registry can hold"
        self%num_slots = self%num_slots + 1
        slot = self%num_slots
        associate (entry => self%slots(slot))
            entry%kind = kind
            entry%physics_id = physics_id
            entry%condition = condition
            entry%component = component
            entry%unknown_scale = unknown_scale
            entry%row_scale = row_scale
            entry%label = label
            entry%label_value = label_value
        end associate
    end function add_boundary_slot

    !> Keep the facets of one slot: their end points and outward unit normals.
    subroutine set_slot_facets(self, slot, starts, ends, normals)
        implicit none (type, external)
        class(type_boundary_terms), intent(inout) :: self
        integer(int32), intent(in) :: slot
        real(real64), intent(in) :: starts(:, :), ends(:, :), normals(:, :)

        self%slots(slot)%starts = starts
        self%slots(slot)%ends = ends
        self%slots(slot)%normals = normals
    end subroutine set_slot_facets

    !> Set the time every condition is evaluated at, s.
    pure subroutine set_boundary_time(self, time)
        implicit none (type, external)
        class(type_boundary_terms), intent(inout) :: self
        real(real64), intent(in) :: time

        self%time = time
    end subroutine set_boundary_time

    !> \(-q_\mathrm{in}\,s_\mathrm{row}\) of one slot and its derivative in the unknown.
    subroutine compute_inflow(self, slot, unknown, row, slope)
        implicit none (type, external)
        class(type_boundary_terms), intent(inout) :: self
        integer(int32), intent(in) :: slot
        !> The unknown at the face point, in its unit.
        real(real64), intent(in) :: unknown
        real(real64), intent(inout) :: row
        real(real64), intent(inout) :: slope

        type(type_bc_result) :: result

        associate (entry => self%slots(slot))
            call self%evaluate(slot, entry%unknown_scale*unknown, result)
            row = -result%get_flux_value()*entry%row_scale
            slope = -result%get_flux_derivative()*entry%unknown_scale*entry%row_scale
        end associate
    end subroutine compute_inflow

    !> The prescribed potential of one slot, in C or Pa.
    subroutine compute_potential(self, slot, value)
        implicit none (type, external)
        class(type_boundary_terms), intent(inout) :: self
        integer(int32), intent(in) :: slot
        real(real64), intent(inout) :: value

        type(type_bc_result) :: result

        call self%evaluate(slot, 0.0_real64, result)
        value = result%get_prescribed_value()
    end subroutine compute_potential

    !> The prescribed potential of one slot, in the unit of its unknown.
    subroutine compute_essential_potential(self, slot, value)
        implicit none (type, external)
        class(type_boundary_terms), intent(inout) :: self
        integer(int32), intent(in) :: slot
        real(real64), intent(inout) :: value

        call self%compute_potential(slot, value)
        value = value/self%slots(slot)%unknown_scale
    end subroutine compute_essential_potential

    !> \(\mathbf q=-q_\mathrm{in}\,\mathbf n\) of one slot at a point, in the unit of its unknown.
    !>
    !> The outward normal is that of the slot's facet nearest to the point. Costs
    !> \(O(n)\) in the slot's local facets.
    subroutine compute_essential_flux(self, slot, x, flux)
        implicit none (type, external)
        class(type_boundary_terms), intent(inout) :: self
        integer(int32), intent(in) :: slot
        !> The point, m.
        real(real64), intent(in) :: x(PLANE_DIMENSION)
        real(real64), intent(inout) :: flux(PLANE_DIMENSION)

        type(type_bc_result) :: result

        call self%evaluate(slot, 0.0_real64, result)
        flux = -result%get_flux_value()*facet_normal_at(self%slots(slot), x)/self%slots(slot)%unknown_scale
    end subroutine compute_essential_flux

    !> The potential flux of a seepage face in its row, \(q_\mathrm{pot}\,s_\mathrm{row}\).
    subroutine compute_seepage_flux(self, slot, row)
        implicit none (type, external)
        class(type_boundary_terms), intent(inout) :: self
        integer(int32), intent(in) :: slot
        real(real64), intent(inout) :: row

        real(real64) :: values(BC_DATA_SIZE)

        call self%read_data(slot, values)
        row = values(1)*self%slots(slot)%row_scale
    end subroutine compute_seepage_flux

    !> The provider data of one slot at the time being solved for.
    subroutine read_slot_data(self, slot, values)
        implicit none (type, external)
        class(type_boundary_terms), intent(inout) :: self
        integer(int32), intent(in) :: slot
        real(real64), intent(inout) :: values(BC_DATA_SIZE)

        call self%managers(self%slots(slot)%physics_id)%get_data(self%slots(slot)%condition, self%time, values)
    end subroutine read_slot_data

    !> Run one assimilation cycle on the thermal and hydraulic conditions.
    subroutine assimilate_boundary(self, controller, time, day)
        implicit none (type, external)
        class(type_boundary_terms), intent(inout) :: self
        type(type_assimilation_controller), intent(inout) :: controller
        !> Time, s, and fractional day of the cycle.
        real(real64), intent(in) :: time, day

        call controller%execute_assimilation_cycle(time, day, self%managers(PHYSICS_TYPES_THERMAL), &
                                                   self%managers(PHYSICS_TYPES_HYDRAULIC))
    end subroutine assimilate_boundary

    !> Evaluate one slot's condition at the physical unknown `value`.
    subroutine evaluate_slot(self, slot, value, result)
        implicit none (type, external)
        class(type_boundary_terms), intent(inout) :: self
        integer(int32), intent(in) :: slot
        real(real64), intent(in) :: value
        type(type_bc_result), intent(inout) :: result

        call self%managers(self%slots(slot)%physics_id)%evaluate(self%slots(slot)%condition, self%time, value, result)
    end subroutine evaluate_slot

    !> Whether a slot is integrated over its faces.
    pure function is_slot_natural(self, slot) result(natural)
        implicit none (type, external)
        class(type_boundary_terms), intent(in) :: self
        integer(int32), intent(in) :: slot
        logical :: natural

        natural = any(self%slots(slot)%kind == [SLOT_INFLOW, SLOT_POTENTIAL, SLOT_SEEPAGE])
    end function is_slot_natural

    !> How many slots are registered.
    pure function get_num_slots(self) result(count)
        implicit none (type, external)
        class(type_boundary_terms), intent(in) :: self
        integer(int32) :: count

        count = self%num_slots
    end function get_num_slots

    !> What a slot does to the weak form, and the component its unknown starts at.
    pure subroutine get_slot_role(self, slot, kind, component)
        implicit none (type, external)
        class(type_boundary_terms), intent(in) :: self
        integer(int32), intent(in) :: slot
        !> `SLOT_*`.
        integer(int32), intent(inout) :: kind
        integer(int32), intent(inout) :: component

        kind = self%slots(slot)%kind
        component = self%slots(slot)%component
    end subroutine get_slot_role

    !> The label and value of a slot's faces.
    pure subroutine get_slot_faces(self, slot, label, label_value)
        implicit none (type, external)
        class(type_boundary_terms), intent(in) :: self
        integer(int32), intent(in) :: slot
        character(len=BOUNDARY_LABEL_LENGTH), intent(inout) :: label
        integer(int32), intent(inout) :: label_value

        label = self%slots(slot)%label
        label_value = self%slots(slot)%label_value
    end subroutine get_slot_faces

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

end module physics_governing_weak_form_boundary
