submodule(io_input) input_conditions_initial
    use :: core_constants_ids, only: IC_METHODS_FROM_FILE, IC_METHODS_LAPLACE, IC_METHODS_UNIFORM, IC_TARGETS_COUNT, &
            IC_TARGETS_HYDRAULIC, IC_TARGETS_MECHANICAL, IC_TARGETS_POROSITY, IC_TARGETS_THERMAL, PHYSICS_TYPES_HYDRAULIC, &
            PHYSICS_TYPES_THERMAL
    implicit none (type, external)
    !------------------------------------------------------------------------------------------------------------------------------
    ! JSON key names for initial conditions
    !!------------------------------------------------------------------------------------------------------------------------------
    character(*), parameter :: initial_conditions = "initial_conditions"
    character(*), parameter :: type = "type"
    character(*), parameter :: value = "value"
    character(*), parameter :: valid_initial_condition_types(3) = [character(8) :: "uniform", "laplace", "file"]
    character(*), parameter :: field_name = "field_name"
    !!------------------------------------------------------------------------------------------------------------------------------
contains
    module subroutine read_conditions_initial_conditions(self, json, input)
        implicit none (type, external)
        class(type_conditions), intent(inout) :: self
        type(type_json_document), intent(inout) :: json
        class(abst_input), intent(in) :: input
        integer(int32) :: i
        logical :: required, found
        character(256) :: buffer(3)

        buffer = [character(256) :: initial_conditions, "", ""]

        select type (p => input)
        type is (type_input)
            self%initial_conditions%shown(IC_TARGETS_THERMAL) = p%basic%analysis_controls%is_active(PHYSICS_TYPES_THERMAL)
            self%initial_conditions%shown(IC_TARGETS_HYDRAULIC) = &
                p%basic%analysis_controls%is_active(PHYSICS_TYPES_HYDRAULIC)
            ! An equation that is not solved may still state its initial
            ! condition: that is the value its potential is held at.
            do i = 1, IC_TARGETS_COUNT

                required = .true.
                select case (i)
                case (IC_TARGETS_THERMAL)
                    required = p%basic%analysis_controls%is_active(i)
                    buffer(2) = thermal
                case (IC_TARGETS_HYDRAULIC)
                    required = p%basic%analysis_controls%is_active(i)
                    buffer(2) = hydraulic
                case (IC_TARGETS_MECHANICAL)
                    if (.not. p%basic%analysis_controls%is_active(i)) cycle
                    buffer(2) = mechanical
                case (IC_TARGETS_POROSITY)
                    buffer(2) = porosity
                end select
                buffer(3) = type

                call json%get_value(json%join(buffer), self%initial_conditions%physics(i)%type, found=found, &
                                    is_required=required, valid_list=valid_initial_condition_types)
                if (.not. found) cycle

                select case (IC_METHODS%to_id(self%initial_conditions%physics(i)%type))
                case (IC_METHODS_UNIFORM)
                    buffer(3) = value
                    call json%get_value(json%join(buffer), self%initial_conditions%physics(i)%value, &
                                        is_required=.true.)
                case (IC_METHODS_LAPLACE)
                    ! No additional parameters needed for laplace
                case (IC_METHODS_FROM_FILE)
                    buffer(3) = field_name
                    call json%get_value(json%join(buffer), self%initial_conditions%physics(i)%field_name, &
                                        is_required=.true.)
                end select
            end do
        end select

    end subroutine read_conditions_initial_conditions

    module subroutine display_initial_conditions(self)
        implicit none (type, external)
        class(type_initial_conditions), intent(in) :: self

        write (*, '(A)') "  Initial Conditions:"

        if (self%shown(IC_TARGETS_THERMAL)) call display_initial_local(self%physics, "Thermal", IC_TARGETS_THERMAL)
        if (self%shown(IC_TARGETS_HYDRAULIC)) call display_initial_local(self%physics, "Hydraulic", IC_TARGETS_HYDRAULIC)
        call display_initial_local(self%physics, "Porosity", IC_TARGETS_POROSITY)

    end subroutine display_initial_conditions

    subroutine display_initial_local(fields, title, target_ic_id)
        implicit none (type, external)
        type(type_initial_local), intent(in) :: fields(:)
        character(*), intent(in) :: title
        integer(int32), intent(in), optional :: target_ic_id

        write (*, '(A, A)') "    ", trim(title), ":"
        write (*, '(A, A)') "      Type: ", trim(fields(target_ic_id)%type)

        select case (IC_METHODS%to_id(fields(target_ic_id)%type))
        case (IC_METHODS_UNIFORM)
            write (*, '(A, F8.3)') "      Value: ", fields(target_ic_id)%value
        case (IC_METHODS_LAPLACE)
            write (*, '(A)') "      Value: Laplace equation will be solved"
        case (IC_METHODS_FROM_FILE)
            write (*, '(A, A)') "      Field Name: ", trim(fields(target_ic_id)%field_name)
        case default
            write (*, '(A)') "      Unknown type"
        end select
    end subroutine display_initial_local

end submodule input_conditions_initial
