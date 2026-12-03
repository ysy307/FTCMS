submodule(io_input) translator_conditions
    use :: core_allocate, only: allocate_array
    use :: core_constants_ids, only: BC_DATA_PROVIDERS_CONSTANT, HYDRAULIC_BC_TYPES_ATMOSPHERIC, HYDRAULIC_BC_TYPES_DIRICHLET, &
            HYDRAULIC_BC_TYPES_FLUX, HYDRAULIC_BC_TYPES_ROBIN, HYDRAULIC_BC_TYPES_SEEPAGE, IC_METHODS_FROM_FILE, &
            IC_METHODS_UNIFORM, IC_TARGETS_POROSITY, &
            PHYSICS_TYPES_HYDRAULIC, PHYSICS_TYPES_THERMAL, THERMAL_BC_TYPES_ATMOSPHERIC, THERMAL_BC_TYPES_CONVECTIVE, &
            THERMAL_BC_TYPES_DIRICHLET, THERMAL_BC_TYPES_FLUX, THERMAL_BC_TYPES_RADIATION, THERMAL_BC_TYPES_ROBIN
    implicit none (type, external)
contains

    module subroutine execute_condition_boundary(self, input, target_physics, configs)
        implicit none (type, external)
        class(type_boundary_translator), intent(in) :: self
        class(type_input), intent(in) :: input
        integer(int32), intent(in) :: target_physics
        type(type_config_bc), intent(inout), allocatable :: configs(:)

        integer(int32) :: index, num_active
        integer(int32) :: bc_kind, bc_data_kind, num_variables, num_time_points
        real(real64), allocatable :: time_points(:), values(:, :)

        ! --- Pass 1: Count active boundaries ---
        num_active = 0
        do index = 1, input%conditions%num_boundaries
            associate (physics_data => input%conditions%boundary_conditions(index)%physics(target_physics))
                if (physics_data%is_active) num_active = num_active + 1
            end associate
        end do

        ! Allocate compact array for active boundaries only
        if (allocated(configs)) deallocate (configs)
        allocate (configs(num_active))

        if (num_active == 0) return

        ! --- Pass 2: Convert and store only active boundaries ---
        num_active = 0
        do index = 1, input%conditions%num_boundaries
            associate (physics_data => input%conditions%boundary_conditions(index)%physics(target_physics))

                if (.not. physics_data%is_active) cycle

                num_active = num_active + 1

                select case (target_physics)
                case (PHYSICS_TYPES_THERMAL)
                    bc_kind = THERMAL_BC_TYPES%to_id(physics_data%bc_type)
                case (PHYSICS_TYPES_HYDRAULIC)
                    bc_kind = HYDRAULIC_BC_TYPES%to_id(physics_data%bc_type)
                case default
                    bc_kind = -1
                end select
                bc_data_kind = BC_DATA_PROVIDERS%to_id(physics_data%bc_value_type)
                num_time_points = physics_data%num_time_points

                call fill_series(physics_data, bc_kind, num_time_points, bc_data_kind, num_variables, time_points, values)

                ! Store the JSON id for mapping to the mesh's "Face Sets".
                call configs(num_active)%set_values(boundary_id=input%conditions%boundary_conditions(index)%id, &
                                                    physics_type=target_physics, bc_kind=bc_kind, &
                                                    bc_data_kind=bc_data_kind, time_points=time_points, values=values, &
                                                    num_variables=num_variables)
            end associate
        end do

    end subroutine execute_condition_boundary

    !> The times and the (variable, time) values of one boundary's series, as many as its kind takes.
    subroutine fill_series(physics_data, bc_kind, num_time_points, bc_data_kind, num_variables, time_points, values)
        implicit none (type, external)
        type(type_boundary_local), intent(in) :: physics_data
        integer(int32), intent(in) :: bc_kind
        integer(int32), intent(inout) :: num_time_points, bc_data_kind, num_variables
        real(real64), allocatable, intent(inout) :: time_points(:), values(:, :)

        integer(int32) :: i

        select case (bc_kind)
        case (THERMAL_BC_TYPES_DIRICHLET, THERMAL_BC_TYPES_FLUX, &
              HYDRAULIC_BC_TYPES_DIRICHLET, HYDRAULIC_BC_TYPES_FLUX)
            num_variables = 1
            call size_series(num_variables, num_time_points, time_points, values)
            do i = 1, num_time_points
                time_points(i) = physics_data%values(i)%time
                values(1, i) = physics_data%values(i)%value
            end do

        case (THERMAL_BC_TYPES_ROBIN, THERMAL_BC_TYPES_CONVECTIVE, THERMAL_BC_TYPES_RADIATION, HYDRAULIC_BC_TYPES_ROBIN)
            ! Two values, or five for a Robin coefficient that switches with the surface value.
            num_variables = 2
            if (allocated(physics_data%values(1)%values)) then
                if (size(physics_data%values(1)%values) >= 5) num_variables = 5
            end if
            call size_series(num_variables, num_time_points, time_points, values)
            do i = 1, num_time_points
                time_points(i) = physics_data%values(i)%time

                if (.not. allocated(physics_data%values(i)%values)) then
                    error stop 'Boundary condition requires two values, but none were provided.'
                end if
                if (size(physics_data%values(i)%values) < 2) then
                    error stop 'Boundary condition requires at least two values.'
                end if

                if (size(physics_data%values(i)%values) < num_variables) then
                    error stop 'Every time of a switching Robin condition needs all five values.'
                end if
                values(:, i) = physics_data%values(i)%values(1:num_variables)
            end do

        case (HYDRAULIC_BC_TYPES_SEEPAGE)
            num_variables = 3
            call size_series(num_variables, num_time_points, time_points, values)
            do i = 1, num_time_points
                time_points(i) = physics_data%values(i)%time

                if (.not. allocated(physics_data%values(i)%values)) then
                    error stop 'Seepage BC requires three values [q_pot m/s, Pmin Pa, Pmax Pa].'
                end if
                if (size(physics_data%values(i)%values) < 3) then
                    error stop 'Seepage BC requires at least three values [q_pot m/s, Pmin Pa, Pmax Pa].'
                end if

                values(:, i) = physics_data%values(i)%values(1:3)
            end do

        case (THERMAL_BC_TYPES_ATMOSPHERIC, HYDRAULIC_BC_TYPES_ATMOSPHERIC)
            ! Atmospheric BC: initialized to zeros; DA controller updates each cycle.
            num_variables = 3
            bc_data_kind = BC_DATA_PROVIDERS_CONSTANT
            num_time_points = 1
            call size_series(num_variables, num_time_points, time_points, values)
            time_points(1) = 0.0_real64
            values(:, 1) = 0.0_real64

        case default
            num_variables = 0
            call size_series(num_variables, num_time_points, time_points, values)
        end select
    end subroutine fill_series

    !> Size the times and the (variable, time) values of one boundary's series.
    subroutine size_series(num_variables, num_time_points, time_points, values)
        implicit none (type, external)
        integer(int32), intent(in) :: num_variables, num_time_points
        real(real64), allocatable, intent(inout) :: time_points(:), values(:, :)

        call allocate_array(time_points, num_time_points)
        call allocate_array(values, num_variables, num_time_points)
    end subroutine size_series

    module subroutine execute_condition_initial(self, input, ic_target, config)
        implicit none (type, external)
        class(type_initial_translator), intent(in) :: self
        class(type_input), intent(in) :: input
        integer(int32), intent(in) :: ic_target
        type(type_config_ic), intent(inout) :: config

        logical :: active
        integer(int32) :: ic_kind

        if (.not. IC_TARGETS%is_valid(ic_target)) then
            call config%reset()
            return
        end if

        associate (condition_data => input%conditions%initial_conditions%physics(ic_target))
            ! The porosity always has an initial value.
            active = ic_target == IC_TARGETS_POROSITY
            if (.not. active) active = input%basic%analysis_controls%is_active(ic_target)
            call config%set_values(physics_type=ic_target, active=active)
            if (.not. active) return

            ic_kind = IC_METHODS%to_id(condition_data%type)
            call config%set_values(ic_kind=ic_kind)
            if (ic_kind == IC_METHODS_UNIFORM) then
                call config%set_values(value=condition_data%value)
            else if (ic_kind == IC_METHODS_FROM_FILE) then
                ! The mesh reader rejects this earlier: PETSc reads the mesh
                ! from the Gmsh file, not the node data written beside it.
                error stop "Initial conditions cannot be read from the mesh file"
            end if
        end associate

    end subroutine execute_condition_initial

    module subroutine execute_condition_time(self, input, config)
        implicit none (type, external)
        class(type_time_translator), intent(in) :: self
        class(type_input), intent(in) :: input
        type(type_config_time), intent(inout) :: config

        integer(int32) :: stepping_unit, period_unit

        associate (time_control => input%conditions%time_control)
            stepping_unit = TIME_UNITS%to_id(time_control%time_stepping%unit)
            period_unit = TIME_UNITS%to_id(time_control%simulation_period%unit)
            call config%set_values(target_bdf_order=input%basic%solver_settings%bdf_order, &
                                   time_stepping_unit=stepping_unit, &
                                   initial_step=time_control%time_stepping%initial_step*TIME_UNITS%value(stepping_unit), &
                                   simulation_period_unit=period_unit, &
                                   start_time=time_control%simulation_period%start*TIME_UNITS%value(period_unit), &
                                   end_time=time_control%simulation_period%end*TIME_UNITS%value(period_unit))
        end associate

    end subroutine execute_condition_time

    module subroutine execute_condition_time_ats(self, input, config)
        implicit none (type, external)
        class(type_time_translator), intent(in) :: self
        class(type_input), intent(in) :: input
        type(type_config_time_ats), intent(inout) :: config

        integer(int32) :: time_unit
        real(real64) :: time_conv_coeff

        call config%reset()
        associate (time_control => input%conditions%time_control, ats => input%conditions%time_control%adaptive_stepping)
            if (.not. ats%is_active) return
            time_unit = TIME_UNITS%to_id(time_control%time_stepping%unit)
            time_conv_coeff = TIME_UNITS%value(time_unit)
            call config%set_values(active=.true., iter_min=ats%iter_min, iter_max=ats%iter_max, &
                                   scale_up=ats%scale_up, scale_down=ats%scale_down, scale_retry=ats%scale_retry, &
                                   use_error_control=ats%use_error_control, &
                                   error_rtol=ats%error_relative_tolerance, &
                                   error_atol_temperature=ats%error_absolute_tolerance_temperature, &
                                   error_atol_pressure=ats%error_absolute_tolerance_pressure, &
                                   pi_k_p=ats%proportional_gain, pi_k_i=ats%integral_gain, &
                                   safety_factor=ats%safety_factor, max_growth_rate=ats%max_growth_rate, &
                                   dt_min=time_control%time_stepping%min_step*time_conv_coeff, &
                                   dt_max=time_control%time_stepping%max_step*time_conv_coeff)
        end associate

    end subroutine execute_condition_time_ats
end submodule translator_conditions
