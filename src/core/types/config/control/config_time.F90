module types_config_control_time
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use :: core_types_config_base, only:abst_config
    implicit none (type, external)
    private

    public :: type_config_time
    public :: type_config_time_ats

    type, extends(abst_config) :: type_config_time
        private
        integer(int32) :: target_bdf_order = 1
        real(real64) :: initial_step = 0.0_real64
        real(real64) :: start_time = 0.0_real64
        real(real64) :: end_time = 0.0_real64
        integer(int32) :: time_stepping_unit = -1
        integer(int32) :: simulation_period_unit = -1
    contains
        procedure, public, pass(self) :: copy => copy_config_time
        procedure, public, pass(self) :: reset => reset_config_time
        procedure, public, pass(self) :: set_values => set_values_config_time
        procedure, public, pass(self) :: get_values => get_values_config_time
    end type type_config_time

    type, extends(abst_config) :: type_config_time_ats
        private
        logical :: active = .false.

        !> [Config] Thresholds for iteration counts
        integer(int32) :: iter_min = 4 ! If iter < min, increase dt
        integer(int32) :: iter_max = 8 ! If iter > max, decrease dt

        !> [Config] Scaling factors
        real(real64) :: scale_up = 1.2_real64 ! Success (easy)
        real(real64) :: scale_down = 0.8_real64 ! Success (hard)
        real(real64) :: scale_retry = 0.5_real64 ! Failure (diverged)

        real(real64) :: safety_factor = 0.9_real64
        real(real64) :: max_growth_rate = 2.0_real64

        !> [Config] Absolute limits (Copies from time control for easy access) in Seconds
        real(real64) :: dt_min = 1.0e-5_real64
        real(real64) :: dt_max = 1.0e+2_real64

        !> [Config] Error-controlled adaptive stepping (PI controller on a local
        !> truncation-error estimate). This is the universal default behaviour when
        !> ATS is active: the next dt is governed by a normalized accuracy estimate,
        !> with the iteration count retained only as a robustness brake. These are
        !> universal numerical constants (not case-specific tuning) and are therefore
        !> fixed here rather than read from per-case input.
        logical :: use_error_control = .true.
        !> PI gains. For a first-order method (BDF1) the standard choices are
        !> k_I ~ 0.3/(p+1) and k_P ~ 0.4/(p+1) with p=1.
        real(real64) :: pi_k_i = 0.15_real64
        real(real64) :: pi_k_p = 0.20_real64
        !> Relative tolerance used to normalize the component-wise LTE defect.
        real(real64) :: error_rtol = 1.0e-2_real64
        !> Absolute scales for the component-wise weighted RMS LTE norm.
        real(real64) :: error_atol_temperature = 1.0e-3_real64
        real(real64) :: error_atol_pressure = 1.0e1_real64
        !> Maximum absolute temperature change per step used by ATS limiter [K or C].
        real(real64) :: max_dT_per_step = 5.0_real64
        !> Maximum relative state change per step used by ATS limiter [-].
        real(real64) :: max_relative_change_per_step = 0.3_real64
    contains
        procedure, public, pass(self) :: copy => copy_config_time_ats
        procedure, public, pass(self) :: reset => reset_config_time_ats
        procedure, public, pass(self) :: set_values => set_values_config_time_ats
        procedure, public, pass(self) :: get_values => get_values_config_time_ats
    end type type_config_time_ats

contains

    subroutine copy_config_time(self, source)
        implicit none (type, external)
        class(type_config_time), intent(inout) :: self
        class(abst_config), intent(in) :: source

        call self%reset()

        select type (source)
        type is (type_config_time)

            call self%set(self%target_bdf_order, source%target_bdf_order)
            call self%set(self%initial_step, source%initial_step)
            call self%set(self%start_time, source%start_time)
            call self%set(self%end_time, source%end_time)
            call self%set(self%time_stepping_unit, source%time_stepping_unit)
            call self%set(self%simulation_period_unit, source%simulation_period_unit)
        class default
            call self%reset()
        end select
    end subroutine copy_config_time

    subroutine reset_config_time(self)
        implicit none (type, external)
        class(type_config_time), intent(inout) :: self

        self%target_bdf_order = 1
        self%initial_step = 0.0_real64
        self%start_time = 0.0_real64
        self%end_time = 0.0_real64
        self%time_stepping_unit = -1
        self%simulation_period_unit = -1
    end subroutine reset_config_time

    subroutine copy_config_time_ats(self, source)
        implicit none (type, external)
        class(type_config_time_ats), intent(inout) :: self
        class(abst_config), intent(in) :: source

        call self%reset()

        select type (source)
        type is (type_config_time_ats)
            call self%set(self%active, source%active)
            call self%set(self%iter_min, source%iter_min)
            call self%set(self%iter_max, source%iter_max)
            call self%set(self%scale_up, source%scale_up)
            call self%set(self%scale_down, source%scale_down)
            call self%set(self%scale_retry, source%scale_retry)
            call self%set(self%safety_factor, source%safety_factor)
            call self%set(self%max_growth_rate, source%max_growth_rate)
            call self%set(self%dt_min, source%dt_min)
            call self%set(self%dt_max, source%dt_max)
            call self%set(self%use_error_control, source%use_error_control)
            call self%set(self%pi_k_i, source%pi_k_i)
            call self%set(self%pi_k_p, source%pi_k_p)
            call self%set(self%error_rtol, source%error_rtol)
            call self%set(self%error_atol_temperature, source%error_atol_temperature)
            call self%set(self%error_atol_pressure, source%error_atol_pressure)
            call self%set(self%max_dT_per_step, source%max_dT_per_step)
            call self%set(self%max_relative_change_per_step, source%max_relative_change_per_step)
        class default
            call self%reset()
        end select
    end subroutine copy_config_time_ats

    subroutine reset_config_time_ats(self)
        implicit none (type, external)
        class(type_config_time_ats), intent(inout) :: self

        self%active = .false.
        self%iter_min = 4
        self%iter_max = 8
        self%scale_up = 1.2_real64
        self%scale_down = 0.8_real64
        self%scale_retry = 0.5_real64
        self%safety_factor = 0.9_real64
        self%max_growth_rate = 2.0_real64
        self%dt_min = 1.0e-5_real64
        self%dt_max = 1.0e+2_real64
        self%use_error_control = .true.
        self%pi_k_i = 0.15_real64
        self%pi_k_p = 0.20_real64
        self%error_rtol = 1.0e-2_real64
        self%error_atol_temperature = 1.0e-3_real64
        self%error_atol_pressure = 1.0e1_real64
        self%max_dT_per_step = 5.0_real64
        self%max_relative_change_per_step = 0.3_real64
    end subroutine reset_config_time_ats

    !> Set any of the components given.
    subroutine set_values_config_time(self, target_bdf_order, initial_step, start_time, end_time, &
            time_stepping_unit, simulation_period_unit)
        implicit none (type, external)
        class(type_config_time), intent(inout) :: self
        integer(int32), intent(in), optional :: target_bdf_order
        real(real64), intent(in), optional :: initial_step
        real(real64), intent(in), optional :: start_time
        real(real64), intent(in), optional :: end_time
        integer(int32), intent(in), optional :: time_stepping_unit
        integer(int32), intent(in), optional :: simulation_period_unit

        if (present(target_bdf_order)) self%target_bdf_order = target_bdf_order
        if (present(initial_step)) self%initial_step = initial_step
        if (present(start_time)) self%start_time = start_time
        if (present(end_time)) self%end_time = end_time
        if (present(time_stepping_unit)) self%time_stepping_unit = time_stepping_unit
        if (present(simulation_period_unit)) self%simulation_period_unit = simulation_period_unit
    end subroutine set_values_config_time

    !> Copy out any of the components asked for.
    subroutine get_values_config_time(self, target_bdf_order, initial_step, start_time, end_time, &
            time_stepping_unit, simulation_period_unit)
        implicit none (type, external)
        class(type_config_time), intent(in) :: self
        integer(int32), intent(inout), optional :: target_bdf_order
        real(real64), intent(inout), optional :: initial_step
        real(real64), intent(inout), optional :: start_time
        real(real64), intent(inout), optional :: end_time
        integer(int32), intent(inout), optional :: time_stepping_unit
        integer(int32), intent(inout), optional :: simulation_period_unit

        if (present(target_bdf_order)) target_bdf_order = self%target_bdf_order
        if (present(initial_step)) initial_step = self%initial_step
        if (present(start_time)) start_time = self%start_time
        if (present(end_time)) end_time = self%end_time
        if (present(time_stepping_unit)) time_stepping_unit = self%time_stepping_unit
        if (present(simulation_period_unit)) simulation_period_unit = self%simulation_period_unit
    end subroutine get_values_config_time

    !> Set any of the components given.
    subroutine set_values_config_time_ats(self, active, iter_min, iter_max, scale_up, scale_down, scale_retry, &
            safety_factor, max_growth_rate, dt_min, dt_max, use_error_control, &
            pi_k_i, pi_k_p, error_rtol, error_atol_temperature, &
            error_atol_pressure, max_dT_per_step, max_relative_change_per_step)
        implicit none (type, external)
        class(type_config_time_ats), intent(inout) :: self
        logical, intent(in), optional :: active
        integer(int32), intent(in), optional :: iter_min
        integer(int32), intent(in), optional :: iter_max
        real(real64), intent(in), optional :: scale_up
        real(real64), intent(in), optional :: scale_down
        real(real64), intent(in), optional :: scale_retry
        real(real64), intent(in), optional :: safety_factor
        real(real64), intent(in), optional :: max_growth_rate
        real(real64), intent(in), optional :: dt_min
        real(real64), intent(in), optional :: dt_max
        logical, intent(in), optional :: use_error_control
        real(real64), intent(in), optional :: pi_k_i
        real(real64), intent(in), optional :: pi_k_p
        real(real64), intent(in), optional :: error_rtol
        real(real64), intent(in), optional :: error_atol_temperature
        real(real64), intent(in), optional :: error_atol_pressure
        real(real64), intent(in), optional :: max_dT_per_step
        real(real64), intent(in), optional :: max_relative_change_per_step

        if (present(active)) self%active = active
        if (present(iter_min)) self%iter_min = iter_min
        if (present(iter_max)) self%iter_max = iter_max
        if (present(scale_up)) self%scale_up = scale_up
        if (present(scale_down)) self%scale_down = scale_down
        if (present(scale_retry)) self%scale_retry = scale_retry
        if (present(safety_factor)) self%safety_factor = safety_factor
        if (present(max_growth_rate)) self%max_growth_rate = max_growth_rate
        if (present(dt_min)) self%dt_min = dt_min
        if (present(dt_max)) self%dt_max = dt_max
        if (present(use_error_control)) self%use_error_control = use_error_control
        if (present(pi_k_i)) self%pi_k_i = pi_k_i
        if (present(pi_k_p)) self%pi_k_p = pi_k_p
        if (present(error_rtol)) self%error_rtol = error_rtol
        if (present(error_atol_temperature)) self%error_atol_temperature = error_atol_temperature
        if (present(error_atol_pressure)) self%error_atol_pressure = error_atol_pressure
        if (present(max_dT_per_step)) self%max_dT_per_step = max_dT_per_step
        if (present(max_relative_change_per_step)) self%max_relative_change_per_step = max_relative_change_per_step
    end subroutine set_values_config_time_ats

    !> Copy out any of the components asked for.
    subroutine get_values_config_time_ats(self, active, iter_min, iter_max, scale_up, scale_down, scale_retry, &
            safety_factor, max_growth_rate, dt_min, dt_max, use_error_control, &
            pi_k_i, pi_k_p, error_rtol, error_atol_temperature, &
            error_atol_pressure, max_dT_per_step, max_relative_change_per_step)
        implicit none (type, external)
        class(type_config_time_ats), intent(in) :: self
        logical, intent(inout), optional :: active
        integer(int32), intent(inout), optional :: iter_min
        integer(int32), intent(inout), optional :: iter_max
        real(real64), intent(inout), optional :: scale_up
        real(real64), intent(inout), optional :: scale_down
        real(real64), intent(inout), optional :: scale_retry
        real(real64), intent(inout), optional :: safety_factor
        real(real64), intent(inout), optional :: max_growth_rate
        real(real64), intent(inout), optional :: dt_min
        real(real64), intent(inout), optional :: dt_max
        logical, intent(inout), optional :: use_error_control
        real(real64), intent(inout), optional :: pi_k_i
        real(real64), intent(inout), optional :: pi_k_p
        real(real64), intent(inout), optional :: error_rtol
        real(real64), intent(inout), optional :: error_atol_temperature
        real(real64), intent(inout), optional :: error_atol_pressure
        real(real64), intent(inout), optional :: max_dT_per_step
        real(real64), intent(inout), optional :: max_relative_change_per_step

        if (present(active)) active = self%active
        if (present(iter_min)) iter_min = self%iter_min
        if (present(iter_max)) iter_max = self%iter_max
        if (present(scale_up)) scale_up = self%scale_up
        if (present(scale_down)) scale_down = self%scale_down
        if (present(scale_retry)) scale_retry = self%scale_retry
        if (present(safety_factor)) safety_factor = self%safety_factor
        if (present(max_growth_rate)) max_growth_rate = self%max_growth_rate
        if (present(dt_min)) dt_min = self%dt_min
        if (present(dt_max)) dt_max = self%dt_max
        if (present(use_error_control)) use_error_control = self%use_error_control
        if (present(pi_k_i)) pi_k_i = self%pi_k_i
        if (present(pi_k_p)) pi_k_p = self%pi_k_p
        if (present(error_rtol)) error_rtol = self%error_rtol
        if (present(error_atol_temperature)) error_atol_temperature = self%error_atol_temperature
        if (present(error_atol_pressure)) error_atol_pressure = self%error_atol_pressure
        if (present(max_dT_per_step)) max_dT_per_step = self%max_dT_per_step
        if (present(max_relative_change_per_step)) max_relative_change_per_step = self%max_relative_change_per_step
    end subroutine get_values_config_time_ats

end module types_config_control_time
