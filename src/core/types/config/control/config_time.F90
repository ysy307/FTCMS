module types_config_control_time
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use :: stdlib_optval, only: optval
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
    contains
        procedure, public, pass(self) :: reset => reset_config_time_ats
        procedure, public, pass(self) :: set_values => set_values_config_time_ats
        procedure, public, pass(self) :: get_values => get_values_config_time_ats
        procedure, public, pass(self) :: get_step_control => get_step_control_config_time_ats
        procedure, public, pass(self) :: get_error_control => get_error_control_config_time_ats
    end type type_config_time_ats

contains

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
            pi_k_i, pi_k_p, error_rtol, error_atol_temperature, error_atol_pressure)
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

        self%active = optval(active, self%active)
        self%iter_min = optval(iter_min, self%iter_min)
        self%iter_max = optval(iter_max, self%iter_max)
        self%scale_up = optval(scale_up, self%scale_up)
        self%scale_down = optval(scale_down, self%scale_down)
        self%scale_retry = optval(scale_retry, self%scale_retry)
        self%safety_factor = optval(safety_factor, self%safety_factor)
        self%max_growth_rate = optval(max_growth_rate, self%max_growth_rate)
        self%dt_min = optval(dt_min, self%dt_min)
        self%dt_max = optval(dt_max, self%dt_max)
        self%use_error_control = optval(use_error_control, self%use_error_control)
        self%pi_k_i = optval(pi_k_i, self%pi_k_i)
        self%pi_k_p = optval(pi_k_p, self%pi_k_p)
        self%error_rtol = optval(error_rtol, self%error_rtol)
        self%error_atol_temperature = optval(error_atol_temperature, self%error_atol_temperature)
        self%error_atol_pressure = optval(error_atol_pressure, self%error_atol_pressure)
    end subroutine set_values_config_time_ats

    !> Whether the step adapts, and whether by the local error.
    subroutine get_values_config_time_ats(self, active, use_error_control)
        implicit none (type, external)
        class(type_config_time_ats), intent(in) :: self
        logical, intent(inout) :: active
        logical, intent(inout) :: use_error_control

        active = self%active
        use_error_control = self%use_error_control
    end subroutine get_values_config_time_ats

    !> The bounds of the step, s, the iteration window and the factors on the step.
    subroutine get_step_control_config_time_ats(self, dt_min, dt_max, iter_min, iter_max, scale_up, scale_down, &
                                                scale_retry)
        implicit none (type, external)
        class(type_config_time_ats), intent(in) :: self
        real(real64), intent(inout) :: dt_min, dt_max
        integer(int32), intent(inout) :: iter_min, iter_max
        real(real64), intent(inout) :: scale_up, scale_down, scale_retry

        dt_min = self%dt_min
        dt_max = self%dt_max
        iter_min = self%iter_min
        iter_max = self%iter_max
        scale_up = self%scale_up
        scale_down = self%scale_down
        scale_retry = self%scale_retry
    end subroutine get_step_control_config_time_ats

    !> The tolerances of the local error and the gains of its PI controller.
    subroutine get_error_control_config_time_ats(self, error_rtol, error_atol_temperature, error_atol_pressure, pi_k_p, &
                                                 pi_k_i, safety_factor, max_growth_rate)
        implicit none (type, external)
        class(type_config_time_ats), intent(in) :: self
        real(real64), intent(inout) :: error_rtol, error_atol_temperature, error_atol_pressure
        real(real64), intent(inout) :: pi_k_p, pi_k_i, safety_factor, max_growth_rate

        error_rtol = self%error_rtol
        error_atol_temperature = self%error_atol_temperature
        error_atol_pressure = self%error_atol_pressure
        pi_k_p = self%pi_k_p
        pi_k_i = self%pi_k_i
        safety_factor = self%safety_factor
        max_growth_rate = self%max_growth_rate
    end subroutine get_error_control_config_time_ats

end module types_config_control_time
