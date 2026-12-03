!> When an output is written.
module io_output_schedule
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use :: module_core, only: FILE_FORMATS, TIME_UNITS, type_config_output_manager
    use :: core_constants_ids, only: FILE_FORMATS_NONE
    use :: module_input, only: OUTPUT_TRANSLATOR, type_input
    implicit none (type, external)
    private

    public :: type_output_schedule

    !> Times closer than this part of the interval are the same output time.
    real(real64), parameter :: TOLERANCE = 1.0e-9_real64

    !> The output times of one kind of output, and the unit it states them in.
    type :: type_output_schedule
        private
        !> Seconds between outputs; zero for none.
        real(real64) :: interval = 0.0_real64
        !> Seconds per output time unit.
        real(real64) :: time_unit = 1.0_real64
        !> The next output time, and the last one something was written at, s.
        real(real64) :: next = 0.0_real64
        real(real64) :: last = 0.0_real64
        logical :: written = .false.
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_output_schedule
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: check => check_output_schedule
        ! ---- Inquiry ----
        procedure, public, pass(self) :: is_active => is_schedule_active
        ! ---- Getter ----
        procedure, public, pass(self) :: get_next_time => get_next_output_time
        procedure, public, pass(self) :: get_output_time
    end type type_output_schedule

contains

    !> Read the interval of one kind of output; a format of `none` or no interval leaves it inactive.
    subroutine initialize_output_schedule(self, input, output_type, time, file_format)
        implicit none (type, external)
        class(type_output_schedule), intent(inout) :: self
        type(type_input), intent(in) :: input
        !> `OUTPUT_TYPES` id.
        integer(int32), intent(in) :: output_type
        !> The first output time, s.
        real(real64), intent(in) :: time
        !> `FILE_FORMATS` id of the output.
        integer(int32), intent(inout) :: file_format

        type(type_config_output_manager) :: config
        integer(int32) :: interval_unit, output_unit
        real(real64) :: interval

        call OUTPUT_TRANSLATOR%execute(input, output_type, config)
        call config%get_values(file_format=file_format, interval_val=interval, interval_unit=interval_unit, &
                               output_unit=output_unit)
        self%next = time
        self%written = .false.
        self%interval = 0.0_real64
        if (file_format == FILE_FORMATS_NONE .or. .not. interval > 0.0_real64) return
        self%interval = interval*TIME_UNITS%value(interval_unit)
        self%time_unit = TIME_UNITS%value(output_unit)
    end subroutine initialize_output_schedule

    !> Ask whether the output is due at `time`, and move the schedule past it.
    !>
    !> A time is due once, however often it is asked for. Costs \(O(1)\) per
    !> output time passed.
    subroutine check_output_schedule(self, time, force, due)
        implicit none (type, external)
        class(type_output_schedule), intent(inout) :: self
        !> Time of the accepted state, s.
        real(real64), intent(in) :: time
        !> Due now, whatever the schedule says, unless it was just written.
        logical, intent(in) :: force
        logical, intent(inout) :: due

        due = .false.
        if (.not. self%is_active()) return
        if (.not. (force .or. time >= self%next - TOLERANCE*self%interval)) return
        due = .not. self%written .or. abs(time - self%last) > TOLERANCE*self%interval
        if (due) self%last = time
        self%written = self%written .or. due
        do while (self%next <= time + TOLERANCE*self%interval)
            self%next = self%next + self%interval
        end do
    end subroutine check_output_schedule

    !> Whether anything is written on this schedule.
    pure function is_schedule_active(self) result(active)
        implicit none (type, external)
        class(type_output_schedule), intent(in) :: self
        logical :: active

        active = self%interval > 0.0_real64
    end function is_schedule_active

    !> The next output time, s; past every time when nothing is written.
    pure function get_next_output_time(self) result(time)
        implicit none (type, external)
        class(type_output_schedule), intent(in) :: self
        real(real64) :: time

        time = huge(1.0_real64)
        if (self%is_active()) time = self%next
    end function get_next_output_time

    !> A time in s, in the unit the output states it in.
    pure function get_output_time(self, time) result(value)
        implicit none (type, external)
        class(type_output_schedule), intent(in) :: self
        real(real64), intent(in) :: time
        real(real64) :: value

        value = time/self%time_unit
    end function get_output_time

end module io_output_schedule
