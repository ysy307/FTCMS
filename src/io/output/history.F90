!> Time series at the observation points: `Output/obsf_*.dat`, one file per quantity.
module io_output_history
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use :: module_core, only: type_coordinate_dp
    use :: core_constants_ids, only: OUTPUT_TYPES_HISTORY, SAMPLE_COUNT
    use :: module_input, only: type_input
    use :: io_output_directory, only: type_output_directory
    use :: io_output_quantity, only: type_output_quantity
    use :: io_output_schedule, only: type_output_schedule
    implicit none (type, external)
    private

    public :: type_history_writer

    !> The time series of a run, in the layout the post-processing reads.
    type :: type_history_writer
        private
        type(type_output_schedule) :: schedule
        !> What is observed, and the file unit of each on the root rank.
        type(type_output_quantity), allocatable :: quantities(:)
        integer(int32), allocatable :: units(:)
        !> The points, (x, y, z) at (:, k), m.
        real(real64), allocatable :: coordinates(:, :)
        !> Which of x, y and z the coordinates of the analysis are.
        integer(int32), allocatable :: axes(:)
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_history_writer
        procedure, public, pass(self) :: destroy => destroy_history_writer
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: check => check_history_writer
        procedure, public, pass(self) :: write => write_history_rows
        procedure, private, pass(self) :: open_series
        ! ---- Getter ----
        procedure, public, pass(self) :: get_points => get_history_points
        procedure, public, pass(self) :: get_next_time => get_next_history_time
    end type type_history_writer

contains

    !> Read what `Output.json` asks for and open its files on the root rank.
    !>
    !> Fails by `error stop` on points given by node ids, and on a file that
    !> cannot be opened. A quantity the run cannot supply is left out.
    subroutine initialize_history_writer(self, input, directory, available, axes, time)
        implicit none (type, external)
        class(type_history_writer), intent(inout) :: self
        type(type_input), intent(in) :: input
        type(type_output_directory), intent(in) :: directory
        !> Which entries of a sample the run supplies.
        logical, intent(in) :: available(SAMPLE_COUNT)
        !> Which of x, y and z the coordinates of the analysis are.
        integer(int32), intent(in) :: axes(:)
        !> The first output time, s.
        real(real64), intent(in) :: time

        character(len=:), allocatable :: observation_type, time_unit
        character(len=:), allocatable :: names(:)
        type(type_coordinate_dp), allocatable :: coordinates(:)
        type(type_output_quantity), allocatable :: named(:)
        logical, allocatable :: kept(:)
        integer(int32) :: file_format, k

        call self%schedule%initialize(input, OUTPUT_TYPES_HISTORY, time, file_format)
        allocate (self%axes, source=axes)
        allocate (self%quantities(0), self%units(0), self%coordinates(3, 0))
        if (.not. self%schedule%is_active()) return

        call input%get_history(observation_type, coordinates, names, time_unit)
        if (trim(observation_type) /= "coordinates") then
            error stop "Observation points are given by coordinates; node ids do not survive the mesh distribution"
        end if
        deallocate (self%coordinates)
        allocate (self%coordinates(3, size(coordinates)))
        do k = 1, size(coordinates, kind=int32)
            call coordinates(k)%to_array(self%coordinates(:, k))
        end do
        allocate (named(size(names)), kept(size(names)))
        do k = 1, size(names, kind=int32)
            call named(k)%initialize(names(k))
            kept(k) = named(k)%is_known()
            if (kept(k)) kept(k) = available(named(k)%get_first())
        end do
        deallocate (self%quantities)
        allocate (self%quantities, source=pack(named, kept))
        if (directory%is_root()) call self%open_series(directory%get_path(), time_unit)
    end subroutine initialize_history_writer

    !> Close every file.
    subroutine destroy_history_writer(self)
        implicit none (type, external)
        class(type_history_writer), intent(inout) :: self

        integer(int32) :: s

        if (.not. allocated(self%units)) return
        do s = 1, size(self%units, kind=int32)
            close (self%units(s))
        end do
        deallocate (self%quantities, self%units, self%coordinates, self%axes)
    end subroutine destroy_history_writer

    !> Open one file per quantity and write its header.
    subroutine open_series(self, path, time_unit)
        implicit none (type, external)
        class(type_history_writer), intent(inout) :: self
        !> The output directory, with a trailing slash.
        character(len=*), intent(in) :: path
        !> The name of the time unit of the rows.
        character(len=*), intent(in) :: time_unit

        character(len=4096) :: line
        character(len=16) :: label
        integer(int32) :: s, k, unit, status

        deallocate (self%units)
        allocate (self%units(size(self%quantities)))
        do s = 1, size(self%quantities, kind=int32)
            associate (quantity => self%quantities(s), name => self%quantities(s)%get_name())
                open (newunit=unit, file=path//"obsf_"//quantity%get_code()//".dat", status="replace", action="write", &
                      iostat=status)
                if (status /= 0) error stop "An observation file could not be opened"
                self%units(s) = unit
                write (unit, '(a)') "# "//name//" time variation"
                write (unit, '(a)') "#"
                write (unit, '(a)') "# Observation Coordinate (x,y,z)"
                do k = 1, size(self%coordinates, 2, kind=int32)
                    write (unit, '(a,1x,i0,a,3(1x,es18.11,a))') "#    Point", k, ": (", self%coordinates(1, k), ",", &
                        self%coordinates(2, k), ",", self%coordinates(3, k), ")"
                end do
                write (unit, '(a)') "#"
                write (unit, '(a)') "# Output Unit: Time ["//trim(time_unit)//"], "//name//" ["//quantity%get_unit()//"]"
                write (unit, '(a)') "#"
                line = "Time"
                do k = 1, size(self%coordinates, 2, kind=int32)
                    write (label, '(i0)') k
                    if (quantity%get_width() > 1) then
                        line = trim(line)//"  Obs"//trim(label)//"_x  Obs"//trim(label)//"_y  Obs"//trim(label)//"_z"
                    else
                        line = trim(line)//"  Obs"//trim(label)
                    end if
                end do
                write (unit, '(a)') trim(line)
            end associate
        end do
    end subroutine open_series

    !> Ask whether a row is due at `time`, and move the schedule past it.
    subroutine check_history_writer(self, time, force, due)
        implicit none (type, external)
        class(type_history_writer), intent(inout) :: self
        !> Time of the accepted state, s.
        real(real64), intent(in) :: time
        logical, intent(in) :: force
        logical, intent(inout) :: due

        call self%schedule%check(time, force, due)
        due = due .and. size(self%quantities) > 0
    end subroutine check_history_writer

    !> Write one row per quantity; a rank that opened no file writes nothing.
    subroutine write_history_rows(self, time, samples)
        implicit none (type, external)
        class(type_history_writer), intent(in) :: self
        !> Time of the accepted state, s.
        real(real64), intent(in) :: time
        !> The sample of each observation point.
        real(real64), intent(in) :: samples(:, :)

        real(real64) :: vectors(3, size(samples, 2))
        integer(int32) :: s, first

        do s = 1, size(self%units, kind=int32)
            first = self%quantities(s)%get_first()
            if (self%quantities(s)%get_width() > 1) then
                vectors(:, :) = 0.0_real64
                vectors(self%axes, :) = samples(first:first + size(self%axes) - 1, :)
                write (self%units(s), '(es24.15,*(es24.15))') self%schedule%get_output_time(time), vectors
            else
                write (self%units(s), '(es24.15,*(es24.15))') self%schedule%get_output_time(time), samples(first, :)
            end if
            flush (self%units(s))
        end do
    end subroutine write_history_rows

    !> The observation points in the coordinates of the analysis, at (:, k), m; none when nothing is observed.
    pure function get_history_points(self) result(points)
        implicit none (type, external)
        class(type_history_writer), intent(in) :: self
        real(real64), allocatable :: points(:, :)

        allocate (points, source=self%coordinates(self%axes, :))
    end function get_history_points

    !> The next output time, s; past every time when nothing is observed.
    pure function get_next_history_time(self) result(time)
        implicit none (type, external)
        class(type_history_writer), intent(in) :: self
        real(real64) :: time

        time = self%schedule%get_next_time()
    end function get_next_history_time

end module io_output_history
