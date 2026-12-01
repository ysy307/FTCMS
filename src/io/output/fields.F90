!> Field files: one per output time, with a collection of the VTU series.
module io_output_fields
    use, intrinsic :: iso_c_binding, only: c_int, c_ptr
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use :: core_constants_ids, only: FILE_FORMATS_HDF5, OUTPUT_TYPES_FIELD
    use :: core_interop_petscviewer, only: type_petsc_field_file
    use :: module_input, only: type_input
    use :: io_output_directory, only: type_output_directory
    use :: io_output_quantity, only: NUM_SAMPLES, type_output_quantity
    use :: io_output_schedule, only: type_output_schedule
    implicit none (type, external)
    private

    public :: type_field_writer

    !> The field files of a run, under `Output/Files/`.
    type :: type_field_writer
        private
        type(type_output_schedule) :: schedule
        type(type_output_directory) :: directory
        !> What every file holds, in order.
        type(type_output_quantity), allocatable :: quantities(:)
        !> HDF5 in PETSc's visualisation layout instead of VTU.
        logical :: hdf5 = .false.
        !> How many files were written, and the output time of each.
        integer(int32) :: count = 0
        real(real64), allocatable :: times(:)
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_field_writer
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: check => check_field_writer
        procedure, public, pass(self) :: write => write_field_file
        procedure, private, pass(self) :: write_collection
        ! ---- Inquiry ----
        procedure, public, pass(self) :: is_active => is_field_writer_active
        ! ---- Getter ----
        procedure, public, pass(self) :: get_quantities => get_field_quantities
        procedure, public, pass(self) :: get_next_time => get_next_field_time
    end type type_field_writer

contains

    !> Read what `Output.json` asks for; a quantity the run cannot supply is left out.
    subroutine initialize_field_writer(self, input, directory, available, time)
        implicit none (type, external)
        class(type_field_writer), intent(inout) :: self
        type(type_input), intent(in) :: input
        type(type_output_directory), intent(in) :: directory
        !> Which entries of a sample the run supplies.
        logical, intent(in) :: available(NUM_SAMPLES)
        !> The first output time, s.
        real(real64), intent(in) :: time

        character(len=32), allocatable :: names(:)
        type(type_output_quantity) :: quantity
        integer(int32) :: file_format, k

        call self%schedule%initialize(input, OUTPUT_TYPES_FIELD, time, file_format)
        self%directory = directory
        self%hdf5 = file_format == FILE_FORMATS_HDF5
        self%count = 0
        allocate (self%times(0), self%quantities(0))
        if (.not. self%schedule%is_active()) return
        call input%get_field_variables(names)
        do k = 1, size(names, kind=int32)
            call quantity%initialize(names(k))
            if (.not. quantity%is_known()) cycle
            if (available(quantity%get_first())) self%quantities = [self%quantities, quantity]
        end do
    end subroutine initialize_field_writer

    !> Ask whether a file is due at `time`, and move the schedule past it.
    subroutine check_field_writer(self, time, force, due)
        implicit none (type, external)
        class(type_field_writer), intent(inout) :: self
        !> Time of the accepted state, s.
        real(real64), intent(in) :: time
        logical, intent(in) :: force
        logical, intent(inout) :: due

        call self%schedule%check(time, force, due)
    end subroutine check_field_writer

    !> Write the fields of a vector as the file of `time`, collectively.
    !>
    !> Fails by `error stop` when the file cannot be written.
    subroutine write_field_file(self, dm, fields, time)
        implicit none (type, external)
        class(type_field_writer), intent(inout) :: self
        !> The handles of the DM holding one field per quantity and of its global vector.
        type(c_ptr), intent(in) :: dm
        type(c_ptr), intent(in) :: fields
        !> Time of the accepted state, s.
        real(real64), intent(in) :: time

        type(type_petsc_field_file) :: file
        character(len=:), allocatable :: extension
        integer(c_int) :: ierr

        extension = ".vtu"
        if (self%hdf5) extension = ".h5"
        call file%initialize(dm)
        call file%write(fields, self%directory%get_path()//"Files/"//file_stem(self%count)//extension, self%hdf5, ierr)
        if (ierr /= 0) error stop "PETSc could not write a field file"
        self%times = [self%times, self%schedule%get_output_time(time)]
        self%count = self%count + 1
        if (.not. self%hdf5 .and. self%directory%is_root()) call self%write_collection()
    end subroutine write_field_file

    !> Rewrite `Out.pvd` with every file written so far, in output time units.
    subroutine write_collection(self)
        implicit none (type, external)
        class(type_field_writer), intent(in) :: self

        integer(int32) :: unit, status, k

        open (newunit=unit, file=self%directory%get_path()//"Files/Out.pvd", status="replace", action="write", iostat=status)
        if (status /= 0) error stop "The field collection file could not be written"
        write (unit, '(a)') '<?xml version="1.0"?>'
        write (unit, '(a)') '<VTKFile type="Collection" version="0.1">'
        write (unit, '(a)') '  <Collection>'
        do k = 1, self%count
            write (unit, '(a,es24.16,a,a,a)') '    <DataSet timestep="', self%times(k), '" file="', file_stem(k - 1), '.vtu"/>'
        end do
        write (unit, '(a)') '  </Collection>'
        write (unit, '(a)') '</VTKFile>'
        close (unit)
    end subroutine write_collection

    !> Whether the run writes field files.
    pure function is_field_writer_active(self) result(active)
        implicit none (type, external)
        class(type_field_writer), intent(in) :: self
        logical :: active

        active = self%schedule%is_active()
    end function is_field_writer_active

    !> What every file holds, in order.
    pure function get_field_quantities(self) result(quantities)
        implicit none (type, external)
        class(type_field_writer), intent(in) :: self
        type(type_output_quantity), allocatable :: quantities(:)

        quantities = self%quantities
    end function get_field_quantities

    !> The next output time, s; past every time when no file is written.
    pure function get_next_field_time(self) result(time)
        implicit none (type, external)
        class(type_field_writer), intent(in) :: self
        real(real64) :: time

        time = self%schedule%get_next_time()
    end function get_next_field_time

    !> The name of a file without its extension, numbered from zero.
    pure function file_stem(number) result(stem)
        implicit none (type, external)
        integer(int32), intent(in) :: number
        character(len=:), allocatable :: stem

        character(len=16) :: buffer

        write (buffer, '(i0.3)') number
        stem = "Out_"//trim(buffer)
    end function file_stem

end module io_output_fields
