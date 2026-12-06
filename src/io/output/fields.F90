!> Field files: one HDF5 file of every output time with its XDMF description, or a VTU series with its collection.
module io_output_fields
    use, intrinsic :: iso_c_binding, only: c_int, c_ptr
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use :: core_constants_ids, only: FILE_FORMATS_HDF5, OUTPUT_TYPES_FIELD, SAMPLE_COUNT
    use :: core_interop_petscviewer, only: type_petsc_field_file
    use :: module_input, only: type_input
    use :: io_output_directory, only: type_output_directory
    use :: io_output_quantity, only: type_output_quantity
    use :: io_output_schedule, only: type_output_schedule
    use :: io_output_xdmf, only: type_xdmf_file
    implicit none (type, external)
    private

    public :: type_field_writer

    !> What the field files are named after.
    character(len=*), parameter :: STEM = "Out"

    !> The field files of a run, under `Output/Files/`.
    type :: type_field_writer
        private
        type(type_output_schedule) :: schedule
        type(type_output_directory) :: directory
        !> What every output time holds, in order.
        type(type_output_quantity), allocatable :: quantities(:)
        !> One HDF5 file instead of a VTU series, and what describes it.
        logical :: hdf5 = .false.
        type(type_xdmf_file) :: xdmf
        !> The size of the mesh of the HDF5 file, and the length of the dataset of its cells.
        integer(c_int) :: num_points = 0
        integer(c_int) :: num_cells = 0
        integer(c_int) :: length = 0
        !> How many times were written, and each of them.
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
        logical, intent(in) :: available(SAMPLE_COUNT)
        !> The first output time, s.
        real(real64), intent(in) :: time

        character(len=32), allocatable :: names(:)
        type(type_output_quantity), allocatable :: named(:)
        logical, allocatable :: kept(:)
        integer(int32) :: file_format, k

        call self%schedule%initialize(input, OUTPUT_TYPES_FIELD, time, file_format)
        self%directory = directory
        self%hdf5 = file_format == FILE_FORMATS_HDF5
        call self%xdmf%initialize(directory%get_path()//"Files/", STEM, input%get_computation_dimension())
        self%count = 0
        allocate (self%times(0), self%quantities(0))
        if (.not. self%schedule%is_active()) return
        call input%get_field_variables(names)
        allocate (named(size(names)), kept(size(names)))
        do k = 1, size(names, kind=int32)
            call named(k)%initialize(names(k))
            kept(k) = named(k)%is_known()
            if (kept(k)) kept(k) = available(named(k)%get_first())
        end do
        deallocate (self%quantities)
        allocate (self%quantities, source=pack(named, kept))
    end subroutine initialize_field_writer

    !> Ask whether the fields are due at `time`, and move the schedule past it.
    subroutine check_field_writer(self, time, force, due)
        implicit none (type, external)
        class(type_field_writer), intent(inout) :: self
        !> Time of the accepted state, s.
        real(real64), intent(in) :: time
        logical, intent(in) :: force
        logical, intent(inout) :: due

        call self%schedule%check(time, force, due)
    end subroutine check_field_writer

    !> Write the fields of a vector as those of `time`, collectively.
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
        character(len=:), allocatable :: files
        real(real64), allocatable :: times(:)
        logical :: on_points(size(self%quantities))
        integer(c_int) :: ierr

        allocate (files, source=self%directory%get_path()//"Files/")
        allocate (times, source=[self%times, self%schedule%get_output_time(time)])
        call move_alloc(times, self%times)
        self%count = self%count + 1
        call file%initialize(dm)
        if (self%hdf5) then
            call file%write_step(fields, files//STEM//".h5", self%count - 1, self%times(self%count), self%num_points, &
                                 self%num_cells, self%length, on_points, ierr)
        else
            call file%write_vtu(fields, files//file_stem(self%count - 1)//".vtu", ierr)
        end if
        if (ierr /= 0) error stop "PETSc could not write a field file"
        if (.not. self%directory%is_root()) return
        if (self%hdf5) then
            call self%xdmf%add_step(self%count - 1, self%times(self%count), self%num_points, self%num_cells, self%length, &
                                    self%quantities, on_points)
        else
            call self%write_collection()
        end if
    end subroutine write_field_file

    !> Rewrite `Out.pvd` with every file written so far, in output time units.
    subroutine write_collection(self)
        implicit none (type, external)
        class(type_field_writer), intent(in) :: self

        integer(int32) :: unit, status, k

        open (newunit=unit, file=self%directory%get_path()//"Files/"//STEM//".pvd", status="replace", action="write", iostat=status)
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

        allocate (quantities, source=self%quantities)
    end function get_field_quantities

    !> The next output time, s; past every time when no file is written.
    pure function get_next_field_time(self) result(time)
        implicit none (type, external)
        class(type_field_writer), intent(in) :: self
        real(real64) :: time

        time = self%schedule%get_next_time()
    end function get_next_field_time

    !> The name of a VTU file without its extension, numbered from zero.
    pure function file_stem(number) result(file_name)
        implicit none (type, external)
        integer(int32), intent(in) :: number
        character(len=:), allocatable :: file_name

        character(len=16) :: buffer

        write (buffer, '(i0.3)') number
        allocate (file_name, source=STEM//"_"//trim(buffer))
    end function file_stem

end module io_output_fields
