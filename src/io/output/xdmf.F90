!> The XDMF description of an HDF5 field file, which ParaView opens.
module io_output_xdmf
    use, intrinsic :: iso_fortran_env, only: int32, int64, real64
    use :: stdlib_strings, only: to_string
    use :: core_allocate, only: allocate_array
    use :: io_output_quantity, only: type_output_quantity
    implicit none (type, external)
    private

    public :: type_xdmf_file

    character(len=*), parameter :: LINE = new_line("a")
    character(len=*), parameter :: HEADER = '<?xml version="1.0"?>'//LINE//'<Xdmf Version="3.0">'//LINE//'  <Domain>'//LINE// &
                                   '    <Grid Name="fields" GridType="Collection" CollectionType="Temporal">'//LINE
    character(len=*), parameter :: FOOTER = '    </Grid>'//LINE//'  </Domain>'//LINE//'</Xdmf>'//LINE

    !> One XDMF file, complete after every step added to it.
    type :: type_xdmf_file
        private
        !> The file, and the HDF5 file beside it that it describes.
        character(len=:), allocatable :: path
        character(len=:), allocatable :: data_file
        !> Where the next step goes: over the footer.
        integer(int64) :: next = 1_int64
        !> The coordinates of a point: two, or three for a solid.
        integer(int32) :: width = 2
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_xdmf_file
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: add_step => add_xdmf_step
        procedure, private, pass(self) :: describe_data
    end type type_xdmf_file

contains

    !> Choose the files; nothing is written before the first step.
    subroutine initialize_xdmf_file(self, directory, stem, dimension)
        implicit none (type, external)
        class(type_xdmf_file), intent(inout) :: self
        !> Where both files are, with a trailing slash.
        character(len=*), intent(in) :: directory
        !> The name of both, without the extension.
        character(len=*), intent(in) :: stem
        !> Of the cells; XDMF has no geometry of one coordinate.
        integer(int32), intent(in) :: dimension

        call allocate_array(self%path, directory//stem//".xdmf")
        call allocate_array(self%data_file, stem//".h5")
        self%next = 1_int64
        self%width = max(dimension, 2_int32)
    end subroutine initialize_xdmf_file

    !> Describe one step of the HDF5 file. Costs the same however many were added before.
    !>
    !> Fails by `error stop` when the file cannot be written.
    subroutine add_xdmf_step(self, step, time, num_points, num_cells, length, quantities, on_points)
        implicit none (type, external)
        class(type_xdmf_file), intent(inout) :: self
        !> The number of the step, and its time as the file states it.
        integer(int32), intent(in) :: step
        real(real64), intent(in) :: time
        !> The size of the mesh, and the length of the dataset of its cells.
        integer(int32), intent(in) :: num_points
        integer(int32), intent(in) :: num_cells
        integer(int32), intent(in) :: length
        !> What the step holds, and whether each is on the points; else it is on the cells.
        type(type_output_quantity), intent(in) :: quantities(:)
        logical, intent(in) :: on_points(:)

        character(len=*), parameter :: FAILED = "The XDMF file could not be written"
        character(len=32) :: stamp
        character(len=16) :: number
        integer(int32) :: unit, status, k

        write (stamp, '(es24.16)') time
        write (number, '(i0.6)') step
        open (newunit=unit, file=self%path, access="stream", form="unformatted", action="readwrite", iostat=status, &
              status=merge("replace", "old    ", self%next == 1_int64))
        if (status /= 0) error stop FAILED
        if (self%next == 1_int64) then
            write (unit, pos=self%next, iostat=status) HEADER
        else
            write (unit, pos=self%next, iostat=status)
        end if
        if (status /= 0) error stop FAILED
        write (unit, iostat=status) '      <Grid Name="mesh" GridType="Uniform">'//LINE// &
            '        <Time Value="'//trim(adjustl(stamp))//'"/>'//LINE// &
            '        <Topology TopologyType="Mixed" NumberOfElements="'//to_string(num_cells)//'">'//LINE// &
            self%describe_data("mesh/cells", to_string(length), 'NumberType="Int" Precision="4"')// &
            '        </Topology>'//LINE// &
            '        <Geometry GeometryType="'//"XYZ"(:self%width)//'">'//LINE// &
            self%describe_data("mesh/points", to_string(num_points)//" "//to_string(self%width), &
                               'NumberType="Float" Precision="8"')// &
            '        </Geometry>'//LINE
        if (status /= 0) error stop FAILED
        do k = 1, size(quantities, kind=int32)
            ! A vector has three components, a zero third one in the plane.
            write (unit, iostat=status) '        <Attribute Name="'//quantities(k)%get_name()//'" AttributeType="'// &
                trim(merge("Vector", "Scalar", quantities(k)%get_width() > 1))//'" Center="'// &
                merge("Node", "Cell", on_points(k))//'">'//LINE// &
                self%describe_data(trim("steps/"//trim(number)//"/"//merge("points", "cells ", on_points(k)))//"/"// &
                                   quantities(k)%get_name(), &
                                   to_string(merge(num_points, num_cells, on_points(k)))// &
                                   trim(merge(" 3", "  ", quantities(k)%get_width() > 1)), &
                                   'NumberType="Float" Precision="8"')//'        </Attribute>'//LINE
            if (status /= 0) error stop FAILED
        end do
        write (unit, iostat=status) '      </Grid>'//LINE
        if (status /= 0) error stop FAILED
        inquire (unit, pos=self%next)
        write (unit, iostat=status) FOOTER
        if (status /= 0) error stop FAILED
        close (unit)
    end subroutine add_xdmf_step

    !> The element that names a dataset of the HDF5 file.
    pure function describe_data(self, name, dimensions, number_type) result(text)
        implicit none (type, external)
        class(type_xdmf_file), intent(in) :: self
        character(len=*), intent(in) :: name
        character(len=*), intent(in) :: dimensions
        character(len=*), intent(in) :: number_type
        character(len=:), allocatable :: text

        allocate (text, source='          <DataItem Dimensions="'//dimensions//'" '//number_type//' Format="HDF">'// &
                                self%data_file//":/"//name//'</DataItem>'//LINE)
    end function describe_data

end module io_output_xdmf
