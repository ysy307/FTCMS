!> The one place FTCMS talks to MPI.
!>
!> `type_communicator` holds a communicator and offers the collective operations
!> FTCMS uses. With `_MPI` it calls the `mpi_f08` binding, whose explicit
!> interfaces cover the buffer arguments; without it every operation is the
!> single-process result. A handle from the `mpi` binding, such as
!> `PETSC_COMM_WORLD`, is adopted with `initialize`.
module core_parallel_mpi
    use, intrinsic :: iso_fortran_env, only: error_unit, int32, real64
    use :: core_allocate, only: allocate_array
#ifdef _MPI
    use :: mpi_f08, only: MPI_Abort, MPI_Allreduce, MPI_Barrier, MPI_Bcast, MPI_CHARACTER, MPI_Comm, MPI_Comm_rank, &
            MPI_Comm_size, MPI_COMM_WORLD, MPI_DOUBLE_PRECISION, MPI_IN_PLACE, MPI_INTEGER, MPI_MAX, MPI_Reduce, MPI_SUM
#endif
    implicit none (type, external)
    private

    public :: type_communicator

    !> A communicator; the default is the world communicator.
    type :: type_communicator
        private
#ifdef _MPI
        type(MPI_Comm) :: handle = MPI_COMM_WORLD
#else
        integer(int32) :: handle = 0
#endif
    contains
        ! ---- Lifecycle ----
        procedure, public, pass(self) :: initialize => initialize_type_communicator
        ! ---- Algorithm / Operation ----
        procedure, public, pass(self) :: abort => abort_communicator
        procedure, public, pass(self) :: barrier => barrier_communicator
        procedure, public, pass(self) :: broadcast_environment_variable => broadcast_environment_variable_communicator
        generic, public :: broadcast => broadcast_int32, broadcast_character
        generic, public :: compute_global_max => compute_global_max_int32
        generic, public :: compute_global_sum => compute_global_sum_int32, compute_global_sum_real64
        generic, public :: compute_root_sum => compute_root_sum_real64, compute_root_sum_real64_matrix
        ! ---- Getter ----
        procedure, public, pass(self) :: get_rank => get_rank_communicator
        procedure, public, pass(self) :: get_size => get_size_communicator
        procedure, private, pass(self) :: broadcast_int32
        procedure, private, pass(self) :: broadcast_character
        procedure, private, pass(self) :: compute_global_max_int32
        procedure, private, pass(self) :: compute_global_sum_int32
        procedure, private, pass(self) :: compute_global_sum_real64
        procedure, private, pass(self) :: compute_root_sum_real64
        procedure, private, pass(self) :: compute_root_sum_real64_matrix
    end type type_communicator

contains

    !> Adopt a handle of the `mpi` binding, for example `PETSC_COMM_WORLD`.
    subroutine initialize_type_communicator(self, handle)
        implicit none (type, external)
        class(type_communicator), intent(inout) :: self
        integer(int32), intent(in) :: handle

#ifdef _MPI
        self%handle = MPI_Comm(handle)
#else
        self%handle = handle
#endif
    end subroutine initialize_type_communicator

    !> Stop every rank of the communicator with `error_code`.
    subroutine abort_communicator(self, error_code)
        implicit none (type, external)
        class(type_communicator), intent(in) :: self
        integer(int32), intent(in) :: error_code

#ifdef _MPI
        integer(int32) :: ierr

        call MPI_Abort(self%handle, error_code, ierr)
#endif
        write (error_unit, '(A,I0)') "FTCMS aborted with error code ", error_code
        error stop
    end subroutine abort_communicator

    subroutine barrier_communicator(self, ierr)
        implicit none (type, external)
        class(type_communicator), intent(in) :: self
        integer(int32), intent(inout) :: ierr

        ierr = 0
#ifdef _MPI
        call MPI_Barrier(self%handle, ierr)
#endif
    end subroutine barrier_communicator

    !> Read an environment variable on rank 0 and give every rank its value.
    !>
    !> `value` is empty and `status` nonzero when rank 0 does not have it set.
    subroutine broadcast_environment_variable_communicator(self, name, value, status)
        implicit none (type, external)
        class(type_communicator), intent(in) :: self
        character(len=*), intent(in) :: name
        character(len=:), allocatable, intent(inout) :: value
        integer(int32), intent(inout) :: status

        character(len=2048) :: buffer
        integer(int32) :: ierr, nul

        buffer = ''
        status = 0
        if (self%get_rank() == 0) then
            call get_environment_variable(name, buffer, status=status)
            if (status /= 0) buffer = ''
        end if
        call self%broadcast(status, 0, ierr)
        if (ierr == 0) call self%broadcast(buffer, 0, ierr)
        if (ierr /= 0) error stop "MPI could not broadcast an environment variable"

        nul = scan(buffer, achar(0))
        if (nul > 0) buffer(nul:) = ''
        call allocate_array(value, trim(buffer))
    end subroutine broadcast_environment_variable_communicator

    !> Copy `value` from rank `root` to every rank.
    subroutine broadcast_int32(self, value, root, ierr)
        implicit none (type, external)
        class(type_communicator), intent(in) :: self
        integer(int32), intent(inout) :: value
        integer(int32), intent(in) :: root
        integer(int32), intent(inout) :: ierr

        ierr = 0
#ifdef _MPI
        call MPI_Bcast(value, 1, MPI_INTEGER, root, self%handle, ierr)
#endif
    end subroutine broadcast_int32

    !> Copy the whole of `value` from rank `root`; every rank passes the same length.
    subroutine broadcast_character(self, value, root, ierr)
        implicit none (type, external)
        class(type_communicator), intent(in) :: self
        character(*), intent(inout) :: value
        integer(int32), intent(in) :: root
        integer(int32), intent(inout) :: ierr

        ierr = 0
#ifdef _MPI
        call MPI_Bcast(value, len(value), MPI_CHARACTER, root, self%handle, ierr)
#endif
    end subroutine broadcast_character

    !> Replace `value` by its maximum over the ranks.
    subroutine compute_global_max_int32(self, value, ierr)
        implicit none (type, external)
        class(type_communicator), intent(in) :: self
        integer(int32), intent(inout) :: value
        integer(int32), intent(inout) :: ierr

        ierr = 0
#ifdef _MPI
        call MPI_Allreduce(MPI_IN_PLACE, value, 1, MPI_INTEGER, MPI_MAX, self%handle, ierr)
#endif
    end subroutine compute_global_max_int32

    !> Replace `value` by its sum over the ranks.
    subroutine compute_global_sum_int32(self, value, ierr)
        implicit none (type, external)
        class(type_communicator), intent(in) :: self
        integer(int32), intent(inout) :: value
        integer(int32), intent(inout) :: ierr

        ierr = 0
#ifdef _MPI
        call MPI_Allreduce(MPI_IN_PLACE, value, 1, MPI_INTEGER, MPI_SUM, self%handle, ierr)
#endif
    end subroutine compute_global_sum_int32

    !> Replace each entry of `values` by its sum over the ranks.
    subroutine compute_global_sum_real64(self, values, ierr)
        implicit none (type, external)
        class(type_communicator), intent(in) :: self
        real(real64), intent(inout) :: values(:)
        integer(int32), intent(inout) :: ierr

        ierr = 0
#ifdef _MPI
        call MPI_Allreduce(MPI_IN_PLACE, values, size(values), MPI_DOUBLE_PRECISION, MPI_SUM, self%handle, ierr)
#endif
    end subroutine compute_global_sum_real64

    !> Sum `values` over the ranks into `total` on rank `root`; `total` is
    !> untouched elsewhere.
    subroutine compute_root_sum_real64(self, values, total, root, ierr)
        implicit none (type, external)
        class(type_communicator), intent(in) :: self
        real(real64), intent(in) :: values(:)
        real(real64), intent(inout) :: total(:)
        integer(int32), intent(in) :: root
        integer(int32), intent(inout) :: ierr

        ierr = 0
#ifdef _MPI
        call MPI_Reduce(values, total, size(values), MPI_DOUBLE_PRECISION, MPI_SUM, root, self%handle, ierr)
#else
        total = values
#endif
    end subroutine compute_root_sum_real64

    !> `compute_root_sum` for a matrix of the same shape on every rank.
    subroutine compute_root_sum_real64_matrix(self, values, total, root, ierr)
        implicit none (type, external)
        class(type_communicator), intent(in) :: self
        real(real64), intent(in) :: values(:, :)
        real(real64), intent(inout) :: total(:, :)
        integer(int32), intent(in) :: root
        integer(int32), intent(inout) :: ierr

        ierr = 0
#ifdef _MPI
        call MPI_Reduce(values, total, size(values), MPI_DOUBLE_PRECISION, MPI_SUM, root, self%handle, ierr)
#else
        total = values
#endif
    end subroutine compute_root_sum_real64_matrix

    !> Rank of this process; stops if MPI cannot report it.
    function get_rank_communicator(self) result(rank)
        implicit none (type, external)
        class(type_communicator), intent(in) :: self
        integer(int32) :: rank

        rank = 0
#ifdef _MPI
        block
            integer(int32) :: ierr

            call MPI_Comm_rank(self%handle, rank, ierr)
            if (ierr /= 0) error stop "MPI could not report the rank"
        end block
#endif
    end function get_rank_communicator

    !> Number of ranks; stops if MPI cannot report it.
    function get_size_communicator(self) result(num_ranks)
        implicit none (type, external)
        class(type_communicator), intent(in) :: self
        integer(int32) :: num_ranks

        num_ranks = 1
#ifdef _MPI
        block
            integer(int32) :: ierr

            call MPI_Comm_size(self%handle, num_ranks, ierr)
            if (ierr /= 0) error stop "MPI could not report the number of ranks"
        end block
#endif
    end function get_size_communicator

end module core_parallel_mpi
