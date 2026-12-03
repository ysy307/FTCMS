!> Ensemble manager for 1D atmospheric state (U, T, q) over a vertical column.
module physics_governing_atmosphere_ensemble
    use, intrinsic :: iso_fortran_env, only: int32, real64
    implicit none (type, external)
    private

    public :: type_atmos_state
    public :: type_ensemble_manager

    real(real64), parameter :: pi_atm = 3.14159265358979323846_real64
    !> The seed of the perturbations: the ranks each hold the same ensemble, and a run is repeatable.
    integer(int32), parameter :: ENSEMBLE_SEED = 20261204

    !> Single atmospheric state on a 1D vertical column.
    type :: type_atmos_state
        private
        integer(int32) :: n_nodes = 0
        real(real64), allocatable :: z(:)  ! height [m]
        real(real64), allocatable :: T(:)  ! temperature [C]
        real(real64), allocatable :: q(:)  ! specific humidity [kg/kg]
        real(real64), allocatable :: U(:)  ! wind speed [m/s]
    contains
        procedure, public, pass(self) :: initialize => initialize_atmos_state
        procedure, public, pass(self) :: destroy    => destroy_atmos_state
        ! ---- Mutator ----
        procedure, public, pass(self) :: set_vector => set_vector_atmos_state
        procedure, public, pass(self) :: set_top    => set_top_atmos_state
        ! ---- Algorithm ----
        procedure, public, pass(self) :: compute_diffusion => compute_diffusion_atmos_state
        ! ---- Getter ----
        procedure, public, pass(self) :: get_size    => get_size_atmos_state
        procedure, public, pass(self) :: get_heights => get_heights_atmos_state
        procedure, public, pass(self) :: get_vector  => get_vector_atmos_state
        procedure, public, pass(self) :: get_surface => get_surface_atmos_state
    end type type_atmos_state

    !> Manages an ensemble of atmospheric states.
    type :: type_ensemble_manager
        private
        integer(int32) :: n_members  = 0
        integer(int32) :: n_nodes    = 0
        real(real64)   :: max_height = 0.0_real64
        type(type_atmos_state), allocatable :: members(:)
    contains
        procedure, public, pass(self) :: initialize        => initialize_ensemble_manager
        procedure, public, pass(self) :: destroy           => destroy_ensemble_manager
        procedure, public, pass(self) :: add_perturbation  => add_perturbation_ensemble
        procedure, public, pass(self) :: compute_mean      => compute_mean_ensemble
        procedure, public, pass(self) :: compute_anomalies => compute_anomalies_ensemble
        ! ---- Mutator ----
        procedure, public, pass(self) :: set_member_vector => set_member_vector_ensemble
        procedure, public, pass(self) :: set_top           => set_top_ensemble
        ! ---- Algorithm ----
        procedure, public, pass(self) :: compute_member_diffusion => compute_member_diffusion_ensemble
        ! ---- Getter ----
        procedure, public, pass(self) :: get_num_members => get_num_members_ensemble
        procedure, public, pass(self) :: get_num_nodes   => get_num_nodes_ensemble
        procedure, public, pass(self) :: get_member_surface_wind => get_member_surface_wind_ensemble
    end type type_ensemble_manager

contains

    subroutine initialize_atmos_state(self, n_nodes, z_nodes)
        implicit none (type, external)
        class(type_atmos_state), intent(inout) :: self
        integer(int32), intent(in) :: n_nodes
        real(real64), intent(in) :: z_nodes(:)

        self%n_nodes = n_nodes
        allocate (self%z(n_nodes), self%T(n_nodes), self%q(n_nodes), self%U(n_nodes))
        self%z(:) = z_nodes
        self%T = 3.0_real64    ! background [C]: Jan mean near-surface temp (updated by ETKF)
        self%q = 3.0e-3_real64   ! background [kg/kg]: typical winter specific humidity
        self%U = 2.0_real64    ! background [m/s]: light background wind
    end subroutine initialize_atmos_state

    subroutine destroy_atmos_state(self)
        implicit none (type, external)
        class(type_atmos_state), intent(inout) :: self

        if (allocated(self%z)) deallocate (self%z)
        if (allocated(self%T)) deallocate (self%T)
        if (allocated(self%q)) deallocate (self%q)
        if (allocated(self%U)) deallocate (self%U)
        self%n_nodes = 0
    end subroutine destroy_atmos_state

    !> Initializes ensemble with uniform vertical mesh from z=0 to max_height.
    !> @param[in] size      number of ensemble members
    !> @param[in] max_height top of atmosphere column [m]
    !> @param[in] num_nodes  number of vertical grid points
    subroutine initialize_ensemble_manager(self, size, max_height, num_nodes)
        implicit none (type, external)
        class(type_ensemble_manager), intent(inout) :: self
        integer(int32), intent(in) :: size
        real(real64), intent(in) :: max_height
        integer(int32), intent(in) :: num_nodes

        integer(int32) :: k, seed_size
        real(real64), allocatable :: z_nodes(:)

        call random_seed(size=seed_size)
        call random_seed(put=[(ENSEMBLE_SEED + k, k=1, seed_size)])
        self%n_members  = size
        self%n_nodes    = num_nodes
        self%max_height = max_height

        allocate (z_nodes(num_nodes))
        do k = 1, num_nodes
            z_nodes(k) = max_height * real(k - 1, real64) / real(num_nodes - 1, real64)
        end do

        allocate (self%members(size))
        do k = 1, size
            call self%members(k)%initialize(num_nodes, z_nodes)
        end do

        deallocate (z_nodes)
    end subroutine initialize_ensemble_manager

    subroutine destroy_ensemble_manager(self)
        implicit none (type, external)
        class(type_ensemble_manager), intent(inout) :: self

        integer(int32) :: k

        if (allocated(self%members)) then
            do k = 1, self%n_members
                call self%members(k)%destroy()
            end do
            deallocate (self%members)
        end if
        self%n_members = 0
        self%n_nodes   = 0
    end subroutine destroy_ensemble_manager

    ! Box-Muller transform: U(0,1) -> N(0,1)
    subroutine random_normal_atm(x)
        implicit none (type, external)
        real(real64), intent(inout) :: x

        real(real64) :: u1, u2

        u1 = 0.0_real64
        do while (u1 <= 0.0_real64)
            call random_number(u1)
        end do
        call random_number(u2)
        x = sqrt(-2.0_real64 * log(u1)) * cos(2.0_real64 * pi_atm * u2)
    end subroutine random_normal_atm

    !> Adds Gaussian random perturbations to all ensemble members.
    subroutine add_perturbation_ensemble(self, sigma_T, sigma_q, sigma_U)
        implicit none (type, external)
        class(type_ensemble_manager), intent(inout) :: self
        real(real64), intent(in) :: sigma_T
        real(real64), intent(in) :: sigma_q
        real(real64), intent(in) :: sigma_U

        integer(int32) :: k
        real(real64) :: rn

        ! One random scalar per member per variable, applied uniformly to all nodes.
        ! This creates perfect vertical correlation so ETKF can propagate obs information.
        do k = 1, self%n_members
            call random_normal_atm(rn)
            self%members(k)%T(:) = self%members(k)%T(:) + sigma_T * rn
            call random_normal_atm(rn)
            self%members(k)%q(:) = max(0.0_real64, self%members(k)%q(:) + sigma_q * rn)
            call random_normal_atm(rn)
            self%members(k)%U(:) = max(0.0_real64, self%members(k)%U(:) + sigma_U * rn)
        end do
    end subroutine add_perturbation_ensemble

    !> Computes ensemble mean state into mean_state.
    subroutine compute_mean_ensemble(self, mean_state)
        implicit none (type, external)
        class(type_ensemble_manager), intent(inout) :: self
        type(type_atmos_state), intent(inout) :: mean_state

        integer(int32) :: k
        real(real64) :: inv_N

        if (self%n_members == 0 .or. self%n_nodes == 0) return

        if (.not. allocated(mean_state%T)) then
            call mean_state%initialize(self%n_nodes, self%members(1)%z)
        end if

        mean_state%T = 0.0_real64
        mean_state%q = 0.0_real64
        mean_state%U = 0.0_real64

        do k = 1, self%n_members
            mean_state%T(:) = mean_state%T + self%members(k)%T
            mean_state%q(:) = mean_state%q + self%members(k)%q
            mean_state%U(:) = mean_state%U + self%members(k)%U
        end do

        inv_N = 1.0_real64 / real(self%n_members, real64)
        mean_state%T(:) = mean_state%T * inv_N
        mean_state%q(:) = mean_state%q * inv_N
        mean_state%U(:) = mean_state%U * inv_N
    end subroutine compute_mean_ensemble

    !> Returns anomaly matrix Xf(n_state, n_members), n_state = 3*n_nodes.
    !> State vector ordering: [T(1:n), q(1:n), U(1:n)].
    subroutine compute_anomalies_ensemble(self, mean_state, Xf)
        implicit none (type, external)
        class(type_ensemble_manager), intent(inout) :: self
        type(type_atmos_state), intent(in) :: mean_state
        real(real64), allocatable, intent(inout) :: Xf(:, :)

        integer(int32) :: k, n

        n = self%n_nodes
        if (allocated(Xf)) deallocate (Xf)
        allocate (Xf(3*n, self%n_members))

        do k = 1, self%n_members
            Xf(1:n, k)           = self%members(k)%T - mean_state%T
            Xf(n + 1:2*n, k)     = self%members(k)%q - mean_state%q
            Xf(2*n + 1:3*n, k)   = self%members(k)%U - mean_state%U
        end do
    end subroutine compute_anomalies_ensemble

    !> The profile as one state vector, \([T; q; U]\), each of `get_size` entries.
    pure function get_vector_atmos_state(self) result(vector)
        implicit none (type, external)
        class(type_atmos_state), intent(in) :: self
        real(real64) :: vector(3*self%n_nodes)

        vector = [self%T, self%q, self%U]
    end function get_vector_atmos_state

    !> Replace the profile by the state vector \([T; q; U]\).
    pure subroutine set_vector_atmos_state(self, vector)
        implicit none (type, external)
        class(type_atmos_state), intent(inout) :: self
        real(real64), intent(in) :: vector(:)

        self%T(:) = vector(1:self%n_nodes)
        self%q(:) = vector(self%n_nodes + 1:2*self%n_nodes)
        self%U(:) = vector(2*self%n_nodes + 1:3*self%n_nodes)
    end subroutine set_vector_atmos_state

    !> Hold the top node at the upper boundary values.
    pure subroutine set_top_atmos_state(self, temperature, humidity, wind)
        implicit none (type, external)
        class(type_atmos_state), intent(inout) :: self
        real(real64), intent(in) :: temperature, humidity, wind

        self%T(self%n_nodes) = temperature
        self%q(self%n_nodes) = humidity
        self%U(self%n_nodes) = wind
    end subroutine set_top_atmos_state

    pure integer(int32) function get_size_atmos_state(self)
        implicit none (type, external)
        class(type_atmos_state), intent(in) :: self

        get_size_atmos_state = self%n_nodes
    end function get_size_atmos_state

    !> Node heights, m.
    pure function get_heights_atmos_state(self) result(z)
        implicit none (type, external)
        class(type_atmos_state), intent(in) :: self
        real(real64) :: z(self%n_nodes)

        z = self%z
    end function get_heights_atmos_state

    !> Temperature, humidity and wind at the lowest node.
    pure subroutine get_surface_atmos_state(self, temperature, humidity, wind)
        implicit none (type, external)
        class(type_atmos_state), intent(in) :: self
        real(real64), intent(inout) :: temperature, humidity, wind

        temperature = self%T(1)
        humidity = self%q(1)
        wind = self%U(1)
    end subroutine get_surface_atmos_state

    !> Replace member `k` by the state vector \([T; q; U]\).
    pure subroutine set_member_vector_ensemble(self, k, vector)
        implicit none (type, external)
        class(type_ensemble_manager), intent(inout) :: self
        integer(int32), intent(in) :: k
        real(real64), intent(in) :: vector(:)

        call self%members(k)%set_vector(vector)
    end subroutine set_member_vector_ensemble

    !> Hold the top node of every member at the upper boundary values.
    pure subroutine set_top_ensemble(self, temperature, humidity, wind)
        implicit none (type, external)
        class(type_ensemble_manager), intent(inout) :: self
        real(real64), intent(in) :: temperature, humidity, wind

        integer(int32) :: k

        do k = 1, self%n_members
            call self%members(k)%set_top(temperature, humidity, wind)
        end do
    end subroutine set_top_ensemble

    pure integer(int32) function get_num_members_ensemble(self)
        implicit none (type, external)
        class(type_ensemble_manager), intent(in) :: self

        get_num_members_ensemble = self%n_members
    end function get_num_members_ensemble

    pure integer(int32) function get_num_nodes_ensemble(self)
        implicit none (type, external)
        class(type_ensemble_manager), intent(in) :: self

        get_num_nodes_ensemble = self%n_nodes
    end function get_num_nodes_ensemble

    !> One implicit (backward Euler) step of vertical diffusion of T and q.
    !>
    !> \[ T_i^{n+1}-T_i^n = \Delta t\,K_z\,(T_{i+1}-2T_i+T_{i-1})/\Delta z^2 \]
    !>
    !> with the lowest node held at the surface values and the top node at its
    !> own values. One Thomas sweep per field, \(O(n)\).
    pure subroutine compute_diffusion_atmos_state(self, diffusivity, dt, surface_temperature, surface_humidity)
        implicit none (type, external)
        class(type_atmos_state), intent(inout) :: self
        !> \(K_z\), m2/s.
        real(real64), intent(in) :: diffusivity
        !> Step, s.
        real(real64), intent(in) :: dt
        !> Temperature and humidity the soil surface holds the lowest node at.
        real(real64), intent(in) :: surface_temperature, surface_humidity

        real(real64) :: a(self%n_nodes), b(self%n_nodes), c(self%n_nodes), r_T(self%n_nodes), r_q(self%n_nodes)
        real(real64) :: dz, alpha
        integer(int32) :: i, n

        n = self%n_nodes
        do i = 2, n - 1
            dz = self%z(i + 1) - self%z(i)
            alpha = diffusivity * dt / (dz**2)
            a(i) = -alpha
            b(i) = 1.0_real64 + 2.0_real64 * alpha
            c(i) = -alpha
            r_T(i) = self%T(i)
            r_q(i) = self%q(i)
        end do
        a(1) = 0.0_real64
        b(1) = 1.0_real64
        c(1) = 0.0_real64
        r_T(1) = surface_temperature
        r_q(1) = surface_humidity
        a(n) = 0.0_real64
        b(n) = 1.0_real64
        c(n) = 0.0_real64
        r_T(n) = self%T(n)
        r_q(n) = self%q(n)

        do i = 2, n
            alpha = a(i) / b(i - 1)
            b(i) = b(i) - alpha * c(i - 1)
            r_T(i) = r_T(i) - alpha * r_T(i - 1)
            r_q(i) = r_q(i) - alpha * r_q(i - 1)
        end do
        self%T(n) = r_T(n) / b(n)
        self%q(n) = r_q(n) / b(n)
        do i = n - 1, 1, -1
            self%T(i) = (r_T(i) - c(i) * self%T(i + 1)) / b(i)
            self%q(i) = (r_q(i) - c(i) * self%q(i + 1)) / b(i)
        end do
    end subroutine compute_diffusion_atmos_state

    !> One diffusion step of member `k`; see `type_atmos_state%compute_diffusion`.
    pure subroutine compute_member_diffusion_ensemble(self, k, diffusivity, dt, surface_temperature, surface_humidity)
        implicit none (type, external)
        class(type_ensemble_manager), intent(inout) :: self
        integer(int32), intent(in) :: k
        real(real64), intent(in) :: diffusivity, dt, surface_temperature, surface_humidity

        call self%members(k)%compute_diffusion(diffusivity, dt, surface_temperature, surface_humidity)
    end subroutine compute_member_diffusion_ensemble

    !> Wind speed at the lowest node of member `k`, m/s.
    pure real(real64) function get_member_surface_wind_ensemble(self, k)
        implicit none (type, external)
        class(type_ensemble_manager), intent(in) :: self
        integer(int32), intent(in) :: k

        get_member_surface_wind_ensemble = self%members(k)%U(1)
    end function get_member_surface_wind_ensemble

end module physics_governing_atmosphere_ensemble
