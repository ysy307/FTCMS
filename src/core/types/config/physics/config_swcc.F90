module types_config_physics_swcc
    use, intrinsic :: iso_fortran_env, only: real64, int32
    use :: core_types_config_base, only:abst_config
    use :: types_config_physics_base, only:abst_config_physics_model
    implicit none (type, external)
    private

    public :: type_config_wrf
    public :: type_config_hcf

    !> Structure to hold common parameters for all WRF models.
    type, extends(abst_config_physics_model) :: type_config_wrf
        private
        !> Model identification number
        integer(int32) :: swcc_model = -1
        !> Residual water content, $\theta_\mathrm{r}$ [-]
        real(real64) :: theta_r = 0.0_real64
        !> Saturated water content, $\theta_\mathrm{s}$ [-]
        real(real64) :: theta_s = 0.0_real64
        !> Inverse of the air-entry value or scaling parameter, $\alpha_1$ [1/L]
        real(real64) :: alpha1 = 0.0_real64
        !> Pore-size distribution index, $n_1$ [-]
        real(real64) :: n1 = 0.0_real64
        !> Asymmetry parameter, $m_1$ [-]
        real(real64) :: m1 = 0.0_real64
        !> Critical pressure head for modified models, $h_\mathrm{crit}$ [L]
        real(real64) :: h_crit = 0.0_real64
        !> Scaling parameter for secondary porosity, $\alpha_2$ [1/L]
        real(real64) :: alpha2 = 0.0_real64
        !> Pore-size distribution index for secondary porosity, $n_2$ [-]
        real(real64) :: n2 = 0.0_real64
        !> Asymmetry parameter for secondary porosity, $m_2$ [-]
        real(real64) :: m2 = 0.0_real64
        !> Weighting factor for primary porosity, $w_1$ [-]
        real(real64) :: w1 = 0.0_real64
        !> Weighting factor for secondary porosity, $w_2$ [-]
        real(real64) :: w2 = 0.0_real64
    contains
        procedure, pass(self), public :: copy => copy_config_wrf
        procedure, pass(self), public :: reset => reset_config_wrf
        procedure, public, pass(self) :: set_values => set_values_config_wrf
        procedure, public, pass(self) :: get_values => get_values_config_wrf
    end type type_config_wrf

    type, extends(type_config_wrf) :: type_config_hcf
        private
        !> HCF model identification
        integer(int32) :: model = -1
        !> Water viscosity model identification
        integer(int32) :: water_viscosity_model = -1
        !> Saturated hydraulic conductivity [L/T]
        real(real64) :: k_sat
        !> Pore tortuosity / pore-connectivity parameter [-]
        real(real64) :: l
        !> Ice impedance factor [-]
        real(real64) :: omega
        !> Gain factor for numerical adjustment [-]
        real(real64) :: gain_factor
    contains
        procedure, pass(self), public :: copy => copy_config_hcf
        procedure, pass(self), public :: reset => reset_config_hcf
        procedure, public, pass(self) :: set_hcf_values => set_hcf_values_config_hcf
        procedure, public, pass(self) :: get_hcf_values => get_hcf_values_config_hcf
    end type

contains

    !> Copy values from another type_config_wrf
    subroutine copy_config_wrf(self, source)
        implicit none (type, external)
        class(type_config_wrf), intent(inout) :: self
        class(abst_config), intent(in) :: source

        call self%copy_base(source)

        select type (source)
        class is (type_config_wrf)
            call self%set(self%swcc_model, source%swcc_model)
            call self%set(self%theta_s, source%theta_s)
            call self%set(self%theta_r, source%theta_r)
            call self%set(self%alpha1, source%alpha1)
            call self%set(self%n1, source%n1)
            call self%set(self%m1, source%m1)
            call self%set(self%h_crit, source%h_crit)
            call self%set(self%alpha2, source%alpha2)
            call self%set(self%n2, source%n2)
            call self%set(self%m2, source%m2)
            call self%set(self%w1, source%w1)
            call self%set(self%w2, source%w2)
        class default
            call self%reset()
        end select
    end subroutine copy_config_wrf

    !> Reset all values in type_config_wrf to defaults
    subroutine reset_config_wrf(self)
        implicit none (type, external)
        class(type_config_wrf), intent(inout) :: self

        call self%reset_base()

        self%swcc_model = -1
        self%theta_s = 0.0_real64
        self%theta_r = 0.0_real64
        self%alpha1 = 0.0_real64
        self%n1 = 0.0_real64
        self%m1 = 0.0_real64
        self%h_crit = 0.0_real64
        self%alpha2 = 0.0_real64
        self%n2 = 0.0_real64
        self%m2 = 0.0_real64
        self%w1 = 0.0_real64
        self%w2 = 0.0_real64
    end subroutine reset_config_wrf

    !> Copy values from another type_config_hcf, calling parent copy
    subroutine copy_config_hcf(self, source)
        implicit none (type, external)
        class(type_config_hcf), intent(inout) :: self
        class(abst_config), intent(in) :: source

        select type (source)
        type is (type_config_hcf)
            call copy_config_wrf(self, source)
            call self%set(self%model, source%model)
            call self%set(self%water_viscosity_model, source%water_viscosity_model)
            call self%set(self%k_sat, source%k_sat)
            call self%set(self%l, source%l)
            call self%set(self%omega, source%omega)
            call self%set(self%gain_factor, source%gain_factor)
        class default
            call self%reset()
        end select
    end subroutine copy_config_hcf

    !> Reset all values in type_config_hcf, calling parent reset
    subroutine reset_config_hcf(self)
        implicit none (type, external)
        class(type_config_hcf), intent(inout) :: self

        call reset_config_wrf(self)

        self%model = -1
        self%water_viscosity_model = -1
        self%k_sat = 0.0_real64
        self%l = 0.0_real64
        self%omega = 0.0_real64
        self%gain_factor = 0.0_real64
    end subroutine reset_config_hcf

    !> Set any of the components given.
    subroutine set_values_config_wrf(self, swcc_model, theta_r, theta_s, alpha1, n1, m1, h_crit, alpha2, n2, m2, &
            w1, w2)
        implicit none (type, external)
        class(type_config_wrf), intent(inout) :: self
        integer(int32), intent(in), optional :: swcc_model
        real(real64), intent(in), optional :: theta_r
        real(real64), intent(in), optional :: theta_s
        real(real64), intent(in), optional :: alpha1
        real(real64), intent(in), optional :: n1
        real(real64), intent(in), optional :: m1
        real(real64), intent(in), optional :: h_crit
        real(real64), intent(in), optional :: alpha2
        real(real64), intent(in), optional :: n2
        real(real64), intent(in), optional :: m2
        real(real64), intent(in), optional :: w1
        real(real64), intent(in), optional :: w2

        if (present(swcc_model)) self%swcc_model = swcc_model
        if (present(theta_r)) self%theta_r = theta_r
        if (present(theta_s)) self%theta_s = theta_s
        if (present(alpha1)) self%alpha1 = alpha1
        if (present(n1)) self%n1 = n1
        if (present(m1)) self%m1 = m1
        if (present(h_crit)) self%h_crit = h_crit
        if (present(alpha2)) self%alpha2 = alpha2
        if (present(n2)) self%n2 = n2
        if (present(m2)) self%m2 = m2
        if (present(w1)) self%w1 = w1
        if (present(w2)) self%w2 = w2
    end subroutine set_values_config_wrf

    !> Copy out any of the components asked for.
    subroutine get_values_config_wrf(self, swcc_model, theta_r, theta_s, alpha1, n1, m1, h_crit, alpha2, n2, m2, &
            w1, w2)
        implicit none (type, external)
        class(type_config_wrf), intent(in) :: self
        integer(int32), intent(inout), optional :: swcc_model
        real(real64), intent(inout), optional :: theta_r
        real(real64), intent(inout), optional :: theta_s
        real(real64), intent(inout), optional :: alpha1
        real(real64), intent(inout), optional :: n1
        real(real64), intent(inout), optional :: m1
        real(real64), intent(inout), optional :: h_crit
        real(real64), intent(inout), optional :: alpha2
        real(real64), intent(inout), optional :: n2
        real(real64), intent(inout), optional :: m2
        real(real64), intent(inout), optional :: w1
        real(real64), intent(inout), optional :: w2

        if (present(swcc_model)) swcc_model = self%swcc_model
        if (present(theta_r)) theta_r = self%theta_r
        if (present(theta_s)) theta_s = self%theta_s
        if (present(alpha1)) alpha1 = self%alpha1
        if (present(n1)) n1 = self%n1
        if (present(m1)) m1 = self%m1
        if (present(h_crit)) h_crit = self%h_crit
        if (present(alpha2)) alpha2 = self%alpha2
        if (present(n2)) n2 = self%n2
        if (present(m2)) m2 = self%m2
        if (present(w1)) w1 = self%w1
        if (present(w2)) w2 = self%w2
    end subroutine get_values_config_wrf

    !> Set any of the components given.
    subroutine set_hcf_values_config_hcf(self, model, water_viscosity_model, k_sat, l, omega, gain_factor)
        implicit none (type, external)
        class(type_config_hcf), intent(inout) :: self
        integer(int32), intent(in), optional :: model
        integer(int32), intent(in), optional :: water_viscosity_model
        real(real64), intent(in), optional :: k_sat
        real(real64), intent(in), optional :: l
        real(real64), intent(in), optional :: omega
        real(real64), intent(in), optional :: gain_factor

        if (present(model)) self%model = model
        if (present(water_viscosity_model)) self%water_viscosity_model = water_viscosity_model
        if (present(k_sat)) self%k_sat = k_sat
        if (present(l)) self%l = l
        if (present(omega)) self%omega = omega
        if (present(gain_factor)) self%gain_factor = gain_factor
    end subroutine set_hcf_values_config_hcf

    !> Copy out any of the components asked for.
    subroutine get_hcf_values_config_hcf(self, model, water_viscosity_model, k_sat, l, omega, gain_factor)
        implicit none (type, external)
        class(type_config_hcf), intent(in) :: self
        integer(int32), intent(inout), optional :: model
        integer(int32), intent(inout), optional :: water_viscosity_model
        real(real64), intent(inout), optional :: k_sat
        real(real64), intent(inout), optional :: l
        real(real64), intent(inout), optional :: omega
        real(real64), intent(inout), optional :: gain_factor

        if (present(model)) model = self%model
        if (present(water_viscosity_model)) water_viscosity_model = self%water_viscosity_model
        if (present(k_sat)) k_sat = self%k_sat
        if (present(l)) l = self%l
        if (present(omega)) omega = self%omega
        if (present(gain_factor)) gain_factor = self%gain_factor
    end subroutine get_hcf_values_config_hcf

end module types_config_physics_swcc
