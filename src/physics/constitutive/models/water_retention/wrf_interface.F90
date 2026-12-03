!> Module containing Soil Water Retention Function (WRF) models.
!> These models describe the relationship between soil water potential (pressure head) and volumetric water content.
!>
!> @note
!> In this project,
!> - Setting model parameters is called initialization (corresponding procedure: [[initialize(procedure)]])
!> @endnote
module models_wrf
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use :: module_core, only:type_config_wrf, SWCC_MODELS
    ! use :: module_core, only:WRF_BC, WRF_VG, WRF_KO, WRF_MVG, WRF_DURNER, WRF_DVGCH, &
    !     constitutive_UNIT_M, constitutive_UNIT_CM, constitutive_UNIT_PA
    use :: constitutive_constants, only:pi => circle_ratio, g => gravity_acceleration, rho_std => reference_water_density
    implicit none (type, external)
    private

    !-------------------------------------
    ! Public Types and Interfaces
    !-------------------------------------
    public :: holder_wrfs
    public :: abst_wrf
    public :: type_wrf_bc
    public :: type_wrf_vg
    public :: type_wrf_ko
    public :: type_wrf_mvg
    public :: type_wrf_durner
    public :: type_wrf_dvgch

    !> Polymorphic wrapper/holder for WRF objects.
    type :: holder_wrfs
        private
        class(abst_wrf), allocatable :: p
    contains
        procedure, public, pass(self) :: initialize => initialize_holder_wrfs
        procedure, public, pass(self) :: calc => calc_holder_wrfs
        procedure, public, pass(self) :: deriv => deriv_holder_wrfs
        procedure, public, pass(self) :: calc_lscheme_capacity => calc_lscheme_capacity_holder_wrfs
        procedure, public, pass(self) :: is_initialized => is_initialized_holder_wrfs
        procedure, public, pass(self) :: is_set => is_set_holder_wrfs
    end type holder_wrfs

    interface
        !> Initialize the polymorphic holder with a specific material and its parameters.
        module subroutine initialize_holder_wrfs(self, config)
            implicit none (type, external)
            class(holder_wrfs), intent(inout) :: self
            type(type_config_wrf), intent(in) :: config
        end subroutine initialize_holder_wrfs
    end interface

    !> Abstract base class for all Water Retention Function models.
    type, abstract :: abst_wrf
        private
        logical :: initialized = .false.
        !> The retention curve's parameters, copied from its input.
        integer(int32) :: swcc_model = -1
        real(real64) :: theta_r = 0.0_real64
        real(real64) :: theta_s = 0.0_real64
        real(real64) :: alpha1 = 0.0_real64
        real(real64) :: n1 = 0.0_real64
        real(real64) :: m1 = 0.0_real64
        real(real64) :: h_crit = 0.0_real64
        real(real64) :: alpha2 = 0.0_real64
        real(real64) :: n2 = 0.0_real64
        real(real64) :: m2 = 0.0_real64
        real(real64) :: w1 = 0.0_real64
        real(real64) :: w2 = 0.0_real64
        real(real64) :: pressure_capacity_bound = 0.0_real64
    contains
        procedure, pass(self), public :: initialize => initialize_abst_wrf
        procedure(abst_calc_wrf), pass(self), public, deferred :: calc
        procedure(abst_calc_wrf_derivative), pass(self), public, deferred :: deriv
        procedure, pass(self), public :: calc_lscheme_capacity => calc_lscheme_capacity_wrf
        procedure, pass(self), private :: update_pressure_capacity_bound
        procedure, pass(self), public :: is_initialized => is_initialized_wrf
    end type abst_wrf

    abstract interface
        !> Calculate water content based on pressure head.
        pure subroutine abst_calc_wrf(self, h, Qw)
            import :: abst_wrf, real64
            implicit none (type, external)
            class(abst_wrf), intent(in) :: self
            !> Pressure head, \(h\) [L]
            real(real64), intent(in) :: h
            !> Water content, \(\theta_\mathrm{w}\) [-]
            real(real64), intent(inout) :: Qw
        end subroutine abst_calc_wrf

        !> Calculate derivative of water content with respect to pressure head.
        pure subroutine abst_calc_wrf_derivative(self, h, dQw_dh)
            import :: abst_wrf, real64
            implicit none (type, external)
            class(abst_wrf), intent(in) :: self
            !> Pressure head, \(h\) [L]
            real(real64), intent(in) :: h
            !> Water capacity, \(C(h) = \mathrm{d}\theta_\mathrm{w}/\mathrm{d}h\) [1/L]
            real(real64), intent(inout) :: dQw_dh
        end subroutine abst_calc_wrf_derivative
    end interface

    interface
        module subroutine initialize_abst_wrf(self, config)
            implicit none (type, external)
            class(abst_wrf), intent(inout) :: self
            type(type_config_wrf), intent(in) :: config
        end subroutine initialize_abst_wrf

        module pure function is_initialized_wrf(self) result(initialized)
            implicit none (type, external)
            class(abst_wrf), intent(in) :: self
            logical :: initialized
        end function is_initialized_wrf

        module subroutine calc_lscheme_capacity_wrf(self, capacity)
            implicit none (type, external)
            class(abst_wrf), intent(in) :: self
            real(real64), intent(inout) :: capacity
        end subroutine calc_lscheme_capacity_wrf

        module subroutine update_pressure_capacity_bound(self)
            implicit none (type, external)
            class(abst_wrf), intent(inout) :: self
        end subroutine update_pressure_capacity_bound
    end interface

    !> Brooks-Corey model implementation.
    type, extends(abst_wrf) :: type_wrf_bc
    contains
        procedure, public, pass(self) :: calc => calculate_wrf_bc
        procedure, public, pass(self) :: deriv => calculate_wrf_bc_derivative
    end type type_wrf_bc

    !> van Genuchten model implementation.
    type, extends(abst_wrf) :: type_wrf_vg
    contains
        procedure, public, pass(self) :: calc => calculate_wrf_vg
        procedure, public, pass(self) :: deriv => calculate_wrf_vg_derivative
    end type type_wrf_vg

    !> Kosugi log-normal model implementation.
    type, extends(abst_wrf) :: type_wrf_ko
    contains
        procedure, public, pass(self) :: calc => calculate_wrf_ko
        procedure, public, pass(self) :: deriv => calculate_wrf_ko_derivative
    end type type_wrf_ko

    !> Modified van Genuchten model (Vogel et al., 2001) implementation.
    type, extends(abst_wrf) :: type_wrf_mvg
    contains
        procedure, public, pass(self) :: calc => calculate_wrf_mvg
        procedure, public, pass(self) :: deriv => calculate_wrf_mvg_derivative
    end type type_wrf_mvg

    !> Durner dual-porosity model implementation.
    type, extends(abst_wrf) :: type_wrf_durner
    contains
        procedure, public, pass(self) :: calc => calculate_wrf_durner
        procedure, public, pass(self) :: deriv => calculate_wrf_durner_derivative
    end type type_wrf_durner

    !> Dual van Genuchten with Common Head model (Seki, 2023) implementation.
    type, extends(abst_wrf) :: type_wrf_dvgch
    contains
        procedure, public, pass(self) :: calc => calculate_wrf_dvgch
        procedure, public, pass(self) :: deriv => calculate_wrf_dvgch_derivative
    end type type_wrf_dvgch

    interface
        !> Calculate water content using the Brooks-Corey model.
        !>
        !> \[
        !> \theta_\mathrm{w}(h) = \theta_\mathrm{r} + (\theta_\mathrm{s} - \theta_\mathrm{r}) (\frac{\alpha}{h})^{-n}
        !> \]
        !>
        !> \(\theta_\mathrm{w}\) : water content [-] <br>
        !> \(\theta_\mathrm{r}\) : residual water content [-]
        !> \(\theta_\mathrm{s}\) : saturated water content [-]
        !> \(\alpha\) : scaling parameter [1/L]
        !> \(h\) : pressure head [L]
        !> \(n\) : pore-size distribution index [-]
        !>
        !> @note
        !> - Model assumes saturation for \(h \geq -1/\alpha\)
        !> - Physically valid for \(\alpha > 0\) and \(n > 1\)
        !> @endnote
        pure module subroutine calculate_wrf_bc(self, h, Qw)
            implicit none (type, external)
            class(type_wrf_bc), intent(in) :: self
            real(real64), intent(in) :: h
            real(real64), intent(inout) :: Qw
        end subroutine calculate_wrf_bc

        !> Calculate Water capacity for the Brooks-Corey model.
        !>
        !> \[
        !> \frac{\mathrm{d}\theta_\mathrm{w}}{\mathrm{d}h} = (\theta_\mathrm{s} - \theta_\mathrm{r})
        !> n \frac{\alpha}{h}^{n+1} \frac{1}{\alpha}
        !> \]
        !>
        !> @note
        !> - Use same valid ranges as water content function
        !> - Physically valid for \(\alpha > 0\) and \(n > 1\)
        !> @endnote
        pure module subroutine calculate_wrf_bc_derivative(self, h, dQw_dh)
            implicit none (type, external)
            class(type_wrf_bc), intent(in) :: self
            real(real64), intent(in) :: h
            real(real64), intent(inout) :: dQw_dh
        end subroutine calculate_wrf_bc_derivative

        !> Calculate water content using the van Genuchten model.
        !>
        !> \[
        !> \theta_\mathrm{w}(h) = \theta_\mathrm{r} + \frac{\theta_\mathrm{s} - \theta_\mathrm{r}}{[1 + (\alpha |h|)^n]^m}
        !> \]
        !>
        !> \(\theta_\mathrm{w}\) : water content [-]
        !> \(\theta_\mathrm{r}\) : residual water content [-]
        !> \(\theta_\mathrm{s}\) : saturated water content [-]
        !> \(\alpha\) : scaling parameter [1/L]
        !> \(h\) : pressure head [L]
        !> \(n\) : pore-size distribution index [-]
        !> \(m\) : asymmetry parameter [-]
        !>
        !> @note
        !> - Common assumption: \(m = 1 - 1/n\) for \(n > 1\)
        !> - Physically valid for \(\alpha>0\) and \(n>1\)
        !> @endnote
        pure module subroutine calculate_wrf_vg(self, h, Qw)
            implicit none (type, external)
            class(type_wrf_vg), intent(in) :: self
            real(real64), intent(in) :: h
            real(real64), intent(inout) :: Qw
        end subroutine calculate_wrf_vg

        !> Calculate derivative for van Genuchten model.
        !>
        !> \[
        !> \frac{\mathrm{d}\theta_\mathrm{w}}{\mathrm{d}h} = -\frac{(\theta_\mathrm{s} - \theta_\mathrm{r})
        !> \alpha n m (\alpha |h|)^{n-1}}{[1 + (\alpha |h|)^n]^{m+1}}
        !> \]
        !>
        !> @note
        !> - Use same valid ranges as water content function
        !> - Physically valid for \(\alpha>0\), \(n>1\)
        !> @endnote
        pure module subroutine calculate_wrf_vg_derivative(self, h, dQw_dh)
            implicit none (type, external)
            class(type_wrf_vg), intent(in) :: self
            real(real64), intent(in) :: h
            real(real64), intent(inout) :: dQw_dh
        end subroutine calculate_wrf_vg_derivative

        !> Calculate water content using the Kosugi log-normal model.
        !>
        !> \[
        !> \theta_\mathrm{w}(h) = \theta_\mathrm{r} + (\theta_\mathrm{s} - \theta_\mathrm{r})
        !> \Phi \left( \frac{\ln(-h/\alpha)}{\sigma} \right)
        !> \]
        !>
        !> \(\Phi\) : standard normal cumulative distribution function
        !> \(\theta_\mathrm{r}\) : residual water content [-]
        !> \(\theta_\mathrm{s}\) : saturated water content [-]
        !> \(\alpha\) : scaling parameter [L]
        !> \(h\) : pressure head [L]
        !> \(\sigma\) : log-pore radius standard deviation [-]
        !>
        !> @note
        !> - Requires \(h < 0\) for logarithmic operation
        !> - Physically valid for \(\sigma>0\)
        !> @endnote
        pure module subroutine calculate_wrf_ko(self, h, Qw)
            implicit none (type, external)
            class(type_wrf_ko), intent(in) :: self
            real(real64), intent(in) :: h
            real(real64), intent(inout) :: Qw
        end subroutine calculate_wrf_ko

        !> Calculate derivative for Kosugi model.
        !>
        !> \[
        !> \frac{\mathrm{d}\theta_\mathrm{w}}{\mathrm{d}h} = -\frac{(\theta_\mathrm{s} - \theta_\mathrm{r})}{h \sigma \sqrt{2\pi}}
        !> \exp \left[ -\frac{1}{2} \left( \frac{\ln(-h/\alpha)}{\sigma} \right)^2 \right]
        !> \]
        !>
        !> @note
        !> - Requires \(h < 0\)
        !> - Physically valid for \(\sigma>0\)
        !> @endnote
        pure module subroutine calculate_wrf_ko_derivative(self, h, dQw_dh)
            implicit none (type, external)
            class(type_wrf_ko), intent(in) :: self
            real(real64), intent(in) :: h
            real(real64), intent(inout) :: dQw_dh
        end subroutine calculate_wrf_ko_derivative

        !> Calculate water content using the Modified van Genuchten model (Vogel et al., 2001)
        !>
        !> \[
        !> \theta_\mathrm{w}(h) = \theta_\mathrm{r} + (\theta_\mathrm{s} - \theta_\mathrm{r}) [1 + (\alpha |h|)^n]^{-m}
        !> \]
        !>
        !> @note
        !> - Uses \(h_\mathrm{crit}\) to prevent air-entry problems near saturation
        !> - Physically valid for \(\alpha>0\), \(n>0\)
        !> @endnote
        pure module subroutine calculate_wrf_mvg(self, h, Qw)
            implicit none (type, external)
            class(type_wrf_mvg), intent(in) :: self
            real(real64), intent(in) :: h
            real(real64), intent(inout) :: Qw
        end subroutine calculate_wrf_mvg

        !> Derivative for Modified van Genuchten model
        !>
        !> \[
        !> \frac{\mathrm{d}\theta_\mathrm{w}}{\mathrm{d}h} = -\frac{(\theta_\mathrm{s} - \theta_\mathrm{r})
        !> \alpha n m (\alpha |h|)^{n-1}}{[1 + (\alpha |h|)^n]^{m+1}}
        !> \]
        !>
        !> @note
        !> - Use same valid ranges as water content function
        !> @endnote
        pure module subroutine calculate_wrf_mvg_derivative(self, h, dQw_dh)
            implicit none (type, external)
            class(type_wrf_mvg), intent(in) :: self
            real(real64), intent(in) :: h
            real(real64), intent(inout) :: dQw_dh
        end subroutine calculate_wrf_mvg_derivative

        !> Calculate water content using the Durner dual-porosity model
        !>
        !> \[
        !> \theta_\mathrm{w}(h) = \theta_\mathrm{r} + (\theta_\mathrm{s} - \theta_\mathrm{r})
        !> \sum_{i=1}^{2} w_i [1 + (\alpha_i |h|)^{n_i}]^{-m_i}
        !> \]
        !>
        !> @note
        !> - Requires \(w_1 + w_2 = 1\)
        !> @endnote
        pure module subroutine calculate_wrf_durner(self, h, Qw)
            implicit none (type, external)
            class(type_wrf_durner), intent(in) :: self
            real(real64), intent(in) :: h
            real(real64), intent(inout) :: Qw
        end subroutine calculate_wrf_durner

        !> Derivative for Durner dual-porosity model
        !>
        !> \[
        !> \frac{\mathrm{d}\theta_\mathrm{w}}{\mathrm{d}h} = -(\theta_\mathrm{s} - \theta_\mathrm{r})
        !> \sum_{i=1}^{2} w_i n_i \alpha_i (\alpha_i |h|)^{n_i-1} [1 + (\alpha_i |h|)^{n_i}]^{-m_i-1}
        !> \]
        !>
        !> @note
        !> - Use same valid ranges as water content function
        !> @endnote
        pure module subroutine calculate_wrf_durner_derivative(self, h, dQw_dh)
            implicit none (type, external)
            class(type_wrf_durner), intent(in) :: self
            real(real64), intent(in) :: h
            real(real64), intent(inout) :: dQw_dh
        end subroutine calculate_wrf_durner_derivative

        !> Calculate water content using the Dual van Genuchten with Common Head model (Seki, 2023)
        !>
        !> \[
        !> \theta_\mathrm{w}(h) = \theta_\mathrm{r} + (\theta_\mathrm{s} - \theta_\mathrm{r})
        !> \sum_{i=1}^{2} w_i [1 + (\alpha |h|)^{n_i}]^{-m_i}
        !> \]
        !>
        !> @note
        !> - Assumes a common scaling parameter \(\alpha\) (common head)
        !> @endnote
        pure module subroutine calculate_wrf_dvgch(self, h, Qw)
            implicit none (type, external)
            class(type_wrf_dvgch), intent(in) :: self
            real(real64), intent(in) :: h
            real(real64), intent(inout) :: Qw
        end subroutine calculate_wrf_dvgch

        !> Derivative for Dual van Genuchten with Common Head model
        !>
        !> \[
        !> \frac{\mathrm{d}\theta_\mathrm{w}}{\mathrm{d}h} = -(\theta_\mathrm{s} - \theta_\mathrm{r})
        !> \alpha \sum_{i=1}^{2} w_i n_i (\alpha |h|)^{n_i-1} [1 + (\alpha |h|)^{n_i}]^{-m_i-1}
        !> \]
        !>
        !> @note
        !> - Use same valid ranges as water content function
        !> @endnote
        pure module subroutine calculate_wrf_dvgch_derivative(self, h, dQw_dh)
            implicit none (type, external)
            class(type_wrf_dvgch), intent(in) :: self
            real(real64), intent(in) :: h
            real(real64), intent(inout) :: dQw_dh
        end subroutine calculate_wrf_dvgch_derivative
    end interface

contains

    !> `calc` of the model this holder holds.
    pure subroutine calc_holder_wrfs(self, h, Qw)
        implicit none (type, external)
        class(holder_wrfs), intent(in) :: self
        real(real64), intent(in) :: h
        real(real64), intent(inout) :: Qw

        call self%p%calc(h, Qw)
    end subroutine calc_holder_wrfs

    !> `deriv` of the model this holder holds.
    pure subroutine deriv_holder_wrfs(self, h, dQw_dh)
        implicit none (type, external)
        class(holder_wrfs), intent(in) :: self
        real(real64), intent(in) :: h
        real(real64), intent(inout) :: dQw_dh

        call self%p%deriv(h, dQw_dh)
    end subroutine deriv_holder_wrfs

    !> `calc_lscheme_capacity` of the model this holder holds.
    subroutine calc_lscheme_capacity_holder_wrfs(self, capacity)
        implicit none (type, external)
        class(holder_wrfs), intent(in) :: self
        real(real64), intent(inout) :: capacity

        call self%p%calc_lscheme_capacity(capacity)
    end subroutine calc_lscheme_capacity_holder_wrfs

    !> `is_initialized` of the model this holder holds.
    pure function is_initialized_holder_wrfs(self) result(initialized)
        implicit none (type, external)
        class(holder_wrfs), intent(in) :: self
        logical :: initialized

        initialized = self%p%is_initialized()
    end function is_initialized_holder_wrfs

    !> Whether the holder holds a model.
    pure logical function is_set_holder_wrfs(self)
        implicit none (type, external)
        class(holder_wrfs), intent(in) :: self

        is_set_holder_wrfs = allocated(self%p)
    end function is_set_holder_wrfs

end module models_wrf
