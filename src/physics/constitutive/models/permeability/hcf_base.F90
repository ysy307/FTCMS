submodule(models_hcf) hcf_base
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use :: core_constants_ids, only: HCF_MODES_BASE, HCF_MODES_BASE_IMPEDANCE, HCF_MODES_BASE_IMPEDANCE_VISCOSITY, &
            HCF_MODES_BASE_VISCOSITY, HCF_MODES_IMPEDANCE, HCF_MODES_IMPEDANCE_VISCOSITY, HCF_MODES_VISCOSITY, &
            HCF_VISCOSITY_TYPES_EXPONENTIAL, HCF_VISCOSITY_TYPES_SUPERCOOLED, SWCC_MODELS_BC, SWCC_MODELS_DURNER, &
            SWCC_MODELS_DVGCH, SWCC_MODELS_KO, SWCC_MODELS_MVG, SWCC_MODELS_VG, tangent_pressure, tangent_temperature
    implicit none (type, external)
    real(real64), parameter :: gamma_0 = 71.88875_real64 ! g/s^2
contains

    !> Suction head [m] controlling the retention-based relative permeability.
    !>
    !> Relative permeability is evaluated at the same generalized suction that
    !> sets the unfrozen liquid content, so the mobile-water saturation it sees
    !> is the saturation actually present. Ice impedance is applied separately
    !> as a multiplicative factor by the configured HCF model. Falls back to the
    !> pore-water head when psi_eff is not set on the state (isothermal callers
    !> that never populate effective_suction).
    pure module subroutine calc_head_hcf(self, state, head, tangent)
        implicit none (type, external)
        class(abst_hcf), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: head
        real(real64), intent(inout), optional :: tangent(2)

        real(real64) :: psi_eff, pressure
        logical :: is_set

        psi_eff = 0.0_real64
        is_set = .false.
        is_set = state%has_effective_suction()
        if (is_set) then
            call state%get(effective_suction=psi_eff)
            head = -psi_eff / (rho_std * g)
            if (present(tangent)) then
                ! The split that set psi_eff published its tangents with it.
                call state%get(dSeff_dP=tangent(tangent_pressure), dSeff_dT=tangent(tangent_temperature))
                tangent(:) = -tangent(:) / (rho_std * g)
            end if
        else
            call state%get(pressure=pressure)
            head = pressure / (rho_std * g)
            if (present(tangent)) then
                tangent(tangent_pressure) = 1.0_real64 / (rho_std * g)
                tangent(tangent_temperature) = 0.0_real64
            end if
        end if
    end subroutine calc_head_hcf

    pure module subroutine apply_base_factor_hcf(self, state, kflh, log_tangent)
        implicit none (type, external)
        class(abst_hcf), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: kflh
        real(real64), intent(inout), optional :: log_tangent(2)

        real(real64) :: head, dhead(2), kr_base, dkr_dh

        if (present(log_tangent)) then
            call self%calc_head(state, head, dhead)
            call self%base%calc_kr(head, kr_base, dkr_dh)
            ! A vanishing k_r has no logarithm; the conductivity it gives is refused downstream.
            if (kr_base > 0.0_real64) log_tangent(:) = log_tangent(:) + (dkr_dh / kr_base) * dhead(:)
        else
            call self%calc_head(state, head)
            call self%base%calc_kr(head, kr_base)
        end if
        kflh = kflh * kr_base
    end subroutine apply_base_factor_hcf

    pure module subroutine apply_impedance_factor_hcf(self, state, kflh, log_tangent)
        implicit none (type, external)
        class(abst_hcf), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: kflh
        real(real64), intent(inout), optional :: log_tangent(2)

        real(real64) :: Q_ratio, dQ_ratio(2), kr_impedance, dkr_dQ

        if (present(log_tangent)) then
            call self%impedance%calc_ratio(state, Q_ratio, dQ_ratio)
            call self%impedance%calc_impedance(Q_ratio, kr_impedance, dkr_dQ)
            log_tangent(:) = log_tangent(:) + (dkr_dQ / kr_impedance) * dQ_ratio(:)
        else
            call self%impedance%calc_ratio(state, Q_ratio)
            call self%impedance%calc_impedance(Q_ratio, kr_impedance)
        end if
        kflh = kflh * kr_impedance
    end subroutine apply_impedance_factor_hcf

    pure module subroutine apply_viscosity_factor_hcf(self, state, kflh, log_tangent)
        implicit none (type, external)
        class(abst_hcf), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: kflh
        real(real64), intent(inout), optional :: log_tangent(2)

        real(real64) :: temperature, kr_viscosity, dkr_dT

        call state%get(temperature=temperature)
        if (present(log_tangent)) then
            call self%viscosity%calc_viscosity(temperature, kr_viscosity, dkr_dT)
            log_tangent(tangent_temperature) = log_tangent(tangent_temperature) + dkr_dT / kr_viscosity
        else
            call self%viscosity%calc_viscosity(temperature, kr_viscosity)
        end if
        kflh = kflh * kr_viscosity
    end subroutine apply_viscosity_factor_hcf

    module subroutine initialize_holder_hcfs(self, config, water, ice)
        implicit none (type, external)
        class(holder_hcfs), intent(inout) :: self
        type(type_config_hcf), intent(in) :: config
        type(type_iapws97), intent(in), target :: water
        type(type_iapws06), intent(in), target :: ice
        integer(int32) :: model

        call config%get_hcf_values(model=model)

        if (allocated(self%p)) then
            deallocate (self%p)
        end if

        if (model == HCF_MODES_BASE) then
            allocate (type_hcf_base :: self%p)
        else if (model == HCF_MODES_IMPEDANCE) then
            allocate (type_hcf_impedance :: self%p)
        else if (model == HCF_MODES_VISCOSITY) then
            allocate (type_hcf_viscosity :: self%p)
        else if (model == HCF_MODES_BASE_IMPEDANCE) then
            allocate (type_hcf_base_impedance :: self%p)
        else if (model == HCF_MODES_BASE_VISCOSITY) then
            allocate (type_hcf_base_viscosity :: self%p)
        else if (model == HCF_MODES_IMPEDANCE_VISCOSITY) then
            allocate (type_hcf_impedance_viscosity :: self%p)
        else if (model == HCF_MODES_BASE_IMPEDANCE_VISCOSITY) then
            allocate (type_hcf_base_impedance_viscosity :: self%p)
        else
            write (*, *) 'Error: Unknown HCF model ', model
            stop
        end if

        call self%p%initialize(config, water, ice)

    end subroutine initialize_holder_hcfs

    module subroutine create_hcf_parts(self, model, swcc_model, viscosity_model, base, impedance, viscosity)
        implicit none (type, external)
        class(type_hcf_parts), intent(in) :: self
        integer(int32), intent(in) :: model, swcc_model, viscosity_model
        class(abst_hcf_base), allocatable, intent(inout) :: base
        class(abst_hcf_impedance), allocatable, intent(inout) :: impedance
        class(abst_hcf_viscosity), allocatable, intent(inout) :: viscosity

        if (any(model == [HCF_MODES_BASE, HCF_MODES_BASE_IMPEDANCE, HCF_MODES_BASE_VISCOSITY, &
                          HCF_MODES_BASE_IMPEDANCE_VISCOSITY])) then
            select case (swcc_model)
            case (SWCC_MODELS_BC)
                allocate (type_hcf_base_bc :: base)
            case (SWCC_MODELS_VG)
                allocate (type_hcf_base_vg :: base)
            case (SWCC_MODELS_KO)
                allocate (type_hcf_base_ko :: base)
            case (SWCC_MODELS_MVG)
                allocate (type_hcf_base_mvg :: base)
            case (SWCC_MODELS_DURNER)
                allocate (type_hcf_base_durner :: base)
            case (SWCC_MODELS_DVGCH)
                allocate (type_hcf_base_dvgch :: base)
            case default
                write (*, *) 'Error: Unknown WRF model ', swcc_model
                stop
            end select
        end if

        if (any(model == [HCF_MODES_IMPEDANCE, HCF_MODES_BASE_IMPEDANCE, HCF_MODES_IMPEDANCE_VISCOSITY, &
                          HCF_MODES_BASE_IMPEDANCE_VISCOSITY])) then
            allocate (type_hcf_impedance_exp :: impedance)
        end if

        if (any(model == [HCF_MODES_VISCOSITY, HCF_MODES_BASE_VISCOSITY, HCF_MODES_IMPEDANCE_VISCOSITY, &
                          HCF_MODES_BASE_IMPEDANCE_VISCOSITY])) then
            select case (viscosity_model)
            case (HCF_VISCOSITY_TYPES_EXPONENTIAL)
                allocate (type_hcf_viscosity_exp :: viscosity)
            case (HCF_VISCOSITY_TYPES_SUPERCOOLED)
                allocate (type_hcf_viscosity_supercool :: viscosity)
            case default
                write (*, *) 'Error: Unknown water viscosity model ', viscosity_model
                stop
            end select
        end if
    end subroutine create_hcf_parts

    module subroutine initialize_abst_hcf(self, config, water, ice)
        implicit none (type, external)
        class(abst_hcf), intent(inout), target :: self
        type(type_config_hcf), intent(in) :: config
        type(type_iapws97), intent(in), target :: water
        type(type_iapws06), intent(in), target :: ice

        call config%get_values(swcc_model=self%parameters%swcc_model, theta_r=self%parameters%theta_r, &
                               theta_s=self%parameters%theta_s, alpha1=self%parameters%alpha1, n1=self%parameters%n1, &
                               m1=self%parameters%m1)
        call config%get_modified_values(h_crit=self%parameters%h_crit, alpha2=self%parameters%alpha2, n2=self%parameters%n2, &
                                        m2=self%parameters%m2, w1=self%parameters%w1, w2=self%parameters%w2)
        call config%get_hcf_values(model=self%parameters%model, water_viscosity_model=self%parameters%water_viscosity_model, &
                                   k_sat=self%parameters%k_sat, l=self%parameters%l, omega=self%parameters%omega, &
                                   gain_factor=self%parameters%gain_factor)

        call HCF_PARTS%create(self%parameters%model, self%parameters%swcc_model, self%parameters%water_viscosity_model, &
                              self%base, self%impedance, self%viscosity)
        if (allocated(self%base)) then
            self%base%parameters = self%parameters
            call self%base%initialize()
        end if
        if (allocated(self%impedance)) self%impedance%parameters = self%parameters
        if (allocated(self%viscosity)) then
            call self%viscosity%initialize()
            self%viscosity%parameters = self%parameters
        end if

        call self%set_iapws(water, ice)

        self%vapor%parameters = self%parameters
        call self%vapor%set_iapws(water, ice)

        call self%mark_initialized()
    end subroutine initialize_abst_hcf

    !> Default initialization for base permeability models without cached coefficients.
    module subroutine initialize_hcf_base(self)
        implicit none (type, external)
        class(abst_hcf_base), intent(inout) :: self
    end subroutine initialize_hcf_base

    pure module subroutine calc_kflh_base(self, state, kflh, log_tangent)
        implicit none (type, external)
        class(type_hcf_base), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: kflh
        real(real64), intent(inout), optional :: log_tangent(2)

        kflh = self%parameters%k_sat
        if (present(log_tangent)) log_tangent(:) = 0.0_real64
        call self%apply_base_factor(state, kflh, log_tangent)

    end subroutine calc_kflh_base

    pure module subroutine calc_kflh_impedance(self, state, kflh, log_tangent)
        implicit none (type, external)
        class(type_hcf_impedance), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: kflh
        real(real64), intent(inout), optional :: log_tangent(2)

        kflh = self%parameters%k_sat
        if (present(log_tangent)) log_tangent(:) = 0.0_real64
        call self%apply_impedance_factor(state, kflh, log_tangent)

    end subroutine calc_kflh_impedance

    pure module subroutine calc_kflh_viscosity(self, state, kflh, log_tangent)
        implicit none (type, external)
        class(type_hcf_viscosity), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: kflh
        real(real64), intent(inout), optional :: log_tangent(2)

        kflh = self%parameters%k_sat
        if (present(log_tangent)) log_tangent(:) = 0.0_real64
        call self%apply_viscosity_factor(state, kflh, log_tangent)

    end subroutine calc_kflh_viscosity

    pure module subroutine calc_kflh_base_impedance(self, state, kflh, log_tangent)
        implicit none (type, external)
        class(type_hcf_base_impedance), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: kflh
        real(real64), intent(inout), optional :: log_tangent(2)

        kflh = self%parameters%k_sat
        if (present(log_tangent)) log_tangent(:) = 0.0_real64
        call self%apply_base_factor(state, kflh, log_tangent)
        call self%apply_impedance_factor(state, kflh, log_tangent)

    end subroutine calc_kflh_base_impedance

    pure module subroutine calc_kflh_base_viscosity(self, state, kflh, log_tangent)
        implicit none (type, external)
        class(type_hcf_base_viscosity), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: kflh
        real(real64), intent(inout), optional :: log_tangent(2)

        kflh = self%parameters%k_sat
        if (present(log_tangent)) log_tangent(:) = 0.0_real64
        call self%apply_base_factor(state, kflh, log_tangent)
        call self%apply_viscosity_factor(state, kflh, log_tangent)

    end subroutine calc_kflh_base_viscosity

    pure module subroutine calc_kflh_impedance_viscosity(self, state, kflh, log_tangent)
        implicit none (type, external)
        class(type_hcf_impedance_viscosity), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: kflh
        real(real64), intent(inout), optional :: log_tangent(2)

        kflh = self%parameters%k_sat
        if (present(log_tangent)) log_tangent(:) = 0.0_real64
        call self%apply_impedance_factor(state, kflh, log_tangent)
        call self%apply_viscosity_factor(state, kflh, log_tangent)

    end subroutine calc_kflh_impedance_viscosity

    pure module subroutine calc_kflh_base_impedance_viscosity(self, state, kflh, log_tangent)
        implicit none (type, external)
        class(type_hcf_base_impedance_viscosity), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: kflh
        real(real64), intent(inout), optional :: log_tangent(2)

        kflh = self%parameters%k_sat
        if (present(log_tangent)) log_tangent(:) = 0.0_real64
        call self%apply_base_factor(state, kflh, log_tangent)
        call self%apply_impedance_factor(state, kflh, log_tangent)
        call self%apply_viscosity_factor(state, kflh, log_tangent)

    end subroutine calc_kflh_base_impedance_viscosity

    module subroutine calc_klt_hcf(self, state, klT)
        implicit none (type, external)
        class(abst_hcf), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: klT

        real(real64) :: K_lh, dgamma_dT
        real(real64) :: temperature
        real(real64) :: head

        call state%get(temperature=temperature)

        ! Actual pore-pressure head used by the retention scaling from which
        ! this thermo-osmotic term is derived.
        call self%calc_head(state, head)

        if (allocated(self%base)) then
            call self%calc_kflh(state, K_lh)
            dgamma_dT = -0.1425_real64 - 4.76e-4_real64 * temperature
            klT = K_lh * head * self%parameters%gain_factor * (dgamma_dT / gamma_0)
        else
            klT = 0.0_real64
        end if

    end subroutine calc_klt_hcf

    module subroutine calc_kvh_hcf(self, state, Kvh)
        implicit none (type, external)
        class(abst_hcf), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: Kvh

        call self%vapor%calc_kvh(state, Kvh)

    end subroutine calc_kvh_hcf

    module subroutine calc_kvt_hcf(self, state, KvT)
        implicit none (type, external)
        class(abst_hcf), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: KvT

        call self%vapor%calc_kvt(state, KvT)

    end subroutine calc_kvt_hcf
end submodule hcf_base
