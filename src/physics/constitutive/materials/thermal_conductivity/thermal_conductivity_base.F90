submodule(materials_thermal_conductivity) thermal_conductivity_base
    implicit none (type, external)
contains
    module subroutine initialize_abst_thc(self, material_id, constitutive_info, water, ice)
        implicit none (type, external)
        class(abst_thc), intent(inout) :: self
        integer(int32), intent(in) :: material_id
        type(type_config_constitutive), intent(in) :: constitutive_info
        type(type_iapws97), intent(in), target :: water
        type(type_iapws06), intent(in), target :: ice

        call self%initialize_material(material_id, constitutive_info, water, ice)
        if (allocated(self%dispersivity)) deallocate (self%dispersivity)
        call constitutive_info%get_values(dispersivity=self%dispersivity, params=self%params)
        self%use_dispersivity = allocated(self%dispersivity)
    end subroutine initialize_abst_thc

    module subroutine initialize_holder_thcs(self, material_id, constitutive_info, water, ice)
        implicit none (type, external)
        class(holder_thcs), intent(inout) :: self
        integer(int32), intent(in) :: material_id
        type(type_config_constitutive), intent(in) :: constitutive_info
        type(type_iapws97), intent(in), target :: water
        type(type_iapws06), intent(in), target :: ice
        integer(int32) :: num_phases

        call constitutive_info%get_base_values(num_phases=num_phases)

        select case (num_phases)
        case (1)
            allocate (type_thc_1phase :: self%p)
            call self%p%initialize(material_id, constitutive_info, water, ice)
        case (2)
            allocate (type_thc_2phase :: self%p)
            call self%p%initialize(material_id, constitutive_info, water, ice)
        case (3)
            allocate (type_thc_3phase :: self%p)
            call self%p%initialize(material_id, constitutive_info, water, ice)
        case (4)
            allocate (type_thc_4phase :: self%p)
            call self%p%initialize(material_id, constitutive_info, water, ice)
        end select

    end subroutine initialize_holder_thcs

    pure module subroutine calc_lambda_dispersivity_abst_thc(self, lambda_0, htc_water, q_x, q_y, q_z, lambda)
        implicit none (type, external)
        class(abst_thc), intent(in) :: self
        real(real64), intent(in) :: lambda_0
        real(real64), intent(in) :: htc_water
        real(real64), intent(in) :: q_x
        real(real64), intent(in) :: q_y
        real(real64), intent(in) :: q_z
        type(type_state_thc), intent(inout) :: lambda

        real(real64) :: lambda_L, lambda_T
        real(real64) :: q_norm, inv_q_norm
        real(real64) :: alpha_L, alpha_T

        call lambda%reset()

        if (self%use_dispersivity) then

            lambda_L = self%dispersivity(1)
            lambda_T = self%dispersivity(2)

            q_norm = sqrt(q_x**2 + q_y**2 + q_z**2)

            if (q_norm <= tiny(1.0_real64)) then
                call lambda%set_tensor(lambda_0, lambda_0, lambda_0, 0.0_real64, 0.0_real64, 0.0_real64)
                return
            end if

            inv_q_norm = 1.0_real64 / q_norm

            alpha_L = lambda_L * htc_water
            alpha_T = lambda_T * htc_water

            call lambda%set_tensor(lambda_0 + (alpha_L * q_x**2 + alpha_T * (q_y**2 + q_z**2)) * inv_q_norm, &
                                   lambda_0 + (alpha_L * q_y**2 + alpha_T * (q_z**2 + q_x**2)) * inv_q_norm, &
                                   lambda_0 + (alpha_L * q_z**2 + alpha_T * (q_x**2 + q_y**2)) * inv_q_norm, &
                                   (alpha_L - alpha_T) * q_x * q_y * inv_q_norm, &
                                   (alpha_L - alpha_T) * q_y * q_z * inv_q_norm, &
                                   (alpha_L - alpha_T) * q_z * q_x * inv_q_norm)

        else
            call lambda%set_tensor(lambda_0, lambda_0, lambda_0, 0.0_real64, 0.0_real64, 0.0_real64)
        end if

    end subroutine calc_lambda_dispersivity_abst_thc

end submodule thermal_conductivity_base
