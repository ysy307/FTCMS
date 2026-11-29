submodule(io_input) translator_basic
    use :: core_constants_ids, only: CONSTITUTIVE_PROPERTIES_DENSITY, CONSTITUTIVE_PROPERTIES_SPECIFIC_HEAT, &
            CONSTITUTIVE_PROPERTIES_THERMAL_CONDUCTIVITY, CONSTITUTIVE_PROPERTIES_VOLUMETRIC_HEAT_CAPACITY, &
            GCC_TYPES_NON_SEGREGATION, GCC_TYPES_SEGREGATION, PHYSICS_UNITS_CM, PHYSICS_UNITS_M, PHYSICS_UNITS_PA, &
            SWCC_MODELS_BC, SWCC_MODELS_DURNER, SWCC_MODELS_DVGCH, SWCC_MODELS_KO, SWCC_MODELS_MVG, SWCC_MODELS_VG
    implicit none (type, external)
contains

    module subroutine execute_basic_properties(self, input, material_id, target_property, config)
        implicit none (type, external)
        class(type_input_translator), intent(in) :: self
        class(type_input), intent(in) :: input
        integer(int32), intent(in) :: material_id
        integer(int32), intent(in) :: target_property
        type(type_config_constitutive), intent(inout) :: config

        if (material_id < 1 .or. material_id > input%basic%num_materials) then
            error stop "Input Error: material_id is out of range."
        end if

        associate (material => input%basic%materials(material_id))
            select case (target_property)
            case (CONSTITUTIVE_PROPERTIES_DENSITY)
                call config%set_base_values(material_id=material_id)
                call config%set_base_values(num_phases=material%phase)
                if (allocated(material%density%value)) then
                    call config%set_values(solid=material%density%value(1))
                    if (material%phase >= 2 .and. size(material%density%value) >= 2) then
                        call config%set_values(water=material%density%value(2))
                    end if
                    if (material%phase >= 3 .and. size(material%density%value) >= 3) then
                        call config%set_values(ice=material%density%value(3))
                    end if
                    if (material%phase >= 4 .and. size(material%density%value) >= 4) then
                        call config%set_values(vapor=material%density%value(4))
                    end if
                end if
            case (CONSTITUTIVE_PROPERTIES_SPECIFIC_HEAT)
                call config%set_base_values(material_id=material_id)
                call config%set_base_values(num_phases=material%phase)
                if (allocated(material%specific_heat%value)) then
                    call config%set_values(solid=material%specific_heat%value(1))
                    if (material%phase >= 2 .and. size(material%specific_heat%value) >= 2) then
                        call config%set_values(water=material%specific_heat%value(2))
                    end if
                    if (material%phase >= 3 .and. size(material%specific_heat%value) >= 3) then
                        call config%set_values(ice=material%specific_heat%value(3))
                    end if
                    if (material%phase >= 4 .and. size(material%specific_heat%value) >= 4) then
                        call config%set_values(vapor=material%specific_heat%value(4))
                    end if
                end if
            case (CONSTITUTIVE_PROPERTIES_VOLUMETRIC_HEAT_CAPACITY)
                call config%set_base_values(material_id=material_id)
                call config%set_base_values(num_phases=material%phase)
                if (allocated(material%volumetric_heat_capacity%value)) then
                    call config%set_values(solid=material%volumetric_heat_capacity%value(1))
                    if (material%phase >= 2 .and. size(material%volumetric_heat_capacity%value) >= 2) then
                        call config%set_values(water=material%volumetric_heat_capacity%value(2))
                    end if
                    if (material%phase >= 3 .and. size(material%volumetric_heat_capacity%value) >= 3) then
                        call config%set_values(ice=material%volumetric_heat_capacity%value(3))
                    end if
                    if (material%phase >= 4 .and. size(material%volumetric_heat_capacity%value) >= 4) then
                        call config%set_values(vapor=material%volumetric_heat_capacity%value(4))
                        if (allocated(material%volumetric_heat_capacity%params)) then
                            call config%set_values(params=material%volumetric_heat_capacity%params)
                        end if
                    end if
                end if
            case (CONSTITUTIVE_PROPERTIES_THERMAL_CONDUCTIVITY)
                call config%set_base_values(material_id=material_id)
                call config%set_base_values(num_phases=material%phase)
                if (allocated(material%thermal_conductivity%value)) then
                    call config%set_values(solid=material%thermal_conductivity%value(1))
                    if (material%phase >= 2 .and. size(material%thermal_conductivity%value) >= 2) then
                        call config%set_values(water=material%thermal_conductivity%value(2))
                    end if
                    if (material%phase >= 3 .and. size(material%thermal_conductivity%value) >= 3) then
                        call config%set_values(ice=material%thermal_conductivity%value(3))
                    end if
                    if (material%phase >= 4 .and. size(material%thermal_conductivity%value) >= 4) then
                        call config%set_values(vapor=material%thermal_conductivity%value(4))
                        if (allocated(material%thermal_conductivity%params)) then
                            call config%set_values(params=material%thermal_conductivity%params)
                        end if
                    end if
                end if

                if (material%thermal_conductivity%is_dispersed .and. &
                    allocated(material%thermal_conductivity%dispersivity)) then
                    call config%set_values(dispersivity=material%thermal_conductivity%dispersivity)
                end if
            case default
                error stop "execute_basic_properties: unsupported target property for type_config_constitutive."
            end select
        end associate

    end subroutine execute_basic_properties

    module subroutine execute_basic_swcc(self, input, material_id, config)
        implicit none (type, external)
        class(type_input_translator), intent(in) :: self
        class(type_input), intent(in) :: input
        integer(int32), intent(in) :: material_id
        class(type_config_wrf), intent(inout) :: config

        if (material_id < 1 .or. material_id > input%basic%num_materials) then
            error stop "Input Error: material_id is out of range."
        end if

        select type (config)
        type is (type_config_hcf)

            call setup_wrf_basic(input, material_id, config)

            associate (hcf => input%basic%materials(material_id)%hydraulic_conductivity_model, &
                       swcc => input%basic%materials(material_id)%water_characteristic_curve)

                call config%set_hcf_values(model=HCF_MODES%to_id(HCF_MODES%to_name(hcf%model_number)))
                call config%set_hcf_values(water_viscosity_model= &
                    HCF_VISCOSITY_TYPES%to_id(HCF_VISCOSITY_TYPES%to_name(hcf%water_viscosity_model)))

                call config%set_hcf_values(k_sat=hcf%saturated_conductivity)
                call config%set_hcf_values(l=swcc%l)
                call config%set_hcf_values(omega=hcf%impedance_factor)
                call config%set_hcf_values(gain_factor=hcf%gain_factor)

            end associate
        type is (type_config_wrf)

            call setup_wrf_basic(input, material_id, config)

        class default
            error stop "execute_basic_swcc: unsupported config type."

        end select

    end subroutine execute_basic_swcc

    subroutine setup_wrf_basic(input, material_id, config)
        implicit none (type, external)
        class(type_input), intent(in) :: input
        integer(int32), intent(in) :: material_id
        class(type_config_wrf), intent(inout) :: config

        integer(int32) :: L_unit
        ! WRF models operate on pressure head in METERS (fusion converts pore
        ! pressure p [Pa] to head via p/(rho_w g) before every WRF call). The
        ! input WRF parameters are therefore length-based and must be converted
        ! from the declared input length unit to meters: inverse-length params
        ! (van Genuchten alpha) are divided, length params (air-entry head) are
        ! multiplied. scale_length is meters per input unit.
        real(real64) :: scale_length
        integer(int32) :: swcc_model
        real(real64) :: alpha1, n1, m1, h_crit, alpha2, n2, m2, w1, w2

        associate (material => input%basic%materials(material_id)%water_characteristic_curve)

            call config%reset()

            swcc_model = SWCC_MODELS%to_id(SWCC_MODELS%to_name(material%model_number))
            L_unit = PHYSICS_UNITS%to_id(PHYSICS_UNITS%to_name(material%unit))

            select case (L_unit)
            case (PHYSICS_UNITS_M)
                scale_length = 1.0_real64
            case (PHYSICS_UNITS_CM)
                scale_length = 1.0e-2_real64
            case (PHYSICS_UNITS_PA)
                scale_length = 1.0_real64 / (reference_water_density * gravity_acceleration)
            case default
                error stop "Input Error: unsupported SWCC parameter unit."
            end select

            ! Only the parameters a model uses are read; the others stay zero.
            alpha1 = material%alpha1
            n1 = 0.0_real64
            m1 = 0.0_real64
            h_crit = 0.0_real64
            alpha2 = 0.0_real64
            n2 = 0.0_real64
            m2 = 0.0_real64
            w1 = 0.0_real64
            w2 = 0.0_real64
            select case (swcc_model)
            case (SWCC_MODELS_VG)
                n1 = material%n1
                m1 = material%m1
            case (SWCC_MODELS_MVG)
                n1 = material%n1
                m1 = material%m1
                h_crit = material%h_crit
            case (SWCC_MODELS_DURNER)
                n1 = material%n1
                m1 = material%m1
                alpha2 = material%alpha2
                n2 = material%n2
                m2 = material%m2
                w1 = material%w1
                w2 = material%w2
            case (SWCC_MODELS_DVGCH)
                n1 = material%n1
                m1 = material%m1
                n2 = material%n2
                m2 = material%m2
                w1 = material%w1
                w2 = material%w2
            end select

            ! A head scales with the length unit; an inverse head with its inverse.
            select case (swcc_model)
            case (SWCC_MODELS_BC, SWCC_MODELS_KO)
                alpha1 = alpha1 * scale_length
                h_crit = h_crit * scale_length
                alpha2 = alpha2 * scale_length
            case (SWCC_MODELS_VG, SWCC_MODELS_DVGCH)
                alpha1 = alpha1 / scale_length
            case (SWCC_MODELS_MVG)
                alpha1 = alpha1 / scale_length
                h_crit = h_crit * scale_length
            case (SWCC_MODELS_DURNER)
                alpha1 = alpha1 / scale_length
                alpha2 = alpha2 / scale_length
            end select

            call config%set_base_values(material_id=material_id)
            call config%set_values(swcc_model=swcc_model, theta_s=material%theta_s, theta_r=material%theta_r, &
                                   alpha1=alpha1, n1=n1, m1=m1, h_crit=h_crit, alpha2=alpha2, n2=n2, m2=m2, &
                                   w1=w1, w2=w2)

        end associate

    end subroutine setup_wrf_basic

    module subroutine execute_basic_gcc(self, input, material_id, config)
        implicit none (type, external)
        class(type_input_translator), intent(in) :: self
        class(type_input), intent(in) :: input
        integer(int32), intent(in) :: material_id
        type(type_config_gcc), intent(inout) :: config

        if (material_id < 1 .or. material_id > input%basic%num_materials) then
            error stop "Input Error: material_id is out of range."
        end if

        !==================================================
        ! GCC model processing
        !==================================================

        associate (material => input%basic%materials(material_id)%phase_change%equilibrium_model, &
                   phase => input%basic%materials(material_id)%phase_change)

            call config%reset()

            call config%set_base_values(material_id=material_id)
            if (material%segregation .or. phase%segregation_potential > 0.0_real64) then
                call config%set_values(gcc_model=GCC_TYPES_SEGREGATION)
            else
                call config%set_values(gcc_model=GCC_TYPES_NON_SEGREGATION)
            end if
            call config%set_values(segregation_potential=phase%segregation_potential, T_fringe_low=phase%T_fringe_low, &
                                   T_fringe_high=phase%T_fringe_high)

        end associate

    end subroutine execute_basic_gcc

end submodule translator_basic
