module physics_constitutive_manager
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use :: iapws, only:type_iapws97, type_iapws06
    use :: module_core, only: type_config_constitutive, type_config_gcc, type_config_hcf, type_config_wrf, type_state, &
            type_state_thc
    use :: physics_constitutive_base, only:type_iapws_wrapper
    use :: constitutive_materials_manager, only:type_material_manager
    use :: constitutive_models_manager, only:type_models_manager
    use :: core_constants_ids, only: tangent_pressure, tangent_temperature
    implicit none (type, external)
    private
    public :: type_constitutive_manager

    !-------------------------------------------------------------------------------------------------------------------------------
    ! Main Derived Type with Generic Type-Bound Procedures
    !-------------------------------------------------------------------------------------------------------------------------------
    type :: type_constitutive_manager
        private
        type(type_iapws97) :: water
        type(type_iapws06) :: ice
        type(type_iapws_wrapper) :: iapws_wrapper
        type(type_material_manager), allocatable :: materials(:)
        type(type_models_manager), allocatable :: models(:)
        integer(int32), allocatable :: materials_id_map(:)
        integer(int32) :: num_materials
    contains
        procedure, public :: initialize => initialize_constitutive_manager
        procedure, private :: set_map => set_map_materials
        procedure, private :: initialize_materials
        procedure, private :: initialize_models

        procedure, public :: get_density_solid
        procedure, public :: calc_density_water
        procedure, public :: calc_density_ice
        procedure, public :: get_specific_heat_solid
        procedure, public :: calc_specific_heat_water
        procedure, public :: calc_specific_heat_ice
        procedure, public :: calc_specific_heat_vapor
        procedure, private :: calc_thermal_conductivity_nondispersivity
        procedure, private :: calc_thermal_conductivity_dispersivity
        generic, public :: calc_thermal_conductivity &
            => calc_thermal_conductivity_nondispersivity, calc_thermal_conductivity_dispersivity
        procedure, public :: calc_latent_heat_fusion
        procedure, public :: calc_latent_heat_vaporization
        procedure, public :: calc_saturation_pressure
        procedure, public :: hold_unfrozen_saturation

        procedure, public :: update_water_phases
        procedure, public :: project_ice_content
        procedure, public :: calc_conserved_target
        procedure, public :: solve_local_conserved_equilibrium
        procedure, public :: calc_kflh
        procedure, public :: calc_klt
        procedure, public :: calc_cryo_head_dt
        procedure, public :: calc_freezing_level_set
        procedure, public :: calc_kvh
        procedure, public :: calc_kvt
        procedure, public :: calc_lscheme_capacity

    end type type_constitutive_manager

contains

    !-------------------------------------------------------------------------------------------------------------------------------
    ! Initialization
    !-------------------------------------------------------------------------------------------------------------------------------
    subroutine initialize_constitutive_manager(self, unique_material_ids, configs_density, &
                                               configs_specific_heat, configs_heat_capacity, configs_thermal_conductivity, &
                                               configs_wrf, configs_hcf, configs_gcc)
        implicit none (type, external)
        class(type_constitutive_manager), intent(inout) :: self
        integer(int32), intent(in) :: unique_material_ids(:)
        type(type_config_constitutive), intent(in), optional :: configs_density(:)
        type(type_config_constitutive), intent(in), optional :: configs_specific_heat(:)
        type(type_config_constitutive), intent(in), optional :: configs_heat_capacity(:)
        type(type_config_constitutive), intent(in), optional :: configs_thermal_conductivity(:)
        type(type_config_wrf), intent(in), optional :: configs_wrf(:)
        type(type_config_hcf), intent(in), optional :: configs_hcf(:)
        type(type_config_gcc), intent(in), optional :: configs_gcc(:)

        integer(int32) :: stat

        call self%water%initialize()
        call self%ice%initialize()

        call self%set_map(unique_material_ids)
        call self%iapws_wrapper%initialize(self%water, self%ice)
        allocate (self%materials(self%num_materials), stat=stat)
        if (stat /= 0) then
            error stop "Error in properties_manager%initialize: Failed to allocate materials array."
        end if
        allocate (self%models(self%num_materials), stat=stat)
        if (stat /= 0) then
            error stop "Error in properties_manager%initialize: Failed to allocate models array."
        end if
        call self%initialize_materials(unique_material_ids, configs_density, configs_specific_heat, configs_heat_capacity, &
                                       configs_thermal_conductivity)
        call self%initialize_models(unique_material_ids, configs_wrf, configs_hcf, configs_gcc)
    end subroutine initialize_constitutive_manager

    !> The properties of every material, from the configurations given.
    subroutine initialize_materials(self, unique_material_ids, configs_density, configs_specific_heat, configs_heat_capacity, &
                                    configs_thermal_conductivity)
        implicit none (type, external)
        class(type_constitutive_manager), intent(inout) :: self
        integer(int32), intent(in) :: unique_material_ids(:)
        type(type_config_constitutive), intent(in), optional :: configs_density(:)
        type(type_config_constitutive), intent(in), optional :: configs_specific_heat(:)
        type(type_config_constitutive), intent(in), optional :: configs_heat_capacity(:)
        type(type_config_constitutive), intent(in), optional :: configs_thermal_conductivity(:)

        integer(int32) :: model_idx, current_material_id

        ! Density
        if (present(configs_density)) then
            do model_idx = 1, self%num_materials
                current_material_id = unique_material_ids(model_idx)
                call self%materials(model_idx)%initialize(material_id=current_material_id, &
                                                          config_den=configs_density(model_idx), &
                                                          water=self%water, ice=self%ice)
            end do
        end if

        ! Specific Heat
        if (present(configs_specific_heat)) then
            do model_idx = 1, self%num_materials
                current_material_id = unique_material_ids(model_idx)
                call self%materials(model_idx)%initialize(material_id=current_material_id, &
                                                          config_sph=configs_specific_heat(model_idx), &
                                                          water=self%water, ice=self%ice)
            end do
        end if

        ! Volumetric Heat Capacity
        if (present(configs_heat_capacity)) then
            do model_idx = 1, self%num_materials
                current_material_id = unique_material_ids(model_idx)
                call self%materials(model_idx)%initialize(material_id=current_material_id, &
                                                          config_vhc=configs_heat_capacity(model_idx), &
                                                          water=self%water, ice=self%ice)
            end do
        end if

        ! Thermal Conductivity
        if (present(configs_thermal_conductivity)) then
            do model_idx = 1, self%num_materials
                current_material_id = unique_material_ids(model_idx)
                call self%materials(model_idx)%initialize(material_id=current_material_id, &
                                                          config_thc=configs_thermal_conductivity(model_idx), &
                                                          water=self%water, ice=self%ice)
            end do
        end if
    end subroutine initialize_materials

    !> The retention, conductivity and freezing models of every material, from the configurations given.
    subroutine initialize_models(self, unique_material_ids, configs_wrf, configs_hcf, configs_gcc)
        implicit none (type, external)
        class(type_constitutive_manager), intent(inout) :: self
        integer(int32), intent(in) :: unique_material_ids(:)
        type(type_config_wrf), intent(in), optional :: configs_wrf(:)
        type(type_config_hcf), intent(in), optional :: configs_hcf(:)
        type(type_config_gcc), intent(in), optional :: configs_gcc(:)

        integer(int32) :: model_idx, current_material_id

        ! WRF Model
        if (present(configs_wrf)) then
            do model_idx = 1, self%num_materials
                current_material_id = unique_material_ids(model_idx)
                call self%models(model_idx)%initialize(material_id=current_material_id, &
                                                       config_wrf=configs_wrf(model_idx), &
                                                       water=self%water, ice=self%ice)
            end do
        end if

        ! HCF Model
        if (present(configs_hcf)) then
            do model_idx = 1, self%num_materials
                current_material_id = unique_material_ids(model_idx)
                call self%models(model_idx)%initialize(material_id=current_material_id, &
                                                       config_hcf=configs_hcf(model_idx), &
                                                       water=self%water, ice=self%ice)
            end do
        end if

        ! GCC Model
        if (present(configs_gcc)) then
            do model_idx = 1, self%num_materials
                current_material_id = unique_material_ids(model_idx)
                call self%models(model_idx)%initialize(material_id=current_material_id, &
                                                       config_gcc=configs_gcc(model_idx), &
                                                       water=self%water, ice=self%ice)
            end do
        end if
    end subroutine initialize_models

    subroutine set_map_materials(self, unique_material_ids)
        implicit none (type, external)
        class(type_constitutive_manager), intent(inout) :: self
        integer(int32), intent(in) :: unique_material_ids(:)

        integer(int32) :: max_region_id
        integer(int32) :: model_idx

        self%num_materials = size(unique_material_ids)
        max_region_id = maxval(unique_material_ids)

        allocate (self%materials_id_map(max_region_id), source=0)

        do model_idx = 1, self%num_materials
            self%materials_id_map(unique_material_ids(model_idx)) = model_idx
        end do

    end subroutine set_map_materials

    pure subroutine get_density_solid(self, material_id, density_solid)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        integer(int32), intent(in) :: material_id
        real(real64), intent(inout) :: density_solid

        call self%materials(self%materials_id_map(material_id))%get_density_solid(density_solid)

    end subroutine get_density_solid

    pure subroutine calc_density_water(self, state, density_water, tangent)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: density_water
        !> \((\partial\rho_w/\partial p_w,\partial\rho_w/\partial T)\); overwritten on exit when present
        real(real64), intent(inout), optional :: tangent(2)

        call self%iapws_wrapper%calc_rho_water(state, density_water)
        if (present(tangent)) then
            call self%iapws_wrapper%calc_drho_water_dp(state, tangent(tangent_pressure))
            call self%iapws_wrapper%calc_drho_water_dt(state, tangent(tangent_temperature))
        end if

    end subroutine calc_density_water

    pure subroutine calc_density_ice(self, state, density_ice, tangent)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: density_ice
        !> \((\partial\rho_i/\partial p_w,\partial\rho_i/\partial T)\); overwritten on exit when present
        real(real64), intent(inout), optional :: tangent(2)

        call self%iapws_wrapper%calc_rho_ice(state, density_ice)
        if (present(tangent)) then
            call self%iapws_wrapper%calc_drho_ice_dp(state, tangent(tangent_pressure))
            call self%iapws_wrapper%calc_drho_ice_dt(state, tangent(tangent_temperature))
        end if

    end subroutine calc_density_ice

    pure subroutine get_specific_heat_solid(self, material_id, cp)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        integer(int32), intent(in) :: material_id
        real(real64), intent(inout) :: cp

        call self%materials(self%materials_id_map(material_id))%get_specific_heat_solid(cp)

    end subroutine get_specific_heat_solid

    pure subroutine calc_specific_heat_water(self, state, specific_heat_water, tangent)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: specific_heat_water
        !> \((\partial c_w/\partial p_w,\partial c_w/\partial T)\); overwritten on exit when present
        real(real64), intent(inout), optional :: tangent(2)

        call self%iapws_wrapper%calc_cp_water(state, specific_heat_water)
        if (present(tangent)) then
            call self%iapws_wrapper%calc_dcp_water(state, tangent(tangent_temperature), tangent(tangent_pressure))
        end if

    end subroutine calc_specific_heat_water

    pure subroutine calc_specific_heat_ice(self, state, specific_heat_ice, tangent)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: specific_heat_ice
        !> \((\partial c_i/\partial p_w,\partial c_i/\partial T)\); overwritten on exit when present
        real(real64), intent(inout), optional :: tangent(2)

        call self%iapws_wrapper%calc_cp_ice(state, specific_heat_ice)
        if (present(tangent)) then
            call self%iapws_wrapper%calc_dcp_ice(state, tangent(tangent_temperature), tangent(tangent_pressure))
        end if

    end subroutine calc_specific_heat_ice

    pure subroutine calc_specific_heat_vapor(self, state, specific_heat_vapor, tangent)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: specific_heat_vapor
        !> \((0,\mathrm{d}c_v/\mathrm{d}T)\): saturated vapour depends on \(T\) alone; overwritten on exit when present
        real(real64), intent(inout), optional :: tangent(2)

        call self%iapws_wrapper%calc_cp_vapor(state, specific_heat_vapor)
        if (present(tangent)) then
            tangent(tangent_pressure) = 0.0_real64
            call self%iapws_wrapper%calc_dcp_vapor_dt(state, tangent(tangent_temperature))
        end if

    end subroutine calc_specific_heat_vapor

    pure subroutine calc_thermal_conductivity_nondispersivity(self, material_id, state, thermal_conductivity, tangent)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        integer(int32), intent(in) :: material_id
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: thermal_conductivity
        !> \((\partial\lambda/\partial p_w,\partial\lambda/\partial T)\); overwritten on exit when present
        real(real64), intent(inout), optional :: tangent(2)

        call self%materials(self%materials_id_map(material_id))%calc_thermal_conductivity(state, thermal_conductivity, &
                                                                                          tangent)

    end subroutine calc_thermal_conductivity_nondispersivity

    pure subroutine calc_thermal_conductivity_dispersivity(self, material_id, state, thermal_conductivity)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        integer(int32), intent(in) :: material_id
        type(type_state), intent(in) :: state
        type(type_state_thc), intent(inout) :: thermal_conductivity

        call self%materials(self%materials_id_map(material_id))%calc_thermal_conductivity(state, thermal_conductivity)

    end subroutine calc_thermal_conductivity_dispersivity

    pure subroutine calc_latent_heat_fusion(self, material_id, state, latent_heat_fusion)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        integer(int32), intent(in) :: material_id
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: latent_heat_fusion

        call self%models(self%materials_id_map(material_id))%calc_latent_heat_fusion(state, latent_heat_fusion)
    end subroutine calc_latent_heat_fusion

    pure subroutine calc_latent_heat_vaporization(self, material_id, state, latent_heat_vaporization, tangent)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        integer(int32), intent(in) :: material_id
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: latent_heat_vaporization
        !> \((\partial L_v/\partial p_w,\partial L_v/\partial T)\); overwritten on exit when present
        real(real64), intent(inout), optional :: tangent(2)

        call self%models(self%materials_id_map(material_id))%calc_latent_heat_vaporization(state, latent_heat_vaporization, &
                                                                                           tangent)
    end subroutine calc_latent_heat_vaporization

    ! subroutine update_water_phases(self, material_id, state)
    pure subroutine update_water_phases(self, material_id, state)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        integer(int32), intent(in) :: material_id
        type(type_state), intent(inout) :: state

        ! The closure sets the temperature and pressure just before; every model
        ! of this evaluation then reads the IAPWS properties from the state.
        call self%iapws_wrapper%fill_properties(state)
        call self%models(self%materials_id_map(material_id))%update_water_phases(state)
    end subroutine update_water_phases

    subroutine project_ice_content(self, material_id, state, projected_ice, ice_increment, equilibrium_error, active_bound, &
                                    dice_dT, dice_dP)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        integer(int32), intent(in) :: material_id
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: projected_ice
        real(real64), intent(inout) :: ice_increment
        real(real64), intent(inout) :: equilibrium_error
        integer(int32), intent(inout), optional :: active_bound
        real(real64), intent(inout), optional :: dice_dT
        real(real64), intent(inout), optional :: dice_dP

        call self%models(self%materials_id_map(material_id))%project_ice_content( &
            state, projected_ice, ice_increment, equilibrium_error, active_bound, dice_dT, dice_dP)
    end subroutine project_ice_content

    subroutine calc_conserved_target(self, material_id, state, target_total_water, available)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        integer(int32), intent(in) :: material_id
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: target_total_water
        logical, intent(inout) :: available

        call self%models(self%materials_id_map(material_id))%calc_conserved_target(state, target_total_water, available)
    end subroutine calc_conserved_target

    subroutine solve_local_conserved_equilibrium(self, material_id, state, target_total_water, new_pressure, new_ice, &
                                                  converged)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        integer(int32), intent(in) :: material_id
        type(type_state), intent(in) :: state
        real(real64), intent(in) :: target_total_water
        real(real64), intent(inout) :: new_pressure
        real(real64), intent(inout) :: new_ice
        logical, intent(inout) :: converged

        call self%models(self%materials_id_map(material_id))%solve_local_conserved_equilibrium( &
            state, target_total_water, new_pressure, new_ice, converged)
    end subroutine solve_local_conserved_equilibrium

    pure subroutine calc_kflh(self, material_id, state, Kflh, log_tangent)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        integer(int32), intent(in) :: material_id
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: Kflh
        !> \((\partial\ln K/\partial p_w,\partial\ln K/\partial T)\); overwritten on exit when present
        real(real64), intent(inout), optional :: log_tangent(2)

        call self%models(self%materials_id_map(material_id))%calc_kflh(state, Kflh, log_tangent)
    end subroutine calc_kflh

    subroutine calc_klt(self, material_id, state, KlT)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        integer(int32), intent(in) :: material_id
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: KlT

        call self%models(self%materials_id_map(material_id))%calc_klt(state, KlT)
    end subroutine calc_klt

    subroutine calc_cryo_head_dt(self, material_id, state, dh_dT)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        integer(int32), intent(in) :: material_id
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: dh_dT

        call self%models(self%materials_id_map(material_id))%calc_cryo_head_dt(state, dh_dT)
    end subroutine calc_cryo_head_dt

    !> Freezing-interface level set consistent with calc_phase_split's own
    !> switch; see type_fusion%calc_freezing_level_set for the definition.
    subroutine calc_freezing_level_set(self, material_id, state, phi)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        integer(int32), intent(in) :: material_id
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: phi

        call self%models(self%materials_id_map(material_id))%calc_freezing_level_set(state, phi)
    end subroutine calc_freezing_level_set

    subroutine calc_kvh(self, material_id, state, Kvh)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        integer(int32), intent(in) :: material_id
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: Kvh

        call self%models(self%materials_id_map(material_id))%calc_kvh(state, Kvh)
    end subroutine calc_kvh

    subroutine calc_kvt(self, material_id, state, KvT)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        integer(int32), intent(in) :: material_id
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: KvT

        call self%models(self%materials_id_map(material_id))%calc_kvt(state, KvT)
    end subroutine calc_kvt

    !> Keep the saturation pressure of a material's ice-free states of one porosity.
    subroutine hold_unfrozen_saturation(self, material_id, porosity)
        implicit none (type, external)
        class(type_constitutive_manager), intent(inout) :: self
        integer(int32), intent(in) :: material_id
        real(real64), intent(in) :: porosity

        call self%models(self%materials_id_map(material_id))%hold_unfrozen_saturation(porosity)
    end subroutine hold_unfrozen_saturation

    pure subroutine calc_saturation_pressure(self, material_id, state, saturation_pressure, is_saturated, tangent)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        integer(int32), intent(in) :: material_id
        type(type_state), intent(in) :: state
        real(real64), intent(inout) :: saturation_pressure
        logical, intent(inout) :: is_saturated
        !> \((\partial p_{sat}/\partial p_w,\partial p_{sat}/\partial T)\); overwritten on exit when present
        real(real64), intent(inout), optional :: tangent(2)

        call self%models(self%materials_id_map(material_id))%calc_saturation_pressure( &
            state, saturation_pressure, is_saturated, tangent)
    end subroutine calc_saturation_pressure

    subroutine calc_lscheme_capacity(self, material_id, capacity)
        implicit none (type, external)
        class(type_constitutive_manager), intent(in) :: self
        integer(int32), intent(in) :: material_id
        real(real64), intent(inout) :: capacity

        call self%models(self%materials_id_map(material_id))%calc_lscheme_capacity(capacity)
    end subroutine calc_lscheme_capacity

end module physics_constitutive_manager
