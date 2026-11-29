module constitutive_constants
    use, intrinsic :: iso_fortran_env, only: int32, real64
    use :: core_physical_constants, only: reference_water_density, gravity_acceleration
    implicit none (type, external)
    private

    public :: reference_water_density
    public :: gravity_acceleration

    !> Position of the pore pressure \(p_w\) in a tangent of the state unknowns
    !> \((p_w,T)\), the order every `tangent(2)` argument of the models uses.
    integer(int32), parameter, public :: tangent_pressure = 1
    !> Position of the temperature \(T\) in the same tangent.
    integer(int32), parameter, public :: tangent_temperature = 2

    !> Mathematical constant pi
    real(real64), parameter, public :: circle_ratio = 3.141592653589793_real64

    !> Conversion from Celsius to Kelvin [K]
    real(real64), parameter, public :: celsius_to_kelvin = 273.15_real64

    !> Standard atmospheric pressure [Pa]
    real(real64), parameter, public :: standard_atmospheric_pressure = 101325.0_real64

    !> Universal gas constant [J/K/mol]
    real(real64), parameter, public :: universal_gas_constant = 8.31446261815324_real64

    !------------------------------------------------------------------------------------------
    ! For water properties
    !------------------------------------------------------------------------------------------
    !> The specific gas constant of ordinary water [J/kg/K]
    real(real64), parameter, public :: specific_gas_constant_water = 461.526_real64
    !> Water triple point temperature [K]
    real(real64), parameter, public :: water_triple_point_temperature = 273.16_real64
    !> Water triple point pressure [Pa]
    real(real64), parameter, public :: water_triple_point_pressure = 611.657_real64
    !> Water triple point density [kg/m^3]
    real(real64), parameter, public :: water_triple_point_density = 999.793_real64
    !> Water critical point temperature [K]
    real(real64), parameter, public :: water_critical_point_temperature = 647.096_real64
    !> Water critical point pressure [Pa]
    real(real64), parameter, public :: water_critical_point_pressure = 22.06464e6_real64
    !> Water critical point density [kg/m^3]
    real(real64), parameter, public :: water_critical_point_density = 322.0_real64

    !> Lowest temperature [K] at which the bundled IAPWS-97 implementation
    !> still resolves a liquid (Region 1) state instead of reporting the
    !> region as invalid; see get_region_iapws97 in
    !> third_party/IAPWS/src/iapws97/iapws97_base.F90. This is the actual
    !> validity floor of the library's Region 1 branch, well below the
    !> triple point, and covers the supercooled liquid water that persists
    !> in unfrozen pore films below 0 degC.
    real(real64), parameter, public :: iapws97_liquid_min_temperature = 243.15_real64

    !> Latent heat of fusion for water at 0 degC [J/kg]
    real(real64), parameter, public :: latent_heat_fusion_water_0C = 334560.0_real64
    !> Water freezing point at standard atmospheric pressure [degC]
    real(real64), parameter, public :: water_freezing_point_at_standard_atmospheric_pressure = 0.0_real64
    !>
    real(real64), parameter, public :: water_freezing_point_at_standard_atmospheric_pressure_K = &
                                       water_freezing_point_at_standard_atmospheric_pressure + celsius_to_kelvin

    !> Molar mass of water [kg/mol]
    real(real64), parameter, public :: molar_mass_water = 0.01801528_real64

    !> Stefan-Boltzman constant [W/m^2/K^4]
    real(real64), parameter, public :: stefan_boltzmann_constant = 5.670374419e-8_real64

    real(real64), parameter, public :: min_vapor_density = 1.0e-8_real64

    !> Differentiability guard [Pa] for the generalized suction
    !> \(p_c^* = \max(\psi_{cap}, \psi_{cryo})\) and its subgradient weights.
    !> Single source of truth for every smooth-max evaluation of the freezing
    !> switch.  It is NOT a physical smoothing scale: elements cut by the
    !> so quadrature points never straddle the switch; this epsilon only keeps
    !> the derivative weights defined exactly at \(\psi_{cap} = \psi_{cryo}\).
    real(real64), parameter, public :: suction_blend_epsilon = 1.0e2_real64

end module constitutive_constants
