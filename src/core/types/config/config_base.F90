!> The base of the configuration types: values handed from the input to the physics.
module core_types_config_base
    implicit none (type, external)
    private

    public :: abst_config

    type, abstract :: abst_config
    contains
        procedure(abst_reset_config), public, pass(self), deferred :: reset
    end type abst_config

    abstract interface
        subroutine abst_reset_config(self)
            import :: abst_config
            implicit none (type, external)
            class(abst_config), intent(inout) :: self
        end subroutine abst_reset_config
    end interface

end module core_types_config_base
