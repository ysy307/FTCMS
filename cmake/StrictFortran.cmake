include_guard(GLOBAL)

include("/usr/local/share/fortran-check/cmake/FortranCheck.cmake")

find_program(FTCMS_FORTITUDE_EXECUTABLE
    NAMES fortitude REQUIRED)

fortran_check_enable(
    PROFILE ftcms
    CONFIG "${PROJECT_SOURCE_DIR}/fortran-check.toml"
    FORTITUDE "${FTCMS_FORTITUDE_EXECUTABLE}"
    REPORTS_DIR "${PROJECT_BINARY_DIR}/fortran-check"
)
