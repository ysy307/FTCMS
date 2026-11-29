include_guard(GLOBAL)

# The FTCMS policy lives in this repository; the overlay keeps it authoritative over
# the copy embedded in the checker binary.
include("${PROJECT_SOURCE_DIR}/fortran-check/cmake/FortranCheck.cmake")

find_program(FORTRAN_CHECK_EXECUTABLE NAMES fortran-check
    HINTS "${PROJECT_SOURCE_DIR}/fortran-check/target/release" REQUIRED)
find_program(FTCMS_FORTITUDE_EXECUTABLE NAMES fortitude
    HINTS "${PROJECT_SOURCE_DIR}/.venv/bin" REQUIRED)

fortran_check_enable(
    EXECUTABLE "${FORTRAN_CHECK_EXECUTABLE}"
    PROFILE ftcms
    CONFIG "${PROJECT_SOURCE_DIR}/fortran-check/profiles/ftcms.toml"
    FORTITUDE "${FTCMS_FORTITUDE_EXECUTABLE}"
    REPORTS_DIR "${PROJECT_BINARY_DIR}/fortran-check"
)
