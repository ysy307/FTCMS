# ============================================================
# Output Library
# ============================================================
add_library(SOLVER_OUTPUT STATIC)

target_sources(SOLVER_OUTPUT PRIVATE
    directory.F90
    quantity.F90
    schedule.F90
    xdmf.F90
    fields.F90
    history.F90
    output.F90
)

# ------------------------------------------------------------
# Fortran module output directory
# ------------------------------------------------------------
target_include_directories(SOLVER_OUTPUT PUBLIC
    ${CMAKE_CURRENT_BINARY_DIR}
)

# ------------------------------------------------------------
# Dependencies
# ------------------------------------------------------------
# What is written, where and when comes from the project input.
target_link_libraries(SOLVER_OUTPUT PUBLIC
    SOLVER::CORE
    SOLVER::INPUT
)

enable_build_flags(SOLVER_OUTPUT)
enable_thirdparty(SOLVER_OUTPUT)

# ------------------------------------------------------------
# Namespaced alias
# ------------------------------------------------------------
add_library(SOLVER::OUTPUT ALIAS SOLVER_OUTPUT)
