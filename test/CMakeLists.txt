# Ensure log output directory exists
file(MAKE_DIRECTORY ${PROJECT_SOURCE_DIR}/log)

add_executable(petsc_smoke test_petsc_smoke.F90)
set_target_properties(petsc_smoke PROPERTIES
    LINKER_LANGUAGE Fortran
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}"
)
target_link_libraries(petsc_smoke PRIVATE
    PETSc::PETSc
    MPI::MPI_Fortran
)

add_test(NAME petsc_smoke_serial COMMAND $<TARGET_FILE:petsc_smoke>)

if(ENABLE_MPI AND MPI_Fortran_FOUND)
    add_test(NAME petsc_smoke_mpi_2
        COMMAND
            ${MPIEXEC_EXECUTABLE}
            ${MPIEXEC_NUMPROC_FLAG} 2
            $<TARGET_FILE:petsc_smoke>
    )
endif()

# ====================================================================
# Function: add_solver_test
# ====================================================================
function(add_solver_test test_name)
    set(options "")
    set(oneValueArgs "")
    set(multiValueArgs SOURCES LIBS)
    cmake_parse_arguments(ARG "${options}" "${oneValueArgs}" "${multiValueArgs}" ${ARGN})

    set(target_name "test_${test_name}")

    # ソースファイルが指定されていない場合はデフォルトパスを使用
    if(ARG_SOURCES)
        set(test_sources ${ARG_SOURCES})
    else()
        set(test_sources "${CMAKE_CURRENT_SOURCE_DIR}/${target_name}.F90")
        if(NOT EXISTS "${test_sources}")
            message(FATAL_ERROR "Test source file not found: ${test_sources}")
        endif()
    endif()

    add_executable(${target_name} ${test_sources})
    set_target_properties(${target_name} PROPERTIES LINKER_LANGUAGE Fortran)

    # Apply general build flags and third-party libraries by default
    enable_build_flags(${target_name})
    enable_thirdparty(${target_name})

    # Link internal solver libraries passed via LIBS
    if(ARG_LIBS)
        target_link_libraries(${target_name} PRIVATE ${ARG_LIBS})
    endif()

    # Link test-drive framework
    target_link_libraries(${target_name} PRIVATE test-drive::test-drive)

    # Register to CTest
    add_test(NAME ${target_name} COMMAND $<TARGET_FILE:${target_name}>)

    # Custom run target
    set(log_dir "${PROJECT_SOURCE_DIR}/log")
    set(log_file "${log_dir}/results_${test_name}.md")

    if(ENABLE_MPI AND MPI_Fortran_FOUND)
        add_custom_target(run_${test_name}
            COMMAND ${CMAKE_COMMAND} -E make_directory ${log_dir}
            COMMAND sh -c "${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 $<TARGET_FILE:${target_name}> > ${log_file}"
            DEPENDS ${target_name}
            WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
            VERBATIM
        )
    else()
        add_custom_target(run_${test_name}
            COMMAND ${CMAKE_COMMAND} -E make_directory ${log_dir}
            COMMAND sh -c "$<TARGET_FILE:${target_name}> > ${log_file}"
            DEPENDS ${target_name}
            WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
            VERBATIM
        )
    endif()
endfunction()

# --------------------------------------------------------------------
# Register each test with its specific dependencies
# --------------------------------------------------------------------

add_solver_test(constitutive
    LIBS
        SOLVER::CORE
        SOLVER::NUMERICAL_MATH
        SOLVER::INPUT
        SOLVER::CONSTITUTIVE
)

add_solver_test(volume_assembly
    LIBS
        SOLVER::CORE
)

# --------------------------------------------------------------------
# Verification cases: FTCMS runs on small projects under test/data/projects,
# each checked against one stated value (test/verification.py).
# --------------------------------------------------------------------
find_package(Python3 REQUIRED COMPONENTS Interpreter)
set(FTCMS_VERIFICATION_CASES
    conduction
    radiation
    hydrostatic_mixed
    hydrostatic_lagrange
    inflow_mixed_lagrange
    layers_mixed
    layers_lagrange
    water_table_mixed
    water_table_lagrange
    jacobian_mixed
    jacobian_lagrange
    jacobian_nodal
    jacobian_no_advection
    freezing_mixed
    freezing_nodal
    atmosphere_surface
    cells_heat_1
    cells_heat_3
    cells_lagrange_1
    cells_lagrange_2
    cells_mixed_0
    cells_mixed_1
    cells_mixed_2
    refined_lagrange_2
    refined_mixed_1
    cells_mixed_quadrilaterals
    triangles_bdm_1
    triangles_bdm_2
    cells_jacobian_mixed
    cells_jacobian_nodal
    cells_freezing_mixed
    cells_freezing_nodal
    order_heat_lagrange
    order_heat_lagrange_2
    order_heat_mixed
    order_heat_mixed_1
    order_heat_expanded
    order_heat_expanded_1
    order_water_lagrange
    order_water_lagrange_2
    order_water_mixed
    order_water_mixed_1
    order_water_expanded
    order_water_expanded_1
    jacobian_lagrange_expanded
    jacobian_mixed_lagrange
    jacobian_mixed_mixed
    jacobian_mixed_expanded
    jacobian_expanded_lagrange
    jacobian_expanded_mixed
    jacobian_expanded_expanded
    jacobian_onset
    jacobian_onset_carried
    jacobian_carried_mixed
    jacobian_carried_expanded
    layers_expanded
    cells_expanded_0
    cells_expanded_1
    triangles_expanded_bdm_1
    carried_forms
    frozen_lowest
    frozen_first
    frozen_face
    deep_forms
    heated_forms
    field_file_points
    field_file_cells
    field_file_heat
    order_heat_discontinuous
    order_heat_discontinuous_2
    order_heat_enriched
    order_heat_enriched_2
    order_heat_local
    order_heat_local_2
    order_heat_volume
    order_heat_crouzeix_raviart
    order_water_discontinuous
    order_water_discontinuous_2
    order_water_enriched
    order_water_enriched_2
    order_water_local
    order_water_local_2
    order_water_volume
    order_water_crouzeix_raviart
    cells_discontinuous
    cells_discontinuous_2
    cells_enriched
    cells_enriched_2
    cells_local
    cells_local_2
    cells_volume
    cells_crouzeix_raviart
    jacobian_discontinuous_discontinuous
    jacobian_discontinuous_2_discontinuous_2
    jacobian_enriched_enriched
    jacobian_local_local
    jacobian_volume_volume
    jacobian_crouzeix_raviart_crouzeix_raviart
    jacobian_mixed_discontinuous
    jacobian_discontinuous_mixed
    jacobian_lagrange_enriched
    jacobian_volume_local
    jacobian_onset_discontinuous
    jacobian_warm_discontinuous
    jacobian_drained_discontinuous
    penalty_differs
    reduced_basis_differs
    jacobian_carried_discontinuous_discontinuous
    jacobian_carried_enriched_lagrange
    jacobian_carried_volume_volume
    jacobian_carried_local_discontinuous
    jacobian_carried_discontinuous_mixed
    carried_faces
    carried_volumes
    inflow_faces
    inflow_enriched
    inflow_enriched_2
    layers_volume
    hung_faces
    discontinuous_differs
    jacobian_layers_discontinuous
    jacobian_layers_volume
    unlisted_carried
    warming_faces
    frozen_face_faces
    frozen_face_volumes
    heated_faces
    radiating_faces
    unlisted_faces
    reduced_basis
    volume_no_advection
    freezing_volume
    field_file_discontinuous
    refuse_volume_lagrange
    refuse_lagrange_volume
    refuse_volume_degree
    refuse_crouzeix_raviart_quadrilaterals
    refuse_symmetry_lagrange
    refuse_penalty_volume
    refuse_basis_mixed
    refuse_bdm_quadrilaterals
    refuse_flux_space_lagrange
    refuse_nodal_mixed_heat
    refuse_nodal_isothermal
    refuse_vapour
    refuse_segregation
    seepage_forms
    seepage_cells
    seepage_triangles
    seepage_table
    exchanging_water_forms
    exchanging_water_cells
    exchanging_water_triangles
    exchanging_heat_forms
    exchanging_heat_cells
    radiating_flux_forms
    radiating_cells
    atmosphere_forms
    jacobian_exchange_mixed_mixed_seepage
    jacobian_exchange_mixed_mixed_robin
    jacobian_exchange_expanded_expanded_robin
    jacobian_exchange_volume_volume_robin
    jacobian_exchange_volume_volume_seepage
    jacobian_exchange_discontinuous_discontinuous_seepage
    jacobian_exchange_local_local_seepage
    jacobian_exchange_enriched_mixed_seepage
    order_heat_hybridized
    order_heat_hybridized_1
    order_heat_hybridized_tau
    order_water_hybridized
    order_water_hybridized_1
    order_water_hybridized_tau
    cells_hybridized
    cells_hybridized_1
    cells_hybridized_tau
    hybridized_layers
    hybridized_layers_bdm
    hybridized_frozen
    hybridized_carried
    hybridized_seepage
    hybridized_exchanging
    seepage_hybridized
    hybridized_penalty_differs
    jacobian_hybridized_hybridized
    jacobian_hybridized_tau_hybridized_tau
    jacobian_discontinuous_hybridized_tau
    jacobian_hybridized_discontinuous
    jacobian_mixed_hybridized_1
    jacobian_carried_discontinuous_hybridized_tau
    jacobian_exchange_hybridized_hybridized_seepage
    jacobian_exchange_hybridized_tau_hybridized_tau_robin
    refuse_symmetry_hybridized
    refuse_basis_hybridized
    condensed_same_as_lu
    monotone_front
    jacobian_carried_volume_unlimited
    jacobian_carried_volume_minmod
    jacobian_carried_volume_van_leer
    jacobian_carried_volume_van_albada
    jacobian_carried_volume_superbee
    jacobian_carried_volume_monotonized_central
    jacobian_carried_volume_sine
    refuse_limiter_water
    refuse_limiter_still
    nodal_exact_quadrilaterals_2
    nodal_exact_quadrilaterals_3
    nodal_exact_triangles_3
    nodal_exact_equispaced_3
    jacobian_nodal_quadrilaterals_2
    jacobian_nodal_quadrilaterals_3
    jacobian_nodal_triangles_3
    refuse_nodal_triangles_2
    refuse_nodes_mixed
    refuse_nodal_nodes_pair
    nodal_mixed_rectangles
    nodal_mixed_distorted
    nodal_bdm_triangles
    jacobian_nodal_mixed
    jacobian_nodal_bdm
    refuse_nodal_mixed_1
    cells_bdm_1
    cells_expanded_bdm_1
    hybridized_cells_bdm
    nodal_bdm_rectangles
    jacobian_nodal_bdm_quadrilaterals
    carried_nodal
    jacobian_carried_nodal
    refuse_nodal_bdm_distorted
    line_conduction
    line_hydrostatic_mixed
    line_hydrostatic_lagrange
    line_water_table_mixed
    line_water_table_lagrange
    line_layers_mixed
    line_layers_lagrange
    line_freezing_mixed
    line_freezing_nodal
    line_cells_lagrange
    line_cells_lagrange_2
    line_cells_mixed
    line_cells_mixed_1
    line_cells_expanded
    line_cells_expanded_1
    line_cells_discontinuous
    line_cells_discontinuous_2
    line_cells_enriched
    line_cells_enriched_2
    line_cells_local
    line_cells_local_2
    line_cells_volume
    line_cells_hybridized
    line_cells_hybridized_1
    line_cells_hybridized_tau
    line_order_heat_lagrange
    line_order_heat_lagrange_2
    line_order_heat_mixed
    line_order_heat_mixed_1
    line_order_heat_expanded
    line_order_heat_expanded_1
    line_order_heat_discontinuous
    line_order_heat_discontinuous_2
    line_order_heat_enriched
    line_order_heat_enriched_2
    line_order_heat_local
    line_order_heat_local_2
    line_order_heat_volume
    line_order_heat_hybridized
    line_order_heat_hybridized_1
    line_order_heat_hybridized_tau
    line_order_water_lagrange
    line_order_water_lagrange_2
    line_order_water_mixed
    line_order_water_mixed_1
    line_order_water_expanded
    line_order_water_expanded_1
    line_order_water_discontinuous
    line_order_water_discontinuous_2
    line_order_water_enriched
    line_order_water_enriched_2
    line_order_water_local
    line_order_water_local_2
    line_order_water_volume
    line_order_water_hybridized
    line_order_water_hybridized_1
    line_order_water_hybridized_tau
    line_jacobian_mixed
    line_jacobian_lagrange
    line_jacobian_nodal
    line_jacobian_nodal_mixed
    line_jacobian_lagrange_expanded
    line_jacobian_mixed_mixed
    line_jacobian_expanded_expanded
    line_jacobian_discontinuous_discontinuous
    line_jacobian_enriched_enriched
    line_jacobian_local_local
    line_jacobian_volume_volume
    line_jacobian_hybridized_hybridized
    line_jacobian_hybridized_tau_hybridized_tau
    line_field_file_points
    line_field_file_cells
    refuse_line_bdm
    refuse_line_crouzeix_raviart
    line_seepage_mixed
    line_seepage_lagrange
    solid_conduction
    solid_hydrostatic_mixed
    solid_hydrostatic_lagrange
    solid_water_table_mixed
    solid_water_table_lagrange
    solid_layers_mixed
    solid_layers_lagrange
    solid_freezing_mixed
    solid_freezing_nodal
    solid_seepage_mixed
    solid_seepage_lagrange
    solid_cells_lagrange
    solid_cells_lagrange_2
    solid_cells_mixed
    solid_cells_mixed_1
    solid_cells_expanded
    solid_cells_expanded_1
    solid_cells_discontinuous
    solid_cells_discontinuous_2
    solid_cells_enriched
    solid_cells_enriched_2
    solid_cells_local
    solid_cells_local_2
    solid_cells_volume
    solid_cells_hybridized
    solid_cells_hybridized_1
    solid_cells_hybridized_tau
    solid_tetrahedra_lagrange
    solid_tetrahedra_lagrange_2
    solid_tetrahedra_mixed
    solid_tetrahedra_mixed_1
    solid_tetrahedra_expanded
    solid_tetrahedra_expanded_1
    solid_tetrahedra_discontinuous
    solid_tetrahedra_discontinuous_2
    solid_tetrahedra_enriched
    solid_tetrahedra_enriched_2
    solid_tetrahedra_local
    solid_tetrahedra_local_2
    solid_tetrahedra_hybridized
    solid_tetrahedra_hybridized_1
    solid_tetrahedra_hybridized_tau
    solid_tetrahedra_crouzeix_raviart
    solid_order_heat_lagrange
    solid_order_heat_lagrange_tetrahedra
    solid_order_heat_lagrange_2
    solid_order_heat_lagrange_2_tetrahedra
    solid_order_heat_mixed
    solid_order_heat_mixed_tetrahedra
    solid_order_heat_mixed_1
    solid_order_heat_mixed_1_tetrahedra
    solid_order_heat_expanded
    solid_order_heat_expanded_tetrahedra
    solid_order_heat_expanded_1
    solid_order_heat_expanded_1_tetrahedra
    solid_order_water_lagrange
    solid_order_water_lagrange_tetrahedra
    solid_order_water_lagrange_2
    solid_order_water_lagrange_2_tetrahedra
    solid_order_water_mixed
    solid_order_water_mixed_tetrahedra
    solid_order_water_mixed_1
    solid_order_water_mixed_1_tetrahedra
    solid_order_water_expanded
    solid_order_water_expanded_tetrahedra
    solid_order_water_expanded_1
    solid_order_water_expanded_1_tetrahedra
    solid_jacobian_mixed
    solid_jacobian_lagrange
    solid_jacobian_nodal
    solid_jacobian_nodal_mixed
    solid_jacobian_lagrange_expanded
    solid_jacobian_mixed_mixed
    solid_jacobian_expanded_expanded
    solid_jacobian_discontinuous_discontinuous
    solid_jacobian_enriched_enriched
    solid_jacobian_local_local
    solid_jacobian_volume_volume
    solid_jacobian_hybridized_hybridized
    solid_jacobian_hybridized_tau_hybridized_tau
    solid_jacobian_crouzeix_raviart_crouzeix_raviart
    solid_nodal_exact_hexahedra_2
    solid_nodal_exact_hexahedra_3
    solid_nodal_exact_tetrahedra_1
    refuse_solid_nodal_tetrahedra_3
    solid_nodal_mixed_hexahedra
    solid_nodal_mixed_tetrahedra
    solid_nodal_bdm_tetrahedra
    solid_front
    solid_field_file_points
    solid_field_file_cells
    refuse_prisms
    refuse_pyramids
    refuse_solid_bdm
    refuse_solid_crouzeix_raviart
    solid_seepage_forms
    solid_seepage_cells
    solid_seepage_triangles
    solid_seepage_table
    solid_exchanging_water_forms
    solid_exchanging_water_cells
    solid_exchanging_water_triangles
    solid_exchanging_heat_forms
    solid_exchanging_heat_cells
    solid_radiating_flux_forms
    solid_radiating_cells
    solid_atmosphere_forms
    curved_quadrilaterals_lagrange_1_1
    curved_quadrilaterals_lagrange_2_2
    curved_quadrilaterals_lagrange_3_3
    curved_triangles_lagrange_2_2
    curved_triangles_lagrange_3_3
    curved_quadrilaterals_lagrange_2_1
    curved_triangles_lagrange_3_1
    curved_quadrilaterals_mixed_1_2
    curved_triangles_mixed_1_2
    curved_hexahedra_lagrange_2_2
    curved_hexahedra_lagrange_2_1
    curved_inflow_quadrilaterals_lagrange_2_2
    curved_inflow_quadrilaterals_mixed_1_2
    curved_inflow_triangles_mixed_1_2
    refuse_curved_mixed
    refuse_curved_straightened
    refuse_curved_refinement
)
foreach(case IN LISTS FTCMS_VERIFICATION_CASES)
    add_test(NAME ftcms_${case}
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/verification.py ${case}
            --ftcms $<TARGET_FILE:FTCMS>
            --work ${CMAKE_BINARY_DIR}/verification
            --mpirun ${MPIEXEC_EXECUTABLE})
    set_tests_properties(ftcms_${case} PROPERTIES TIMEOUT 1800 LABELS verification)
endforeach()

# The same statements on two ranks: distribution, reductions, ghost exchange.
if(ENABLE_MPI)
    foreach(case IN ITEMS freezing_mixed freezing_nodal inflow_mixed_lagrange layers_mixed atmosphere_surface
                         hybridized_frozen line_freezing_mixed solid_freezing_mixed solid_layers_mixed)
        add_test(NAME ftcms_${case}_mpi_2
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/verification.py ${case}
                --ftcms $<TARGET_FILE:FTCMS>
                --work ${CMAKE_BINARY_DIR}/verification
                --mpirun ${MPIEXEC_EXECUTABLE} --ranks 2)
        set_tests_properties(ftcms_${case}_mpi_2 PROPERTIES TIMEOUT 1800 LABELS verification)
    endforeach()

    # Three ranks, so that one holds cells of one shape alone and one no face of a condition.
    foreach(case IN ITEMS cells_heat_1 cells_lagrange_1 cells_lagrange_2 cells_mixed_1 cells_mixed_2 cells_freezing_mixed
                          cells_freezing_nodal refined_mixed_1 field_file_points field_file_cells field_file_heat
                          order_heat_mixed_1 order_water_expanded cells_expanded_1 carried_forms frozen_lowest frozen_face
                          cells_discontinuous_2 cells_enriched_2 cells_local_2 cells_volume cells_crouzeix_raviart
                          order_heat_discontinuous_2 order_water_enriched carried_faces carried_volumes unlisted_faces
                          field_file_discontinuous unlisted_carried seepage_forms seepage_cells exchanging_water_forms
                          exchanging_heat_cells radiating_flux_forms cells_hybridized_1 cells_hybridized_tau
                          hybridized_layers hybridized_carried hybridized_seepage monotone_front
                          nodal_exact_quadrilaterals_3 nodal_mixed_distorted cells_bdm_1
                          line_cells_hybridized_1 line_field_file_cells solid_cells_hybridized_1 solid_cells_mixed_1
                          solid_cells_discontinuous_2 solid_cells_volume solid_tetrahedra_mixed_1
                          solid_tetrahedra_crouzeix_raviart solid_field_file_points solid_field_file_cells
                          solid_seepage_forms solid_exchanging_water_forms solid_nodal_mixed_hexahedra solid_front
                          curved_triangles_lagrange_3_3 curved_inflow_quadrilaterals_mixed_1_2
                          curved_hexahedra_lagrange_2_2)
        add_test(NAME ftcms_${case}_mpi_3
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/verification.py ${case}
                --ftcms $<TARGET_FILE:FTCMS>
                --work ${CMAKE_BINARY_DIR}/verification
                --mpirun ${MPIEXEC_EXECUTABLE} --ranks 3)
        set_tests_properties(ftcms_${case}_mpi_3 PROPERTIES TIMEOUT 1800 LABELS verification)
    endforeach()
endif()
