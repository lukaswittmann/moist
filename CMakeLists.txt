# CMake build for moist; the meson build (meson.build, config/meson.build) is the reference.
#   cmake -B build-cmake -G Ninja && cmake --build build-cmake

cmake_minimum_required(VERSION 3.25)

# project(VERSION) accepts only the numeric part of VERSION (e.g. 1.2.1-alpha)
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/VERSION" MOIST_VERSION_FULL)
string(STRIP "${MOIST_VERSION_FULL}" MOIST_VERSION_FULL)
string(REGEX REPLACE "-.*$" "" MOIST_VERSION "${MOIST_VERSION_FULL}")

# Before project(), whose Windows platform files would default to Debug
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE "RelWithDebInfo" CACHE STRING "Build type" FORCE)
endif()

project(
  moist
  VERSION "${MOIST_VERSION}"
  DESCRIPTION "Modular and Open-source Implicit Solvation Toolkit"
  LANGUAGES Fortran C CXX
)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

# icx/icpx default to a fast FP model, like ifx
foreach(lang C CXX)
  if(CMAKE_${lang}_COMPILER_ID MATCHES "Intel" AND WIN32)
    add_compile_options($<$<COMPILE_LANGUAGE:${lang}>:/fp:precise>)
  elseif(CMAKE_${lang}_COMPILER_ID MATCHES "Intel")
    add_compile_options($<$<COMPILE_LANGUAGE:${lang}>:-fp-model=precise>)
  endif()
endforeach()

# Options (mirror meson_options.txt)
set(MOIST_LAPACK "auto" CACHE STRING "Linear algebra backend")
set_property(CACHE MOIST_LAPACK PROPERTY STRINGS
  auto mkl mkl-rt openblas netlib accelerate custom)
set(MOIST_CUSTOM_LIBRARIES "" CACHE STRING
  "Libraries for the custom LAPACK backend: paths, names or -L/-l flags")
option(MOIST_OPENMP "Use OpenMP parallelisation"            ON)
option(MOIST_API    "Build C API using iso_c_binding"       ON)
option(MOIST_ILP64  "Enable BLAS/LAPACK ilp64 support"      OFF)
option(MOIST_TESTS  "Build the moist unit test suite (ctest)" ON)

# BLAS/LAPACK/OpenMP first: the subprojects' `if(NOT TARGET ...)` guards then reuse them
if(MOIST_LAPACK STREQUAL "custom")
  if(NOT MOIST_CUSTOM_LIBRARIES)
    message(FATAL_ERROR "MOIST_LAPACK=custom requires -DMOIST_CUSTOM_LIBRARIES=...")
  endif()
  # One library set provides both
  add_library(BLAS::BLAS INTERFACE IMPORTED)
  set_target_properties(BLAS::BLAS PROPERTIES
    INTERFACE_LINK_LIBRARIES "${MOIST_CUSTOM_LIBRARIES}")
  add_library(LAPACK::LAPACK INTERFACE IMPORTED)
  set_target_properties(LAPACK::LAPACK PROPERTIES
    INTERFACE_LINK_LIBRARIES "BLAS::BLAS")
else()
  if(MOIST_LAPACK STREQUAL "mkl")
    set(BLA_VENDOR Intel10_64lp)
  elseif(MOIST_LAPACK STREQUAL "mkl-rt")
    set(BLA_VENDOR Intel10_64_dyn)
  elseif(MOIST_LAPACK STREQUAL "openblas")
    set(BLA_VENDOR OpenBLAS)
  elseif(MOIST_LAPACK STREQUAL "netlib")
    set(BLA_VENDOR Generic)
  elseif(MOIST_LAPACK STREQUAL "accelerate")
    if(NOT APPLE)
      message(FATAL_ERROR "The accelerate backend is only available on macOS")
    endif()
    if(MOIST_ILP64)
      message(FATAL_ERROR
        "The accelerate backend provides the LP64 interface only; "
        "build without -DMOIST_ILP64")
    endif()
    set(BLA_VENDOR Apple)
  endif()
  if(MOIST_ILP64)
    set(BLA_SIZEOF_INTEGER 8)
  endif()
  find_package(BLAS REQUIRED)
  find_package(LAPACK REQUIRED)
endif()

if(MOIST_OPENMP)
  find_package(OpenMP REQUIRED COMPONENTS Fortran CXX)
endif()
find_package(Threads REQUIRED)

# C++ FFT backend (ducc0 subset + wrapper) and FINUFFT on top of it (as OBJECT libraries)
set(_fft_dir "${CMAKE_CURRENT_SOURCE_DIR}/src/moist/math/fft")
set(_finufft_dir "${_fft_dir}/finufft")
add_library(moist_fft OBJECT
  "${_fft_dir}/ducc0.cpp"
  "${_fft_dir}/ducc0/infra/string_utils.cc"
  "${_fft_dir}/ducc0/infra/threading.cc"
  "${_fft_dir}/ducc0/infra/mav.cc"
)
target_include_directories(moist_fft PUBLIC "${_fft_dir}")

# Double precision only: the precision sources once, without FINUFFT_SINGLE
set(FINUFFT_PRECISION_SOURCES
  "${_finufft_dir}/src/makeplan.cpp"
  "${_finufft_dir}/src/setpts.cpp"
  "${_finufft_dir}/src/execute.cpp"
  "${_finufft_dir}/src/spreadinterp.cpp"
  "${_finufft_dir}/src/spreadinterp_1d.cpp"
  "${_finufft_dir}/src/spreadinterp_2d.cpp"
  "${_finufft_dir}/src/spreadinterp_3d.cpp"
)
add_library(finufft_common OBJECT
  "${_finufft_dir}/src/common/kernel.cpp"
  "${_finufft_dir}/src/common/pswf.cpp"
  "${_finufft_dir}/src/common/utils.cpp"
)
add_library(finufft OBJECT ${FINUFFT_PRECISION_SOURCES}
  "${_finufft_dir}/src/fft.cpp"
  "${_finufft_dir}/src/c_interface.cpp"
  "${_finufft_dir}/src/utils.cpp"
  "${_finufft_dir}/fortran/finufftfort.cpp"
)
foreach(tgt finufft_common finufft)
  target_include_directories(${tgt} PRIVATE
    "${_finufft_dir}/include" "${_fft_dir}/xsimd/include" "${_fft_dir}")
  target_compile_definitions(${tgt} PRIVATE FINUFFT_USE_DUCC0)
endforeach()
foreach(tgt moist_fft finufft_common finufft)
  target_link_libraries(${tgt} PUBLIC Threads::Threads)
  if(MOIST_OPENMP)
    target_link_libraries(${tgt} PUBLIC OpenMP::OpenMP_CXX)
  endif()
endforeach()

# C point-group backend (vendored libmsym + wrapper) (as OBJECT libraries)
set(_sym_dir "${CMAKE_CURRENT_SOURCE_DIR}/src/moist/math/symmetry")
file(GLOB _libmsym_srcs CONFIGURE_DEPENDS "${_sym_dir}/libmsym/*.c")
add_library(moist_libmsym OBJECT ${_libmsym_srcs})
add_library(moist_msym OBJECT "${_sym_dir}/msym_shim.c")
foreach(tgt moist_libmsym moist_msym)
  target_include_directories(${tgt} SYSTEM PRIVATE "${_sym_dir}/libmsym")
  target_compile_definitions(${tgt} PRIVATE MSYM_EXPORTS_BUILT_AS_STATIC)
  set_target_properties(${tgt} PROPERTIES C_STANDARD 99 C_STANDARD_REQUIRED ON
    C_VISIBILITY_PRESET hidden)
endforeach()
target_compile_options(moist_libmsym PRIVATE $<IF:$<C_COMPILER_ID:MSVC>,/w,-w>)

# Vendored Fortran subprojects, in dependency order; the `<name>::<name>` aliases
# satisfy their own `if(NOT TARGET ...)` lookups, so nothing is fetched
set(BUILD_TESTING            OFF CACHE BOOL "" FORCE)  # toml-f, fclap, mstore, ...
set(ENABLE_TESTING           OFF CACHE BOOL "" FORCE)  # jonquil
set(TESTDRIVE_BUILD_TESTING  OFF CACHE BOOL "" FORCE)  # test-drive

# mctc-lib registers its tests unconditionally; only moist's suite may add tests
set(_moist_allow_tests OFF)
function(add_test)
  if(_moist_allow_tests)
    _add_test(${ARGV})
  endif()
endfunction()

function(moist_add_subproject name)
  if(NOT TARGET "${name}")
    add_subdirectory("${CMAKE_CURRENT_SOURCE_DIR}/subprojects/${name}" EXCLUDE_FROM_ALL)
  endif()
  if(NOT TARGET "${name}::${name}")
    add_library("${name}::${name}" ALIAS "${name}")
  endif()
endfunction()

set(_moist_shared_library "${BUILD_SHARED_LIBS}")
set(BUILD_SHARED_LIBS OFF)
moist_add_subproject(toml-f)
moist_add_subproject(fclap)
moist_add_subproject(jonquil)
if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  target_compile_options(jonquil-lib PRIVATE -frecursive)  # recursive JSON visitor
endif()
moist_add_subproject(mctc-lib)
set(BUILD_SHARED_LIBS "${_moist_shared_library}")

# Globbed sources (including the vendored finufft_mod.f90); CMake orders the modules
file(GLOB_RECURSE moist_srcs CONFIGURE_DEPENDS
  "${CMAKE_CURRENT_SOURCE_DIR}/src/*.f90"
  "${CMAKE_CURRENT_SOURCE_DIR}/src/*.F90"
)
list(APPEND moist_srcs "${CMAKE_CURRENT_SOURCE_DIR}/src/moist/utils/file.c")
if(NOT MOIST_API)
  list(REMOVE_ITEM moist_srcs "${CMAKE_CURRENT_SOURCE_DIR}/src/moist/api.f90")
endif()

find_package(Git QUIET)
if(Git_FOUND)
  execute_process(
    COMMAND "${GIT_EXECUTABLE}" rev-parse --short HEAD
    WORKING_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
    OUTPUT_VARIABLE VCS_TAG
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET
  )
endif()
if(NOT VCS_TAG)
  set(VCS_TAG "unknown")
endif()
configure_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/src/moist/build_info.f90.in"
  "${CMAKE_CURRENT_BINARY_DIR}/generated/build_info.f90"
  @ONLY
)
list(APPEND moist_srcs "${CMAKE_CURRENT_BINARY_DIR}/generated/build_info.f90")

# src/moist/data at -O0
file(GLOB moist_data_srcs CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/moist/data/*.f90")
if(CMAKE_Fortran_COMPILER_ID MATCHES "Intel" AND WIN32)
  set_source_files_properties(${moist_data_srcs} PROPERTIES COMPILE_OPTIONS /Od)
else()
  set_source_files_properties(${moist_data_srcs} PROPERTIES COMPILE_OPTIONS -O0)
endif()

add_library(moist ${moist_srcs})
set_target_properties(moist PROPERTIES
  VERSION "${PROJECT_VERSION}"
  SOVERSION "${PROJECT_VERSION_MAJOR}"
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/include"
  # A Fortran-driven link turns C++ exceptions from ducc0/FINUFFT into aborts
  LINKER_LANGUAGE CXX
)
target_include_directories(moist PUBLIC
  "$<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}/include>"
  "$<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>"
)
if(MOIST_ILP64)
  target_compile_definitions(moist PRIVATE IK=i8 MOIST_ILP64=1)
else()
  target_compile_definitions(moist PRIVATE IK=i4 MOIST_ILP64=0)
endif()

if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
  target_compile_options(moist PRIVATE
    "$<$<COMPILE_LANGUAGE:Fortran>:-ffree-line-length-none;-fbacktrace;-fopenmp-simd>")
  # GCC 14+ heap trampolines; never libgcc_eh, whose unwinder aborts C++ exceptions
  find_library(MOIST_LIBHEAPT_W NAMES heapt_w
    HINTS ${CMAKE_Fortran_IMPLICIT_LINK_DIRECTORIES})
  if(MOIST_LIBHEAPT_W)
    target_link_libraries(moist PUBLIC ${MOIST_LIBHEAPT_W})
  endif()
elseif(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
  if(WIN32)
    set(MOIST_INTEL_FFLAGS /traceback /fp:precise /fpscomp:logicals /Qopenmp-simd-)
    add_link_options(LINKER:/STACK:8388608)
  else()
    set(MOIST_INTEL_FFLAGS -traceback -fp-model=precise -fpscomp logicals -qno-openmp-simd)
  endif()
  target_compile_options(moist PRIVATE "$<$<COMPILE_LANGUAGE:Fortran>:${MOIST_INTEL_FFLAGS}>")
endif()

target_link_libraries(moist PUBLIC
  mctc-lib::mctc-lib
  jonquil::jonquil
  toml-f::toml-f
  LAPACK::LAPACK
  BLAS::BLAS
)
# PRIVATE keeps the C++ include directories off moist's consumers
target_link_libraries(moist PRIVATE moist_fft finufft finufft_common)
target_link_libraries(moist PRIVATE moist_msym moist_libmsym)
if(UNIX)
  target_link_libraries(moist PRIVATE m)
endif()
if(MOIST_OPENMP)
  target_link_libraries(moist PUBLIC OpenMP::OpenMP_Fortran)
endif()

# ifx takes `main` from its own runtime (for_main.o), which only its driver links
set(MOIST_EXE_LINKER_LANGUAGE CXX)
if(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
  set(MOIST_EXE_LINKER_LANGUAGE Fortran)
endif()

add_executable(moist-exe
  app/main.f90
  app/cli.f90
  app/driver.f90
)
set_target_properties(moist-exe PROPERTIES
  OUTPUT_NAME moist
  Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/app-modules"
  LINKER_LANGUAGE ${MOIST_EXE_LINKER_LANGUAGE}
)
target_link_libraries(moist-exe PRIVATE moist fclap)

include(GNUInstallDirs)
install(TARGETS moist moist-exe
  ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
  LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
  RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}"
)
if(MOIST_API)
  install(FILES include/moist.h DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
endif()
install(DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/include/"
  DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/moist"
  FILES_MATCHING PATTERN "*.mod")

set(_licenses "${CMAKE_INSTALL_DATADIR}/licenses/moist")
install(FILES LICENSE THIRD_PARTY_NOTICES.md DESTINATION "${_licenses}")
foreach(vendor ducc0 finufft xsimd)
  install(FILES "${_fft_dir}/${vendor}/LICENSE"
    DESTINATION "${_licenses}" RENAME "LICENSE-${vendor}")
endforeach()
install(FILES "${_finufft_dir}/NOTICE" DESTINATION "${_licenses}" RENAME NOTICE-finufft)
install(FILES "${_sym_dir}/libmsym/LICENSE"
  DESTINATION "${_licenses}" RENAME LICENSE-libmsym)

# Unit tests: one tester binary, run once per suite (mirrors test/unit/meson.build)
if(MOIST_TESTS)
  enable_testing()
  set(_moist_allow_tests ON)
  set(_unit "${CMAKE_CURRENT_SOURCE_DIR}/test/unit")

  moist_add_subproject(test-drive)
  moist_add_subproject(mstore)
  if(MOIST_OPENMP)
    foreach(tgt test-drive-lib mstore-lib)
      if(TARGET ${tgt})
        target_link_libraries(${tgt} PRIVATE OpenMP::OpenMP_Fortran)
      endif()
    endforeach()
  endif()

  # Kept in sync with the `tests` list in test/unit/meson.build
  set(moist_test_suites
    api parameters moz_input utils_timer utils_context utils_mem utils_prettylistprint utils_prettylistprint_threaded utils_binio utils_file math_grid_transfer
    utils_format utils_format_threaded
    data radii
    math_linalg math_smoothing math_adjacency
    math_solvers math_sorters math_trig math_packed math_smoothstep math_symmetry
    math_fft_dst4 math_fft_3d math_fft_threads finufft math_grid_3d_fft math_grid_3d_transform_adjoint math_grid_3d_nufft
    math_grid_radial_rule math_grid_radial math_grid_radial_trafo
    math_grid_angular math_grid_atomic
    math_grid_3d_threaded moz_1d moz_3d
    moz_potential_kernel moz_potential_electrostatic moz_potential_ec moz_potential_lj moz_potential_oplsaa moz_solvent moz_solvent_vv moz_checkpoint moz_response moz_drism moz_1d_uv moz_1d_gradient moz_3d_uv moz_3d_response moz_3d_guess moz_3d_preconditioner
    moz_closure moz_closure_kernel moz_solver moz_1d_preconditioner moz_thermodynamics
    math_grid_3d_partition
    math_grid_3d_guards math_grid_3d_derivatives
    math_grid_3d_integration
    math_grid_3d_invariance
    cavity_drop_phi cavity_drop_cfc cavity_drop_lsf cavity_drop_lsf_reference cavity_drop_lsf_screening
    cavity_drop_lsf_scale
    cavity_drop_isodensity cavity_drop_gradient cavity_drop_branching cavity_drop_nuclear_adjoint
    cavity_drop_potential
    cavity_drop_integration cavity_drop_anchor cavity_drop_projector
    cavity_drop_projection
    cavity_drop_properties
    cavity_drop_threads
    cavity_iswig cavity_numsa cavity_symmetry cavity_grid cavity_mc cavity_reference cavity_adjoint
    cavity_mt_mesh cavity_mt_patches cavity_mt
    model_component_pcm_amat_kernel
    model_component_pcm_amat_assembly model_component_pcm_amat_adjoint
    model_component_pcm_electrostatics model_component_pcm_solvers
    model_component_pcm_interface model_component_pcm_derivatives
    model_component_pcm_references model_component_pcm_regression
    model_component_pcm_vacuum model_component_pcm_kernel_variants
    model_component_gostshyp model_component_pv
    model_continuum channels model_coupling
  )
  # Each run as a selected test, outside test-drive's OpenMP team
  set(moist_test_selected_moz_thermodynamics
    reference_values corrected_energy finite_size finite_size_response beta_scaling moment_derivatives shared_dependencies
    selection graph_derivatives list_errors parallel_lists)
  set(moist_test_selected_utils_prettylistprint_threaded independent_rows)
  set(moist_test_selected_utils_format_threaded concurrent_rendering)
  set(moist_test_selected_math_grid_3d_derivatives
    single_atom dimer amino20x4_gly_xab mb16_43_01 but14diol_1 il16_008
    partition_schemes gaussian_tiny_weights volume_hessian_columns
    refused_calls_keep_accumulators width_gradient_accepted
    bad_volume_adjoint_unbuilt
    bad_volume_adjoint_uninitialized
    bad_volume_adjoint_size
    bad_volume_adjoint_nonfinite
    bad_volume_width_adjoint
    bad_volume_gradient_shape
    bad_volume_hvp_accumulator_shape
    bad_volume_hvp_direction_shape
    bad_volume_direction_nonfinite
    bad_volume_hessian_shape
    bad_volume_hvp_width_curvature
    bad_volume_hessian_curvature
    bad_volume_phase_reference)
  set(moist_test_selected_math_grid_3d_integration
    single_atom asymmetric_trimer partition_integrals multicenter_integrals
    rotational_convergence integrate_constant_is_box_volume gaussian_width_law)
  set(moist_test_selected_math_grid_3d_invariance single_atom asymmetric_trimer)
  set(moist_test_selected_cavity_drop_projection
    h2_connected_minima h2_shallow_minimum h2_search_window h2_rigid_motion
    h2_zero_window_on_surface cluster_dimer cluster_cross cluster_octahedron cluster_cube
    cluster_pentagon cluster_tetrahedron brute_force_broad_window stationary_box_bounds
    batch_flush_accumulator newton_sphere_point newton_start_multiplier
    newton_far_seed_unreached newton_far_point newton_singular_system
    newton_non_finite_value_fails_alone polish_escapes_far_pole
    polish_fails_non_finite_jet polish_one_sided_saddle_repeats_captured
    multistart_capture_stops_duplicates multistart_capture_keeps_twin_points
    multistart_capture_only_predictions finalize_canonical_order
    finalize_canonical_order_chain finalize_sphere_anchor finalize_branch_weight_fold
    finalize_pruned_gate
    lattice_build_thread_independent lattice_axes_covariant lattice_level3_filter_and_level4_unfiltered
    lattice_shell_query_partitions_ball lattice_sses_build_thread_independent
    sses_projection_thread_independent level2_selective_lattice_branches level2_seed_filters
    bad_lattice_sample_size bad_lattice_refine_levels bad_lattice_build_before_init
    bad_lattice_seed_before_build bad_lattice_radii bad_lattice_reach bad_lattice_axes bad_lattice_key_range
    bad_lattice_sample_size_infinite bad_lattice_cone_scale bad_lattice_cone_scale_infinite
    bad_lattice_anchors_without_atoms
    bad_lattice_centers_nonfinite bad_lattice_reach_infinite bad_lattice_anchors_nonfinite
    bad_lattice_radius_max_size bad_lattice_radius_max_nonfinite bad_lattice_depth
    bad_lattice_request_radius bad_lattice_request_radius_infinite bad_lattice_slice_order
    bad_lattice_slice_gradient bad_lattice_slice_hessian lattice_failed_build_clears
    lattice_flat_gradient_finite_samples lattice_follows_grid_model_axes
    lattice_back_facing_needs_owner bad_batch_target_size
    bad_newton_unreached_anchor worker_skipped_anchor_empty_outputs)

  # Start priority (ctest COST, higher first), ranked by CI runtime
  set(moist_test_cost_cavity_drop_branching 10)
  set(moist_test_cost_cavity_drop_projection 9)
  set(moist_test_cost_model_component_pcm_derivatives 8)
  set(moist_test_cost_math_grid_3d_invariance 7)
  set(moist_test_cost_math_grid_3d_derivatives 6)
  set(moist_test_cost_cavity_drop_gradient 5)
  set(moist_test_cost_cavity_drop_lsf 4)
  set(moist_test_cost_cavity_drop_isodensity 3)
  set(moist_test_cost_model_component_pcm_references 1)
  set(moist_test_chunks_cavity_drop_branching 4)
  set(moist_test_chunks_model_component_pcm_derivatives 4)
  set(moist_test_selected_math_grid_3d_threaded
    batched_ifft_uses_threaded_backend
    molecular_nufft_type12_threaded molecular_nufft_type3_threaded
    radial_trafo_one_per_thread partition_grid_threaded compensated_integration)
  set(moist_test_selected_moz_solvent_vv
    intramolecular block_solve map_consistency jvp_differences
    coarse_matrix thread_independence setup_errors parameters evaluator_products
    damping_step solve_water solve_variants closure_ramp solve_refusals thermodynamics_reduction
    solve_outputs reference_values converged_field solve_replacement susceptibility_at)
  # concurrent_claims needs its own OpenMP team, outside the suite's
  set(moist_test_selected_utils_file
    new_file_distinct new_file_refused replace exclusive_collision concurrent_claims
    replace_missing_target replace_failed replace_missing_directory replace_preserves_other_files)
  set(moist_test_selected_moz_3d_guess guess_full guess_partial guess_rejected guess_failed_warm ramp_switch_end)
  set(moist_test_selected_math_grid_transfer
    radial_spline radial_nonuniform fit_rotation fit_translation
    fit_collinear fit_opposite fit_axes fit_bent_straight
    covers_box layout_validate fourier_malformed_modes fourier_malformed_kspacing
    fourier_malformed_kref fourier_malformed_weights fourier_malformed_xyz fourier_malformed_owner
    prepare_malformed_modes prepare_malformed_kspacing prepare_malformed_kref prepare_malformed_weights
    prepare_malformed_xyz prepare_malformed_owner fourier_two_coordinates radial_nan_node
    fourier_cartesian transfer_coverage transfer_columns transfer_kept_geometry
    transfer_radial radial_negative lattice_ambiguous transfer_copy_only
    apply_other_columns apply_other_rows prepare_mixed_kinds prepare_unknown_method
    prepare_box_without_corner apply_after_failed_prepare trilinear kdtree_brute
    kdtree_reach fit_atom_count fourier_field_rows radial_no_method
    copy_points copy_duplicates copy_mixed copy_tolerance
    points_molecular points_affine points_refinement points_uncovered
    points_threads points_check_only points_duplicates points_extrapolation
    deposit_constants deposit_linear deposit_adjoint deposit_empty
    deposit_nan_weight deposit_zero_weight deposit_negative_weight deposit_small_box
    deposit_zero_cells deposit_zero_side deposit_other_points deposit_threads)
  set(moist_test_selected_moz_checkpoint
    file_round_trip file_candidates file_failed_save file_version tail_status tail_dipoles tail_quadrupoles blowup_candidates
    blowup_tail tail_values tail_values_dipoles tail_values_quadrupoles blowup_layout
    file_save_no_origin file_save_field_shape memory_save_no_nodes memory_save_rows refused_save_keeps
    layout_weights_size layout_kmodes_axes layout_box_dims layout_box_corner layout_box_overflow layout_corner_nan layout_radial_nodes layout_radial_order layout_points_nan layout_no_fields
    points_restart blowup_overloads blowup_unbuilt_box ramp_switch_vv ramp_switch_uv1d vv_reload vv_intermediate vv_ramp vv_unfitting uv1d_reload uv3d_reload
    points_compatible points_angular points_guess file_points uv3d_molecular memory_store memory_update memory_vv memory_uv1d
    transfer_vv transfer_uv1d transfer_uv3d_box transfer_uv3d_finer transfer_uv3d_rotated transfer_molecular transfer_cartesian_molecular transfer_uv3d_points)
  set(moist_test_selected_moz_response cubic_accuracy oz_limits charge_screening bulk_neutrality bulk_response cache_invalidation)
  set(moist_test_selected_moz_drism parameters correction_reference rotation dielectric_limits native_products charge_moment bulk_state model_selection)
  set(moist_test_selected_moz_1d_gradient intramolecular equation_geometry problem_geometry gradient_fixed gradient_host gradient_drism_fixed gradient_drism_host)
  set(moist_test_selected_moz_3d_response equation_cartesian equation_molecular tables_cartesian tables_molecular tables_weighted_cartesian tables_weighted_molecular
    scf_tables_cartesian scf_tables_molecular scf_fallback scf_host cold_guesses
    host_charges host_field host_field_dipoles host_field_quadrupoles fixed_terms geometry_cartesian geometry_molecular
    gradient_cartesian gradient_charges gradient_molecular gradient_ec gradient_ec_dipoles gradient_ec_quadrupoles
    gradient_drism_cartesian gradient_drism_charges gradient_drism_molecular gradient_drism_ec
    aux_cartesian aux_molecular aux_model aux_unlent)
  set(moist_test_selected_math_grid_3d_transform_adjoint optional_derivatives cartesian_even cartesian_odd molecular_type12 molecular_type3
    geometry_cartesian geometry_type12 geometry_type3)
  set(moist_test_selected_moz_3d_preconditioner krylov_dense krylov_flexible krylov_bounded krylov_identity krylov_breakdown krylov_rejected dense_direct dense_nested identity_derivative unseen_modes fallback size_cap
    refused_odd_cells refused_coarse_size refused_inner_steps refused_inner_rtol refused_negative_weight refused_no_modes refused_unbuilt_grid)
  set(moist_test_selected_moz_3d_uv
    parameters susceptibility_cartesian susceptibility_molecular susceptibility_refusals
    equation_map equation_copy equation_setup_errors
    energy_cartesian finite_size_box energy_threads energy_blocks energy_refusals)
  set(moist_test_selected_moz_1d_uv
    parameters prepare_solvent block_products map_consistency jvp_affine
    thread_independence setup_errors problem_setup_errors warm_start scf_reuse operator_cache charge_moment
    water_in_water response_tables response_charges response_fixed host_charges
    energy_refusals filters_refusal picard_damping reference_values)
  set(moist_test_selected_moz_closure
    construction reference_values first_derivatives second_derivatives branch_boundary energy_integrands
    physical_inputs invalid_inputs noncontiguous_arrays block_sweeps nested_teams fused_derivative array_integrands energy_derivatives custom_extension
    ramp_rungs)
  set(moist_test_selected_moz_1d_preconditioner
    spectral_identity spectral_filter spectral_thread_independence spectral_setup_errors kspace_block_inverse kspace_activation
    kspace_thread_independence kspace_update_errors kspace_reallocation kspace_singular_fallback kspace_release_guard kspace_block_query selection filters_damping filters_attach)
  set(moist_test_selected_moz_solver
    factory parameters_file rms_residual picard_update diis_extrapolation diis_convergence diis_stages
    diis_divergence_restart adjoint_solve adjoint_failures jfnk_nonlinear
    adjoint_shared_workspace adjoint_owner_controls adjoint_workspace_recovery
    jfnk_preconditioner jfnk_flexible jfnk_flexible_not_ready jfnk_flexible_rank jfnk_flexible_restart adjoint_flexible jfnk_line_search jfnk_forcing jfnk_deflation
    jfnk_deflation_warnings jfnk_recycle_warnings jfnk_stage_summary
    jfnk_exact_newton jfnk_exact_required jfnk_validate
    hybrid_switch hybrid_convergence hybrid_lifecycle solver_failures jfnk_callback_errors
    preconditioner_contract workspace_reconfigure diis_residual_precision
    iteration_controller iteration_timer deflation_algebra
    concurrent_solves mgs_streaming blas_row_blocks solver_lifecycle reduction_thread_independence
    workspace_and_parallel_step parallel_restart parallel_cgs2 happy_breakdown
    infeasible_jvp recycle_small recycle_parallel recycle_reconfigure)
  set(moist_test_selected_cavity_drop_nuclear_adjoint
    all_channels single_channels branching_channels pruned_channels
    pruned_gate_channels branching_xi_fd
    branching_f_fd reach_gate_channels forward_pair_channels
    sibling_gate_channels forward_screened_neighbour forward_screened_owner
    forward_isodensity_owner forward_frozen_field
    model_forward_reverse cosmo_model_forward_reverse shape_guard
    thread_count_invariance isodensity_thread_count_invariance)

  set(moist_test_srcs
    "${_unit}/main.F90"
    "${_unit}/test_helpers.f90"
    "${_unit}/test_cavity_drop_fd.f90"
    "${_unit}/test_pcm_conductor_probe.f90"
    "${_unit}/test_fixtures.f90"
    "${_unit}/test_model_component_helper.f90"
  )
  foreach(suite IN LISTS moist_test_suites)
    list(APPEND moist_test_srcs "${_unit}/test_${suite}.f90")
  endforeach()

  add_executable(moist-tester ${moist_test_srcs})
  set_target_properties(moist-tester PROPERTIES
    Fortran_MODULE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/test-modules"
    LINKER_LANGUAGE ${MOIST_EXE_LINKER_LANGUAGE}
  )
  if(CMAKE_Fortran_COMPILER_ID STREQUAL "GNU")
    target_compile_options(moist-tester PRIVATE -ffree-line-length-none -fbacktrace)
  elseif(CMAKE_Fortran_COMPILER_ID MATCHES "Intel")
    target_compile_options(moist-tester PRIVATE ${MOIST_INTEL_FFLAGS})
  endif()
  target_link_libraries(moist-tester PRIVATE
    moist mstore::mstore test-drive::test-drive)

  if(MOIST_API)
    add_executable(moist-api-tester test/api/example.c)
    set_property(TARGET moist-api-tester PROPERTY C_STANDARD 11)
    target_link_libraries(moist-api-tester PRIVATE moist)
    add_test(NAME api-c COMMAND moist-api-tester)
    add_executable(moist-api-cpp-tester test/api/cpp.cpp)
    set_property(TARGET moist-api-cpp-tester PROPERTY CXX_STANDARD 11)
    target_link_libraries(moist-api-cpp-tester PRIVATE moist)
    add_test(NAME api-cpp COMMAND moist-api-cpp-tester)
    set_tests_properties(api-c api-cpp PROPERTIES TIMEOUT 900)
  endif()

  # Suites whose tests take minutes in debug; same list as test_timeouts in test/unit/meson.build
  set(moist_test_long_suites moz_1d_uv moz_1d_gradient moz_3d_response)
  foreach(suite IN LISTS moist_test_suites)
    if(DEFINED moist_test_chunks_${suite})
      set(runs "")
      foreach(k RANGE 1 ${moist_test_chunks_${suite}})
        set(name ${suite}_${k}of${moist_test_chunks_${suite}})
        add_test(NAME ${name} COMMAND moist-tester ${suite} ${k}/${moist_test_chunks_${suite}})
        list(APPEND runs ${name})
      endforeach()
    elseif(DEFINED moist_test_selected_${suite})
      set(runs "")
      foreach(sel IN LISTS moist_test_selected_${suite})
        add_test(NAME ${suite}_${sel} COMMAND moist-tester ${suite} ${sel})
        list(APPEND runs ${suite}_${sel})
      endforeach()
    else()
      add_test(NAME ${suite} COMMAND moist-tester ${suite})
      set(runs ${suite})
    endif()
    # Serial BLAS: suites run their tests in an OpenMP parallel; meson runs suites
    # concurrently, so threaded BLAS (MKL on intel25, pthreaded OpenBLAS on the
    # conda, ilp64 and MSYS2 legs) oversubscribes
    set(timeout 900)
    if(suite IN_LIST moist_test_long_suites)
      set(timeout 900)
    endif()
    set_tests_properties(${runs} PROPERTIES
      ENVIRONMENT "MOIST_SOURCE_ROOT=${CMAKE_CURRENT_SOURCE_DIR};MKL_NUM_THREADS=1;OPENBLAS_NUM_THREADS=1"
      TIMEOUT ${timeout}
    )
    if(DEFINED moist_test_cost_${suite})
      set_tests_properties(${runs} PROPERTIES COST ${moist_test_cost_${suite}})
    endif()
  endforeach()
endif()

message(STATUS "moist ${MOIST_VERSION_FULL} (commit ${VCS_TAG})")
message(STATUS "  LAPACK backend : ${MOIST_LAPACK}")
message(STATUS "  OpenMP/API     : ${MOIST_OPENMP} / ${MOIST_API}")
