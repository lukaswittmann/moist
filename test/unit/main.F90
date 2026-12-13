
!> Driver for unit testing
program tester
   use, intrinsic :: iso_fortran_env, only: error_unit
   use moist_math_fft, only: moist_fft_release_threads
   use testdrive, only: run_testsuite, new_testsuite, testsuite_type, unittest_type, &
      & select_suite, run_selected, get_argument
   use test_parameters, only: collect_parameters
   use test_moz_input, only: collect_moz_input
   use test_api, only: collect_api
   use test_utils_timer, only: collect_utils_timer
   use test_utils_context, only: collect_utils_context
   use test_utils_mem, only: collect_utils_mem
   use test_utils_prettylistprint, only: collect_utils_prettylistprint
   use test_utils_prettylistprint_threaded, only: collect_utils_prettylistprint_threaded
   use test_utils_binio, only: collect_utils_binio
   use test_utils_file, only: collect_utils_file
   use test_math_grid_transfer, only: collect_math_grid_transfer
   use test_utils_format, only: collect_utils_format
   use test_utils_format_threaded, only: collect_utils_format_threaded
   use test_channels, only: collect_channels
   use test_moz_1d, only: collect_moz_1d
   use test_moz_3d, only: collect_moz_3d
   use test_moz_potential_kernel, only: collect_moz_potential_kernel
   use test_moz_potential_electrostatic, only: collect_moz_potential_electrostatic
   use test_moz_potential_ec, only: collect_moz_potential_ec
   use test_moz_potential_lj, only: collect_moz_potential_lj
   use test_moz_potential_oplsaa, only: collect_moz_potential_oplsaa
   use test_moz_solvent, only: collect_moz_solvent
   use test_moz_solvent_vv, only: collect_moz_solvent_vv
   use test_moz_checkpoint, only: collect_moz_checkpoint
   use test_moz_response, only: collect_moz_response
   use test_moz_drism, only: collect_moz_drism
   use test_moz_1d_uv, only: collect_moz_1d_uv
   use test_moz_1d_gradient, only: collect_moz_1d_gradient
   use test_moz_3d_uv, only: collect_moz_3d_uv
   use test_moz_3d_response, only: collect_moz_3d_response
   use test_moz_3d_guess, only: collect_moz_3d_guess
   use test_moz_3d_preconditioner, only: collect_moz_3d_preconditioner
   use test_moz_closure, only: collect_moz_closure
   use test_moz_closure_kernel, only: collect_moz_closure_kernel
   use test_moz_solver, only: collect_moz_solver
   use test_moz_1d_preconditioner, only: collect_moz_1d_preconditioner
   use test_moz_thermodynamics, only: collect_moz_thermodynamics
   use test_radii, only: collect_radii
   use test_data, only: collect_data
   use test_math_linalg, only: collect_math_linalg
   use test_math_smoothing, only: collect_math_smoothing
   use test_math_adjacency, only: collect_math_adjacency
   use test_math_sorters, only: collect_math_sorters
   use test_math_trig, only: collect_math_trig
   use test_math_packed, only: collect_math_packed
   use test_math_smoothstep, only: collect_math_smoothstep
   use test_math_symmetry, only: collect_math_symmetry
   use test_math_grid_radial_rule, only: collect_math_grid_radial_rule
   use test_math_grid_radial, only: collect_math_grid_radial
   use test_math_grid_radial_trafo, only: collect_math_grid_radial_trafo
   use test_math_grid_angular, only: collect_math_grid_angular
   use test_math_grid_atomic, only: collect_math_grid_atomic
   use test_math_fft_dst4, only: collect_math_fft_dst4
   use test_math_fft_3d, only: collect_math_fft_3d
   use test_math_fft_threads, only: collect_math_fft_threads
   use test_finufft, only: collect_finufft
   use test_math_grid_3d_fft, only: collect_math_grid_3d_fft
   use test_math_grid_3d_transform_adjoint, only: collect_math_grid_3d_transform_adjoint
   use test_math_grid_3d_nufft, only: collect_math_grid_3d_nufft
   use test_math_grid_3d_threaded, only: collect_math_grid_3d_threaded
   use test_math_grid_3d_partition, only: collect_math_grid_3d_partition
   use test_math_grid_3d_derivatives, only: collect_math_grid_3d_derivatives
   use test_math_grid_3d_integration, only: collect_math_grid_3d_integration
   use test_math_grid_3d_invariance, only: collect_math_grid_3d_invariance
   use test_math_grid_3d_guards, only: collect_math_grid_3d_guards
   use test_cavity_iswig, only: collect_cavity_iswig
   use test_cavity_drop_phi, only: collect_cavity_drop_phi
   use test_cavity_drop_cfc, only: collect_cavity_drop_cfc
   use test_cavity_drop_lsf, only: collect_cavity_drop_lsf
   use test_cavity_drop_lsf_reference, only: collect_cavity_drop_lsf_reference
   use test_cavity_drop_lsf_screening, only: collect_cavity_drop_lsf_screening
   use test_cavity_drop_lsf_scale, only: collect_cavity_drop_lsf_scale
   use test_cavity_drop_isodensity, only: collect_cavity_drop_isodensity
   use test_cavity_drop_gradient, only: collect_cavity_drop_gradient
   use test_cavity_drop_branching, only: collect_cavity_drop_branching
   use test_cavity_drop_nuclear_adjoint, only: collect_cavity_drop_nuclear_adjoint
   use test_cavity_drop_potential, only: collect_cavity_drop_potential
   use test_cavity_numsa, only: collect_cavity_numsa
   use test_cavity_symmetry, only: collect_cavity_symmetry
   use test_cavity_grid, only: collect_cavity_grid
   use test_cavity_adjoint, only: collect_cavity_adjoint
   use test_cavity_mc, only: collect_cavity_mc
   use test_cavity_mt_mesh, only: collect_cavity_mt_mesh
   use test_cavity_mt_patches, only: collect_cavity_mt_patches
   use test_cavity_mt, only: collect_cavity_mt
   use test_math_solvers, only: collect_math_solvers
   use test_cavity_drop_integration, only: collect_cavity_drop_integration
   use test_cavity_reference, only: collect_cavity_reference
   use test_cavity_drop_anchor, only: collect_cavity_drop_anchor
   use test_cavity_drop_projector, only: collect_cavity_drop_projector
   use test_cavity_drop_projection, only: collect_cavity_drop_projection
   use test_cavity_drop_properties, only: collect_cavity_drop_properties
   use test_cavity_drop_threads, only: collect_cavity_drop_threads
   use test_model_component_pcm_amat_kernel, only: collect_model_component_pcm_amat_kernel
   use test_model_component_pcm_amat_assembly, only: collect_model_component_pcm_amat_assembly
   use test_model_component_pcm_amat_adjoint, only: collect_model_component_pcm_amat_adjoint
   use test_model_component_pcm_electrostatics, only: collect_model_component_pcm_electrostatics
   use test_model_component_pcm_solvers, only: collect_model_component_pcm_solvers
   use test_model_component_pcm_interface, only: collect_model_component_pcm_interface
   use test_model_component_pcm_derivatives, only: collect_model_component_pcm_derivatives
   use test_model_component_pcm_references, only: collect_model_component_pcm_references
   use test_model_component_pcm_regression, only: collect_model_component_pcm_regression
   use test_model_component_pcm_vacuum, only: collect_model_component_pcm_vacuum
   use test_model_component_pcm_kernel_variants, only: collect_model_component_pcm_kernel_variants
   use test_model_component_gostshyp, only: collect_model_component_gostshyp
   use test_model_component_pv, only: collect_model_component_pv
   use test_model_continuum, only: collect_model_continuum
   use test_model_coupling, only: collect_model_coupling

   implicit none(type, external)

   integer :: stat, is
   !> Chunk k/n of a suite: every n-th test from the k-th
   integer :: chunk, nchunk, slash, iostat
   character(len=:), allocatable :: suite_name, test_name
   type(testsuite_type), allocatable :: testsuites(:)
   character(len=*), parameter :: fmt = '("#", *(1x, a))'

   stat = 0

   testsuites = [ &
      & new_testsuite("parameters", collect_parameters), &
      & new_testsuite("moz_input", collect_moz_input), &
      & new_testsuite("api", collect_api), &
      & new_testsuite("utils_timer", collect_utils_timer), &
      & new_testsuite("utils_context", collect_utils_context), &
      & new_testsuite("utils_mem", collect_utils_mem), &
      & new_testsuite("utils_prettylistprint", collect_utils_prettylistprint), &
      & new_testsuite("utils_prettylistprint_threaded", collect_utils_prettylistprint_threaded), &
      & new_testsuite("utils_binio", collect_utils_binio), &
      & new_testsuite("utils_file", collect_utils_file), &
      & new_testsuite("math_grid_transfer", collect_math_grid_transfer), &
      & new_testsuite("utils_format", collect_utils_format), &
      & new_testsuite("utils_format_threaded", collect_utils_format_threaded), &
      & new_testsuite("channels", collect_channels), &
      & new_testsuite("data", collect_data), &
      & new_testsuite("radii", collect_radii), &
      & new_testsuite("math_linalg", collect_math_linalg), &
      & new_testsuite("math_smoothing", collect_math_smoothing), &
      & new_testsuite("math_adjacency", collect_math_adjacency), &
      & new_testsuite("math_solvers", collect_math_solvers), &
      & new_testsuite("math_sorters", collect_math_sorters), &
      & new_testsuite("math_trig", collect_math_trig), &
      & new_testsuite("math_packed", collect_math_packed), &
      & new_testsuite("math_smoothstep", collect_math_smoothstep), &
      & new_testsuite("math_symmetry", collect_math_symmetry), &
      & new_testsuite("math_grid_radial_rule", collect_math_grid_radial_rule), &
      & new_testsuite("math_grid_radial", collect_math_grid_radial), &
      & new_testsuite("math_grid_radial_trafo", collect_math_grid_radial_trafo), &
      & new_testsuite("math_grid_angular", collect_math_grid_angular), &
      & new_testsuite("math_grid_atomic", collect_math_grid_atomic), &
      & new_testsuite("math_fft_dst4", collect_math_fft_dst4), &
      & new_testsuite("math_fft_3d", collect_math_fft_3d), &
      & new_testsuite("math_fft_threads", collect_math_fft_threads), &
      & new_testsuite("finufft", collect_finufft), &
      & new_testsuite("math_grid_3d_fft", collect_math_grid_3d_fft), &
      & new_testsuite("math_grid_3d_transform_adjoint", collect_math_grid_3d_transform_adjoint), &
      & new_testsuite("math_grid_3d_nufft", collect_math_grid_3d_nufft), &
      & new_testsuite("math_grid_3d_threaded", collect_math_grid_3d_threaded), &
      & new_testsuite("math_grid_3d_partition", collect_math_grid_3d_partition), &
      & new_testsuite("math_grid_3d_derivatives", collect_math_grid_3d_derivatives), &
      & new_testsuite("math_grid_3d_integration", collect_math_grid_3d_integration), &
      & new_testsuite("math_grid_3d_invariance", collect_math_grid_3d_invariance), &
      & new_testsuite("math_grid_3d_guards", collect_math_grid_3d_guards), &
      & new_testsuite("moz_1d", collect_moz_1d), &
      & new_testsuite("moz_3d", collect_moz_3d), &
      & new_testsuite("moz_potential_kernel", collect_moz_potential_kernel), &
      & new_testsuite("moz_potential_electrostatic", collect_moz_potential_electrostatic), &
      & new_testsuite("moz_potential_ec", collect_moz_potential_ec), &
      & new_testsuite("moz_potential_lj", collect_moz_potential_lj), &
      & new_testsuite("moz_potential_oplsaa", collect_moz_potential_oplsaa), &
      & new_testsuite("moz_solvent", collect_moz_solvent), &
      & new_testsuite("moz_solvent_vv", collect_moz_solvent_vv), &
      & new_testsuite("moz_checkpoint", collect_moz_checkpoint), &
      & new_testsuite("moz_response", collect_moz_response), &
      & new_testsuite("moz_drism", collect_moz_drism), &
      & new_testsuite("moz_1d_uv", collect_moz_1d_uv), &
      & new_testsuite("moz_1d_gradient", collect_moz_1d_gradient), &
      & new_testsuite("moz_3d_uv", collect_moz_3d_uv), &
      & new_testsuite("moz_3d_response", collect_moz_3d_response), &
      & new_testsuite("moz_3d_guess", collect_moz_3d_guess), &
      & new_testsuite("moz_3d_preconditioner", collect_moz_3d_preconditioner), &
      & new_testsuite("moz_closure", collect_moz_closure), &
      & new_testsuite("moz_closure_kernel", collect_moz_closure_kernel), &
      & new_testsuite("moz_solver", collect_moz_solver), &
      & new_testsuite("moz_1d_preconditioner", collect_moz_1d_preconditioner), &
      & new_testsuite("moz_thermodynamics", collect_moz_thermodynamics), &
      & new_testsuite("cavity_drop_phi", collect_cavity_drop_phi), &
      & new_testsuite("cavity_drop_cfc", collect_cavity_drop_cfc), &
      & new_testsuite("cavity_drop_lsf", collect_cavity_drop_lsf), &
      & new_testsuite("cavity_drop_lsf_reference", collect_cavity_drop_lsf_reference), &
      & new_testsuite("cavity_drop_lsf_screening", collect_cavity_drop_lsf_screening), &
      & new_testsuite("cavity_drop_lsf_scale", collect_cavity_drop_lsf_scale), &
      & new_testsuite("cavity_drop_isodensity", collect_cavity_drop_isodensity), &
      & new_testsuite("cavity_drop_gradient", collect_cavity_drop_gradient), &
      & new_testsuite("cavity_drop_branching", collect_cavity_drop_branching), &
      & new_testsuite("cavity_drop_nuclear_adjoint", collect_cavity_drop_nuclear_adjoint), &
      & new_testsuite("cavity_drop_potential", collect_cavity_drop_potential), &
      & new_testsuite("cavity_drop_integration", collect_cavity_drop_integration), &
      & new_testsuite("cavity_drop_anchor", collect_cavity_drop_anchor), &
      & new_testsuite("cavity_drop_projector", collect_cavity_drop_projector), &
      & new_testsuite("cavity_drop_projection", collect_cavity_drop_projection), &
      & new_testsuite("cavity_drop_properties", collect_cavity_drop_properties), &
      & new_testsuite("cavity_drop_threads", collect_cavity_drop_threads), &
      & new_testsuite("cavity_iswig", collect_cavity_iswig), &
      & new_testsuite("cavity_numsa", collect_cavity_numsa), &
      & new_testsuite("cavity_symmetry", collect_cavity_symmetry), &
      & new_testsuite("cavity_grid", collect_cavity_grid), &
      & new_testsuite("cavity_mc", collect_cavity_mc), &
      & new_testsuite("cavity_mt_mesh", collect_cavity_mt_mesh), &
      & new_testsuite("cavity_mt_patches", collect_cavity_mt_patches), &
      & new_testsuite("cavity_mt", collect_cavity_mt), &
      & new_testsuite("cavity_reference", collect_cavity_reference), &
      & new_testsuite("cavity_adjoint", collect_cavity_adjoint), &
      & new_testsuite("model_component_pcm_amat_kernel", collect_model_component_pcm_amat_kernel), &
      & new_testsuite("model_component_pcm_amat_assembly", collect_model_component_pcm_amat_assembly), &
      & new_testsuite("model_component_pcm_amat_adjoint", collect_model_component_pcm_amat_adjoint), &
      & new_testsuite("model_component_pcm_electrostatics", &
         collect_model_component_pcm_electrostatics), &
      & new_testsuite("model_component_pcm_solvers", collect_model_component_pcm_solvers), &
      & new_testsuite("model_component_pcm_interface", collect_model_component_pcm_interface), &
      & new_testsuite("model_component_pcm_derivatives", collect_model_component_pcm_derivatives), &
      & new_testsuite("model_component_pcm_references", collect_model_component_pcm_references), &
      & new_testsuite("model_component_pcm_regression", collect_model_component_pcm_regression), &
      & new_testsuite("model_component_pcm_vacuum", collect_model_component_pcm_vacuum), &
      & new_testsuite("model_component_pcm_kernel_variants", &
         collect_model_component_pcm_kernel_variants), &
      & new_testsuite("model_component_gostshyp", collect_model_component_gostshyp), &
      & new_testsuite("model_component_pv", collect_model_component_pv), &
      & new_testsuite("model_continuum", collect_model_continuum), &
      & new_testsuite("model_coupling", collect_model_coupling) &
      & ]

   call get_argument(1, suite_name)
   call get_argument(2, test_name)

   if (allocated(suite_name)) then
      is = select_suite(testsuites, suite_name)
      if (is > 0 .and. is <= size(testsuites)) then
         slash = 0
         if (allocated(test_name)) slash = index(test_name, "/")
         if (slash > 0) then
            ! A long suite in chunks, each still in test-drive's OpenMP team
            read (test_name(:slash - 1), *, iostat=iostat) chunk
            if (iostat == 0) read (test_name(slash + 1:), *, iostat=iostat) nchunk
            if (iostat /= 0) chunk = 0
            if (chunk < 1 .or. chunk > nchunk) then
               write (error_unit, fmt) "Invalid chunk:", test_name
               error stop 1
            end if
            write (error_unit, fmt) "Testing:", trim(testsuites(is)%name), test_name
            call run_testsuite(collect_chunk, error_unit, stat)
         else if (allocated(test_name)) then
            write (error_unit, fmt) "Suite:", trim(testsuites(is)%name)
            call run_selected(testsuites(is)%collect, test_name, error_unit, stat)
            if (stat < 0) then
               error stop 1
            end if
         else
            write (error_unit, fmt) "Testing:", trim(testsuites(is)%name)
            call run_testsuite(testsuites(is)%collect, error_unit, stat)
         end if
      else
         write (error_unit, fmt) "Available testsuites"
         do is = 1, size(testsuites)
            write (error_unit, fmt) "-", trim(testsuites(is)%name)
         end do
         error stop 1
      end if
   else
      do is = 1, size(testsuites)
         write (error_unit, fmt) "Testing:", trim(testsuites(is)%name)
         call run_testsuite(testsuites(is)%collect, error_unit, stat)
      end do
   end if

   ! Join ducc0's idle FFT workers; left alive at exit they can hang it on Windows
   if (moist_fft_release_threads() /= 0) then
      write (error_unit, "(a)") "Releasing the FFT worker threads failed"
      error stop 1
   end if

   if (stat > 0) then
      write (error_unit, "(i0, 1x, a)") stat, "test(s) failed!"
      error stop 1
   end if

contains

   !> Chunk `chunk` of `nchunk` of the selected suite
   subroutine collect_chunk(testsuite)
      !> Collection of tests
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      type(unittest_type), allocatable :: full(:)

      call testsuites(is)%collect(full)
      testsuite = full(chunk::nchunk)
   end subroutine collect_chunk

end program tester
