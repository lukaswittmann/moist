!> Shared support routines for the unit-test suite; not a test itself
!>
!> Provides:
!>   * `center_at_origin(mol)` - centroid-shift a structure_type
!>   * `get_test_structures(mols, n)` - sample `n` MB16-43 + Heavy28 +
!>                                         Amino20x4 + But14diol + UPU23
!>                                         records (20% each, no replacement)
!>   * `get_test_radii(mol, radii)` - CPCM-table radii
!>   * `get_test_points(mol, points, n)` - `n` deterministic random sampling
!>                                         points inside/near mol's box
!>   * `get_test_cavity_iswig(mol, cavity, error, ...)` - ready-to-use iSwiG surface
!>   * `build_test_cavity(mol, nleb, ctx, ...)` - iSwiG surface on a caller-owned
!>                                         context and COSMO radii
!>   * `build_test_cavity_drop(mol, nleb, ctx, ...)` - DROP surface on a caller-owned
!>                                         context, radius model and level set
!>   * `fill_point_charge_potential(cavity, coupling, qat, mol)` - analytic point-charge
!>                                         potential trace answered on the coupling
!>   * `set_host_potential(coupling, phi)` - answer the potential request directly
!>   * `fill_missing_with_zeros(cavity, coupling)` - zero answers to the
!>                                         derivative outputs
!>   * `submit(coupling, name, values)` - answer the current request or stop
!>   * `copy_potential_adjoint(response, item)`, `copy_density(response, item)`,
!>     `copy_gaussian_amplitude(response, item)` - copy of one response item,
!>                                         unallocated when absent; walks a
!>                                         full pass, so the cursor is rewound
!>   * `stage_point_charge_energy(error, component, cavity, qat, mol, coupling)`
!>                                       - bare-component coupling, energy phase
!>                                         answered with the point-charge trace
!>   * `stage_model_point_charge_energy(error, model, qat, mol, coupling)`
!>                                       - the same for a continuum model
!>   * `get_test_cross(mol)` - five-carbon cross with concave seams
!>   * `get_test_water(mol)` - water molecule in the xz plane, bohr
!>   * `get_test_tetrahedron(mol)` - four carbons around a hollow, branched at the default gates
!>   * `get_test_cube(half, mol)` - argon cube, slightly displaced, as in the cage scans
!>   * `get_test_forward_pair(dz, mol)` - carbon and two oxygens whose branched
!>                                         anchor has two forward-facing points
!>   * `get_test_sibling_gate(mol)` - five atoms with rows behind partly open
!>                                       closer rows of the same anchor
!>   * `check_moist_error(error, err, context)` - moist error -> testdrive failure
!>   * `expect_moist_error(error, err, expected)` - the expected refusal of a
!>                                         `should_fail` test, or no error
!>   * `expect_error(error, err, expected)` - the expected refusal of a `should_fail` test
!>   * `fd2_scalar(fp, fm, h, df, error)` - 2-point central FD formula, fails on a
!>                                         nonfinite derivative
!>   * `fd2_offsets` - the matching stencil offsets, in units of h
!>   * `fd4_scalar(fpp, fp, fm, fmm, h, df, error)` - 4-point central FD formula,
!>                                         fails on a nonfinite derivative
!>   * `fd4_offsets` - the matching stencil offsets, in units of h
!>   * `fd6_scalar(fppp, fpp, fp, fm, fmm, fmmm, h, df, error)` - 6-point central
!>                                         FD formula, fails on a nonfinite derivative
!>   * `fd6_offsets` - the matching stencil offsets, in units of h
!>   * `fd_probe_type` - quantities at a displacement along one direction,
!>                                         one flat vector with a validity mask
!>   * `fd_derivative(probe, h, npoint, deriv, valid, error, samples)` - 2-, 4- or
!>                                         6-point stencil of every probe component,
!>                                         optionally the raw samples
!>   * `fd_compare(error, analytic, numeric, valid, thr_abs, thr_rel, label, index_name)`
!>                                       - masked analytic vs numeric check, first
!>                                         failure in component order; `thr_abs`
!>                                         scalar or one per component
!>   * `rel_deviation(a, b)` - |a - b| / (1 + |b|)
!>   * `fill_legacy_radii(mol, radii, error)` - legacy per-element radius table
!>   * `build_numbering_map(numbering, map)` - persistent grid numbering ->
!>                                             current array index
!>   * `get_uniform_recipe(recipe, overrides, nrad, nang, error, ...)`,
!>     `get_qc_handymod_recipe(recipe, error, ...)` - atomic recipes of the
!>                                         uniform and midpoint HandyMod
!>                                         molecular grids
!>   * `get_becke_recipe(recipe, nrad, radius_factor, degree, error, ...)` -
!>                                         Chebyshev-II x Becke recipe, constant
!>                                         degree, positive-weight rules
!>   * `read_printout(unit, lines, nline)` - lines written to a scratch unit
!>   * `printed_entry(lines, key, value)` - whether a `key ... value` line was printed
!>   * `det_rand(x, state, x_start, x_end)` - deterministic uniform numbers in
!>                                            [x_start, x_end) (default [0, 1))
!>
!> No global Fortran RNG state is touched (self-contained LCG), so the
!> point and structure samplers are safe under parallel test execution
module test_helpers
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite, ieee_value, ieee_quiet_nan
   use moist_cavity_iswig, only: moist_cavity_iswig_parameters_type
   use, intrinsic :: iso_fortran_env, only: error_unit, int64
   use mctc_env, only: wp
   use mctc_io, only: structure_type, new
   use mctc_io_constants, only: pi
   use mctc_io_convert, only: aatoau
   use mctc_env_error, only: moist_error_type => error_type, fatal_error
   use mstore, only: get_structure
   use mstore_data_record, only: record_type
   use mstore_mb16_43, only: get_mb16_43_records
   use mstore_heavy28, only: get_heavy28_records
   use mstore_amino20x4, only: get_amino20x4_records
   use mstore_but14diol, only: get_but14diol_records
   use mstore_upu23, only: get_upu23_records
   use moist_cavity_type, only: cavity_type
   use moist_channels_fields, only: field_query_type
   use moist_model_continuum_component_type, only: model_continuum_component_type
   use moist_model_continuum, only: model_continuum_type
   use moist_cavity_iswig, only: cavity_type_iswig, new_cavity_iswig
   use moist_cavity_drop, only: cavity_type_drop, new_cavity_drop
   use moist_cavity_drop_lsf_base, only: moist_cavity_drop_lsf_type
   use moist_cavity_drop_parameters, only: moist_cavity_drop_parameters_type
   use moist_context, only: moist_context_type, new_context
   use moist_radii, only: default_cpcm_radii, radius_type, new_radii_custom_atoms, &
                          radius_type_static, new_cosmo_radii
   use moist_channels_coupling, only: coupling_type, coupling_view_type, &
      & point_potential_request_type, gaussian_potential_request_type, nuclear_charge_request_type, &
      & moist_phase_energy, &
      & moist_phase_gradient, coupling_arm, coupling_make_view, coupling_close_view, &
      & coupling_check_mandatory
   use moist_channels_response, only: response_type, potential_adjoint_response_type, &
                                      density_response_type, gaussian_amplitude_response_type
   use moist_data_radii_legacy, only: get_radius_func
   use moist_math_grid_3d_cartesian, only: moist_math_grid_3d_cartesian_type, new_cartesian_gaussian_grid
   use moist_math_grid_angular_lebedev, only: lebedev_order_from_num, lebedev_degree_table
   use moist_math_grid_radial_rule, only: moist_math_grid_radial_rule_type, &
      & moist_math_grid_radial_rule_chebyshev2_type, new_chebyshev2_rule, &
      & moist_math_grid_radial_rule_midpoint_type, new_midpoint_rule
   use moist_math_grid_radial_mapping, only: moist_math_grid_radial_mapping_type, &
      & moist_math_grid_radial_mapping_becke_type, new_becke_mapping, &
      & moist_math_grid_radial_mapping_handymod_type, new_handymod_mapping
   use moist_math_grid_angular_grid, only: moist_math_grid_angular_generator_lebedev_type, &
      & new_lebedev_generator
   use moist_math_grid_atomic_recipe, only: moist_math_grid_atomic_shell_type, &
      & moist_math_grid_atomic_shell_constant_type, new_constant_shell_policy, &
      & moist_math_grid_atomic_shell_arc_type, new_arc_shell_policy, &
      & moist_math_grid_atomic_recipe_type, moist_math_grid_atomic_recipe_override_type
   use testdrive, only: error_type, check, test_failed
   use moist_utils_format, only: to_string
   implicit none(type, external)
   private

   public :: component_view, submit, read_fixture_moments
   public :: copy_potential_adjoint, copy_density, copy_gaussian_amplitude
   public :: center_at_origin
   public :: get_test_structures
   public :: get_test_radii
   public :: get_test_points
   public :: get_test_cavity_iswig
   public :: build_test_cavity
   public :: build_test_cavity_drop
   public :: fill_point_charge_potential
   public :: fill_point_charge_field
   public :: point_charge_potential, point_charge_field
   public :: set_host_potential
   public :: fill_missing_with_zeros
   public :: stage_point_charge_energy
   public :: stage_model_point_charge_energy
   public :: get_test_cross, get_test_tetrahedron, get_test_cube, nudge_structure, get_test_forward_pair, get_test_sibling_gate
   public :: get_test_water
   public :: read_printout, printed_entry
   public :: fd2_scalar
   public :: fd2_offsets
   public :: fd4_scalar
   public :: fd4_offsets
   public :: fd6_scalar
   public :: fd6_offsets
   public :: fd_probe_type
   public :: fd_derivative
   public :: fd_compare
   public :: rel_deviation
   public :: check_moist_error, expect_error
   public :: expect_moist_error
   public :: fill_legacy_radii
   public :: build_numbering_map
   public :: cavity_xi0
   public :: get_uniform_recipe
   public :: get_becke_recipe
   public :: get_qc_handymod_recipe

   !> Default n for get_test_structures (must be a multiple of 5)
   integer, parameter :: default_n_structures = 5
   !> Default n for get_test_points
   integer, parameter :: default_n_points = 7
   !> Default Lebedev order for get_test_cavity_iswig
   integer, parameter :: default_nleb = 26

   !> Stencil offsets, in units of h, matching `fd2_scalar`'s argument order
   real(wp), parameter :: fd2_offsets(2) = [1.0_wp, -1.0_wp]
   !> Stencil offsets, in units of h, matching `fd4_scalar`'s argument order
   real(wp), parameter :: fd4_offsets(4) = [2.0_wp, 1.0_wp, -1.0_wp, -2.0_wp]
   !> Stencil offsets, in units of h, matching `fd6_scalar`'s argument order
   real(wp), parameter :: fd6_offsets(6) = [3.0_wp, 2.0_wp, 1.0_wp, -1.0_wp, -2.0_wp, -3.0_wp]

   !> Quantities sampled at a displacement along one direction
   type, abstract :: fd_probe_type
   contains
      !> Every quantity at one displacement
      procedure(fd_sample), deferred :: sample
   end type fd_probe_type

   !> Sampling interface of [[fd_probe_type]]
   abstract interface
      !> Every quantity at displacement `t`
      !>
      !> @param[in,out] self   probe, moved to `t`
      !> @param[in]     t      displacement along the probe's direction
      !> @param[out]    vals   one value per component
      !> @param[out]    valid  component present at `t`; others are never compared
      !> @param[out]    error  test failure, set if the sample cannot be taken
      subroutine fd_sample(self, t, vals, valid, error)
         import :: fd_probe_type, wp, error_type
         implicit none(type, external)
         !> Probe
         class(fd_probe_type), intent(inout) :: self
         !> Displacement
         real(wp), intent(in) :: t
         !> Values
         real(wp), intent(out) :: vals(:)
         !> Validity mask
         logical, intent(out) :: valid(:)
         !> Test failure
         type(error_type), allocatable, intent(out) :: error
      end subroutine fd_sample
   end interface

   !> The 5 mstore collections that get_test_structures samples from
   integer, parameter :: n_datasets = 5
   character(len=*), parameter :: datasets(n_datasets) = [character(len=10):: &
                                                          "MB16-43", "Heavy28", "Amino20x4", "But14diol", "UPU23"]

   !> Masked analytic vs numeric check, absolute threshold scalar or per component
   interface fd_compare
      module procedure fd_compare_scalar, fd_compare_each
   end interface fd_compare

   !> Answer one output of the current request, failing immediately on a native error
   interface submit
      module procedure submit_1, submit_2, submit_3
   end interface submit

   !> Deterministic uniform pseudo-random numbers in [x_start, x_end) (default [0, 1))
   interface det_rand
      module procedure det_rand_0, det_rand_1, det_rand_2, det_rand_3, det_rand_4
   end interface det_rand

   public :: get_cartesian_gaussian_grid
   public :: det_rand

contains

   !> Configure and update a Cartesian Gaussian test grid about zero
   !>
   !> @param[in,out] grid Test grid
   !> @param[in] nx X point count
   !> @param[in] ny Y point count
   !> @param[in] nz Z point count
   !> @param[in] dr Spacing, bohr
   !> @param[out] error Configuration or update failure
   subroutine get_cartesian_gaussian_grid(grid, nx, ny, nz, dr, error)
      !> Test grid
      type(moist_math_grid_3d_cartesian_type), intent(inout) :: grid
      !> X point count
      integer, intent(in) :: nx
      !> Y point count
      integer, intent(in) :: ny
      !> Z point count
      integer, intent(in) :: nz
      !> Spacing
      real(wp), intent(in) :: dr
      !> Configuration or update failure
      type(moist_error_type), allocatable, intent(out) :: error

      type(structure_type) :: mol

      call new_cartesian_gaussian_grid(grid, error, nx, ny, nz, dr, margin=0.0_wp)
      if (allocated(error)) return
      call new(mol, [1], reshape([0.0_wp, 0.0_wp, 0.0_wp], [3, 1]))
      call grid%update(mol, error)
   end subroutine get_cartesian_gaussian_grid

   !* ------------------------ Structure and sampling fixtures ------------------------ *!

   !> Translate `mol` so its arithmetic centroid sits at the origin
   !> Pure positional shift; atomic identities and ordering preserved
   !>
   !> @param[inout] mol  structure whose %xyz is shifted in place
   subroutine center_at_origin(mol)
      !> Structure whose Cartesian coordinates are shifted to put the
      !> arithmetic centroid at the origin
      type(structure_type), intent(inout) :: mol
      real(wp) :: centroid(3)
      integer :: iat

      centroid = 0.0_wp
      do iat = 1, mol%nat
         centroid = centroid + mol%xyz(:, iat)
      end do
      centroid = centroid/real(mol%nat, wp)
      do iat = 1, mol%nat
         mol%xyz(:, iat) = mol%xyz(:, iat) - centroid
      end do
   end subroutine center_at_origin

   !> Populate `structures` with `n` mstore records sampled evenly across
   !> 5 collections (MB16-43, Heavy28, Amino20x4, But14diol, UPU23). Each
   !> collection contributes 20% of the total via Fisher-Yates shuffle on
   !> its record list (no duplicates within a collection). Different `n`
   !> values produce different but reproducible samples; the LCG state is
   !> self-contained
   !>
   !> `n` must be a multiple of 5 and >= 5. Default = 10 (2 per set)
   !>
   !> @param[out] structures  allocated array of mstore-sourced structures
   !> @param[in]  n           optional total count; default 10
   subroutine get_test_structures(structures, n)
      !> Output array of mstore-sourced structures
      type(structure_type), allocatable, intent(out) :: structures(:)
      !> Optional total count (must be multiple of 5)
      integer, optional, intent(in) :: n

      integer :: total, per_set, ids, k
      integer(int64) :: rng
      type(record_type), allocatable :: records(:)
      integer, allocatable :: order(:)

      total = default_n_structures
      if (present(n)) total = n
      if (total < n_datasets .or. mod(total, n_datasets) /= 0) then
         error stop "get_test_structures: n must be a positive multiple of 5"
      end if
      per_set = total/n_datasets

      allocate (structures(total))
      !* LCG seed mixes the total count so different n values yield
      !* different draws while each n is fully reproducible
      rng = int(total, int64)*1009_int64 + 12345_int64

      k = 0
      do ids = 1, n_datasets
         call load_dataset(trim(datasets(ids)), records)
         call shuffle_indices(size(records), rng, order)
         do k = 1, per_set
            call get_structure(structures((ids - 1)*per_set + k), &
                               trim(datasets(ids)), &
                               trim(records(order(k))%id))
         end do
         deallocate (records, order)
      end do
   end subroutine get_test_structures

   !> Return CPCM-table radii for `mol` using the project's standard
   !> `default_cpcm_radii()` model
   !>
   !> @param[in]  mol    structure to look up radii for
   !> @param[out] radii  allocated to size mol%nat; filled with CPCM radii
   subroutine get_test_radii(mol, radii)
      !> Structure whose per-atom radii are to be filled
      type(structure_type), intent(in) :: mol
      !> Allocated on exit to mol%nat; filled with CPCM-table radii
      real(wp), allocatable, intent(out) :: radii(:)
      class(radius_type), allocatable :: model
      type(moist_error_type), allocatable :: err

      model = default_cpcm_radii()
      call model%update(mol, err)
      if (allocated(err)) error stop "get_test_radii: "//trim(err%message)
      allocate (radii, source=model%f0)
   end subroutine get_test_radii

   !> Generate `n` deterministic random sampling points inside and near
   !> `mol`. Points are drawn uniformly from the atom bounding box padded
   !> by +/-2 bohr in each axis; candidates within 0.2 bohr of any nucleus
   !> are rejected. A self-contained 64-bit LCG seeded from mol%nat keeps
   !> results reproducible without touching the global Fortran RNG state,
   !> so the routine is safe under parallel test execution
   !>
   !> @param[in]  mol     structure used to anchor the bounding box
   !> @param[out] points  (3, n) allocatable array of sampling points
   !> @param[in]  n       optional point count; default 12
   subroutine get_test_points(mol, points, n)
      !> Structure used to seed the bounding-box random sampler
      type(structure_type), intent(in) :: mol
      !> Allocated on exit to (3, n); filled with sampling points
      real(wp), allocatable, intent(out) :: points(:, :)
      !> Optional point count; default `default_n_points`
      integer, optional, intent(in) :: n

      real(wp), parameter :: pad = 2.0_wp
      real(wp), parameter :: min_dist = 2.0e-1_wp
      integer, parameter :: max_attempts = 10000

      integer :: total
      integer(int64) :: rng
      real(wp) :: box_min(3), box_max(3), span(3), cand(3), u
      integer :: ax, attempt, accepted

      total = default_n_points
      if (present(n)) total = n
      if (total < 1) error stop "get_test_points: n must be >= 1"
      if (mol%nat < 1) error stop "get_test_points: empty mol"

      do ax = 1, 3
         box_min(ax) = minval(mol%xyz(ax, :)) - pad
         box_max(ax) = maxval(mol%xyz(ax, :)) + pad
      end do
      span = box_max - box_min

      allocate (points(3, total))
      rng = int(mol%nat, int64)* 97_int64 + 12345_int64
      accepted = 0
      do attempt = 1, max_attempts
         do ax = 1, 3
            rng = rng*6364136223846793005_int64 + 1442695040888963407_int64
            u = real(ishft(rng, -33), wp)/real(2_int64**31, wp)
            cand(ax) = box_min(ax) + u*span(ax)
         end do
         if (.not. far_from_all_atoms(cand, mol%xyz, min_dist)) cycle
         accepted = accepted + 1
         points(:, accepted) = cand
         if (accepted == total) return
      end do
      error stop "get_test_points: not enough valid points"
   end subroutine get_test_points

   !* -------------------------------- Cavity fixtures -------------------------------- *!

   !> Build an iSwiG surface for `mol`
   !>
   !> @param[in]  mol           Structure to wrap
   !> @param[out] cavity        Constructed iSwiG cavity
   !> @param[out] error         Error handling
   !> @param[in]  nleb          Lebedev order; default `default_nleb`
   !> @param[in]  radius_model  Radius model; default CPCM-table per-atom radii
   !> @param[in]  cut_f         Switching-factor cutoff; cavity default if absent
   subroutine get_test_cavity_iswig(mol, cavity, error, nleb, radius_model, cut_f)
      !> Structure to wrap
      type(structure_type), intent(in) :: mol
      !> Constructed iSwiG cavity
      type(cavity_type_iswig), intent(out) :: cavity
      !> Error handling
      type(moist_error_type), allocatable, intent(out) :: error
      !> Optional Lebedev order
      integer, intent(in), optional :: nleb
      !> Optional radius model; CPCM-table per-atom radii if absent
      class(radius_type), intent(in), optional :: radius_model
      !> Optional switching-factor cutoff;  grid points with `f <= cut_f` are
      !> dropped at construction. Raise it to keep only the exposed surface
      real(wp), intent(in), optional :: cut_f

      !> Resolved constructor parameters
      type(moist_cavity_iswig_parameters_type) :: param

      !> Per-atom radii of the default model
      real(wp), allocatable :: radii(:)
      !> Default radius model, built only when none was supplied
      class(radius_type), allocatable :: default_model
      !> Resolved Lebedev order
      integer :: num_leb
      !> Run context
      type(moist_context_type), pointer :: ctx

      num_leb = default_nleb
      if (present(nleb)) num_leb = nleb

      param%num_leb = num_leb
      if (present(cut_f)) param%cut_f = cut_f

      allocate (ctx)
      call new_context(ctx, nthreads=0)
      if (present(radius_model)) then
         call new_cavity_iswig( &
            self=cavity, &
            ctx=ctx, &
            radius_model=radius_model, &
            error=error, &
            param=param)
      else
         call get_test_radii(mol, radii)
         call new_radii_custom_atoms(radii, default_model, error)
         if (allocated(error)) return
         call new_cavity_iswig( &
            self=cavity, &
            ctx=ctx, &
            radius_model=default_model, &
            error=error, &
            param=param)
      end if
      if (allocated(error)) return

      call cavity%update(mol, error=error)
   end subroutine get_test_cavity_iswig

   !> Build a COSMO-radii iSwiG test cavity for a given molecule and Lebedev
   !> grid size
   !>
   !> Unlike `get_test_cavity_iswig`, the run context is created and owned by
   !> the caller so that it outlives the cavity borrowing it, so several
   !> cavities can share one context, and so the same context can be handed to
   !> a solvation-model component
   !>
   !> @param[in]  mol          Molecular structure
   !> @param[in]  nleb         Lebedev grid size
   !> @param[in]  ctx          Run context owned by the caller, borrowed by the cavity
   !> @param[out] radius_model Radius model storage
   !> @param[out] cavity       Constructed cavity
   !> @param[out] error        Error handling
   subroutine build_test_cavity(mol, nleb, ctx, radius_model, cavity, error)

      !> Molecular structure
      type(structure_type), intent(in) :: mol

      !> Lebedev grid size
      integer, intent(in) :: nleb

      !> Run context owned by the caller, borrowed by the cavity
      type(moist_context_type), intent(in), target :: ctx

      !> Radius model storage
      type(radius_type_static), intent(out) :: radius_model

      !> Constructed cavity
      type(cavity_type_iswig), intent(out) :: cavity

      !> Error handling
      type(moist_error_type), allocatable, intent(out) :: error

      call new_cosmo_radii(radius_model)
      call new_cavity_iswig(cavity, radius_model=radius_model, error=error, &
                            param=moist_cavity_iswig_parameters_type(num_leb=nleb), ctx=ctx)
      if (allocated(error)) return

      call cavity%update(mol, error=error)

   end subroutine build_test_cavity

   !> Build a DROP test cavity for a given molecule, radius model, level set and
   !> Lebedev grid size
   !>
   !> Like `build_test_cavity`, the run context is created and owned by the
   !> caller so that it outlives the cavity borrowing it; the radius model and
   !> the level set are copied by the cavity, and `nleb` overrides the Lebedev
   !> size of `param`
   !>
   !> @param[in]  mol          Molecular structure
   !> @param[in]  nleb         Lebedev grid size
   !> @param[in]  ctx          Run context owned by the caller, borrowed by the cavity
   !> @param[in]  radius_model Radius model
   !> @param[in]  lsf_model    Level set function
   !> @param[out] cavity       Constructed cavity
   !> @param[out] error        Error handling
   !> @param[in]  param        DROP settings, compiled defaults if omitted
   subroutine build_test_cavity_drop(mol, nleb, ctx, radius_model, lsf_model, cavity, error, param)

      !> Molecular structure
      type(structure_type), intent(in) :: mol

      !> Lebedev grid size
      integer, intent(in) :: nleb

      !> Run context owned by the caller, borrowed by the cavity
      type(moist_context_type), intent(in), target :: ctx

      !> Radius model
      class(radius_type), intent(in) :: radius_model

      !> Level set function
      class(moist_cavity_drop_lsf_type), intent(in) :: lsf_model

      !> Constructed cavity
      type(cavity_type_drop), intent(out) :: cavity

      !> Error handling
      type(moist_error_type), allocatable, intent(out) :: error

      !> DROP settings, compiled defaults if omitted
      type(moist_cavity_drop_parameters_type), intent(in), optional :: param

      type(moist_cavity_drop_parameters_type) :: drop_param

      call drop_param%init_defaults()
      if (present(param)) drop_param = param
      drop_param%num_leb = nleb
      call new_cavity_drop(cavity, radius_model=radius_model, lsf_model=lsf_model, error=error, &
         param=drop_param, ctx=ctx)
      if (allocated(error)) return

      call cavity%update(mol, error=error)

   end subroutine build_test_cavity_drop

   !* ----------------------------- Point-charge coupling ----------------------------- *!

   !> Point-charge potential trace on the cavity grid, answered on the
   !> coupling's potential requests
   !>
   !> Fills the Coulomb potential of the point charges `qat` at the atom
   !> positions of `mol`, evaluated on the cavity grid the coupling was
   !> prepared with, and answers every potential request the host walk
   !> visits with it. A Gaussian request receives the potential a Gaussian
   !> probe of width `xi0` sees,
   !>
   !>    phi(i) = sum_j q_j erf(xi_i |r_i - R_j|) / |r_i - R_j|
   !>
   !> a point request the bare `sum_j q_j / |r_i - R_j|`. Only the potential
   !> is answered; every other output of `coupling` is left as is. One full
   !> pass: call it again after every `prepare_energy`
   !>
   !> @param[in]    cavity   Cavity the coupling was prepared with
   !> @param[inout] coupling Coupling whose potential requests are answered
   !> @param[in]    qat      Atomic point charges (nat)
   !> @param[in]    mol      Structure supplying the atom positions
   subroutine fill_point_charge_potential(cavity, coupling, qat, mol)

      !> Cavity the coupling was prepared with
      class(cavity_type), intent(in) :: cavity

      !> Coupling whose potential requests are answered
      type(coupling_type), intent(inout), target :: coupling

      !> Atomic point charges
      real(wp), intent(in) :: qat(:)

      !> Structure supplying the atom positions
      type(structure_type), intent(in) :: mol

      do while (coupling%next())
         select type (request => coupling%request())
         type is (gaussian_potential_request_type)
            call submit(coupling, "phi", point_charge_potential(cavity, qat, mol, .true.))
         type is (point_potential_request_type)
            call submit(coupling, "phi", point_charge_potential(cavity, qat, mol, .false.))
         end select
      end do

   end subroutine fill_point_charge_potential

   !> Coulomb potential of point charges on the cavity grid, bare or Gaussian-probed
   !>
   !> @param[in] cavity   Cavity supplying the grid and, when probed, the widths
   !> @param[in] qat      Atomic point charges (nat)
   !> @param[in] mol      Structure supplying the atom positions
   !> @param[in] gaussian Whether to screen with the cavity's `xi0`
   function point_charge_potential(cavity, qat, mol, gaussian) result(phi)
      class(cavity_type), intent(in) :: cavity
      real(wp), intent(in) :: qat(:)
      type(structure_type), intent(in) :: mol
      logical, intent(in) :: gaussian
      !> Potential trace on the grid
      real(wp), allocatable :: phi(:)
      !> Grid point and atom indices
      integer :: i, j
      !> Separation vector and its length
      real(wp) :: r_vec(3), r_dist
      !> Gaussian widths of the cavity, read by name
      real(wp), allocatable :: xi0(:)
      !> Separation below which the singular self-term is skipped
      real(wp), parameter :: min_dist = 1.0e-10_wp

      if (gaussian) xi0 = cavity_xi0(cavity)
      allocate (phi(cavity%ngrid), source=0.0_wp)
      do i = 1, cavity%ngrid
         do j = 1, mol%nat
            r_vec(:) = cavity%xyz(:, i) - mol%xyz(:, j)
            r_dist = sqrt(sum(r_vec**2))
            if (gaussian) then
               if (r_dist < min_dist) then
                  phi(i) = phi(i) + qat(j)*2.0_wp*xi0(i)/sqrt(pi)
                  cycle
               end if
               phi(i) = phi(i) + qat(j)*erf(xi0(i)*r_dist)/r_dist
            else
               if (r_dist < min_dist) cycle
               phi(i) = phi(i) + qat(j)/r_dist
            end if
         end do
      end do
   end function point_charge_potential

   !> Raw point-charge potential derivatives on the cavity grid, answered on
   !> the coupling's potential requests
   !>
   !> The raw derivatives of the potential `fill_point_charge_potential`
   !> answers, evaluated on the cavity grid: the gradient with respect to the
   !> grid point,
   !>
   !>    dphi_dr(:, i) = - sum_j qat_j (r_i - R_j) / |r_i - R_j|^3
   !>
   !> screened by `erf(x) - 2 x exp(-x^2)/sqrt(pi)`, `x = xi_i |r_i - R_j|`,
   !> for a Gaussian request, and then also the width derivative
   !> `dphi_dxi(i) = sum_j qat_j 2 exp(-x^2)/sqrt(pi)`. The Hessian and
   !> Gaussian mixed derivative are also answered:
   !>
   !>    d2phi_dr2 = q [(3 S/r^5 - 4 xi^3 exp(-x^2)/(sqrt(pi) r^2)) dd^T
   !>                  - S I/r^3]
   !>    d2phi_dr_dxi = -4 q xi^2 exp(-x^2) d/sqrt(pi)
   !>
   !> where `d = r - R` and `S = erf(x) - 2 x exp(-x^2)/sqrt(pi)`.
   !> At exact coincidence the Gaussian Hessian is
   !> `-4 q xi^3 I/(3 sqrt(pi))`; the bare singular term is skipped.
   !> The surface charge
   !> is not folded in: the component contracts the raw derivatives itself,
   !> and the FD gradient tests pin the result. Sign: `grad_r (1/|r - R|) =
   !> -(r - R)/|r - R|^3`, so the gradient points from the grid point towards
   !> a positive charge. Only the derivatives are answered, on every
   !> potential request the host walk visits, and `qat` as the host's
   !> `nuclear_charges`; every other output is left as is
   !> Call it after every `prepare_gradient` (or `prepare_response` of a
   !> field-dependent cavity), and after `fill_missing_with_zeros` if both
   !> are used
   !>
   !> @param[in]    cavity   Cavity the coupling was prepared with
   !> @param[inout] coupling Coupling whose position weight request is answered
   !> @param[in]    qat      Atomic point charges (nat)
   !> @param[in]    mol      Structure supplying the atom positions
   subroutine fill_point_charge_field(cavity, coupling, qat, mol)

      !> Cavity the coupling was prepared with
      class(cavity_type), intent(in) :: cavity

      !> Coupling whose derivative outputs are answered
      type(coupling_type), intent(inout), target :: coupling

      !> Atomic point charges
      real(wp), intent(in) :: qat(:)

      !> Structure supplying the atom positions
      type(structure_type), intent(in) :: mol

      !> Raw derivatives on the grid
      real(wp), allocatable :: w_xyz(:, :), w_xi(:), h_xyz(:, :, :), h_xi(:, :)

      do while (coupling%next())
         select type (request => coupling%request())
         type is (gaussian_potential_request_type)
            call point_charge_field(cavity, qat, mol, .true., w_xyz, w_xi, h_xyz, h_xi)
            call submit(coupling, "dphi_dr", w_xyz)
            call submit(coupling, "dphi_dxi", w_xi)
            call submit(coupling, "d2phi_dr2", h_xyz)
            call submit(coupling, "d2phi_dr_dxi", h_xi)
         type is (point_potential_request_type)
            call point_charge_field(cavity, qat, mol, .false., w_xyz, w_xi, h_xyz, h_xi)
            call submit(coupling, "dphi_dr", w_xyz)
            call submit(coupling, "d2phi_dr2", h_xyz)
         type is (nuclear_charge_request_type)
            call submit(coupling, "z", qat)
         end select
      end do

   end subroutine fill_point_charge_field

   !> Raw derivatives of the point-charge potential on the cavity grid
   !>
   !> @param[in]  cavity   Cavity supplying the grid and, when probed, the widths
   !> @param[in]  qat      Atomic point charges (nat)
   !> @param[in]  mol      Structure supplying the atom positions
   !> @param[in]  gaussian Whether to screen with the cavity's `xi0`
   !> @param[out] w_xyz    dphi/dr (3, ngrid)
   !> @param[out] w_xi     dphi/dxi (ngrid), zero for the bare potential
   !> @param[out] h_xyz    d2phi/dr2 (3, 3, ngrid)
   !> @param[out] h_xi     d2phi/dr dxi (3, ngrid), zero for bare potential
   subroutine point_charge_field(cavity, qat, mol, gaussian, w_xyz, w_xi, h_xyz, h_xi)
      class(cavity_type), intent(in) :: cavity
      real(wp), intent(in) :: qat(:)
      type(structure_type), intent(in) :: mol
      logical, intent(in) :: gaussian
      real(wp), allocatable, intent(out) :: w_xyz(:, :), w_xi(:)
      real(wp), allocatable, intent(out) :: h_xyz(:, :, :), h_xi(:, :)
      !> Grid point and atom indices
      integer :: i, j
      !> Separation vector, its length, and the potential gradient
      real(wp) :: r_vec(3), r_dist, x, screening, decay, width, invr3, invr5
      integer :: axis
      !> Gaussian widths of the cavity, read by name
      real(wp), allocatable :: xi0(:)
      !> Separation below which the singular self-term is skipped
      real(wp), parameter :: min_dist = 1.0e-10_wp

      if (gaussian) xi0 = cavity_xi0(cavity)
      allocate (w_xyz(3, cavity%ngrid), w_xi(cavity%ngrid), &
                h_xyz(3, 3, cavity%ngrid), h_xi(3, cavity%ngrid))
      w_xyz = 0.0_wp
      w_xi = 0.0_wp
      h_xyz = 0.0_wp
      h_xi = 0.0_wp
      do i = 1, cavity%ngrid
         do j = 1, mol%nat
            r_vec(:) = cavity%xyz(:, i) - mol%xyz(:, j)
            r_dist = sqrt(sum(r_vec**2))
            if (r_dist < min_dist) then
               if (gaussian) then
                  width = xi0(i)
                  w_xi(i) = w_xi(i) + 2.0_wp*qat(j)/sqrt(pi)
                  do axis = 1, 3
                     h_xyz(axis, axis, i) = h_xyz(axis, axis, i) &
                                            - 4.0_wp*qat(j)*width**3/(3.0_wp*sqrt(pi))
                  end do
               end if
               cycle
            end if
            screening = 1.0_wp
            decay = 0.0_wp
            width = 0.0_wp
            if (gaussian) then
               width = xi0(i)
               x = width*r_dist
               decay = exp(-x*x)/sqrt(pi)
               screening = erf(x) - 2.0_wp*x*decay
               w_xi(i) = w_xi(i) + qat(j)*2.0_wp*decay
               h_xi(:, i) = h_xi(:, i) - 4.0_wp*qat(j)*width**2*decay*r_vec
            end if
            invr3 = 1.0_wp/r_dist**3
            invr5 = invr3/r_dist**2
            w_xyz(:, i) = w_xyz(:, i) - qat(j)*screening*invr3*r_vec
            do axis = 1, 3
               h_xyz(:, axis, i) = h_xyz(:, axis, i) + qat(j)* &
                                   (3.0_wp*screening*invr5 - 4.0_wp*width**3*decay/r_dist**2)* &
                                   r_vec*r_vec(axis)
               h_xyz(axis, axis, i) = h_xyz(axis, axis, i) - qat(j)*screening*invr3
            end do
         end do
      end do
   end subroutine point_charge_field

   !> Answer the potential request of `coupling` with a host-computed array
   !>
   !> For tests whose potential is not the point-charge trace; answers every
   !> potential request the host walk visits and stops on a refused answer
   !>
   !> @param[inout] coupling Coupling whose potential request is answered
   !> @param[in]    phi      Potential at the cavity grid points (ngrid)
   subroutine set_host_potential(coupling, phi)

      !> Coupling whose potential request is answered
      type(coupling_type), intent(inout), target :: coupling

      !> Potential at the cavity grid points
      real(wp), intent(in) :: phi(:)

      do while (coupling%next())
         select type (request => coupling%request())
         type is (gaussian_potential_request_type)
            call submit(coupling, "phi", phi)
         type is (point_potential_request_type)
            call submit(coupling, "phi", phi)
         end select
      end do

   end subroutine set_host_potential

   !> Answer the derivative outputs of every potential request the host walk
   !> visits with zeros
   !>
   !> For tests whose subject is not the host quantity in question: a host
   !> whose potential is a fixed array has no surface response and supplies
   !> zero weights. Answering (rather than skipping) also satisfies the
   !> mandatory requests of the phase. The potential and the Gaussian moments
   !> are left missing: zeros there would hide a missing fixture. So is the
   !> surface position weight in the gradient phase: there it is the total
   !> `q_i grad phi(r_i)`, never zero for a point-charge potential, and a
   !> forgotten `fill_point_charge_field` must fail by name rather than pass
   !> a silently wrong gradient (the forward-versus-reverse tests would not
   !> notice)
   !>
   !> @param[in]    cavity   Cavity the coupling was prepared with
   !> @param[inout] coupling Staged coupling
   subroutine fill_missing_with_zeros(cavity, coupling)
      !> Cavity the coupling was prepared with
      class(cavity_type), intent(in) :: cavity
      !> Staged coupling
      type(coupling_type), intent(inout), target :: coupling
      !> Scoped view, only to learn the staged phase
      type(coupling_view_type) :: view
      !> Staged phase
      integer :: phase
      call coupling_make_view(coupling, 0, view)
      phase = view%phase
      call coupling_close_view(coupling)
      if (phase == moist_phase_gradient) return
      do while (coupling%next())
         select type (request => coupling%request())
         type is (gaussian_potential_request_type)
            call submit(coupling, "dphi_dr", spread(spread(0.0_wp, 1, 3), 2, cavity%ngrid))
            call submit(coupling, "dphi_dxi", spread(0.0_wp, 1, cavity%ngrid))
            call submit(coupling, "d2phi_dr2", spread(spread(spread(0.0_wp, 1, 3), 2, 3), 3, cavity%ngrid))
            call submit(coupling, "d2phi_dr_dxi", spread(spread(0.0_wp, 1, 3), 2, cavity%ngrid))
         type is (point_potential_request_type)
            call submit(coupling, "dphi_dr", spread(spread(0.0_wp, 1, 3), 2, cavity%ngrid))
            call submit(coupling, "d2phi_dr2", spread(spread(spread(0.0_wp, 1, 3), 2, 3), 3, cavity%ngrid))
         end select
      end do
   end subroutine fill_missing_with_zeros

   !> Build a bare component's coupling and answer its energy phase with the
   !> point-charge potential of `qat`
   !>
   !> `new_coupling`, `prepare_energy` and both point-charge raw potential
   !> and derivative answers in
   !> one call. A later SCF iteration, or a cavity rebuilt in place, is staged
   !> by calling `prepare_energy` and `fill_point_charge_potential` again on
   !> the same coupling (the coupling is created once per component and
   !> survives updates). Library errors become testdrive failures
   !>
   !> @param[out]   error     testdrive failure
   !> @param[inout] component Component whose requests the coupling declares
   !> @param[in]    cavity    Updated cavity the component was updated on
   !> @param[in]    qat       Atomic point charges (nat)
   !> @param[in]    mol       Structure supplying the atom positions
   !> @param[out]   coupling  Coupling built and staged for the energy phase
   subroutine stage_point_charge_energy(error, component, cavity, qat, mol, coupling)

      !> testdrive failure
      type(error_type), allocatable, intent(out) :: error

      !> Component whose requests the coupling declares
      class(model_continuum_component_type), intent(inout) :: component

      !> Updated cavity
      class(cavity_type), intent(in) :: cavity

      !> Atomic point charges
      real(wp), intent(in) :: qat(:)

      !> Structure supplying the atom positions
      type(structure_type), intent(in) :: mol

      !> Coupling built and staged for the energy phase
      type(coupling_type), intent(out), target :: coupling

      !> moist error
      type(moist_error_type), allocatable :: err

      call component%new_coupling(cavity, coupling, err)
      if (allocated(err)) then
         call test_failed(error, "coupling setup failed: "//err%message)
         return
      end if
      call component%prepare_energy(cavity, coupling, err)
      if (allocated(err)) then
         call test_failed(error, "energy-phase staging failed: "//err%message)
         return
      end if
      call fill_point_charge_potential(cavity, coupling, qat, mol)
      call fill_point_charge_field(cavity, coupling, qat, mol)

   end subroutine stage_point_charge_energy

   !> Build a continuum model's coupling and answer its energy phase with the
   !> point-charge potential of `qat`
   !>
   !> The model-level counterpart of `stage_point_charge_energy`; the model
   !> must have been updated
   !>
   !> @param[out]   error    testdrive failure
   !> @param[inout] model    Updated continuum model
   !> @param[in]    qat      Atomic point charges (nat)
   !> @param[in]    mol      Structure supplying the atom positions
   !> @param[out]   coupling Coupling built and staged for the energy phase
   subroutine stage_model_point_charge_energy(error, model, qat, mol, coupling)

      !> testdrive failure
      type(error_type), allocatable, intent(out) :: error

      !> Updated continuum model
      class(model_continuum_type), intent(inout), target :: model

      !> Atomic point charges
      real(wp), intent(in) :: qat(:)

      !> Structure supplying the atom positions
      type(structure_type), intent(in) :: mol

      !> Coupling built and staged for the energy phase
      type(coupling_type), pointer, intent(out) :: coupling

      !> moist error
      type(moist_error_type), allocatable :: err

      !> Borrowed model cavity
      class(cavity_type), pointer :: model_cavity

      call model%new_coupling(coupling, err)
      if (allocated(err)) then
         call test_failed(error, "coupling setup failed: "//err%message)
         return
      end if
      call model%prepare_energy(coupling, err)
      if (allocated(err)) then
         call test_failed(error, "energy-phase staging failed: "//err%message)
         return
      end if
      model_cavity => model%cavity
      call fill_point_charge_potential(model_cavity, coupling, qat, mol)
      call fill_point_charge_field(model_cavity, coupling, qat, mol)

   end subroutine stage_model_point_charge_energy

   !> Gaussian widths `xi0` of a cavity, read through its field declaration
   !>
   !> A Gaussian potential request on a cavity without widths is an
   !> error, so it stops rather than silently probing with zero widths
   !>
   !> @param[in] cavity Cavity the coupling was prepared with
   function cavity_xi0(cavity) result(xi0)
      !> Cavity the coupling was prepared with
      class(cavity_type), intent(in) :: cavity
      !> Gaussian widths (ngrid)
      real(wp), allocatable :: xi0(:)
      !> Field walker in fetch mode
      type(field_query_type) :: query

      call query%fetch("xi0")
      call cavity%list_fields(query)
      if (.not. query%found) error stop "test helper: the cavity publishes no xi0 field"
      xi0 = query%rvals
   end function cavity_xi0

   !* ------------------------- Geometry and numeric utilities ------------------------ *!

   !> Water molecule in the xz plane, bohr
   !>
   !> @param[out] mol  water molecule
   subroutine get_test_water(mol)
      !> Water molecule
      type(structure_type), intent(out) :: mol
      call new(mol, [8, 1, 1], reshape([0.0_wp, 0.0_wp, 0.12_wp, 1.43_wp, 0.0_wp, -0.98_wp, &
         & -1.43_wp, 0.0_wp, -0.98_wp], [3, 3]))
   end subroutine get_test_water

   !> Five-carbon cross, converted to bohr
   !>
   !> @param[out] mol  Five-carbon cross structure, coordinates in bohr
   subroutine get_test_cross(mol)
      !> Resulting structure; coordinates in bohr
      type(structure_type), intent(out) :: mol

      call new(mol, [6, 6, 6, 6, 6], reshape([ &
                                             0.00_wp, 4.21_wp, 0.00_wp, &
                                             0.00_wp, 0.00_wp, 4.22_wp, &
                                             0.00_wp, -4.18_wp, 0.00_wp, &
                                             0.00_wp, 0.00_wp, -4.15_wp, &
                                             0.02_wp, 0.10_wp, -0.20_wp], &
                                             [3, 5])*aatoau)
   end subroutine get_test_cross

   !> Four carbons on alternate corners of a cube, skewed off its symmetry
   !>
   !> - the spheres leave a hollow at the centre; anchors facing it keep a
   !>   partly open closest point and an open one on the hollow's wall behind it
   !> - same geometry as the Python `branching_tetrahedron` fixture
   !>
   !> @param[out] mol  Tetrahedron structure, coordinates in bohr
   subroutine get_test_tetrahedron(mol)
      !> Resulting structure; coordinates in bohr
      type(structure_type), intent(out) :: mol

      call new(mol, [6, 6, 6, 6], reshape([ &
                                          2.60_wp, 2.63_wp, 2.58_wp, &
                                          2.64_wp, -2.60_wp, -2.59_wp, &
                                          -2.61_wp, 2.57_wp, -2.60_wp, &
                                          -2.58_wp, -2.59_wp, 2.63_wp], [3, 4]))
   end subroutine get_test_tetrahedron

   !> Eight argon atoms on the corners of a cube, nudged off the cube symmetry
   !>
   !> @param[in]  half Half edge (bohr)
   !> @param[out] mol  Cube structure, coordinates in bohr
   subroutine get_test_cube(half, mol)
      !> Half edge
      real(wp), intent(in) :: half
      !> Resulting structure
      type(structure_type), intent(out) :: mol

      real(wp) :: xyz(3, 8)
      integer :: i, j, k, n

      n = 0
      do i = -1, 1, 2
         do j = -1, 1, 2
            do k = -1, 1, 2
               n = n + 1
               xyz(:, n) = half*real([i, j, k], wp)
            end do
         end do
      end do
      call new(mol, [(18, n=1, 8)], xyz)
      call nudge_structure(mol, 1.0e-3_wp)
   end subroutine get_test_cube

   !> Carbon with two oxygens in front of it, mirror-symmetric in `z` for `dz = 0`
   !>
   !> - with SvdW `blend_k = 2`, `blend_3b = 3` and default switches the carbon
   !>   anchor on the 2-fold axis has two points, mirror images in `z`, both
   !>   facing forward (cosine about 0.55) and clear of the oxygen spheres
   !> - `dz` lifts the second oxygen out of the plane and tilts the shares
   !>
   !> @param[in]  dz  Out-of-plane shift of the second oxygen (bohr)
   !> @param[out] mol Structure, coordinates in bohr
   subroutine get_test_forward_pair(dz, mol)
      !> Out-of-plane shift
      real(wp), intent(in) :: dz
      !> Resulting structure
      type(structure_type), intent(out) :: mol

      call new(mol, [6, 8, 8], reshape([0.0_wp, 0.0_wp, 0.0_wp, -3.5_wp, 4.5_wp, 0.0_wp, &
                                        3.5_wp, 4.5_wp, dz], [3, 3]))
   end subroutine get_test_forward_pair

   !> Four oxygens and a nitrogen whose anchors hold partly open rows with siblings
   !>
   !> - with SvdW `blend_k = 1.5`, `blend_3b = 3` and default switches, about ten
   !>   anchors have two rows: a partly open closest one and a row with area
   !>   more than the branch window behind it, whose weight responds to the gate
   !>   of the closer one
   !>
   !> @param[out] mol Structure, coordinates in bohr
   subroutine get_test_sibling_gate(mol)
      !> Resulting structure
      type(structure_type), intent(out) :: mol

      call new(mol, [8, 8, 8, 7, 8], reshape([ &
               1.7412775035540848_wp, 2.9031653886944033_wp, 0.24050362822069626_wp, &
               -1.2052642623553842_wp, -2.1293266443728043_wp, 0.5597897146915152_wp, &
               -0.24145342600591668_wp, 3.1833729082244826_wp, -2.9169639027702425_wp, &
               -4.6709775641262805_wp, 4.5421738971104055_wp, -0.45088613415373446_wp, &
               4.314802238229333_wp, -1.580862392592767_wp, 2.5843937755942976_wp], [3, 5]))
   end subroutine get_test_sibling_gate

   !> Displace every atom by a fixed pseudo-random direction of length `step`
   !>
   !> @param[inout] mol  Structure
   !> @param[in]    step Displacement length (bohr)
   subroutine nudge_structure(mol, step)
      !> Structure
      type(structure_type), intent(inout) :: mol
      !> Displacement length
      real(wp), intent(in) :: step

      real(wp) :: dvec(3)
      integer :: iat, iaxis

      do iat = 1, mol%nat
         do iaxis = 1, 3
            dvec(iaxis) = sin(2.7_wp*real(iat, wp) + 1.1_wp*real(iaxis, wp))
         end do
         mol%xyz(:, iat) = mol%xyz(:, iat) + step*dvec/norm2(dvec)
      end do
   end subroutine nudge_structure

   !> Turn a moist error into a testdrive test failure
   !>
   !> Safe to call unconditionally: an unallocated `err` is a no-op, so the
   !> idiom at every call site collapses to
   !> `call check_moist_error(error, err); if (allocated(error)) return`
   !> Shared here instead of the same four lines in every suite that touches a
   !> moist routine
   !>
   !> @param[out] error    Test failure, allocated only when `err` was
   !> @param[in]  err      Moist error to translate
   !> @param[in]  context  Optional prefix, e.g. the operation that failed
   subroutine check_moist_error(error, err, context)
      !> Test failure; allocated only when `err` is
      type(error_type), allocatable, intent(out) :: error
      !> Moist error to translate; unallocated means success
      type(moist_error_type), allocatable, intent(in) :: err
      !> Optional prefix describing what was being attempted
      character(len=*), intent(in), optional :: context

      if (.not. allocated(err)) return
      if (present(context)) then
         call test_failed(error, context//": "//trim(err%message))
      else
         call test_failed(error, trim(err%message))
      end if
   end subroutine check_moist_error

   !> Report the expected refusal of a `should_fail` test
   !>
   !> - Fails the test only when `err` carries `expected`; no error, or another
   !>   message, leaves `error` unallocated, which shows as an unexpected pass
   !> - Callers return without an error when their own setup fails, for the same reason
   !>
   !> @param[out] error     Test failure, allocated only for the expected refusal
   !> @param[in]  err       Moist error of the refused call
   !> @param[in]  expected  Part of the expected message
   subroutine expect_moist_error(error, err, expected)
      !> Test failure; allocated only for the expected refusal
      type(error_type), allocatable, intent(out) :: error
      !> Moist error of the refused call
      type(moist_error_type), allocatable, intent(in) :: err
      !> Part of the expected message
      character(len=*), intent(in) :: expected

      if (.not. allocated(err)) return
      if (index(err%message, expected) > 0) call test_failed(error, trim(err%message))
   end subroutine expect_moist_error
   !> Raise the test failure only when `err` names the expected refusal
   !>
   !> - for `should_fail=.true.` tests, where test-drive inverts the outcome: a
   !>   clean return or a different error fails the test
   !> - a different error, or a blank `expected`, is no match; the expected and
   !>   actual messages go to `error_unit`, since test-drive reports no reason
   !>
   !> @param[out] error    Test failure, set only on the expected error
   !> @param[in]  err      Library error, possibly unallocated
   !> @param[in]  expected Text the message of the expected error contains
   subroutine expect_error(error, err, expected)
      !> Test failure, set only on the expected error
      type(error_type), allocatable, intent(out) :: error
      !> Library error, possibly unallocated
      type(moist_error_type), allocatable, intent(in) :: err
      !> Text the message of the expected error contains
      character(len=*), intent(in) :: expected

      if (.not. allocated(err)) return
      if (len_trim(expected) == 0) then
         write (error_unit, "(a)") "expect_error: blank expected text, got """//err%message//""""
      else if (index(err%message, expected) > 0) then
         call test_failed(error, err%message)
      else
         write (error_unit, "(a)") "expect_error: expected """//expected//""", got """//err%message//""""
      end if
   end subroutine expect_error

   !> 2-point central finite-difference formula:
   !>   f'(x) ~ (f(x+h) - f(x-h)) / (2 h)
   !> Truncation O(h^2 f^(3)); a nonfinite derivative fails the test, so a broken
   !> stencil never passes as a match; the message lists the two stencil values and h
   !>
   !> @param[in]  fp     Value at x + h
   !> @param[in]  fm     Value at x - h
   !> @param[in]  h      Step size
   !> @param[out] df     Finite-difference derivative
   !> @param[out] error  Test failure, set on a nonfinite derivative
   subroutine fd2_scalar(fp, fm, h, df, error)
      !> Value at x + h
      real(wp), intent(in) :: fp
      !> Value at x - h
      real(wp), intent(in) :: fm
      !> Step size h
      real(wp), intent(in) :: h
      !> Finite-difference derivative
      real(wp), intent(out) :: df
      !> Test failure
      type(error_type), allocatable, intent(out) :: error

      df = (fp - fm)/(2.0_wp*h)
      if (.not. ieee_is_finite(df)) then
         call test_failed(error, "fd2_scalar: nonfinite derivative", &
            & "f(x+h) = "//to_string(fp)//", f(x-h) = "//to_string(fm)//", h = "//to_string(h))
      end if
   end subroutine fd2_scalar

   !> 4-point central finite-difference formula:
   !>   f'(x) ~ (-f(x+2h) + 8 f(x+h) - 8 f(x-h) + f(x-2h)) / (12 h)
   !> Truncation O(h^4 f^(5)); useful for FD-checking analytic derivatives
   !> A nonfinite derivative fails the test, so a broken stencil never
   !> passes as a match; the message lists the four stencil values and h
   !>
   !> @param[in]  fpp    Value at x + 2h
   !> @param[in]  fp     Value at x + h
   !> @param[in]  fm     Value at x - h
   !> @param[in]  fmm    Value at x - 2h
   !> @param[in]  h      Step size
   !> @param[out] df     Finite-difference derivative
   !> @param[out] error  Test failure, set on a nonfinite derivative
   subroutine fd4_scalar(fpp, fp, fm, fmm, h, df, error)
      !> Value at x + 2h
      real(wp), intent(in) :: fpp
      !> Value at x + h
      real(wp), intent(in) :: fp
      !> Value at x - h
      real(wp), intent(in) :: fm
      !> Value at x - 2h
      real(wp), intent(in) :: fmm
      !> Step size h
      real(wp), intent(in) :: h
      !> Finite-difference derivative
      real(wp), intent(out) :: df
      !> Test failure
      type(error_type), allocatable, intent(out) :: error

      df = (-fpp + 8.0_wp*fp - 8.0_wp*fm + fmm)/(12.0_wp*h)
      if (.not. ieee_is_finite(df)) then
         call test_failed(error, "fd4_scalar: nonfinite derivative", &
            & "f(x+2h) = "//to_string(fpp)//", f(x+h) = "//to_string(fp)// &
            & ", f(x-h) = "//to_string(fm)//", f(x-2h) = "//to_string(fmm)// &
            & ", h = "//to_string(h))
      end if
   end subroutine fd4_scalar

   !> 6-point central finite-difference formula:
   !>   f'(x) ~ (45 (f(x+h) - f(x-h)) - 9 (f(x+2h) - f(x-2h)) + (f(x+3h) - f(x-3h))) / (60 h)
   !> Truncation O(h^6 f^(7)), for derivatives too stiff for `fd4_scalar`
   !> Opposite samples are paired before combining; a nonfinite derivative
   !> fails the test, and the message lists the six stencil values and h
   !>
   !> @param[in]  fppp   Value at x + 3h
   !> @param[in]  fpp    Value at x + 2h
   !> @param[in]  fp     Value at x + h
   !> @param[in]  fm     Value at x - h
   !> @param[in]  fmm    Value at x - 2h
   !> @param[in]  fmmm   Value at x - 3h
   !> @param[in]  h      Step size
   !> @param[out] df     Finite-difference derivative
   !> @param[out] error  Test failure, set on a nonfinite derivative
   subroutine fd6_scalar(fppp, fpp, fp, fm, fmm, fmmm, h, df, error)
      !> Value at x + 3h
      real(wp), intent(in) :: fppp
      !> Value at x + 2h
      real(wp), intent(in) :: fpp
      !> Value at x + h
      real(wp), intent(in) :: fp
      !> Value at x - h
      real(wp), intent(in) :: fm
      !> Value at x - 2h
      real(wp), intent(in) :: fmm
      !> Value at x - 3h
      real(wp), intent(in) :: fmmm
      !> Step size h
      real(wp), intent(in) :: h
      !> Finite-difference derivative
      real(wp), intent(out) :: df
      !> Test failure
      type(error_type), allocatable, intent(out) :: error

      df = (45.0_wp*(fp - fm) - 9.0_wp*(fpp - fmm) + (fppp - fmmm))/(60.0_wp*h)
      if (.not. ieee_is_finite(df)) then
         call test_failed(error, "fd6_scalar: nonfinite derivative", &
            & "f(x+3h) = "//to_string(fppp)//", f(x+2h) = "//to_string(fpp)// &
            & ", f(x+h) = "//to_string(fp)//", f(x-h) = "//to_string(fm)// &
            & ", f(x-2h) = "//to_string(fmm)//", f(x-3h) = "//to_string(fmmm)// &
            & ", h = "//to_string(h))
      end if
   end subroutine fd6_scalar

   !> Deviation of `a` from reference `b`, relative but safe near zero
   !>   |a - b| / (1 + |b|)
   !>
   !> @param[in] a  Value under test
   !> @param[in] b  Reference value
   elemental pure real(wp) function rel_deviation(a, b) result(dev)
      !> Value under test
      real(wp), intent(in) :: a
      !> Reference value
      real(wp), intent(in) :: b

      dev = abs(a - b)/(1.0_wp + abs(b))
   end function rel_deviation

   !* ---------------------------- Finite-difference driver --------------------------- *!

   !> Central-difference derivative of every component of a probe
   !>
   !> - samples in stencil order, `fd2_offsets`, `fd4_offsets` or `fd6_offsets` times `h`
   !> - a component is valid only if present at every sample; invalid ones are NaN
   !> - a nonfinite derivative is left for [[fd_compare]] to report
   !>
   !> @param[in,out] probe    quantities to differentiate
   !> @param[in]     h        step
   !> @param[in]     npoint   stencil points, 2, 4 or 6
   !> @param[out]    deriv    derivative per component
   !> @param[out]    valid    component present at every sample, size of `deriv`
   !> @param[out]    error    test failure, from the probe or a bad stencil
   !> @param[out]    samples  raw samples [size of `deriv`, npoint], stencil order,
   !>                         as the probe returned them (optional)
   subroutine fd_derivative(probe, h, npoint, deriv, valid, error, samples)
      !> Probe
      class(fd_probe_type), intent(inout) :: probe
      !> Step
      real(wp), intent(in) :: h
      !> Stencil points
      integer, intent(in) :: npoint
      !> Derivative per component
      real(wp), intent(out) :: deriv(:)
      !> Validity mask
      logical, intent(out) :: valid(:)
      !> Test failure
      type(error_type), allocatable, intent(out) :: error
      !> Raw samples per component and stencil point
      real(wp), intent(out), optional :: samples(:, :)

      !> Stencil offsets in units of `h`
      real(wp), allocatable :: offsets(:)
      !> Samples per component and stencil point
      real(wp), allocatable :: f(:, :)
      !> Presence per component and stencil point
      logical, allocatable :: ok(:, :)
      !> Discarded nonfinite-derivative failure of the scalar formula
      type(error_type), allocatable :: nonfinite
      integer :: i, istep

      select case (npoint)
      case (2)
         offsets = fd2_offsets
      case (4)
         offsets = fd4_offsets
      case (6)
         offsets = fd6_offsets
      case default
         call test_failed(error, "fd_derivative: "//to_string(npoint)//"-point stencil, expected 2, 4 or 6")
         return
      end select
      if (size(valid) /= size(deriv)) then
         call test_failed(error, "fd_derivative: mask of size "//to_string(size(valid))// &
                          " for "//to_string(size(deriv))//" components")
         return
      end if
      if (present(samples)) then
         if (size(samples, 1) /= size(deriv) .or. size(samples, 2) /= npoint) then
            call test_failed(error, "fd_derivative: samples of shape "//to_string(size(samples, 1))// &
                             " x "//to_string(size(samples, 2))//", expected "//to_string(size(deriv))// &
                             " x "//to_string(npoint))
            return
         end if
      end if

      allocate (f(size(deriv), npoint), ok(size(deriv), npoint))
      do istep = 1, npoint
         call probe%sample(offsets(istep)*h, f(:, istep), ok(:, istep), error)
         if (allocated(error)) return
      end do
      if (present(samples)) samples = f

      valid = all(ok, dim=2)
      deriv = ieee_value(0.0_wp, ieee_quiet_nan)
      do i = 1, size(deriv)
         if (.not. valid(i)) cycle
         select case (npoint)
         case (2)
            call fd2_scalar(f(i, 1), f(i, 2), h, deriv(i), nonfinite)
         case (4)
            call fd4_scalar(f(i, 1), f(i, 2), f(i, 3), f(i, 4), h, deriv(i), nonfinite)
         case default
            call fd6_scalar(f(i, 1), f(i, 2), f(i, 3), f(i, 4), f(i, 5), f(i, 6), h, deriv(i), nonfinite)
         end select
         if (allocated(nonfinite)) then
            nonfinite%stat = 0
            deallocate (nonfinite)
         end if
      end do
   end subroutine fd_derivative

   !> Compare analytic against numeric derivatives, valid components only
   !>
   !> - thresholds passed to testdrive `check` unchanged
   !> - a nonfinite numeric derivative fails before its comparison
   !> - failure message: `label`, `index_name` and the component index
   !>
   !> @param[out] error       test failure, first in component order
   !> @param[in]  analytic    analytic derivative per component
   !> @param[in]  numeric     finite-difference derivative per component
   !> @param[in]  valid       component compared
   !> @param[in]  thr_abs     absolute threshold
   !> @param[in]  thr_rel     relative threshold
   !> @param[in]  label       what is compared, with the caller's indices
   !> @param[in]  index_name  name of the component index, default "component"
   subroutine fd_compare_scalar(error, analytic, numeric, valid, thr_abs, thr_rel, label, index_name)
      !> Test failure
      type(error_type), allocatable, intent(out) :: error
      !> Analytic derivatives
      real(wp), intent(in) :: analytic(:)
      !> Finite-difference derivatives
      real(wp), intent(in) :: numeric(:)
      !> Validity mask
      logical, intent(in) :: valid(:)
      !> Absolute threshold
      real(wp), intent(in) :: thr_abs
      !> Relative threshold
      real(wp), intent(in) :: thr_rel
      !> Comparison label
      character(len=*), intent(in) :: label
      !> Component index name
      character(len=*), intent(in), optional :: index_name

      call compare_masked(error, analytic, numeric, valid, [thr_abs], thr_rel, label, index_name)
   end subroutine fd_compare_scalar

   !> [[fd_compare_scalar]] with one absolute threshold per component
   !>
   !> @param[out] error       test failure, first in component order
   !> @param[in]  analytic    analytic derivative per component
   !> @param[in]  numeric     finite-difference derivative per component
   !> @param[in]  valid       component compared
   !> @param[in]  thr_abs     absolute threshold per component, size of `analytic`
   !> @param[in]  thr_rel     relative threshold
   !> @param[in]  label       what is compared, with the caller's indices
   !> @param[in]  index_name  name of the component index, default "component"
   subroutine fd_compare_each(error, analytic, numeric, valid, thr_abs, thr_rel, label, index_name)
      !> Test failure
      type(error_type), allocatable, intent(out) :: error
      !> Analytic derivatives
      real(wp), intent(in) :: analytic(:)
      !> Finite-difference derivatives
      real(wp), intent(in) :: numeric(:)
      !> Validity mask
      logical, intent(in) :: valid(:)
      !> Absolute threshold per component
      real(wp), intent(in) :: thr_abs(:)
      !> Relative threshold
      real(wp), intent(in) :: thr_rel
      !> Comparison label
      character(len=*), intent(in) :: label
      !> Component index name
      character(len=*), intent(in), optional :: index_name

      if (size(thr_abs) /= size(analytic)) then
         call test_failed(error, "fd_compare: "//to_string(size(thr_abs))//" thresholds for "// &
                          to_string(size(analytic))//" components", label)
         return
      end if
      call compare_masked(error, analytic, numeric, valid, thr_abs, thr_rel, label, index_name)
   end subroutine fd_compare_each

   !> Shared loop of [[fd_compare_scalar]] and [[fd_compare_each]]
   !>
   !> @param[out] error       test failure, first in component order
   !> @param[in]  analytic    analytic derivative per component
   !> @param[in]  numeric     finite-difference derivative per component
   !> @param[in]  valid       component compared
   !> @param[in]  thr_abs     absolute threshold, one for all or one per component
   !> @param[in]  thr_rel     relative threshold
   !> @param[in]  label       what is compared, with the caller's indices
   !> @param[in]  index_name  name of the component index, default "component"
   subroutine compare_masked(error, analytic, numeric, valid, thr_abs, thr_rel, label, index_name)
      !> Test failure
      type(error_type), allocatable, intent(out) :: error
      !> Analytic derivatives
      real(wp), intent(in) :: analytic(:)
      !> Finite-difference derivatives
      real(wp), intent(in) :: numeric(:)
      !> Validity mask
      logical, intent(in) :: valid(:)
      !> Absolute threshold, size 1 or of `analytic`
      real(wp), intent(in) :: thr_abs(:)
      !> Relative threshold
      real(wp), intent(in) :: thr_rel
      !> Comparison label
      character(len=*), intent(in) :: label
      !> Component index name
      character(len=*), intent(in), optional :: index_name

      !> Label with the component index
      character(len=:), allocatable :: location
      !> Component index name in use
      character(len=:), allocatable :: name
      !> Absolute threshold of the component
      real(wp) :: thr
      integer :: i

      if (size(numeric) /= size(analytic) .or. size(valid) /= size(analytic)) then
         call test_failed(error, "fd_compare: "//to_string(size(analytic))//" analytic, "// &
                          to_string(size(numeric))//" numeric, "//to_string(size(valid))// &
                          " mask entries", label)
         return
      end if
      name = "component"
      if (present(index_name)) name = index_name

      do i = 1, size(analytic)
         if (.not. valid(i)) cycle
         thr = thr_abs(min(i, size(thr_abs)))
         ! The label is built only for a failing component; the checks are rerun with it
         if (ieee_is_finite(numeric(i))) then
            call check(error, analytic(i), numeric(i), thr_abs=thr, thr_rel=thr_rel)
            if (.not. allocated(error)) cycle
            error%stat = 0
            deallocate (error)
         end if
         location = label//" "//name//" "//to_string(i)
         call check(error, ieee_is_finite(numeric(i)), "Non-finite FD reference", location)
         if (allocated(error)) return
         call check(error, analytic(i), numeric(i), thr_abs=thr, thr_rel=thr_rel, more=location)
         if (allocated(error)) return
      end do
   end subroutine compare_masked

   !* ------------------------- Dataset and sampling internals ------------------------ *!

   !> Dispatch to the per-dataset records getter. Caller frees `records`
   subroutine load_dataset(name, records)
      character(len=*), intent(in) :: name
      type(record_type), allocatable, intent(out) :: records(:)

      select case (name)
      case ("MB16-43")
         call get_mb16_43_records(records)
      case ("Heavy28")
         call get_heavy28_records(records)
      case ("Amino20x4")
         call get_amino20x4_records(records)
      case ("But14diol")
         call get_but14diol_records(records)
      case ("UPU23")
         call get_upu23_records(records)
      case default
         error stop "load_dataset: unknown collection '"//trim(name)//"'"
      end select
   end subroutine load_dataset

   !> Fisher-Yates: produce a random permutation of [1..n] using `rng`
   !> Allocates `order(n)` on output. Stateful in `rng`, no globals touched
   subroutine shuffle_indices(n, rng, order)
      integer, intent(in) :: n
      integer(int64), intent(inout) :: rng
      integer, allocatable, intent(out) :: order(:)
      real(wp) :: u
      integer :: i, j, tmp

      allocate (order(n))
      do i = 1, n
         order(i) = i
      end do
      !* Standard Fisher-Yates: for i = n downto 2, swap order(i) with
      !* order(j) where j uniform in [1, i]. Keep Knuth's 64-bit MMIX step
      !* here so get_test_structures stays pinned to cavity_reference.txt
      do i = n, 2, -1
         rng = rng*6364136223846793005_int64 + 1442695040888963407_int64
         u = real(ishft(rng, -33), wp)/real(2_int64**31, wp)
         j = 1 + int(u*real(i, wp))
         if (j > i) j = i   ! guard against rounding to exactly i
         tmp = order(i)
         order(i) = order(j)
         order(j) = tmp
      end do
   end subroutine shuffle_indices

   !> True iff `point` is at least `min_dist` from every column of `centers`
   logical function far_from_all_atoms(point, centers, min_dist) result(ok)
      real(wp), intent(in) :: point(3)
      real(wp), intent(in) :: centers(:, :)
      real(wp), intent(in) :: min_dist
      real(wp) :: min_dist_sq
      integer :: iat

      min_dist_sq = min_dist*min_dist
      ok = .true.
      do iat = 1, size(centers, dim=2)
         if (sum((point - centers(:, iat))**2) < min_dist_sq) then
            ok = .false.
            return
         end if
      end do
   end function far_from_all_atoms

   !> Deterministic uniform sample in [x_start, x_end) (default [0, 1))
   !>
   !> Self-contained 31-bit Weyl step with a SplitMix64 output mixer (53-bit mantissa);
   !> keeps caller-owned `state` in 0..2^31-1 so a plain default integer suffices, and
   !> never touches the global Fortran RNG state
   !>
   !> @param[out]   x        Uniform value in [x_start, x_end)
   !> @param[inout] state    Generator state, advanced by one step
   !> @param[in]    x_start  Optional lower bound (default 0)
   !> @param[in]    x_end    Optional upper bound (default 1)
   pure subroutine det_rand_0(x, state, x_start, x_end)
      !> Uniform value in [x_start, x_end)
      real(wp), intent(out) :: x
      !> Generator state, advanced by one step
      integer, intent(inout) :: state
      !> Optional lower bound (default 0)
      real(wp), intent(in), optional :: x_start
      !> Optional upper bound (default 1)
      real(wp), intent(in), optional :: x_end

      real(wp) :: lo, hi, u
      integer(int64) :: s, z

      lo = 0.0_wp
      if (present(x_start)) lo = x_start
      hi = 1.0_wp
      if (present(x_end)) hi = x_end

      s = iand(int(state, int64) + 1640531527_int64, 2147483647_int64)
      state = int(s)
      z = ieor(s, shiftr(s, 30))*(-4658895280553007687_int64)
      z = ieor(z, shiftr(z, 27))*(-7723592293110705685_int64)
      z = ieor(z, shiftr(z, 31))
      u = real(shiftr(z, 11), wp)*(1.0_wp/real(2_int64**53, wp))
      x = lo + (hi - lo)*u
   end subroutine det_rand_0

   !> Fill a rank-1 array with deterministic uniform samples in [x_start, x_end)
   pure subroutine det_rand_1(x, state, x_start, x_end)
      !> Output values in [x_start, x_end)
      real(wp), intent(out) :: x(:)
      !> LCG state, advanced by `size(x)` steps
      integer, intent(inout) :: state
      !> Optional lower bound (default 0)
      real(wp), intent(in), optional :: x_start
      !> Optional upper bound (default 1)
      real(wp), intent(in), optional :: x_end

      integer :: i

      do i = 1, size(x)
         call det_rand_0(x(i), state, x_start, x_end)
      end do
   end subroutine det_rand_1

   !> Fill a rank-2 array in column-major order with uniform samples in [x_start, x_end)
   pure subroutine det_rand_2(x, state, x_start, x_end)
      !> Output values in [x_start, x_end)
      real(wp), intent(out) :: x(:, :)
      !> LCG state, advanced by `size(x)` steps
      integer, intent(inout) :: state
      !> Optional lower bound (default 0)
      real(wp), intent(in), optional :: x_start
      !> Optional upper bound (default 1)
      real(wp), intent(in), optional :: x_end

      integer :: j

      do j = 1, size(x, 2)
         call det_rand_1(x(:, j), state, x_start, x_end)
      end do
   end subroutine det_rand_2

   !> Fill a rank-3 array in column-major order with uniform samples in [x_start, x_end)
   pure subroutine det_rand_3(x, state, x_start, x_end)
      !> Output values in [x_start, x_end)
      real(wp), intent(out) :: x(:, :, :)
      !> LCG state, advanced by `size(x)` steps
      integer, intent(inout) :: state
      !> Optional lower bound (default 0)
      real(wp), intent(in), optional :: x_start
      !> Optional upper bound (default 1)
      real(wp), intent(in), optional :: x_end

      integer :: k

      do k = 1, size(x, 3)
         call det_rand_2(x(:, :, k), state, x_start, x_end)
      end do
   end subroutine det_rand_3

   !> Fill a rank-4 array in column-major order with uniform samples in [x_start, x_end)
   pure subroutine det_rand_4(x, state, x_start, x_end)
      !> Output values in [x_start, x_end)
      real(wp), intent(out) :: x(:, :, :, :)
      !> LCG state, advanced by `size(x)` steps
      integer, intent(inout) :: state
      !> Optional lower bound (default 0)
      real(wp), intent(in), optional :: x_start
      !> Optional upper bound (default 1)
      real(wp), intent(in), optional :: x_end

      integer :: l

      do l = 1, size(x, 4)
         call det_rand_3(x(:, :, :, l), state, x_start, x_end)
      end do
   end subroutine det_rand_4

   !* --------------------------- Legacy radii and numbering -------------------------- *!

   !> Fill per-atom radii from the legacy per-element table
   !>
   !> The CPCM-flavoured cavity tests want the same radii the legacy code used,
   !> which is not what `get_test_radii` returns
   !>
   !> @param[in]  mol   Structure whose per-atom radii are filled
   !> @param[out] radii Allocated on exit to `mol%nat`
   !> @param[out] error Test failure, allocated if a lookup fails
   subroutine fill_legacy_radii(mol, radii, error)
      !> Structure whose per-atom radii are filled
      type(structure_type), intent(in) :: mol
      !> Allocated on exit to mol%nat
      real(wp), allocatable, intent(out) :: radii(:)
      !> Error handling
      type(error_type), allocatable, intent(out) :: error

      !> Lookup failure from the radius table
      type(moist_error_type), allocatable :: err
      !> Atom index
      integer :: iat

      allocate (radii(mol%nat))
      do iat = 1, mol%nat
         radii(iat) = get_radius_func(mol%num(mol%id(iat)), err)
         if (allocated(err)) then
            call test_failed(error, "radius lookup failed: "//trim(err%message))
            return
         end if
      end do
   end subroutine fill_legacy_radii

   !> Invert a cavity's persistent grid numbering into an index lookup
   !>
   !> DROP filters and reorders its grid on every rebuild, so a finite-difference
   !> comparison between two builds cannot be keyed on the array index. It has to
   !> go through `cavity%numbering`, which survives the rebuild. `map(n)` is the
   !> current array index of the point numbered `n`, or 0 if that point is absent
   !> from this build
   !>
   !> @param[in]  numbering Persistent point numbers, one per current grid point
   !> @param[out] map       Numbering -> index, sized to the largest number seen
   subroutine build_numbering_map(numbering, map)
      !> Persistent point numbers
      integer, intent(in) :: numbering(:)
      !> Numbering -> current index
      integer, allocatable, intent(out) :: map(:)

      !> Grid index and the number it carries
      integer :: igrid, inum
      !> Largest number present
      integer :: max_num

      max_num = 0
      if (size(numbering) > 0) max_num = maxval(numbering)

      allocate (map(max(1, max_num)), source=0)
      do igrid = 1, size(numbering)
         inum = numbering(igrid)
         if (inum > 0 .and. inum <= max_num) map(inum) = igrid
      end do
   end subroutine build_numbering_map

   !* --------------------------- Coupling response helpers --------------------------- *!

   !> Borrow a component-local view for a single test invocation
   !>
   !> - a coupling nobody staged, e.g. the default one of a request-free
   !>   component, is armed for the energy phase first
   !> - the staged phase then passes the model's completeness check; a failure
   !>   is dropped, as the component's read names the same missing output
   function component_view(coupling) result(view)
      type(coupling_type), target, intent(inout) :: coupling
      type(coupling_view_type) :: view
      type(moist_error_type), allocatable :: err
      call coupling_make_view(coupling, 1, view)
      if (view%phase == 0) then
         call coupling_arm(coupling, moist_phase_energy, err)
         call coupling_make_view(coupling, 1, view)
      end if
      call coupling_check_mandatory(coupling, view%phase, err)
   end function component_view

   !> Read the four moment outputs of a fixture with exactly one moment calculation
   subroutine read_fixture_moments(coupling, gt, pt, mt, rt, err)
      type(coupling_type), intent(inout), target :: coupling
      real(wp), allocatable, intent(out) :: gt(:), pt(:, :), mt(:, :, :), rt(:, :)
      type(moist_error_type), allocatable, intent(out) :: err
      type(coupling_view_type) :: view
      call coupling_make_view(coupling, 1, view)
      call view%read("moments", "gt", gt, err)
      if (.not. allocated(err)) call view%read("moments", "pt", pt, err)
      if (.not. allocated(err)) call view%read("moments", "mt", mt, err)
      if (.not. allocated(err)) call view%read("moments", "rt", rt, err)
      call coupling_close_view(coupling)
   end subroutine read_fixture_moments

   !> Answer one vector output of the current request or stop
   subroutine submit_1(coupling, name, values)
      type(coupling_type), intent(inout) :: coupling
      character(len=*), intent(in) :: name
      real(wp), intent(in) :: values(:)
      type(moist_error_type), allocatable :: err
      call coupling%answer(name, values, err)
      if (allocated(err)) error stop err%message
   end subroutine submit_1

   !> Answer one (lead, ngrid) output of the current request or stop
   subroutine submit_2(coupling, name, values)
      type(coupling_type), intent(inout) :: coupling
      character(len=*), intent(in) :: name
      real(wp), intent(in) :: values(:, :)
      type(moist_error_type), allocatable :: err
      call coupling%answer(name, values, err)
      if (allocated(err)) error stop err%message
   end subroutine submit_2

   !> Answer one (lead(1), lead(2), ngrid) output of the current request or stop
   subroutine submit_3(coupling, name, values)
      type(coupling_type), intent(inout) :: coupling
      character(len=*), intent(in) :: name
      real(wp), intent(in) :: values(:, :, :)
      type(moist_error_type), allocatable :: err
      call coupling%answer(name, values, err)
      if (allocated(err)) error stop err%message
   end subroutine submit_3

   !> Copy of the potential adjoint item, unallocated when the response has none
   !>
   !> Walks the whole pass, so the response cursor is rewound on return
   subroutine copy_potential_adjoint(response, item)
      type(response_type), intent(inout) :: response
      type(potential_adjoint_response_type), allocatable, intent(out) :: item
      do while (response%next())
         select type (found => response%item())
         type is (potential_adjoint_response_type)
            item = found
         end select
      end do
   end subroutine copy_potential_adjoint

   !> Copy of the density item, unallocated when the response has none
   !>
   !> Walks the whole pass, so the response cursor is rewound on return
   subroutine copy_density(response, item)
      type(response_type), intent(inout) :: response
      type(density_response_type), allocatable, intent(out) :: item
      do while (response%next())
         select type (found => response%item())
         type is (density_response_type)
            item = found
         end select
      end do
   end subroutine copy_density

   !> Copy of the Gaussian amplitude item, unallocated when the response has none
   !>
   !> Walks the whole pass, so the response cursor is rewound on return
   subroutine copy_gaussian_amplitude(response, item)
      type(response_type), intent(inout) :: response
      type(gaussian_amplitude_response_type), allocatable, intent(out) :: item
      do while (response%next())
         select type (found => response%item())
         type is (gaussian_amplitude_response_type)
            item = found
         end select
      end do
   end subroutine copy_gaussian_amplitude

   !* ------------------------ Lazy grid construction wrappers ------------------------ *!

   !> Recipe of the uniform Chebyshev-II x Becke molecular grid
   !>
   !> - Becke mapping at 0.5 covalent radii, 1.0 for hydrogen (override)
   !> - Lebedev generator admitting every rule, constant degree of the
   !>   `nang`-point rule
   !> - `rmin` and `rmax` become the radial cutoffs
   !>
   !> @param[out] recipe     Recipe of every element but hydrogen
   !> @param[out] overrides  Hydrogen override, shape (1)
   !> @param[in]  nrad       Radial node count
   !> @param[in]  nang       Lebedev point count
   !> @param[out] error      Unsupported point count or invalid mapping
   !> @param[in]  rmin       Optional lower radial cutoff (bohr)
   !> @param[in]  rmax       Optional upper radial cutoff (bohr)
   subroutine get_uniform_recipe(recipe, overrides, nrad, nang, error, rmin, rmax)
      !> Recipe of every element but hydrogen
      type(moist_math_grid_atomic_recipe_type), intent(out) :: recipe
      !> Hydrogen override
      type(moist_math_grid_atomic_recipe_override_type), allocatable, intent(out) :: overrides(:)
      !> Radial node count
      integer, intent(in) :: nrad
      !> Lebedev point count
      integer, intent(in) :: nang
      !> Error handling
      type(moist_error_type), allocatable, intent(out) :: error
      !> Lower radial cutoff
      real(wp), intent(in), optional :: rmin
      !> Upper radial cutoff
      real(wp), intent(in), optional :: rmax

      type(moist_math_grid_radial_rule_chebyshev2_type) :: rule
      type(moist_math_grid_radial_mapping_becke_type) :: becke
      type(moist_math_grid_atomic_shell_constant_type) :: shells

      call constant_policy_from_count(nang, shells, error)
      if (allocated(error)) return
      call new_chebyshev2_rule(rule)
      call new_becke_mapping(becke, error, radius_factor=0.5_wp)
      if (allocated(error)) return
      call assemble_recipe(recipe, rule, nrad, becke, shells, .false., rmin, rmax)
      call new_becke_mapping(becke, error, radius_factor=1.0_wp)
      if (allocated(error)) return
      allocate (overrides(1))
      overrides(1)%elements = [1]
      call assemble_recipe(overrides(1)%recipe, rule, nrad, becke, shells, .false., rmin, rmax)
   end subroutine get_uniform_recipe

   !> Chebyshev-II x Becke recipe with a constant minimum degree
   !>
   !> Positive-weight Lebedev rules only
   !>
   !> @param[out] recipe         Recipe
   !> @param[in]  nrad           Radial node count
   !> @param[in]  radius_factor  Becke scale as a multiple of the covalent radius
   !> @param[in]  degree         Constant minimum Lebedev degree
   !> @param[out] error          Invalid shell policy or mapping
   !> @param[in]  rcut_upper     Optional upper radial cutoff (bohr)
   subroutine get_becke_recipe(recipe, nrad, radius_factor, degree, error, rcut_upper)
      !> Recipe
      type(moist_math_grid_atomic_recipe_type), intent(out) :: recipe
      !> Radial node count
      integer, intent(in) :: nrad
      !> Becke scale factor
      real(wp), intent(in) :: radius_factor
      !> Constant minimum Lebedev degree
      integer, intent(in) :: degree
      !> Error handling
      type(moist_error_type), allocatable, intent(out) :: error
      !> Upper radial cutoff
      real(wp), intent(in), optional :: rcut_upper

      type(moist_math_grid_radial_rule_chebyshev2_type) :: rule
      type(moist_math_grid_radial_mapping_becke_type) :: becke
      type(moist_math_grid_atomic_shell_constant_type) :: shells

      call new_constant_shell_policy(shells, degree, error)
      if (allocated(error)) return
      call new_becke_mapping(becke, error, radius_factor=radius_factor)
      if (allocated(error)) return
      call new_chebyshev2_rule(rule)
      call assemble_recipe(recipe, rule, nrad, becke, shells, .true., rcut_upper=rcut_upper)
   end subroutine get_becke_recipe

   !> Recipe of the midpoint x HandyMod molecular grid
   !>
   !> - Absent arguments take the defaults of `new_molecular_point_grid`: 50
   !>   nodes, degree 17, HandyMod(0, 10, 2)
   !> - Without arc bands: generator admitting every rule, constant degree
   !> - With arc bands: positive-weight generator, arc policy with the
   !>   point floor and cap (defaults of the arc policy when absent)
   !>
   !> @param[out] recipe    Recipe of every element
   !> @param[out] error     Invalid mapping or shell policy
   !> @param[in]  nrad      Optional radial node count
   !> @param[in]  degree    Optional constant minimum Lebedev degree; unused with arc bands
   !> @param[in]  rmin      Optional HandyMod inner radius (bohr)
   !> @param[in]  rmax      Optional HandyMod outer radius (bohr)
   !> @param[in]  m         Optional HandyMod parameter (> 0)
   !> @param[in]  arc_r     Optional arc band edges (bohr), with `arc_a`
   !> @param[in]  arc_a     Optional arc spacing per band (bohr), size(arc_r) + 1
   !> @param[in]  nang_min  Optional per-shell point floor of the arc policy
   !> @param[in]  nang_max  Optional per-shell point cap of the arc policy
   subroutine get_qc_handymod_recipe(recipe, error, nrad, degree, rmin, rmax, m, arc_r, arc_a, &
         & nang_min, nang_max)
      !> Recipe of every element
      type(moist_math_grid_atomic_recipe_type), intent(out) :: recipe
      !> Error handling
      type(moist_error_type), allocatable, intent(out) :: error
      !> Radial node count
      integer, intent(in), optional :: nrad
      !> Constant minimum Lebedev degree
      integer, intent(in), optional :: degree
      !> HandyMod inner radius
      real(wp), intent(in), optional :: rmin
      !> HandyMod outer radius
      real(wp), intent(in), optional :: rmax
      !> HandyMod parameter
      real(wp), intent(in), optional :: m
      !> Arc band edges
      real(wp), intent(in), optional :: arc_r(:)
      !> Arc spacing per band
      real(wp), intent(in), optional :: arc_a(:)
      !> Per-shell point floor of the arc policy
      integer, intent(in), optional :: nang_min
      !> Per-shell point cap of the arc policy
      integer, intent(in), optional :: nang_max

      type(moist_math_grid_radial_rule_midpoint_type) :: rule
      type(moist_math_grid_radial_mapping_handymod_type) :: handymod
      type(moist_math_grid_atomic_shell_constant_type) :: shells
      type(moist_math_grid_atomic_shell_arc_type) :: arc
      integer :: npts, lebedev_degree
      real(wp) :: r_lo, r_hi, m_val

      npts = 50
      if (present(nrad)) npts = nrad
      lebedev_degree = 17
      if (present(degree)) lebedev_degree = degree
      r_lo = 0.0_wp
      if (present(rmin)) r_lo = rmin
      r_hi = 10.0_wp
      if (present(rmax)) r_hi = rmax
      m_val = 2.0_wp
      if (present(m)) m_val = m
      if (present(arc_r) .neqv. present(arc_a)) then
         call fatal_error(error, "qc-HandyMod recipe: arc_r and arc_a go together")
         return
      end if

      call new_handymod_mapping(handymod, r_lo, r_hi, m_val, error)
      if (allocated(error)) return
      call new_midpoint_rule(rule)
      if (present(arc_r)) then
         call new_arc_shell_policy(arc, arc_r, arc_a, error, min_points=nang_min, max_points=nang_max)
         if (allocated(error)) return
         call assemble_recipe(recipe, rule, npts, handymod, arc, .true.)
      else
         call new_constant_shell_policy(shells, lebedev_degree, error)
         if (allocated(error)) return
         call assemble_recipe(recipe, rule, npts, handymod, shells, .false.)
      end if
   end subroutine get_qc_handymod_recipe

   !> Constant-degree shell policy of the Lebedev rule with exactly `nang` points
   !>
   !> @param[in]  nang    Lebedev point count
   !> @param[out] shells  Shell policy at that rule's degree
   !> @param[out] error   Unsupported point count
   subroutine constant_policy_from_count(nang, shells, error)
      !> Lebedev point count
      integer, intent(in) :: nang
      !> Shell policy
      type(moist_math_grid_atomic_shell_constant_type), intent(out) :: shells
      !> Error handling
      type(moist_error_type), allocatable, intent(out) :: error

      integer :: order

      call lebedev_order_from_num(nang, order, error)
      if (allocated(error)) return
      call new_constant_shell_policy(shells, lebedev_degree_table(order), error)
   end subroutine constant_policy_from_count

   !> Assemble an atomic recipe from its parts
   !>
   !> @param[out] recipe      Assembled recipe
   !> @param[in]  rule        Reference rule on [-1, 1]
   !> @param[in]  npts        Radial node count
   !> @param[in]  mapping     Radial mapping
   !> @param[in]  shells      Shell policy
   !> @param[in]  positive    Lebedev generator admits positive-weight rules only
   !> @param[in]  rcut_lower  Optional lower radial cutoff (bohr)
   !> @param[in]  rcut_upper  Optional upper radial cutoff (bohr)
   subroutine assemble_recipe(recipe, rule, npts, mapping, shells, positive, rcut_lower, rcut_upper)
      !> Assembled recipe
      type(moist_math_grid_atomic_recipe_type), intent(out) :: recipe
      !> Reference rule
      class(moist_math_grid_radial_rule_type), intent(in) :: rule
      !> Radial node count
      integer, intent(in) :: npts
      !> Radial mapping
      class(moist_math_grid_radial_mapping_type), intent(in) :: mapping
      !> Shell policy
      class(moist_math_grid_atomic_shell_type), intent(in) :: shells
      !> Positive-weight rules only
      logical, intent(in) :: positive
      !> Lower radial cutoff
      real(wp), intent(in), optional :: rcut_lower
      !> Upper radial cutoff
      real(wp), intent(in), optional :: rcut_upper

      type(moist_math_grid_angular_generator_lebedev_type) :: generator

      allocate (recipe%radial%rule, source=rule)
      recipe%radial%npts = npts
      allocate (recipe%radial%mapping, source=mapping)
      if (present(rcut_lower)) recipe%radial%rcut_lower = rcut_lower
      if (present(rcut_upper)) recipe%radial%rcut_upper = rcut_upper
      call new_lebedev_generator(generator, positive_weights_only=positive)
      allocate (recipe%angular, source=generator)
      allocate (recipe%shells, source=shells)
   end subroutine assemble_recipe

   !* ------------------------------- Printout helpers -------------------------------- *!

   !> Rewind a formatted scratch unit and read back the lines written to it
   !>
   !> @param[in]  unit  Open scratch unit
   !> @param[out] lines Lines in order, blank-padded
   !> @param[out] nline Number of lines read, at most `size(lines)`
   subroutine read_printout(unit, lines, nline)
      !> Open scratch unit
      integer, intent(in) :: unit
      !> Lines in order
      ! allow(assumed-size-character-intent): caller-sized line buffers, longer lines are cut
      character(len=*), intent(out) :: lines(:)
      !> Number of lines read
      integer, intent(out) :: nline
      !> I/O status
      integer :: stat

      lines = ""
      nline = 0
      rewind (unit)
      do while (nline < size(lines))
         read (unit, "(a)", iostat=stat) lines(nline + 1)
         if (stat /= 0) exit
         nline = nline + 1
      end do
   end subroutine read_printout

   !> Whether a pretty-printed `key ... value` line is among `lines`
   !>
   !> The key must open the line after its indentation and be followed by a
   !> blank; the value may appear anywhere after it
   !>
   !> @param[in] lines Printed lines
   !> @param[in] key   Entry label
   !> @param[in] value Expected value text, including any unit
   logical function printed_entry(lines, key, value) result(found)
      !> Printed lines
      character(len=*), intent(in) :: lines(:)
      !> Entry label
      character(len=*), intent(in) :: key
      !> Expected value text
      character(len=*), intent(in) :: value
      !> Line index
      integer :: i
      !> Line without its indentation
      character(len=len(lines)) :: line

      found = .false.
      do i = 1, size(lines)
         line = adjustl(lines(i))
         if (index(line, key//" ") /= 1) cycle
         if (index(line(len(key) + 1:), value) > 0) then
            found = .true.
            return
         end if
      end do
   end function printed_entry
end module test_helpers
