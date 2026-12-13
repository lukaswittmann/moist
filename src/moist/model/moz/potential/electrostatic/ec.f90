!> Host potential with constrained ESP-fitted Ng tail charges
!>
!> - Own point-potential request: phi in every phase, dphi_dr for gradients
!> - Exact total charge and a quadratic restraint toward the reference charges
!> - CHELPG-like fit shell: smooth switches at scaled vdW radii and a distance beyond the vdW surfaces
!> - Order 0: restraint lambda = restraint_strength * trace(H_data)/natom, linear excess-charge penalty, bounds
!> - Fit built once per geometry in `update_grid` from the model's volume grid
!> - Matrix-free: mask, weights and Hessian kept; 1/r basis recomputed in grid blocks
!> - Charges fitted to each current host potential; any other grid refused by name
!> - Fit adjoints returned through the potential, nuclei and volume grid
!> - Volume grids only; no host charge request
!> - Tail multipole order (`multipole_order`): 0 charges; 1 (default) charge + point dipole per atom in
!>   the same fit; 2 also a traceless point quadrupole per atom. From order 1 every block is restrained by
!>   multipole_restraint relative to its own data trace, without penalty or bounds; energy, potential
!>   response and nuclear gradient
!> - Quadrupoles: five coefficients per atom on a Frobenius-orthonormal traceless basis B_m (rotation-invariant
!>   restraint), basis (3/2) d.B_m.d/|d|**5; handed on as the second moment Theta = sum_m c_m B_m, stored
!>   (xx, yy, zz, xy, xz, yz), whose potential is 1/2 Theta:grad grad (1/d) (Buckingham Theta = 3/2 of it)
module moist_model_moz_potential_electrostatic_ec
   use mctc_env, only: wp, error_type, fatal_error
   use mctc_io, only: structure_type
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   use moist_channels_coupling, only: coupling_type, coupling_view_type, point_potential_request_type, &
      & request_require, coupling_register, moist_phase_energy, moist_phase_response, moist_phase_gradient
   use moist_channels_response, only: response_type, response_accumulate, potential_adjoint_response_type
   use moist_math_grid_radial_grid, only: moist_math_grid_radial_type
   use moist_math_grid_3d_base, only: moist_math_grid_3d_type
   use moist_math_grid_3d_adjoint, only: volume_adjoint_type
   use moist_math_blas, only: syrk
   use moist_math_lapack, only: potrf, potrs
   use moist_data_radii_legacy, only: get_radius, rad_type
   use moist_model_moz_potential_term, only: potential_term_type, potential_name_len, charge_label_len
   use moist_model_moz_potential_kernel_ng, only: quadrupole_form, quadrupole_apply
!$ use omp_lib, only: omp_get_thread_num
   implicit none(type, external)
   private
   public :: ec_charges_type

   !> Phases requiring the host potential
   integer, parameter :: all_phases(3) = [moist_phase_energy, moist_phase_response, moist_phase_gradient]

   !> Grid points per block of the basis products
   integer, parameter :: block_size = 256

   !> Frobenius-orthonormal basis of traceless symmetric matrices, stored (xx, yy, zz, xy, xz, yz), one column per
   !> quadrupole coefficient: (xx - yy)/sqrt(2), (2 zz - xx - yy)/sqrt(6), (xy + yx)/sqrt(2), (xz + zx)/sqrt(2),
   !> (yz + zy)/sqrt(2)
   real(wp), parameter :: quad_basis(6, 5) = reshape([ &
      & sqrt(0.5_wp), -sqrt(0.5_wp), 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, &
      & -1.0_wp/sqrt(6.0_wp), -1.0_wp/sqrt(6.0_wp), 2.0_wp/sqrt(6.0_wp), 0.0_wp, 0.0_wp, 0.0_wp, &
      & 0.0_wp, 0.0_wp, 0.0_wp, sqrt(0.5_wp), 0.0_wp, 0.0_wp, &
      & 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, sqrt(0.5_wp), 0.0_wp, &
      & 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, sqrt(0.5_wp)], [6, 5])

   !> Weighted ESP fit on the volume grid of the update
   !>
   !> - No stored basis: A_ga = 1/|r_g - R_a| recomputed blockwise where the mask is positive
   type :: ec_fit_type
      !> Grid coordinates of the update, bohr (3, ngrid)
      real(wp), allocatable :: xyz(:, :)
      !> Volume weights of the update, bohr**3 (ngrid)
      real(wp), allocatable :: volume(:)
      !> Exclusion mask times long-range weight (ngrid)
      real(wp), allocatable :: mask(:)
      !> Normalized fitting weights (ngrid)
      real(wp), allocatable :: weight(:)
      !> Restrained Hessian, 1/bohr**2 (natom, natom)
      real(wp), allocatable :: h(:, :)
      !> Absolute restraint lambda, 1/bohr**2
      real(wp) :: restraint = 0.0_wp
      !> Sum of unnormalized fitting weights, bohr**3
      real(wp) :: normalization = 0.0_wp
      !> Threads of the grid's team for the basis products
      integer :: nthreads = 1
      !> Cholesky factor (lower) of the restrained multipole Hessian H, (m, m), m = 4 natom (order 1) or
      !> 9 natom (order 2); multipole mode only, in place of `h`
      !> Order: charges 1..natom, dipole components (x, y, z) of atom a at natom + 3 (a - 1) + 1..3, quadrupole
      !> coefficients of atom a at 4 natom + 5 (a - 1) + 1..5
      real(wp), allocatable :: factor_mp(:, :)
      !> H^-1 applied to the charge-sum direction [1 (natom); 0], for the total-charge constraint
      real(wp), allocatable :: unit_mp(:)
      !> Absolute restraint of the charge block of H, 1/bohr**2
      real(wp) :: restraint_mp = 0.0_wp
      !> Data traces of the charge, dipole and quadrupole blocks: sum_g w_g sum_a 1/d**2, 1/d**4, 3/(2 d**6)
      real(wp) :: trace_q = 0.0_wp, trace_p = 0.0_wp, trace_quad = 0.0_wp
   end type ec_fit_type

   !> Potential term with fitted, restrained atom-centered tail charges
   !>
   !> Configure before `add` or `update`; references absent by default
   type, extends(potential_term_type) :: ec_charges_type

      !* ---------------------------- EC LR charge fitting --------------------------- *!

      !> Inner switch of each atom starts at inner_scale * radius; positive
      real(wp) :: inner_scale = 1.0_wp
      !> Outer switch of each atom ends at radius + outer_distance, bohr; positive
      real(wp) :: outer_distance = 5.0_wp
      !> Width of the inner and outer switches, bohr; positive
      real(wp) :: switch_width = 1.0_wp
      !> Reference-charge restraint relative to trace(H_data)/natom (order 0); positive
      real(wp) :: restraint_strength = 1.0e-4_wp
      !> Slope of the linear excess-charge penalty (order 0), e/bohr**2; nonnegative
      real(wp) :: charge_penalty = 0.1_wp
      !> Highest atomic multipole of the tail: 0 charges, 1 charges + dipoles, 2 charges + dipoles + quadrupoles
      integer :: multipole_order = 1
      !> Restraint of every block (charges, dipoles, quadrupoles) relative to the trace of its data block
      !> (order >= 1); positive
      real(wp) :: multipole_restraint = 1.0e-7_wp

      !* ------------------------ Reference charges and bounds ------------------------ *!

      !> Optional fit radii, bohr (natom); default 1.2-scaled Bondi radii
      real(wp), allocatable :: radii(:)
      !> Optional reference charges, e (natom); default total charge / natom
      real(wp), allocatable :: reference_charges(:)
      !> Optional thresholds for the excess-charge penalty (order 0), e (natom)
      real(wp), allocatable :: charge_thresholds(:)
      !> Optional lower charge bounds (order 0), e (natom); unbounded by default
      real(wp), allocatable :: lower_bounds(:)
      !> Optional upper charge bounds (order 0), e (natom); unbounded by default
      real(wp), allocatable :: upper_bounds(:)

      !* ----------------------------- Updated solute data ---------------------------- *!

      !> Updated nuclear coordinates, bohr (3, natom)
      real(wp), allocatable, private :: atom_xyz(:, :)
      !> Updated fit radii, bohr (natom)
      real(wp), allocatable, private :: radius(:)
      !> Updated reference charges, e (natom)
      real(wp), allocatable, private :: reference(:)
      !> Updated excess-charge penalty thresholds, e (natom)
      real(wp), allocatable, private :: threshold(:)
      !> Updated lower charge bounds, e (natom)
      real(wp), allocatable, private :: lower(:)
      !> Updated upper charge bounds, e (natom)
      real(wp), allocatable, private :: upper(:)
      !> Structure's total charge, e
      real(wp), private :: total_charge = 0.0_wp

      !* ------------------------------ Fit of the update ----------------------------- *!

      !> Fit on the volume grid, absent until a successful `update_grid`
      type(ec_fit_type), allocatable, private :: fit
   contains

      !  Term lifecycle
      procedure :: name => ec_charges_name
      procedure :: update => ec_charges_update
      procedure :: update_grid_1d => ec_charges_update_grid_1d
      procedure :: update_grid_3d => ec_charges_update_grid_3d

      ! Field and charge coverage
      procedure :: is_host_fed => ec_charges_is_host_fed
      procedure :: has_field => ec_charges_has_field
      procedure :: charges_covered => ec_charges_covered
      procedure :: charge_label => ec_charges_label

      ! Host requirements
      procedure :: declare_pass_1d => ec_charges_declare_1d
      procedure :: declare_pass_3d => ec_charges_declare_3d

      ! Potential evaluation and adjoint
      procedure :: tail_charges => ec_charges_tail
      procedure :: tail_multipoles => ec_charges_tail_multipoles
      procedure :: field_3d => ec_charges_field
      procedure :: accumulate_adjoint_3d => ec_charges_adjoint
   end type ec_charges_type

contains

   !> Diagnostic name
   !>
   !> @param[in] self  term
   pure function ec_charges_name(self) result(name)
      !> Term
      class(ec_charges_type), intent(in) :: self
      !> Name
      character(len=potential_name_len) :: name
      name = "ec_charges"
   end function ec_charges_name

   !> Host-fed by construction
   !>
   !> @param[in] self  term
   pure function ec_charges_is_host_fed(self) result(host_fed)
      !> Term
      class(ec_charges_type), intent(in) :: self
      !> Host-fed flag
      logical :: host_fed
      host_fed = .true.
   end function ec_charges_is_host_fed

   !> Supplies the full host field
   !>
   !> @param[in] self  term
   pure function ec_charges_has_field(self) result(has)
      !> Term
      class(ec_charges_type), intent(in) :: self
      !> Field presence
      logical :: has
      has = .true.
   end function ec_charges_has_field

   !> Covers every atom after update
   !>
   !> @param[in] self   term
   !> @param[in] natom  number of atoms
   pure function ec_charges_covered(self, natom) result(covered)
      !> Term
      class(ec_charges_type), intent(in) :: self
      !> Number of atoms
      integer, intent(in) :: natom
      !> Charge coverage (natom)
      logical :: covered(natom)
      covered = .false.
      if (allocated(self%atom_xyz)) covered = size(self%atom_xyz, 2) == natom
   end function ec_charges_covered

   !> Charge-source label
   !>
   !> @param[in] self  term
   pure function ec_charges_label(self) result(label)
      !> Term
      class(ec_charges_type), intent(in) :: self
      !> Label
      character(len=charge_label_len) :: label
      label = "EC"
      if (self%multipole_order == 1) label = "EC+dipoles"
      if (self%multipole_order >= 2) label = "EC+quadrupoles"
   end function ec_charges_label

   !> Record the structure and validate charge restraints
   !>
   !> @param[in,out] self        term
   !> @param[in]     mol         solute structure
   !> @param[out]    error       invalid settings, structure or infeasible bounds
   !> @param[in]     solvent_id  unused; EC serves a solute
   subroutine ec_charges_update(self, mol, error, solvent_id)
      !> Term
      class(ec_charges_type), intent(inout) :: self
      !> Solute structure
      class(structure_type), intent(in) :: mol
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      !> Unused solvent id
      integer, intent(in), optional :: solvent_id
      real(wp) :: settings(5)
      integer :: i, n
      if (allocated(self%fit)) deallocate (self%fit)
      if (allocated(self%atom_xyz)) deallocate (self%atom_xyz)
      if (allocated(self%radius)) deallocate (self%radius)
      if (allocated(self%reference)) deallocate (self%reference, self%threshold, self%lower, self%upper)
      settings = [self%inner_scale, self%outer_distance, self%switch_width, &
         & self%restraint_strength, self%charge_penalty]
      if (.not. all(ieee_is_finite(settings))) then
         call fatal_error(error, "EC fit settings must be finite")
         return
      end if
      if (any(settings(1:4) <= 0.0_wp) .or. self%charge_penalty < 0.0_wp) then
         call fatal_error(error, "EC fit requires positive shell settings and restraint, nonnegative penalty")
         return
      end if
      if (self%multipole_order < 0 .or. self%multipole_order > 2) then
         call fatal_error(error, "EC multipole_order must be 0 (charges), 1 (charges + dipoles) or "// &
            & "2 (charges + dipoles + quadrupoles)")
         return
      end if
      if (self%multipole_order >= 1) then
         if (.not. ieee_is_finite(self%multipole_restraint) .or. self%multipole_restraint <= 0.0_wp) then
            call fatal_error(error, "EC multipole fit requires a positive, finite multipole_restraint")
            return
         end if
         if (allocated(self%lower_bounds) .or. allocated(self%upper_bounds) .or. allocated(self%charge_thresholds)) then
            call fatal_error(error, "EC multipole fit (order >= 1) takes no charge bounds or thresholds")
            return
         end if
      end if
      n = mol%nat
      if (n < 1 .or. .not. ieee_is_finite(mol%charge)) then
         call fatal_error(error, "EC fit needs atoms and a finite total charge")
         return
      end if
      if (.not. all(ieee_is_finite(mol%xyz))) then
         call fatal_error(error, "EC fit needs finite nuclear coordinates")
         return
      end if
      call check_setting(self%radii, n, "radii", error)
      if (.not. allocated(error)) call check_setting(self%reference_charges, n, "reference charges", error)
      if (.not. allocated(error)) call check_setting(self%charge_thresholds, n, "charge thresholds", error)
      if (.not. allocated(error)) call check_setting(self%lower_bounds, n, "lower bounds", error)
      if (.not. allocated(error)) call check_setting(self%upper_bounds, n, "upper bounds", error)
      if (allocated(error)) return
      allocate (self%radius(n))
      if (allocated(self%radii)) then
         self%radius = self%radii
      else
         do i = 1, n
            call get_radius(mol%num(mol%id(i)), rad_type%gauss, self%radius(i), error)
            if (allocated(error)) return
         end do
      end if
      if (any(self%radius <= 0.0_wp)) then
         call fatal_error(error, "EC fit radii must be positive")
         return
      end if
      allocate (self%reference(n), self%threshold(n), self%lower(n), self%upper(n))
      self%reference = mol%charge/real(n, wp)
      if (allocated(self%reference_charges)) self%reference = self%reference_charges
      do i = 1, n
         self%threshold(i) = 0.5_wp*real(mol%num(mol%id(i)), wp)
         if (mol%num(mol%id(i)) == 1 .or. mol%num(mol%id(i)) == 3) then
            self%threshold(i) = real(mol%num(mol%id(i)), wp)
         end if
      end do
      if (allocated(self%charge_thresholds)) self%threshold = self%charge_thresholds
      self%lower = -huge(1.0_wp)/(4.0_wp*real(n, wp))
      self%upper = -self%lower
      if (allocated(self%lower_bounds)) self%lower = self%lower_bounds
      if (allocated(self%upper_bounds)) self%upper = self%upper_bounds
      if (any(self%threshold <= 0.0_wp) .or. any(self%lower > self%upper) .or. &
         & sum(self%lower) > mol%charge .or. sum(self%upper) < mol%charge) then
         call fatal_error(error, "EC fit has invalid thresholds or bounds incompatible with the total charge")
         return
      end if
      self%total_charge = mol%charge
      self%atom_xyz = mol%xyz
   end subroutine ec_charges_update

   !> Validate an optional per-atom setting
   !>
   !> @param[in]  values  optional allocated values (natom)
   !> @param[in]  natom   number of atoms
   !> @param[in]  label   diagnostic label
   !> @param[out] error   invalid length or nonfinite value
   subroutine check_setting(values, natom, label, error)
      !> Optional allocated values
      real(wp), allocatable, intent(in) :: values(:)
      !> Number of atoms
      integer, intent(in) :: natom
      !> Diagnostic label
      character(len=*), intent(in) :: label
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      if (.not. allocated(values)) return
      if (size(values) /= natom .or. .not. all(ieee_is_finite(values))) then
         call fatal_error(error, "EC "//label//" must be finite with one entry per atom")
      end if
   end subroutine check_setting

   !> Refuse a radial EC fit
   !>
   !> @param[in,out] self   updated term
   !> @param[in]     grid   radial grid
   !> @param[out]    error  always set
   subroutine ec_charges_update_grid_1d(self, grid, error)
      !> Updated term
      class(ec_charges_type), intent(inout) :: self
      !> Radial grid
      type(moist_math_grid_radial_type), intent(in) :: grid
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      call fatal_error(error, "EC charge fitting supports volume grids only")
   end subroutine ec_charges_update_grid_1d

   !> Build the fit on the volume grid of the update: mask, weights and restrained Hessian
   !>
   !> - Once per geometry; the grid is kept to refuse any other grid later
   !> - Hessian from per-thread block sums, added up serially
   !> - Restraint scaled by the mean diagonal of the data Hessian
   !>
   !> @param[in,out] self   updated term
   !> @param[in]     grid   volume grid of the owning model, updated to the structure
   !> @param[out]    error  term not updated or unusable grid
   subroutine ec_charges_update_grid_3d(self, grid, error)
      !> Updated term
      class(ec_charges_type), intent(inout) :: self
      !> Volume grid of the owning model
      class(moist_math_grid_3d_type), intent(in) :: grid
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      type(ec_fit_type), allocatable :: fit
      !> Fit mask and weights; plain arrays inside the parallel regions, moved into the fit after
      real(wp), allocatable :: mask(:), weight(:)
      !> Per-thread Hessian sums (natom, natom, nthreads)
      real(wp), allocatable :: h_t(:, :, :)
      integer :: n, a, ib, nblock, g0, g1, it, nt
      if (allocated(self%fit)) deallocate (self%fit)
      if (.not. allocated(self%atom_xyz)) then
         call fatal_error(error, "EC term is not updated")
         return
      end if
      if (grid%ngrid < 1 .or. .not. allocated(grid%xyz) .or. .not. allocated(grid%w)) then
         call fatal_error(error, "EC fit needs volume grid coordinates and weights")
         return
      end if
      if (any(shape(grid%xyz) /= [3, grid%ngrid]) .or. size(grid%w) /= grid%ngrid) then
         call fatal_error(error, "EC fit grid storage does not match its point count")
         return
      end if
      if (.not. all(ieee_is_finite(grid%xyz)) .or. .not. all(ieee_is_finite(grid%w)) .or. any(grid%w < 0.0_wp)) then
         call fatal_error(error, "EC fit needs finite coordinates and nonnegative volume weights")
         return
      end if
      n = size(self%atom_xyz, 2)
      nt = max(1, grid%team_size())
      allocate (mask(grid%ngrid))
      nblock = (grid%ngrid + block_size - 1)/block_size
      !$omp parallel do default(shared) schedule(static) num_threads(nt) private(ib, g0, g1)
      do ib = 1, nblock
         g0 = (ib - 1)*block_size + 1
         g1 = min(ib*block_size, grid%ngrid)
         call mask_block(self, grid%xyz(:, g0:g1), mask(g0:g1))
      end do
      !$omp end parallel do
      allocate (fit)
      fit%normalization = sum(grid%w*mask)
      if (.not. ieee_is_finite(fit%normalization) .or. fit%normalization <= tiny(1.0_wp)) then
         call fatal_error(error, "EC fit has no positively weighted samples in its fit shell")
         return
      end if
      weight = grid%w*mask/fit%normalization
      fit%xyz = grid%xyz
      fit%volume = grid%w
      fit%nthreads = nt
      call move_alloc(mask, fit%mask)
      call move_alloc(weight, fit%weight)
      ! The multipole fit replaces the charge-only Hessian
      if (self%multipole_order >= 1) then
         call build_multipole_hessian(self, fit, nblock, nt, error)
         if (allocated(error)) return
         call move_alloc(fit, self%fit)
         return
      end if
      allocate (h_t(n, n, nt), source=0.0_wp)
      !$omp parallel do default(shared) schedule(static) num_threads(nt) private(ib, g0, g1, it)
      do ib = 1, nblock
         g0 = (ib - 1)*block_size + 1
         g1 = min(ib*block_size, grid%ngrid)
         it = 1
!$       it = omp_get_thread_num() + 1
         call hessian_block(self, fit%xyz(:, g0:g1), fit%weight(g0:g1), h_t(:, :, it))
      end do
      !$omp end parallel do
      fit%h = sum(h_t, dim=3)
      fit%restraint = 0.0_wp
      do a = 1, n
         fit%restraint = fit%restraint + fit%h(a, a)
      end do
      fit%restraint = self%restraint_strength*fit%restraint/real(n, wp)
      do a = 1, n
         fit%h(a, a) = fit%h(a, a) + fit%restraint
      end do
      call move_alloc(fit, self%fit)
   end subroutine ec_charges_update_grid_3d

   !> Restrained Hessian of the multipole fit, factored once per geometry
   !>
   !> - Per-thread block Gram products (lower triangle), added up serially
   !> - Charge, dipole and quadrupole blocks each restrained relative to the mean diagonal of their data block
   !> - Stores the Cholesky factor and H^-1 of the charge-sum direction; every solve is then one potrs
   !>
   !> @param[in]     self    updated term
   !> @param[in,out] fit     fit with mask, weights and grid
   !> @param[in]     nblock  number of grid blocks
   !> @param[in]     nt      team size
   !> @param[out]    error   Hessian not positive definite
   subroutine build_multipole_hessian(self, fit, nblock, nt, error)
      !> Updated term
      class(ec_charges_type), intent(in) :: self
      !> Fit in construction
      type(ec_fit_type), intent(inout) :: fit
      !> Number of grid blocks
      integer, intent(in) :: nblock
      !> Team size
      integer, intent(in) :: nt
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: h_t(:, :, :), rhs(:, :)
      real(wp) :: lq, lp, lquad
      integer :: n, m, a, ib, g0, g1, it, ngrid, info
      n = size(self%atom_xyz, 2)
      m = fit_size(n, self%multipole_order)
      ngrid = size(fit%weight)
      allocate (h_t(m, m, nt), source=0.0_wp)
      !$omp parallel do default(shared) schedule(static) num_threads(nt) private(ib, g0, g1, it)
      do ib = 1, nblock
         g0 = (ib - 1)*block_size + 1
         g1 = min(ib*block_size, ngrid)
         it = 1
!$       it = omp_get_thread_num() + 1
         call multipole_hessian_block(self, fit%xyz(:, g0:g1), fit%weight(g0:g1), h_t(:, :, it))
      end do
      !$omp end parallel do
      fit%factor_mp = sum(h_t, dim=3)
      deallocate (h_t)
      fit%trace_q = 0.0_wp
      fit%trace_p = 0.0_wp
      fit%trace_quad = 0.0_wp
      do a = 1, n
         fit%trace_q = fit%trace_q + fit%factor_mp(a, a)
      end do
      do a = n + 1, 4*n
         fit%trace_p = fit%trace_p + fit%factor_mp(a, a)
      end do
      do a = 4*n + 1, m
         fit%trace_quad = fit%trace_quad + fit%factor_mp(a, a)
      end do
      lq = self%multipole_restraint*fit%trace_q/real(n, wp)
      lp = self%multipole_restraint*fit%trace_p/real(3*n, wp)
      lquad = self%multipole_restraint*fit%trace_quad/real(5*n, wp)
      do a = 1, n
         fit%factor_mp(a, a) = fit%factor_mp(a, a) + lq
      end do
      fit%restraint_mp = lq
      do a = n + 1, 4*n
         fit%factor_mp(a, a) = fit%factor_mp(a, a) + lp
      end do
      do a = 4*n + 1, m
         fit%factor_mp(a, a) = fit%factor_mp(a, a) + lquad
      end do
      call potrf(fit%factor_mp, info, uplo="l")
      if (info /= 0) then
         call fatal_error(error, "EC atomic-multipole fit: Hessian factorization failed")
         return
      end if
      allocate (rhs(m, 1), source=0.0_wp)
      rhs(1:n, 1) = 1.0_wp
      call potrs(fit%factor_mp, rhs, info, uplo="l")
      if (info /= 0) then
         call fatal_error(error, "EC atomic-multipole fit: constraint solve failed")
         return
      end if
      fit%unit_mp = rhs(:, 1)
   end subroutine build_multipole_hessian

   !> Refuse a radial EC fit
   !>
   !> @param[in,out] self      term
   !> @param[in]     grid      radial grid
   !> @param[in,out] coupling  coupling in registration
   !> @param[out]    error     always set
   subroutine ec_charges_declare_1d(self, grid, coupling, error)
      !> Term
      class(ec_charges_type), intent(inout) :: self
      !> Radial grid
      type(moist_math_grid_radial_type), intent(in) :: grid
      !> Coupling in registration
      type(coupling_type), intent(inout) :: coupling
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      call fatal_error(error, "EC charge fitting supports volume grids only")
   end subroutine ec_charges_declare_1d

   !> Declare the host potential on the grid of the update
   !>
   !> - phi in every phase, dphi_dr in the gradient phase
   !> - No rebuild: the fit belongs to `update_grid`
   !>
   !> @param[in,out] self      term updated with a volume grid
   !> @param[in]     grid      volume grid
   !> @param[in,out] coupling  coupling in registration, scope already set by the potential
   !> @param[out]    error     fit not built, another grid or failed declaration
   subroutine ec_charges_declare_3d(self, grid, coupling, error)
      !> Term updated with a volume grid
      class(ec_charges_type), intent(inout) :: self
      !> Volume grid
      class(moist_math_grid_3d_type), intent(in) :: grid
      !> Coupling in registration
      type(coupling_type), intent(inout) :: coupling
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      type(point_potential_request_type) :: request
      integer :: ip
      call require_fit_grid(self, grid, error)
      if (allocated(error)) return
      do ip = 1, size(all_phases)
         call request_require(request, all_phases(ip), "phi", error)
         if (allocated(error)) return
      end do
      call request_require(request, moist_phase_gradient, "dphi_dr", error)
      if (.not. allocated(error)) call coupling_register(coupling, "potential", request, error)
   end subroutine ec_charges_declare_3d

   !> Require the fit and the very grid it was built on
   !>
   !> @param[in]  self   term
   !> @param[in]  grid   volume grid
   !> @param[out] error  fit not built or a grid differing from the grid of the update
   subroutine require_fit_grid(self, grid, error)
      !> Term
      class(ec_charges_type), intent(in) :: self
      !> Volume grid
      class(moist_math_grid_3d_type), intent(in) :: grid
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      if (.not. allocated(self%fit)) then
         call fatal_error(error, "EC fit is not built; update the potential with a volume grid")
         return
      end if
      if (.not. allocated(grid%xyz) .or. .not. allocated(grid%w)) then
         call fatal_error(error, "EC grid has no coordinates or weights")
         return
      end if
      if (any(shape(grid%xyz) /= shape(self%fit%xyz)) .or. size(grid%w) /= size(self%fit%volume)) then
         call fatal_error(error, "EC grid differs from the grid of its update")
         return
      end if
      if (any(abs(grid%xyz - self%fit%xyz) > 0.0_wp) .or. any(abs(grid%w - self%fit%volume) > 0.0_wp)) then
         call fatal_error(error, "EC grid differs from the grid of its update")
      end if
   end subroutine require_fit_grid

   !> Fit mask of a block of grid points
   !>
   !> @param[in]  self  updated term
   !> @param[in]  xyz   grid points of the block, bohr (3, nb)
   !> @param[out] mask  fit mask (nb)
   subroutine mask_block(self, xyz, mask)
      !> Updated term
      class(ec_charges_type), intent(in) :: self
      !> Grid points of the block
      real(wp), intent(in) :: xyz(:, :)
      !> Fit mask
      real(wp), intent(out) :: mask(:)
      integer :: i
      do i = 1, size(xyz, 2)
         call fit_mask(self, xyz(:, i), mask(i))
      end do
   end subroutine mask_block

   !> Add the weighted outer products of a block's basis rows to a Hessian sum
   !>
   !> @param[in]     self    updated term
   !> @param[in]     xyz     grid points of the block, bohr (3, nb)
   !> @param[in]     weight  normalized fitting weights of the block (nb)
   !> @param[in,out] h       Hessian sum, 1/bohr**2 (natom, natom)
   subroutine hessian_block(self, xyz, weight, h)
      !> Updated term
      class(ec_charges_type), intent(in) :: self
      !> Grid points of the block
      real(wp), intent(in) :: xyz(:, :)
      !> Normalized fitting weights of the block
      real(wp), intent(in) :: weight(:)
      !> Hessian sum
      real(wp), intent(inout) :: h(:, :)
      ! TODO: check ifx stack/heap handling of this automatic array inside the OpenMP region
      real(wp) :: row(size(self%atom_xyz, 2))
      integer :: i, a, b
      do i = 1, size(xyz, 2)
         if (weight(i) <= 0.0_wp) cycle
         do a = 1, size(row)
            row(a) = 1.0_wp/norm2(xyz(:, i) - self%atom_xyz(:, a))
         end do
         do b = 1, size(row)
            do a = 1, size(row)
               h(a, b) = h(a, b) + weight(i)*row(a)*row(b)
            end do
         end do
      end do
   end subroutine hessian_block

   !> Basis product y = A x on the fit grid; zero where the mask vanishes
   !>
   !> @param[in]  self  term with a built fit
   !> @param[in]  x     atom values (natom)
   !> @param[out] y     grid values (ngrid)
   subroutine apply_basis(self, x, y)
      !> Term with a built fit
      class(ec_charges_type), intent(in) :: self
      !> Atom values
      real(wp), intent(in) :: x(:)
      !> Grid values
      real(wp), allocatable, intent(out) :: y(:)
      integer :: g, a
      allocate (y(size(self%fit%mask)))
      !$omp parallel do default(shared) schedule(static) num_threads(self%fit%nthreads) private(g, a)
      do g = 1, size(y)
         y(g) = 0.0_wp
         if (self%fit%mask(g) <= 0.0_wp) cycle
         do a = 1, size(x)
            y(g) = y(g) + x(a)/norm2(self%fit%xyz(:, g) - self%atom_xyz(:, a))
         end do
      end do
      !$omp end parallel do
   end subroutine apply_basis

   !> Transposed basis product x = A^T y on the fit grid, from per-thread block sums
   !>
   !> @param[in]  self  term with a built fit
   !> @param[in]  y     grid values (ngrid)
   !> @param[out] x     atom values (natom)
   subroutine apply_basis_transpose(self, y, x)
      !> Term with a built fit
      class(ec_charges_type), intent(in) :: self
      !> Grid values
      real(wp), intent(in) :: y(:)
      !> Atom values
      real(wp), allocatable, intent(out) :: x(:)
      !> Per-thread sums (natom, nthreads)
      real(wp), allocatable :: x_t(:, :)
      integer :: ib, nblock, g, a, it
      allocate (x_t(size(self%atom_xyz, 2), self%fit%nthreads), source=0.0_wp)
      nblock = (size(y) + block_size - 1)/block_size
      !$omp parallel do default(shared) schedule(static) num_threads(self%fit%nthreads) private(ib, g, a, it)
      do ib = 1, nblock
         it = 1
!$       it = omp_get_thread_num() + 1
         do g = (ib - 1)*block_size + 1, min(ib*block_size, size(y))
            if (self%fit%mask(g) <= 0.0_wp) cycle
            do a = 1, size(x_t, 1)
               x_t(a, it) = x_t(a, it) + y(g)/norm2(self%fit%xyz(:, g) - self%atom_xyz(:, a))
            end do
         end do
      end do
      !$omp end parallel do
      x = sum(x_t, dim=2)
   end subroutine apply_basis_transpose

   !> Quintic smoothstep and its derivative
   !>
   !> - Zero at or below t = 0, one at or above t = 1
   !> - Continuous first and second derivatives
   !>
   !> @param[in]  t       transition coordinate
   !> @param[out] switch  switch value
   !> @param[out] deriv   derivative with respect to t
   elemental subroutine smoothstep(t, switch, deriv)
      !> Transition coordinate
      real(wp), intent(in) :: t
      !> Switch value
      real(wp), intent(out) :: switch
      !> Derivative with respect to t
      real(wp), intent(out) :: deriv
      switch = 0.0_wp
      deriv = 0.0_wp
      if (t <= 0.0_wp) return
      switch = 1.0_wp
      if (t >= 1.0_wp) return
      switch = t**3*(10.0_wp + t*(-15.0_wp + 6.0_wp*t))
      deriv = 30.0_wp*t**2*(1.0_wp - t)**2
   end subroutine smoothstep

   !> Products of all other entries, without division
   !>
   !> @param[in] f  factors (n)
   pure function others(f) result(p)
      !> Factors
      real(wp), intent(in) :: f(:)
      !> Product of every factor but the own one (n)
      real(wp) :: p(size(f))
      real(wp) :: running
      integer :: a
      running = 1.0_wp
      do a = 1, size(f)
         p(a) = running
         running = running*f(a)
      end do
      running = 1.0_wp
      do a = size(f), 1, -1
         p(a) = p(a)*running
         running = running*f(a)
      end do
   end function others

   !> Fit mask of a point and its derivatives by the nuclear distances
   !>
   !> - Mask prod_a s_a * (1 - prod_a o_a), a CHELPG-like shell around the solute
   !> - s_a: zero within inner_scale * radius_a, one a switch width further out
   !> - o_a: one beyond radius_a + outer_distance, zero a switch width further in
   !>
   !> @param[in]  self   updated term
   !> @param[in]  point  volume point, bohr (3)
   !> @param[out] mask   fit mask
   !> @param[out] dmask  optional derivatives by the nuclear distances, 1/bohr (natom)
   subroutine fit_mask(self, point, mask, dmask)
      !> Updated term
      class(ec_charges_type), intent(in) :: self
      !> Volume point
      real(wp), intent(in) :: point(3)
      !> Fit mask
      real(wp), intent(out) :: mask
      !> Optional derivatives by the nuclear distances
      real(wp), intent(out), optional :: dmask(:)
      real(wp) :: r(size(self%radius)), inner(size(r)), d_inner(size(r)), outer(size(r)), d_outer(size(r))
      real(wp) :: shell
      integer :: a
      do a = 1, size(r)
         r(a) = norm2(point - self%atom_xyz(:, a))
      end do
      call smoothstep((r - self%inner_scale*self%radius)/self%switch_width, inner, d_inner)
      call smoothstep((r - self%radius - self%outer_distance)/self%switch_width + 1.0_wp, outer, d_outer)
      shell = 1.0_wp - product(outer)
      mask = product(inner)*shell
      if (present(dmask)) dmask = (d_inner*others(inner)*shell - product(inner)*d_outer*others(outer))/self%switch_width
   end subroutine fit_mask

   !> Read and validate the current host potential
   !>
   !> @param[in]  self   declared term
   !> @param[in]  view   scoped coupling view
   !> @param[out] phi    potential, Hartree/e (ngrid)
   !> @param[out] error  missing fit, missing potential or invalid values
   subroutine read_potential(self, view, phi, error)
      !> Declared term
      class(ec_charges_type), intent(in) :: self
      !> Scoped coupling view
      type(coupling_view_type), intent(in) :: view
      !> Potential
      real(wp), allocatable, intent(out) :: phi(:)
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      if (.not. allocated(self%fit)) then
         call fatal_error(error, "EC fit is not built; update the potential with a volume grid")
         return
      end if
      call view%read("potential", "phi", phi, error)
      if (allocated(error)) return
      if (size(phi) /= size(self%fit%weight)) then
         call fatal_error(error, "EC host potential does not match the fit grid")
      else if (.not. all(ieee_is_finite(phi))) then
         call fatal_error(error, "EC host potential must be finite")
      end if
      if (allocated(error)) deallocate (phi)
   end subroutine read_potential

   !> Fit tail charges from the current host potential
   !>
   !> @param[in]  self   declared term
   !> @param[in]  view   scoped coupling view
   !> @param[out] q      fitted charges, e (natom)
   !> @param[out] error  invalid host potential or failed constrained solve
   subroutine ec_charges_tail(self, view, q, error)
      !> Declared term
      class(ec_charges_type), intent(in) :: self
      !> Scoped coupling view
      type(coupling_view_type), intent(in) :: view
      !> Fitted charges
      real(wp), allocatable, intent(out) :: q(:)
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: phi(:)
      integer, allocatable :: active(:)
      real(wp), allocatable :: p(:, :), x(:)
      ! TODO: cache q and the active set per host answer; tail_charges and the adjoint refit every call
      call read_potential(self, view, phi, error)
      if (allocated(error)) return
      if (self%multipole_order >= 1) then
         call solve_multipole_fit(self, phi, x, error)
         if (.not. allocated(error)) call unpack_multipoles(self, x, q, p)
      else
         call solve_fit(self, phi, q, active, error)
      end if
   end subroutine ec_charges_tail

   !> Fit tail charges and, from multipole_order 1, atomic tail multipoles in one solve
   !>
   !> @param[in]  self   declared term
   !> @param[in]  view   scoped coupling view
   !> @param[out] q      fitted charges, e (natom)
   !> @param[out] p      fitted point multipoles: dipoles (3, natom) at order 1; dipoles and second moments
   !>                    (9, natom: x, y, z, xx, yy, zz, xy, xz, yz) at order 2; unallocated at order 0
   !> @param[out] error  invalid host potential or failed solve
   subroutine ec_charges_tail_multipoles(self, view, q, p, error)
      !> Declared term
      class(ec_charges_type), intent(in) :: self
      !> Scoped coupling view
      type(coupling_view_type), intent(in) :: view
      !> Fitted charges
      real(wp), allocatable, intent(out) :: q(:)
      !> Fitted point multipoles
      real(wp), allocatable, intent(out) :: p(:, :)
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: phi(:), x(:)
      if (self%multipole_order < 1) then
         call ec_charges_tail(self, view, q, error)
         return
      end if
      call read_potential(self, view, phi, error)
      if (.not. allocated(error)) call solve_multipole_fit(self, phi, x, error)
      if (.not. allocated(error)) call unpack_multipoles(self, x, q, p)
   end subroutine ec_charges_tail_multipoles

   !> Supply the full host field, independently of the fitted tail charges
   !>
   !> @param[in]  self     declared term
   !> @param[in]  grid     volume grid
   !> @param[in]  view     scoped coupling view
   !> @param[out] phi      host potential, Hartree/e (ngrid)
   !> @param[out] error    fit not built, another grid, or missing or invalid host outputs
   !> @param[out] dphi_dr  optional point derivative, Hartree/(e bohr) (3, ngrid)
   subroutine ec_charges_field(self, grid, view, phi, error, dphi_dr)
      !> Declared term
      class(ec_charges_type), intent(in) :: self
      !> Volume grid
      class(moist_math_grid_3d_type), intent(in) :: grid
      !> Scoped coupling view
      type(coupling_view_type), intent(in) :: view
      !> Host potential
      real(wp), allocatable, intent(out) :: phi(:)
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      !> Optional point derivative
      real(wp), allocatable, intent(out), optional :: dphi_dr(:, :)
      call require_fit_grid(self, grid, error)
      if (allocated(error)) return
      call read_potential(self, view, phi, error)
      if (allocated(error)) return
      if (.not. present(dphi_dr)) return
      call view%read("potential", "dphi_dr", dphi_dr, error)
      if (allocated(error)) return
      if (any(shape(dphi_dr) /= [3, grid%ngrid])) then
         call fatal_error(error, "EC potential derivative does not match the volume grid")
         return
      end if
      if (.not. all(ieee_is_finite(dphi_dr))) call fatal_error(error, "EC potential derivative must be finite")
   end subroutine ec_charges_field

   !> Reverse the constrained fit and the full-field evaluation
   !>
   !> - Derivatives use the current active constraints; charge-penalty kinks are piecewise differentiable
   !> - The relative restraint moves with the weights and points through trace(H_data)
   !>
   !> @param[in,out] self          declared term
   !> @param[in]     grid          volume grid
   !> @param[in]     view          scoped coupling view
   !> @param[in]     w_phi         adjoint of the full field (ngrid)
   !> @param[in]     w_qinf        adjoint of fitted tail charges (natom)
   !> @param[in,out] response      potential adjoint for the host
   !> @param[out]    error         invalid shape, stale geometry or failed solve
   !> @param[in,out] grid_adjoint  optional position and quadrature-weight adjoints
   !> @param[in,out] gradient      optional explicit nuclear gradient, Hartree/bohr (3, natom)
   subroutine ec_charges_adjoint(self, grid, view, w_phi, w_qinf, response, error, grid_adjoint, gradient, &
         & w_pinf)
      !> Declared term
      class(ec_charges_type), intent(inout) :: self
      !> Volume grid
      class(moist_math_grid_3d_type), intent(in) :: grid
      !> Scoped coupling view
      type(coupling_view_type), intent(in) :: view
      !> Adjoint of the full field
      real(wp), intent(in) :: w_phi(:)
      !> Adjoint of fitted tail charges
      real(wp), intent(in) :: w_qinf(:)
      !> Potential adjoint for the host
      type(response_type), intent(inout) :: response
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      !> Optional volume adjoints
      type(volume_adjoint_type), intent(inout), optional :: grid_adjoint
      !> Optional explicit nuclear gradient
      real(wp), intent(inout), optional :: gradient(:, :)
      !> Optional adjoint of the tail point multipoles, (3 or 9, natom); absent when the side has none
      real(wp), intent(in), optional :: w_pinf(:, :)
      type(potential_adjoint_response_type) :: item
      real(wp), allocatable :: phi(:), dphi(:, :), q(:), v(:), residual(:), t(:), w_raw(:), w_xyz(:, :), w_w(:)
      real(wp), allocatable :: inverse_square(:), dmask(:), zeros(:)
      integer, allocatable :: active(:)
      real(wp) :: multiplier, d(3), dr(3), r, w_a, mask, restraint
      integer :: n, g, a
      ! Grid motion needs dphi_dr, a gradient-phase output; refused elsewhere instead of zeros
      if (present(grid_adjoint)) then
         call ec_charges_field(self, grid, view, phi, error, dphi)
      else
         call ec_charges_field(self, grid, view, phi, error)
      end if
      if (allocated(error)) return
      n = size(self%atom_xyz, 2)
      if (size(w_phi) /= grid%ngrid .or. size(w_qinf) /= n) then
         call fatal_error(error, "EC field or tail-charge adjoint has the wrong length")
         return
      end if
      if (present(gradient)) then
         if (any(shape(gradient) /= [3, n])) then
            call fatal_error(error, "EC nuclear gradient has the wrong shape")
            return
         end if
      end if
      if (self%multipole_order >= 1) then
         item%w_phi = w_phi
         call multipole_fit_adjoint(self, grid, phi, w_qinf, item, error, w_pinf, grid_adjoint, gradient, dphi)
         if (allocated(error)) return
         call response_accumulate(response, item, error)
         return
      end if
      ! TODO: reuse the charges and active set of tail_charges instead of refitting
      call solve_fit(self, phi, q, active, error)
      if (allocated(error)) return
      allocate (zeros(n), source=0.0_wp)
      call solve_face(self%fit%h, w_qinf, zeros, active, 0.0_wp, v, multiplier, error)
      if (allocated(error)) return
      call apply_basis(self, q, residual)
      residual = phi - residual
      call apply_basis(self, v, t)
      item%w_phi = w_phi + self%fit%weight*t
      if (present(grid_adjoint) .or. present(gradient)) then
         ! lambda = restraint_strength/natom sum_g weight_g sum_a 1/r_ga**2 enters as v.(reference - q)
         restraint = self%restraint_strength/real(n, wp)*dot_product(v, self%reference - q)
         allocate (w_xyz(3, grid%ngrid), source=0.0_wp)
         allocate (inverse_square(grid%ngrid), source=0.0_wp)
         allocate (dmask(n))
         do g = 1, grid%ngrid
            if (self%fit%mask(g) <= 0.0_wp) cycle
            do a = 1, n
               inverse_square(g) = inverse_square(g) + 1.0_wp/sum((grid%xyz(:, g) - self%atom_xyz(:, a))**2)
            end do
         end do
         ! Adjoint of the unnormalized weights, mean removed by the normalization
         w_raw = residual*t + restraint*inverse_square
         w_raw = (w_raw - sum(self%fit%weight*w_raw))/self%fit%normalization
         w_w = self%fit%mask*w_raw
         ! TODO: parallelize this per-point loop (per-thread gradient buffers); last serial O(ngrid natom) part
         do g = 1, grid%ngrid
            ! Mask derivatives vanish wherever the mask does
            if (self%fit%mask(g) <= 0.0_wp) cycle
            call fit_mask(self, grid%xyz(:, g), mask, dmask)
            do a = 1, n
               d = grid%xyz(:, g) - self%atom_xyz(:, a)
               r = norm2(d)
               w_a = self%fit%weight(g)*((residual(g)*v(a) - t(g)*q(a))/r**3 + 2.0_wp*restraint/r**4)
               dr = (w_raw(g)*grid%w(g)*dmask(a)/r - w_a)*d
               w_xyz(:, g) = w_xyz(:, g) + dr
               if (present(gradient)) gradient(:, a) = gradient(:, a) - dr
            end do
         end do
         if (present(grid_adjoint)) then
            do g = 1, grid%ngrid
               w_xyz(:, g) = w_xyz(:, g) + item%w_phi(g)*dphi(:, g)
            end do
            call grid_adjoint%add_weights(error, w_xyz=w_xyz, w_w=w_w)
            if (allocated(error)) return
         end if
      end if
      call response_accumulate(response, item, error)
   end subroutine ec_charges_adjoint

   !> Minimize the restrained fit with exact total charge and piecewise linear penalties
   !>
   !> Active codes: -1/1 hard lower/upper, -2/2 negative/positive penalty kink, 3 fixed
   !>
   !> @param[in]  self    declared term
   !> @param[in]  phi     host potential, Hartree/e (ngrid)
   !> @param[out] q       fitted charges, e (natom)
   !> @param[out] active  active constraints (natom)
   !> @param[out] error   failed constrained solve
   subroutine solve_fit(self, phi, q, active, error)
      !> Declared term
      class(ec_charges_type), intent(in) :: self
      !> Host potential
      real(wp), intent(in) :: phi(:)
      !> Fitted charges
      real(wp), allocatable, intent(out) :: q(:)
      !> Active constraints
      integer, allocatable, intent(out) :: active(:)
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: b(:), candidate(:), direction(:), rhs(:), lo(:), hi(:), grad(:)
      integer, allocatable :: region(:)
      real(wp) :: left, right, shift, step, alpha, ratio, nu, tol, low_nu, high_nu, gmin, gmax, violation, worst
      integer :: n, i, iter, hit, release, low_i, high_i, hit_code, release_dir
      n = size(self%reference)
      call apply_basis_transpose(self, self%fit%weight*phi, b)
      b = b + self%fit%restraint*self%reference
      allocate (q(n), active(n), region(n), lo(n), hi(n))
      q = min(self%upper, max(self%lower, self%reference))
      left = 0.0_wp
      right = 0.0_wp
      step = max(1.0_wp, abs(self%total_charge), maxval(abs(self%reference)))
      if (sum(q) < self%total_charge) then
         right = step
         do while (sum(min(self%upper, max(self%lower, self%reference + right))) < self%total_charge)
            right = 2.0_wp*right
         end do
      else if (sum(q) > self%total_charge) then
         left = -step
         do while (sum(min(self%upper, max(self%lower, self%reference + left))) > self%total_charge)
            left = 2.0_wp*left
         end do
      end if
      do iter = 1, 100
         shift = 0.5_wp*(left + right)
         q = min(self%upper, max(self%lower, self%reference + shift))
         if (sum(q) < self%total_charge) then
            left = shift
         else
            right = shift
         end if
      end do
      active = 0
      region = 0
      where (q < -self%threshold) region = -1
      where (q > self%threshold) region = 1
      where (q <= self%lower) active = -1
      where (q >= self%upper) active = 1
      where (self%lower >= self%upper) active = 3
      tol = 256.0_wp*epsilon(1.0_wp)*max(1.0_wp, maxval(abs(b)), self%charge_penalty)
      do iter = 1, 1000*n + 100
         if (any(active == 0)) then
            rhs = b - self%charge_penalty*real(region, wp)
            call solve_face(self%fit%h, rhs, q, active, self%total_charge, candidate, nu, error)
            if (allocated(error)) return
            direction = candidate - q
            lo = self%lower
            hi = self%upper
            ! A zero penalty has no kink to constrain the fit or its adjoint.
            if (self%charge_penalty > 0.0_wp) then
               where (region == -1) hi = min(hi, -self%threshold)
               where (region == 0) lo = max(lo, -self%threshold)
               where (region == 0) hi = min(hi, self%threshold)
               where (region == 1) lo = max(lo, self%threshold)
            end if
            alpha = 1.0_wp
            hit = 0
            hit_code = 0
            do i = 1, n
               if (active(i) /= 0) cycle
               if (candidate(i) < lo(i) .and. direction(i) < 0.0_wp) then
                  ratio = max(0.0_wp, (lo(i) - q(i))/direction(i))
                  if (ratio >= alpha) cycle
                  alpha = ratio
                  hit = i
                  hit_code = -1
                  if (lo(i) > self%lower(i)) hit_code = 2*region(i) - 2
                  if (region(i) == 1 .and. lo(i) > self%lower(i)) hit_code = 2
               else if (candidate(i) > hi(i) .and. direction(i) > 0.0_wp) then
                  ratio = max(0.0_wp, (hi(i) - q(i))/direction(i))
                  if (ratio >= alpha) cycle
                  alpha = ratio
                  hit = i
                  hit_code = 1
                  if (hi(i) < self%upper(i)) hit_code = 2
                  if (region(i) == -1 .and. hi(i) < self%upper(i)) hit_code = -2
               end if
            end do
            q = q + alpha*direction
            if (hit > 0) then
               active(hit) = hit_code
               select case (hit_code)
               case (-1)
                  q(hit) = self%lower(hit)
               case (1)
                  q(hit) = self%upper(hit)
               case (-2)
                  q(hit) = -self%threshold(hit)
               case (2)
                  q(hit) = self%threshold(hit)
               case default
                  call fatal_error(error, "EC fit encountered an invalid active constraint")
                  return
               end select
               cycle
            end if
         else
            ! All fixed: intersect the multiplier intervals of the active constraints
            grad = matmul(self%fit%h, q) - b
            low_nu = -huge(1.0_wp)
            high_nu = huge(1.0_wp)
            low_i = 0
            high_i = 0
            do i = 1, n
               if (active(i) == 3) cycle
               call penalty_interval(q(i), self%threshold(i), self%charge_penalty, gmin, gmax)
               gmin = gmin + grad(i)
               gmax = gmax + grad(i)
               if (active(i) /= 1 .and. -gmax > low_nu) then
                  low_nu = -gmax
                  low_i = i
               end if
               if (active(i) /= -1 .and. -gmin < high_nu) then
                  high_nu = -gmin
                  high_i = i
               end if
            end do
            if (low_nu <= high_nu + tol) return
            active(low_i) = 0
            active(high_i) = 0
            call release_region(q(low_i), self%threshold(low_i), 1, region(low_i))
            call release_region(q(high_i), self%threshold(high_i), -1, region(high_i))
            cycle
         end if
         grad = matmul(self%fit%h, q) - b + nu
         release = 0
         release_dir = 0
         worst = tol
         do i = 1, n
            if (active(i) == 0 .or. active(i) == 3) cycle
            call penalty_interval(q(i), self%threshold(i), self%charge_penalty, gmin, gmax)
            gmin = gmin + grad(i)
            gmax = gmax + grad(i)
            violation = 0.0_wp
            if (active(i) /= 1) violation = max(violation, -gmax)
            if (active(i) /= -1) violation = max(violation, gmin)
            if (violation <= worst) cycle
            worst = violation
            release = i
            release_dir = 1
            if (gmin > 0.0_wp) release_dir = -1
         end do
         if (release == 0) return
         active(release) = 0
         call release_region(q(release), self%threshold(release), release_dir, region(release))
      end do
      call fatal_error(error, "EC constrained ESP fit did not converge")
   end subroutine solve_fit

   !> Subgradient interval of the linear excess-charge penalty
   !>
   !> @param[in]  q          charge, e
   !> @param[in]  threshold  excess-charge threshold, e
   !> @param[in]  slope      penalty slope, e/bohr**2
   !> @param[out] lower      lower subgradient
   !> @param[out] upper      upper subgradient
   pure subroutine penalty_interval(q, threshold, slope, lower, upper)
      !> Charge
      real(wp), intent(in) :: q
      !> Excess-charge threshold
      real(wp), intent(in) :: threshold
      !> Penalty slope
      real(wp), intent(in) :: slope
      !> Lower subgradient
      real(wp), intent(out) :: lower
      !> Upper subgradient
      real(wp), intent(out) :: upper
      lower = 0.0_wp
      upper = 0.0_wp
      if (q <= -threshold) lower = -slope
      if (q < -threshold) upper = -slope
      if (q >= threshold) upper = slope
      if (q > threshold) lower = slope
   end subroutine penalty_interval

   !> Choose the smooth charge region on release from a constraint
   !>
   !> @param[in]  q          charge, e
   !> @param[in]  threshold  excess-charge threshold, e
   !> @param[in]  direction  release direction, -1 or 1
   !> @param[out] region     smooth penalty region, -1, 0 or 1
   pure subroutine release_region(q, threshold, direction, region)
      !> Charge
      real(wp), intent(in) :: q
      !> Excess-charge threshold
      real(wp), intent(in) :: threshold
      !> Release direction
      integer, intent(in) :: direction
      !> Smooth penalty region
      integer, intent(out) :: region
      region = 0
      if (direction < 0) then
         if (q <= -threshold) region = -1
         if (q > threshold) region = 1
      else
         if (q < -threshold) region = -1
         if (q >= threshold) region = 1
      end if
   end subroutine release_region

   !> Solve an equality-constrained quadratic on the free charge face
   !>
   !> @param[in]  h           positive definite Hessian (natom, natom)
   !> @param[in]  b           right-hand side (natom)
   !> @param[in]  fixed       fixed charge values (natom)
   !> @param[in]  active      active constraints; zero for free charges (natom)
   !> @param[in]  total       required charge sum
   !> @param[out] q           solved charges (natom)
   !> @param[out] multiplier  equality multiplier
   !> @param[out] error       factorization or solve failure
   subroutine solve_face(h, b, fixed, active, total, q, multiplier, error)
      !> Positive definite Hessian
      real(wp), intent(in) :: h(:, :)
      !> Right-hand side
      real(wp), intent(in) :: b(:)
      !> Fixed charge values
      real(wp), intent(in) :: fixed(:)
      !> Active constraints
      integer, intent(in) :: active(:)
      !> Required charge sum
      real(wp), intent(in) :: total
      !> Solved charges
      real(wp), allocatable, intent(out) :: q(:)
      !> Equality multiplier
      real(wp), intent(out) :: multiplier
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: factor(:, :), rhs(:, :)
      integer, allocatable :: free(:)
      integer :: i, nf, info
      q = fixed
      multiplier = 0.0_wp
      nf = count(active == 0)
      if (nf == 0) return
      free = pack([(i, i=1, size(active))], active == 0)
      q(free) = 0.0_wp
      factor = h(free, free)
      allocate (rhs(nf, 2))
      rhs(:, 1) = b(free) - matmul(h(free, :), q)
      rhs(:, 2) = 1.0_wp
      call potrf(factor, info)
      if (info == 0) call potrs(factor, rhs, info)
      if (info /= 0) then
         call fatal_error(error, "EC charge-fit factorization failed")
         return
      end if
      multiplier = (sum(rhs(:, 1)) + sum(q) - total)/sum(rhs(:, 2))
      q(free) = rhs(:, 1) - multiplier*rhs(:, 2)
   end subroutine solve_face

   !> Reverse the multipole fit: potential response and, optionally, geometry
   !>
   !> - Fit: min 1/2 x.H x - b.x with sum q = total, H = A^T W A + Lambda, b = A^T W phi + lambda_q [ref; 0]
   !> - v = P w (constrained solve of the adjoint); dL/dphi = W A v; dL/dtheta = v.(db - dH x)
   !> - Per point g and atom a, d = r_g - R_a: basis 1/d, d/|d|**3 and (3/2) d.B_m.d/|d|**5, with derivatives
   !>   -(v_q res_g - t_g q_a) d/|d|**3, T u = u/|d|**3 - 3 d (d.u)/|d|**5 with u = v_p res_g - t_g p_a, and
   !>   3 U d/|d|**5 - (15/2) (d.U.d) d/|d|**7 with U = sum_m (v_m res_g - t_g c_m) B_m; t = A v, res = phi - A x
   !> - Block restraints: lambda_b = s/size_b sum_g w_g sum_a k_b(d), k = 1/d**2, 1/d**4, 3/(2 d**6)
   !> - Weights w = vol mask/N: unnormalized-weight adjoint with the mean removed, as for charges
   !>
   !> @param[in]     self          declared term with a multipole fit
   !> @param[in]     grid          volume grid
   !> @param[in]     phi           host potential (ngrid)
   !> @param[in]     w_qinf        adjoint of the tail charges (natom)
   !> @param[in,out] item          potential adjoint item; w_phi completed here
   !> @param[out]    error         shape or solve failure
   !> @param[in]     w_pinf        optional adjoint of the tail multipoles, shaped like them (3 or 9, natom)
   !> @param[in,out] grid_adjoint  optional volume adjoints
   !> @param[in,out] gradient      optional explicit nuclear gradient (3, natom)
   !> @param[in]     dphi          host field derivative at the grid points (3, ngrid); with grid_adjoint
   subroutine multipole_fit_adjoint(self, grid, phi, w_qinf, item, error, w_pinf, grid_adjoint, gradient, dphi)
      !> Declared term with a multipole fit
      class(ec_charges_type), intent(in) :: self
      !> Volume grid
      class(moist_math_grid_3d_type), intent(in) :: grid
      !> Host potential
      real(wp), intent(in) :: phi(:)
      !> Adjoint of the tail charges
      real(wp), intent(in) :: w_qinf(:)
      !> Potential adjoint item
      type(potential_adjoint_response_type), intent(inout) :: item
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      !> Optional adjoint of the tail multipoles
      real(wp), intent(in), optional :: w_pinf(:, :)
      !> Optional volume adjoints
      type(volume_adjoint_type), intent(inout), optional :: grid_adjoint
      !> Optional explicit nuclear gradient
      real(wp), intent(inout), optional :: gradient(:, :)
      !> Host field derivative at the grid points
      real(wp), allocatable, intent(in) :: dphi(:, :)
      real(wp), allocatable :: w4(:), v(:), t(:), x(:), fitted(:), residual(:)
      real(wp), allocatable :: w_raw(:), w_xyz(:, :), dmask(:), dd(:, :), rr(:), grad_t(:, :, :)
      real(wp) :: mult, rq, rp, rquad, dr(3), u(3), uq(6), ir3, ir5, mask, s2, s4, s6, mean
      integer :: n, m, g, a, k, kq, it, nt, order
      n = size(self%atom_xyz, 2)
      order = self%multipole_order
      m = fit_size(n, order)
      allocate (w4(m), source=0.0_wp)
      w4(1:n) = w_qinf
      if (present(w_pinf)) then
         if (size(w_pinf, 1) /= merge(9, 3, order >= 2) .or. size(w_pinf, 2) /= n) then
            call fatal_error(error, "EC multipole adjoint has the wrong shape")
            return
         end if
         w4(n + 1:4*n) = reshape(w_pinf(1:3, :), [3*n])
         ! Second-moment adjoint onto the coefficients: B^T w
         if (order >= 2) then
            do a = 1, n
               kq = 4*n + 5*(a - 1)
               w4(kq + 1:kq + 5) = matmul(w_pinf(4:9, a), quad_basis)
            end do
         end if
      end if
      ! No tail adjoint (no Ng split): the fit adds nothing, only the grid motion of the full field remains
      if (all(w4 == 0.0_wp)) then
         if (present(grid_adjoint)) then
            allocate (w_xyz(3, grid%ngrid))
            do g = 1, grid%ngrid
               w_xyz(:, g) = item%w_phi(g)*dphi(:, g)
            end do
            call grid_adjoint%add_weights(error, w_xyz=w_xyz)
         end if
         return
      end if
      call solve_charge_constrained(self%fit, n, 0.0_wp, w4, v, mult, error)
      if (allocated(error)) return
      call apply_multipole_basis(self, v, t)
      item%w_phi = item%w_phi + self%fit%weight*t
      if (.not. (present(grid_adjoint) .or. present(gradient))) return

      ! Refit rather than reuse the site-table multipoles: one basis pass and one solve, small next to the RISM gradient
      call solve_multipole_fit(self, phi, x, error)
      if (allocated(error)) return
      call apply_multipole_basis(self, x, fitted)
      residual = phi - fitted
      ! dlambda_q v_q.(ref - q), -dlambda_p v_p.p and -dlambda_quad v_quad.c, per unit of the summed point traces
      rq = self%multipole_restraint/real(n, wp)*dot_product(v(1:n), self%reference - x(1:n))
      rp = -self%multipole_restraint/real(3*n, wp)*dot_product(v(n + 1:4*n), x(n + 1:4*n))
      rquad = 0.0_wp
      if (order >= 2) rquad = -self%multipole_restraint/real(5*n, wp)*dot_product(v(4*n + 1:), x(4*n + 1:))
      ! Weighted mean of the unnormalized-weight adjoint; its restraint parts are the stored data traces
      mean = dot_product(self%fit%weight, residual*t) + rq*self%fit%trace_q + rp*self%fit%trace_p &
         & + rquad*self%fit%trace_quad
      nt = self%fit%nthreads
      allocate (w_raw(grid%ngrid), w_xyz(3, grid%ngrid), source=0.0_wp)
      allocate (grad_t(3, n, nt), source=0.0_wp)
      ! Per point: distances once, the weight adjoint (mean removed), then the position adjoint per atom
      !$omp parallel default(shared) private(g, a, k, kq, it, dd, rr, dmask, dr, u, uq, ir3, ir5, mask, s2, s4, s6) &
      !$omp& num_threads(nt)
      allocate (dd(3, n), rr(n), dmask(n))
      it = 1
!$    it = omp_get_thread_num() + 1
      !$omp do schedule(static)
      do g = 1, grid%ngrid
         if (self%fit%mask(g) <= 0.0_wp) cycle
         s2 = 0.0_wp
         s4 = 0.0_wp
         s6 = 0.0_wp
         do a = 1, n
            dd(:, a) = grid%xyz(:, g) - self%atom_xyz(:, a)
            rr(a) = norm2(dd(:, a))
            s2 = s2 + 1.0_wp/rr(a)**2
            s4 = s4 + 1.0_wp/rr(a)**4
            s6 = s6 + 1.5_wp/rr(a)**6
         end do
         w_raw(g) = (residual(g)*t(g) + rq*s2 + rp*s4 + rquad*s6 - mean)/self%fit%normalization
         call fit_mask(self, grid%xyz(:, g), mask, dmask)
         do a = 1, n
            ir3 = 1.0_wp/rr(a)**3
            k = n + 3*(a - 1)
            u = v(k + 1:k + 3)*residual(g) - t(g)*x(k + 1:k + 3)
            dr = w_raw(g)*grid%w(g)*dmask(a)/rr(a)*dd(:, a) &
               & + self%fit%weight(g)*(-(v(a)*residual(g) - t(g)*x(a))*ir3*dd(:, a) + ir3*u &
               & - 3.0_wp*dot_product(dd(:, a), u)*ir3/rr(a)**2*dd(:, a) - 2.0_wp*rq/rr(a)**4*dd(:, a) &
               & - 4.0_wp*rp/rr(a)**6*dd(:, a))
            if (order >= 2) then
               kq = 4*n + 5*(a - 1)
               uq = matmul(quad_basis, v(kq + 1:kq + 5)*residual(g) - t(g)*x(kq + 1:kq + 5))
               ir5 = ir3/rr(a)**2
               dr = dr + self%fit%weight(g)*(3.0_wp*ir5*quadrupole_apply(uq, dd(:, a)) &
                  & - 7.5_wp*ir5/rr(a)**2*quadrupole_form(uq, dd(:, a))*dd(:, a) - 9.0_wp*rquad/rr(a)**8*dd(:, a))
            end if
            w_xyz(:, g) = w_xyz(:, g) + dr
            grad_t(:, a, it) = grad_t(:, a, it) - dr
         end do
      end do
      !$omp end do
      deallocate (dd, rr, dmask)
      !$omp end parallel
      if (present(gradient)) gradient = gradient + sum(grad_t, dim=3)
      if (present(grid_adjoint)) then
         do g = 1, grid%ngrid
            w_xyz(:, g) = w_xyz(:, g) + item%w_phi(g)*dphi(:, g)
         end do
         call grid_adjoint%add_weights(error, w_xyz=w_xyz, w_w=self%fit%mask*w_raw)
      end if
   end subroutine multipole_fit_adjoint

   !> Number of fit coefficients: charges, plus dipoles from order 1, plus quadrupoles from order 2
   !>
   !> @param[in] n      number of atoms
   !> @param[in] order  multipole order, 1 or 2
   pure function fit_size(n, order) result(m)
      !> Number of atoms
      integer, intent(in) :: n
      !> Multipole order
      integer, intent(in) :: order
      !> Number of coefficients
      integer :: m
      m = 4*n
      if (order >= 2) m = 9*n
   end function fit_size

   !> Basis row of one point: 1/d_a per atom, d_a/|d_a|**3 per atom (x, y, z), and from order 2
   !> (3/2) d_a.B_m.d_a/|d_a|**5 per atom (m = 1..5); d_a = r - R_a
   !>
   !> @param[in]  atom_xyz  nuclear coordinates, bohr (3, natom)
   !> @param[in]  order     multipole order, 1 or 2
   !> @param[in]  x         point, bohr (3)
   !> @param[out] row       basis row (4 natom or 9 natom)
   pure subroutine multipole_basis_row(atom_xyz, order, x, row)
      !> Nuclear coordinates
      real(wp), intent(in) :: atom_xyz(:, :)
      !> Multipole order
      integer, intent(in) :: order
      !> Point
      real(wp), intent(in) :: x(3)
      !> Basis row
      real(wp), intent(out) :: row(:)
      real(wp) :: d(3), r, c5
      integer :: a, n, mq
      n = size(atom_xyz, 2)
      do a = 1, n
         d = x - atom_xyz(:, a)
         r = norm2(d)
         row(a) = 1.0_wp/r
         row(n + 3*(a - 1) + 1:n + 3*a) = d/r**3
         if (order >= 2) then
            c5 = 1.5_wp/r**5
            do mq = 1, 5
               row(4*n + 5*(a - 1) + mq) = c5*quadrupole_form(quad_basis(:, mq), d)
            end do
         end if
      end do
   end subroutine multipole_basis_row

   !> Add the weighted outer products of a block's multipole basis rows to a Hessian sum
   !>
   !> Rows scaled by sqrt(weight), one Gram product (lower triangle) per block
   !>
   !> @param[in]     self    updated term
   !> @param[in]     xyz     grid points of the block, bohr (3, nb)
   !> @param[in]     weight  normalized fitting weights of the block (nb)
   !> @param[in,out] h       Hessian sum, lower triangle referenced (m, m)
   subroutine multipole_hessian_block(self, xyz, weight, h)
      !> Updated term
      class(ec_charges_type), intent(in) :: self
      !> Grid points of the block
      real(wp), intent(in) :: xyz(:, :)
      !> Normalized fitting weights of the block
      real(wp), intent(in) :: weight(:)
      !> Hessian sum
      real(wp), intent(inout) :: h(:, :)
      real(wp), allocatable :: rows(:, :), row(:)
      integer :: i, k
      allocate (rows(size(xyz, 2), size(h, 1)), row(size(h, 1)))
      k = 0
      do i = 1, size(xyz, 2)
         if (weight(i) <= 0.0_wp) cycle
         call multipole_basis_row(self%atom_xyz, self%multipole_order, xyz(:, i), row)
         k = k + 1
         rows(k, :) = sqrt(weight(i))*row
      end do
      if (k > 0) call syrk(rows(1:k, :), h, uplo="l", trans="t", alpha=1.0_wp, beta=1.0_wp)
   end subroutine multipole_hessian_block

   !> Basis product y = A x on the fit grid; zero where the mask vanishes
   !>
   !> @param[in]  self  term with a built fit
   !> @param[in]  x     fit coefficients (m)
   !> @param[out] y     grid values (ngrid)
   subroutine apply_multipole_basis(self, x, y)
      !> Term with a built fit
      class(ec_charges_type), intent(in) :: self
      !> Fit coefficients
      real(wp), intent(in) :: x(:)
      !> Grid values
      real(wp), allocatable, intent(out) :: y(:)
      real(wp), allocatable :: row(:)
      integer :: g
      allocate (y(size(self%fit%mask)))
      !$omp parallel default(shared) private(g, row) num_threads(self%fit%nthreads)
      allocate (row(size(x)))
      !$omp do schedule(static)
      do g = 1, size(y)
         y(g) = 0.0_wp
         if (self%fit%mask(g) <= 0.0_wp) cycle
         call multipole_basis_row(self%atom_xyz, self%multipole_order, self%fit%xyz(:, g), row)
         y(g) = dot_product(row, x)
      end do
      !$omp end do
      deallocate (row)
      !$omp end parallel
   end subroutine apply_multipole_basis

   !> Transposed basis product x = A^T y on the fit grid, from per-thread sums
   !>
   !> @param[in]  self  term with a built fit
   !> @param[in]  y     grid values (ngrid)
   !> @param[out] x     fit coefficients (m)
   subroutine apply_multipole_basis_transpose(self, y, x)
      !> Term with a built fit
      class(ec_charges_type), intent(in) :: self
      !> Grid values
      real(wp), intent(in) :: y(:)
      !> Fit coefficients
      real(wp), allocatable, intent(out) :: x(:)
      real(wp), allocatable :: x_t(:, :), row(:)
      integer :: g, it, m
      m = fit_size(size(self%atom_xyz, 2), self%multipole_order)
      allocate (x_t(m, self%fit%nthreads), source=0.0_wp)
      !$omp parallel default(shared) private(g, row, it) num_threads(self%fit%nthreads)
      allocate (row(m))
      it = 1
!$    it = omp_get_thread_num() + 1
      !$omp do schedule(static)
      do g = 1, size(y)
         if (self%fit%mask(g) <= 0.0_wp) cycle
         call multipole_basis_row(self%atom_xyz, self%multipole_order, self%fit%xyz(:, g), row)
         x_t(:, it) = x_t(:, it) + y(g)*row
      end do
      !$omp end do
      deallocate (row)
      !$omp end parallel
      x = sum(x_t, dim=2)
   end subroutine apply_multipole_basis_transpose

   !> Fit charges and atomic multipoles to the host potential with exact total charge
   !>
   !> @param[in]  self   declared term with a multipole fit
   !> @param[in]  phi    host potential, Hartree/e (ngrid)
   !> @param[out] x      fit coefficients: charges, dipoles, quadrupole coefficients (m)
   !> @param[out] error  missing multipole Hessian or failed solve
   subroutine solve_multipole_fit(self, phi, x, error)
      !> Declared term
      class(ec_charges_type), intent(in) :: self
      !> Host potential
      real(wp), intent(in) :: phi(:)
      !> Fit coefficients
      real(wp), allocatable, intent(out) :: x(:)
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: b(:)
      real(wp) :: mult
      integer :: n
      n = size(self%atom_xyz, 2)
      if (.not. allocated(self%fit%factor_mp)) then
         call fatal_error(error, "EC atomic-multipole fit is not built; update the potential with a volume grid")
         return
      end if
      call apply_multipole_basis_transpose(self, self%fit%weight*phi, b)
      ! Restraint toward the reference charges and zero multipoles; its strength sits on the Hessian diagonal
      b(1:n) = b(1:n) + self%fit%restraint_mp*self%reference
      call solve_charge_constrained(self%fit, n, self%total_charge, b, x, mult, error)
   end subroutine solve_multipole_fit

   !> Charges and handed-on multipoles from the fit coefficients
   !>
   !> @param[in]  self  declared term with a multipole fit
   !> @param[in]  x     fit coefficients (m)
   !> @param[out] q     charges, e (natom)
   !> @param[out] p     dipoles (3, natom), or dipoles and second moments sum_m c_m B_m (9, natom)
   subroutine unpack_multipoles(self, x, q, p)
      !> Declared term
      class(ec_charges_type), intent(in) :: self
      !> Fit coefficients
      real(wp), intent(in) :: x(:)
      !> Charges
      real(wp), allocatable, intent(out) :: q(:)
      !> Multipoles
      real(wp), allocatable, intent(out) :: p(:, :)
      integer :: n, a, kq
      n = size(self%atom_xyz, 2)
      q = x(1:n)
      if (self%multipole_order >= 2) then
         allocate (p(9, n))
         p(1:3, :) = reshape(x(n + 1:4*n), [3, n])
         do a = 1, n
            kq = 4*n + 5*(a - 1)
            p(4:9, a) = matmul(quad_basis, x(kq + 1:kq + 5))
         end do
      else
         p = reshape(x(n + 1:4*n), [3, n])
      end if
   end subroutine unpack_multipoles

   !> min 1/2 x.H x - b.x subject to sum of the first n entries = total (charges), rest free
   !>
   !> One triangular solve pair with the stored factor; the constraint direction H^-1 [1; 0] is precomputed
   !>
   !> @param[in]  fit    built multipole fit with `factor_mp` and `unit_mp`
   !> @param[in]  n      number of constrained (charge) entries
   !> @param[in]  total  required charge sum
   !> @param[in]  b      right-hand side (m)
   !> @param[out] x      solution (m)
   !> @param[out] mult   equality multiplier
   !> @param[out] error  solve failure
   subroutine solve_charge_constrained(fit, n, total, b, x, mult, error)
      !> Built multipole fit
      type(ec_fit_type), intent(in) :: fit
      !> Number of constrained entries
      integer, intent(in) :: n
      !> Required charge sum
      real(wp), intent(in) :: total
      !> Right-hand side
      real(wp), intent(in) :: b(:)
      !> Solution
      real(wp), allocatable, intent(out) :: x(:)
      !> Equality multiplier
      real(wp), intent(out) :: mult
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      real(wp), allocatable :: rhs(:, :)
      integer :: info
      allocate (rhs(size(b), 1))
      rhs(:, 1) = b
      call potrs(fit%factor_mp, rhs, info, uplo="l")
      if (info /= 0) then
         call fatal_error(error, "EC atomic-multipole fit: triangular solve failed")
         return
      end if
      mult = (sum(rhs(1:n, 1)) - total)/sum(fit%unit_mp(1:n))
      x = rhs(:, 1) - mult*fit%unit_mp
   end subroutine solve_charge_constrained

end module moist_model_moz_potential_electrostatic_ec
