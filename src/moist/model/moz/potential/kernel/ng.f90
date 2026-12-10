!> Ng split of the Coulomb interaction
!>
!> - Unit-charge real tail: f(r) = erf(alpha r)/r
!> - Boys form: f(r) = (2 alpha/sqrt(pi)) F0(alpha^2 r^2)
!> - Origin limit: f(0) = 2 alpha/sqrt(pi)
!> - Reciprocal envelope: E(k) = 4 pi exp(-k^2/(4 alpha^2))/k^2
!> - Dropped k = 0 mode: E(0) = 0
!> - Radial gradient factor: g(r) = f'(r)/r = -(4 alpha^3/sqrt(pi)) F1(alpha^2 r^2)
!> - Second radial factor: h(r) = g'(r)/r = (8 alpha^5/sqrt(pi)) F2(alpha^2 r^2), for dipole tails
!> - Third radial factor: j(r) = h'(r)/r = -(16 alpha^7/sqrt(pi)) F3(alpha^2 r^2), for quadrupole geometry
!> - Point-multipole tail of one atom: q f - g p.d + 1/2 (tr(Theta) g + h d.Theta.d), d = r - r_a; Theta the
!>   symmetric second moment, stored (xx, yy, zz, xy, xz, yz); its Fourier transform the effective charge
!>   q - i k.p - 1/2 k.Theta.k
!> - Separation-vector multiplier in gradients: g(r)
!> - F0, F1 from `moist_math_boys: boys01`; accurate near r = 0 without cancellation
!> - `require_split_alpha` validation at model setter or solvent tables
!> - Reference: K.-C. Ng, J. Chem. Phys. 61, 2680 (1974); doi:10.1063/1.1682399
module moist_model_moz_potential_kernel_ng
   use mctc_env, only: wp, error_type, fatal_error
   use mctc_io_constants, only: pi
   use moist_math_boys, only: boys01, boys012, boys0123
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none(type, external)
   private

   public :: ng_real_tail, ng_fourier_envelope, require_split_alpha
   public :: ng_multipole_tail, quadrupole_form, quadrupole_apply, quadrupole_trace

   !> 2/sqrt(pi)
   real(wp), parameter :: two_over_sqrt_pi = 2.0_wp/sqrt(pi)
   !> 4 pi
   real(wp), parameter :: four_pi = 4.0_wp*pi
   !> Squared wavenumber treated as the k = 0 mode, 1/bohr^2
   real(wp), parameter :: ng_k2_zero = 1.0e-20_wp

contains

   !> Evaluate the real-space Ng tail of unit charges and optional radial factor
   !>
   !> @param[in]  r      distance, bohr
   !> @param[in]  alpha  split parameter, 1/bohr
   !> @param[out] f      erf(alpha r)/r, 1/bohr
   !> @param[out] g      optional f'(r)/r, 1/bohr^3
   !> @param[out] h      optional g'(r)/r, 1/bohr^5
   !> @param[out] j      optional h'(r)/r, 1/bohr^7
   elemental subroutine ng_real_tail(r, alpha, f, g, h, j)
      !> Distance, bohr
      real(wp), intent(in) :: r
      !> Split parameter, 1/bohr
      real(wp), intent(in) :: alpha
      !> erf(alpha r)/r
      real(wp), intent(out) :: f
      !> f'(r)/r
      real(wp), intent(out), optional :: g
      !> g'(r)/r
      real(wp), intent(out), optional :: h
      !> h'(r)/r
      real(wp), intent(out), optional :: j
      real(wp) :: x, f0, f1, f2, f3, ex
      x = alpha*r
      if (present(j)) then
         call boys0123(x*x, f0, f1, f2, f3, ex)
         j = -8.0_wp*two_over_sqrt_pi*alpha**7*f3
      else if (present(h)) then
         call boys012(x*x, f0, f1, f2, ex)
      else
         call boys01(x*x, f0, f1, ex)
      end if
      f = two_over_sqrt_pi*alpha*f0
      if (present(g)) g = -2.0_wp*two_over_sqrt_pi*alpha**3*f1
      if (present(h)) h = 4.0_wp*two_over_sqrt_pi*alpha**5*f2
   end subroutine ng_real_tail

   !> Add the real-space Ng tail of one atom's point multipoles at points
   !>
   !> - q f(d) - g(d) m.d + 1/2 (tr(Theta) g(d) + h(d) d.Theta.d), d = x - center
   !> - m: none (size 0), dipole (3), or dipole and second moment (9: x, y, z, xx, yy, zz, xy, xz, yz)
   !>
   !> @param[in]     x       points, bohr (3, n)
   !> @param[in]     center  atom position, bohr (3)
   !> @param[in]     alpha   split parameter, 1/bohr
   !> @param[in]     q       charge, e
   !> @param[in]     m       dipole and optional second moment, e bohr and e bohr**2 (0, 3 or 9)
   !> @param[in,out] phi     tail to add to, Hartree/e (n)
   pure subroutine ng_multipole_tail(x, center, alpha, q, m, phi)
      !> Points, bohr (3, n)
      real(wp), intent(in) :: x(:, :)
      !> Atom position, bohr
      real(wp), intent(in) :: center(3)
      !> Split parameter, 1/bohr
      real(wp), intent(in) :: alpha
      !> Charge, e
      real(wp), intent(in) :: q
      !> Dipole and optional second moment
      real(wp), intent(in) :: m(:)
      !> Tail to add to (n)
      real(wp), intent(inout) :: phi(:)
      real(wp) :: d(3), f, g, h
      integer :: i
      do i = 1, size(x, 2)
         d = x(:, i) - center
         if (size(m) >= 9) then
            call ng_real_tail(norm2(d), alpha, f, g, h)
            phi(i) = phi(i) + q*f - g*dot_product(m(1:3), d) &
               & + 0.5_wp*(g*quadrupole_trace(m(4:9)) + h*quadrupole_form(m(4:9), d))
         else if (size(m) >= 3) then
            call ng_real_tail(norm2(d), alpha, f, g)
            phi(i) = phi(i) + q*f - g*dot_product(m(1:3), d)
         else
            call ng_real_tail(norm2(d), alpha, f)
            phi(i) = phi(i) + q*f
         end if
      end do
   end subroutine ng_multipole_tail

   !> Quadratic form d.Theta.d of a symmetric matrix stored as (xx, yy, zz, xy, xz, yz)
   !>
   !> @param[in] t  stored matrix (6)
   !> @param[in] d  vector (3)
   pure function quadrupole_form(t, d) result(v)
      !> Stored matrix
      real(wp), intent(in) :: t(6)
      !> Vector
      real(wp), intent(in) :: d(3)
      !> d.Theta.d
      real(wp) :: v
      v = t(1)*d(1)**2 + t(2)*d(2)**2 + t(3)*d(3)**2 &
         & + 2.0_wp*(t(4)*d(1)*d(2) + t(5)*d(1)*d(3) + t(6)*d(2)*d(3))
   end function quadrupole_form

   !> Product Theta.d of a symmetric matrix stored as (xx, yy, zz, xy, xz, yz)
   !>
   !> @param[in] t  stored matrix (6)
   !> @param[in] d  vector (3)
   pure function quadrupole_apply(t, d) result(v)
      !> Stored matrix
      real(wp), intent(in) :: t(6)
      !> Vector
      real(wp), intent(in) :: d(3)
      !> Theta.d
      real(wp) :: v(3)
      v(1) = t(1)*d(1) + t(4)*d(2) + t(5)*d(3)
      v(2) = t(4)*d(1) + t(2)*d(2) + t(6)*d(3)
      v(3) = t(5)*d(1) + t(6)*d(2) + t(3)*d(3)
   end function quadrupole_apply

   !> Trace of a symmetric matrix stored as (xx, yy, zz, xy, xz, yz)
   !>
   !> @param[in] t  stored matrix (6)
   pure function quadrupole_trace(t) result(v)
      !> Stored matrix
      real(wp), intent(in) :: t(6)
      !> Trace
      real(wp) :: v
      v = t(1) + t(2) + t(3)
   end function quadrupole_trace

   !> Reciprocal Ng envelope of unit charges, zero for the k = 0 mode
   !>
   !> @param[in] k2     squared wavenumber, 1/bohr^2
   !> @param[in] alpha  split parameter, 1/bohr
   elemental function ng_fourier_envelope(k2, alpha) result(env)
      !> Squared wavenumber, 1/bohr^2
      real(wp), intent(in) :: k2
      !> Split parameter, 1/bohr
      real(wp), intent(in) :: alpha
      !> 4 pi exp(-k^2/(4 alpha^2))/k^2, bohr^2
      real(wp) :: env
      if (k2 < ng_k2_zero) then
         env = 0.0_wp
      else
         env = four_pi*exp(-0.25_wp*k2/(alpha*alpha))/k2
      end if
   end function ng_fourier_envelope

   !> Refuse a non-positive or non-finite split parameter when the split is on
   !>
   !> @param[in]  ng_split  whether the Coulomb tail is split off
   !> @param[in]  alpha     ng split parameter, 1/bohr
   !> @param[out] error     invalid split parameter
   subroutine require_split_alpha(ng_split, alpha, error)
      !> Whether the Coulomb tail is split off
      logical, intent(in) :: ng_split
      !> Ng split parameter, 1/bohr
      real(wp), intent(in) :: alpha
      !> Error handling
      type(error_type), allocatable, intent(out) :: error
      if (.not. ng_split) return
      if (.not. ieee_is_finite(alpha)) then
         call fatal_error(error, "Ng split parameter alpha must be finite")
      else if (alpha <= 0.0_wp) then
         call fatal_error(error, "Ng split parameter alpha must be positive")
      end if
   end subroutine require_split_alpha

end module moist_model_moz_potential_kernel_ng
