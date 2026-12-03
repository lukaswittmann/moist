!> Branch weights of the DROP projection
!>
!> An anchor with multiple closest-point solutions (branches) shares its weight
!> by expected front-to-back compositing under bounded distance smearing:
!>
!> - Each branch carries a softened distance `x_i` and gate `g_i` in `[0, 1]`
!>
!>     x_i    = sqrt(pdist_i^2 + eps^2),  pdist_i^2 = 2 Phi_i/alpha,  eps = x_max/2
!>     s_i    = x_i / x_max
!>
!>     F(u)   = 0                           u <= 0
!>            = u^3 (10 - 15 u + 6 u^2)     0 < u < 1
!>            = 1                           u >= 1
!>     rho(u) = F'(u) = 30 u^2 (1 - u)^2    0 < u < 1,  0 otherwise
!>
!>     a_i    = int_{s_i}^{s_i + 1} rho(t - s_i) prod_{j /= i} (1 - g_j F(t - s_j)) dt
!>     w_i    = g_i a_i
!>
!> - `w_i` includes the branch's own gate `g_i`
!> - `sum_i w_i = 1 - prod_k (1 - g_k)` identically without global normalization
!> - Exact front-to-back compositing across any gap of `x_max` or more, even with
!>   clustered or tied branches
!> - Closed branches (`g_j = 0`) leave all other weights unchanged
!> - Branches `x_max` or more behind a fully open one (`g_j = 1`) vanish exactly
!> - Two-branch groups use the closed-form overlap `B(d)` and its derivative
!> - Larger groups use piecewise Gauss-Legendre integration, exact while one cached
!>   rule covers the degree (about 11 overlapping branches), accurate to round-off beyond
!> - Both paths give C^5 weights and exact Jacobians
!> - `eps` keeps `x_i` smooth at `pdist = 0`, widening the window to `sqrt(2) x_max`
module moist_cavity_drop_branching
   use mctc_env, only: wp, error_type
   use moist_math_grid_radial_rule, only: moist_math_grid_radial_rule_gauss_legendre_type, &
      new_gauss_legendre_rule
   implicit none(type, external)
   private

   public :: branch_weight_type, branch_pdist2_max, branch_soft_fraction

   !> Softening length of the distance coordinate, in units of the window
   real(wp), parameter :: branch_soft_fraction = 0.5_wp
   !> Polynomial degree of the quintic CDF kernel `F`
   integer, parameter :: KERNEL_DEG = 5
   !> Number of cached Gauss-Legendre rule orders
   integer, parameter :: NGL = 8
   !> Cached Gauss-Legendre rule orders on `[0, 1]`
   integer, parameter :: GL_ORDERS(NGL) = [3, 5, 8, 10, 13, 16, 24, 32]
   !> Largest cached Gauss-Legendre rule order
   integer, parameter :: GL_MAX = GL_ORDERS(NGL)

   !> Branch-weight model for degenerate closest-point branches
   type :: branch_weight_type
      !> Distance excess at which a branch loses all weight (Bohr)
      real(wp) :: x_max = 0.0_wp
      !> Softening length of the distance coordinate (Bohr)
      real(wp) :: soft = 0.0_wp
      !> Objective weight, `Phi = (alpha/2) pdist^2`
      real(wp) :: alpha = 1.0_wp
      !> Separation below which two points are one branch (Bohr)
      real(wp) :: sep_cut = 1.0e-8_wp
      !> Cached Gauss-Legendre nodes on `[0, 1]` per order slot
      real(wp), private :: gl_u(GL_MAX, NGL) = 0.0_wp
      !> Cached Gauss-Legendre weights on `[0, 1]` per order slot
      real(wp), private :: gl_w(GL_MAX, NGL) = 0.0_wp
      !> Whether cached Gauss-Legendre tables are populated
      logical, private :: gl_ready = .false.
   contains
      !> Set the window and cache quadrature rules
      procedure :: init => branch_weight_init
      !> Branch weights of one group
      procedure :: weights => branch_weight_weights
      !> Branch weights and their Jacobians in the objectives and gates
      procedure :: weights_jac => branch_weight_weights_jac
      !> Branch weights and their derivatives along given input derivatives
      procedure :: weights_grad => branch_weight_weights_grad
      !> Largest distance with weight behind a fully open branch
      procedure :: pdist_max => branch_weight_pdist_max
   end type branch_weight_type

contains

   !> Initialize the branch-weight model and cached Gauss-Legendre tables
   !>
   !> - Non-positive window uses exact front-to-back compositing with random-order ties
   !>
   !> @param[in,out] self    branch-weight instance
   !> @param[in]     x_max   distance excess at which a branch loses all weight (Bohr)
   !> @param[in]     alpha   objective weight, `Phi = (alpha/2) pdist^2`
   !> @param[in]     sep_cut separation below which two points are one branch (Bohr); kept when absent
   !> @param[out]    error   quadrature table failure; without it the instance stays unusable
   subroutine branch_weight_init(self, x_max, alpha, sep_cut, error)
      !> Branch-weight instance
      class(branch_weight_type), intent(inout) :: self
      !> Distance excess window (Bohr)
      real(wp), intent(in) :: x_max
      !> Objective weight
      real(wp), intent(in) :: alpha
      !> Branch deduplication separation (Bohr)
      real(wp), intent(in), optional :: sep_cut
      !> Error handling
      type(error_type), allocatable, intent(out), optional :: error

      type(moist_math_grid_radial_rule_gauss_legendre_type) :: rule
      real(wp), allocatable :: x(:), w(:)
      type(error_type), allocatable :: err
      integer :: idx, q

      self%x_max = max(x_max, 0.0_wp)
      self%soft = branch_soft_fraction*self%x_max
      self%alpha = alpha
      if (present(sep_cut)) self%sep_cut = sep_cut

      if (.not. self%gl_ready) then
         call new_gauss_legendre_rule(rule)
         self%gl_u = 0.0_wp
         self%gl_w = 0.0_wp
         do idx = 1, NGL
            q = GL_ORDERS(idx)
            call rule%generate(q, x, w, err, lower=0.0_wp, upper=1.0_wp)
            if (allocated(err)) then
               if (present(error)) call move_alloc(err, error)
               return
            end if
            self%gl_u(1:q, idx) = x(1:q)
            self%gl_w(1:q, idx) = w(1:q)
         end do
         self%gl_ready = .true.
      end if
   end subroutine branch_weight_init

   !> Distance coordinate of an objective value
   !>
   !> @param[in] self  branch-weight instance
   !> @param[in] phi   objective
   elemental function coordinate(self, phi) result(x)
      !> Branch-weight instance
      type(branch_weight_type), intent(in) :: self
      !> Objective value
      real(wp), intent(in) :: phi
      !> Softened distance coordinate `sqrt(2 phi/alpha + eps^2)`
      real(wp) :: x

      x = sqrt(2.0_wp*max(phi, 0.0_wp)/self%alpha + self%soft**2)
   end function coordinate

   !> Largest distance with weight behind a fully open branch at `pdist_min`
   !>
   !> - `pdist_max = sqrt((sqrt(pdist_min^2 + soft^2) + x_max)^2 - soft^2)`
   !> - shell `x_max` thick far from the surface, `sqrt(2) x_max` at `pdist_min = 0`
   !>
   !> @param[in] self       branch-weight instance
   !> @param[in] pdist_min  projection distance of closest fully open branch (Bohr)
   elemental function branch_weight_pdist_max(self, pdist_min) result(pdist_max)
      !> Branch-weight instance
      class(branch_weight_type), intent(in) :: self
      !> Projection distance of closest fully open branch (Bohr)
      real(wp), intent(in) :: pdist_min
      !> Largest distance inside its window (Bohr)
      real(wp) :: pdist_max

      pdist_max = sqrt(branch_pdist2_max(pdist_min*pdist_min, self%x_max**2, self%x_max, self%soft))
   end function branch_weight_pdist_max

   !> Largest squared distance inside the branch window of a closest branch
   !>
   !> - `pdist_slack` is the distance window `x_max` and `pdist_soft` its softening
   !> - `pdist2_slack` is the constant squared-distance part (`pdist_slack^2` for the weight window)
   !>
   !> @param[in] pdist2_min    squared distance of closest branch (Bohr^2)
   !> @param[in] pdist2_slack  constant squared-distance window (Bohr^2)
   !> @param[in] pdist_slack   distance window (Bohr)
   !> @param[in] pdist_soft    softening length (Bohr)
   elemental function branch_pdist2_max(pdist2_min, pdist2_slack, pdist_slack, pdist_soft) result(pdist2_max)
      !> Squared distance of closest branch (Bohr^2)
      real(wp), intent(in) :: pdist2_min
      !> Constant squared-distance window (Bohr^2)
      real(wp), intent(in) :: pdist2_slack
      !> Distance window (Bohr)
      real(wp), intent(in) :: pdist_slack
      !> Softening length (Bohr)
      real(wp), intent(in) :: pdist_soft
      !> Squared distance bounding the window (Bohr^2)
      real(wp) :: pdist2_max

      pdist2_max = pdist2_min + pdist2_slack + 2.0_wp*pdist_slack*sqrt(pdist2_min + pdist_soft**2)
   end function branch_pdist2_max

   !> Quintic smoothstep CDF `F(u)`, complement `1 - F(u)`, and PDF `rho(u)` on `[0, 1]`
   !>
   !> - Evaluates symmetrically around `u = 1/2` so `om_cdf` stays exact and nonnegative near 1
   !>
   !> @param[in]  u       scaled offset
   !> @param[out] cdf     cumulative value `F(u)` in `[0, 1]`
   !> @param[out] om_cdf  complement `1 - F(u)` in `[0, 1]`
   !> @param[out] pdf     density `rho(u) = 30 u^2 (1 - u)^2` on `(0, 1)`, 0 outside
   pure subroutine kernel_eval(u, cdf, om_cdf, pdf)
      !> Scaled offset
      real(wp), intent(in) :: u
      !> Cumulative value `F(u)`
      real(wp), intent(out) :: cdf
      !> Complement `1 - F(u)`
      real(wp), intent(out) :: om_cdf
      !> Density `rho(u)`
      real(wp), intent(out) :: pdf

      real(wp) :: om

      if (u <= 0.0_wp) then
         cdf = 0.0_wp
         om_cdf = 1.0_wp
         pdf = 0.0_wp
      else if (u >= 1.0_wp) then
         cdf = 1.0_wp
         om_cdf = 0.0_wp
         pdf = 0.0_wp
      else
         om = 1.0_wp - u
         if (u <= 0.5_wp) then
            cdf = u*u*u*(10.0_wp + u*(-15.0_wp + 6.0_wp*u))
            om_cdf = 1.0_wp - cdf
         else
            om_cdf = om*om*om*(10.0_wp + om*(-15.0_wp + 6.0_wp*om))
            cdf = 1.0_wp - om_cdf
         end if
         pdf = 30.0_wp*u*u*om*om
      end if
   end subroutine kernel_eval

   !> Two-branch quintic tail overlap `B(d)` and derivative `B'(d)`
   !>
   !> - `B(d) = int_0^1 rho(u) F(u - d) du` for `d >= 0`
   !> - Factored in `1 - d` with positive inner coefficients to avoid cancellation
   !>
   !> @param[in]  d   nonnegative scaled separation `|s_i - s_j|`
   !> @param[out] b   overlap `B(d)` in `[0, 1/2]`
   !> @param[out] db  derivative `B'(d)` in `[-10/7, 0]`
   pure subroutine pair_tail(d, b, db)
      !> Nonnegative scaled separation
      real(wp), intent(in) :: d
      !> Two-branch overlap `B(d)`
      real(wp), intent(out) :: b
      !> Derivative `B'(d)`
      real(wp), intent(out) :: db

      real(wp) :: om, om2, om5

      if (d >= 1.0_wp) then
         b = 0.0_wp
         db = 0.0_wp
      else if (d <= 0.0_wp) then
         b = 0.5_wp
         db = -10.0_wp/7.0_wp
      else
         om = 1.0_wp - d
         om2 = om*om
         om5 = om2*om2*om
         b = (om5*om)*(7.0_wp + d*(22.0_wp + d*(27.0_wp + d*(12.0_wp + 2.0_wp*d))))/14.0_wp
         db = -(10.0_wp/7.0_wp)*om5*(1.0_wp + d*(5.0_wp + d*(9.0_wp + d*(5.0_wp + d))))
      end if
   end subroutine pair_tail

   !> Closed-form weights and optional Jacobians for two branches at positive window
   !>
   !> @param[in]  self      branch-weight instance with `x_max > 0`
   !> @param[in]  phi       objective per branch (2)
   !> @param[in]  gate      gate per branch (2)
   !> @param[out] weights   branch weights (2)
   !> @param[out] jac_phi   objective Jacobian (2, 2)
   !> @param[out] jac_gate  gate Jacobian (2, 2)
   pure subroutine pair_weights(self, phi, gate, weights, jac_phi, jac_gate)
      !> Branch-weight instance
      class(branch_weight_type), intent(in) :: self
      !> Objective per branch
      real(wp), intent(in) :: phi(:)
      !> Gate per branch
      real(wp), intent(in) :: gate(:)
      !> Branch weights
      real(wp), intent(out) :: weights(:)
      !> Objective Jacobian
      real(wp), intent(out), optional :: jac_phi(:, :)
      !> Gate Jacobian
      real(wp), intent(out), optional :: jac_gate(:, :)

      integer :: near, far
      real(wp) :: x(2), g_near, g_far, b, db, om_b, gamma_near, gamma_far
      real(wp) :: jac_s_off, scale_near, scale_far

      x(1) = coordinate(self, phi(1))
      x(2) = coordinate(self, phi(2))
      if (x(1) <= x(2)) then
         near = 1
         far = 2
      else
         near = 2
         far = 1
      end if

      g_near = gate(near)
      g_far = gate(far)
      call pair_tail((x(far) - x(near))/self%x_max, b, db)
      om_b = 1.0_wp - b
      gamma_near = 1.0_wp - g_far*b
      gamma_far = 1.0_wp - g_near*om_b

      weights(near) = g_near*gamma_near
      weights(far) = g_far*gamma_far
      if (.not. (present(jac_phi) .and. present(jac_gate))) return

      jac_gate(near, near) = gamma_near
      jac_gate(near, far) = -g_near*b
      jac_gate(far, far) = gamma_far
      jac_gate(far, near) = -g_far*om_b

      jac_s_off = -g_near*g_far*db
      scale_near = 0.0_wp
      if (x(near) > 0.0_wp) scale_near = 1.0_wp/(self%x_max*self%alpha*x(near))
      scale_far = 0.0_wp
      if (x(far) > 0.0_wp) scale_far = 1.0_wp/(self%x_max*self%alpha*x(far))

      jac_phi(near, near) = -jac_s_off*scale_near
      jac_phi(far, near) = jac_s_off*scale_near
      jac_phi(near, far) = jac_s_off*scale_far
      jac_phi(far, far) = -jac_s_off*scale_far
   end subroutine pair_weights

   !> Branch weights of one group
   !>
   !> - Same evaluation as [[branch_weight_weights_jac]]: both return identical weights
   !>
   !> @param[in]  self     branch-weight instance
   !> @param[in]  phi      objective per branch (n)
   !> @param[in]  gate     gate per branch, in `[0, 1]` (n)
   !> @param[out] weights  branch weights, gate included (n)
   pure subroutine branch_weight_weights(self, phi, gate, weights)
      !> Branch-weight instance
      class(branch_weight_type), intent(in) :: self
      !> Objective per branch
      real(wp), intent(in) :: phi(:)
      !> Gate per branch
      real(wp), intent(in) :: gate(:)
      !> Branch weights
      real(wp), intent(out) :: weights(:)

      call group_weights(self, phi, gate, weights)
   end subroutine branch_weight_weights

   !> Branch weights and their Jacobians in the objectives and gates
   !>
   !> @param[in]  self      branch-weight instance
   !> @param[in]  phi       objective per branch (n)
   !> @param[in]  gate      gate per branch (n)
   !> @param[out] weights   branch weights (n)
   !> @param[out] jac_phi   `jac_phi(i, l) = d weights(i) / d phi(l)` (n, n)
   !> @param[out] jac_gate  `jac_gate(i, l) = d weights(i) / d gate(l)` (n, n)
   pure subroutine branch_weight_weights_jac(self, phi, gate, weights, jac_phi, jac_gate)
      !> Branch-weight instance
      class(branch_weight_type), intent(in) :: self
      !> Objective per branch
      real(wp), intent(in) :: phi(:)
      !> Gate per branch
      real(wp), intent(in) :: gate(:)
      !> Branch weights
      real(wp), intent(out) :: weights(:)
      !> Objective Jacobian
      real(wp), intent(out) :: jac_phi(:, :)
      !> Gate Jacobian
      real(wp), intent(out) :: jac_gate(:, :)

      call group_weights(self, phi, gate, weights, jac_phi, jac_gate)
   end subroutine branch_weight_weights_jac

   !> Branch weights of one group and, when requested, their Jacobians
   !>
   !> - One evaluation for values and Jacobians, so the weights never depend on
   !>   whether the Jacobians are requested
   !> - Closed branches stay in the knot set: their gate columns are not zero
   !> - Two-branch groups evaluate the closed-form overlap `B(d)` via `pair_weights`
   !> - Products are formed via prefix/suffix sweeps without division, so vanishing
   !>   factors yield exact zeros without cancellation or singularities
   !> - Phase 1 stops at the first fully open blocker `t_stop1`; Phase 2 integrates
   !>   to the second blocker for the single gate column of the first blocker
   !>
   !> @param[in]  self      branch-weight instance
   !> @param[in]  phi       objective per branch (n)
   !> @param[in]  gate      gate per branch (n)
   !> @param[out] weights   branch weights (n)
   !> @param[out] jac_phi   `jac_phi(i, l) = d weights(i) / d phi(l)` (n, n); with `jac_gate`
   !> @param[out] jac_gate  `jac_gate(i, l) = d weights(i) / d gate(l)` (n, n); with `jac_phi`
   pure subroutine group_weights(self, phi, gate, weights, jac_phi, jac_gate)
      !> Branch-weight instance
      class(branch_weight_type), intent(in) :: self
      !> Objective per branch
      real(wp), intent(in) :: phi(:)
      !> Gate per branch
      real(wp), intent(in) :: gate(:)
      !> Branch weights
      real(wp), intent(out) :: weights(:)
      !> Objective Jacobian
      real(wp), intent(out), optional :: jac_phi(:, :)
      !> Gate Jacobian
      real(wp), intent(out), optional :: jac_gate(:, :)

      integer :: n, i, j, k, l, m, m2, p, r, r_open, n_past, nknots, nq, ik, iq, deg, q_req, blocker1
      integer :: slot, npanel, ip
      integer :: act(size(phi)), past(size(phi))
      real(wp) :: x(size(phi)), dx(size(phi)), s(size(phi)), a(size(phi)), jac_s(size(phi), size(phi))
      real(wp) :: knots(2*size(phi) + 2)
      real(wp) :: f_act(size(phi)), rho_act(size(phi)), q_act(size(phi))
      real(wp) :: pref(size(phi)), p_excl1(size(phi)), pref2(size(phi)), c_past_excl(size(phi))
      real(wp) :: x_min, t_end, t_stop1, t_stop2, tk, ta, tb, dt, pa, dp, u_pt, w_pt, c_past, t, wt
      real(wp) :: fa, fb, om_fa, om_fb, om_fk, df, dummy
      real(wp) :: suff, t_i, prod2, dval, inv_xmax, scale_l
      logical :: want_jac

      want_jac = present(jac_phi) .and. present(jac_gate)
      n = size(phi)
      if (n <= 0) return
      if (n == 1) then
         weights(1) = gate(1)
         if (want_jac) then
            jac_phi(1, 1) = 0.0_wp
            jac_gate(1, 1) = 1.0_wp
         end if
         return
      end if
      ! Empty tables would give zero weights
      if (.not. self%gl_ready) error stop "DROP branch weights: used before init"
      if (self%x_max <= 0.0_wp) then
         call zero_window_weights(self, phi, gate, weights, jac_phi, jac_gate)
         return
      end if
      if (n == 2) then
         call pair_weights(self, phi, gate, weights, jac_phi, jac_gate)
         return
      end if

      weights(1:n) = 0.0_wp
      if (want_jac) then
         jac_phi(1:n, 1:n) = 0.0_wp
         jac_gate(1:n, 1:n) = 0.0_wp
      end if
      jac_s = 0.0_wp
      a = 0.0_wp

      x = coordinate(self, phi)
      dx = 0.0_wp
      where (x > 0.0_wp) dx = 1.0_wp/(self%alpha*x)

      x_min = minval(x)
      s = (x - x_min)/self%x_max
      t_end = maxval(s) + 1.0_wp

      ! First and second fully open blockers along the global axis
      t_stop1 = huge(1.0_wp)
      t_stop2 = huge(1.0_wp)
      blocker1 = 0
      do k = 1, n
         if (gate(k) == 1.0_wp) then
            tk = s(k) + 1.0_wp
            if (tk < t_stop1) then
               t_stop2 = t_stop1
               t_stop1 = tk
               blocker1 = k
            else if (tk < t_stop2) then
               t_stop2 = tk
            end if
         end if
      end do
      t_stop1 = min(t_stop1, t_end)
      t_stop2 = min(t_stop2, t_end)

      ! Phase 1: integrate [0, t_stop1] for weights, jac_s, and jac_gate
      nknots = 0
      do k = 1, n
         if (s(k) < t_stop1) then
            nknots = nknots + 1
            knots(nknots) = s(k)
            if (s(k) + 1.0_wp < t_stop1) then
               nknots = nknots + 1
               knots(nknots) = s(k) + 1.0_wp
            end if
         end if
      end do
      nknots = nknots + 1
      knots(nknots) = t_stop1
      call sort_knots(knots, nknots)

      do ik = 1, nknots - 1
         ta = knots(ik)
         tb = knots(ik + 1)
         dt = tb - ta
         if (dt <= 0.0_wp) cycle

         n_past = 0
         r = 0
         r_open = 0
         do k = 1, n
            if (s(k) + 1.0_wp <= ta) then
               n_past = n_past + 1
               past(n_past) = k
            else if (s(k) < tb) then
               r = r + 1
               act(r) = k
               if (gate(k) /= 0.0_wp) r_open = r_open + 1
            end if
         end do
         if (r == 0) cycle

         ! Division-free past survival products
         c_past = 1.0_wp
         if (n_past > 0) then
            pref(1) = 1.0_wp
            do p = 2, n_past
               pref(p) = pref(p - 1)*(1.0_wp - gate(past(p - 1)))
            end do
            suff = 1.0_wp
            do p = n_past, 1, -1
               c_past_excl(p) = pref(p)*suff
               suff = suff*(1.0_wp - gate(past(p)))
            end do
            c_past = suff
         end if

         if (r == 1) then
            i = act(1)
            call kernel_eval(ta - s(i), fa, om_fa, dummy)
            call kernel_eval(tb - s(i), fb, om_fb, dummy)
            df = merge(om_fa - om_fb, fb - fa, ta - s(i) > 0.5_wp)
            a(i) = a(i) + c_past*df
            if (want_jac .and. gate(i) /= 0.0_wp) then
               do p = 1, n_past
                  l = past(p)
                  jac_gate(i, l) = jac_gate(i, l) - gate(i)*c_past_excl(p)*df
               end do
            end if
            cycle
         end if

         if (r_open < r) then
            deg = KERNEL_DEG*r_open + (KERNEL_DEG - 1)
         else
            deg = KERNEL_DEG*r_open - 1
         end if
         q_req = deg/2 + 1
         call gl_select(q_req, slot, nq, npanel)

         do ip = 1, npanel
            call panel_bounds(ta, tb, npanel, ip, pa, dp)
            do iq = 1, nq
               call gl_node(self, slot, iq, u_pt, w_pt)
               t = pa + dp*u_pt
               wt = dp*w_pt
               do m = 1, r
                  k = act(m)
                  call kernel_eval(t - s(k), f_act(m), om_fk, rho_act(m))
                  q_act(m) = (1.0_wp - gate(k)) + gate(k)*om_fk
               end do

               pref(1) = 1.0_wp
               do m = 2, r
                  pref(m) = pref(m - 1)*q_act(m - 1)
               end do
               suff = 1.0_wp
               do m = r, 1, -1
                  p_excl1(m) = pref(m)*suff
                  suff = suff*q_act(m)
               end do

               do m = 1, r
                  i = act(m)
                  t_i = wt*rho_act(m)*p_excl1(m)
                  a(i) = a(i) + c_past*t_i
                  if (want_jac .and. gate(i) /= 0.0_wp) then
                     do p = 1, n_past
                        l = past(p)
                        jac_gate(i, l) = jac_gate(i, l) - gate(i)*c_past_excl(p)*t_i
                     end do
                  end if
               end do

               ! Active-active couplings for jac_gate and upper triangle of jac_s
               do m = 1, r
                  if (.not. want_jac) exit
                  i = act(m)
                  if (gate(i) == 0.0_wp) cycle
                  pref2(1) = 1.0_wp
                  do j = 2, r
                     if (j - 1 == m) then
                        pref2(j) = pref2(j - 1)
                     else
                        pref2(j) = pref2(j - 1)*q_act(j - 1)
                     end if
                  end do
                  suff = 1.0_wp
                  do m2 = r, 1, -1
                     if (m2 == m) cycle
                     l = act(m2)
                     prod2 = wt*c_past*pref2(m2)*suff
                     jac_gate(i, l) = jac_gate(i, l) - gate(i)*rho_act(m)*f_act(m2)*prod2
                     if (m2 > m .and. gate(l) /= 0.0_wp) then
                        dval = gate(i)*gate(l)*rho_act(m)*rho_act(m2)*prod2
                        jac_s(i, l) = jac_s(i, l) + dval
                     end if
                     suff = suff*q_act(m2)
                  end do
               end do
            end do
         end do
      end do

      ! Phase 2: integrate [t_stop1, t_stop2] for jac_gate(:, blocker1) only
      if (want_jac .and. blocker1 > 0 .and. t_stop2 > t_stop1) then
         nknots = 2
         knots(1) = t_stop1
         knots(2) = t_stop2
         do k = 1, n
            if (k == blocker1 .or. gate(k) == 0.0_wp) cycle
            if (s(k) > t_stop1 .and. s(k) < t_stop2) then
               nknots = nknots + 1
               knots(nknots) = s(k)
            end if
            if (s(k) + 1.0_wp > t_stop1 .and. s(k) + 1.0_wp < t_stop2) then
               nknots = nknots + 1
               knots(nknots) = s(k) + 1.0_wp
            end if
         end do
         call sort_knots(knots, nknots)

         do ik = 1, nknots - 1
            ta = knots(ik)
            tb = knots(ik + 1)
            dt = tb - ta
            if (dt <= 0.0_wp) cycle

            c_past = 1.0_wp
            r = 0
            do k = 1, n
               if (k == blocker1 .or. gate(k) == 0.0_wp) cycle
               if (s(k) + 1.0_wp <= ta) then
                  c_past = c_past*(1.0_wp - gate(k))
               else if (s(k) < tb) then
                  r = r + 1
                  act(r) = k
               end if
            end do
            if (r == 0 .or. c_past == 0.0_wp) cycle

            if (r == 1) then
               i = act(1)
               call kernel_eval(ta - s(i), fa, om_fa, dummy)
               call kernel_eval(tb - s(i), fb, om_fb, dummy)
               df = merge(om_fa - om_fb, fb - fa, ta - s(i) > 0.5_wp)
               jac_gate(i, blocker1) = jac_gate(i, blocker1) - gate(i)*c_past*df
               cycle
            end if

            deg = KERNEL_DEG*r - 1
            q_req = deg/2 + 1
            call gl_select(q_req, slot, nq, npanel)

            do ip = 1, npanel
               call panel_bounds(ta, tb, npanel, ip, pa, dp)
               do iq = 1, nq
                  call gl_node(self, slot, iq, u_pt, w_pt)
                  t = pa + dp*u_pt
                  wt = dp*w_pt*c_past
                  do m = 1, r
                     k = act(m)
                     call kernel_eval(t - s(k), f_act(m), om_fk, rho_act(m))
                     q_act(m) = (1.0_wp - gate(k)) + gate(k)*om_fk
                  end do
                  pref(1) = 1.0_wp
                  do m = 2, r
                     pref(m) = pref(m - 1)*q_act(m - 1)
                  end do
                  suff = 1.0_wp
                  do m = r, 1, -1
                     i = act(m)
                     jac_gate(i, blocker1) = jac_gate(i, blocker1) - gate(i)*wt*rho_act(m)*(pref(m)*suff)
                     suff = suff*q_act(m)
                  end do
               end do
            end do
         end do
      end if

      do i = 1, n
         weights(i) = gate(i)*a(i)
      end do
      if (.not. want_jac) return

      do i = 1, n
         jac_gate(i, i) = a(i)
      end do

      do l = 1, n
         do i = 1, l - 1
            jac_s(l, i) = jac_s(i, l)
         end do
      end do
      do i = 1, n
         jac_s(i, i) = -sum(jac_s(i, 1:n))
      end do

      inv_xmax = 1.0_wp/self%x_max
      do l = 1, n
         scale_l = inv_xmax*dx(l)
         do i = 1, n
            jac_phi(i, l) = jac_s(i, l)*scale_l
         end do
      end do
   end subroutine group_weights

   !> Branch weights and their derivatives along given input derivatives
   !>
   !> @param[in]  self      branch-weight instance
   !> @param[in]  phi       objective per branch (nbranch)
   !> @param[in]  gate      gate per branch (nbranch)
   !> @param[in]  dphi      objective derivatives (nparam, nbranch)
   !> @param[in]  dgate     gate derivatives (nparam, nbranch)
   !> @param[out] weights   branch weights (nbranch)
   !> @param[out] dweights  weight derivatives (nparam, nbranch)
   pure subroutine branch_weight_weights_grad(self, phi, gate, dphi, dgate, weights, dweights)
      !> Branch-weight instance
      class(branch_weight_type), intent(in) :: self
      !> Objective per branch
      real(wp), intent(in) :: phi(:)
      !> Gate per branch
      real(wp), intent(in) :: gate(:)
      !> Objective derivatives
      real(wp), intent(in) :: dphi(:, :)
      !> Gate derivatives
      real(wp), intent(in) :: dgate(:, :)
      !> Branch weights
      real(wp), intent(out) :: weights(:)
      !> Weight derivatives
      real(wp), intent(out) :: dweights(:, :)

      integer :: n, i, l
      real(wp) :: jac_phi(size(phi), size(phi)), jac_gate(size(phi), size(phi))

      n = size(phi)
      call self%weights_jac(phi, gate, weights, jac_phi, jac_gate)
      do i = 1, n
         dweights(:, i) = 0.0_wp
         do l = 1, n
            if (jac_phi(i, l) /= 0.0_wp) dweights(:, i) = dweights(:, i) + jac_phi(i, l)*dphi(:, l)
            if (jac_gate(i, l) /= 0.0_wp) dweights(:, i) = dweights(:, i) + jac_gate(i, l)*dgate(:, l)
         end do
      end do
   end subroutine branch_weight_weights_grad

   !> Zero-window limit of branch weights and optional Jacobians
   !>
   !> - Strictly ordered branches composite front-to-back; exact ties share under
   !>   uniform random order via `int_0^1 prod_{j /= i} (1 - g_j v) dv`
   !>
   !> @param[in]  self      branch-weight instance
   !> @param[in]  phi       objective per branch (n)
   !> @param[in]  gate      gate per branch (n)
   !> @param[out] weights   branch weights (n)
   !> @param[out] jac_phi   objective Jacobian, identically zero (n, n)
   !> @param[out] jac_gate  gate Jacobian (n, n)
   pure subroutine zero_window_weights(self, phi, gate, weights, jac_phi, jac_gate)
      !> Branch-weight instance
      class(branch_weight_type), intent(in) :: self
      !> Objective per branch
      real(wp), intent(in) :: phi(:)
      !> Gate per branch
      real(wp), intent(in) :: gate(:)
      !> Branch weights
      real(wp), intent(out) :: weights(:)
      !> Objective Jacobian
      real(wp), intent(out), optional :: jac_phi(:, :)
      !> Gate Jacobian
      real(wp), intent(out), optional :: jac_gate(:, :)

      integer :: n, g_start, g_end, m, i, j, k, l, p, iq, nq, q_req, slot, npanel, ip, n_prev
      integer :: ord(size(phi))
      real(wp) :: p_clamped(size(phi)), q_grp(size(phi)), pref(size(phi)), pref2(size(phi))
      real(wp) :: a_raw(size(phi)), t_excl(size(phi))
      real(wp) :: trans, pa, dp, u_pt, w_pt, v, wt, suff
      logical :: want_jac

      want_jac = present(jac_phi) .and. present(jac_gate)
      n = size(phi)
      weights(1:n) = 0.0_wp
      if (want_jac) then
         jac_phi(1:n, 1:n) = 0.0_wp
         jac_gate(1:n, 1:n) = 0.0_wp
      end if

      p_clamped = max(phi, 0.0_wp)
      call sort_order(p_clamped, ord, n)

      g_start = 1
      do while (g_start <= n)
         g_end = g_start
         do while (g_end < n)
            if (p_clamped(ord(g_end + 1)) /= p_clamped(ord(g_start))) exit
            g_end = g_end + 1
         end do
         m = g_end - g_start + 1
         n_prev = g_start - 1

         ! Division-free transmittance over all strictly closer branches
         trans = 1.0_wp
         if (n_prev > 0) then
            pref(1) = 1.0_wp
            do p = 2, n_prev
               pref(p) = pref(p - 1)*(1.0_wp - gate(ord(p - 1)))
            end do
            suff = 1.0_wp
            do p = n_prev, 1, -1
               t_excl(p) = pref(p)*suff
               suff = suff*(1.0_wp - gate(ord(p)))
            end do
            trans = suff
         end if

         if (m == 1) then
            i = ord(g_start)
            weights(i) = trans*gate(i)
            if (want_jac) jac_gate(i, i) = trans
            if (want_jac .and. gate(i) /= 0.0_wp) then
               do p = 1, n_prev
                  l = ord(p)
                  jac_gate(i, l) = -gate(i)*t_excl(p)
               end do
            end if
         else
            q_req = (m - 1)/2 + 1
            call gl_select(q_req, slot, nq, npanel)
            a_raw(1:m) = 0.0_wp
            do ip = 1, npanel
               call panel_bounds(0.0_wp, 1.0_wp, npanel, ip, pa, dp)
               do iq = 1, nq
                  call gl_node(self, slot, iq, u_pt, w_pt)
                  v = pa + dp*u_pt
                  wt = dp*w_pt
                  do j = 1, m
                     q_grp(j) = 1.0_wp - gate(ord(g_start + j - 1))*v
                  end do
                  pref(1) = 1.0_wp
                  do j = 2, m
                     pref(j) = pref(j - 1)*q_grp(j - 1)
                  end do
                  suff = 1.0_wp
                  do j = m, 1, -1
                     a_raw(j) = a_raw(j) + wt*(pref(j)*suff)
                     suff = suff*q_grp(j)
                  end do

                  if (want_jac .and. trans /= 0.0_wp) then
                     do j = 1, m
                        i = ord(g_start + j - 1)
                        if (gate(i) == 0.0_wp) cycle
                        pref2(1) = 1.0_wp
                        do k = 2, m
                           if (k - 1 == j) then
                              pref2(k) = pref2(k - 1)
                           else
                              pref2(k) = pref2(k - 1)*q_grp(k - 1)
                           end if
                        end do
                        suff = 1.0_wp
                        do k = m, 1, -1
                           if (k == j) cycle
                           l = ord(g_start + k - 1)
                           jac_gate(i, l) = jac_gate(i, l) - gate(i)*trans*wt*v*pref2(k)*suff
                           suff = suff*q_grp(k)
                        end do
                     end do
                  end if
               end do
            end do

            do j = 1, m
               i = ord(g_start + j - 1)
               weights(i) = gate(i)*trans*a_raw(j)
               if (want_jac) jac_gate(i, i) = trans*a_raw(j)
               if (want_jac .and. gate(i) /= 0.0_wp) then
                  do p = 1, n_prev
                     l = ord(p)
                     jac_gate(i, l) = -gate(i)*t_excl(p)*a_raw(j)
                  end do
               end if
            end do
         end if

         g_start = g_end + 1
      end do
   end subroutine zero_window_weights

   !> Cached Gauss-Legendre rule slot, node count, and panel count for `q_req`
   !>
   !> - `slot = 0` selects the 1-point midpoint rule (`u = 1/2`, `w = 1`)
   !> - `q_req > GL_MAX` subdivides the interval across equal panels of order `GL_MAX`;
   !>   no longer exact for the polynomial integrand, accurate to round-off
   !>
   !> @param[in]  q_req   minimum single-panel node count
   !> @param[out] slot    cached rule slot in `1..NGL`, or `0` for midpoint
   !> @param[out] nq      nodes per panel
   !> @param[out] npanel  number of equal sub-panels
   pure subroutine gl_select(q_req, slot, nq, npanel)
      !> Minimum single-panel node count
      integer, intent(in) :: q_req
      !> Cached rule slot
      integer, intent(out) :: slot
      !> Nodes per panel
      integer, intent(out) :: nq
      !> Number of equal sub-panels
      integer, intent(out) :: npanel

      integer :: idx

      if (q_req <= 1) then
         slot = 0
         nq = 1
         npanel = 1
      else if (q_req > GL_MAX) then
         slot = NGL
         nq = GL_MAX
         npanel = (q_req - 1)/GL_MAX + 1
      else
         npanel = 1
         slot = NGL
         nq = GL_MAX
         do idx = 1, NGL
            if (q_req <= GL_ORDERS(idx)) then
               slot = idx
               nq = GL_ORDERS(idx)
               exit
            end if
         end do
      end if
   end subroutine gl_select

   !> Node and weight `iq` of cached Gauss-Legendre rule `slot` on `[0, 1]`
   !>
   !> @param[in]  self  branch-weight instance
   !> @param[in]  slot  cached rule slot in `1..NGL`, or `0` for 1-point midpoint
   !> @param[in]  iq    node index
   !> @param[out] u     quadrature node on `[0, 1]`
   !> @param[out] w     quadrature weight on `[0, 1]`
   pure subroutine gl_node(self, slot, iq, u, w)
      !> Branch-weight instance
      class(branch_weight_type), intent(in) :: self
      !> Cached rule slot
      integer, intent(in) :: slot
      !> Node index
      integer, intent(in) :: iq
      !> Quadrature node on `[0, 1]`
      real(wp), intent(out) :: u
      !> Quadrature weight on `[0, 1]`
      real(wp), intent(out) :: w

      if (slot == 0) then
         u = 0.5_wp
         w = 1.0_wp
      else
         u = self%gl_u(iq, slot)
         w = self%gl_w(iq, slot)
      end if
   end subroutine gl_node

   !> Lower bound and width of equal sub-panel `ip` partitioning `[ta, tb]`
   !>
   !> @param[in]  ta      interval lower bound
   !> @param[in]  tb      interval upper bound
   !> @param[in]  npanel  number of equal sub-panels
   !> @param[in]  ip      panel index in `1..npanel`
   !> @param[out] pa      panel lower bound
   !> @param[out] dp      panel width
   pure subroutine panel_bounds(ta, tb, npanel, ip, pa, dp)
      !> Interval lower bound
      real(wp), intent(in) :: ta
      !> Interval upper bound
      real(wp), intent(in) :: tb
      !> Number of equal sub-panels
      integer, intent(in) :: npanel
      !> Panel index
      integer, intent(in) :: ip
      !> Panel lower bound
      real(wp), intent(out) :: pa
      !> Panel width
      real(wp), intent(out) :: dp

      real(wp) :: dt, pb

      if (npanel == 1) then
         pa = ta
         dp = tb - ta
      else
         dt = tb - ta
         pa = ta + (real(ip - 1, wp)/real(npanel, wp))*dt
         pb = merge(tb, ta + (real(ip, wp)/real(npanel, wp))*dt, ip == npanel)
         dp = pb - pa
      end if
   end subroutine panel_bounds

   !> Insertion sort of knot coordinates in ascending order
   !>
   !> - Local on purpose: a handful of entries per group, called per anchor from pure code
   !>
   !> @param[in,out] knots  knot coordinates
   !> @param[in]     n      number of active entries
   pure subroutine sort_knots(knots, n)
      !> Knot coordinates
      real(wp), intent(inout) :: knots(:)
      !> Active count
      integer, intent(in) :: n

      integer :: i, j
      real(wp) :: key

      do i = 2, n
         key = knots(i)
         j = i - 1
         do while (j >= 1)
            if (knots(j) <= key) exit
            knots(j + 1) = knots(j)
            j = j - 1
         end do
         knots(j + 1) = key
      end do
   end subroutine sort_knots

   !> Insertion sort returning ascending index order of `vals(1:n)`
   !>
   !> - Local on purpose, as [[sort_knots]]; stable, so tied branches keep input order
   !>
   !> @param[in]  vals  values to order
   !> @param[out] ord   indices in ascending value order
   !> @param[in]  n     active count
   pure subroutine sort_order(vals, ord, n)
      !> Values to order
      real(wp), intent(in) :: vals(:)
      !> Sorted index permutation
      integer, intent(out) :: ord(:)
      !> Active count
      integer, intent(in) :: n

      integer :: i, j, key_idx
      real(wp) :: key_val

      do i = 1, n
         ord(i) = i
      end do
      do i = 2, n
         key_idx = ord(i)
         key_val = vals(key_idx)
         j = i - 1
         do while (j >= 1)
            if (vals(ord(j)) <= key_val) exit
            ord(j + 1) = ord(j)
            j = j - 1
         end do
         ord(j + 1) = key_idx
      end do
   end subroutine sort_order

end module moist_cavity_drop_branching
