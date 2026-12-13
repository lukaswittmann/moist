!> Test suite for the timer
module test_utils_timer
   use mctc_env, only: wp, i8
   use testdrive, only: new_unittest, unittest_type, error_type, check, skip_test
   use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
   use moist_utils_timer, only: timer_type, cat_setup, cat_gradient, cat_solve, cat_preconditioner
   implicit none(type, external)
   private

   public :: collect_utils_timer

contains

   !> Collect all timer tests
   subroutine collect_utils_timer(testsuite)
      !> Collection of tests
      type(unittest_type), allocatable, intent(out) :: testsuite(:)

      testsuite = [ &
         new_unittest("loop_accumulation", test_loop_accumulation), &
         new_unittest("nesting_and_paths", test_nesting_and_paths), &
         new_unittest("unbalanced_poisons_nan", test_unbalanced_poisons_nan), &
         new_unittest("mismatch_unwind", test_mismatch_unwind), &
         new_unittest("handle_fast_path", test_handle_fast_path), &
         new_unittest("last_interval", test_last_interval), &
         new_unittest("current_open_node", test_current_open_node), &
         new_unittest("introspection", test_introspection), &
         new_unittest("double_start_poisons", test_double_start_poisons), &
         new_unittest("stale_handle_safe", test_stale_handle_safe), &
         new_unittest("unwind_to_depth", test_unwind_to_depth), &
         new_unittest("reset_and_inactive", test_reset_and_inactive), &
         new_unittest("seconds_scale", test_seconds_scale), &
         new_unittest("growth_preserves_tree", test_growth_preserves_tree), &
         new_unittest("reset_open_and_poisoned", test_reset_open_and_poisoned), &
         new_unittest("handle_and_mismatch_contracts", test_handle_and_mismatch_contracts), &
         new_unittest("simple_report", test_simple_report), &
         new_unittest("report_leaves_open_timers", test_report_leaves_open_timers), &
         new_unittest("category_summary", test_category_summary), &
         new_unittest("last_elapsed", test_last_elapsed) &
         ]

   end subroutine collect_utils_timer

   !> Spin the CPU for a short but measurable interval
   !>
   !> Ends only after the timer's clock has ticked; ifx on Windows ticks too
   !> coarsely for the loop alone
   !>
   !> @param[in] minimum  minimum elapsed seconds, default one clock tick
   subroutine busy(minimum)
      !> Minimum elapsed seconds
      real(wp), optional, intent(in) :: minimum
      integer :: k
      integer(i8) :: c0, c, rate
      real(wp) :: x, duration
      duration = 0.0_wp
      if (present(minimum)) duration = minimum
      call system_clock(c0, rate)
      x = 0.0_wp
      do k = 1, 50000
         x = x + sqrt(real(k, wp))
      end do
      if (x < 0.0_wp) error stop
      do
         call system_clock(c)
         if (c /= c0 .and. real(c - c0, wp) >= duration*real(rate, wp)) exit
      end do
   end subroutine busy

   !> Re-entering a name accumulates into one node and counts every call
   subroutine test_loop_accumulation(error)
      type(error_type), allocatable, intent(out) :: error
      type(timer_type) :: t
      real(wp) :: t_once, t_first, t_five
      integer :: i

      call t%new()

      call t%start("once")
      call busy()
      call t%stop()
      t_once = t%get("once")

      call t%start("many")
      call t%start("inner")
      call busy()
      call t%stop()
      t_first = t%get("many/inner")
      do i = 2, 5
         call t%start("inner")
         call busy()
         call t%stop()
      end do
      call t%stop()
      t_five = t%get("many/inner")
      ! A subsequent short interval cannot erase previously accumulated time
      call t%start("many")
      call t%start("inner")
      call t%stop()
      call t%stop()
      call check(error, t%get("many/inner") >= t_five, "re-entry preserves all previous intervals")
      if (allocated(error)) return

      call check(error, t_once > 0.0_wp, "single interval must accrue time")
      if (allocated(error)) return
      call check(error, .not. ieee_is_nan(t_five), "looped timer must not be NaN")
      if (allocated(error)) return
      ! re-entering the name must add to the node, not replace its time
      call check(error, t_five > t_first, "five accumulations must exceed one")
      if (allocated(error)) return
      ! the parent must contain at least its child's time
      call check(error, t%get("many") >= t_five, "parent must contain child time")

      call t%delete()
   end subroutine test_loop_accumulation

   !> Identical leaf names under different parents are distinct nodes
   subroutine test_nesting_and_paths(error)
      type(error_type), allocatable, intent(out) :: error
      type(timer_type) :: t

      call t%new()

      ! same leaf name "solve" under two different parents
      call t%start("A")
      call t%start("solve")
      call busy()
      call t%stop()
      call t%stop()

      call t%start("B")
      call t%start("solve")
      call t%start("deep")
      call busy()
      call t%stop()
      call t%stop()
      call t%stop()

      call check(error, t%get("A/solve") > 0.0_wp, "A/solve must exist")
      if (allocated(error)) return
      call check(error, t%get("B/solve/deep") > 0.0_wp, "3-level path must resolve")
      if (allocated(error)) return
      ! an unknown path returns exactly zero (never created)
      call check(error, t%get("A/nonexistent") == 0.0_wp, "unknown path -> 0")

      call t%delete()
   end subroutine test_nesting_and_paths

   !> A timer started and never stopped reports NaN
   subroutine test_unbalanced_poisons_nan(error)
      type(error_type), allocatable, intent(out) :: error
      type(timer_type) :: t

      call t%new()

      call t%start("closed")
      call busy()
      call t%stop()

      call t%start("leaked")
      ! deliberately no stop

      call check(error, .not. ieee_is_nan(t%get("closed")), "balanced timer is finite")
      if (allocated(error)) return
      call check(error, ieee_is_nan(t%get("leaked")), "unstopped timer must be NaN")

      call t%delete()
   end subroutine test_unbalanced_poisons_nan

   !> stop("outer") while "inner" is still open unwinds and poisons "inner",
   !> while "outer" itself closes cleanly
   subroutine test_mismatch_unwind(error)
      type(error_type), allocatable, intent(out) :: error
      type(timer_type) :: t

      call t%new()

      call t%start("outer")
      call t%start("inner")
      call busy()
      ! close the outer frame by name while inner is still open
      call t%stop("outer")

      call check(error, ieee_is_nan(t%get("outer/inner")), &
                 "skipped inner frame must be poisoned")
      if (allocated(error)) return
      call check(error, .not. ieee_is_nan(t%get("outer")), &
                 "named-stop target must close cleanly")

      call t%delete()
   end subroutine test_mismatch_unwind

   !> The handle (resolve + start/stop id) fast path accumulates into the same
   !> node as the name-based path
   subroutine test_handle_fast_path(error)
      type(error_type), allocatable, intent(out) :: error
      type(timer_type) :: t
      integer :: h_parent, h_child
      integer :: i

      call t%new()

      h_parent = t%resolve("grad", 0, cat_gradient)
      h_child = t%resolve("kernel", h_parent)

      call t%start(h_parent)
      do i = 1, 4
         call t%start(h_child)
         call busy()
         call t%stop(h_child)
      end do
      call t%stop(h_parent)

      call check(error, t%get("grad/kernel") > 0.0_wp, "handle child must accrue time")
      if (allocated(error)) return
      call check(error, .not. ieee_is_nan(t%get("grad")), "handle parent must be finite")

      call t%delete()
   end subroutine test_handle_fast_path

   !> last returns the most recent closed interval, 0 before any stop or for an
   !> unknown handle
   subroutine test_last_interval(error)
      type(error_type), allocatable, intent(out) :: error
      type(timer_type) :: t
      integer :: h, idle
      real(wp) :: first, total

      call t%new()
      h = t%resolve("step", 0)
      idle = t%resolve("idle", 0)
      call check(error, t%last(h) == 0.0_wp .and. t%last(idle) == 0.0_wp, "no interval before a stop")
      if (allocated(error)) return

      call t%start(h)
      call busy()
      call t%stop(h)
      first = t%node_time(h)
      call check(error, abs(t%last(h) - first) <= 1.0e-9_wp, "first last equals the first interval")
      if (allocated(error)) return

      call t%start(h)
      call busy()
      call t%stop(h)
      total = t%node_time(h)
      call check(error, t%last(h) >= 0.0_wp .and. t%last(h) <= total, "last lies within the total")
      if (allocated(error)) return
      call check(error, abs(t%last(h) - (total - first)) <= 1.0e-9_wp, "last equals the second interval")
      if (allocated(error)) return
      call check(error, t%last(idle) == 0.0_wp, "never-stopped node stays at 0")
      if (allocated(error)) return
      call check(error, t%last(0) == 0.0_wp .and. t%last(-1) == 0.0_wp .and. &
                 t%last(t%num_nodes() + 1) == 0.0_wp, "unknown handle gives 0")

      call t%delete()
   end subroutine test_last_interval

   !> current() returns the innermost open node so a handle-based consumer can
   !> nest its timers under whatever the caller opened by name (0 when nothing is
   !> open). This is what the DROP gradient hot loop uses to attach its fine
   !> timers under the caller's "Gradients" node regardless of nesting depth
   subroutine test_current_open_node(error)
      type(error_type), allocatable, intent(out) :: error
      type(timer_type) :: t
      integer :: outer, inner, child

      call t%new()

      call check(error, t%current() == 0, "no open node initially")
      if (allocated(error)) return

      call t%start("outer")
      outer = t%resolve("outer", 0)
      call check(error, t%current() == outer, "current is the open outer node")
      if (allocated(error)) return

      call t%start("inner")
      inner = t%resolve("inner", outer)
      call check(error, t%current() == inner, "current follows into the inner node")
      if (allocated(error)) return

      ! a handle resolved against current() nests under the open node
      child = t%resolve("child", t%current())
      call check(error, t%node_depth(child) == 2, "child of current sits at depth 2")
      if (allocated(error)) return

      call t%stop()
      call check(error, t%current() == outer, "current pops back to outer")
      if (allocated(error)) return
      call t%stop()
      call check(error, t%current() == 0, "current empty after all stops")

      call t%delete()
   end subroutine test_current_open_node

   !> The read-only introspection API enumerates the registered tree in
   !> pre-order (parent before child), with names, depths and times consistent
   !> with path lookup. This is what programmatic consumers (e.g. the DROP
   !> timing benchmark) use instead of a hardcoded node table
   subroutine test_introspection(error)
      type(error_type), allocatable, intent(out) :: error
      type(timer_type) :: t

      call t%new()

      call t%start("A", category=cat_setup)   ! node 1, depth 0
      call t%start("b1")                       ! node 2, depth 1
      call busy()
      call t%stop()
      call t%start("b2")                       ! node 3, depth 1
      call t%start("c")                        ! node 4, depth 2
      call busy()
      call t%stop()
      call t%stop()
      call t%stop()

      call check(error, t%num_nodes() == 4, "expected four registered nodes")
      if (allocated(error)) return
      ! registration order is pre-order: parent registered before its children
      call check(error, t%node_name(1) == "A" .and. t%node_depth(1) == 0, &
                 "node 1 is top-level A")
      if (allocated(error)) return
      call check(error, t%node_name(4) == "c" .and. t%node_depth(4) == 2, &
                 "node 4 is c at depth 2")
      if (allocated(error)) return
      ! time by index matches time by path
      call check(error, t%node_time(4) == t%get("A/b2/c"), &
                 "node_time(id) must equal get(path)")

      call t%delete()
   end subroutine test_introspection

   !> A second start on an already-running node is an imbalance (a missing stop):
   !> it must poison the node so the dropped interval surfaces as NaN rather than
   !> being silently discarded
   subroutine test_double_start_poisons(error)
      type(error_type), allocatable, intent(out) :: error
      type(timer_type) :: t
      integer :: h

      call t%new()
      h = t%resolve("x", 0)

      call t%start(h)
      call busy()
      call t%start(h)   ! second start without an intervening stop -> imbalance
      call busy()
      call t%stop(h)

      call check(error, ieee_is_nan(t%node_time(h)), "double-started node must be NaN")

      call t%delete()
   end subroutine test_double_start_poisons

   !> Out-of-range / stale handles are a safe no-op on every id-taking entry
   !> point, never an out-of-bounds access
   subroutine test_stale_handle_safe(error)
      type(error_type), allocatable, intent(out) :: error
      type(timer_type) :: t
      integer :: bad

      call t%new()
      call t%start("real")
      call t%stop()

      bad = t%num_nodes() + 100   ! never a registered id

      ! none of these may crash or corrupt the tree
      call t%start(bad)
      call t%stop(bad)
      call t%start(0)
      call t%stop(-3)

      call check(error, t%num_nodes() == 1, "stale ids register no nodes")
      if (allocated(error)) return
      call check(error, ieee_is_nan(t%node_time(bad)), "stale id time is NaN")
      if (allocated(error)) return
      call check(error, len(t%node_name(bad)) == 0, "stale id name is empty")
      if (allocated(error)) return
      call check(error, t%node_depth(bad) == 0, "stale id depth is 0")
      if (allocated(error)) return
      ! the real node is untouched
      call check(error, .not. ieee_is_nan(t%node_time(1)), "real node still finite")

      call t%delete()
   end subroutine test_stale_handle_safe

   !> unwind(depth) closes frames left open by an early (error) return, restoring
   !> the shared stack to a saved depth; the closed frames record partial time and
   !> are NOT poisoned (they ran, the routine just bailed out)
   subroutine test_unwind_to_depth(error)
      type(error_type), allocatable, intent(out) :: error
      type(timer_type) :: t
      integer :: d, outer

      call t%new()

      call t%start("outer")
      outer = t%resolve("outer", 0)
      d = t%current_depth()            ! baseline with only "outer" open

      call t%start("mid")
      call t%start("leaf")             ! two extra frames left open
      call check(error, t%current_depth() == d + 2, "two frames opened above baseline")
      if (allocated(error)) return

      call t%unwind(d)                 ! simulate an early return unwinding to baseline

      call check(error, t%current_depth() == d, "unwind restores the saved depth")
      if (allocated(error)) return
      call check(error, t%current() == outer, "outer is open again after unwind")
      if (allocated(error)) return
      ! unwound frames were stopped cleanly (partial time), not poisoned
      call check(error, .not. ieee_is_nan(t%get("outer/mid")), "unwound frame closed cleanly")
      if (allocated(error)) return

      call t%stop()                    ! close outer -> balanced
      call check(error, t%current_depth() == 0, "stack empty after final stop")

      call t%delete()
   end subroutine test_unwind_to_depth

   !> reset() zeroes accumulated time but keeps the registered tree; an inactive
   !> (deleted) timer is a safe no-op that reports zero
   subroutine test_reset_and_inactive(error)
      type(error_type), allocatable, intent(out) :: error
      type(timer_type) :: t

      call t%new()

      call t%start("step", category=cat_setup)
      call busy()
      call t%stop()
      call check(error, t%get("step") > 0.0_wp, "time accrued before reset")
      if (allocated(error)) return

      call t%reset()
      ! node still resolvable (tree kept) but time zeroed
      call check(error, t%get("step") == 0.0_wp, "reset zeroes accumulated time")
      if (allocated(error)) return

      ! deleted timer: all queries are safe no-ops
      call t%delete()
      call check(error, t%get() == 0.0_wp, "inactive total is zero")
      if (allocated(error)) return
      ! start/stop on an inactive timer must not crash
      call t%start("noop")
      call t%stop()
   end subroutine test_reset_and_inactive

   !> Seconds agree with independent enclosing and enclosed wall-clock intervals
   subroutine test_seconds_scale(error)
      type(error_type), allocatable, intent(out) :: error
      type(timer_type) :: t
      integer(i8) :: before_new, after_new, before_start, after_start, before_stop, after_stop
      integer(i8) :: before_get, after_get, rate, tick
      real(wp) :: seconds, lower, upper

      call system_clock(before_new, rate)
      ! Without a clock there is nothing to measure, and the polling loop below
      ! would never exit
      if (rate <= 0) then
         call skip_test(error, "system clock reports no count rate")
         return
      end if
      call t%new()
      call system_clock(after_new)
      call system_clock(before_start)
      call t%start("measured")
      call system_clock(after_start)
      ! Independent clock polling guarantees a measurable interval even at -O2
      do
         call system_clock(tick)
         if (real(tick - after_start, wp)/real(rate, wp) >= 0.02_wp) exit
      end do
      call system_clock(before_stop)
      call t%stop()
      call system_clock(after_stop)
      seconds = t%get("measured")
      lower = real(before_stop - after_start, wp)/real(rate, wp)
      upper = real(after_stop - before_start, wp)/real(rate, wp)
      call check(error, seconds >= 0.5_wp*lower .and. seconds <= 2.0_wp*upper, &
                 "node seconds must use clock rate")
      if (allocated(error)) return
      call system_clock(before_get)
      seconds = t%get()
      call system_clock(after_get)
      lower = real(before_get - after_new, wp)/real(rate, wp)
      upper = real(after_get - before_new, wp)/real(rate, wp)
      call check(error, seconds >= 0.5_wp*lower .and. seconds <= 2.0_wp*upper, &
                 "total seconds must use clock rate")
      call t%delete()
   end subroutine test_seconds_scale

   !> Growing the registry, hash table and nesting stack preserves existing nodes
   subroutine test_growth_preserves_tree(error)
      type(error_type), allocatable, intent(out) :: error
      type(timer_type) :: t
      integer :: i, h, saved, ids(80)
      character(len=16) :: name
      real(wp) :: saved_time

      call t%new()
      call t%start("saved")
      call busy()
      call t%stop()
      saved = t%resolve("saved", 0)
      saved_time = t%node_time(saved)
      do i = 1, 80
         write (name, "(a,i0)") "node", i
         call t%start(trim(name))
         ids(i) = t%current()
      end do
      call check(error, t%current_depth() == 80, "deep stack grows")
      if (allocated(error)) return
      do i = 80, 1, -1
         write (name, "(a,i0)") "node", i
         call check(error, t%current() == ids(i), "stack retains open handles across growth")
         if (allocated(error)) return
         call check(error, t%node_name(ids(i)) == trim(name), "names survive node growth")
         if (allocated(error)) return
         call check(error, t%node_depth(ids(i)) == i - 1, "parents survive node growth")
         if (allocated(error)) return
         if (i == 1) then
            h = t%resolve(trim(name), 0)
         else
            h = t%resolve(trim(name), ids(max(1, i - 1)))
         end if
         call check(error, h == ids(i), "rehashing retains existing name-parent pairs")
         if (allocated(error)) return
         call t%stop()
      end do
      call check(error, t%num_nodes() == 81, "resolving grown tree creates no duplicates")
      if (allocated(error)) return
      call check(error, t%node_time(saved) == saved_time, "accumulated ticks survive growth")
      call t%delete()
   end subroutine test_growth_preserves_tree

   !> Reset closes open frames and clears persistent imbalance while preserving handles
   subroutine test_reset_open_and_poisoned(error)
      type(error_type), allocatable, intent(out) :: error
      type(timer_type) :: t
      integer :: h

      call t%new()
      h = t%resolve("poisoned", 0)
      call t%stop(h)
      call check(error, ieee_is_nan(t%node_time(h)), "stop without start poisons node")
      if (allocated(error)) return
      call t%start("open")
      call t%reset()
      call check(error, t%num_nodes() == 2, "reset preserves registered tree")
      if (allocated(error)) return
      call check(error, t%current_depth() == 0 .and. t%current() == 0, "reset empties stack")
      if (allocated(error)) return
      call check(error, t%get("open") == 0.0_wp, "reset closes open timers")
      if (allocated(error)) return
      call check(error, t%node_time(h) == 0.0_wp, "reset clears poisoning")
      if (allocated(error)) return
      call t%start(h)
      call busy()
      call t%stop(h)
      ! >= 0, not > 0: one busy() may not advance a coarse clock; poisoning gives NaN
      call check(error, t%node_time(h) >= 0.0_wp, "handle remains usable after reset")
      if (allocated(error)) return
      call t%new()
      call check(error, t%num_nodes() == 0 .and. t%current_depth() == 0, "new clears previous tree")
      call t%delete()
   end subroutine test_reset_open_and_poisoned

   !> Handles distinguish equal leaf names and named mismatch restores the stack
   subroutine test_handle_and_mismatch_contracts(error)
      type(error_type), allocatable, intent(out) :: error
      type(timer_type) :: t
      integer :: a, b, ha, hb, i, parents(80), leaves(80)
      character(len=16) :: name

      call t%new()
      ! Many distinct pairs exercise probing collisions without assuming slot layout
      do i = 1, 80
         write (name, "(a,i0)") "parent", i
         parents(i) = t%resolve(trim(name), 0)
      end do
      do i = 1, 80
         leaves(i) = t%resolve("same_leaf", parents(i))
         call check(error, count(leaves(1:i) == leaves(i)) == 1, "parent identity survives hash probing")
         if (allocated(error)) return
      end do
      a = t%resolve("A", 0)
      b = t%resolve("B", 0)
      ha = t%resolve("leaf", a)
      hb = t%resolve("leaf", b)
      call check(error, ha /= hb, "equal names under distinct parents have distinct handles")
      if (allocated(error)) return
      call t%start(ha)
      call busy()
      call t%stop(ha)
      call check(error, t%get("B/leaf") == 0.0_wp, "path lookup observes parent identity")
      if (allocated(error)) return
      call check(error, t%current_depth() == 0, "handle start and stop do not push frames")
      if (allocated(error)) return
      call t%start("outer")
      call t%start("inner")
      call t%stop("absent")
      call check(error, t%current_depth() == 2, "unknown stop name preserves open stack")
      if (allocated(error)) return
      call t%stop("outer")
      call check(error, t%current_depth() == 0 .and. t%current() == 0, "mismatch empties skipped stack")
      if (allocated(error)) return
      call t%stop()
      call check(error, t%current_depth() == 0, "stop on empty stack keeps it empty")
      if (allocated(error)) return
      call check(error, .not. ieee_is_nan(t%get("outer")), "stop on empty stack is a no-op")
      call t%delete()
   end subroutine test_handle_and_mismatch_contracts

   !> The simple report shows levels 0-2 and the wall time, without the full
   !> report's shares, category pivot or CPU time; the full report of the same
   !> tree is the positive control
   subroutine test_simple_report(error)
      type(error_type), allocatable, intent(out) :: error
      type(timer_type) :: t
      character(len=*), parameter :: markers(*) = [character(len=12) :: &
         "lvl0_root", "lvl1_child", "lvl2_grand", "lvl3_deep", &
         "Wall time", "%tot", "by category", "CPU-time"]
      logical :: found(size(markers))

      call t%new(verbose=.true.)
      call t%start("lvl0_root", category=cat_setup)
      call t%start("lvl1_child")
      call t%start("lvl2_grand")
      call t%start("lvl3_deep")
      call busy()
      call t%stop()
      call t%stop()
      call t%stop()
      call t%stop()

      call scan_report(t, .true., markers, found, error)
      if (allocated(error)) return
      call check(error, all(found(1:3)) .and. .not. found(4), "simple report shows levels 0-2 only")
      if (allocated(error)) return
      call check(error, found(5), "simple report closes with the wall time")
      if (allocated(error)) return
      call check(error, .not. any(found(6:8)), "simple report has no shares, categories or CPU time")
      if (allocated(error)) return

      call scan_report(t, .true., markers, found, error, max_depth=huge(1))
      if (allocated(error)) return
      call check(error, found(3) .and. .not. found(4), "simple report caps a deeper request at level 2")
      if (allocated(error)) return

      call scan_report(t, .true., markers, found, error, max_depth=1)
      if (allocated(error)) return
      call check(error, found(2) .and. .not. found(3), "simple report honours a shallower request")
      if (allocated(error)) return

      call scan_report(t, .false., markers, found, error)
      if (allocated(error)) return
      call check(error, found(4) .and. all(found(6:8)), &
                 "full report shows level 3, shares, categories and CPU time")
      call t%delete()
   end subroutine test_simple_report

   !> Both reports show a timer that is still open as running, without a NaN in
   !> the tree or the category pivot, and leave it measuring: after its stop it
   !> reads a finite time
   subroutine test_report_leaves_open_timers(error)
      type(error_type), allocatable, intent(out) :: error
      type(timer_type) :: t
      character(len=*), parameter :: markers(*) = [character(len=12) :: &
         "running", "NaN", "by category"]
      logical :: found(size(markers))

      call t%new(verbose=.true.)
      call t%start("closed", category=cat_setup)
      call busy()
      call t%stop()
      call t%start("open", category=cat_gradient)
      call t%start("inner")
      call busy()

      call scan_report(t, .false., markers, found, error)
      if (allocated(error)) return
      call check(error, found(1) .and. .not. found(2), "full report shows open timers as running")
      if (allocated(error)) return
      call check(error, found(3), "full report keeps the pivot of the closed timers")
      if (allocated(error)) return
      call scan_report(t, .true., markers, found, error)
      if (allocated(error)) return
      call check(error, found(1) .and. .not. found(2), "simple report shows open timers as running")
      if (allocated(error)) return

      call t%stop("inner")
      call t%stop("open")
      call check(error, .not. ieee_is_nan(t%get("open")), "a report leaves an open timer measuring")
      if (allocated(error)) return
      call check(error, .not. ieee_is_nan(t%get("open/inner")), "a report leaves a nested open timer measuring")
      call t%delete()
   end subroutine test_report_leaves_open_timers

   !> last() reports the single span of the most recently stopped timer
   subroutine test_last_elapsed(error)
      type(error_type), allocatable, intent(out) :: error
      type(timer_type) :: t
      real(wp) :: t1, t2, t_total, t_inner, t_outer
      integer :: h

      call t%new()
      call check(error, t%last() == 0.0_wp, "fresh timer reports zero last elapsed")
      if (allocated(error)) return

      call t%start("repeat")
      call busy()
      call t%stop("repeat")
      t1 = t%last()
      call check(error, t1 > 0.0_wp, "first stop records positive last elapsed")
      if (allocated(error)) return
      call check(error, abs(t1 - t%get("repeat")) <= 1.0e-12_wp*max(1.0_wp, t1), &
                 "first stop last elapsed equals node total")
      if (allocated(error)) return

      call t%start("repeat")
      call busy()
      call t%stop("repeat")
      t2 = t%last()
      t_total = t%get("repeat")
      call check(error, t2 > 0.0_wp .and. t2 < t_total, &
                 "re-entered stop reports single span rather than cumulative total")
      if (allocated(error)) return
      call check(error, abs((t1 + t2) - t_total) <= 1.0e-12_wp*max(1.0_wp, t_total), &
                 "individual spans sum to accumulated total")
      if (allocated(error)) return

      call t%start("outer")
      call t%start("inner")
      call busy()
      call t%stop("inner")
      t_inner = t%last()
      call busy()
      call t%stop("outer")
      t_outer = t%last()
      call check(error, abs(t_inner - t%get("outer/inner")) <= 1.0e-12_wp*max(1.0_wp, t_inner), &
                 "nested inner stop updates last elapsed")
      if (allocated(error)) return
      call check(error, abs(t_outer - t%get("outer")) <= 1.0e-12_wp*max(1.0_wp, t_outer), &
                 "enclosing outer stop updates last elapsed")
      if (allocated(error)) return

      h = t%resolve("handle", 0)
      call t%start(h)
      call busy()
      call t%stop(h)
      call check(error, t%last() > 0.0_wp, "handle stop updates last elapsed")
      if (allocated(error)) return

      call t%stop(h)
      call check(error, ieee_is_nan(t%last()), "poisoned stop without start yields NaN")
      if (allocated(error)) return

      call t%reset()
      call check(error, t%last() == 0.0_wp, "reset zeroes last elapsed")
      if (allocated(error)) return

      call t%start(h)
      call t%start(h)
      call t%stop(h)
      call check(error, ieee_is_nan(t%last()), "double-started stop yields NaN")
      if (allocated(error)) return

      call t%delete()
      call check(error, t%last() == 0.0_wp, "deleted timer reports zero last elapsed")
   end subroutine test_last_elapsed

   !> Write a report of `t` to a scratch unit and report which markers appear
   !>
   !> @param[inout] t          timer to report
   !> @param[in]    simple     write the simple report instead of the full one
   !> @param[in]    markers    substrings to look for
   !> @param[out]   found      whether each marker appears in the report
   !> @param[out]   error      scratch-unit failure
   !> @param[in]    max_depth  optional depth passed to the report
   subroutine scan_report(t, simple, markers, found, error, max_depth)
      type(timer_type), intent(inout) :: t
      logical, intent(in) :: simple
      character(len=*), intent(in) :: markers(:)
      logical, intent(out) :: found(:)
      type(error_type), allocatable, intent(out) :: error
      integer, intent(in), optional :: max_depth
      integer :: iu, stat, k
      character(256) :: line

      found = .false.
      open (newunit=iu, status="scratch", action="readwrite", iostat=stat)
      call check(error, stat == 0, "scratch unit for the timer report opens")
      if (allocated(error)) return
      if (simple) then
         call t%write_simple(iu, max_depth=max_depth)
      else
         call t%write(iu, max_depth=max_depth)
      end if
      rewind (iu)
      do
         read (iu, "(a)", iostat=stat) line
         if (stat /= 0) exit
         do k = 1, size(markers)
            found(k) = found(k) .or. index(line, trim(markers(k))) > 0
         end do
      end do
      close (iu)
   end subroutine scan_report

   !> A summary category combines disjoint stages once and preserves the wall-time partition
   subroutine test_category_summary(error)
      type(error_type), allocatable, intent(out) :: error
      type(timer_type) :: t
      character(len=14), parameter :: stages(3) = [character(len=14) :: "Setup", "Linearization", "Krylov solve"]
      integer, parameter :: categories(3) = [cat_setup, cat_solve, cat_solve]
      integer :: i, iu, stat, nsummary
      real(wp) :: expected, reported, value, category_total
      logical :: in_summary, detail_visible
      character(len=256) :: line

      call t%new()
      call t%set_category_summary(cat_preconditioner, .true.)
      call t%start("total", category=cat_solve)
      expected = 0.0_wp
      do i = 1, size(stages)
         call t%start(trim(stages(i)), category=categories(i))
         call t%start("detail", category=cat_preconditioner)
         call busy(0.005_wp)
         call t%stop()
         expected = expected + t%get("total/"//trim(stages(i))//"/detail")
         call t%stop()
      end do
      call t%stop()

      open (newunit=iu, status="scratch", action="readwrite", iostat=stat)
      call check(error, stat == 0, "scratch unit for the summary report opens")
      if (allocated(error)) return
      call t%write(iu)
      rewind (iu)
      in_summary = .false.
      detail_visible = .false.
      nsummary = 0
      reported = -1.0_wp
      category_total = 0.0_wp
      do
         read (iu, "(a)", iostat=stat) line
         if (stat /= 0) exit
         if (index(line, "detail") > 0) detail_visible = .true.
         if (index(line, "by category") > 0) in_summary = .true.
         if (.not. in_summary) cycle
         if (index(line, "====") > 0) exit
         read (line(28:), *, iostat=stat) value
         if (stat /= 0) cycle
         category_total = category_total + value
         if (trim(adjustl(line(1:27))) == "Preconditioner") then
            nsummary = nsummary + 1
            reported = value
         end if
      end do
      close (iu)

      call check(error, .not. detail_visible, "summary category has no detail rows in the tree")
      if (allocated(error)) return
      call check(error, nsummary == 1, "summary category appears once across all stages")
      if (allocated(error)) return
      call check(error, abs(reported - expected) <= 5.1e-5_wp, "summary includes every measured phase")
      if (allocated(error)) return
      call check(error, abs(category_total - t%get("total")) <= 2.0e-4_wp, "categories do not count time twice")
      if (allocated(error)) return

      open (newunit=iu, status="scratch", action="readwrite")
      call t%write_simple(iu)
      rewind (iu)
      detail_visible = .false.
      do
         read (iu, "(a)", iostat=stat) line
         if (stat /= 0) exit
         if (index(line, "detail") > 0) detail_visible = .true.
      end do
      close (iu)
      call check(error, .not. detail_visible, "simple report also folds summary categories into parents")
      call t%delete()
   end subroutine test_category_summary

end module test_utils_timer
