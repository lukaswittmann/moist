!> Resolved per-atom data of one side of an interaction
!>
!> - Resolved plain data for kernels: merged LJ parameters, tail charges and field-presence flag
!> - Per-atom data from owning terms
!> - Radial or volume field passed separately from sites
!> - Whole-side field term owns every charge; tail charges for Ng tails only
!> - Optional tail point multipoles beside the tail charges, from the same owning terms: dipoles (3 rows) or
!>   dipoles and symmetric second moments (9 rows: x, y, z, xx, yy, zz, xy, xz, yz)
!> - No point-charge field beside a supplied field
module moist_model_moz_potential_sites
   use mctc_env, only: wp
   use moist_model_moz_potential_lj_base, only: lj_12_6_type
   implicit none(type, external)
   private

   public :: potential_sites_type

   !> Resolved per-atom data of one side
   type :: potential_sites_type
      !> Number of atoms of the side
      integer :: natom = 0
      !> Merged Lennard-Jones parameters; absent when no term has any
      type(lj_12_6_type), allocatable :: pair
      !> Merged tail charges, e (natom); absent when no term has charges
      real(wp), allocatable :: q(:)
      !> Merged tail point multipoles, e bohr and e bohr**2 (3 or 9, natom); absent when no term supplies any
      real(wp), allocatable :: p(:, :)
      !> Whether a term of the side supplies a grid field
      logical :: has_field = .false.
   end type potential_sites_type

end module moist_model_moz_potential_sites
