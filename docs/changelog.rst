Release Notes
=============

2.0.0-alpha
-----------

Breaking changes
   - mctc-lib 0.7.0 or newer is required; the bundled subproject is updated to 0.7.0.
   - DROP cavity

     - Refactored surface projection into batched seeding, refinement and per-anchor finalization. ``projection.level`` (``proj_level``) now takes ``1`` to ``4`` (default ``2``); the SLSQP, deflation and onion solvers (former levels 2 and 5-9) are removed.

       - Branch searches are seeded from a lattice of retracted level-set samples built once per geometry, replacing the per-anchor octree; spacing, refinement and seed filters follow from the level, and the ``projection.octree.*`` keys are removed.
       - Anchors and seeds are solved by a batched KKT Newton solver with constrained-optimality verification and saddle escape (new keys ``projection.batch_size`` and ``projection.newton.{max_step,merit_margin}``). That means: SLSQP is removed and the projection is now batched.
       - Branches below ``wleb_cut`` are removed and the weights re-formed over the remaining ones; anchors with no accepted projection are dropped with a warning.
       - The default ``projection.maxiter`` (``proj_maxiter``) is lowered from ``150`` to ``50``; a failed local solve is retried from the seed lattice.

     - Reworked switching and branch weights:

       - Branch weights follow front-to-back compositing of the branches under a bounded smearing of their projection distances instead of a softmax; they sum to :math:`1 - \prod_k (1 - g_k)` without normalization: a branch ``branching.dpdist_max`` (default ``0.35`` bohr) or more behind a fully open branch has zero weight. ``branching.softmax_scale`` and ``branching.weight_floor`` are replaced by ``branching.dpdist_max``, and ``branch_weight_s`` (C, Python) by ``branch_dpdist_max``.
       - Each branch carries a gate ``w_f0 = f_crit * f_foc * f_hor * f_reach`` that scales its own weight and the weight it inherits from more distant branches, so branches appear and disappear continuously.
       - Reach gate (``branching.reach_on`` / ``reach_off``, defaults ``3.78`` / ``5.67`` bohr) and horizon switch on the signed :math:`\mathbf{n}_\mathrm{surf}\cdot\mathbf{n}_\mathrm{sph}` (``switching.w_0hor_off`` / ``w_0hor_on``, defaults ``0`` / ``0.15``). This makes the projection semi-local.
       - The focal switch acts on the focal margin divided by ``objective.alpha``; its default edges change from ``0.1`` / ``0.3`` to ``0.2`` / ``0.6`` (unchanged results at the default ``alpha = 0.5``).
       - The off-edge of the critical-gradient switch (``switching.w_0ls_off``) defaults to ``0.1`` instead of ``0.25``.
       - The gate and branch share (``wbranch``) multiply the switching value ``f`` instead of ``wleb``, which stays purely geometric; ``f``, ``xi`` and the PCM matrices of switched and/or branched points will differ slightly compared to previous versions.
       - Switch bounds are renamed from ``*_from`` / ``*_to`` to ``*_off`` / ``*_on``.
       - The Lebedev weight prune (``switching.wleb_prune_level``) now correctly acts on the anchor weight, :math:`f_\mathrm{anchor} \to f_\mathrm{anchor}P(f_\mathrm{anchor})`, and on the gate, :math:`g \to gP(g)`. Pruned anchors are dropped before the projection. Results without pruning (the default) are unchanged.

     - CFC level sets carry a constant multiplier ``scale`` (default ``0.25``) so :math:`\lVert\nabla S\rVert` is near one on the surface (how DROP was constructed for SvdW); the surface is unchanged, but switching and numerics are improved.
     - The cavity field ``rho``, i.e. the projection distance, is renamed to ``pdist``.
     - The optional ``do_rho`` / ``do_r_iI`` derivatives, the ``rho1_rA`` / ``r_iI1_rA`` arguments of ``moist_get_cavity_gradient`` and the field ``r_iI0`` are removed; these can just be formed (if needed) from ``xyz1_rA``.
     - ``screening.cell_grid_fraction`` is removed; cell sizes follow from the atom screening reach.

   - API and output

     - Parameter files with unknown entries are refused.
     - ``converged`` is removed from ``moist_get_cavity_results``, ``CavitySnapshot`` and ``Cavity``.
     - ``moist_new_context`` and Python ``Context`` take a ``warnings_to_stderr`` flag (default ``false``); warnings go to the context's output stream by default.
     - ``moist_banner`` / ``get_banner`` styles are now ``full``, ``tagline``, ``logo``, ``build`` and ``compact``.
     - Fortran ``moist_cavity_surface_adjoint`` is renamed to ``moist_cavity_adjoint``.
     - The ineffective ``-p`` / ``--parameters`` option of ``moist model`` is removed.


New features
   - Cavity symmetry and grid orientation: the Lebedev-based cavities (iSwiG, DROP, NumSA) now accept an optional symmetry model that orients the atomic Lebedev grids by the molecular frame instead of the input axes, with analytic gradients. Optional: without a symmetry model results are unchanged (default).

     - Molecular orientation: every grid follows a molecular frame built from the second (and, where needed, higher) moments of the atom positions, so areas, energies and gradients are invariant under rotation, translation and atom renumbering. Symmetric, spherical and linear tops are handled.
     - Point group: the grids of symmetry-equivalent atoms are mapped onto each other, so the surface carries the point group exactly. The group is detected with libmsym (``group = "auto"``, falling back to the largest subgroup within ``tolerance``) or given as a Schoenflies symbol; the group used is the largest subgroup whose site groups fit the cube symmetry of a Lebedev grid.
     - Diagnostics: geometries near a frame switch (``gap_threshold``, ``harmonic_threshold``, ``linear_threshold``) and frames tied by positions that are more symmetric than the molecule give a warning, a report line and the fields ``symmetry_near_gap``, ``symmetry_near_linear``, ``symmetry_near_harmonic`` and ``symmetry_tied_frames``.
     - Settings: a top-level ``[symmetry]`` table (``orientation``, ``group``, ``tolerance`` and the thresholds), Fortran ``moist_cavity_grid_model_symmetry_parameters_type``, and on the command line ``--sym``, ``--orientation`` and ``--sym-tolerance``.

   - DROP cavity

     - Addition of a smoothed solvent-excluded surface level set (``SSES``) for DROP, marching cubes and marching tetrahedra. This is the actual SES but slightly smoothed so there are no singularities or discontinuities on the surface.
     - ``scale`` setting for SvdW and CFC (parameter file, Fortran, C and Python).
     - Optional LSF-partitioned per-atom surface areas (``do_atomarea``); the normal grid-point-owner-based partitioning is incorrect for DROP-based cavities. 
     - Exported row-layout fields ``offset`` and ``anchor_of_row``.

   - Continuum models and PCM

     - ``point_potential`` option on PCM parameters to couple Gaussian surfaces through bare Coulomb integrals.
     - Per-point component result fields after ``get_energy`` (PCM ``potential_adjoint`` and ``surface_charge``; GOSTSHYP ``omega``, ``gt``, ``ftilde``, ``amplitude`` and ``point_energy``).


Improvements
   - DROP cavity

     - The level-set Hessian weight ``w_lsf2`` and the isodensity ``w_hess_rho`` are symmetric: hosts contract only the six unique entries, and the reverse pass evaluates 10 instead of 13 level-set directions per point.
     - Certified level-set box exclusion prunes empty regions early in the seeder.
     - Refined printout of the DROP projection phases and parameter blocks.

   - Refined printout of PCM parameters.
   - Sorting is consolidated in ``moist_math_sorter`` (ports of Fortran stdlib sorts), replacing the ad-hoc sorts in some files.


Performance
   - DROP cavity: much better OpenMP scaling of projection (ideal up to 32 threads for large molecules), gradient and response; batched, symmetry-packed derivative contractions; 1.3-1.8x faster neighbour-list build.
   - PCM kernels are 1.5-3.5x faster using the branch-free, vectorizable error-function approximations of D. N. Laikov, *J. Chem. Phys.* 165, 184109 (2026), `doi:10.1063/5.0351157 <https://doi.org/10.1063/5.0351157>`_.


Fixes
   - Nonlocal electrostatics (NLE) now correctly uses the solute potential in the Laplace RHS terms, so the local limit ``eps_solvent = eps_inf`` matches IEF-PCM.
   - Properly released ``ducc0`` worker threads across FFT calls.
   - Fixed concurrent formatting in ``prettyprinter``.
   - Corrected literature provenance notes in the built-in atomic radii tables.
   - The forward DROP gradient no longer drops atoms the level set does not reach at a projected point (affected isodensity level sets).
   - The anchor-only DROP gradient (``compute_anchor_gradient``) holds the level set fixed as stated.
   - A vanishing level-set gradient no longer gives a 0/0 normal, and the curvature diagnostic no longer aborts on zero principal curvatures.
   - The isodensity callback now fails upon NaN or infinite values.
   - NaN and infinite DROP ``tolerance``, ``density.rho_grid_h`` and ``objective.alpha`` are refused, and the C constructor reports the actual refusal instead of ``Invalid DROP options``.
   - The ``--wleb-switch`` help lists switching levels ``5`` and ``6``.


Deprecations


Documentation
   - New section on symmetry and grid orientation of the Lebedev-based cavities.
   - DROP: level-set figures, the SvdW/CFC fade, the SSES page, and the projection levels, ``projection.*`` settings and branch weights.
   - Documented ``point_potential`` PCM coupling, ``warnings_to_stderr``, per-component result fields and the isodensity callback abort paths.

1.2.1-alpha
-----------

Breaking changes
   - Solvent molecular data: IDs 181 to 187 (argon, bromine, hydrogen chloride, helium, neon,
     krypton, xenon), which have no descriptors, moved to 182 to 188 to make room for ammonia.
   - NLE component: arguments ``eps_solvent``, ``eps_inf`` and ``eps_solute`` renamed to
     ``epsilon``, ``epsilon_inf`` and ``epsilon_solute`` (Fortran, C, Python).

New features
   - Ammonia solvent (ID 181).
   - Solvent aliases ``propanonitrile`` and ``propanenitrile`` (propionitrile) and ``butanonitrile``
     (butyronitrile).

Fixes
   - Python: version lookup no longer fails (API reference build).
   - Phenol (ID 180): ``solvent`` charges and multipoles recomputed with its own permittivity
     (12.4).

Documentation
   - Restructured cavities, models and components with support tables and recommendations.
   - New Continuum Models, Pressure Models and Solvents sections.
   - Expanded PCM overview (model choice, physical inputs, numerical options) and GOSTSHYP derivation.
   - Updated contributing guidelines.
