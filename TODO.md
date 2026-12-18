# TODO

- [ ] **Highest priority: run the a posteriori finite-volume solver on a GPU**, including reconstruction, fluxes, Runge–Kutta stages, troubled-cell detection, and MOOD flux revisions. Defer the CUDA or Kokkos decision.
- [ ] Implement magnetohydrodynamics (MHD) in the a posteriori finite-volume solver, including magnetic-field evolution and control of the divergence constraint during MOOD fallback.
- [ ] Add passive scalars. Evolve the conservative cell averages of `ρX` and use the same face fallback level for scalar and hydro fluxes.
- [ ] Compute the required ghost depth from the scheme configuration, including reconstruction and fallbacks. Consider tracking the remaining valid layers through stencil operations so each routine can check its input depth.
- [ ] Design an easy way for users to supply problem-specific ICs and BCs. Leave the API open. Keep generic periodic and outflow boundaries selectable in the solver config. Account for conservative cell averaging of prescribed profiles, RK stage time, and mixed boundaries on a single side.
- [ ] Complete the 2D and 3D polynomial and MUSCL fluxes and the corresponding cell-average initialization. Finish 3D boundary fills and smooth-extrema detection. For 3D numerical admissibility detection with corners disabled, use only face neighbors.
- [ ] Validate with classic problems using conservative snapshots. Run the 1D periodic sine wave for one period, add the Sod shock tube with outflow boundaries, and use double Mach reflection to exercise a moving prescribed shock and a partially reflecting wall in 2D.
- [ ] when BoundaryConditions are passed simply to check if a direction is periodic, would BC_Params suffice?
- [x] clean up import dependencies
- [ ] fix trivial style blemishes or inconsistencies, prioritizing shorter, more elegant code
