# TODO

- [ ] **Highest priority: run the a posteriori finite-volume solver on a GPU**, including reconstruction, fluxes, Runge–Kutta stages, troubled-cell detection, and MOOD flux revisions. Defer the CUDA or Kokkos decision.
- [ ] Implement magnetohydrodynamics (MHD) in the a posteriori finite-volume solver, including magnetic-field evolution and control of the divergence constraint during MOOD fallback.
- [ ] Add passive scalars. Evolve the conservative cell averages of `ρX` and use the same face fallback level for scalar and hydro fluxes.
- [x] Compute the required ghost depth from the scheme configuration, including reconstruction and fallbacks. Consider tracking the remaining valid layers through stencil operations so each routine can check its input depth.
- [ ] Validate with classic problems using conservative snapshots. Run the 1D periodic sine wave for one period, add the Sod shock tube with outflow boundaries, and use double Mach reflection to exercise a moving prescribed shock and a partially reflecting wall in 2D.
