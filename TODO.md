# TODO

- [ ] **Highest priority: run the a posteriori finite-volume solver on a GPU**, including reconstruction, fluxes, Runge–Kutta stages, troubled-cell detection, and MOOD flux revisions. Defer the CUDA or Kokkos decision.
- [ ] Implement magnetohydrodynamics (MHD) in the a posteriori finite-volume solver, including magnetic-field evolution and control of the divergence constraint during MOOD fallback.
