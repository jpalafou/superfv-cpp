#pragma once

#include "hydro.hpp"

struct RiemannResult {
    Conservatives flux;
    Real aL, aR;

    Real passive_flux(Real XL, Real XR) const;
};

RiemannResult riemann_solver(const Primitives& wl, const Primitives& wr, const HydroParams& hydroparams);
