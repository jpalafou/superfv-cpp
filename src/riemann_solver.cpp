#include "riemann_solver.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "common.hpp"
#include "hydro.hpp"

Real RiemannResult::passive_flux(Real XL, Real XR) const {
    return aL * XL + aR * XR;
}

namespace {
    RiemannResult llf(const Primitives& wl, const Primitives& wr, Real gamma) {
        Real         csl =   prim_to_cs(wl, gamma);
        Real         csr =   prim_to_cs(wr, gamma);
        Conservatives ul = prim_to_cons(wl, gamma);
        Conservatives ur = prim_to_cons(wr, gamma);
        Conservatives fl = prim_to_flux(wl, gamma);
        Conservatives fr = prim_to_flux(wr, gamma);
        Real sl = csl + std::abs(wl.v1);
        Real sr = csr + std::abs(wr.v1);
        Real smax = std::max(sl, sr);

        Real frho = 0.5 * (fl.rho + fr.rho - (smax * (ur.rho - ul.rho)));
        Real  fm1 = 0.5 * (fl.m1  + fr.m1  - (smax * (ur.m1  - ul.m1)));
        Real  fm2 = 0.5 * (fl.m2  + fr.m2  - (smax * (ur.m2  - ul.m2)));
        Real  fm3 = 0.5 * (fl.m3  + fr.m3  - (smax * (ur.m3  - ul.m3)));
        Real   fE = 0.5 * (fl.E   + fr.E   - (smax * (ur.E   - ul.E)));
        Conservatives fluxes{frho, fm1, fm2, fm3, fE};
        const Real aL = 0.5 * wl.rho * (wl.v1 + smax);
        const Real aR = 0.5 * wr.rho * (wr.v1 - smax);
        return {fluxes, aL, aR};
    }

    RiemannResult hllc(const Primitives& wl, const Primitives& wr, Real gamma) {
        const Real cmax = std::max(prim_to_cs(wl, gamma), prim_to_cs(wr, gamma));
        const Real sl = std::min(wl.v1, wr.v1) - cmax;
        const Real sr = std::max(wl.v1, wr.v1) + cmax;

        if (sl > 0) {return {prim_to_flux(wl, gamma), wl.rho * wl.v1, 0};}
        if (sr <= 0) {return {prim_to_flux(wr, gamma), 0, wr.rho * wr.v1};}

        const Real rcl = wl.rho * (wl.v1 - sl);
        const Real rcr = wr.rho * (sr - wr.v1);
        const Real denom = rcl + rcr;
        // Pressureless expansion leaves vacuum at the interface.
        if (denom == 0) {return {};}

        const Real vstar = (rcr * wr.v1 + rcl * wl.v1 + (wl.P - wr.P)) / denom;
        const Real Pstar = (rcr * wl.P + rcl * wr.P + rcl * rcr * (wl.v1 - wr.v1)) / denom;

        const Primitives& upwind = vstar > 0 ? wl : wr;
        const Real s = vstar > 0 ? sl : sr;
        // Here sl <= 0 < sr, so the selected wave speed cannot equal vstar.
        const Real star_denom = s - vstar;
        const Real E = prim_to_cons(upwind, gamma).E;
        const Real rhostar = upwind.rho * (s - upwind.v1) / star_denom;
        const Real Estar = ((s - upwind.v1) * E - upwind.P * upwind.v1 + Pstar * vstar) / star_denom;

        const Real mass = rhostar * vstar;
        const Conservatives flux{mass, mass * vstar + Pstar, mass * upwind.v2, mass * upwind.v3, vstar * (Estar + Pstar)};
        return {flux, vstar > 0 ? mass : 0, vstar > 0 ? 0 : mass};
    }
}

RiemannResult riemann_solver(const Primitives& wl, const Primitives& wr, const HydroParams& hydroparams) {
    switch (hydroparams.riemann_solver) {
        case RiemannSolver::LLF:  return llf(wl, wr, hydroparams.gamma);
        case RiemannSolver::HLLC: return hllc(wl, wr, hydroparams.gamma);
    }
    throw std::invalid_argument("unknown Riemann solver");
}
