#include "hydro_rhs.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "array.hpp"
#include "boundary_conditions.hpp"
#include "common.hpp"
#include "hydro.hpp"
#include "mesh.hpp"
#include "mood.hpp"
#include "muscl.hpp"
#include "ode.hpp"
#include "riemann_solver.hpp"
#include "schemes.hpp"
#include "solver.hpp"
#include "stencils.hpp"
#include "sweep.hpp"

namespace {
    Array get_bc_padded_u(
        const Array& u, 
        const BoundaryConditions& bc, 
        const UniformMeshParams& mesh,
        std::size_t p,
        const HydroParams& hydroparams,
        Real t
    ) {
        const std::size_t ndim = mesh.ndim();
        Array upad = get_padded_u(u, bc.nghost, ndim);
        apply_bc(u, upad, bc, mesh, p, hydroparams, t);
        return upad;
    }
}

namespace{
    void update_1d_polynomial_fluxes(const Array& upad, Array& f, int p, size_t nghost, Real gamma) {
        Array ul = get_empty_copy(upad);
        Array ur = get_empty_copy(upad);
        Stencil  left = conservative_interpolation::get(Position::left,  p);
        Stencil right = conservative_interpolation::get(Position::right, p);
        size_t reach = left.left_reach();

        // interpolate left and right faces
        for (size_t i = reach; i < upad.get_nx() - reach; i++) {
            Array interp1(upad.get_nvars(), 1), interp2(upad.get_nvars(), 1);
            stencil_sweep_1d(upad, interp1, left, i);
            stencil_sweep_1d(upad, interp2, right, i);
            for (size_t v = 0; v < upad.get_nvars(); v++) {
                ul(v, i) = interp1(v, 0);
                ur(v, i) = interp2(v, 0);
            }
        }

        //       0   1   2   3
        //       f   f   f   f
        // u   u | u   u   u   u
        // 0   1   2   3   4   5

        for (size_t i = 0; i < f.get_nx(); i++) {
            size_t iadj = i + nghost - 1;
            Conservatives interp1{
                ur(cons::rho, iadj),
                ur(cons::mx, iadj), ur(cons::my, iadj), ur(cons::mz, iadj),
                ur(cons::E, iadj)
            };
            iadj++;
            Conservatives interp2{
                ul(cons::rho, iadj),
                ul(cons::mx, iadj), ul(cons::my, iadj), ul(cons::mz, iadj),
                ul(cons::E, iadj)
            };
            Primitives wl = cons_to_prim(interp1, gamma);
            Primitives wr = cons_to_prim(interp2, gamma);
            Conservatives numflux = llf(wl, wr, gamma);

            f(cons::rho, i) = numflux.rho;
            f(cons::mx, i) = numflux.m1;
            f(cons::my, i) = numflux.m2;
            f(cons::mz, i) = numflux.m3;
            f(cons::E, i) = numflux.E;
        }
    }
}

void update_polynomial_fluxes(
    const Array& u, 
    Array& f, 
    Array& g, 
    Array& h, 
    const MOOD_Scheme& scheme,
    const BoundaryConditions& bc,
    const HydroParams& hydroparams,
    const UniformMeshParams& meshparams,
    Real t
) {
    Array upad = get_bc_padded_u(u, bc, meshparams, scheme.p, hydroparams, t);
    switch (meshparams.ndim()) {
        case 1:
            update_1d_polynomial_fluxes(upad, f, scheme.p, bc.nghost, hydroparams.gamma);
            break;
        case 2:
            throw std::invalid_argument("2D fluxes not yet implemented.");
            break;
        case 3:
            throw std::invalid_argument("3D fluxes not yet implemented.");
            break;
        default:
            throw std::invalid_argument("ndim must be 1, 2, or 3.");
    }
}

namespace {
    // Primitive time slopes from the limited changes across one cell.
    Primitives hancock_predictor_1d(const Array& w, const Array& wslope, size_t i, Real gamma, Real h) {
        const Real rho = w(prim::rho, i);
        const Real vx = w(prim::vx, i);
        const Real dvx = wslope(prim::vx, i);
        const Real dP = wslope(prim::P, i);
        return {
            -(vx * wslope(prim::rho, i) + rho * dvx) / h,
            -(vx * dvx + dP / rho) / h,
            -vx * wslope(prim::vy, i) / h,
            -vx * wslope(prim::vz, i) / h,
            -(vx * dP + gamma * w(prim::P, i) * dvx) / h
        };
    }

    void update_1d_MUSCL_fluxes(const Array& upad, Array& f, SlopeLimiter limiter, std::size_t nghost, Real gamma, Real h, Real dt) {
        Array wpad = get_empty_copy(upad);
        cons_to_prim_array(upad, wpad, gamma);
        Array wslope = get_empty_copy(wpad);
        Array     wl = get_empty_copy(wpad);
        Array     wr = get_empty_copy(wpad);
        constexpr std::size_t reach = 1;

        // Limited primitive slopes
        for (size_t i = reach; i < wpad.get_nx() - reach; i++) {
            for (size_t v = 0; v < wpad.get_nvars(); v++) {
                wslope(v, i) = compute_1d_MUSCL_slope(wpad(v, i - 1), wpad(v, i), wpad(v, i + 1), limiter);
            }
        }

        if (dt > 0) {
            const Real half_dt = dt / Real{2};
            for (size_t i = reach; i < wpad.get_nx() - reach; i++) {
                Primitives dwdt = hancock_predictor_1d(wpad, wslope, i, gamma, h);
                wpad(prim::rho, i) += half_dt * dwdt.rho;
                wpad(prim::vx,  i) += half_dt * dwdt.v1;
                wpad(prim::vy,  i) += half_dt * dwdt.v2;
                wpad(prim::vz,  i) += half_dt * dwdt.v3;
                wpad(prim::P,   i) += half_dt * dwdt.P;
            }
        }

        for (size_t i = reach; i < wpad.get_nx() - reach; i++) {
            for (size_t v = 0; v < wpad.get_nvars(); v++) {
                wl(v, i) = wpad(v, i) - (Real{0.5} * wslope(v, i));
                wr(v, i) = wpad(v, i) + (Real{0.5} * wslope(v, i));
            }
        }
        
        //       0   1   2   3
        //       f   f   f   f
        // u   u | u   u   u   u
        // 0   1   2   3   4   5

        for (size_t i = 0; i < f.get_nx(); i++) {
            size_t iadj = i + nghost - 1;
            Primitives interp1{
                wr(prim::rho, iadj),
                wr(prim::vx, iadj), wr(prim::vy, iadj), wr(prim::vz, iadj),
                wr(prim::P, iadj)
            };
            iadj++;
            Primitives interp2{
                wl(prim::rho, iadj),
                wl(prim::vx, iadj), wl(prim::vy, iadj), wl(prim::vz, iadj),
                wl(prim::P, iadj)
            };
            Conservatives numflux = llf(interp1, interp2, gamma);

            f(cons::rho, i) = numflux.rho;
            f(cons::mx, i) = numflux.m1;
            f(cons::my, i) = numflux.m2;
            f(cons::mz, i) = numflux.m3;
            f(cons::E, i) = numflux.E;
        }
    }
}

void update_MUSCL_fluxes(
    const Array& u, 
    Array& f, 
    Array& g, 
    Array& h, 
    const MOOD_Scheme& scheme,
    const BoundaryConditions& bc,
    const HydroParams& hydroparams,
    const UniformMeshParams& meshparams,
    Real t,
    Real dt
) {
    if (!scheme.is_MUSCL()) {throw std::invalid_argument("got non-MUSCL scheme in update_MUSCL_fluxes.");}
    Array upad = get_bc_padded_u(u, bc, meshparams, scheme.p, hydroparams, t);
    switch (meshparams.ndim()) {
        case 1:
            update_1d_MUSCL_fluxes(upad, f, scheme.MUSCL_limiter, bc.nghost, hydroparams.gamma, meshparams.hx(), dt);
            break;
        case 2:
            throw std::invalid_argument("2D fluxes not yet implemented.");
            break;
        case 3:
            throw std::invalid_argument("3D fluxes not yet implemented.");
            break;
        default:
            throw std::invalid_argument("ndim must be 1, 2, or 3.");
    }
}

void update_fluxes(
    const Array& u, 
    Array& f, 
    Array& g, 
    Array& h, 
    const MOOD_Scheme& scheme,
    const BoundaryConditions& bc,
    const HydroParams& hydroparams,
    const UniformMeshParams& meshparams,
    Real t,
    Real dt
) {
    if (scheme.p == 1 && (scheme.MUSCL_limiter != SlopeLimiter::none)) {
        update_MUSCL_fluxes(u, f, g, h, scheme, bc, hydroparams, meshparams, t, dt);
    } else {
        update_polynomial_fluxes(u, f, g, h, scheme, bc, hydroparams, meshparams, t);
    }
    return;
}

void update_fluxes_and_revise_if_mood(
    const Array& u,
    Array& f,
    Array& g,
    Array& h,
    const SolverParams& params,
    const BoundaryConditions& bc,
    Real t,
    Real dt
) {
    const Real hancock_dt = params.integrator == Integrator::hancock ? dt : 0;
    update_fluxes(u, f, g, h, params.scheme, bc, params.hydro, params.mesh, t, hancock_dt);
    if (params.scheme.nrev > 0) {mood_loop(u, f, g, h, params, bc, t, dt);}
}

namespace{
    void update_dudt_1d(Array& dudt, const Array& f, Real hx) {
        for (size_t v = 0; v < dudt.get_nvars(); v++) {
            for (size_t i = 0; i < dudt.get_nx(); i++) {
                dudt(v, i) = -(f(v, i+1) - f(v, i)) / hx;
            }
        }
        return;
    }

    void update_dudt_2d(Array& dudt, const Array& f, const Array& g, Real hx, Real hy) {
        for (size_t v = 0; v < dudt.get_nvars(); v++) {
            for (size_t i = 0; i < dudt.get_nx(); i++) {
                for (size_t j = 0; j < dudt.get_ny(); j++) {
                    dudt(v, i, j)  = -(f(v, i+1, j) - f(v, i, j)) / hx;
                    dudt(v, i, j) += -(g(v, i, j+1) - g(v, i, j)) / hy;
                }
            }
        }
        return;
    }

    void update_dudt_3d(Array& dudt, const Array& f, const Array& g, const Array& h, Real hx, Real hy, Real hz) {
        for (size_t v = 0; v < dudt.get_nvars(); v++) {
            for (size_t i = 0; i < dudt.get_nx(); i++) {
                for (size_t j = 0; j < dudt.get_ny(); j++) {
                    for (size_t k = 0; k < dudt.get_nz(); k++) {
                        dudt(v, i, j, k)  = -(f(v, i+1, j, k) - f(v, i, j, k)) / hx;
                        dudt(v, i, j, k) += -(g(v, i, j+1, k) - g(v, i, j, k)) / hy;
                        dudt(v, i, j, k) += -(h(v, i, j, k+1) - h(v, i, j, k)) / hz;
                    }
                }
            }
        }
        return;
    }
}

void update_dudt(Array& dudt, const Array& f, const Array& g, const Array& h, const UniformMeshParams& meshparams) {
    const std::size_t ndim = meshparams.ndim();
    switch (ndim) {
        case 1:
            update_dudt_1d(dudt, f, meshparams.hx());
            return;
        case 2:
            update_dudt_2d(dudt, f, g, meshparams.hx(), meshparams.hy());
            return;
        case 3:
            update_dudt_3d(dudt, f, g, h, meshparams.hx(), meshparams.hy(), meshparams.hz());
            return;
        default:
            throw std::invalid_argument("ndim must be 1, 2, or 3.");
    }
}

namespace {
    Real compute_1d_dt(const Array& u, Real cfl, Real gamma, Real hx) {
        Real max_speed_over_length = 0.0;
        for (size_t i = 0; i < u.get_nx(); i++) {
            Conservatives cons{
                u(cons::rho, i),
                u(cons::mx, i), u(cons::my, i), u(cons::mz, i),
                u(cons::E, i)
            };
            Primitives prim = cons_to_prim(cons, gamma);
            Real s = prim_to_cs(prim, gamma);
            s += std::abs(prim.v1);
            max_speed_over_length = std::max(s / hx, max_speed_over_length);
        }
        if (max_speed_over_length == 0.0) {throw std::runtime_error("cannot compute hydro dt with 0 velocity.");}
        Real dt = cfl / max_speed_over_length;
        return dt;
    }

    Real compute_2d_dt(const Array& u, Real cfl, Real gamma, Real hx, Real hy) {
        Real max_speed_over_length_sum = 0.0;
        for (size_t i = 0; i < u.get_nx(); i++) {
            for (size_t j = 0; j < u.get_ny(); j++) {
                Conservatives cons{
                    u(cons::rho, i, j),
                    u(cons::mx, i, j), u(cons::my, i, j), u(cons::mz, i, j),
                    u(cons::E, i, j)
                };
                Primitives prim = cons_to_prim(cons, gamma);
                Real cs = prim_to_cs(prim, gamma);
                Real speed_over_length_sum = (std::abs(prim.v1) + cs) / hx;
                speed_over_length_sum       += (std::abs(prim.v2) + cs) / hy;
                if (speed_over_length_sum > max_speed_over_length_sum) {
                    max_speed_over_length_sum = speed_over_length_sum;
                }
            }
        }
        if (max_speed_over_length_sum == 0.0) {throw std::runtime_error("cannot compute hydro dt with 0 velocity.");}
        Real dt = cfl / max_speed_over_length_sum;
        return dt;
    }

    Real compute_3d_dt(const Array& u, Real cfl, Real gamma, Real hx, Real hy, Real hz) {
        Real max_speed_over_length_sum = 0.0;
        for (size_t i = 0; i < u.get_nx(); i++) {
            for (size_t j = 0; j < u.get_ny(); j++) {
                for (size_t k = 0; k < u.get_nz(); k++) {
                    Real rho = u(cons::rho, i, j, k);
                    Real  mx = u(cons::mx, i, j, k);
                    Real  my = u(cons::my, i, j, k);
                    Real  mz = u(cons::mz, i, j, k);
                    Real   E = u(cons::E, i, j, k);
                    Conservatives cons{rho, mx, my, mz, E};
                    Primitives prim = cons_to_prim(cons, gamma);
                    Real cs = prim_to_cs(prim, gamma);
                    Real speed_over_length_sum =   (std::abs(prim.v1) + cs) / hx;
                    speed_over_length_sum       += (std::abs(prim.v2) + cs) / hy;
                    speed_over_length_sum       += (std::abs(prim.v3) + cs) / hz;
                    if (speed_over_length_sum > max_speed_over_length_sum) {
                        max_speed_over_length_sum = speed_over_length_sum;
                    }
                }
            }
        }
        if (max_speed_over_length_sum == 0.0) {throw std::runtime_error("cannot compute hydro dt with 0 velocity.");}
        Real dt = cfl / max_speed_over_length_sum;
        return dt;
    }
}

Real compute_dt(const Array& u, Real cfl, Real gamma, const UniformMeshParams& meshparams) {
    const std::size_t ndim = meshparams.ndim();
    switch (ndim) {
        case 1:
            return compute_1d_dt(u, cfl, gamma, meshparams.hx());
        case 2:
            return compute_2d_dt(u, cfl, gamma, meshparams.hx(), meshparams.hy());
        case 3:
            return compute_3d_dt(u, cfl, gamma, meshparams.hx(), meshparams.hy(), meshparams.hz());
        default:
            throw std::invalid_argument("got invalid ndim.");
    }
}
