#include "hydro_rhs.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>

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

namespace {
    Conservatives normal_riemann_solver(Primitives lower, Primitives upper, const HydroParams& hydroparams, Direction normal) {
        if (normal == Direction::x) {return riemann_solver(lower, upper, hydroparams);}

        // SuperFV orders the components as (y, x, z) or (z, x, y).
        if (normal == Direction::z) {
            std::swap(lower.v2, lower.v3);
            std::swap(upper.v2, upper.v3);
        }
        std::swap(lower.v1, lower.v2);
        std::swap(upper.v1, upper.v2);
        Conservatives flux = riemann_solver(lower, upper, hydroparams);
        std::swap(flux.m1, flux.m2);
        if (normal == Direction::z) {std::swap(flux.m2, flux.m3);}
        return flux;
    }

    void update_1d_polynomial_fluxes(const Array& upad, Array& f, int p, std::size_t nghost, const HydroParams& hydroparams) {
        Array ul = get_empty_copy(upad);
        Array ur = get_empty_copy(upad);
        Stencil  left = conservative_interpolation::get(Position::left,  p);
        Stencil right = conservative_interpolation::get(Position::right, p);
        std::size_t reach = left.left_reach();

        // interpolate left and right faces
        for (std::size_t i = reach; i < upad.get_nx() - reach; i++) {
            Array interp1(upad.get_nvars(), 1), interp2(upad.get_nvars(), 1);
            stencil_sweep_1d(upad, interp1, left, i);
            stencil_sweep_1d(upad, interp2, right, i);
            for (std::size_t v = 0; v < upad.get_nvars(); v++) {
                ul(v, i) = interp1(v, 0);
                ur(v, i) = interp2(v, 0);
            }
        }

        //       0   1   2   3
        //       f   f   f   f
        // u   u | u   u   u   u
        // 0   1   2   3   4   5

        for (std::size_t i = 0; i < f.get_nx(); i++) {
            const std::size_t iadj = i + nghost - 1;
            const Primitives wl = cons_to_prim(conservatives_at(ur, iadj), hydroparams.gamma);
            const Primitives wr = cons_to_prim(conservatives_at(ul, iadj + 1), hydroparams.gamma);
            set_conservatives(f, riemann_solver(wl, wr, hydroparams), i);
        }
    }

    void update_2d_polynomial_face_fluxes(
        const Array& upad,
        Array& flux,
        Direction normal,
        std::size_t p,
        std::size_t nghost,
        const HydroParams& hydroparams
    ) {
        const Stencil& left = conservative_interpolation::get(Position::left, p);
        const Stencil& right = conservative_interpolation::get(Position::right, p);
        const Stencil& center = conservative_interpolation::get(Position::center, p);
        const Stencil& integral = transverse_integration::get(p);
        if (nghost < std::max(left.left_reach() + 1, center.left_reach() + integral.left_reach())) {
            throw std::invalid_argument("insufficient ghost depth for 2D polynomial fluxes");
        }
        const bool xnormal = normal == Direction::x;
        const std::size_t normal_axis = xnormal ? 1 : 2;
        const std::size_t  trans_axis = xnormal ? 2 : 1;

        Array        wl = get_empty_copy(upad);
        Array        wr = get_empty_copy(upad);
        Array umidplane = get_empty_copy(upad);
        Array    fnodal = get_empty_copy(upad);

        // interpolate midplane
        const std::size_t  xc_reach = xnormal ? 0 : center.left_reach();
        const std::size_t  yc_reach = xnormal ? center.left_reach() : 0;
        for (std::size_t i = xc_reach; i < upad.get_nx() - xc_reach; i++) {
            for (std::size_t j = yc_reach; j < upad.get_ny() - yc_reach; j++) {
                Array interp(upad.get_nvars(), 1, 1);
                stencil_sweep_2d(upad, interp, center, trans_axis, i, j);
                for (std::size_t v = 0; v < upad.get_nvars(); v++) {
                    umidplane(v, i, j) = interp(v, 0, 0);
                }
            }
        }

        // interpolate left and right face nodes, converting to primitives
        const std::size_t xlr_reach = xnormal ? left.left_reach() : xc_reach;
        const std::size_t ylr_reach = xnormal ? yc_reach : left.left_reach();
        for (std::size_t i = xlr_reach; i < umidplane.get_nx()  - xlr_reach; i++) {
            for (std::size_t j = ylr_reach; j < umidplane.get_ny() - ylr_reach; j++) {
                Array u0(umidplane.get_nvars(), 1, 1), u1(umidplane.get_nvars(), 1, 1);
                stencil_sweep_2d(umidplane, u0, left, normal_axis, i, j);
                stencil_sweep_2d(umidplane, u1, right, normal_axis, i, j);

                set_primitives(wl, cons_to_prim(conservatives_at(u0, 0), hydroparams.gamma), i, j);
                set_primitives(wr, cons_to_prim(conservatives_at(u1, 0), hydroparams.gamma), i, j);
            }
        }

        // compute nodal fluxes
        const std::size_t istopf = xnormal ? flux.get_nx() : wl.get_nx() - xc_reach;
        const std::size_t jstopf = xnormal ? wl.get_ny() - yc_reach : flux.get_ny();
        for (std::size_t i = xc_reach; i < istopf; i++) {
            for (std::size_t j = yc_reach; j < jstopf; j++) {
                const std::size_t i1 = xnormal ? i + nghost : i;
                const std::size_t j1 = xnormal ? j : j + nghost;
                const std::size_t i0 = xnormal ? i1 - 1 : i1;
                const std::size_t j0 = xnormal ? j1 : j1 - 1;
                Primitives lower = primitives_at(wr, i0, j0);
                Primitives upper = primitives_at(wl, i1, j1);
                const Conservatives flux_node = normal_riemann_solver(lower, upper, hydroparams, normal);
                set_conservatives(fnodal, flux_node, i, j);
            }
        }

        // integrate nodal fluxes
        stencil_sweep_2d(fnodal, flux, integral, trans_axis, xnormal ? 0 : nghost, xnormal ? nghost : 0);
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
            update_1d_polynomial_fluxes(upad, f, scheme.p, bc.nghost, hydroparams);
            break;
        case 2:
            update_2d_polynomial_face_fluxes(upad, f, Direction::x, scheme.p, bc.nghost, hydroparams);
            update_2d_polynomial_face_fluxes(upad, g, Direction::y, scheme.p, bc.nghost, hydroparams);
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
    Primitives hancock_predictor_1d(const Primitives& w, const Primitives& dw, Real gamma, Real h) {
        return {
            -(w.v1 * dw.rho + w.rho * dw.v1) / h,
            -(w.v1 * dw.v1 + dw.P / w.rho) / h,
            -w.v1 * dw.v2 / h,
            -w.v1 * dw.v3 / h,
            -(w.v1 * dw.P + gamma * w.P * dw.v1) / h
        };
    }

    void update_1d_MUSCL_fluxes(const Array& upad, Array& f, SlopeLimiter limiter, std::size_t nghost,
                                const HydroParams& hydroparams, Real h, Real dt) {
        Array wpad = get_empty_copy(upad);
        cons_to_prim_array(upad, wpad, hydroparams.gamma);
        Array wslope = get_empty_copy(wpad);
        Array     wl = get_empty_copy(wpad);
        Array     wr = get_empty_copy(wpad);
        constexpr std::size_t reach = 1;

        // Limited primitive slopes
        for (std::size_t i = reach; i < wpad.get_nx() - reach; i++) {
            for (std::size_t v = 0; v < wpad.get_nvars(); v++) {
                wslope(v, i) = compute_1d_MUSCL_slope(wpad(v, i - 1), wpad(v, i), wpad(v, i + 1), limiter);
            }
        }

        if (dt > 0) {
            const Real half_dt = dt / Real{2};
            for (std::size_t i = reach; i < wpad.get_nx() - reach; i++) {
                const Primitives dwdt = hancock_predictor_1d(
                    primitives_at(wpad, i), primitives_at(wslope, i), hydroparams.gamma, h
                );
                wpad(prim::rho, i) += half_dt * dwdt.rho;
                wpad(prim::vx,  i) += half_dt * dwdt.v1;
                wpad(prim::vy,  i) += half_dt * dwdt.v2;
                wpad(prim::vz,  i) += half_dt * dwdt.v3;
                wpad(prim::P,   i) += half_dt * dwdt.P;
            }
        }

        for (std::size_t i = reach; i < wpad.get_nx() - reach; i++) {
            for (std::size_t v = 0; v < wpad.get_nvars(); v++) {
                wl(v, i) = wpad(v, i) - (Real{0.5} * wslope(v, i));
                wr(v, i) = wpad(v, i) + (Real{0.5} * wslope(v, i));
            }
        }
        
        //       0   1   2   3
        //       f   f   f   f
        // u   u | u   u   u   u
        // 0   1   2   3   4   5

        for (std::size_t i = 0; i < f.get_nx(); i++) {
            const std::size_t iadj = i + nghost - 1;
            const Primitives lower = primitives_at(wr, iadj);
            const Primitives upper = primitives_at(wl, iadj + 1);
            set_conservatives(f, riemann_solver(lower, upper, hydroparams), i);
        }
    }

    Primitives hancock_predictor_2d(const Primitives& w, const Primitives& sx, const Primitives& sy,
                                   Real gamma, Real hx, Real hy) {
        const Real div = sx.v1 / hx + sy.v2 / hy;
        const auto advection = [&](Real dx, Real dy) {
            return w.v1 * dx / hx + w.v2 * dy / hy;
        };
        return {
            -advection(sx.rho, sy.rho) - w.rho * div,
            -advection(sx.v1, sy.v1) - sx.P / (w.rho * hx),
            -advection(sx.v2, sy.v2) - sy.P / (w.rho * hy),
            -advection(sx.v3, sy.v3),
            -advection(sx.P, sy.P) - gamma * w.P * div
        };
    }

    void update_2d_MUSCL_fluxes(const Array& upad, Array& f, Array& g, SlopeLimiter limiter,
                                std::size_t nghost, const HydroParams& hydroparams, Real hx, Real hy, Real dt) {
        if (nghost < 2) {throw std::invalid_argument("2D MUSCL fluxes need two ghost layers");}
        Array w = get_empty_copy(upad);
        cons_to_prim_array(upad, w, hydroparams.gamma);
        Array sx = get_empty_copy(w), sy = get_empty_copy(w);
        // Both cells sharing a boundary face need slopes, including the exterior cell.
        for (std::size_t i = nghost - 1; i <= upad.get_nx() - nghost; ++i) {
            for (std::size_t j = nghost - 1; j <= upad.get_ny() - nghost; ++j) {
                for (std::size_t v = 0; v < w.get_nvars(); ++v) {
                    sx(v, i, j) = compute_1d_MUSCL_slope(w(v, i - 1, j), w(v, i, j), w(v, i + 1, j), limiter);
                    sy(v, i, j) = compute_1d_MUSCL_slope(w(v, i, j - 1), w(v, i, j), w(v, i, j + 1), limiter);
                }
            }
        }
        if (dt > 0) {
            const Real half_dt = dt / Real{2};
            for (std::size_t i = nghost - 1; i <= upad.get_nx() - nghost; ++i) {
                for (std::size_t j = nghost - 1; j <= upad.get_ny() - nghost; ++j) {
                    const Primitives dwdt = hancock_predictor_2d(
                        primitives_at(w, i, j), primitives_at(sx, i, j), primitives_at(sy, i, j), hydroparams.gamma, hx, hy
                    );
                    w(prim::rho, i, j) += half_dt * dwdt.rho;
                    w(prim::vx,  i, j) += half_dt * dwdt.v1;
                    w(prim::vy,  i, j) += half_dt * dwdt.v2;
                    w(prim::vz,  i, j) += half_dt * dwdt.v3;
                    w(prim::P,   i, j) += half_dt * dwdt.P;
                }
            }
        }

        const auto face_state = [&w](const Array& slope, std::size_t i, std::size_t j, Real offset) {
            const auto value = [&](std::size_t v) {return w(v, i, j) + offset * slope(v, i, j);};
            return Primitives{value(prim::rho), value(prim::vx), value(prim::vy), value(prim::vz), value(prim::P)};
        };
        for (std::size_t i = 0; i < f.get_nx(); ++i) {
            for (std::size_t j = 0; j < f.get_ny(); ++j) {
                const std::size_t ii = i + nghost, jj = j + nghost;
                Primitives lower = face_state(sx, ii - 1, jj, 0.5);
                Primitives upper = face_state(sx, ii, jj, -0.5);
                set_conservatives(f, normal_riemann_solver(lower, upper, hydroparams, Direction::x), i, j);
            }
        }
        for (std::size_t i = 0; i < g.get_nx(); ++i) {
            for (std::size_t j = 0; j < g.get_ny(); ++j) {
                const std::size_t ii = i + nghost, jj = j + nghost;
                Primitives lower = face_state(sy, ii, jj - 1, 0.5);
                Primitives upper = face_state(sy, ii, jj, -0.5);
                set_conservatives(g, normal_riemann_solver(lower, upper, hydroparams, Direction::y), i, j);
            }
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
            update_1d_MUSCL_fluxes(upad, f, scheme.MUSCL_limiter, bc.nghost, hydroparams, meshparams.hx(), dt);
            break;
        case 2:
            update_2d_MUSCL_fluxes(upad, f, g, scheme.MUSCL_limiter, bc.nghost, hydroparams,
                                  meshparams.hx(), meshparams.hy(), dt);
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
        for (std::size_t v = 0; v < dudt.get_nvars(); v++) {
            for (std::size_t i = 0; i < dudt.get_nx(); i++) {
                dudt(v, i) = -(f(v, i+1) - f(v, i)) / hx;
            }
        }
        return;
    }

    void update_dudt_2d(Array& dudt, const Array& f, const Array& g, Real hx, Real hy) {
        for (std::size_t v = 0; v < dudt.get_nvars(); v++) {
            for (std::size_t i = 0; i < dudt.get_nx(); i++) {
                for (std::size_t j = 0; j < dudt.get_ny(); j++) {
                    dudt(v, i, j)  = -(f(v, i+1, j) - f(v, i, j)) / hx;
                    dudt(v, i, j) += -(g(v, i, j+1) - g(v, i, j)) / hy;
                }
            }
        }
        return;
    }

    void update_dudt_3d(Array& dudt, const Array& f, const Array& g, const Array& h, Real hx, Real hy, Real hz) {
        for (std::size_t v = 0; v < dudt.get_nvars(); v++) {
            for (std::size_t i = 0; i < dudt.get_nx(); i++) {
                for (std::size_t j = 0; j < dudt.get_ny(); j++) {
                    for (std::size_t k = 0; k < dudt.get_nz(); k++) {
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
        for (std::size_t i = 0; i < u.get_nx(); i++) {
            const Primitives prim = cons_to_prim(conservatives_at(u, i), gamma);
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
        for (std::size_t i = 0; i < u.get_nx(); i++) {
            for (std::size_t j = 0; j < u.get_ny(); j++) {
                const Primitives prim = cons_to_prim(conservatives_at(u, i, j), gamma);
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
        for (std::size_t i = 0; i < u.get_nx(); i++) {
            for (std::size_t j = 0; j < u.get_ny(); j++) {
                for (std::size_t k = 0; k < u.get_nz(); k++) {
                    const Primitives prim = cons_to_prim(conservatives_at(u, i, j, k), gamma);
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
