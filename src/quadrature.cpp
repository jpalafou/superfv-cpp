#include "quadrature.hpp"

#include <cstddef>
#include <functional>
#include <stdexcept>

#include "common.hpp"
#include "hydro.hpp"
#include "mesh.hpp"
#include "utils.hpp"

namespace gauss_legendre {
    const Quadrature& get(std::size_t n) {
        switch (n) {
            case 2:
                return q2;
            case 3:
                return q3;
            case 4:
                return q4;
            default:
                throw std::invalid_argument("Gauss-Legendre quadrature size not supported.");
        }
    }
}

Conservatives compute_1d_conservative_average(
    const std::function<Primitives(const xyzCoord&)>& f,
    std::size_t p,
    const xyzCoord& x, 
    Real h,
    const HydroParams& hydroparams
) {
    if (p < 2) {return prim_to_cons(f(x), hydroparams.gamma);}
    const Quadrature& q = gauss_legendre::get(p / 2 + 1);
    Conservatives sum{};
    for (std::size_t i = 0; i < q.x.size(); ++i) {
        const xyzCoord node{x.x + q.x[i] * h / Real{2}};
        const Conservatives u = prim_to_cons(f(node), hydroparams.gamma);
        const Real w = q.w[i] / Real{2};
        sum.rho += w * u.rho;
        sum.m1  += w * u.m1;
        sum.m2  += w * u.m2;
        sum.m3  += w * u.m3;
        sum.E   += w * u.E;
    }
    return sum;
}

Conservatives compute_2d_conservative_average(
    const std::function<Primitives(const xyzCoord&)>& f,
    std::size_t p,
    const xyzCoord& x,
    const UniformMeshParams& meshparams,
    const HydroParams& hydroparams
) {
    if (p < 2) {return prim_to_cons(f(x), hydroparams.gamma);}
    const Quadrature& q = gauss_legendre::get(p / 2 + 1);
    Conservatives sum{};
    for (std::size_t i = 0; i < q.x.size(); ++i) {
        for (std::size_t j = 0; j < q.x.size(); ++j) {
            const xyzCoord node{
                x.x + q.x[i] * meshparams.hx() / Real{2},
                x.y + q.x[j] * meshparams.hy() / Real{2}, x.z
            };
            const Conservatives u = prim_to_cons(f(node), hydroparams.gamma);
            const Real w = q.w[i] * q.w[j] / Real{4};
            sum.rho += w * u.rho;
            sum.m1  += w * u.m1;
            sum.m2  += w * u.m2;
            sum.m3  += w * u.m3;
            sum.E   += w * u.E;
        }
    }
    return sum;
}

Conservatives compute_3d_conservative_average(
    const std::function<Primitives(const xyzCoord&)>& f,
    std::size_t p,
    const xyzCoord& x,
    const UniformMeshParams& meshparams,
    const HydroParams& hydroparams
) {
    if (p < 2) {return prim_to_cons(f(x), hydroparams.gamma);}
    const Quadrature& q = gauss_legendre::get(p / 2 + 1);
    Conservatives sum{};
    for (std::size_t i = 0; i < q.x.size(); ++i) {
        for (std::size_t j = 0; j < q.x.size(); ++j) {
            for (std::size_t k = 0; k < q.x.size(); ++k) {
                const xyzCoord node{
                    x.x + q.x[i] * meshparams.hx() / Real{2},
                    x.y + q.x[j] * meshparams.hy() / Real{2},
                    x.z + q.x[k] * meshparams.hz() / Real{2}
                };
                const Conservatives u = prim_to_cons(f(node), hydroparams.gamma);
                const Real w = q.w[i] * q.w[j] * q.w[k] / Real{8};
                sum.rho += w * u.rho;
                sum.m1  += w * u.m1;
                sum.m2  += w * u.m2;
                sum.m3  += w * u.m3;
                sum.E   += w * u.E;
            }
        }
    }
    return sum;
}