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
            case 1:
                return q1;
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

void set_conservative_average(
    Array& u, ijkCoord cell,
    const std::function<Primitives(const xyzCoord&)>& f,
    const std::vector<PassiveIC>& passives,
    std::size_t p,
    const xyzCoord& x,
    const UniformMeshParams& mesh, 
    const HydroParams& hydroparams
) {
    const auto [i, j, k] = cell;
    const Quadrature& qx = gauss_legendre::get(p / 2 + 1);
    const Quadrature& qy = mesh.ndim() >= 2 ? qx : gauss_legendre::q1;
    const Quadrature& qz = mesh.ndim() == 3 ? qx : gauss_legendre::q1;
    Conservatives sum{};
    for (std::size_t v = n_hydro; v < u.get_nvars(); ++v) {
        u(v, i, j, k) = 0;
    }
    for (std::size_t a = 0; a < qx.x.size(); ++a) {
        for (std::size_t b = 0; b < qy.x.size(); ++b) {
            for (std::size_t c = 0; c < qz.x.size(); ++c) {
                const xyzCoord node{
                    x.x + qx.x[a] * mesh.hx() / Real{2},
                    x.y + qy.x[b] * mesh.hy() / Real{2},
                    x.z + qz.x[c] * mesh.hz() / Real{2}
                };
                const Conservatives value = prim_to_cons(f(node), hydroparams.gamma);
                const Real w = qx.w[a] * qy.w[b] * qz.w[c] / Real{8};
                sum.rho += w * value.rho;
                sum.m1  += w * value.m1;
                sum.m2  += w * value.m2;
                sum.m3  += w * value.m3;
                sum.E   += w * value.E;
                for (std::size_t v = n_hydro; v < u.get_nvars(); ++v) {
                    u(v, i, j, k) += w * value.rho * passives[v - n_hydro](node); // convert passives to conservatives
                }
            }
        }
    }
    set_conservatives(u, sum, i, j, k);
}
