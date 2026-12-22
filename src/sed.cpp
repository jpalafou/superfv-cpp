#include "sed.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "array.hpp"
#include "boundary_conditions.hpp"
#include "common.hpp"
#include "utils.hpp"

namespace {
    Real central_difference(const Real& ul, const Real& ur) {return Real{0.5} * (ur - ul);}
}

Real compute_alpha(
    const Real& ul2, 
    const Real& ul1, 
    const Real& uc0, 
    const Real& ur1, 
    const Real& ur2
) {
    Real dul = central_difference(ul2, uc0);
    Real duc = central_difference(ul1, ur1);
    Real dur = central_difference(uc0, ur2);
    Real dv = 0.5 * central_difference(dul, dur);

    if (std::abs(dv) > Real{0}) {
        Real vl = dul - duc;
        Real alphal = -(dv < 0 ? std::max(vl, Real{0}) : std::min(vl, Real{0})) / dv;

        Real vr = dur - duc;
        Real alphar = (dv > 0 ? std::max(vr, Real{0}) : std::min(vr, Real{0})) / dv;

        return std::min({alphal, alphar, Real{1}});
    }
    if ((ul2 == uc0) && (ul1 == uc0) && (ur1 == uc0) && (ur2 == uc0)) {return 1.0;}
    return 0.0;
}

namespace {
    Array compute_alpha_array_1d(const Array& upad, std::size_t nghost) {
        Array alpha(upad.get_nvars(), upad.get_nx() - (2 * nghost));
        for (std::size_t v = 0; v < alpha.get_nvars(); v++) {
            for (std::size_t i = 0; i < alpha.get_nx(); i++) {
                alpha(v, i) = compute_alpha(
                    upad(v, i + nghost - 2),
                    upad(v, i + nghost - 1),
                    upad(v, i + nghost    ),
                    upad(v, i + nghost + 1),
                    upad(v, i + nghost + 2)
                );
            }
        }
        return alpha;
    }

    Array compute_alpha_array_2d(const Array& upad, std::size_t nghost) {
        Array alpha(
            upad.get_nvars(), 
            upad.get_nx() - (2 * nghost), 
            upad.get_ny() - (2 * nghost)
        );
        for (std::size_t v = 0; v < alpha.get_nvars(); v++) {
            for (std::size_t i = 0; i < alpha.get_nx(); i++) {
                for (std::size_t j = 0; j < alpha.get_ny(); j++) {
                    Real alphax = compute_alpha(
                        upad(v, i + nghost - 2, j + nghost),
                        upad(v, i + nghost - 1, j + nghost),
                        upad(v, i + nghost    , j + nghost),
                        upad(v, i + nghost + 1, j + nghost),
                        upad(v, i + nghost + 2, j + nghost)
                    );
                    Real alphay = compute_alpha(
                        upad(v, i + nghost, j + nghost - 2),
                        upad(v, i + nghost, j + nghost - 1),
                        upad(v, i + nghost, j + nghost    ),
                        upad(v, i + nghost, j + nghost + 1),
                        upad(v, i + nghost, j + nghost + 2)
                    );
                    alpha(v, i, j) = std::min(alphax, alphay);
                }
            }
        }
        return alpha;
    }

    Array compute_alpha_array_3d(const Array& upad, std::size_t nghost) {
        Array alpha(upad.get_nvars(), upad.get_nx() - 2 * nghost,
                    upad.get_ny() - 2 * nghost, upad.get_nz() - 2 * nghost);
        for (std::size_t v = 0; v < alpha.get_nvars(); ++v) {
            for (std::size_t i = 0; i < alpha.get_nx(); ++i) {
                for (std::size_t j = 0; j < alpha.get_ny(); ++j) {
                    for (std::size_t k = 0; k < alpha.get_nz(); ++k) {
                        const std::size_t ii = i + nghost, jj = j + nghost, kk = k + nghost;
                        const Real uc = upad(v, ii, jj, kk);
                        const Real ax = compute_alpha(upad(v, ii-2, jj, kk), upad(v, ii-1, jj, kk), uc,
                                                      upad(v, ii+1, jj, kk), upad(v, ii+2, jj, kk));
                        const Real ay = compute_alpha(upad(v, ii, jj-2, kk), upad(v, ii, jj-1, kk), uc,
                                                      upad(v, ii, jj+1, kk), upad(v, ii, jj+2, kk));
                        const Real az = compute_alpha(upad(v, ii, jj, kk-2), upad(v, ii, jj, kk-1), uc,
                                                      upad(v, ii, jj, kk+1), upad(v, ii, jj, kk+2));
                        alpha(v, i, j, k) = std::min({ax, ay, az});
                    }
                }
            }
        }
        return alpha;
    }
}

Array compute_alpha_array(const Array& upad, std::size_t nghost, std::size_t ndim) {
    if (nghost < 2) {throw std::invalid_argument("SED needs two ghost layers");}
    switch (ndim) {
        case 1:
            return compute_alpha_array_1d(upad, nghost);
        case 2:
            return compute_alpha_array_2d(upad, nghost);
        case 3:
            return compute_alpha_array_3d(upad, nghost);
        default:
            throw std::invalid_argument("ndim must be 1, 2, or 3.");
    }
}

namespace {
    Real compute_alpha_1d_neighbor_min(
        const Array& alpha,
        std::size_t v,
        std::size_t i,
        bool periodic
    ) {
        const std::size_t last = alpha.get_nx() - 1;
        const std::size_t left = i > 0 ? i - 1 : (periodic ? last : i);
        const std::size_t right = i < last ? i + 1 : (periodic ? 0 : i);
        return std::min({alpha(v, left), alpha(v, i), alpha(v, right)});
    }

    Real compute_alpha_2d_neighbor_min(
        const Array& alpha,
        std::size_t v,
        std::size_t i,
        std::size_t j,
        bool xperiodic,
        bool yperiodic,
        bool include_corners
    ) {
        Real alphamin = alpha(v, i, j);
        for (int di = -1; di <= 1; di++) {
            for (int dj = -1; dj <= 1; dj++) {
                if (di == 0 && dj == 0) continue;
                if (!include_corners && di != 0 && dj != 0) continue;
                
                std::size_t neighbor_i = i;
                std::size_t neighbor_j = j;

                if (i == 0 && di == -1) {
                    if (xperiodic) {neighbor_i = alpha.get_nx() - 1;} else {continue;}
                } else if (i == alpha.get_nx() - 1 && di == 1) {
                    if (xperiodic) {neighbor_i = 0;} else {continue;}
                } else {
                    neighbor_i += di;
                }
                if (j == 0 && dj == -1) {
                    if (yperiodic) {neighbor_j = alpha.get_ny() - 1;} else {continue;}
                } else if (j == alpha.get_ny() - 1 && dj == 1) {
                    if (yperiodic) {neighbor_j = 0;} else {continue;}
                } else {
                    neighbor_j += dj;
                }
                alphamin = std::min(alphamin, alpha(v, neighbor_i, neighbor_j));
            }
        }
        return alphamin;
    }

    Real compute_alpha_3d_neighbor_min(
        const Array& alpha, const vijkCoord& x, const BC_Params& params, bool include_corners
    ) {
        const auto neighbors = [](std::size_t i, std::size_t n, bool periodic) {
            const std::size_t left = i > 0 ? i - 1 : (periodic ? n - 1 : i);
            const std::size_t right = i + 1 < n ? i + 1 : (periodic ? 0 : i);
            return std::array<std::size_t, 3>{left, i, right};
        };
        const auto is = neighbors(x.i, alpha.get_nx(), params.x_periodic());
        const auto js = neighbors(x.j, alpha.get_ny(), params.y_periodic());
        const auto ks = neighbors(x.k, alpha.get_nz(), params.z_periodic());
        Real alphamin = alpha(x.v, x.i, x.j, x.k);
        for (const auto i : is) {
            for (const auto j : js) {
                for (const auto k : ks) {
                    if (!include_corners && (i != x.i) + (j != x.j) + (k != x.k) > 1) {continue;}
                    alphamin = std::min(alphamin, alpha(x.v, i, j, k));
                }
            }
        }
        return alphamin;
    }
}

Real compute_alpha_neighbor_min(
    const Array& alpha,
    const vijkCoord& coord,
    const BC_Params& params,
    bool include_corners,
    std::size_t ndim
) {
    switch (ndim) {
        case 1:
            return compute_alpha_1d_neighbor_min(alpha, coord.v, coord.i, params.x_periodic());
        case 2:
            return compute_alpha_2d_neighbor_min(
                alpha, 
                coord.v, 
                coord.i, 
                coord.j,
                params.x_periodic(),
                params.y_periodic(),
                include_corners
            );
        case 3:
            return compute_alpha_3d_neighbor_min(alpha, coord, params, include_corners);
        default:
            throw std::invalid_argument("ndim must be 1, 2, or 3.");
            
    }
}
