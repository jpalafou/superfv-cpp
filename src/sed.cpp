#include "sed.hpp"

#include <algorithm>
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

    Real alpha = 0;
    if (std::abs(dv) > Real{0}) {
        Real vl = dul - duc;
        Real alphal = -(dv < 0 ? std::max(vl, Real{0}) : std::min(vl, Real{0})) / dv;

        Real vr = dur - duc;
        Real alphar = (dv > 0 ? std::max(vr, Real{0}) : std::min(vr, Real{0})) / dv;

        alpha = std::min({alphal, alphar, Real{1}});
    }
    return alpha;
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
}

Array compute_alpha_array(const Array& upad, std::size_t nghost, std::size_t ndim) {
    switch (ndim) {
        case 1:
            return compute_alpha_array_1d(upad, nghost);
        case 2:
            return compute_alpha_array_2d(upad, nghost);
        case 3:
            throw std::invalid_argument("compute_alpha_array_3d not yet implemented.");
        default:
            throw std::invalid_argument("ndim must be 1, 2, or 3.");
    }
}

namespace {
    Real compute_alpha_1d_neighbor_min(
        const Array& alpha,
        const std::size_t& v,
        const std::size_t& i,
        bool periodic
    ) {
        if ((i == 0)) {
            if (periodic) {
                return std::min(std::min(alpha(v, alpha.get_nx() - 1), alpha(v, i)), alpha(v, i + 1));
            } else {
                return std::min(alpha(v, i), alpha(v, i + 1));
            }
        } else if (i == alpha.get_nx() - 1) {
            if (periodic) {
                return std::min(std::min(alpha(v, i - 1), alpha(v, i)), alpha(v, 0));
            } else {
                return std::min(alpha(v, i - 1), alpha(v, i));
            }
        } else {
            return std::min(std::min(alpha(v, i - 1), alpha(v, i)), alpha(v, i + 1));
        }
        
        
        const Real& alphal = (i == 0 && periodic) ? alpha(v, alpha.get_nx() - 1) : alpha(v, i - 1);
        const Real& alphac = alpha(v, i);
        const Real& alphar = (i == alpha.get_nx() - 1 && periodic) ? alpha(v, 0) : alpha(v, i + 1);
        return std::min(std::min(alphal, alphac), alphar);
    }

    Real compute_alpha_2d_neighbor_min(
        const Array& alpha,
        const std::size_t& v,
        const std::size_t& i,
        const std::size_t& j,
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
}

Real compute_alpha_neighbor_min(
    const Array& alpha,
    const vijkCoord& coord,
    const BoundaryConditions& bc,
    bool include_corners,
    std::size_t ndim
) {
    switch (ndim) {
        case 1:
            return compute_alpha_1d_neighbor_min(alpha, coord.v, coord.i, bc.x_periodic());
        case 2:
            return compute_alpha_2d_neighbor_min(
                alpha, 
                coord.v, 
                coord.i, 
                coord.j,
                bc.x_periodic(),
                bc.y_periodic(),
                include_corners
            );
        case 3:
            throw std::invalid_argument("compute_alpha_3d_neighbor_min not yet implemented.");
        default:
            throw std::invalid_argument("ndim must be 1, 2, or 3.");
            
    }
}
