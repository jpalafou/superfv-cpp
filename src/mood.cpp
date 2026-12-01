#include "mood.hpp"

#include <algorithm>
#include <map>
#include <stdexcept>
#include <tuple>
#include <utility>
#include "array.hpp"
#include "boundary_conditions.hpp"
#include "hydro.hpp"
#include "hydro_rhs.hpp"
#include "mesh.hpp"
#include "ode.hpp"
#include "solver.hpp"
#include "utils.hpp"

namespace {
    void update_candidate_solution(
        const Array& uold, 
        Array& unew, 
        const Array& f, 
        const Array& g, 
        const Array& h, 
        Real dt,
        const UniformMeshParams& meshparams
    ) {
        Array dudt = get_empty_copy(uold);
        update_dudt(dudt, f, g, h, meshparams);
        update_unew(uold, dudt, unew, dt);
    }

    std::pair<Real, Real> compute_discrete_maximum_principle_1d(const Array& u, const vijkCoord x) {
        Real dmp_max = std::max(std::max(
            u(x.v, x.i - 1, x.j, x.k), 
            u(x.v, x.i    , x.j, x.k)), 
            u(x.v, x.i + 1, x.j, x.k)
        );
        Real dmp_min = std::min(std::min(
            u(x.v, x.i - 1, x.j, x.k), 
            u(x.v, x.i    , x.j, x.k)), 
            u(x.v, x.i + 1, x.j, x.k)
        );
        return {dmp_max, dmp_min};
    }

    std::pair<Real, Real> compute_discrete_maximum_principle_2d(const Array& u, const vijkCoord x, bool include_corners) {
        Real dmp_max = u(x.v, x.i, x.j, x.k);
        Real dmp_min = u(x.v, x.i, x.j, x.k);
        for (std::size_t di = -1; di <= 1; di++) {
            for (std::size_t dj = -1; dj <= 1; dj++) {
                if (di == 0 && dj == 0) continue;
                if (!include_corners && di != 0 && dj != 0) continue;
                dmp_max = std::max(dmp_max, u(x.v, x.i + di, x.j + dj, x.k));
                dmp_min = std::min(dmp_min, u(x.v, x.i + di, x.j + dj, x.k));
            }
        }
        return {dmp_max, dmp_min};
    }

    std::pair<Real, Real> compute_discrete_maximum_principle_3d(const Array& u, const vijkCoord x, bool include_corners) {
        Real dmp_max = u(x.v, x.i, x.j, x.k);
        Real dmp_min = u(x.v, x.i, x.j, x.k);
        for (std::size_t di = -1; di <= 1; di++) {
            for (std::size_t dj = -1; dj <= 1; dj++) {
                for (std::size_t dk = -1; dk <= 1; dk++) {
                    if (di == 0 && dj == 0 && dk == 0) continue;
                    if (!include_corners && di != 0 && dj != 0 && dk != 0) continue;
                    dmp_max = std::max(dmp_max, u(x.v, x.i + di, x.j + dj, x.k + dk));
                    dmp_min = std::min(dmp_min, u(x.v, x.i + di, x.j + dj, x.k + dk));
                }
            }
        }
        return {dmp_max, dmp_min};
    }

    bool numerical_admissibility_detection(
        const Array& uold,
        const Array& unew,
        const vijkCoord x,
        Real tolerance, 
        bool include_corners,
        const std::size_t ndim
    ) {
        std::pair<Real, Real> dmp;
        switch (ndim) {
            case 1:
                dmp = compute_discrete_maximum_principle_1d(uold, x);
                break;
            case 2:
                dmp = compute_discrete_maximum_principle_2d(uold, x, include_corners);
                break;
            case 3:
                dmp = compute_discrete_maximum_principle_3d(uold, x, include_corners);
                break;
            default:
                throw std::invalid_argument("ndim must be 1, 2, or 3.");
        }
        Real& dmp_max = dmp.first;
        Real& dmp_min = dmp.second;

        Real lower_bound = dmp_min - (tolerance * std::abs(dmp_min));
        Real upper_bound = dmp_max + (tolerance * std::abs(dmp_max));
        return (unew(x.v, x.i, x.j, x.k) >= lower_bound) && (unew(x.v, x.i, x.j, x.k) <= upper_bound);
    }

    std::vector<unsigned int> get_interface_orders(
        const uintArray& cascade_array,
        std::size_t i,
        std::size_t j,
        std::size_t k,
        const UniformMeshParams& meshparams,
        const BC_Params& bcparams
    ) {
        const std::size_t ndim = meshparams.ndim();
        const unsigned int& center = cascade_array(0, i, j, k);

        unsigned int x_lower_order;
        if (i > 0) {
            x_lower_order = std::min(center, cascade_array(0, i - 1, j, k));
        } else if (bcparams.x_periodic()) {
            x_lower_order = std::min(center, cascade_array(0, meshparams.nx - 1, j, k));
        } else {x_lower_order = center;}

        unsigned int x_upper_order;
        if (i < meshparams.nx - 1) {
            x_upper_order = std::min(center, cascade_array(0, i + 1, j, k));
        } else if (bcparams.x_periodic()) {
            x_upper_order = std::min(center, cascade_array(0, 0, j, k));
        } else {x_upper_order = center;}

        if (ndim == 1) {return {x_lower_order, x_upper_order};}

        unsigned int y_lower_order;
        if (j > 0) {
            y_lower_order = std::min(center, cascade_array(0, i, j - 1, k));
        } else if (bcparams.y_periodic()) {
            y_lower_order = std::min(center, cascade_array(0, i, meshparams.ny - 1, k));
        } else {y_lower_order = center;}

        unsigned int y_upper_order;
        if (j < meshparams.ny - 1) {
            y_upper_order = std::min(center, cascade_array(0, i, j + 1, k));
        } else if (bcparams.y_periodic()) {
            y_upper_order = std::min(center, cascade_array(0, i, 0, k));
        } else {y_upper_order = center;}
        
        if (ndim == 2) {return {x_lower_order, x_upper_order, y_lower_order, y_upper_order};}

        unsigned int z_lower_order;
        if (k > 0) {
            z_lower_order = std::min(center, cascade_array(0, i, j, k - 1));
        } else if (bcparams.z_periodic()) {
            z_lower_order = std::min(center, cascade_array(0, i, j, meshparams.nz - 1));
        } else {z_lower_order = center;}

        unsigned int z_upper_order;
        if (k < meshparams.nz - 1) {
            z_upper_order = std::min(center, cascade_array(0, i, j, k + 1));
        } else if (bcparams.z_periodic()) {
            z_upper_order = std::min(center, cascade_array(0, i, j, 0));
        } else {z_upper_order = center;}

        return {x_lower_order, x_upper_order, y_lower_order, y_upper_order, z_lower_order, z_upper_order};
    }

    InterfaceOrders update_cascade_array_and_get_degraded_interfaces(
        uintArray& cascade_array,
        const std::set<std::size_t>& troubled_cells,
        const UniformMeshParams& meshparams,
        const BC_Params& bcparams
    ) {
        const std::size_t& ndim = meshparams.ndim();
        std::map<std::size_t, unsigned int> degraded_x_interfaces, degraded_y_interfaces, degraded_z_interfaces;
        for (const std::size_t& idx : troubled_cells) {
            const ijkCoord coord = index1dto3d(idx, meshparams.ny, meshparams.nz);
            const std::size_t& i = coord.i;
            const std::size_t& j = coord.j;
            const std::size_t& k = coord.k;

            if (cascade_array(0, i, j, k) > 0) {
                std::vector<unsigned int> old_orders = get_interface_orders(cascade_array, i, j, k, meshparams, bcparams);
                cascade_array(0, i, j, k) -= 1;
                std::vector<unsigned int> new_orders = get_interface_orders(cascade_array, i, j, k, meshparams, bcparams);
                if (new_orders[0] < old_orders[0]) {
                    degraded_x_interfaces[idx] = new_orders[0];
                }
                if (new_orders[1] < old_orders[1]) {
                    std::size_t neighbor_idx = index3dto1d({i+1, j, k}, meshparams.ny, meshparams.nz);
                    degraded_x_interfaces[neighbor_idx] = new_orders[0];
                }
                if (ndim >= 2) {
                    if (new_orders[2] < old_orders[2]) {
                        degraded_y_interfaces[idx] = new_orders[2];
                    }
                    if (new_orders[3] < old_orders[3]) {
                        std::size_t neighbor_idx = index3dto1d({i, j+1, k}, meshparams.ny + 1, meshparams.nz);
                        degraded_y_interfaces[neighbor_idx] = new_orders[3];
                    }
                }
                if (ndim == 3) {
                    if (new_orders[4] < old_orders[4]) {
                        degraded_z_interfaces[idx] = new_orders[4];
                    }
                    if (new_orders[5] < old_orders[5]) {
                        std::size_t neighbor_idx = index3dto1d({i, j, k+1}, meshparams.ny, meshparams.nz + 1);
                        degraded_z_interfaces[neighbor_idx] = new_orders[5];
                    }
                }
            }
        }
        return {degraded_x_interfaces, degraded_y_interfaces, degraded_z_interfaces};
    }

    bool check_empty_degraded_interfaces(const InterfaceOrders& degraded_interfaces) {
        return (degraded_interfaces.x.empty()&& degraded_interfaces.y.empty() && degraded_interfaces.z.empty());
    }
}

std::set<std::size_t> detect_troubled_cells(const Array& uold, const Array& unew, const SolverParams& params) {
    const std::size_t ndim = params.mesh.ndim();
    constexpr std::size_t TROUBLES_NGHOST = 3;
    Array uold_pad = get_padded_u(uold, TROUBLES_NGHOST, ndim);
    Array unew_pad = get_padded_u(uold, TROUBLES_NGHOST, ndim);
    Array wold_pad = get_empty_copy(uold_pad);
    Array wnew_pad = get_empty_copy(unew_pad);
    cons_to_prim_array(uold_pad, wold_pad, params.hydro.gamma);
    cons_to_prim_array(unew_pad, wnew_pad, params.hydro.gamma);
    std::set<std::size_t> out = {};

    const std::size_t ngx = TROUBLES_NGHOST;
    const std::size_t ngy = ndim > 1 ? TROUBLES_NGHOST : 0;
    const std::size_t ngz = ndim > 2 ? TROUBLES_NGHOST : 0;
    for (std::size_t i = ngx; i < wold_pad.get_nx() - ngx; i++) {
        for (std::size_t j = ngy; j < wold_pad.get_ny() - ngy; j++) {
            for (std::size_t k = ngz; k < wold_pad.get_nz() - ngz; k++) {
                bool cell_is_troubled = false;
                for (std::size_t v = 0; v < wold_pad.get_nvars(); v++) {
                    // numerical admissibility detection (NAD)
                    if (!numerical_admissibility_detection(
                            wold_pad,
                            wnew_pad,
                            {v, i, j, k},
                            params.scheme.tol,
                            true,
                            ndim
                    )) {
                        // smooth extrema detection (SED)
                        cell_is_troubled = true;
                        break;
                    }
                }
                // physical admissibility detection (PAD)
                if (cell_is_troubled) {
                    out.insert(index3dto1d({i - ngx, j - ngy, k - ngz}, params.mesh.ny, params.mesh.nz));
                }
            }
        }
    }
    return out;
}

void mood_loop(const Array& uold, Array& f, Array& g, Array& h, Real dt, const SolverParams& params) {
    const std::size_t ndim = params.mesh.ndim();
    const std::size_t nschemes = params.scheme.fallback_schemes.size();
    Array unew = get_empty_copy(uold);
    uintArray cascade_array(1, uold.get_nx(), uold.get_ny(), uold.get_nz());
    cascade_array.fill(nschemes);

    for (std::size_t i = 0; i < params.scheme.nrev; i++) {
        update_candidate_solution(uold, unew, f, g, h, dt, params.mesh);
        std::set<std::size_t> troubled_cells = detect_troubled_cells(uold, unew, params);
        InterfaceOrders degraded_interfaces = update_cascade_array_and_get_degraded_interfaces(
            cascade_array, troubled_cells, params.mesh, params.bc
        );
        if (check_empty_degraded_interfaces(degraded_interfaces)) {break;}
    }
}
