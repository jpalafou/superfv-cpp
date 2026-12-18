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
#include "sed.hpp"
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
        for (int di = -1; di <= 1; di++) {
            for (int dj = -1; dj <= 1; dj++) {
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
        for (int di = -1; di <= 1; di++) {
            for (int dj = -1; dj <= 1; dj++) {
                for (int dk = -1; dk <= 1; dk++) {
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

    std::vector<int> get_interface_levels(
        const intArray& cascade_array,
        std::size_t i,
        std::size_t j,
        std::size_t k,
        const UniformMeshParams& meshparams,
        const BoundaryConditions& bc
    ) {
        const std::size_t ndim = meshparams.ndim();
        const int& center = cascade_array(0, i, j, k);

        int x_lower_level;
        if (i > 0) {
            x_lower_level = std::max(center, cascade_array(0, i - 1, j, k));
        } else if (bc.x_periodic()) {
            x_lower_level = std::max(center, cascade_array(0, meshparams.nx - 1, j, k));
        } else {x_lower_level = center;}

        int x_upper_level;
        if (i < meshparams.nx - 1) {
            x_upper_level = std::max(center, cascade_array(0, i + 1, j, k));
        } else if (bc.x_periodic()) {
            x_upper_level = std::max(center, cascade_array(0, 0, j, k));
        } else {x_upper_level = center;}

        if (ndim == 1) {return {x_lower_level, x_upper_level};}

        int y_lower_level;
        if (j > 0) {
            y_lower_level = std::max(center, cascade_array(0, i, j - 1, k));
        } else if (bc.y_periodic()) {
            y_lower_level = std::max(center, cascade_array(0, i, meshparams.ny - 1, k));
        } else {y_lower_level = center;}

        int y_upper_level;
        if (j < meshparams.ny - 1) {
            y_upper_level = std::max(center, cascade_array(0, i, j + 1, k));
        } else if (bc.y_periodic()) {
            y_upper_level = std::max(center, cascade_array(0, i, 0, k));
        } else {y_upper_level = center;}
        
        if (ndim == 2) {return {x_lower_level, x_upper_level, y_lower_level, y_upper_level};}

        int z_lower_level;
        if (k > 0) {
            z_lower_level = std::max(center, cascade_array(0, i, j, k - 1));
        } else if (bc.z_periodic()) {
            z_lower_level = std::max(center, cascade_array(0, i, j, meshparams.nz - 1));
        } else {z_lower_level = center;}

        int z_upper_level;
        if (k < meshparams.nz - 1) {
            z_upper_level = std::max(center, cascade_array(0, i, j, k + 1));
        } else if (bc.z_periodic()) {
            z_upper_level = std::max(center, cascade_array(0, i, j, 0));
        } else {z_upper_level = center;}

        return {x_lower_level, x_upper_level, y_lower_level, y_upper_level, z_lower_level, z_upper_level};
    }

    InterfaceFallbackLevels update_cascade_array_and_get_degraded_interfaces(
        intArray& cascade_array,
        const std::set<std::size_t>& troubled_cells,
        const UniformMeshParams& meshparams,
        const BoundaryConditions& bc,
        std::size_t n_fallback_schemes,
        bool& degraded_at_least_one_cell
    ) {
        const std::size_t& ndim = meshparams.ndim();
        std::map<std::size_t, int> degraded_x_interfaces, degraded_y_interfaces, degraded_z_interfaces;
        for (const std::size_t& idx : troubled_cells) {
            const ijkCoord coord = index1dto3d(idx, meshparams.ny, meshparams.nz);
            const std::size_t& i = coord.i;
            const std::size_t& j = coord.j;
            const std::size_t& k = coord.k;
            const int max_fallback_idx = static_cast<int>(n_fallback_schemes) - 1;

            if (cascade_array(0, i, j, k) < max_fallback_idx) {
                std::vector<int> old_levels = get_interface_levels(cascade_array, i, j, k, meshparams, bc);
                cascade_array(0, i, j, k) += 1;
                if (!degraded_at_least_one_cell) {degraded_at_least_one_cell = true;}
                std::vector<int> new_levels = get_interface_levels(cascade_array, i, j, k, meshparams, bc);
                if (new_levels[0] > old_levels[0]) {
                    degraded_x_interfaces[idx] = new_levels[0];
                    if (i == 0 && bc.x_periodic()) {
                        degraded_x_interfaces[index3dto1d({meshparams.nx, j, k}, meshparams.ny, meshparams.nz)] = new_levels[0];
                    }
                }
                if (new_levels[1] > old_levels[1]) {
                    std::size_t neighbor_idx = index3dto1d({i+1, j, k}, meshparams.ny, meshparams.nz);
                    degraded_x_interfaces[neighbor_idx] = new_levels[1];
                    if (i + 1 == meshparams.nx && bc.x_periodic()) {
                        degraded_x_interfaces[index3dto1d({0, j, k}, meshparams.ny, meshparams.nz)] = new_levels[1];
                    }
                }
                if (ndim >= 2) {
                    if (new_levels[2] > old_levels[2]) {
                        std::size_t flat_idx = index3dto1d({i, j, k}, meshparams.ny + 1, meshparams.nz);
                        degraded_y_interfaces[flat_idx] = new_levels[2];
                        if (j == 0 && bc.y_periodic()) {
                            degraded_y_interfaces[index3dto1d({i, meshparams.ny, k}, meshparams.ny + 1, meshparams.nz)] = new_levels[2];
                        }
                    }
                    if (new_levels[3] > old_levels[3]) {
                        std::size_t neighbor_idx = index3dto1d({i, j+1, k}, meshparams.ny + 1, meshparams.nz);
                        degraded_y_interfaces[neighbor_idx] = new_levels[3];
                        if (j + 1 == meshparams.ny && bc.y_periodic()) {
                            degraded_y_interfaces[index3dto1d({i, 0, k}, meshparams.ny + 1, meshparams.nz)] = new_levels[3];
                        }
                    }
                }
                if (ndim == 3) {
                    if (new_levels[4] > old_levels[4]) {
                        std::size_t flat_idx = index3dto1d({i, j, k}, meshparams.ny, meshparams.nz + 1);
                        degraded_z_interfaces[flat_idx] = new_levels[4];
                        if (k == 0 && bc.z_periodic()) {
                            degraded_z_interfaces[index3dto1d({i, j, meshparams.nz}, meshparams.ny, meshparams.nz + 1)] = new_levels[4];
                        }
                    }
                    if (new_levels[5] > old_levels[5]) {
                        std::size_t neighbor_idx = index3dto1d({i, j, k+1}, meshparams.ny, meshparams.nz + 1);
                        degraded_z_interfaces[neighbor_idx] = new_levels[5];
                        if (k + 1 == meshparams.nz && bc.z_periodic()) {
                            degraded_z_interfaces[index3dto1d({i, j, 0}, meshparams.ny, meshparams.nz + 1)] = new_levels[5];
                        }
                    }
                }
            }
        }
        return {degraded_x_interfaces, degraded_y_interfaces, degraded_z_interfaces};
    }

    void update_fallback_fluxes(
        std::vector<NumericalFluxes>& fallback_fluxes,
        const intArray& cascade_array,
        const Array& uold,
        const SolverParams& params,
        const BoundaryConditions& bc,
        Real t
    ) {
        const std::size_t ndim = params.mesh.ndim();

        int max_required_level = cascade_array(0, 0, 0, 0);
        for (std::size_t i = 0; i < cascade_array.get_nx(); ++i) {
            for (std::size_t j = 0; j < cascade_array.get_ny(); ++j) {
                for (std::size_t k = 0; k < cascade_array.get_nz(); ++k) {
                    max_required_level = std::max(max_required_level, cascade_array(0, i, j, k));
                }
            }
        }

        int max_computed_level = fallback_fluxes.size() - 1;

        if (max_required_level == max_computed_level + 1) {
            MOOD_Scheme fallback_scheme(
                params.scheme.fallback_schemes[max_required_level].p,
                params.scheme.fallback_schemes[max_required_level].MUSCL_limiter
            );
            Array f(uold.get_nvars(), params.mesh.nx + 1, params.mesh.ny, params.mesh.nz);
            Array g, h;
            if (ndim >= 2) {
                g = Array(uold.get_nvars(), params.mesh.nx, params.mesh.ny + 1, params.mesh.nz);
            } 
            if (ndim == 3) {
                h = Array(uold.get_nvars(), params.mesh.nx, params.mesh.ny, params.mesh.nz + 1);
            }

            update_fluxes(uold, f, g, h, fallback_scheme, bc, params.hydro, params.mesh, t);

            fallback_fluxes.push_back({f, g, h});
        } else if (max_required_level != max_computed_level) {
            throw std::runtime_error("fallback fluxes are out of sync with cascade array.");
        }
    }
}

std::set<std::size_t> detect_troubled_cells(const Array& uold, const Array& unew, const SolverParams& params, const BoundaryConditions& bc, Real t, Real dt) {
    const std::size_t ndim = params.mesh.ndim();
    constexpr std::size_t TROUBLES_NGHOST = 3;
    const BoundaryConditions troubles_bc{
        TROUBLES_NGHOST,
        bc.x_lower, bc.x_upper,
        bc.y_lower, bc.y_upper,
        bc.z_lower, bc.z_upper,
        bc.slabmeshes
    };
    const MOOD_Scheme& scheme = params.scheme;
    Array uold_pad = get_padded_u(uold, TROUBLES_NGHOST, ndim);
    Array unew_pad = get_padded_u(unew, TROUBLES_NGHOST, ndim);
    apply_bc(uold, uold_pad, troubles_bc, params.mesh, scheme.p, params.hydro, t);
    apply_bc(unew, unew_pad, troubles_bc, params.mesh, scheme.p, params.hydro, t + dt);
    Array wold_pad = get_empty_copy(uold_pad);
    Array wnew_pad = get_empty_copy(unew_pad);
    cons_to_prim_array(uold_pad, wold_pad, params.hydro.gamma);
    cons_to_prim_array(unew_pad, wnew_pad, params.hydro.gamma);
    Array alpha;

    // precompute alpha
    if (scheme.numerical_admissibility_detection && scheme.smooth_extrema_detection) {
        alpha = compute_alpha_array(wnew_pad, TROUBLES_NGHOST, ndim);
    }

    const std::size_t ngx = TROUBLES_NGHOST;
    const std::size_t ngy = ndim > 1 ? TROUBLES_NGHOST : 0;
    const std::size_t ngz = ndim > 2 ? TROUBLES_NGHOST : 0;
    std::set<std::size_t> out = {};
    for (std::size_t i = ngx; i < wold_pad.get_nx() - ngx; i++) {
        for (std::size_t j = ngy; j < wold_pad.get_ny() - ngy; j++) {
            for (std::size_t k = ngz; k < wold_pad.get_nz() - ngz; k++) {
                bool cell_is_troubled = false;
                for (std::size_t v = 0; v < wold_pad.get_nvars(); v++) {
                    // numerical admissibility detection (NAD)
                    if (scheme.numerical_admissibility_detection) {
                        bool violates_NAD = !numerical_admissibility_detection(
                                wold_pad,
                                wnew_pad,
                                {v, i, j, k},
                                params.scheme.tol,
                                scheme.include_corners,
                                ndim
                        );

                        // smooth extrema detection (SED)
                        bool is_smooth_extrema = false;
                        if (scheme.smooth_extrema_detection) {
                            Real alphamin = compute_alpha_neighbor_min(
                                alpha,
                                {v, i - ngx, j - ngy, k - ngz},
                                bc,
                                scheme.include_corners,
                                ndim
                            );
                            if (alphamin >= Real{1}) {is_smooth_extrema = true;}
                        }

                        if (violates_NAD && !is_smooth_extrema) {
                            cell_is_troubled = true;
                            break;
                        }
                    }
                }
                
                if (!cell_is_troubled) {
                    // physical admissibility detection (PAD)
                    if (scheme.physical_admissibility_detection) {
                        if (
                               wnew_pad(prim::rho, i, j, k) < params.hydro.rho_min
                            || wnew_pad(prim::P, i, j, k) < params.hydro.P_min
                        ) {cell_is_troubled = true;}
                    }
                }

                if (cell_is_troubled) {
                    out.insert(index3dto1d({i - ngx, j - ngy, k - ngz}, params.mesh.ny, params.mesh.nz));
                }
            }
        }
    }
    return out;
}

void revise_fluxes(
    Array& f,
    Array& g,
    Array& h,
    const std::vector<NumericalFluxes>& fallback_fluxes,
    const InterfaceFallbackLevels& degraded_interfaces,
    const UniformMeshParams& meshparams
) {
    const std::size_t& ny = meshparams.ny;
    const std::size_t& nz = meshparams.nz;
    const std::size_t ndim = meshparams.ndim();

    for (std::pair<std::size_t, int> xpair : degraded_interfaces.x) {
        const std::size_t& idx = xpair.first;
        const int& level = xpair.second;
        if (level < 0) {throw std::runtime_error("got no-fallback interface in degraded x-interfaces.");}
        ijkCoord idxs = index1dto3d(idx, ny, nz);
        const std::size_t &i = idxs.i, &j = idxs.j, &k = idxs.k;
        for (std::size_t v = 0; v < f.get_nvars(); v++) {
            f(v, i, j, k) = fallback_fluxes[level].f(v, i, j, k);
        }
    }

    if (ndim == 1) {return;}

    for (std::pair<std::size_t, int> ypair : degraded_interfaces.y) {
        const std::size_t& idx = ypair.first;
        const int& level = ypair.second;
        if (level < 0) {throw std::runtime_error("got no-fallback interface in degraded y-interfaces.");}
        ijkCoord idxs = index1dto3d(idx, ny + 1, nz);
        const std::size_t &i = idxs.i, &j = idxs.j, &k = idxs.k;
        for (std::size_t v = 0; v < g.get_nvars(); v++) {
            g(v, i, j, k) = fallback_fluxes[level].g(v, i, j, k);
        }
    }

    if (ndim == 2) {return;}

    for (std::pair<std::size_t, int> zpair : degraded_interfaces.z) {
        const std::size_t& idx = zpair.first;
        const int& level = zpair.second;
        if (level < 0) {throw std::runtime_error("got no-fallback interface in degraded z-interfaces.");}
        ijkCoord idxs = index1dto3d(idx, ny, nz + 1);
        const std::size_t &i = idxs.i, &j = idxs.j, &k = idxs.k;
        for (std::size_t v = 0; v < h.get_nvars(); v++) {
            h(v, i, j, k) = fallback_fluxes[level].h(v, i, j, k);
        }
    }
}

void mood_loop(const Array& uold, Array& f, Array& g, Array& h, const SolverParams& params, const BoundaryConditions& bc, Real t, Real dt) {
    const std::size_t ndim = params.mesh.ndim();
    Array unew = get_empty_copy(uold);
    intArray cascade_array(1, uold.get_nx(), uold.get_ny(), uold.get_nz());
    cascade_array.fill(-1);
    std::vector<NumericalFluxes> fallback_fluxes;

    for (std::size_t i = 0; i < params.scheme.nrev; i++) {
        update_candidate_solution(uold, unew, f, g, h, dt, params.mesh);
        std::set<std::size_t> troubled_cells = detect_troubled_cells(uold, unew, params, bc, t, dt);

        bool degraded_at_least_one_cell = false;
        InterfaceFallbackLevels degraded_interfaces = update_cascade_array_and_get_degraded_interfaces(
            cascade_array,
            troubled_cells,
            params.mesh,
            bc,
            params.scheme.fallback_schemes.size(),
            degraded_at_least_one_cell
        );
        if (!degraded_at_least_one_cell) {break;}

        update_fallback_fluxes(fallback_fluxes, cascade_array, uold, params, bc, t);
        revise_fluxes(f, g, h, fallback_fluxes, degraded_interfaces, params.mesh);
    }
    return;
}
