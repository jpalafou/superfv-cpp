#include "initial_conditions.hpp"

#include <cstddef>
#include <stdexcept>

#include "array.hpp"
#include "common.hpp"
#include "hydro.hpp"
#include "initial_condition_defs.hpp"
#include "mesh.hpp"
#include "quadrature.hpp"

Array ic_1d(InitialCondition f, const UniformMesh& mesh, std::size_t p, const HydroParams& hydroparams) {
    const UniformMeshParams& params = mesh.get_params();
    const Real h = params.hx();
    Array out(5, params.nx);
    for (std::size_t i = 0; i < params.nx; ++i) {
        const Conservatives u = compute_1d_conservative_average(f, p, {mesh.x_centers()[i]}, h, hydroparams);
        set_conservatives(out, u, i);
    }
    return out;
}

Array ic_2d(InitialCondition f, const UniformMesh& mesh, std::size_t p, const HydroParams& hydroparams) {
    const UniformMeshParams& params = mesh.get_params();
    Array out(5, params.nx, params.ny);
    for (std::size_t i = 0; i < params.nx; ++i) {
        for (std::size_t j = 0; j < params.ny; ++j) {
            const xyzCoord center{mesh.x_centers()[i], mesh.y_centers()[j]};
            const Conservatives u = compute_2d_conservative_average(f, p, center, params, hydroparams);
            set_conservatives(out, u, i, j);
        }
    }
    return out;
}

Array ic_3d(InitialCondition f, const UniformMesh& mesh, std::size_t p, const HydroParams& hydroparams) {
    const UniformMeshParams& params = mesh.get_params();
    Array out(5, params.nx, params.ny, params.nz);
    for (std::size_t i = 0; i < params.nx; ++i) {
        for (std::size_t j = 0; j < params.ny; ++j) {
            for (std::size_t k = 0; k < params.nz; ++k) {
                const xyzCoord center{mesh.x_centers()[i], mesh.y_centers()[j], mesh.z_centers()[k]};
                const Conservatives u = compute_3d_conservative_average(f, p, center, params, hydroparams);
                set_conservatives(out, u, i, j, k);
            }
        }
    }
    return out;
}

Array ic(InitialCondition f, const UniformMesh& mesh, std::size_t p, const HydroParams& hydroparams) {
    const std::size_t ndim = mesh.get_params().ndim();
    switch (ndim) {
        case 1:
            return ic_1d(f, mesh, p, hydroparams);
        case 2:
            return ic_2d(f, mesh, p, hydroparams);
        case 3:
            return ic_3d(f, mesh, p, hydroparams);
        default:
            throw std::invalid_argument("mesh must be 1D, 2D, or 3D.");
    }
}
