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
        out(cons::rho, i) = u.rho;
        out(cons::mx, i) = u.m1;
        out(cons::my, i) = u.m2;
        out(cons::mz, i) = u.m3;
        out(cons::E, i) = u.E;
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
            out(cons::rho, i, j) = u.rho;
            out(cons::mx, i, j) = u.m1;
            out(cons::my, i, j) = u.m2;
            out(cons::mz, i, j) = u.m3;
            out(cons::E, i, j) = u.E;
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
            throw std::invalid_argument("3D initial conditions not implemented yet.");
        default:
            throw std::invalid_argument("mesh must be 1D, 2D, or 3D.");
    }
}
