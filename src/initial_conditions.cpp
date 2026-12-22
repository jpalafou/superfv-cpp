#include "initial_conditions.hpp"

#include <cstddef>
#include <vector>

#include "array.hpp"
#include "hydro.hpp"
#include "initial_condition_defs.hpp"
#include "mesh.hpp"
#include "quadrature.hpp"

Array ic(
    InitialCondition f, 
    const std::vector<PassiveIC>& passives, 
    const UniformMesh& mesh,
    std::size_t p, 
    const HydroParams& hydroparams
) {
    const UniformMeshParams& params = mesh.get_params();
    const std::size_t ndim = params.ndim();
    Array out(n_hydro + passives.size(), params.nx, params.ny, params.nz);
    for (std::size_t i = 0; i < params.nx; ++i) {
        for (std::size_t j = 0; j < params.ny; ++j) {
            for (std::size_t k = 0; k < params.nz; ++k) {
                const xyzCoord center{
                    mesh.x_centers()[i],
                    ndim >= 2 ? mesh.y_centers()[j] : 0,
                    ndim == 3 ? mesh.z_centers()[k] : 0
                };
                set_conservative_average(out, {i, j, k}, f, passives, p, center, params, hydroparams);
            }
        }
    }
    return out;
}
