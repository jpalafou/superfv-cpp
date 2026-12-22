#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "array.hpp"
#include "boundary_conditions.hpp"
#include "common.hpp"
#include "hydro.hpp"
#include "io.hpp"
#include "mesh.hpp"
#include "ode.hpp"
#include "schemes.hpp"

struct SolverParams{
    const HydroParams hydro;
    const UniformMeshParams mesh;
    const BC_Params bc;
    const IOParams io;
    const PrimaryScheme scheme;
    const Integrator integrator;
    const std::string ic;
    const std::vector<std::string> passives;
    const Real tstop;
    const std::size_t max_steps;
    const bool clip_last_dt;
};

Array superfv(const SolverParams& params);
