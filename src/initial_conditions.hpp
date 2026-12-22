#pragma once

#include <cstddef>
#include <vector>

#include "array.hpp"
#include "hydro.hpp"
#include "initial_condition_defs.hpp"
#include "mesh.hpp"

Array ic(
    InitialCondition f, 
    const std::vector<PassiveIC>& passives, 
    const UniformMesh& mesh,
    std::size_t p, 
    const HydroParams& hydroparams
);
