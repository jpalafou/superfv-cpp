#pragma once
#include <cstddef>
#include "array.hpp"
#include "common.hpp"
#include "initial_condition_defs.hpp"
#include "mesh.hpp"

Array ic(InitialCondition f, const UniformMesh& mesh, std::size_t p, const HydroParams& hydroparams);
