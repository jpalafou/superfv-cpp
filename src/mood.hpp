#pragma once

#include <cstddef>
#include <map>
#include <vector>
#include <set>
#include "array.hpp"
#include "solver.hpp"
#include "utils.hpp"

struct InterfaceFallbackLevels{std::map<std::size_t, int> x, y, z;};
struct NumericalFluxes{Array f, g, h;};

std::set<std::size_t> detect_troubled_cells(
    const Array& uold, 
    const Array& unew, 
    const SolverParams& params, 
    const BoundaryConditions& bc, 
    Real t, 
    Real dt
);

void revise_fluxes(
    Array& f,
    Array& g,
    Array& h,
    const std::vector<NumericalFluxes>& fallback_fluxes,
    const InterfaceFallbackLevels& degraded_interfaces,
    const UniformMeshParams& meshparams
);

void mood_loop(
    const Array& uold, 
    Array& f, 
    Array& g, 
    Array& h, 
    const SolverParams& params, 
    const BoundaryConditions& bc, 
    Real t, 
    Real dt
);

