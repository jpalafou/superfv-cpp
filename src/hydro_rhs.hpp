#pragma once
#include "array.hpp"
#include "boundary_conditions.hpp"
#include "common.hpp"
#include "mesh.hpp"
#include "schemes.hpp"

void update_fluxes(
    const Array& u,
    Array& f, 
    Array& g, 
    Array& h, 
    const MOOD_Scheme& scheme,
    const BC_Params& bcparams, 
    const HydroParams& hydroparams, 
    const std::size_t ndim,
    bool pad_u_with_ghost_cells = true
);

void update_dudt(Array& dudt, const Array& f, const Array& g, const Array& h, const UniformMeshParams& meshparams);

Real compute_dt(const Array& u, Real cfl, Real gamma, const UniformMeshParams& meshparams);
