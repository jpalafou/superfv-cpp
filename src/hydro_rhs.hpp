#pragma once
#include "array.hpp"
#include "boundary_conditions.hpp"
#include "common.hpp"
#include "hydro.hpp"
#include "mesh.hpp"
#include "schemes.hpp"
#include "solver.hpp"

struct SolverParams;

void update_polynomial_fluxes(
    const Array& u, 
    Array& f, 
    Array& g, 
    Array& h, 
    const MOOD_Scheme& scheme,
    const BC_Params& bcparams,
    const HydroParams& hydroparams,
    std::size_t ndim
);

void update_MUSCL_fluxes(
    const Array& u, 
    Array& f, 
    Array& g, 
    Array& h, 
    const MOOD_Scheme& scheme,
    const BC_Params& bcparams,
    const HydroParams& hydroparams,
    const UniformMeshParams& meshparams,
    Real dt = 0.0
);

void update_fluxes(
    const Array& u, 
    Array& f, 
    Array& g, 
    Array& h, 
    const MOOD_Scheme& scheme,
    const BC_Params& bcparams,
    const HydroParams& hydroparams,
    const UniformMeshParams& meshparams,
    Real dt = 0.0
);

void update_fluxes_and_revise_if_mood(
    const Array& u,
    Array& f,
    Array& g,
    Array& h,
    const SolverParams& params,
    Real dt = 0.0
);

void update_dudt(Array& dudt, const Array& f, const Array& g, const Array& h, const UniformMeshParams& meshparams);

Real compute_dt(const Array& u, Real cfl, Real gamma, const UniformMeshParams& meshparams);
