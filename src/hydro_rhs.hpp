#pragma once
#include "array.hpp"
#include "boundary_conditions.hpp"
#include "common.hpp"
#include "hydro.hpp"
#include "mesh.hpp"
#include "schemes.hpp"
#include "solver.hpp"

struct SolverParams;

void update_fluxes(
    const Array& u, 
    Array& f, 
    Array& g, 
    Array& h, 
    const MOOD_Scheme& scheme,
    const SolverParams& params,
    Real dt = 0.0,
    bool pad_u_with_ghost_cells = true
);

void update_dudt(Array& dudt, const Array& f, const Array& g, const Array& h, const UniformMeshParams& meshparams);

Real compute_dt(const Array& u, Real cfl, Real gamma, const UniformMeshParams& meshparams);
