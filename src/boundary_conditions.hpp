#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include "array.hpp"
#include "boundary_condition_defs.hpp"
#include "common.hpp"
#include "hydro.hpp"
#include "initial_condition_defs.hpp"
#include "mesh.hpp"
#include "utils.hpp"

enum Direction {x, y, z};
enum Boundary {lower, upper};
struct BC_Context {
    Direction direction;
    Boundary side;
    ijkCoord cell;  // current ghost cell in the padded array
    std::size_t nghost;
    const UniformMesh& slab; // mesh on the ghost slab
    const UniformMeshParams& meshparams; // global mesh params
    std::size_t p;
    const HydroParams& hydroparams;
    Real t;
    const BoundaryCondition& bc;
    const std::vector<PassiveIC>& passives;

    xyzCoord get_cell_center() const;
};

struct BC_Params {
    const std::size_t nghost;
    const std::string x_lower, x_upper, y_lower, y_upper, z_lower, z_upper;

    bool x_periodic() const;
    bool y_periodic() const;
    bool z_periodic() const;
};

struct BoundaryConditions {
    const std::size_t nghost;
    const BoundaryCondition x_lower, x_upper, y_lower, y_upper, z_lower, z_upper;
    const SlabUniformMeshes& slabmeshes;
    const std::vector<PassiveIC>& passives;
};

BoundaryConditions bc_from_params(
    const BC_Params& bcparams, 
    const UniformMeshParams& meshparams,
    const SlabUniformMeshes& slabmeshes,
    const std::vector<PassiveIC>& passives
);

Array get_padded_u(const Array& u, std::size_t nghost, const std::size_t ndim);

void apply_periodic_bc(Array& u, const BC_Context& context);
void apply_outflow_bc(Array& u, const BC_Context& context);
void apply_reflective_bc(Array& u, const BC_Context& context);
void apply_dirichlet_bc(Array& u, const BC_Context& context);

void apply_bc(
    const Array& u, 
    Array& upad, 
    const BoundaryConditions& bc, 
    const UniformMeshParams& meshparams,
    std::size_t p,
    const HydroParams& hydroparams,
    Real t
);
