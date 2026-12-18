#include "boundary_conditions.hpp"

#include <array>
#include <cstddef>
#include <stdexcept>
#include "quadrature.hpp"
#include "utils.hpp"

namespace {
    bool is_builtin(const BoundaryCondition& bc, BuiltinBC kind) {
        const BuiltinBC* builtin = std::get_if<BuiltinBC>(&bc);
        return builtin && *builtin == kind;
    }

    PatchBC cell_applier(const BoundaryCondition& bc) {
        if (const BuiltinBC* builtin = std::get_if<BuiltinBC>(&bc)) {
            switch (*builtin) {
                case BuiltinBC::none:       return nullptr;
                case BuiltinBC::periodic:   return apply_periodic_bc;
                case BuiltinBC::outflow:    return apply_outflow_bc;
                case BuiltinBC::reflective: return apply_reflective_bc;
            }
        }
        if (std::holds_alternative<DirichletBC>(bc)) {return apply_dirichlet_bc;}
        return std::get<PatchBC>(bc);
    }
}

const xyzCoord BC_Context::get_cell_center() const {
    switch (meshparams.ndim()) {
        case 1: return {slab.x_centers()[cell.i]};
        case 2: return {slab.x_centers()[cell.i], slab.y_centers()[cell.j]};
        case 3: return {slab.x_centers()[cell.i], slab.y_centers()[cell.j], slab.z_centers()[cell.k]};
        default: throw std::invalid_argument("meshparams must be 1D, 2D, or 3D.");
    }
}

void apply_periodic_bc(Array& upad, const BC_Context& context) {
    const std::size_t& ng = context.nghost;
    const Direction& direction = context.direction;
    const ijkCoord outer = context.cell;
    ijkCoord inner;
    if (context.side == Boundary::lower) {
        inner = {
            direction == Direction::x ? upad.get_nx() - 2 * ng + outer.i : outer.i,
            direction == Direction::y ? upad.get_ny() - 2 * ng + outer.j : outer.j,
            direction == Direction::z ? upad.get_nz() - 2 * ng + outer.k : outer.k,
        };
    } else {
        inner = {
            direction == Direction::x ? outer.i - (upad.get_nx() - ng) : outer.i,
            direction == Direction::y ? outer.j - (upad.get_ny() - ng) : outer.j,
            direction == Direction::z ? outer.k - (upad.get_nz() - ng) : outer.k,
        };
    }
    for (std::size_t v = 0; v < 5; v++) {
        upad(v, outer.i, outer.j, outer.k) = upad(v, inner.i, inner.j, inner.k);
    }
}

void apply_outflow_bc(Array& upad, const BC_Context& context) {
    const Direction& direction = context.direction;
    const ijkCoord outer = context.cell;
    ijkCoord inner;
    if (context.side == Boundary::lower) {
        inner = {
            direction == Direction::x ? context.nghost : outer.i,
            direction == Direction::y ? context.nghost : outer.j,
            direction == Direction::z ? context.nghost : outer.k,
        };
    } else {
        inner = {
            direction == Direction::x ? upad.get_nx() - 2 * context.nghost : outer.i,
            direction == Direction::y ? upad.get_ny() - 2 * context.nghost : outer.j,
            direction == Direction::z ? upad.get_nz() - 2 * context.nghost : outer.k,
        };
    }
    for (std::size_t v = 0; v < 5; v++) {
        upad(v, outer.i, outer.j, outer.k) = upad(v, inner.i, inner.j, inner.k);
    }
}

void apply_reflective_bc(Array& upad, const BC_Context& context) {
    const Direction& direction = context.direction;
    const ijkCoord outer = context.cell;
    ijkCoord inner;
    if (context.side == Boundary::lower) {
        inner = {
            direction == Direction::x ? context.nghost : outer.i,
            direction == Direction::y ? context.nghost : outer.j,
            direction == Direction::z ? context.nghost : outer.k,
        };
    } else {
        inner = {
            direction == Direction::x ? upad.get_nx() - 2 * context.nghost : outer.i,
            direction == Direction::y ? upad.get_ny() - 2 * context.nghost : outer.j,
            direction == Direction::z ? upad.get_nz() - 2 * context.nghost : outer.k,
        };
    }
    for (std::size_t v = 0; v < 5; v++) {
        upad(v, outer.i, outer.j, outer.k) = upad(v, inner.i, inner.j, inner.k);
    }
    switch (direction) {
        case Direction::x: upad(cons::mx, outer.i, outer.j, outer.k) *= Real{-1}; break;
        case Direction::y: upad(cons::my, outer.i, outer.j, outer.k) *= Real{-1}; break;
        case Direction::z: upad(cons::mz, outer.i, outer.j, outer.k) *= Real{-1}; break;
        default: throw std::invalid_argument("invalid direction.");
    }
}

void apply_dirichlet_bc(Array& u, const BC_Context& context) {
    const DirichletBC g = std::get<DirichletBC>(context.bc);
    const std::function<Primitives(const xyzCoord&)> f = [g, &context](const xyzCoord& x) {
        return g(x, context.t);
    };
    const UniformMeshParams& meshparams = context.meshparams;
    const UniformMesh& mesh = context.slab;
    const ijkCoord i = context.cell;
    const xyzCoord x = context.get_cell_center();
    Conservatives cell;
    switch (meshparams.ndim()) {
        case 1:
            cell = compute_1d_conservative_average(f, context.p, x, meshparams.hx(), context.hydroparams);
            break;
        case 2:
            cell = compute_2d_conservative_average(f, context.p, x, meshparams, context.hydroparams);
            break;
        case 3:
            cell = compute_3d_conservative_average(f, context.p, x, meshparams, context.hydroparams);
            break;
        default:
            throw std::invalid_argument("Dirichlet BC requires a 1D, 2D or 3D mesh");
    }
    u(cons::rho, i.i, i.j, i.k) = cell.rho;
    u(cons::mx, i.i, i.j, i.k) = cell.m1;
    u(cons::my, i.i, i.j, i.k) = cell.m2;
    u(cons::mz, i.i, i.j, i.k) = cell.m3;
    u(cons::E, i.i, i.j, i.k) = cell.E;
}

bool BoundaryConditions::x_periodic() const {return is_builtin(x_lower, BuiltinBC::periodic);}
bool BoundaryConditions::y_periodic() const {return is_builtin(y_lower, BuiltinBC::periodic);}
bool BoundaryConditions::z_periodic() const {return is_builtin(z_lower, BuiltinBC::periodic);}

BoundaryConditions bc_from_params(
    const BC_Params& bcparams, 
    const UniformMeshParams& meshparams, 
    const SlabUniformMeshes& slabmeshes
) {
    const std::size_t ndim = meshparams.ndim();
    return {
        .nghost = bcparams.nghost,
        .x_lower = get_boundary_condition(bcparams.x_lower),
        .x_upper = get_boundary_condition(bcparams.x_upper),
        .y_lower = ndim >= 2 ? get_boundary_condition(bcparams.y_lower) : BuiltinBC::none,
        .y_upper = ndim >= 2 ? get_boundary_condition(bcparams.y_upper) : BuiltinBC::none,
        .z_lower = ndim == 3 ? get_boundary_condition(bcparams.z_lower) : BuiltinBC::none,
        .z_upper = ndim == 3 ? get_boundary_condition(bcparams.z_upper) : BuiltinBC::none,
        .slabmeshes = slabmeshes
    };
}

Array get_padded_u(const Array& u, std::size_t nghost, std::size_t ndim) {
    return Array(u.get_nvars(), u.get_nx() + 2 * nghost,
                 u.get_ny() + (ndim >= 2 ? 2 * nghost : 0),
                 u.get_nz() + (ndim == 3 ? 2 * nghost : 0));
}

void apply_bc(
    const Array& u, 
    Array& upad, 
    const BoundaryConditions& bc, 
    const UniformMeshParams& meshparams,
    std::size_t p,
    const HydroParams& hydroparams,
    Real t
) {
    const std::size_t ndim = meshparams.ndim();
    const std::size_t ngx = bc.nghost;
    const std::size_t ngy = ndim >= 2 ? bc.nghost : 0;
    const std::size_t ngz = ndim == 3 ? bc.nghost : 0;
    if (u.get_nx() != meshparams.nx || u.get_ny() != meshparams.ny || u.get_nz() != meshparams.nz ||
        upad.get_nx() != meshparams.nx + 2 * ngx || upad.get_ny() != meshparams.ny + 2 * ngy ||
        upad.get_nz() != meshparams.nz + 2 * ngz || upad.get_nvars() != u.get_nvars()) {
        throw std::invalid_argument("boundary array dimensions do not match the mesh and ghost depth");
    }
    
    ijkCoord dummyi{0, 0, 0};
    BC_Context xlower_context{
        Direction::x,
        Boundary::lower,
        dummyi,
        bc.nghost,
        bc.slabmeshes.x0,
        meshparams,
        p,
        hydroparams,
        t,
        bc.x_lower
    };
    BC_Context xupper_context{
        Direction::x,
        Boundary::upper,
        dummyi,
        bc.nghost,
        bc.slabmeshes.x1,
        meshparams,
        p,
        hydroparams,
        t,
        bc.x_upper
    };
    PatchBC lower_applier = cell_applier(xlower_context.bc);
    PatchBC upper_applier = cell_applier(xupper_context.bc);
    for (std::size_t j = ngy; j < meshparams.ny + ngy; ++j) {
        for (std::size_t k = ngz; k < meshparams.nz + ngz; ++k) {
            for (std::size_t i = 0; i < ngx; ++i) {
                xlower_context.cell = {i, j, k};
                lower_applier(upad, xlower_context);
            }
            for (std::size_t i = meshparams.nx + ngx; i < meshparams.nx + 2*ngx; ++i) {
                xupper_context.cell = {i, j, k};
                upper_applier(upad, xupper_context);
            }
        }
    }

    if (ndim == 1) {return;}

    BC_Context ylower_context{
        Direction::y,
        Boundary::lower,
        dummyi,
        bc.nghost,
        bc.slabmeshes.y0,
        meshparams,
        p,
        hydroparams,
        t,
        bc.y_lower
    };
    BC_Context yupper_context{
        Direction::y,
        Boundary::upper,
        dummyi,
        bc.nghost,
        bc.slabmeshes.y1,
        meshparams,
        p,
        hydroparams,
        t,
        bc.y_upper
    };
    lower_applier = cell_applier(ylower_context.bc);
    upper_applier = cell_applier(yupper_context.bc);
    for (std::size_t i = 0; i < meshparams.nx + 2*ngx; ++i) {
        for (std::size_t k = ngz; k < meshparams.nz + ngz; ++k) {
            for (std::size_t j = 0; j < ngy; ++j) {
                xlower_context.cell = {i, j, k};
                lower_applier(upad, xlower_context);
            }
            for (std::size_t j = meshparams.ny + ngy; j < meshparams.ny + 2*ngy; ++j) {
                xupper_context.cell = {i, j, k};
                upper_applier(upad, xupper_context);
            }
        }
    }

    if (ndim == 2) {return;}

    BC_Context zlower_context{
        Direction::z,
        Boundary::lower,
        dummyi,
        bc.nghost,
        bc.slabmeshes.z0,
        meshparams,
        p,
        hydroparams,
        t,
        bc.z_lower
    };
    BC_Context zupper_context{
        Direction::z,
        Boundary::upper,
        dummyi,
        bc.nghost,
        bc.slabmeshes.z1,
        meshparams,
        p,
        hydroparams,
        t,
        bc.z_upper
    };
    lower_applier = cell_applier(zlower_context.bc);
    upper_applier = cell_applier(zupper_context.bc);
    for (std::size_t i = 0; i < meshparams.nx + 2*ngx; ++i) {
        for (std::size_t j = 0; j < meshparams.ny + 2*ngy; ++j) {
            for (std::size_t k = 0; k < ngz; ++k) {
                zlower_context.cell = {i, j, k};
                lower_applier(upad, zlower_context);
            }
            for (std::size_t k = meshparams.nz + ngz; k < meshparams.nz + 2*ngz; ++k) {
                zupper_context.cell = {i, j, k};
                upper_applier(upad, zupper_context);
            }
        }
    }
}
