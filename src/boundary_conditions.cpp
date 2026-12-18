#include "boundary_conditions.hpp"

#include <array>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <variant>

#include "array.hpp"
#include "boundary_condition_defs.hpp"
#include "common.hpp"
#include "hydro.hpp"
#include "mesh.hpp"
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
                case BuiltinBC::none:       return [](Array&, const BC_Context&) {};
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
    ijkCoord local = cell;
    if (side == Boundary::upper) {
        switch (direction) {
            case Direction::x: local.i -= meshparams.nx + nghost; break;
            case Direction::y: local.j -= meshparams.ny + nghost; break;
            case Direction::z: local.k -= meshparams.nz + nghost; break;
        }
    }
    switch (meshparams.ndim()) {
        case 1: return {slab.x_centers()[local.i]};
        case 2: return {slab.x_centers()[local.i], slab.y_centers()[local.j]};
        case 3: return {slab.x_centers()[local.i], slab.y_centers()[local.j], slab.z_centers()[local.k]};
        default: throw std::invalid_argument("meshparams must be 1D, 2D, or 3D.");
    }
}

void apply_periodic_bc(Array& upad, const BC_Context& context) {
    const std::size_t ng = context.nghost;
    const ijkCoord outer = context.cell;
    const std::size_t sizes[] = {context.meshparams.nx, context.meshparams.ny, context.meshparams.nz};
    const std::size_t n = sizes[context.direction];
    std::array<std::size_t, 3> src{outer.i, outer.j, outer.k};
    std::size_t& index = src[context.direction];
    index = context.side == Boundary::lower ? ng + n - 1 - (ng - 1 - index) % n : ng + (index - ng) % n;
    const ijkCoord inner{src[0], src[1], src[2]};
    for (std::size_t v = 0; v < upad.get_nvars(); v++) {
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
            direction == Direction::x ? upad.get_nx() - context.nghost - 1 : outer.i,
            direction == Direction::y ? upad.get_ny() - context.nghost - 1 : outer.j,
            direction == Direction::z ? upad.get_nz() - context.nghost - 1 : outer.k,
        };
    }
    for (std::size_t v = 0; v < upad.get_nvars(); v++) {
        upad(v, outer.i, outer.j, outer.k) = upad(v, inner.i, inner.j, inner.k);
    }
}

void apply_reflective_bc(Array& upad, const BC_Context& context) {
    const Direction& direction = context.direction;
    const ijkCoord outer = context.cell;
    const std::size_t sizes[] = {context.meshparams.nx, context.meshparams.ny, context.meshparams.nz};
    const std::size_t n = sizes[direction];
    if (context.nghost > n) {throw std::invalid_argument("reflection needs one interior cell per ghost layer");}
    const std::size_t face = context.side == Boundary::lower ? context.nghost : context.nghost + n;
    std::array<std::size_t, 3> src{outer.i, outer.j, outer.k};
    src[direction] = 2 * face - 1 - src[direction];
    const ijkCoord inner{src[0], src[1], src[2]};
    for (std::size_t v = 0; v < upad.get_nvars(); v++) {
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

bool BoundaryConditions::x_periodic() const {return is_builtin(x_lower, BuiltinBC::periodic) && is_builtin(x_upper, BuiltinBC::periodic);}
bool BoundaryConditions::y_periodic() const {return is_builtin(y_lower, BuiltinBC::periodic) && is_builtin(y_upper, BuiltinBC::periodic);}
bool BoundaryConditions::z_periodic() const {return is_builtin(z_lower, BuiltinBC::periodic) && is_builtin(z_upper, BuiltinBC::periodic);}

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
    if (ndim < 1 || ndim > 3) {throw std::invalid_argument("ndim must be 1, 2 or 3");}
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
    
    for (std::size_t v = 0; v < u.get_nvars(); ++v) {
        for (std::size_t i = 0; i < meshparams.nx; ++i) {
            for (std::size_t j = 0; j < meshparams.ny; ++j) {
                for (std::size_t k = 0; k < meshparams.nz; ++k) {
                    upad(v, i + ngx, j + ngy, k + ngz) = u(v, i, j, k);
                }
            }
        }
    }
    BC_Context xlower_context{
        Direction::x,
        Boundary::lower,
        {},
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
        {},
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
        {},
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
        {},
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
                ylower_context.cell = {i, j, k};
                lower_applier(upad, ylower_context);
            }
            for (std::size_t j = meshparams.ny + ngy; j < meshparams.ny + 2*ngy; ++j) {
                yupper_context.cell = {i, j, k};
                upper_applier(upad, yupper_context);
            }
        }
    }

    if (ndim == 2) {return;}

    BC_Context zlower_context{
        Direction::z,
        Boundary::lower,
        {},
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
        {},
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
