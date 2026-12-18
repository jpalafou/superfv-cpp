#include "boundary_condition_defs.hpp"

#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string>
#include <string_view>

#include "array.hpp"
#include "boundary_conditions.hpp"
#include "common.hpp"
#include "hydro.hpp"
#include "utils.hpp"

Primitives double_mach_inflow(const xyzCoord&, Real) {
    return {8, Real{8.25} * std::cos(std::numbers::pi_v<Real> / Real{6}), -4.125, 0, 116.5};
}

Primitives double_mach_top(const xyzCoord& x, Real t) {
    constexpr Real theta = std::numbers::pi_v<Real> / 3;
    const Real shock_x = Real{1} / Real{6} + x.y / std::tan(theta) + Real{10} * t / std::sin(theta);
    if (x.x < shock_x) {return double_mach_inflow(x, t);}
    return {1.4, 0, 0, 0, 1};
}

void double_mach_bottom(Array& ubc, const BC_Context& context) {
    if (context.direction != Direction::y || context.side != Boundary::lower || context.meshparams.ndim() != 2) {
        throw std::invalid_argument("double_mach_bottom requires the lower y boundary of a 2D mesh");
    }
    const xyzCoord x = context.get_cell_center();
    if (x.x >= Real{1} / Real{6}) {
        apply_reflective_bc(ubc, context);
        return;
    }
    const Conservatives inflow = prim_to_cons(double_mach_inflow(x, context.t), context.hydroparams.gamma);
    const ijkCoord cell = context.cell;
    ubc(cons::rho, cell.i, cell.j) = inflow.rho;
    ubc(cons::mx, cell.i, cell.j) = inflow.m1;
    ubc(cons::my, cell.i, cell.j) = inflow.m2;
    ubc(cons::mz, cell.i, cell.j) = inflow.m3;
    ubc(cons::E, cell.i, cell.j) = inflow.E;
}

BoundaryCondition get_boundary_condition(std::string_view name) {
    if (name == "none") {return BuiltinBC::none;}
    if (name == "reflective") {return BuiltinBC::reflective;}
    if (name == "periodic") {return BuiltinBC::periodic;}
    if (name == "free" || name == "outflow") {return BuiltinBC::outflow;}
    if (name == "double_mach_inflow") {return double_mach_inflow;}
    if (name == "double_mach_top") {return double_mach_top;}
    if (name == "double_mach_bottom") {return double_mach_bottom;}
    throw std::invalid_argument("unknown boundary condition: " + std::string(name));
}
