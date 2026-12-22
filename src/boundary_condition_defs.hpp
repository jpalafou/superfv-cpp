#pragma once

#include <string_view>
#include <variant>

#include "array.hpp"
#include "common.hpp"
#include "hydro.hpp"
#include "utils.hpp"

struct BC_Context;
enum class BuiltinBC {none, periodic, outflow, reflective};
using DirichletBC = Primitives (*)(const xyzCoord&, Real t);
using PatchBC = void (*)(Array&, const BC_Context&);
using BoundaryCondition = std::variant<BuiltinBC, DirichletBC, PatchBC>;

Primitives double_mach_top(const xyzCoord& x, Real t);
BoundaryCondition get_boundary_condition(std::string_view name);
