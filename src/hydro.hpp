#pragma once

#include <cstddef>

#include "array.hpp"
#include "common.hpp"

namespace prim {inline constexpr std::size_t rho = 0, vx = 1, vy = 2, vz = 3, P = 4;}
namespace cons {inline constexpr std::size_t rho = 0, mx = 1, my = 2, mz = 3, E = 4;}

enum class RiemannSolver {LLF, HLLC};

struct HydroParams {
    const Real gamma, cfl, rho_min, P_min;
    const RiemannSolver riemann_solver = RiemannSolver::LLF;
};

struct    Primitives {Real rho, v1, v2, v3, P;};
struct Conservatives {Real rho, m1, m2, m3, E;};

Real            prim_to_cs(const Primitives& w,    Real gamma);
Primitives    cons_to_prim(const Conservatives& u, Real gamma);
Conservatives prim_to_cons(const Primitives& w,    Real gamma);
Conservatives prim_to_flux(const Primitives& w,    Real gamma);

void cons_to_prim_array(const Array& u, Array& w,  Real gamma);
