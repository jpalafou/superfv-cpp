#pragma once

#include "array.hpp"
#include "common.hpp"

struct SolverParams;
struct BoundaryConditions;

enum Integrator {forward_euler, ssprk2, ssprk3, rk4, hancock};

void update_unew(const Array& uold, const Array& dudt, Array& unew, Real dt);

void take_step(const Array& uold, Array& unew, Array& f, Array& g, Array& h, const SolverParams& params, const BoundaryConditions& bc, Real t, Real dt);