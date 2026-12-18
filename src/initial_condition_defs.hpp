#pragma once
#include <cstddef>
#include <vector>
#include "hydro.hpp"

enum Setup {SINUS, SQUARE, SOD};

Primitives sinus(Real x, Real y, Real z, std::size_t ndim, const std::vector<Real>& params);
Primitives square(Real x, Real y, Real z, std::size_t ndim, const std::vector<Real>& params);
Primitives sod_shock_tube_1d(Real x, std::size_t ndim);
Primitives ic_func(Real x, Real y, Real z, std::size_t ndim, const std::vector<Real>& params, Setup setup);
