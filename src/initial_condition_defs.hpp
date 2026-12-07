#pragma once
#include <cstddef>
#include <vector>
#include "hydro.hpp"

enum Setup {SINUS, SQUARE};

Primitives sinus(Real x, Real y, Real z, std::size_t ndim, const std::vector<Real>& params);
Primitives square(Real x, Real y, Real z, std::size_t ndim, const std::vector<Real>& params);
Primitives ic_func(Real x, Real y, Real z, std::size_t ndim, const std::vector<Real>& params, Setup setup);