#pragma once

#include <cstddef>
#include "array.hpp"
#include "common.hpp"

enum class SlopeLimiter {none, minmod, moncen, pp2d};

Real compute_1d_MUSCL_slope(const Real& ul, const Real& uc, const Real& ur, SlopeLimiter limiter);
void compute_PP2D_slopes(const Array& w, std::size_t v, std::size_t i, std::size_t j, Real& sx, Real& sy);
