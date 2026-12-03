#pragma once

#include "common.hpp"

enum class SlopeLimiter {none, minmod, moncen};

Real compute_1d_MUSCL_slope(const Real& ul, const Real& uc, const Real& ur, SlopeLimiter limiter);