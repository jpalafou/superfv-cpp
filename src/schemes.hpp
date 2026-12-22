#pragma once

#include <cstddef>
#include <variant>
#include <vector>

#include "common.hpp"
#include "muscl.hpp"

enum class FallbackCascade {none, full, MUSCL, MUSCL0};

struct PolyScheme {
    const std::size_t p;
};

struct MUSCL_Scheme {
    static constexpr std::size_t p = 1;
    const SlopeLimiter limiter;
};

using BaseScheme = std::variant<PolyScheme, MUSCL_Scheme>;

struct MOOD_Scheme {
    const PolyScheme primary;
    const std::vector<BaseScheme> fallback_schemes;
    const std::size_t nrev;
    const Real tol;
    const bool numerical_admissibility_detection;
    const bool physical_admissibility_detection;
    const bool smooth_extrema_detection;
    const bool include_corners;
};

using PrimaryScheme = std::variant<PolyScheme, MUSCL_Scheme, MOOD_Scheme>;

std::vector<BaseScheme> make_fallback_schemes(
    std::size_t p,
    FallbackCascade cascade,
    SlopeLimiter limiter,
    std::size_t nrev
);
BaseScheme get_base_scheme(const PrimaryScheme& scheme);
std::size_t get_degree(const PrimaryScheme& scheme);
std::size_t compute_nghost(const PrimaryScheme& scheme, std::size_t ndim);
