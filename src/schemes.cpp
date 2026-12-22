#include "schemes.hpp"

#include <algorithm>
#include <cstddef>
#include <stdexcept>
#include <variant>
#include <vector>

#include "common.hpp"
#include "muscl.hpp"
#include "stencils.hpp"

std::vector<BaseScheme> make_fallback_schemes(
    std::size_t p,
    FallbackCascade cascade,
    SlopeLimiter limiter,
    std::size_t nrev
) {
    if (nrev == 0) {return {};}
    if (p < 1 && cascade != FallbackCascade::none) {throw std::invalid_argument("need p > 0 for fallback cascade.");}
    std::vector<BaseScheme> out;
    switch (cascade) {
        case FallbackCascade::none:
            break;
        case FallbackCascade::full: {
            for (std::size_t degree = p; degree > 0; --degree) {out.push_back(PolyScheme{degree - 1});}
            break;
        }
        case FallbackCascade::MUSCL:
            out.push_back(MUSCL_Scheme{limiter});
            break;
        case FallbackCascade::MUSCL0:
            out.push_back(MUSCL_Scheme{limiter});
            out.push_back(PolyScheme{0});
            break;
        default:
            throw std::invalid_argument("unknown fallback cascade");
    }
    if (nrev < out.size()) {throw std::invalid_argument("fewer revisions than fallback schemes.");}
    return out;
}

BaseScheme get_base_scheme(const PrimaryScheme& scheme) {
    if (const PolyScheme* poly = std::get_if<PolyScheme>(&scheme)) {return *poly;}
    if (const MUSCL_Scheme* muscl = std::get_if<MUSCL_Scheme>(&scheme)) {return *muscl;}
    return std::get<MOOD_Scheme>(scheme).primary;
}

std::size_t get_degree(const PrimaryScheme& scheme) {
    return std::visit([](const auto& base) {return base.p;}, get_base_scheme(scheme));
}

std::size_t compute_nghost(const PrimaryScheme& scheme, std::size_t ndim) {
    const auto flux_depth = [ndim](const BaseScheme& base) -> std::size_t {
        // The slope of the first exterior cell needs its outer neighbor.
        if (std::holds_alternative<MUSCL_Scheme>(base)) {return 2;}

        const std::size_t p = std::get<PolyScheme>(base).p;
        const Stencil& left = conservative_interpolation::get(Position::left, p);
        const std::size_t normal = left.left_reach() + 1;
        if (ndim == 1) {return normal;}

        // Center interpolation and flux integration use the same transverse axis.
        const Stencil& center = conservative_interpolation::get(Position::center, p);
        const Stencil& integral = transverse_integration::get(p);
        return std::max(normal, center.left_reach() + integral.left_reach());
    };

    std::size_t nghost = flux_depth(get_base_scheme(scheme));
    const MOOD_Scheme* mood = std::get_if<MOOD_Scheme>(&scheme);
    if (!mood || mood->nrev == 0) {return nghost;}

    for (const BaseScheme& fallback : mood->fallback_schemes) {
        nghost = std::max(nghost, flux_depth(fallback));
    }
    if (mood->numerical_admissibility_detection) {
        const std::size_t reach = mood->smooth_extrema_detection ? 2 : 1;
        nghost = std::max(nghost, reach);
    }
    return nghost;
}
