#include "schemes.hpp"

#include <cstddef>
#include <stdexcept>
#include <vector>

#include "common.hpp"
#include "muscl.hpp"

namespace {
    std::vector<BaseScheme> make_fallback_schemes(std::size_t p, FallbackCascade cascade, SlopeLimiter limiter, std::size_t nrev) {
        if (nrev == 0) {return {};}
        if (p < 1 && cascade != FallbackCascade::none) {throw std::invalid_argument("need p > 0 for fallback cascade.");}
        std::vector<BaseScheme> out;
        switch (cascade) {
            case FallbackCascade::none:
                break;
            case FallbackCascade::full: {
                for (std::size_t degree = p; degree > 0; --degree) {out.emplace_back(degree - 1);}
                break;
            }
            case FallbackCascade::MUSCL:
                out.emplace_back(limiter);
                break;
            case FallbackCascade::MUSCL0:
                out.emplace_back(limiter);
                out.emplace_back(0);
                break;
            default:
                throw std::invalid_argument("unknown fallback cascade");
                break;
        }
        if (nrev < out.size()) {throw std::invalid_argument("fewer revisions than fallback schemes.");}
        return out;
    }
}

BaseScheme::BaseScheme(  std::size_t degree) : p(degree), MUSCL_limiter(SlopeLimiter::none) {}
BaseScheme::BaseScheme(SlopeLimiter limiter) : p(     1), MUSCL_limiter(           limiter) {}
BaseScheme::BaseScheme(std::size_t degree, SlopeLimiter limiter) : p(degree), MUSCL_limiter(limiter) {}
bool BaseScheme::is_MUSCL() const {return p == 1 && MUSCL_limiter != SlopeLimiter::none;}

MOOD_Scheme::MOOD_Scheme(std::size_t base_degree, SlopeLimiter limiter) : 
    BaseScheme(base_degree, limiter),
    nrev(0),
    fallback_schemes({}),
    tol(0.0),
    numerical_admissibility_detection(false),
    physical_admissibility_detection( false),
    smooth_extrema_detection(         false)
{}
MOOD_Scheme::MOOD_Scheme(
    std::size_t base_degree, 
    std::size_t max_revs, 
    FallbackCascade cascade, 
    SlopeLimiter limiter,
    Real tolerance,
    bool use_NAD,
    bool use_PAD,
    bool use_SED,
    bool include_corners
) :
    BaseScheme(base_degree),
    nrev(max_revs),
    fallback_schemes(make_fallback_schemes(base_degree, cascade, limiter, max_revs)),
    tol(tolerance),
    numerical_admissibility_detection(use_NAD),
    physical_admissibility_detection( use_PAD),
    smooth_extrema_detection(         use_SED),
    include_corners(include_corners)
{}

bool MOOD_Scheme::is_MUSCL() const {return BaseScheme::is_MUSCL() && nrev == 0;}
