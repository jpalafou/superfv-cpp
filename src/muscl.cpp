#include "muscl.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

#include "common.hpp"

Real get_sign(const Real& x) {return x < Real{0} ? -1 : 1;}

Real minmod(const Real& dlft, const Real& drgt) {
    Real dslp = get_sign(dlft) * std::min(std::abs(dlft), std::abs(drgt));
    return dlft * drgt <= Real{0} ? 0 : dslp;
}

Real moncen(const Real& dlft, const Real& dcen, const Real& drgt) {
    Real dslp = get_sign(dcen) * std::min(std::min(2 * std::abs(dlft), 2 * std::abs(drgt)), std::abs(dcen));
    return dlft * drgt <= Real{0} ? 0 : dslp;
}

Real compute_1d_MUSCL_slope(const Real& ul, const Real& uc, const Real& ur, SlopeLimiter limiter) {
    Real dlft = uc - ul;
    Real drgt = ur - uc;
    Real dcen = Real{0.5} * (dlft + drgt);
    switch (limiter) {
        case SlopeLimiter::none:
            return dcen;
        case SlopeLimiter::minmod:
            return minmod(dlft, drgt);
        case SlopeLimiter::moncen:
            return moncen(dlft, dcen, drgt);
        default:
            throw std::invalid_argument("invalid MUSCL slope limiter.");
    }
}