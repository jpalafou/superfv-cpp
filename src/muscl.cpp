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

void compute_PP2D_slopes(const Array& w, std::size_t v, std::size_t i, std::size_t j, Real& sx, Real& sy) {
    const Real wc = w(v, i, j);
    sx = Real{0.5} * (w(v, i+1, j) - w(v, i-1, j));
    sy = Real{0.5} * (w(v, i, j+1) - w(v, i, j-1));
    const Real magnitude = std::abs(sx) + std::abs(sy);
    if (magnitude == 0) {return;}

    // Limit both slopes together using the eight surrounding cells.
    constexpr Real eps = 1e-20;
    Real vmin = -eps, vmax = eps;
    for (std::size_t ii = i - 1; ii <= i + 1; ++ii) {
        for (std::size_t jj = j - 1; jj <= j + 1; ++jj) {
            const Real dw = w(v, ii, jj) - wc;
            vmin = std::min(vmin, dw);
            vmax = std::max(vmax, dw);
        }
    }
    const Real theta = std::min(Real{1}, 2 * std::min(-vmin, vmax) / magnitude);
    sx *= theta;
    sy *= theta;
}
