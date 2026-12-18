#include <cmath>
#include <numbers>
#include <stdexcept>
#include "common.hpp"
#include "initial_condition_defs.hpp"

void validate_params(const std::vector<Real>& params, size_t n) {
    if (!params.empty() && params.size() != n) {throw std::invalid_argument("params must be empty or have correct length.");}
}

Primitives sinus(Real x, Real y, Real z, size_t ndim, const std::vector<Real>& params) {
    validate_params(params, 6);
    Real rho_max, rho_min, uniform_vx, uniform_vy, uniform_vz, uniform_P;
    if (params.empty()) {
        rho_max    = 2.0;
        rho_min    = 1.0;
        uniform_vx = 1.0;
        uniform_vy = 0.0;
        uniform_vz = 0.0;
        uniform_P  = 1.0;
    } else {
        rho_max    = params[0];
        rho_min    = params[1];
        uniform_vx = params[2];
        uniform_vy = params[3];
        uniform_vz = params[4];
        uniform_P  = params[5];
    }
    Real r;
    if      (ndim == 1) {r = x;}
    else if (ndim == 2) {r = x + y;}
    else                {r = x + y + z;}
    const Real rho = rho_min + (rho_max - rho_min) * (Real{0.5} * std::sin(Real{2} * Real{std::numbers::pi} * r) + Real{0.5});
    return {rho, uniform_vx, uniform_vy, uniform_vz, uniform_P};
}

Primitives square(Real x, Real y, Real z, size_t ndim, const std::vector<Real>& params) {
    validate_params(params, 6);
    Real rho_max, rho_min, uniform_vx, uniform_vy, uniform_vz, uniform_P;
    if (params.empty()) {
        rho_max    = 2.0;
        rho_min    = 1.0;
        uniform_vx = 1.0;
        uniform_vy = 0.0;
        uniform_vz = 0.0;
        uniform_P  = 1.0;
    } else {
        rho_max    = params[0];
        rho_min    = params[1];
        uniform_vx = params[2];
        uniform_vy = params[3];
        uniform_vz = params[4];
        uniform_P  = params[5];
    }
    const bool inside_x = x > 0.25 && x < 0.75;
    const bool inside_y = ndim < 2 || (y > 0.25 && y < 0.75);
    const bool inside_z = ndim != 3 || (z > 0.25 && z < 0.75);
    const Real rho = inside_x && inside_y && inside_z ? rho_max : rho_min;
    return {rho, uniform_vx, uniform_vy, uniform_vz, uniform_P};
}

Primitives sod_shock_tube_1d(Real x, std::size_t ndim) {
    if (ndim != 1) {throw std::invalid_argument("Sod shock tube requires a 1D mesh.");}
    if (x < 0.5) {return {1, 0, 0, 0, 1};}
    return {0.125, 0, 0, 0, 0.1};
}

Primitives ic_func(Real x, Real y, Real z, size_t ndim, const std::vector<Real>& params, Setup setup) {
    switch (setup) {
        case Setup::SINUS:
            return  sinus(x, y, z, ndim, params);
        case Setup::SOD:
            return sod_shock_tube_1d(x, ndim);
        case Setup::SQUARE:
            return square(x, y, z, ndim, params);
        default:
            throw std::invalid_argument("invalid Setup.");
    }
}
