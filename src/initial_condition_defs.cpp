#include "initial_condition_defs.hpp"

#include <cmath>
#include <numbers>
#include <stdexcept>
#include <string>
#include <string_view>

#include "boundary_condition_defs.hpp"
#include "common.hpp"
#include "hydro.hpp"
#include "utils.hpp"

Real sinus(const xyzCoord& x) {
    const Real wave = std::sin(Real{2} * std::numbers::pi_v<Real> * x.x);
    return Real{0.5} * wave + Real{0.5};
}

// 5-variable hydro ICs

Primitives sinus_1d(const xyzCoord& x) {
    return {Real{1} + sinus(x), 1, 0, 0, 1};
}

Primitives square_1d(const xyzCoord& x) {
    const Real rho = x.x > 0.25 && x.x < 0.75 ? Real{2} : Real{1};
    return {rho, 1, 0, 0, 1};
}

Primitives square_2d(const xyzCoord& x) {
    const bool inside = x.x > 0.25 && x.x < 0.75 && x.y > 0.25 && x.y < 0.75;
    return {inside ? Real{2} : Real{1}, 2, 1, 0, 1};
}

Primitives sod_shock_tube_1d(const xyzCoord& x) {
    if (x.x < 0.5) {return {1, 0, 0, 0, 1};}
    return {0.125, 0, 0, 0, 0.1};
}

Primitives sedov_3d(const xyzCoord& x) {
    // The blast pressure assumes gamma = 1.4.
    constexpr Real gamma = 1.4;
    constexpr Real h = Real{1} / 64;
    const bool inside = std::abs(x.x) < h && std::abs(x.y) < h && std::abs(x.z) < h;
    const Real P = inside ? (gamma - 1) / (8 * h * h * h) : Real{1e-5};
    return {1, 0, 0, 0, P};
}

Primitives your_ic(const xyzCoord& x) {
    // Define your IC here!
    return {0, 0, 0, 0, 0};
}

// passive variable ICs (returns scalar)

Real uniform(const xyzCoord&) {return 1.0;}
Real left_half(const xyzCoord& x) {return x.x < 0.5 ? Real{1} : Real{0};}
Real sphere(const xyzCoord& x) {
    const Real dx = x.x - 0.5, dy = x.y - 0.5, dz = x.z - 0.5;
    return dx * dx + dy * dy + dz * dz < 0.25 * 0.25 ? Real{1} : Real{0};
}
Real gaussian(const xyzCoord& x) {
    const Real dx = x.x - Real{0.5};
    return std::exp(-Real{100} * dx * dx);
}
Real your_passive_ic(const xyzCoord& x) {return uniform(x);}

InitialCondition get_initial_condition(std::string_view name) {
    if (name == "sinus") {return sinus_1d;}
    if (name == "square") {return square_1d;}
    if (name == "square_2d") {return square_2d;}
    if (name == "double_mach_reflection") {return [](const xyzCoord& x) {return double_mach_top(x, 0);};}
    if (name == "sedov_3d") {return sedov_3d;}
    if (name == "sod") {return sod_shock_tube_1d;}
    if (name == "your_ic") {return your_ic;}
    throw std::invalid_argument("unknown initial condition: " + std::string(name));
}

PassiveIC get_passive_ic(std::string_view name) {
    if (name == "sinus") {return sinus;}
    if (name == "uniform") {return uniform;}
    if (name == "left_half") {return left_half;}
    if (name == "sphere") {return sphere;}
    if (name == "gaussian") {return gaussian;}
    if (name == "your_passive_ic") {return your_passive_ic;}
    throw std::invalid_argument("unknown passive initial condition: " + std::string(name));
}