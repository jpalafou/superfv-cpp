#pragma once
#include <cstddef>
#include "array.hpp"

enum Direction {x, y, z};
enum Boundary {lower, upper};
enum BC {none, periodic, outflow};

struct BC_Params{
    const std::size_t nghost;
    const BC x_lower;
    const BC x_upper;
    const BC y_lower = BC::none;
    const BC y_upper = BC::none;
    const BC z_lower = BC::none;
    const BC z_upper = BC::none;
    bool x_periodic() const;
    bool y_periodic() const;
    bool z_periodic() const;
};

Array get_padded_u(const Array& u, std::size_t nghost, const std::size_t ndim);

void apply_bc(const Array& u, Array& ubc, const BC_Params& params, const std::size_t ndim);
