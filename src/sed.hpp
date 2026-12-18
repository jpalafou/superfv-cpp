#pragma once

#include <cstddef>

#include "array.hpp"
#include "boundary_conditions.hpp"
#include "common.hpp"
#include "utils.hpp"

Real compute_alpha(
    const Real& ul2, 
    const Real& ul1, 
    const Real& uc0, 
    const Real& ur1, 
    const Real& ur2
);

Array compute_alpha_array(const Array& upad, std::size_t nghost, std::size_t ndim);

Real compute_alpha_neighbor_min(
    const Array& alpha,
    const vijkCoord& coord,
    const BoundaryConditions& bc,
    bool include_corners,
    std::size_t ndim
);