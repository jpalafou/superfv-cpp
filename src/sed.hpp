#pragma once

#include "boundary_conditions.hpp"
#include "common.hpp"
#include "utils.hpp"

Real compute_alpha(Real& ul2, Real& ul1, Real& uc0, Real& ur1, Real& ur2);

Array compute_alpha_array(const Array& upad, std::size_t nghost, std::size_t ndim);

Real compute_alpha_neighbor_min(
    const Array& alpha,
    const vijkCoord& coord,
    const BC_Params& bcparams,
    bool include_corners,
    std::size_t ndim
);