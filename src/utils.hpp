#pragma once
#include <cstddef>
#include <tuple>
#include <vector>
#include "common.hpp"

struct ijkCoord{std::size_t i, j, k;};
struct vijkCoord{std::size_t v, i, j, k;};
struct xyzCoord{Real x, y = 0, z = 0;};

   ijkCoord index1dto3d(    std::size_t  idx, std::size_t ny, std::size_t nz);
std::size_t index3dto1d(const  ijkCoord idxs, std::size_t ny, std::size_t nz);
  vijkCoord index1dto4d(    std::size_t  idx, std::size_t nx, std::size_t ny, std::size_t nz);
std::size_t index4dto1d(const vijkCoord idxs, std::size_t nx, std::size_t ny, std::size_t nz);

std::vector<Real> linspace(Real lower, Real upper, std::size_t n);
