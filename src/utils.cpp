#include "utils.hpp"

#include <cstddef>
#include <stdexcept>
#include <tuple>
#include <vector>
#include "common.hpp"

ijkCoord index1dto3d(std::size_t idx, std::size_t ny, std::size_t nz) {
    std::size_t t = idx;
    std::size_t k = t % nz; t /= nz;
    std::size_t j = t % ny; t /= ny;
    return {t, j, k};
}

std::size_t index3dto1d(const ijkCoord idxs, std::size_t ny, std::size_t nz) {
    const std::size_t& i = idxs.i;
    const std::size_t& j = idxs.j;
    const std::size_t& k = idxs.k;
    const std::size_t &i = idxs.i, &j = idxs.j, &k = idxs.k;
    return (i * ny * nz) + (j * nz) + k;
}

vijkCoord index1dto4d(std::size_t idx, std::size_t nx, std::size_t ny, std::size_t nz) {
    std::size_t t = idx;
    std::size_t k = t % nz; t /= nz;
    std::size_t j = t % ny; t /= ny;
    std::size_t i = t % nx; t /= nx;
    return {t, i, j, k};
}

std::size_t index4dto1d(const vijkCoord idxs, std::size_t nx, std::size_t ny, std::size_t nz) {
    const std::size_t& v = idxs.v;
    const std::size_t& i = idxs.i;
    const std::size_t& j = idxs.j;
    const std::size_t& k = idxs.k;
    return (v * nx * ny * nz) + (i * ny * nz) + (j * nz) + k;
}

std::vector<Real> linspace(Real lower, Real upper, std::size_t n){
    std::vector<Real> out;
    if (n < 2) {throw std::invalid_argument("n must be greater than 1.");}
    Real h = (upper - lower) / (n - 1);
    for(std::size_t i = 0; i < n - 1; ++i) {
        out.push_back(lower + h * i);
    }
    out.push_back(upper);
    return out;
}
