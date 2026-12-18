#include <stdexcept>
#include "array.hpp"
#include "boundary_conditions.hpp"

namespace {
    void validate_periodic_bc(BC lower, BC upper) {
        if ((lower == BC::periodic && upper != BC::none) || upper == BC::periodic) {
            throw std::invalid_argument("periodic boundary conditions require (periodic, none).");
        }
    }
    bool is_periodic(BC lower, BC upper) {
        return lower == BC::periodic && upper == BC::none;
    }
}

bool BC_Params::x_periodic() const {return is_periodic(x_lower, x_upper);}
bool BC_Params::y_periodic() const {return is_periodic(y_lower, y_upper);}
bool BC_Params::z_periodic() const {return is_periodic(z_lower, z_upper);}

Array get_padded_u(const Array& u, size_t nghost, const std::size_t ndim){
    switch (ndim) {
        case 1:
            return Array(u.get_nvars(), u.get_nx() + 2 * nghost);
        case 2:
            return Array(u.get_nvars(), u.get_nx() + 2 * nghost, u.get_ny() + 2 * nghost);
        case 3:
            return Array(u.get_nvars(), u.get_nx() + 2 * nghost, u.get_ny() + 2 * nghost, u.get_nz() + 2 * nghost);
        default:
            throw std::invalid_argument("ndim must be 1, 2, or 3.");
    }
}

void copy_inner_1d(const Array& u, Array& ubc, size_t nghost) {
    for (size_t v = 0; v < u.get_nvars(); v++) {
        for (size_t i = 0; i < u.get_nx(); i++) {
            ubc(v, i + nghost) = u(v, i);
        }
    }
    return;
}

void copy_inner_2d(const Array& u, Array& ubc, size_t nghost) {
    for (size_t v = 0; v < u.get_nvars(); v++) {
        for (size_t i = 0; i < u.get_nx(); i++) {
            for (size_t j = 0; j < u.get_ny(); j++) {
                ubc(v, i + nghost, j + nghost) = u(v, i, j);
            }
        }
    }
    return;
}

void copy_inner_3d(const Array& u, Array& ubc, size_t nghost) {
    for (size_t v = 0; v < u.get_nvars(); v++) {
        for (size_t i = 0; i < u.get_nx(); i++) {
            for (size_t j = 0; j < u.get_ny(); j++) {
                for (size_t k = 0; k < u.get_nz(); k++) {
                    ubc(v, i + nghost, j + nghost, k + nghost) = u(v, i, j, k);
                }
            }
        }
    }
    return;
}

void periodic_bc_applier(Array& ubc, size_t nghost, Direction direction, size_t v, size_t i, size_t j, size_t k) {
    switch (direction) {
        case Direction::x:
            ubc(v, i, j, k) = ubc(v, ubc.get_nx() - 2 * nghost + i, j, k);
            ubc(v, ubc.get_nx() - nghost + i, j, k) = ubc(v, i + nghost, j, k);
            return;
        case Direction::y:
            ubc(v, i, j, k) = ubc(v, i, ubc.get_ny() - 2 * nghost + j, k);
            ubc(v, i, ubc.get_ny() - nghost + j, k) = ubc(v, i, j + nghost, k);
            return;
        case Direction::z:
            ubc(v, i, j, k) = ubc(v, i, j, ubc.get_nz() - 2 * nghost + k);
            ubc(v, i, j, ubc.get_nz() - nghost + k) = ubc(v, i, j, k + nghost);
    }
}

void outflow_bc_applier(Array& ubc, size_t nghost, Direction direction, Boundary boundary, size_t v, size_t i, size_t j, size_t k) {
    const bool lower = boundary == Boundary::lower;
    switch (direction) {
        case Direction::x:
            ubc(v, i, j, k) = ubc(v, lower ? nghost : ubc.get_nx() - nghost - 1, j, k);
            return;
        case Direction::y:
            ubc(v, i, j, k) = ubc(v, i, lower ? nghost : ubc.get_ny() - nghost - 1, k);
            return;
        case Direction::z:
            ubc(v, i, j, k) = ubc(v, i, j, lower ? nghost : ubc.get_nz() - nghost - 1);
            return;
    }
}

void bc_applier(Array& ubc, size_t nghost, Direction direction, Boundary boundary, size_t v, size_t i, size_t j, size_t k, BC bc) {
    switch (bc) {
        case BC::none:
            return;
        case BC::outflow:
            outflow_bc_applier(ubc, nghost, direction, boundary, v, i, j, k);
            return;
        case BC::periodic:
            periodic_bc_applier(ubc, nghost, direction, v, i, j, k);
            return;
        default:
            throw std::invalid_argument("invalid bc type.");
    }
}

// x  x  .  .  .  .  .  .  x  x

void apply_bc_1d(Array& ubc, size_t nghost, BC lower, BC upper) {
    for (size_t v = 0; v < ubc.get_nvars(); v++) {
        for (size_t i = 0; i < nghost; i++) {
            bc_applier(ubc, nghost, Direction::x, Boundary::lower, v, i, 0, 0, lower);
        }
        for (size_t i = ubc.get_nx() - nghost; i < ubc.get_nx(); i++) {
            bc_applier(ubc, nghost, Direction::x, Boundary::upper, v, i, 0, 0, upper);
        }
    }
}

// y  y  y  y  y  y  y  y  y  y
// y  y  y  y  y  y  y  y  y  y
// x  x  .  .  .  .  .  .  x  x
// x  x  .  .  .  .  .  .  x  x
// x  x  .  .  .  .  .  .  x  x
// x  x  .  .  .  .  .  .  x  x
// x  x  .  .  .  .  .  .  x  x
// x  x  .  .  .  .  .  .  x  x
// y  y  y  y  y  y  y  y  y  y
// y  y  y  y  y  y  y  y  y  y

void apply_bc_2d(Array& ubc, size_t nghost, BC x_lower, BC x_upper, BC y_lower, BC y_upper) {
    for (size_t v = 0; v < ubc.get_nvars(); v++) {
        for (size_t j = nghost; j < ubc.get_ny() - nghost; j++) {
            for (size_t i = 0; i < nghost; i++) {
                bc_applier(ubc, nghost, Direction::x, Boundary::lower, v, i, j, 0, x_lower);
            }
            for (size_t i = ubc.get_nx() - nghost; i < ubc.get_nx(); i++) {
                bc_applier(ubc, nghost, Direction::x, Boundary::upper, v, i, j, 0, x_upper);
            }
        }
        for (size_t i = 0; i < ubc.get_nx(); i++) {
            for (size_t j = 0; j < nghost; j++) {
                bc_applier(ubc, nghost, Direction::y, Boundary::lower, v, i, j, 0, y_lower);
            }
            for (size_t j = ubc.get_ny() - nghost; j < ubc.get_ny(); j++) {
                bc_applier(ubc, nghost, Direction::y, Boundary::upper, v, i, j, 0, y_upper);
            }
        }
    }
}

void apply_bc(const Array& u, Array& ubc, const BC_Params& params, const std::size_t ndim) {
    if (!has_same_ndim(u, ubc)) {throw std::invalid_argument("u and ubc must have matching ndim");}
    validate_periodic_bc(params.x_lower, params.x_upper);
    validate_periodic_bc(params.y_lower, params.y_upper);
    validate_periodic_bc(params.z_lower, params.z_upper);
    switch (ndim) {
        case 1:
            copy_inner_1d(u, ubc, params.nghost);
            apply_bc_1d(ubc, params.nghost, params.x_lower, params.x_upper);
            return;
        case 2:
            copy_inner_2d(u, ubc, params.nghost);
            apply_bc_2d(ubc, params.nghost, params.x_lower, params.x_upper, params.y_lower, params.y_upper);
            return;
        case 3:
            copy_inner_3d(u, ubc, params.nghost);
            throw std::invalid_argument("apply_bc_3d is not implemented.");
        default:
            throw std::invalid_argument("ndim must be 1, 2, or 3.");
    }
}
