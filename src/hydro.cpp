#include "hydro.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <stdexcept>

#include "array.hpp"
#include "common.hpp"

Primitives primitives_at(const Array& w, std::size_t i) {
    return {
        w(prim::rho, i),
        w(prim::vx, i), w(prim::vy, i), w(prim::vz, i),
        w(prim::P, i)
    };
}

Primitives primitives_at(const Array& w, std::size_t i, std::size_t j) {
    return {
        w(prim::rho, i, j),
        w(prim::vx, i, j), w(prim::vy, i, j), w(prim::vz, i, j),
        w(prim::P, i, j)
    };
}

Primitives primitives_at(const Array& w, std::size_t i, std::size_t j, std::size_t k) {
    return {
        w(prim::rho, i, j, k),
        w(prim::vx, i, j, k), w(prim::vy, i, j, k), w(prim::vz, i, j, k),
        w(prim::P, i, j, k)
    };
}

Conservatives conservatives_at(const Array& u, std::size_t i) {
    return {
        u(cons::rho, i),
        u(cons::mx, i), u(cons::my, i), u(cons::mz, i),
        u(cons::E, i)
    };
}

Conservatives conservatives_at(const Array& u, std::size_t i, std::size_t j) {
    return {
        u(cons::rho, i, j),
        u(cons::mx, i, j), u(cons::my, i, j), u(cons::mz, i, j),
        u(cons::E, i, j)
    };
}

Conservatives conservatives_at(const Array& u, std::size_t i, std::size_t j, std::size_t k) {
    return {
        u(cons::rho, i, j, k),
        u(cons::mx, i, j, k), u(cons::my, i, j, k), u(cons::mz, i, j, k),
        u(cons::E, i, j, k)
    };
}

void set_primitives(Array& w, const Primitives& value, std::size_t i) {
    w(prim::rho, i) = value.rho;
    w(prim::vx, i) = value.v1;
    w(prim::vy, i) = value.v2;
    w(prim::vz, i) = value.v3;
    w(prim::P, i) = value.P;
}

void set_primitives(Array& w, const Primitives& value, std::size_t i, std::size_t j) {
    w(prim::rho, i, j) = value.rho;
    w(prim::vx, i, j) = value.v1;
    w(prim::vy, i, j) = value.v2;
    w(prim::vz, i, j) = value.v3;
    w(prim::P, i, j) = value.P;
}

void set_primitives(Array& w, const Primitives& value, std::size_t i, std::size_t j, std::size_t k) {
    w(prim::rho, i, j, k) = value.rho;
    w(prim::vx, i, j, k) = value.v1;
    w(prim::vy, i, j, k) = value.v2;
    w(prim::vz, i, j, k) = value.v3;
    w(prim::P, i, j, k) = value.P;
}

void set_conservatives(Array& u, const Conservatives& value, std::size_t i) {
    u(cons::rho, i) = value.rho;
    u(cons::mx, i) = value.m1;
    u(cons::my, i) = value.m2;
    u(cons::mz, i) = value.m3;
    u(cons::E, i) = value.E;
}

void set_conservatives(Array& u, const Conservatives& value, std::size_t i, std::size_t j) {
    u(cons::rho, i, j) = value.rho;
    u(cons::mx, i, j) = value.m1;
    u(cons::my, i, j) = value.m2;
    u(cons::mz, i, j) = value.m3;
    u(cons::E, i, j) = value.E;
}

void set_conservatives(Array& u, const Conservatives& value, std::size_t i, std::size_t j, std::size_t k) {
    u(cons::rho, i, j, k) = value.rho;
    u(cons::mx, i, j, k) = value.m1;
    u(cons::my, i, j, k) = value.m2;
    u(cons::mz, i, j, k) = value.m3;
    u(cons::E, i, j, k) = value.E;
}

Real prim_to_cs(const Primitives& w, Real gamma) {
    Real cs_sq = gamma * w.P / w.rho;
    return std::sqrt(std::max(cs_sq, Real{0}));
}

Primitives cons_to_prim(const Conservatives& u, Real gamma) {
    Real v1 = u.m1 / u.rho;
    Real v2 = u.m2 / u.rho;
    Real v3 = u.m3 / u.rho;
    Real KE = 0.5 * ((u.m1 * u.m1) + (u.m2 * u.m2) + (u.m3 * u.m3)) / u.rho;
    Real P = (gamma - Real{1}) * (u.E - KE);
    Primitives w{u.rho, v1, v2, v3, P};
    return w;
}

Conservatives prim_to_cons(const Primitives& w, Real gamma) {
    Real m1 = w.rho * w.v1;
    Real m2 = w.rho * w.v2;
    Real m3 = w.rho * w.v3;
    Real KE = 0.5 * w.rho * ((w.v1 * w.v1) + (w.v2 * w.v2) + (w.v3 * w.v3));
    Real E = KE + (w.P / (gamma - Real{1}));
    Conservatives u{w.rho, m1, m2, m3, E};
    return u;
}

Conservatives prim_to_flux(const Primitives& w, Real gamma) {
    Real frho = w.rho * w.v1;
    Real fm1 = (w.rho * w.v1 * w.v1) + w.P;
    Real fm2 = w.rho * w.v1 * w.v2;
    Real fm3 = w.rho * w.v1 * w.v3;
    Real KE = 0.5 * w.rho * ((w.v1 * w.v1) + (w.v2 * w.v2) + (w.v3 * w.v3));
    Real fE = (KE + (w.P / (gamma - Real{1})) + w.P) * w.v1;
    Conservatives u{frho, fm1, fm2, fm3, fE};
    return u;
}

void cons_to_prim_array(const Array& u, Array& w, Real gamma) {
    if (!has_same_shape(u, w)) {throw std::invalid_argument("u and w must have same shape.");}
    for (std::size_t i = 0; i < u.get_nx(); i++) {
        for (std::size_t j = 0; j < u.get_ny(); j++) {
            for (std::size_t k = 0; k < u.get_nz(); k++) {
                const Conservatives ucell = conservatives_at(u, i, j, k);
                set_primitives(w, cons_to_prim(ucell, gamma), i, j, k);
                for (std::size_t v = n_hydro; v < u.get_nvars(); ++v) {
                    w(v, i, j, k) = u(v, i, j, k) / ucell.rho;
                }
            }
        }
    }
}
