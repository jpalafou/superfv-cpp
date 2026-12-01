#pragma once

#include <cstddef>
#include <map>
#include <vector>
#include <set>
#include "array.hpp"
#include "solver.hpp"
#include "utils.hpp"

struct InterfaceOrders{std::map<std::size_t, unsigned int> x, y, z;};
struct NumericalFluxes{Array x, y, z;};

std::set<std::size_t> detect_troubled_cells(const Array& uold, const Array& unew, const SolverParams& params);

void revise_fluxes(Array& f, Array& g, Array& h, const InterfaceOrders& degraded_faces);

void mood_loop(const Array& uold, Array& f, Array& g, Array& h, Real dt, const SolverParams& params);

