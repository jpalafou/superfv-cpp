#include <cstddef>
#include <iostream>

#include "array.hpp"
#include "config.hpp"
#include "hydro.hpp"
#include "solver.hpp"

void print_1d_array(Array& arr) {
    std::cout <<         "rho: ";
    for (std::size_t i = 0; i < arr.get_nx(); ++i) {std::cout << arr(cons::rho, i) << ", ";}
    std::cout << "\n" << " mx: ";
    for (std::size_t i = 0; i < arr.get_nx(); ++i) {std::cout << arr(cons::mx, i) << ", ";}
    std::cout << "\n" << " my: ";
    for (std::size_t i = 0; i < arr.get_nx(); ++i) {std::cout << arr(cons::my, i) << ", ";}
    std::cout << "\n" << " mz: ";
    for (std::size_t i = 0; i < arr.get_nx(); ++i) {std::cout << arr(cons::mz, i) << ", ";}
    std::cout << "\n" << "  E: ";
    for (std::size_t i = 0; i < arr.get_nx(); ++i) {std::cout << arr(cons::E, i) << ", ";}
    std::cout << "\n";
}

int main(int argc, char* argv[]) {
    if (argc != 2) {
        std::cerr << "Usage: " << argv[0] << " <problem.cfg>\n";
        return 1;
    }
    const SolverParams& params = read_config(argv[1]);
    Array u = superfv(params);

    // std::cout << "u\n";
    // print_1d_array(u);
}
