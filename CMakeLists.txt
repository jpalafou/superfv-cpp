# from the project root:
#
#   build:              cmake -S . -B build && cmake --build build
#   run:                ./build/superfv configs/square.cfg
#   clean:              cmake --build build --target clean
#
#   fresh build:        cmake --fresh -S . -B build && cmake --build build
#   optimized build:    cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG" -DCMAKE_INTERPROCEDURAL_OPTIMIZATION=ON && cmake --build build -j

cmake_minimum_required(VERSION 4.3)
project(SuperFV LANGUAGES CXX)

add_executable(superfv
    src/runner.cpp
    src/array.cpp
    src/boundary_condition_defs.cpp
    src/boundary_conditions.cpp
    src/config.cpp
    src/hydro.cpp
    src/hydro_rhs.cpp
    src/initial_condition_defs.cpp
    src/initial_conditions.cpp
    src/io.cpp
    src/mesh.cpp
    src/mood.cpp
    src/muscl.cpp
    src/ode.cpp
    src/quadrature.cpp
    src/riemann_solver.cpp
    src/schemes.cpp
    src/sed.cpp
    src/solver.cpp
    src/stencils.cpp
    src/sweep.cpp
    src/utils.cpp
)
set(SUPERFV_REAL_TYPE "double" CACHE STRING "Floating-point type")
target_compile_definitions(superfv PRIVATE
    SUPERFV_REAL_TYPE=${SUPERFV_REAL_TYPE}
)
target_compile_features(superfv PUBLIC cxx_std_20)
