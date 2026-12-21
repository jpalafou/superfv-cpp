#include "mesh.hpp"

#include <cstddef>
#include <vector>

#include "common.hpp"
#include "utils.hpp"

Real UniformMeshParams::hx()   const {return (xlim1 - xlim0) / static_cast<Real>(nx);}
Real UniformMeshParams::hy()   const {return (ylim1 - ylim0) / static_cast<Real>(ny);}
Real UniformMeshParams::hz()   const {return (zlim1 - zlim0) / static_cast<Real>(nz);}
std::size_t UniformMeshParams::ndim() const {if (nz > 1) {return 3;} else if (ny > 1) {return 2;} else {return 1;}}

UniformMesh::UniformMesh(const UniformMeshParams& params) : params_(params) {
    x_faces_ = linspace(params.xlim0, params.xlim1, params.nx + 1);
    y_faces_ = linspace(params.ylim0, params.ylim1, params.ny + 1);
    z_faces_ = linspace(params.zlim0, params.zlim1, params.nz + 1);
    for (std::size_t i = 0; i < params.nx; i++) {x_centers_.push_back((x_faces_[i] + x_faces_[i+1]) / Real{2});}
    for (std::size_t j = 0; j < params.ny; j++) {y_centers_.push_back((y_faces_[j] + y_faces_[j+1]) / Real{2});}
    for (std::size_t k = 0; k < params.nz; k++) {z_centers_.push_back((z_faces_[k] + z_faces_[k+1]) / Real{2});}
}
const UniformMeshParams& UniformMesh::get_params() const {return params_;}
const std::vector<Real>& UniformMesh::x_centers() const {return x_centers_;}
const std::vector<Real>& UniformMesh::y_centers() const {return y_centers_;}
const std::vector<Real>& UniformMesh::z_centers() const {return z_centers_;}
const std::vector<Real>&   UniformMesh::x_faces() const {return   x_faces_;}
const std::vector<Real>&   UniformMesh::y_faces() const {return   y_faces_;}
const std::vector<Real>&   UniformMesh::z_faces() const {return   z_faces_;}

SlabUniformMeshes get_slab_uniform_meshes(const UniformMeshParams& params, std::size_t nghost) {
    const std::size_t ndim = params.ndim();
    const std::size_t ngx = nghost;
    const std::size_t ngy = ndim >= 2 ? nghost : 0;
    const std::size_t ngz = ndim == 3 ? nghost : 0;
    const std::size_t npadx = params.nx + 2 * ngx;
    const std::size_t npady = params.ny + 2 * ngy;
    const std::size_t npadz = params.nz + 2 * ngz;
    const Real xpadlim0 = params.xlim0 - ngx * params.hx();
    const Real xpadlim1 = params.xlim1 + ngx * params.hx();
    const Real ypadlim0 = params.ylim0 - ngy * params.hy();
    const Real ypadlim1 = params.ylim1 + ngy * params.hy();
    const Real zpadlim0 = params.zlim0 - ngz * params.hz();
    const Real zpadlim1 = params.zlim1 + ngz * params.hz();

    UniformMesh mesh_x0{{xpadlim0, params.xlim0, ngx, ypadlim0, ypadlim1, npady,   zpadlim0, zpadlim1, npadz}};
    UniformMesh mesh_x1{{params.xlim1, xpadlim1, ngx, ypadlim0, ypadlim1, npady,   zpadlim0, zpadlim1, npadz}};
    UniformMesh mesh_y0{{xpadlim0, xpadlim1, npadx,   ypadlim0, params.ylim0, ngy, zpadlim0, zpadlim1, npadz}};
    UniformMesh mesh_y1{{xpadlim0, xpadlim1, npadx,   params.ylim1, ypadlim1, ngy, zpadlim0, zpadlim1, npadz}};
    UniformMesh mesh_z0{{xpadlim0, xpadlim1, npadx,   ypadlim0, ypadlim1, npady,   zpadlim0, params.zlim0, ngz}};
    UniformMesh mesh_z1{{xpadlim0, xpadlim1, npadx,   ypadlim0, ypadlim1, npady,   params.zlim1, zpadlim1, ngz}};

    return {mesh_x0, mesh_x1, mesh_y0, mesh_y1, mesh_z0, mesh_z1};
}