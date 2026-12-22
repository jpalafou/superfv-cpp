from dataclasses import dataclass

import numpy as np


@dataclass
class Mesh:
    nx: int
    ny: int
    nz: int
    xlim0: float
    xlim1: float
    ylim0: float
    ylim1: float
    zlim0: float
    zlim1: float


def read_snapshot(path, dtype=np.float64):
    """Return (t, mesh, u), with u shaped (nvars, nx, ny, nz).

    mesh is a Mesh dataclass with dimensions and domain bounds. dtype must match
    SUPERFV_REAL_TYPE; the binary format uses native byte order.
    """
    dtype = np.dtype(dtype)
    if dtype.kind != "f" or not dtype.isnative:
        raise ValueError("dtype must be a native floating-point type")

    with open(path, "rb") as file:
        dimensions = np.fromfile(file, dtype=np.uint64, count=4)
        metadata = np.fromfile(file, dtype=dtype, count=7)
        if dimensions.size != 4 or metadata.size != 7:
            raise ValueError("incomplete snapshot header")
        nvars, nx, ny, nz = map(int, dimensions)

        header_size = file.tell()
        size = nvars * nx * ny * nz
        if file.seek(0, 2) != header_size + size * dtype.itemsize:
            raise ValueError("snapshot size does not match its dimensions and dtype")
        file.seek(header_size)
        u = np.fromfile(file, dtype=dtype, count=size).reshape((nvars, nx, ny, nz))

    mesh = Mesh(nx, ny, nz, *map(float, metadata[:6]))
    return metadata[6], mesh, u


def cons_to_prim(u, gamma=1.4):
    """Convert hydro variables and any trailing rho * X fields to primitives."""
    u = np.asarray(u)
    rho, mx, my, mz, energy = u[:5]
    vx, vy, vz = mx / rho, my / rho, mz / rho
    pressure = (gamma - 1) * (energy - 0.5 * (mx * vx + my * vy + mz * vz))
    passives = u[5:] / rho
    return np.stack((rho, vx, vy, vz, pressure, *passives))
