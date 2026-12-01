"""Read the cell-centered field and side mask, excluding ghost cells."""
import numpy as np


def read_eulerian_field(path):
    with path.open("rb") as stream:
        nx, ny = np.fromfile(stream, dtype=np.int32, count=2)
        shape = (ny + 3, nx + 3)
        count = int(np.prod(shape))
        field = np.fromfile(stream, dtype=np.float64, count=count).reshape(shape)
        mask = np.fromfile(stream, dtype=np.int32, count=count).reshape(shape)
    cells = np.s_[2:ny+2, 2:nx+2]
    return field[cells], mask[cells]
