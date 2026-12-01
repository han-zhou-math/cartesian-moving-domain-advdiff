"""Read field, mask, and interface data written by the native solvers."""
from pathlib import Path
import struct

import numpy as np


def read_eulerian_field(path):
    """Return the manufactured field and side mask as [y, x] arrays without ghosts."""
    with Path(path).open("rb") as stream:
        nx, ny = np.fromfile(stream, dtype=np.int32, count=2)
        shape = (ny + 3, nx + 3)
        count = int(np.prod(shape))
        field = np.fromfile(stream, dtype=np.float64, count=count).reshape(shape)
        mask = np.fromfile(stream, dtype=np.int32, count=count).reshape(shape)
    cells = np.s_[2:ny+2, 2:nx+2]
    return field[cells], mask[cells]


def read_volume(path, n):
    """Return a coupled shifted concentration and side mask on an n by n grid."""
    with open(path, "rb") as f:
        nx, ny = struct.unpack("ii", f.read(8))
        assert (nx, ny) == (n, n)
        u = np.frombuffer(f.read(8 * n * n), dtype=np.float64).reshape((n, n))
        idf = np.frombuffer(f.read(4 * n * n), dtype=np.int32).reshape((n, n))
    return u, idf


def read_iface_values(path):
    """Return a coupled interface trace in material-marker order."""
    with open(path, "rb") as f:
        npts = struct.unpack("i", f.read(4))[0]
        return np.frombuffer(f.read(8 * npts), dtype=np.float64)


def read_iface_coords(path):
    """Read marker coordinates from a coupled interface text file."""
    with open(path) as f:
        f.readline()
        return np.loadtxt(f)
