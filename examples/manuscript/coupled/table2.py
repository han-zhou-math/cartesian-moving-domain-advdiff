"""Recompute Table 2 using same-side bulk differences and matching marker labels."""
import csv
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from .config import LEVELS
from solvers.fields import read_volume, read_iface_coords, read_iface_values

root = Path(__file__).resolve().parent

def one_sided_cut_error(fine_field, fine_physical, coarse_field, cut):
    """At a cut coarse center fit a quadratic to 16 nearest physical fine centers."""
    cy,cx = np.nonzero(cut)
    fy,fx = np.nonzero(fine_physical)
    # Coordinates in units of fine cell spacing, with fine centers at integer indices.
    centers = np.column_stack((2*cx+.5, 2*cy+.5))
    points = np.column_stack((fx,fy))
    _,neighbors = cKDTree(points).query(centers,k=16)
    errors = []
    max_condition = 0.
    for point,ids,c in zip(centers,neighbors,coarse_field[cy,cx]):
        dx,dy = (points[ids]-point).T
        matrix = np.stack((np.ones_like(dx),dx,dy,dx*dx,dx*dy,dy*dy),axis=1)
        coeff,_,rank,singular = np.linalg.lstsq(matrix,fine_field[fy[ids],fx[ids]],rcond=None)
        assert rank == 6
        max_condition = max(max_condition,singular[0]/singular[-1])
        errors.append(abs(c-coeff[0]))
    return max(errors,default=0.),max_condition


def compare(n, frame):
    levels = (n, 2*n)
    paths = [root/'runs'/f"Data_Manual_{k}" for k in levels]
    steps = [round(frame*.05/LEVELS[k]) for k in levels]
    # The final trace is written last. Check exact byte size at both levels.
    if not all((p/f"u_out_at_interface_step{s}.bin").is_file() and
               (p/f"u_out_at_interface_step{s}.bin").stat().st_size == 4+8*(5*k//2)
               for p,s,k in zip(paths,steps,levels)):
        return None
    coords = [read_iface_coords(p/f"interface_step{s}.txt") for p,s in zip(paths,steps)]
    distance = np.max(np.linalg.norm(coords[0]-coords[1][::2],axis=1))
    results = []
    for side,tag in (("in",1),("out",-1)):
        (uc,mc),(uf,mf) = [read_volume(p/f"u_{side}_step{s}.bin", k) for p,s,k in zip(paths,steps,levels)]
        assert np.isfinite(uc).all() and np.isfinite(uf).all()
        fine_physical = mf==tag
        regular = fine_physical.reshape(n,2,n,2).all(axis=(1,3))
        mixed = (mc==tag) & ~regular
        ordinary = (mc==tag) & regular
        restricted = uf.reshape(n,2,n,2).mean(axis=(1,3))
        err = np.max(np.abs(uc[ordinary]-restricted[ordinary]))
        cut_err,_ = one_sided_cut_error(uf,fine_physical,uc,mixed)
        a,b = [read_iface_values(p/f"u_{side}_at_interface_step{s}.bin") for p,s in zip(paths,steps)]
        assert np.isfinite(a).all() and np.isfinite(b).all()
        results.append((side,max(err,cut_err),np.max(abs(a-b[::2])),int(mixed.sum()),distance))
    return results


def main():
    rows = []
    for t in (1, 3):
        previous = {}
        for n in (64, 128, 256):
            values = compare(n, 20*t)
            if values is None:
                raise SystemExit(f"Missing complete {n}/{2*n} snapshot at t={t}")
            for side,bulk,trace,_,_ in values:
                prev = previous.get(side)
                rows.append((t,n,2*n,round(3/LEVELS[n]),5*n//2,side,bulk,
                             np.log2(prev[0]/bulk) if prev else "",trace,
                             np.log2(prev[1]/trace) if prev else ""))
                previous[side] = (bulk,trace)
    path = root / "results/table2.csv"
    path.parent.mkdir(exist_ok=True)
    with path.open("w", newline="") as stream:
        w = csv.writer(stream)
        w.writerow(("time","coarse","fine","Nt","markers","side","bulk_error","bulk_order","trace_error","trace_order"))
        w.writerows(rows)
    print(path)

if __name__ == "__main__":
    main()
