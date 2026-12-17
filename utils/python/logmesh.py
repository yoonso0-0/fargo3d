#!/usr/bin/env python3
"""Pick Ny (radial) and Nz (polar) for a log-r, uniform-theta FARGO3D mesh.

Give the outer radius and the radial cell width you want at the inner edge;
the script returns the cell counts that keep the cells square (aspect ratio
dr / (r dtheta) = 1 by default) everywhere.

    python3 utils/python/logmesh.py --rout 1000 --dr-min 0.03
    python3 utils/python/logmesh.py --rout 40 --dr-min 0.03 --ranks 2

Formulas (h = dln r = ln(rout/rin)/Ny, the same for every cell):
    dr at the inner edge   = rin * (exp(h) - 1)
    aspect ratio, any r    = 2 tanh(h/2) / dtheta        (~ h/dtheta)
    Ny = ceil( ln(rout/rin) / ln(1 + dr_min/rin) )
    Nz = round( theta_span * aspect / (2 tanh(h/2)) )   (~ pi*Ny/ln(rout/rin) for aspect 1)
The aspect ratio does not depend on r, so one Nz serves the whole domain.
"""
import argparse
import math


def mesh_size(rin, rout, dr_min, aspect=1.0, theta_span=math.pi, ranks=1):
    """Return (Ny, Nz, h, dtheta, dr_inner, achieved_aspect)."""
    if not (0.0 < rin < rout):
        raise ValueError("need 0 < rin < rout")
    if dr_min <= 0.0 or aspect <= 0.0:
        raise ValueError("dr_min and aspect must be positive")

    lnR = math.log(rout / rin)
    # Largest h whose inner cell width rin*(e^h - 1) does not exceed dr_min.
    h_max = math.log1p(dr_min / rin)
    ny = math.ceil(lnR / h_max)
    ny = ranks * math.ceil(ny / ranks)  # FARGO3D splits the radial axis over MPI ranks
    h = lnR / ny

    # Cell aspect for the arithmetic-mean cell centre FARGO3D uses: 2 tanh(h/2) / dtheta.
    dtheta_target = 2.0 * math.tanh(h / 2.0) / aspect
    nz = max(1, round(theta_span / dtheta_target))
    dtheta = theta_span / nz

    dr_inner = rin * math.expm1(h)
    achieved = 2.0 * math.tanh(h / 2.0) / dtheta
    return ny, nz, h, dtheta, dr_inner, achieved


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--rin", type=float, default=1.0, help="inner radius (default 1)")
    p.add_argument("--rout", type=float, required=True, help="outer radius")
    p.add_argument("--dr-min", type=float, required=True,
                   help="largest radial cell width allowed at rin (the finest cell of the mesh)")
    p.add_argument("--aspect", type=float, default=1.0,
                   help="target dr / (r dtheta) (default 1)")
    p.add_argument("--theta-span", type=float, default=math.pi,
                   help="colatitude range Zmax-Zmin (default pi, pole to pole)")
    p.add_argument("--ranks", type=int, default=1,
                   help="MPI ranks; Ny is rounded up to a multiple of this (default 1)")
    a = p.parse_args()

    ny, nz, h, dth, dr_in, asp = mesh_size(a.rin, a.rout, a.dr_min, a.aspect,
                                           a.theta_span, a.ranks)
    print(f"Ny = {ny}   (radial cells, dln r = {h:.5f})")
    print(f"Nz = {nz}   (polar cells,  dtheta = {dth:.5f})")
    print(f"dr at r = {a.rin:g}: {dr_in:.5f}  (requested <= {a.dr_min:g}),  "
          f"dr at r = {a.rout:g}: {a.rout * math.expm1(h):.4g}")
    print(f"aspect dr/(r dtheta) = {asp:.4f}  (target {a.aspect:g}),  total cells = {ny * nz}")
    print()
    print("# .par lines")
    print(f"Ny      {ny}")
    print(f"Ymin    {a.rin:g}")
    print(f"Ymax    {a.rout:g}")
    print("Spacing log")
    print(f"Nz      {nz}")
    print("Zmin    0.0")
    print(f"Zmax    {a.theta_span!r}")


if __name__ == "__main__":
    main()
