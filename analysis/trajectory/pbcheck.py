#!/usr/bin/env python3
"""
pbcheck -- how close does a solute come to its own periodic images?

For every frame, reports the minimum distance between the selected solute
atoms and copies of themselves translated by each of the 26 neighbouring
lattice vectors.  Compare the result with the nonbonded cutoff: if the
minimum falls below it, that frame has the molecule interacting with its
own image and the box is too small.

By default the trajectory is re-wrapped first (fragments made whole, every
chain moved to the periodic image nearest the largest chain, solute centred
in the cell).  This matters: in a trajectory written with "wrapAll on" the
chains are scattered across images and a naive distance is meaningless.
Re-wrapping needs bond information, so give a topology that carries it
(PSF, PRMTOP, TPR); with a bare PDB, pass --no-rewrap and make sure the
trajectory is already whole.

Writes one CSV row per frame and prints a per-trajectory summary.

Examples
--------
  pbcheck.py -s system.psf prod.dcd
  pbcheck.py -s nowat.psf rep1.dcd rep2.dcd rep3.dcd -o pbc.csv --cutoff 12
  pbcheck.py -s system.psf prod.xtc --sel "protein" --stride 10

Requires MDAnalysis, SciPy, pandas, NumPy.
"""

import argparse
import os
import sys

import numpy as np

DEFAULT_SEL = "(protein or nucleic) and not name H*"

SHIFTS = np.array(
    [[i, j, k]
     for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)
     if (i, j, k) != (0, 0, 0)],
    dtype=float,
)


def parse_args(argv=None):
    p = argparse.ArgumentParser(
        prog="pbcheck.py",
        description="Minimum distance from a solute to its own periodic images, per frame.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    p.add_argument("trajectory", nargs="+",
                   help="one or more trajectory files, all matching the topology")
    p.add_argument("-s", "--topology", required=True,
                   help="topology file (PSF/PRMTOP/TPR/PDB...)")
    p.add_argument("-o", "--out", default="pbcheck.csv",
                   help="CSV written with one row per frame")
    p.add_argument("--sel", default=DEFAULT_SEL,
                   help="MDAnalysis selection defining the solute")
    p.add_argument("--cutoff", type=float, default=12.0,
                   help="nonbonded cutoff in A; frames below it are counted as contacts")
    p.add_argument("--stride", type=int, default=1,
                   help="use every Nth frame")
    p.add_argument("--no-rewrap", action="store_true",
                   help="skip re-wrapping; assume the trajectory is already whole and centred")
    p.add_argument("--anchor", default=None,
                   help="selection for the re-wrap anchor chain "
                        "(default: the largest segment in --sel)")
    p.add_argument("--write-wrapped", action="store_true",
                   help="also write the re-wrapped trajectory next to each input as *_w.dcd")
    p.add_argument("--quiet", action="store_true", help="suppress per-trajectory progress")
    return p.parse_args(argv)


def check_cell(dims, label):
    """Abort on a missing or non-orthorhombic unit cell."""
    if dims is None or not np.all(np.isfinite(dims[:3])) or np.any(dims[:3] <= 0):
        sys.exit(f"error: {label} carries no unit-cell information; "
                 "pbcheck needs box dimensions in every frame")
    if not np.allclose(dims[3:], 90.0, atol=1e-3):
        sys.exit(f"error: {label} has a non-orthorhombic cell "
                 f"(angles {np.round(dims[3:], 2)}); pbcheck assumes 90 degree angles")


def build_groups(u, sel, anchor_sel):
    """Chain groups for re-wrapping, anchor first."""
    solute = u.select_atoms(sel)
    if solute.n_atoms == 0:
        sys.exit(f"error: selection {sel!r} matched no atoms")
    segs = [(s.segid, s.atoms & solute) for s in u.segments]
    segs = [(sid, g) for sid, g in segs if g.n_atoms]
    if anchor_sel:
        anchor = u.select_atoms(anchor_sel)
        if anchor.n_atoms == 0:
            sys.exit(f"error: anchor selection {anchor_sel!r} matched no atoms")
    else:
        anchor = max(segs, key=lambda t: t[1].n_atoms)[1]
    others = [g for _, g in segs if not np.array_equal(g.indices, anchor.indices)]
    return solute, anchor, others


ALL_SHIFTS = np.array(
    [[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)], dtype=float)


def rewrap_frame(u, solute, anchor, others, L, tree_cls):
    """Make fragments whole, gather chains into one image, centre the solute.

    Each chain is placed at the periodic image whose CLOSEST APPROACH to the
    already-placed atoms is smallest.  An earlier version compared centre-of-
    geometry distances instead; that is degenerate when the assembly is nearly
    as long as the box (a 132 A dimer in a 140 A cell), where two images sit
    almost equidistant from the centroid and the choice flips on rounding.
    Picking the image that actually touches the assembly is unambiguous for
    any contacting complex, and it is what makes the reported image distance
    meaningful: place a chain one cell out and its real intramolecular contact
    is counted as a periodic self-contact.
    """
    u.atoms.unwrap(compound="fragments", inplace=True)
    u.atoms.translate(-np.floor(anchor.center_of_geometry() / L) * L)
    placed = anchor.positions.copy()
    for g in others:
        tree = tree_cls(placed)
        best_d, best_s = np.inf, None
        for s in ALL_SHIFTS:
            d, _ = tree.query(g.positions + s * L, k=1)
            if d.min() < best_d:
                best_d, best_s = float(d.min()), s
        if best_s.any():
            g.translate(best_s * L)
        placed = np.vstack([placed, g.positions])
    u.atoms.translate(L / 2 - solute.center_of_geometry())


def min_image(coords, L, tree_cls):
    """Closest approach between coords and its 26 translated copies."""
    tree = tree_cls(coords)
    best_d, best_shift, best_pair = np.inf, None, (None, None)
    for s in SHIFTS:
        d, idx = tree.query(coords + s * L, k=1)
        j = int(np.argmin(d))
        if d[j] < best_d:
            best_d, best_shift, best_pair = float(d[j]), s.astype(int), (int(idx[j]), j)
    return best_d, best_shift, best_pair


def describe(atom):
    return f"{atom.segid}:{atom.resname}{atom.resid}:{atom.name}"


def main(argv=None):
    args = parse_args(argv)

    try:
        import MDAnalysis as mda
        import pandas as pd
        from scipy.spatial import cKDTree
    except ImportError as exc:
        sys.exit(f"error: {exc}. pbcheck needs MDAnalysis, SciPy and pandas "
                 "in the active Python environment.")

    import warnings
    warnings.filterwarnings("ignore", category=DeprecationWarning)

    rows = []
    for traj in args.trajectory:
        run = os.path.splitext(os.path.basename(traj))[0]
        u = mda.Universe(args.topology, traj)
        solute, anchor, others = build_groups(u, args.sel, args.anchor)

        rewrap = not args.no_rewrap
        if rewrap and not hasattr(u.atoms, "bonds"):
            print(f"warning: {args.topology} carries no bonds, so fragments cannot be "
                  f"made whole; running {run} with --no-rewrap behaviour", file=sys.stderr)
            rewrap = False

        writer = None
        if args.write_wrapped:
            writer = mda.Writer(f"{os.path.splitext(traj)[0]}_w.dcd", u.atoms.n_atoms)

        if not args.quiet:
            print(f"{run}: {u.trajectory.n_frames} frames, {solute.n_atoms} solute atoms"
                  f"{'' if rewrap else ', re-wrap off'}", file=sys.stderr)

        for ts in u.trajectory[::args.stride]:
            check_cell(ts.dimensions, run)
            L = ts.dimensions[:3].astype(float)
            if rewrap:
                rewrap_frame(u, solute, anchor, others, L, cKDTree)
            if writer is not None:
                writer.write(u.atoms)
            d, shift, (ia, ib) = min_image(solute.positions.astype(float), L, cKDTree)
            rows.append({
                "run": run,
                "frame": ts.frame,
                "time_ps": float(ts.time),
                "min_image_A": round(d, 3),
                "shift": "{},{},{}".format(*shift),
                "atom_home": describe(solute[ia]),
                "atom_image": describe(solute[ib]),
                "Lx": round(float(L[0]), 3),
                "Ly": round(float(L[1]), 3),
                "Lz": round(float(L[2]), 3),
            })
        if writer is not None:
            writer.close()

    df = pd.DataFrame(rows)
    df.to_csv(args.out, index=False)

    summary = df.groupby("run", sort=False).min_image_A.agg(
        frames="count", min="min", median="median", max="max").round(2)
    below = df[df.min_image_A < args.cutoff].groupby("run").size()
    summary[f"n<{args.cutoff:g}A"] = below.reindex(summary.index).fillna(0).astype(int)
    worst = df.loc[df.groupby("run", sort=False).min_image_A.idxmin()].set_index("run")
    summary["worst_frame"] = worst.frame
    summary["worst_contact"] = (worst.atom_home + " / " + worst.atom_image
                                + " (" + worst["shift"] + ")")

    print()
    print(summary.to_string())
    print()
    n_bad = int((df.min_image_A < args.cutoff).sum())
    if n_bad:
        print(f"{n_bad} of {len(df)} frames come within the {args.cutoff:g} A cutoff "
              "of a periodic image.")
    else:
        print(f"No frame comes within the {args.cutoff:g} A cutoff of a periodic image "
              f"(closest approach {df.min_image_A.min():.2f} A).")
    print(f"Per-frame values written to {args.out}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
