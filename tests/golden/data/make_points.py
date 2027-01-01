#!/usr/bin/env python3
"""Generate the translational point lists the golden docking cases feed to
`frodock -P`.

The gate keeps the docking cases small by exploring a fixed lattice of
translations instead of the full mask-derived search (31070 points, ~15 minutes
single core).  Each lattice is centred on the geometric centre of the bound
ligand of the complex it docks, which is where a near-native pose has to be.

    points_1wej_wide.txt   5x5x5 at 8 A, for the 1WEJ check/drugview cases

The 125-point 2 A lattice of the existing `points_1wej.txt` yields *zero*
solutions against the 1WEJ maps, so the cases that need actual solutions cannot
use it: at 8 A spacing the same 125 points give 34.  The two files are therefore
deliberately different, and `dock_1wej` keeps the 2 A one so its recorded rows
do not move.

File format, read by PCollection::readFile (src/libprotprot/PCollection.cpp:118):
a `stepsize=` line, a `Num=` line, then exactly Num `x * y * z` lines.  The
parser is strict, so no comments are possible in these files.

Usage (from the repository root):

    python3 tests/golden/data/make_points.py

Rewrites the point files next to this script.
"""

import os

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))

# name -> (ligand used for the centre, step in A, points per axis)
LATTICES = {
    "points_1wej_wide.txt": ("test_1WEJ/1WEJ_l_b.pdb", 8.0, 5),
}


def centre(path):
    xs = []
    ys = []
    zs = []
    with open(path) as handle:
        for line in handle:
            if line.startswith(("ATOM", "HETATM")):
                xs.append(float(line[30:38]))
                ys.append(float(line[38:46]))
                zs.append(float(line[46:54]))
    n = float(len(xs))
    return sum(xs) / n, sum(ys) / n, sum(zs) / n


def write(path, cx, cy, cz, step, inter):
    half = inter // 2
    off = range(-half, half + 1)
    pts = [(cx + i * step, cy + j * step, cz + k * step)
           for i in off for j in off for k in off]
    with open(path, "w") as handle:
        handle.write("stepsize=  %f\n" % step)
        handle.write("Num=%d\n" % len(pts))
        for p in pts:
            handle.write("   %.3f *   %.3f *   %.3f\n" % p)
    return len(pts)


def main():
    for name, (ligand, step, inter) in sorted(LATTICES.items()):
        c = centre(os.path.join(ROOT, ligand))
        n = write(os.path.join(HERE, name), c[0], c[1], c[2], step, inter)
        print("%s: %d points, step %.1f, centre %.3f %.3f %.3f (%s)"
              % (name, n, step, c[0], c[1], c[2], ligand))


if __name__ == "__main__":
    main()
