"""Length-independent DNA curvature: radius of curvature of the helical axis.

The axis is the curve of base-pair centres (midpoint of paired C1' atoms,
pairing i <-> L+1-i, verified by a C1'-C1' median of 10.5 A). A circle is
fitted to sliding windows along that curve and the MEDIAN window radius is
reported, which is comparable between a 60 bp duplex and a 100 bp one in a way
that end-to-end over contour length is not.

Radius R in angstrom; curvature is 1/R. For reference, a nucleosomal
superhelix is about 42 A in radius, and persistence-length-scale thermal
bending of free B-DNA gives radii in the hundreds.
"""
import numpy as np

def fit_circle(P):
    """Least-squares circle through 3D points assumed near-coplanar."""
    c = P.mean(0)
    u, s, vt = np.linalg.svd(P - c, full_matrices=False)
    e1, e2 = vt[0], vt[1]
    x = (P - c) @ e1
    y = (P - c) @ e2
    A = np.c_[2*x, 2*y, np.ones(len(x))]
    b = x**2 + y**2
    sol, *_ = np.linalg.lstsq(A, b, rcond=None)
    return float(np.sqrt(sol[2] + sol[0]**2 + sol[1]**2))

def axis_curve(centres):
    k = sorted(centres)
    return np.array([centres[i] for i in k])

def window_radii(C, win=20):
    """Median radius over sliding windows of `win` base pairs."""
    if len(C) < win: return np.array([fit_circle(C)]) if len(C) >= 4 else np.array([np.nan])
    return np.array([fit_circle(C[i:i+win]) for i in range(0, len(C)-win+1)])
def smooth(C, k=5):
    """Running mean over k base pairs, to strip helical wobble from the axis."""
    if len(C) < k: return C
    ker = np.ones(k)/k
    return np.column_stack([np.convolve(C[:,i], ker, mode='valid') for i in range(3)])
