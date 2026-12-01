"""Radius of curvature over a fixed 20 bp span, for models and for MD.

Axis = base-pair centres, smoothed with a running mean over 11 bp (one helical
turn) to remove helical wobble. A circle is then fitted to each sliding span of
10 smoothed points (about 20 bp of duplex) and the median radius reported.
Both the span and the smoothing are identical for predictions and trajectory,
which is what makes the two comparable; the absolute value does depend on the
smoothing choice, so only like-for-like comparisons are meaningful.
"""
import numpy as np

def fit_circle(P):
    c = P.mean(0)
    vt = np.linalg.svd(P - c, full_matrices=False)[2]
    x = (P - c) @ vt[0]; y = (P - c) @ vt[1]
    A = np.c_[2*x, 2*y, np.ones(len(x))]
    sol, *_ = np.linalg.lstsq(A, x**2 + y**2, rcond=None)
    return float(np.sqrt(sol[2] + sol[0]**2 + sol[1]**2))

def smooth(C, k=11):
    if len(C) < k: return C
    ker = np.ones(k)/k
    return np.column_stack([np.convolve(C[:,i], ker, mode='valid') for i in range(3)])

def median_radius(C, k=11, span=10):
    S = smooth(C, k)
    if len(S) < span: return fit_circle(S) if len(S) >= 4 else np.nan
    return float(np.median([fit_circle(S[i:i+span]) for i in range(len(S)-span+1)]))
