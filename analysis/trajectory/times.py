"""Exact frame times for the strided DS1 trajectories.

VMD drops the DCD timing header when it writes a strided file, and the
production runs were restarted, so a chunk boundary can break the uniform
0.1 + 0.2*i spacing.  The per-chunk (nset, istart, nsavc) triples below were
read from the original NAMD DCD headers on the cluster.  Timestep 2 fs,
VMD stride 2 applied to each chunk separately.
"""
import numpy as np

DT_FS = 2.0
STRIDE = 2

DS1_CHUNKS = {
    'v3 KCl rep1':    [(387, 50000, 50000), (1048, 19400000, 50000), (229, 71800000, 50000)],
    'v3 KCl+Mg rep1': [(387, 50000, 50000), (1048, 19400000, 50000)],
    'v4 KCl rep1':    [(368, 50000, 50000), (1067, 18450000, 50000)],
    'v4 KCl rep2':    [(1435, 50000, 50000)],
    'v4 KCl rep3':    [(1435, 50000, 50000)],
    'v4 KCl+Mg rep1': [(375, 50000, 50000), (1060, 18800000, 50000)],
    'v4 KCl+Mg rep2': [(1435, 50000, 50000)],
    'v4 KCl+Mg rep3': [(1435, 50000, 50000)],
}

def ds1_times(run):
    out = []
    for nset, istart, nsavc in DS1_CHUNKS[run]:
        k = np.arange(0, nset, STRIDE)
        out.append((istart + k * nsavc) * DT_FS * 1e-6)
    return np.concatenate(out)

if __name__ == '__main__':
    for r in DS1_CHUNKS:
        t = ds1_times(r)
        d = np.diff(t)
        print(f'{r:16s} n={len(t):4d} t={t[0]:.1f}-{t[-1]:.1f} ns  '
              f'spacing {d.min():.2f}-{d.max():.2f}  n(<=140)={int((t<=140+1e-4).sum())}')
