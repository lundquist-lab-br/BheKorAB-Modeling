"""Is the KorB DNA-binding domain pointed away from the DNA by the cleft restraints?

For every KorB protomer:
  anchor  = CA of residue 60 (last restrained linker residue)
  rgr     = centroid of residues 66-68 (the AT-hook)
  target  = closest point on the DNA helical axis to the anchor
  angle   = angle(anchor->rgr , anchor->target);  >90 deg means the hook points away

And for every KorA protomer:
  patch   = centroid of residues 6, 39, 46 (the restrained KorB-linker face)
  face    = centroid of residues 4,27,50,51,52,56,58,59,60,63 (the DNA-reading face)
  angles measured from the KorA centroid, plus the angle between the two.
"""
import glob, re, sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

D, OUT = sys.argv[1], sys.argv[2]
NUC = ['DA', 'DG', 'DT', 'DC']
READFACE = [4, 27, 50, 51, 52, 56, 58, 59, 60, 63]
PATCH = [6, 39, 46]

def ang(u, v):
    c = float(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v)))
    return float(np.degrees(np.arccos(max(-1.0, min(1.0, c)))))

rows = []
for path in sorted(glob.glob(D + '/**/result_model_*.pdb', recursive=True)):
    ch = []; ri = []; rn = []; an = []; xyz = []
    for l in open(path):
        if l.startswith('ATOM  ') and l[76:78].strip() != 'H':
            ch.append(l[21]); ri.append(int(l[22:26])); rn.append(l[17:20].strip())
            an.append(l[12:16].strip())
            xyz.append((float(l[30:38]), float(l[38:46]), float(l[46:54])))
    ch = np.array(ch); ri = np.array(ri); rn = np.array(rn); an = np.array(an)
    xyz = np.array(xyz, float)
    isd = np.isin(rn, NUC)
    chains = list(dict.fromkeys(ch))
    korb = [c for c in chains if not isd[ch == c].any() and ri[ch == c].max() == 89]
    kora = [c for c in chains if not isd[ch == c].any() and ri[ch == c].max() == 97]
    dna = [c for c in chains if isd[ch == c].all()]
    m = int(re.search(r'result_model_(\d+)', path).group(1))

    dxyz = xyz[np.isin(ch, dna)]
    c0 = dxyz.mean(0)
    ax = np.linalg.svd(dxyz - c0, full_matrices=False)[2][0]
    ax /= np.linalg.norm(ax)
    s = (dxyz - c0) @ ax
    lo, hi = s.min(), s.max()
    td = cKDTree(dxyz)

    def axis_point(p):
        t = float((p - c0) @ ax)
        t = max(lo, min(hi, t))
        return c0 + t * ax

    for c in korb:
        sel = (ch == c)
        a = xyz[sel & (ri == 60) & (an == 'CA')]
        g = xyz[sel & np.isin(ri, [66, 67, 68])]
        if not len(a) or not len(g):
            continue
        a = a[0]; r = g.mean(0)
        tgt = axis_point(a)
        rows.append(dict(model=m, kind='KorB', chain=c,
                         angle_deg=round(ang(r - a, tgt - a), 1),
                         anchor_to_axis_A=round(float(np.linalg.norm(tgt - a)), 1),
                         rgr_to_dna_A=round(float(td.query(r.reshape(1, 3))[0][0]), 2)))
    for c in kora:
        sel = (ch == c)
        cen = xyz[sel].mean(0)
        p = xyz[sel & np.isin(ri, PATCH)]
        f = xyz[sel & np.isin(ri, READFACE)]
        if not len(p) or not len(f):
            continue
        p = p.mean(0); f = f.mean(0)
        tgt = axis_point(cen)
        rows.append(dict(model=m, kind='KorA', chain=c,
                         angle_deg=round(ang(p - cen, tgt - cen), 1),
                         patch_vs_readface_deg=round(ang(p - cen, f - cen), 1),
                         readface_vs_dna_deg=round(ang(f - cen, tgt - cen), 1),
                         patch_to_dna_A=round(float(td.query(p.reshape(1, 3))[0][0]), 2)))

df = pd.DataFrame(rows)
df.to_csv(OUT, index=False)
b = df[df.kind == 'KorB']; a = df[df.kind == 'KorA']
print('KorB protomers n=%d' % len(b))
print('  angle(anchor->RGR , anchor->DNA axis): median %.1f deg, %.0f%% > 90 deg'
      % (b.angle_deg.median(), 100 * (b.angle_deg > 90).mean()))
print('  RGR to nearest DNA atom: median %.2f A' % b.rgr_to_dna_A.median())
print('KorA protomers n=%d' % len(a))
print('  angle(centroid->restrained patch , centroid->DNA axis): median %.1f deg, %.0f%% > 90 deg'
      % (a.angle_deg.median(), 100 * (a.angle_deg > 90).mean()))
print('  angle(patch , DNA-reading face): median %.1f deg' % a.patch_vs_readface_deg.median())
print('  angle(DNA-reading face , DNA axis): median %.1f deg' % a.readface_vs_dna_deg.median())
