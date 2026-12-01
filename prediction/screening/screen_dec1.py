"""Screen the four Boltz jobs that completed 30 Nov / 1 Dec.

Arms and the rod topology each one was BUILT to produce, taken from the
restraint lists rather than assumed:
  hex_v2   6 KorB + 4 KorA + 80 bp, 25 restraints -> DS2-DS1-DS2-DS1-DS2
  tet42    4 KorB + 2 KorA + 60 bp, 14 restraints -> DS2-DS1-DS2
  fl40     2 KorB + 2 KorA + 40 bp, NO restraints -> a single pair, no rod

Criteria are the project's standing ones, unchanged:
  - AT-hook inserted: an Arg66/Arg68 guanidinium N within 4.0 A of a
    minor-groove acceptor (DA N3, DG N3/N2, DT O2, DC O2)
  - AT-hook clean: inserted AND fewer than 5 contacts within 4.5 A to
    major-groove base edges, i.e. the hook did not cross a phosphate strand
  - clashes weighted by region: strict 2.2 A over KorB 66-68, tolerant
    2.0 A elsewhere
  - KorA dimer engaged: COMBINED reading-face major-groove contacts of the
    two protomers >= 3
  - DNA intact: every expected Watson-Crick pair present (C1'-C1' 8.5-12.0 A)
  - DNA does not fold back: minimum centre-to-centre distance between base
    pairs more than 20 bp apart in sequence >= 30 A
"""
import os, sys, glob, re
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, pandas as pd
import hook_geom as HG
from bp_integrity import pairing
from model_curv import bp_centres

ARMS = [
    ('hex_v2_c1', 'ens/korab_hex_v2_80bp_s10_c1', 'DS2-DS1-DS2-DS1-DS2', 6, 2),
    ('hex_v2_c2', 'ens/korab_hex_v2_80bp_s10_c2', 'DS2-DS1-DS2-DS1-DS2', 6, 2),
    ('tet42',     'ens/korab_tet42_60bp_hexrest', 'DS2-DS1-DS2',         4, 1),
    ('fl40',      'ens/korab_dimer_fl40_unrest',  None,                  2, 1),
]
FOLDBACK_CUT = 30.0


def selfapproach(path):
    C = bp_centres(path)
    if C is None or len(C) < 30:
        return np.nan
    n = len(C)
    D = np.linalg.norm(C[:, None, :] - C[None, :, :], axis=2)
    sep = np.abs(np.arange(n)[:, None] - np.arange(n)[None, :])
    return float(D[sep > 20].min())


def screen(arm, folder, expect_topo, n_korb, n_dimers):
    rows = []
    mdir = folder if glob.glob(os.path.join(folder, 'result_model_*.pdb')) \
        else os.path.join(folder, 'predictions', 'result')
    met = None
    for cand in glob.glob(os.path.join(folder, '**', 'metrics*.csv'), recursive=True):
        met = pd.read_csv(cand)
        break
    for p in sorted(glob.glob(os.path.join(mdir, 'result_model_*.pdb'))):
        m = int(re.search(r'model_(\d+)', os.path.basename(p)).group(1))
        r = {'arm': arm, 'model': m, 'file': os.path.basename(p)}
        r.update(HG.analyse(p))
        bp = pairing(p)
        if bp:
            r.update({k: bp[k] for k in ('n_pairs', 'frac_paired', 'n_broken',
                                         'worst_pair_A')})
        r['min_far_approach'] = selfapproach(p)
        rows.append(r)
    d = pd.DataFrame(rows)
    # KorA engagement on the project's COMBINED rule, not hook_geom's per-protomer column
    d['dimers_engaged_sum'] = d['dimer_major'].fillna('').apply(
        lambda s: sum(1 for pair in s.split(';') if pair and
                      sum(int(v) for v in pair.split('/')) >= 3))
    d['topo_ok'] = True if expect_topo is None else (d['topology'] == expect_topo)
    d['dna_ok'] = (d['frac_paired'] == 1.0) & (d['min_far_approach'] >= FOLDBACK_CUT)
    d['hooks_all_clean'] = d['hooks_clean'] == n_korb
    d['all_dimers'] = d['dimers_engaged_sum'] == n_dimers
    d['pass_all'] = (d['topo_ok'] & d['dna_ok'] & d['hooks_all_clean'] &
                     (d['hook_clash_2p2'] == 0) & d['all_dimers'])
    if met is not None and 'filename' in met:
        met = met.copy()
        met['model'] = met['filename'].str.extract(r'model_(\d+)').astype(float)
        keep = [c for c in ('model', 'confidence_score', 'iptm', 'ptm') if c in met]
        d = d.merge(met[keep], on='model', how='left')
    return d


if __name__ == '__main__':
    out = []
    for arm, folder, topo, nb, nd in ARMS:
        d = screen(arm, folder, topo, nb, nd)
        out.append(d)
        print('%-10s n=%3d | topology ok %3d | DNA ok %3d | all hooks clean %3d | '
              'all dimers %3d | PASS %3d'
              % (arm, len(d), d.topo_ok.sum(), d.dna_ok.sum(),
                 d.hooks_all_clean.sum(), d.all_dimers.sum(), d.pass_all.sum()))
    pd.concat(out).to_csv('screen_dec1.csv', index=False)
    print('-> screen_dec1.csv')
