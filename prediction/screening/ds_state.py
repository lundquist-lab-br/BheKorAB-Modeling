"""DS1/DS2 dimerisation-state call for a KorB-KorB pair, plus the project's
standard quality screen, applied to 2 KorA + 2 KorB + DNA models.

Classification rule (project convention, unchanged):
  a KorB-KorB pair counts as an INTERFACE at >= MIN_CONTACTS heavy-atom
  contacts below 4.5 A within residues 1-48; it is DS1 when those contacts
  fall predominantly in residues 1-24 of BOTH chains, DS2 when in 25-48.
Mixed contacts (one chain's DS1 against the other's DS2) are counted
separately and reported, never folded into either call.
"""
import numpy as np, pandas as pd, glob, os, re, sys
from scipy.spatial import cKDTree
# PYTHONSAFEPATH=1 is set in this sandbox, so the script directory is NOT on
# sys.path automatically; add it explicitly before importing the sibling module.
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hook_geom as HG

CONTACT   = 4.5
MIN_CONTACTS = 30
DS1 = range(1, 25)     # 1-24
DS2 = range(25, 49)    # 25-48


def ds_call(path):
    ch, ri, rn, an, xyz, bf = HG.load(path)
    isd = np.isin(rn, HG.NUC)
    chains = list(dict.fromkeys(ch))
    korb = [c for c in chains if not isd[ch == c].any() and ri[ch == c].max() == 89]
    out = {'n_korb': len(korb)}
    if len(korb) != 2:
        out.update(interface='n/a', state='n/a', n_contacts=0)
        return out
    a, b = korb
    sa = (ch == a) & (ri <= 48)
    sb = (ch == b) & (ri <= 48)
    if not sa.any() or not sb.any():
        out.update(interface='none', state='none', n_contacts=0)
        return out
    pairs = cKDTree(xyz[sa]).query_ball_tree(cKDTree(xyz[sb]), CONTACT)
    ra, rb = ri[sa], ri[sb]
    n11 = n22 = n12 = n21 = 0
    for i, js in enumerate(pairs):
        for j in js:
            x, y = ra[i] <= 24, rb[j] <= 24
            if x and y:       n11 += 1
            elif (not x) and (not y): n22 += 1
            elif x:           n12 += 1
            else:             n21 += 1
    tot = n11 + n22 + n12 + n21
    out.update(n_contacts=tot, n_DS1=n11, n_DS2=n22, n_mixed=n12 + n21)
    if tot < MIN_CONTACTS:
        out.update(interface='none', state='none')
    else:
        out['interface'] = 'yes'
        out['state'] = 'DS1' if n11 > n22 else ('DS2' if n22 > n11 else 'tie')
        out['purity'] = round(max(n11, n22) / tot, 3)
    return out


def screen(folder, pattern='*.pdb', metrics=None, tag=''):
    files = sorted(f for f in glob.glob(os.path.join(folder, pattern))
                   if not os.path.basename(f).startswith('best_'))
    rows = []
    for f in files:
        m = re.search(r'model_(\d+)', os.path.basename(f))
        r = {'model': int(m.group(1)) if m else -1, 'file': os.path.basename(f)}
        r.update(ds_call(f))
        try:
            r.update(HG.analyse(f))
        except Exception as e:
            r['analyse_error'] = str(e)[:60]
        rows.append(r)
    df = pd.DataFrame(rows)
    # project rule: a KorA dimer is engaged on the COMBINED reading-face
    # major-groove contacts of its two protomers (sum >= 3), not per protomer.
    if 'dimer_major' in df:
        df['kora_sum'] = df['dimer_major'].fillna('').apply(
            lambda s: sum(int(v) for p in s.split(';') if p for v in p.split('/')))
        df['kora_engaged'] = df['kora_sum'] >= 3
    if metrics and os.path.exists(metrics):
        md = pd.read_csv(metrics)
        md['model'] = md['filename'].str.extract(r'model_(\d+)').astype(float)
        keep = [c for c in ('model', 'confidence_score', 'iptm', 'ptm',
                            'complex_plddt', 'pDockQ2_CD_max') if c in md]
        df = df.merge(md[keep], on='model', how='left')
    df['tag'] = tag
    return df


if __name__ == '__main__':
    folder, out, tag = sys.argv[1], sys.argv[2], sys.argv[3]
    met = sys.argv[4] if len(sys.argv) > 4 else None
    d = screen(folder, metrics=met, tag=tag)
    d.to_csv(out, index=False)
    print(tag, len(d), 'models ->', out)
    print(d['state'].value_counts().to_dict())
