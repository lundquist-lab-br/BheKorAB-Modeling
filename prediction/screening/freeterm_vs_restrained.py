"""Free-terminal tetramer against the two restrained arms, metric by metric.

Compares the 100-model free-terminal ensemble (s20) with the earlier same-face
and straddle-restrained ensembles on AT-hook engagement, DNA straightness,
confidence, which rod positions have an engaged KorA, and clashes, with a
Mann-Whitney p for straddle against free terminals on each. Writes
freeterm_vs_restrained.csv, one row per metric with the three means.

Terminal and interior engagement are recomputed here from the per-chain pairing
tables rather than read from a column, because the older arms were screened
before that column existed.
"""
import pandas as pd, numpy as np
from scipy import stats

s20 = pd.read_csv('s20_screen.csv')
rod_old = pd.read_csv('rod_screen_all.csv'); rod_str = pd.read_csv('rod_screen_straddle.csv')
kp_old = pd.read_csv('kora_pairing.csv'); kp_str = pd.read_csv('kora_pairing_straddle.csv')

def engaged_tbl(kp, arms):
    out=[]
    for (arm,m), sub in kp[kp.arm.isin(arms)].groupby(['arm','model']):
        ch=set()
        for _, r in sub.iterrows():
            if isinstance(r.partner1,str) and r.link1>=5: ch.add(r.partner1)
            if isinstance(r.partner2,str) and r.link2>=5: ch.add(r.partner2)
        p=sub.path.iloc[0].split('-')
        out.append(dict(arm=arm, model=m,
                        term=sum(c in ch for c in (p[0],p[3])),
                        inter=sum(c in ch for c in (p[1],p[2]))))
    return pd.DataFrame(out)

e_cis = engaged_tbl(kp_old, ['relaxed_b1','relaxed_b2'])
e_str = engaged_tbl(kp_str, ['straddle_b1','straddle_b2'])
v = s20[s20.rod_valid==1]
print('valid open rods: free-term %d/100 | straddle %d/200 | cis %d/200'
      % (len(v), (rod_str.rod_valid==1).sum(), (rod_old[rod_old.arm.isin(['relaxed_b1','relaxed_b2'])].rod_valid==1).sum()))

rows=[]
def cmp3(name, cis, stra, free, dec=2):
    p = stats.mannwhitneyu(stra.dropna(), free.dropna())[1]
    rows.append((name, f'{cis.mean():.{dec}f}', f'{stra.mean():.{dec}f}', f'{free.mean():.{dec}f}', f'{p:.3g}'))

cisv = rod_old[(rod_old.arm.isin(['relaxed_b1','relaxed_b2'])) & (rod_old.rod_valid==1)]
strv = rod_str[rod_str.rod_valid==1]
cmp3('AT-hooks engaged (mean)', cisv.hooks45, strv.hooks45, v.hooks45)
cmp3('DNA straightness', cisv.dna_straight, strv.dna_straight, v.dna_straight, 3)
cmp3('confidence', cisv.confidence, strv.confidence, v.confidence, 4)
cmp3('terminal positions engaged (0-2)', e_cis.term, e_str.term, v.term_engaged)
cmp3('interior positions engaged (0-2)', e_cis.inter, e_str.inter, v.int_engaged)
cmp3('hard clashes', cisv.hard_clash, strv.hard_clash, v.hard_clash, 1)
cmp3('KorA major-groove contacts', cisv.kora_major if 'kora_major' in cisv else pd.Series(dtype=float),
     strv.kora_major if 'kora_major' in strv else pd.Series(dtype=float), v.kora_major, 1)
out = pd.DataFrame(rows, columns=['metric','cis (n=%d)'%len(cisv),'straddle restrained (n=%d)'%len(strv),
                                  'free terminals (n=%d)'%len(v),'p (straddle vs free)'])
out.to_csv('freeterm_vs_restrained.csv', index=False)
print(out.to_string(index=False))

pair = s20.pairing.dropna().str.split(',').explode().str.strip()
print('\npairing of scorable dimers:', dict(pair[pair!='n/a'].value_counts()))
print('both terminals engaged: %d/%d (%.0f%%) | straddle arm %d/%d (%.0f%%)'
      % ((v.term_engaged==2).sum(), len(v), 100*(v.term_engaged==2).mean(),
         (e_str.term==2).sum(), len(e_str), 100*(e_str.term==2).mean()))
