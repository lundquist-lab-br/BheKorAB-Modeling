import sys, os
sys.path.insert(0, 'ana')
import numpy as np, pandas as pd
from times import ds1_times

Zd = dict(np.load('ds1_hbond21.npz'))
RESd = list(Zd['res']); seld = [RESd.index(r) for r in range(18, 23)]
RUNS = ['v3 KCl rep1', 'v4 KCl rep1', 'v4 KCl rep2', 'v4 KCl rep3',
        'v3 KCl+Mg rep1', 'v4 KCl+Mg rep1', 'v4 KCl+Mg rep2', 'v4 KCl+Mg rep3']
bd = pd.read_csv('korb_ds1_bend_timeseries.csv')

rows = []
for r in RUNS:
    h = Zd[f'h|{r}']
    tg = ds1_times(r); tg = tg[tg <= 140.0 + 1e-4]
    assert len(tg) == h.shape[0], (r, len(tg), h.shape)
    m = tg > 10
    for i, p in enumerate('AB'):
        br = (h[:, i, seld] > 5.0).any(1)[m]
        d = bd[(bd.run == r) & (bd.protomer == p) & (bd.t_ns > 10)]
        rows.append((r, p, round(float(br.mean()), 3), round(float(d.bend_deg.mean()), 1),
                     round(float(d.bend_deg.max()), 1)))
s = pd.DataFrame(rows, columns=['run', 'protomer', 'frac_hbond_broken', 'mean_bend_deg', 'max_bend_deg'])
s.to_csv('korb_ds1_bend_summary.csv', index=False)
print(s.to_string(index=False))
c = pd.read_csv('korb_ds1_ion_concentration.csv')
print()
print(c.groupby('ion')[['shell_conc_M', 'bulk_conc_M']].agg(['min', 'max']).round(4).to_string())
