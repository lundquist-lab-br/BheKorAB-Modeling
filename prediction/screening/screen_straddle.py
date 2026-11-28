"""Run the unchanged rod_screen.screen() over the two straddle arms."""
import os, sys; sys.path.append(os.getcwd())
import glob, os, re
import pandas as pd
from rod_screen import screen

rows = []
for arm, d, chk in [('straddle_b1', 'ens/korab_tet_straddle60_b1', 'check_straddle_b1.csv'),
                    ('straddle_b2', 'ens/korab_tet_straddle60_b2', 'check_straddle_b2.csv')]:
    meta = pd.read_csv(chk).set_index('model')
    for p in sorted(glob.glob(os.path.join(d, '**', 'result_model_*.pdb'), recursive=True)):
        m = int(re.search(r'result_model_(\d+)', p).group(1))
        o = screen(p); o['arm'] = arm; o['model'] = m
        o['confidence'] = float(meta.loc[m].confidence_score)
        o['iptm'] = float(meta.loc[m].iptm)
        rows.append(o)
df = pd.DataFrame(rows)
df.to_csv('rod_screen_straddle.csv', index=False)
print('models screened:', len(df))
print(df.groupby('arm').agg(n=('model','size'), valid_rod=('rod_valid','sum'),
                            med_links=('n_links','median'),
                            clefts2=('clefts_occupied', lambda s:(s==2).sum()),
                            hooks4=('hooks45', lambda s:(s==4).sum())).to_string())
