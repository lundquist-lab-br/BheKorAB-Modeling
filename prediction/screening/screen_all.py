import os, sys
sys.path.append(os.getcwd())
import glob, re
import pandas as pd
from hook_geom import analyse

JOBS = [('hex_b1', 'ens/korab_hex_alt100_b1', 'check_hex_b1.csv'),
        ('hex_b2', 'ens/korab_hex_alt100_b2', 'check_hex_b2.csv'),
        ('tet_strfree', 'ens/korab_tet_strfree60_s20', 'check_s20.csv')]
rows = []
for arm, d, chk in JOBS:
    meta = pd.read_csv(chk).set_index('model')
    for p in sorted(glob.glob(os.path.join(d, 'result_model_*.pdb'))):
        m = int(re.search(r'result_model_(\d+)', p).group(1))
        o = analyse(p)
        o['arm'] = arm
        o['model'] = m
        o['confidence'] = float(meta.loc[m].confidence_score)
        o['iptm'] = float(meta.loc[m].iptm)
        rows.append(o)
pd.DataFrame(rows).to_csv('final_screen.csv', index=False)
print('done', len(rows))
