import re, yaml, collections
import pandas as pd

FILES = {'dimer_2+2_20bp': 'boltz_korab_dimer.yaml',
         'tetramer_4+4_40bp': 'boltz_korab_tetramer.yaml',
         'hexamer_6+6_60bp': 'boltz_korab_hexamer.yaml'}

PAT = r'token1: \[(\w), (\d+)\]\s*\n\s*token2: \[(\w), (\d+)\]\s*\n\s*max_distance: ([\d.]+)'

rows = []
roles_by_file = {}
for cons, f in FILES.items():
    txt = open(f).read()
    d = yaml.safe_load(txt)
    role = {}
    for ent in d['sequences']:
        k = list(ent)[0]
        v = ent[k]
        if k == 'protein':
            n = len(v['sequence'])
            role[v['id']] = 'KorB' if n == 89 else ('KorA' if n == 97 else '?')
        else:
            role[v['id']] = 'DNA'
    roles_by_file[cons] = role
    for a, r1, b, r2, md in re.findall(PAT, txt):
        r1, r2 = int(r1), int(r2)
        ra, rb = role[a], role[b]
        if ra == 'KorB' and rb == 'KorB':
            cls = 'DS1' if max(r1, r2) <= 24 else ('DS2' if max(r1, r2) <= 48 else 'KorB-other')
        elif ra == 'KorA' and rb == 'KorA':
            cls = 'KorA dimer'
        else:
            cls = 'cleft KorA-KorB linker'
        rows.append(dict(construct=cons, cls=cls, chain1=a, role1=ra, resid1=r1,
                         chain2=b, role2=rb, resid2=r2, max_dist_A=float(md)))

df = pd.DataFrame(rows)
df.to_csv('constrained_residues.csv', index=False)
print(df.groupby(['construct', 'cls']).size().to_string())
print()

def per_chain(sub):
    pr = collections.defaultdict(set)
    for _, r in sub.iterrows():
        pr[(r.chain1, r.role1)].add(r.resid1)
        pr[(r.chain2, r.role2)].add(r.resid2)
    return pr

for cons in FILES:
    sub = df[df.construct == cons]
    print(cons, 'chains:', roles_by_file[cons])
    for (c, ro), v in sorted(per_chain(sub).items()):
        print('   chain %s (%s): %s' % (c, ro, sorted(v)))
    print()

with open('constrained_residues.vmd', 'w') as fh:
    fh.write('# Boltz-2 KorAB contact constraints: the restrained residues\n')
    fh.write('# usage:  vmd result_model_0.pdb -e constrained_residues.vmd\n')
    fh.write('# resids are 1-based, exactly as given in the YAML; chains are author IDs\n\n')
    for cons in FILES:
        sub = df[df.construct == cons]
        sel = ' or '.join('(chain %s and resid %s)' % (c, ' '.join(str(x) for x in sorted(v)))
                          for (c, ro), v in sorted(per_chain(sub).items()))
        fh.write('# ---- %s\nset sel_%s "%s"\n\n' % (cons, cons.split('_')[0], sel))
    fh.write('''# example: licorice on the constrained residues over a cartoon
mol delrep 0 top
mol representation NewCartoon
mol color Chain
mol selection "all"
mol addrep top
mol representation Licorice 0.3 12 12
mol color ColorID 1
mol selection $sel_dimer
mol addrep top
''')
print('wrote constrained_residues.csv and constrained_residues.vmd')
