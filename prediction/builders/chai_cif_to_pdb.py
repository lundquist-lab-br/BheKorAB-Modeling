"""Convert Chai-1 CIF outputs to PDB with the same chain convention as the Boltz
ensembles: KorB chains -> A-D, KorA -> E-H, DNA -> I/J, numbered as in the inputs.

Chain identity is assigned by polymer length (89 = KorB, 97 = KorA, nucleotide = DNA),
matching check_ensemble.py's own role inference, and models are renamed
result_model_<n>.pdb so the existing scripts work unchanged.
"""
import glob, os, re
import gemmi

SRC = 'ens/korab_tet_relaxed60_chai'
OUT = os.path.join(SRC, 'pdb')
os.makedirs(OUT, exist_ok=True)
NUC = {'DA', 'DG', 'DT', 'DC'}

def classify(chain):
    res = [r for r in chain]
    names = [r.name for r in res]
    if all(n in NUC for n in names):
        return 'DNA', len(res)
    return ('KorB' if len(res) == 89 else ('KorA' if len(res) == 97 else '?'), len(res))

n_ok = 0
for cif in sorted(glob.glob(os.path.join(SRC, '*.cif'))):
    st = gemmi.read_structure(cif)
    model = st[0]
    korb = []; kora = []; dna = []
    for ch in model:
        kind, n = classify(ch)
        if kind == 'KorB': korb.append(ch.name)
        elif kind == 'KorA': kora.append(ch.name)
        elif kind == 'DNA': dna.append(ch.name)
    # assign new IDs in the canonical order
    newid = {}
    for i, c in enumerate(korb[:4]): newid[c] = 'ABCD'[i]
    for i, c in enumerate(kora[:4]): newid[c] = 'EFGH'[i]
    for i, c in enumerate(dna[:2]): newid[c] = 'IJ'[i]
    if len(newid) != 10:
        print('WARN %s: mapped %d chains (korb %d kora %d dna %d)'
              % (os.path.basename(cif), len(newid), len(korb), len(kora), len(dna)))
        continue
    for ch in model:
        if ch.name in newid:
            ch.name = newid[ch.name]
    # gemmi may need subchain cleanup; write via PDB
    st.setup_entities()
    m = re.search(r'model_idx_(\d+)', cif)
    idx = int(m.group(1)) if m else n_ok
    st.write_pdb(os.path.join(OUT, 'result_model_%d.pdb' % idx))
    n_ok += 1

print('converted %d Chai models -> %s' % (n_ok, OUT))
# quick chain check on the first
first = sorted(glob.glob(os.path.join(OUT, 'result_model_*.pdb')))[0]
chains = {}
for l in open(first):
    if l.startswith('ATOM  '):
        chains.setdefault(l[21], [l[17:20].strip(), 0])
        chains[l[21]][1] = int(l[22:26])
print('first model chains (id: resname_first, resid_max):', {k: v for k, v in sorted(chains.items())})
