"""Compare the four tetramer arms plus the 100 bp hexamer, and filter on
AT-hooks bound in the minor groove.

rgr_engaged counts KorB chains whose Arg66-Gly67-Arg68 motif is within 4 A of a
minor-groove acceptor (purine N3 / pyrimidine O2). 4 KorB per tetramer model,
6 per hexamer model.
"""
import pandas as pd

ARMS = [('v0_allwedge', 'check_tet_v0_allwedge.csv', 'wedge on all 4 KorA', 4),
        ('v1_noKorA', 'check_tet_v1_noKorA.csv', 'no KorA restraints', 4),
        ('v2_oneside', 'check_tet_v2_oneside.csv', 'wedge on 2 of 4 KorA', 4),
        ('v3_bothsides', 'check_tet_v3_bothsides.csv', 'wedge 2 + far-face 2', 4),
        ('hex_100bp', 'check_hex_100bp.csv', 'hexamer, 100 bp', 6)]

summ = []
allrows = []
for name, f, desc, nb in ARMS:
    d = pd.read_csv(f)
    d['arm'] = name
    allrows.append(d)
    eng = d[d.rgr_engaged > 0]
    summ.append(dict(
        arm=name, restraints=desc, n=len(d),
        best_conf=round(d.confidence_score.max(), 3),
        median_conf=round(d.confidence_score.median(), 3),
        any_hook_pct=round(100 * (d.rgr_engaged > 0).mean(), 1),
        hooks_engaged_pct=round(100 * d.rgr_engaged.sum() / (nb * len(d)), 1),
        median_hooks=int(d.rgr_engaged.median()),
        max_hooks=int(d.rgr_engaged.max()),
        all_hooks_n=int((d.rgr_engaged == nb).sum()),
        median_straight=round(d.dna_straight.median(), 3),
        median_tilt=round(d.tilt_max.median(), 1),
        median_clash=int(d.clash20.median()),
        constraints=round(d.constraints_satisfied.median(), 0)))
s = pd.DataFrame(summ)
s.to_csv('arm_comparison.csv', index=False)
print('=== all models')
print(s.to_string(index=False))

print('\n=== filtered: models with AT-hooks in the minor groove')
rows = []
for name, f, desc, nb in ARMS:
    d = pd.read_csv(f)
    for thr in ([2, 3, 4] if nb == 4 else [2, 4, 6]):
        e = d[d.rgr_engaged >= thr]
        if not len(e):
            continue
        rows.append(dict(arm=name, min_hooks=thr, n=len(e),
                         pct=round(100 * len(e) / len(d), 1),
                         best_conf=round(e.confidence_score.max(), 3),
                         median_straight=round(e.dna_straight.median(), 3),
                         median_tilt=round(e.tilt_max.median(), 1),
                         clash_free=int((e.clash20 == 0).sum()),
                         median_plddt=round(e.plddt_prot.median(), 1)))
fl = pd.DataFrame(rows)
fl.to_csv('arm_comparison_filtered.csv', index=False)
print(fl.to_string(index=False))

print('\n=== best model per arm among those with >=half the hooks engaged, clash-free preferred')
best = []
for name, f, desc, nb in ARMS:
    d = pd.read_csv(f)
    e = d[d.rgr_engaged >= nb // 2]
    if not len(e):
        continue
    cf = e[e.clash20 == 0]
    pick = (cf if len(cf) else e).nlargest(1, 'confidence_score').iloc[0]
    best.append(dict(arm=name, model=int(pick.model), hooks=int(pick.rgr_engaged),
                     topology=pick.topology, clefts=int(pick.clefts_occupied),
                     constraints='%d/%d' % (pick.constraints_satisfied, pick.constraints_total),
                     straight=pick.dna_straight, tilt_max=pick.tilt_max,
                     clash20=int(pick.clash20), worst_A=pick.worst_A,
                     plddt=pick.plddt_prot, confidence=round(pick.confidence_score, 3),
                     clash_free_available=int(len(cf))))
b = pd.DataFrame(best)
b.to_csv('arm_best_models.csv', index=False)
print(b.to_string(index=False))
pd.concat(allrows).to_csv('all_arms_models.csv', index=False)
