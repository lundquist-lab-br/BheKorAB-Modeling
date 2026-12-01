"""The same cost question for truncated constructs instead of the whole dimer.

Box sizes for the oligomerisation domain and for the DS1 and DS2 fragments
alone, measured from the same-face tetramer, against four sampling scenarios
from uniform windows with a fixed box down to tapered windows with a per-window
box. Writes fragment_pmf_cost.csv, which carries its own header lines naming the
allocation it is judged against.
"""

import pandas as pd
rows=[
 dict(construct="OD 1-48 (both chains)",   atoms_max=48914, gpu_AU_ns=7.2, cpu_AU_ns=57.4),
 dict(construct="DS1 fragment 1-25",       atoms_max=24011, gpu_AU_ns=5.3, cpu_AU_ns=28.2),
 dict(construct="DS2 fragment 22-48",      atoms_max=25225, gpu_AU_ns=5.4, cpu_AU_ns=29.6),
]
sz=pd.DataFrame(rows)
plan=pd.DataFrame([
 dict(scenario="uniform 51 win x 32 ns, fixed box",      ns_eq=1632, per_if_gpu_AU=8650, per_if_cpu_AU=46022),
 dict(scenario="uniform, per-window boxes (-17%)",       ns_eq=1355, per_if_gpu_AU=7180, per_if_cpu_AU=38200),
 dict(scenario="tapered 30 win (0.5/1.0/1.5 A), fixed",  ns_eq=778,  per_if_gpu_AU=4123, per_if_cpu_AU=21940),
 dict(scenario="tapered + per-window boxes",             ns_eq=587,  per_if_gpu_AU=3113, per_if_cpu_AU=16566),
])
plan["both_if_gpu_AU"]=plan.per_if_gpu_AU*2; plan["both_if_cpu_AU"]=plan.per_if_cpu_AU*2
plan["fits_GPU_7817"]=plan.both_if_gpu_AU<7817; plan["fits_CPU_65173"]=plan.both_if_cpu_AU<65173
with open("fragment_pmf_cost.csv","w") as f:
    f.write("# Truncated-fragment PMF cost model, KorB DS1/DS2 (fragments measured from cis_rep1 tetramer)\n")
    f.write("# Remaining Santos Dumont allocation 30 Nov 2026: 7,817.5 GPU AU, 65,173 CPU AU\n# System sizes\n")
    sz.to_csv(f,index=False); f.write("# Sampling scenarios (per interface and both)\n"); plan.to_csv(f,index=False)
print(sz.to_string(index=False)); print(); print(plan.to_string(index=False))
