"""Allocation cost of a DS1/DS2 free-energy calculation, by route.

System sizes are computed from the boxes a PMF or an FEP leg would need, then
converted to allocation units with the throughput measured on this project's own
boxes (40 ns/day per GPU for the dimer-plus-pull box, 21 ns/day on 48 CPU
cores). Routes compared: umbrella sampling at three levels of ambition,
standard-state restraint legs, steered MD with Jarzynski, and alchemical FEP for
one mutation. Writes ds1_ds2_freeenergy_cost_model.csv with the cost of each
route as a percentage of the allocation remaining on 30 November 2026.

This is a planning table, not a result: it says what was affordable, which is
why no PMF was run.
"""

import numpy as np, pandas as pd
def atoms(dims, prot_atoms):
    V=np.prod(dims); nw=(V-prot_atoms*10.0)*0.0334
    return prot_atoms+3*nw+0.06*nw, nw
pull_box = atoms([113,58,73], 1616)      # PMF: dimer + 25 A pull room
fep_cplx = atoms([113,58,48], 1616)      # FEP bound leg: dimer only
fep_free = atoms([96,48,48],  808)       # FEP free leg: single 1-48 helix
for n,(N,w) in [("PMF dimer+pull",pull_box),("FEP bound leg",fep_cplx),("FEP free leg",fep_free)]:
    print(f"{n:16s} {N:7.0f} atoms ({w:.0f} waters)")

# throughput model: NAMD3 GPU-resident, 1 V100 + 12 cores; latency-bound at small N
def nsday_gpu(N): return np.interp(N,[20e3,50e3,89e3,105e3,146e3],[55,40,71*0.85,36,65*0.85])
# use the conservative branch measured on these boxes (36-43 ns/day at 50k)
rate = {"PMF dimer+pull":40., "FEP bound leg":46., "FEP free leg":55.}
AU_gpu = {k: 12*24/v for k,v in rate.items()}          # 12 cores billed per GPU
rate_cpu = {"PMF dimer+pull":21., "FEP bound leg":24., "FEP free leg":30.}   # 48 cores
AU_cpu = {k: 48*24/v for k,v in rate_cpu.items()}
print("\nAU/ns GPU:", {k:round(v,1) for k,v in AU_gpu.items()})
print("AU/ns CPU:", {k:round(v,0) for k,v in AU_cpu.items()})


import pandas as pd
rows=[]
def add(route,detail,ns,sysk):
    rows.append(dict(route=route, spec=detail, ns_total=ns,
                     gpu_AU=round(ns*AU_gpu[sysk]), cpu_AU=round(ns*AU_cpu[sysk]),
                     gpu_node_days=round(ns/rate[sysk]/4,1)))
S="PMF dimer+pull"
add("US / REUS PMF — scoping","26 windows @1.0 A x (2 eq + 20 ns)",26*22,S)
add("US / REUS PMF — publication","51 windows @0.5 A x (2 eq + 30 ns)",51*32,S)
add("US / REUS PMF — converged","51 windows @0.5 A x (2 eq + 50 ns), 2 directions",51*52,S)
add("Standard-state restraint legs","6 restraints x 12 lambda x 4 ns (+30% eq)",int(6*12*4*1.3),S)
add("Steered MD + Jarzynski","50 independent 10 ns pulls",500,S)
add("Alchemical FEP, 1 mutation (bound leg)","24 lambda x 5 ns x 3 replicas",24*5*3,"FEP bound leg")
add("Alchemical FEP, 1 mutation (free leg)","24 lambda x 5 ns x 3 replicas",24*5*3,"FEP free leg")
df=pd.DataFrame(rows)
df["pct_of_GPU_left"]=(df.gpu_AU/7817.5*100).round(0)
df["pct_of_CPU_left"]=(df.cpu_AU/65173*100).round(0)
print(df.to_string(index=False))
df.to_csv("ds1_ds2_freeenergy_cost_model.csv",index=False)
pmf_pub=51*32; print("\nBoth interfaces, publication PMF: %d ns -> %d GPU AU (%.1fx the %d AU left)"%(2*pmf_pub,2*pmf_pub*AU_gpu[S],2*pmf_pub*AU_gpu[S]/7817.5,7817.5))
print("Both interfaces, scoping PMF: %d ns -> %d GPU AU"%(2*26*22, 2*26*22*AU_gpu[S]))
print("One mutation ddG (both legs, 3 reps): %d ns -> %d GPU AU"%(2*360, 360*AU_gpu['FEP bound leg']+360*AU_gpu['FEP free leg']))
print("Wall clock, publication PMF one interface on 8 GPUs: %.1f days"%(pmf_pub/(8*40)))
