"""Base-pair contact footprint of the KorA dimer on the kor box: which base pairs
each reading-face residue touches, per replica.
Writes kora_dna_readout_footprint.csv.
"""
import MDAnalysis as mda, numpy as np, pandas as pd, warnings
from MDAnalysis.lib.distances import distance_array, capped_distance
warnings.simplefilter('ignore')

PSF = {
    1: KORAB_DATA + "/KorA_dimer_DNA_b250/strided_26nov/kora_rep1_nowat.psf",
    2: KORAB_DATA + "/KorA_dimer_DNA_b250/strided_26nov/kora_rep1_nowat.psf",
    3: KORAB_DATA + "/KorA_dimer_DNA_b250/strided_26nov/kora_rep1_nowat.psf",
}
DCD = {
    1: KORAB_DATA + "/KorA_dimer_DNA_b250/strided_26nov/kora_rep1_prod.dcd",
    2: KORAB_DATA + "/KorA_dimer_DNA_b250/strided_26nov/kora_rep2_prod.dcd",
    3: KORAB_DATA + "/KorA_dimer_DNA_b250/strided_26nov/kora_rep3_prod.dcd",
}

base_contacts={}
for rep in (1,2,3):
    u=mda.Universe(PSF[rep], DCD[rep])
    t=0.1+0.1*np.arange(len(u.trajectory)); keep=np.where(t>=10.0)[0]
    prot=u.select_atoms('segid PROA PROB and not name H*')
    read=u.select_atoms('segid PROA PROB and resid 52 63 27 51 and not name H*')
    bases={}
    for i in range(1,21):
        bases[i]=set(u.select_atoms(f"(segid DNAA and resid {i}) or (segid DNAB and resid {21-i}) "
                                    f"and not name H* and not name P O1P O2P O5' C5' C4' O4' C3' O3' C2' C1'").indices)
    cnt={i:0 for i in range(1,21)}; cntread={i:0 for i in range(1,21)}
    for fi in keep:
        u.trajectory[fi]; box=u.dimensions
        for grp,store in ((prot,cnt),(read,cntread)):
            dnab=u.select_atoms('segid DNAA DNAB and not name H*')
            pairs=capped_distance(grp.positions, dnab.positions, max_cutoff=4.0, box=box, return_distances=False)
            if len(pairs)==0: continue
            near=set(dnab[np.unique(pairs[:,1])].indices)
            for i in range(1,21):
                if near & bases[i]: store[i]+=1
    n=len(keep)
    base_contacts[rep]=(np.array([cnt[i]/n for i in range(1,21)]), np.array([cntread[i]/n for i in range(1,21)]))
bc=pd.DataFrame({f'rep{r}_anyprot':base_contacts[r][0] for r in (1,2,3)}, index=range(1,21))
bc['mean_readout_face']=np.mean([base_contacts[r][1] for r in (1,2,3)],axis=0).round(2)
bc['mean_anyprot']=bc[[f'rep{r}_anyprot' for r in (1,2,3)]].mean(axis=1).round(2)
bc.to_csv('kora_dna_readout_footprint.csv')