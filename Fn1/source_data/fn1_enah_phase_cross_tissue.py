"""Age contrasts for each Fn1 splice form under arbitrary completion of unresolved calls."""
from pathlib import Path
from itertools import product
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parent
def read(name):
    p=root/name
    return pd.read_table(p if p.exists() else root.parent/name)
t=read("fn1_long_read_joint_libraries.tsv")
early=["postnatal 4 days","postnatal 14 days"]
adult="adult 2 months"
rows=[]
for tissue,lib in t.groupby("tissue"):
    for stage in early:
        pair=lib[lib.stage.isin([stage,adult])]
        if pair.stage.nunique()!=2:continue
        for A,B in product(["include","skip"],repeat=2):
            col=f"EDA_{A}_EDB_{B}"
            compatible=[f"EDA_{a}_EDB_{b}" for a,b in product([A,"unresolved"],[B,"unresolved"])]
            for weighting in ["reads","specimens"]:
                limits=[]
                for name in [stage,adult]:
                    g=pair[pair.stage.eq(name)]
                    known=g[col]
                    possible=g[compatible].sum(axis=1)
                    if weighting=="reads":
                        limits.extend([known.sum()/g.all_reads.sum(),possible.sum()/g.all_reads.sum()])
                    else:
                        # With zero assigned reads a specimen gives the trivial [0,1] range.
                        limits.extend([(known/g.all_reads).fillna(0).mean(),(possible/g.all_reads).fillna(1).mean()])
                lo,hi,al,ah=np.array(limits)*100
                rows.append([tissue,stage,A,B,weighting,lo,hi,al,ah,al-hi,ah-lo])
o=pd.DataFrame(rows,columns=["tissue","early","EDA","EDB","weighting","early_low","early_high","adult_low","adult_high","delta_low","delta_high"])
o.to_csv(root/"fn1_enah_phase_cross_tissue.tsv",sep="\t",index=False)
print(o.query("weighting=='reads' and EDA=='skip' and EDB=='skip'").round(1).to_string(index=False))
print(o.query("weighting=='reads' and (delta_low>0 or delta_high<0)").round(1).to_string(index=False))
from scipy.stats import beta
def limits(k,n):
    # Four one-sided bounds jointly cover the two stage identification intervals.
    alpha=.05/4
    return (beta.ppf(alpha,k,n-k+1) if k else 0,
            beta.ppf(1-alpha,k+1,n-k) if k<n else 1)
double=o.query("weighting=='reads' and EDA=='skip' and EDB=='skip'").copy()
aux=[]
for r in double.itertuples():
    stage_stats=[]
    for stage in [r.early,adult]:
        g=t[t.tissue.eq(r.tissue)&t.stage.eq(stage)]
        n=g.all_reads.sum()
        known=g.EDA_skip_EDB_skip.sum()
        possible=g[["EDA_skip_EDB_skip","EDA_skip_EDB_unresolved","EDA_unresolved_EDB_skip","EDA_unresolved_EDB_unresolved"]].sum().sum()
        stage_stats.append((n,g.resolved.sum(),known,possible,limits(known,n)[0],limits(possible,n)[1]))
    a,b=stage_stats
    aux.append([r.tissue,r.early,*a[:4],*b[:4],100*(b[2]/b[1]-a[2]/a[1]),r.delta_low,r.delta_high,100*(b[4]-a[5]),100*(b[5]-a[4])])
unc=pd.DataFrame(aux,columns=["tissue","early","early_n","early_resolved","early_known","early_possible","adult_n","adult_resolved","adult_known","adult_possible","resolved_change","delta_low","delta_high","read_lower95","read_upper95"])
unc.to_csv(root/"fn1_enah_phase_cross_tissue_sampling.tsv",sep="\t",index=False)
print(unc.round(1).to_string(index=False))
from itertools import combinations
def perm_p(y,older,sex):
    # Ties included. Enumerate age-label allocations preserving age counts within sex.
    choices=[]
    for group in np.unique(sex):
        ix=np.flatnonzero(sex==group)
        choices.append(list(combinations(ix,int(older[ix].sum()))))
    obs=y[older].mean()-y[~older].mean()
    diffs=[]
    for assignment in product(*choices):
        selected=np.zeros(len(y),bool)
        selected[[i for z in assignment for i in z]]=True
        diffs.append(y[selected].mean()-y[~selected].mean())
    return obs,np.mean(np.array(diffs)>=obs-1e-12),len(diffs)
perm=[]
for r in double.itertuples():
    g=t[t.tissue.eq(r.tissue)&t.stage.isin([r.early,adult])].copy()
    older=g.stage.eq(adult).to_numpy()
    lo=(g.EDA_skip_EDB_skip/g.all_reads).fillna(0).to_numpy()
    hi=(g[["EDA_skip_EDB_skip","EDA_skip_EDB_unresolved","EDA_unresolved_EDB_skip","EDA_unresolved_EDB_unresolved"]].sum(axis=1)/g.all_reads).fillna(1).to_numpy()
    for label,y in [("least favorable",np.where(older,lo,hi)),("most favorable",np.where(older,hi,lo))]:
        effect,p,count=perm_p(y,older,g.sex.to_numpy())
        perm.append([r.tissue,r.early,label,len(g),effect*100,p,count])
per=pd.DataFrame(perm,columns=["tissue","early","completion","biosamples","difference_points","one_sided_p","allocations"])
per.to_csv(root/"fn1_enah_phase_cross_tissue_specimen_tests.tsv",sep="\t",index=False)
print(per.query("tissue=='gastrocnemius'").to_string(index=False))
