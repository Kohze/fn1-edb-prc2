"""Separate within-molecule association from variation in exon inclusion across ages."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
root=Path(__file__).resolve().parent
src=root/"fn1_long_read_joint_libraries.tsv"
if not src.exists():src=root.parent/src.name
d=pd.read_table(src).query("tissue=='gastrocnemius'").copy()
stages=["postnatal 4 days","postnatal 10 days","postnatal 14 days","postnatal 25 days","postnatal 36 days","adult 2 months","adult 18-20 months"]
d["stage"]=pd.Categorical(d.stage,categories=stages,ordered=True)
assert len(d)==28 and d.stage.value_counts().eq(4).all() and d.biosample.is_unique
d["both"]=d.EDA_include_EDB_include
d["A"]=d.both+d.EDA_include_EDB_skip
d["B"]=d.both+d.EDA_skip_EDB_include
assert (d.resolved==d.A+d.B-d.both+d.EDA_skip_EDB_skip).all()
def expected(g):
    return (g.A*g.B/g.resolved).sum()
def test(g):
    # Conditional null fixes the exon margins in each stratum.
    prob=np.array([1.])
    for r in g.itertuples():
        x=np.arange(min(r.A,r.B)+1)
        prob=np.convolve(prob,hypergeom.pmf(x,r.resolved,r.A,r.B))
    assert np.isclose(prob.sum(),1)
    observed=g.both.sum()
    return min(1.,2*min(prob[:observed+1].sum(),prob[observed:].sum()))
fields=["A","B","both","resolved","all_reads"]
summary=d.groupby("stage",observed=True)[fields].sum()
summary["double_skip_fraction"]=(summary.resolved-summary.A-summary.B+summary.both)/summary.resolved
summary["specimens"]=d.groupby("stage",observed=True).size()
summary.to_csv(root/"fn1_enah_phase_ages.tsv",sep="\t")
rows=[]
for label,g in [("all",d),("female",d[d.sex.eq("female")]),("male",d[d.sex.eq("male")]),("depth >=10",d[d.resolved.ge(10)]),("without P4",d[d.stage.ne(stages[0])])]:
    whole=g[fields].sum().to_frame().T
    bystage=g.groupby("stage",observed=True)[fields].sum()
    n=g.resolved.sum()
    obs=g.both.sum()
    p0,p1,p2=(expected(t) for t in (whole,bystage,g))
    rows.append([label,len(g),n,obs,p0,p1,p2,100*(p1-p0)/n,100*(p2-p1)/n,100*(obs-p2)/n,test(whole),test(bystage),test(g)])
out=pd.DataFrame(rows,columns=["subset","specimens","resolved","both","expected_pooled","expected_age","expected_specimen","between_age_points","between_specimens_within_age_points","within_specimen_points","pooled_p","age_conditioned_p","specimen_conditioned_p"])
out.to_csv(root/"fn1_enah_phase_age_decomposition.tsv",sep="\t",index=False)
print(summary.to_string())
print(out.round(4).to_string(index=False))
from scipy.stats import binomtest
dev=d.both-d.A*d.B/d.resolved
inform=(d.A>0)&(d.A<d.resolved)&(d.B>0)&(d.B<d.resolved)
assert (abs(dev[~inform])<1e-10).all()
d["excess_count"]=dev
d["informative_margins"]=inform
d["excess_points"]=100*dev/d.resolved
d[["biosample","stage","sex",*fields,"informative_margins","excess_count","excess_points"]].to_csv(root/"fn1_enah_phase_age_specimens.tsv",sep="\t",index=False)
nonnull=dev[abs(dev)>1e-10]
print("Sign counts",sum(nonnull>0),len(nonnull),binomtest(sum(nonnull>0),len(nonnull)).pvalue)
for stage,g in d.groupby("stage",observed=True):
    print(stage,round(g.excess_count.sum(),3),test(d[d.stage.ne(stage)]))
# Partial calls constrain the possible double-skip fraction among all assigned Fn1 reads.
compatible=["EDA_skip_EDB_skip","EDA_skip_EDB_unresolved","EDA_unresolved_EDB_skip","EDA_unresolved_EDB_unresolved"]
d["known_double_skip"]=d.EDA_skip_EDB_skip
d["possible_double_skip"]=d[compatible].sum(axis=1)
assert (d.known_double_skip<=d.possible_double_skip).all() and (d.possible_double_skip<=d.all_reads).all()
def add_bounds(g):
    g=g.copy()
    g["lower"]=g.known_double_skip/g.all_reads
    g["upper"]=g.possible_double_skip/g.all_reads
    return g
bounds=add_bounds(d.groupby("stage",observed=True)[["known_double_skip","possible_double_skip","all_reads"]].sum())
bounds.to_csv(root/"fn1_enah_phase_age_missing_bounds.tsv",sep="\t")
add_bounds(d)[["biosample","stage","known_double_skip","possible_double_skip","all_reads","lower","upper"]].to_csv(root/"fn1_enah_phase_age_missing_specimens.tsv",sep="\t",index=False)
print(bounds.round(3))

# Check bounds against transcript-level assigned counts independently of the library pivot.
src=root/"fn1_long_read_models.tsv.gz"
if not src.exists():src=root.parent/src.name
for stage,g in pd.read_table(src).query("tissue=='gastrocnemius'").groupby("stage"):
    definite=g.EDA.eq("skip") & g.EDB.eq("skip")
    possible=~g.EDA.eq("include") & ~g.EDB.eq("include")
    assert [g.loc[definite,"reads"].sum(),g.loc[possible,"reads"].sum(),g.reads.sum()]==bounds.loc[stage,["known_double_skip","possible_double_skip","all_reads"]].tolist()
bysex=add_bounds(d.groupby(["sex","stage"],observed=True)[["known_double_skip","possible_double_skip","all_reads"]].sum())
bysex.to_csv(root/"fn1_enah_phase_age_missing_sex.tsv",sep="\t")
