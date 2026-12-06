"""Reassign knockout and addback labels and rescore the entire covered panel."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
src=root if (root/"prc2_SRP117246_manifest.tsv").exists() else root.parents[2]/"output/manuscripts/Fn1/source_data"
meta=pd.read_table(src/"prc2_SRP117246_manifest.tsv").set_index("sample_acc")
screen=pd.read_table(root/"fn1_all_cassette_screen.tsv").set_index("event")
counts=pd.read_table(root/"fn1_all_cassette_counts.tsv.gz")
counts=counts[counts.event.isin(screen.index)]
samples=meta.sort_index().index
matrices=[]
for side in ("left","right"):
    value=100*counts[side+"_inc"]/counts[side+"_total"]
    matrices.append(counts.assign(value=value).pivot(index="event",columns="sample_acc",values="value").loc[screen.index,samples])
usage=np.stack(matrices,axis=1)
assert usage.shape==(1254,2,9) and np.isfinite(usage).all()
wt=np.flatnonzero(meta.loc[samples,"group"].eq("WT"))
observed=np.flatnonzero(meta.loc[samples,"group"].eq("EzhDKO"))
pool=np.setdiff1d(np.arange(9),wt)
w=usage[:,:,wt].mean(axis=2)
order_rows=[]
event_rows=[]
distance_allocations=[]
distance_events=None
for ko in combinations(pool,3):
    add=np.setdiff1d(pool,ko)
    k=usage[:,:,ko].mean(axis=2)
    a=usage[:,:,add].mean(axis=2)
    # WT sampling variance cancels when subtracting the two squared distances.
    raw_gain=(w-k)**2-(w-a)**2
    gain=raw_gain-(usage[:,:,ko].var(axis=2,ddof=1)-usage[:,:,add].var(axis=2,ddof=1))/3
    minimum=gain.min(axis=1)
    first,second=np.argsort(-minimum,kind="stable")[:2]
    assigned=np.array_equal(ko,observed)
    distance_allocations.append(dict(knockouts=",".join(samples[list(ko)]),observed=assigned,
                                     first_gene=screen.gene.iloc[first],first_score=minimum[first],
                                     second_gene=screen.gene.iloc[second],second_score=minimum[second]))
    if assigned:
        distance_events=screen[["gene"]].copy()
        for side,idx in [("left",0),("right",1)]:
            distance_events[side+"_gain"]=gain[:,idx]
            distance_events[side+"_raw"]=raw_gain[:,idx]
        distance_events["minimum"]=minimum
    score=((w-k)*(a-k)-usage[:,:,ko].var(axis=2,ddof=1)/3).min(axis=1)
    ordered=np.argsort(-score,kind="stable")
    row=dict(knockouts=",".join(samples[list(ko)]),observed=np.array_equal(ko,observed))
    for rank in [1,2]:
        idx=ordered[rank-1]
        row[f"event_{rank}"]=screen.index[idx]
        row[f"gene_{rank}"]=screen.gene.iloc[idx]
        row[f"score_{rank}"]=score[idx]
    downstream=ordered[~screen.gene.iloc[ordered].isin(["Ezh1","Ezh2"]).to_numpy()]
    for rank in [1,2]:
        idx=downstream[rank-1]
        row[f"non_target_gene_{rank}"]=screen.gene.iloc[idx]
        row[f"non_target_score_{rank}"]=score[idx]
    order_rows.append(row)
    if row["observed"]:
        for rank,idx in enumerate(ordered,1):
            event_rows.append(dict(event=screen.index[idx],gene=screen.gene.iloc[idx],rank=rank,score=score[idx]))
out=pd.DataFrame(order_rows)
out.to_csv(root/"fn1_all_cassette_distinct_permutations.tsv",sep="\t",index=False)
events=pd.DataFrame(event_rows)
previous=pd.read_table(root/"fn1_all_cassette_distinct_knockouts.tsv").groupby("event").distinct_knockouts.min()
np.testing.assert_allclose(events.score,previous.loc[events.event],atol=1e-10)
events["allocations_with_equal_or_larger_max"]=[int((out.score_1>=v-1e-9).sum()) for v in events.score]
events.to_csv(root/"fn1_all_cassette_distinct_ranks.tsv",sep="\t",index=False)
print(events.head(7).to_string(index=False))
print(out[out.observed].to_string(index=False))
print("max and runner-up",[(out[f"score_{n}"]>=out.loc[out.observed,f"score_{n}"].item()-1e-9).sum() for n in (1,2)])

dist=pd.DataFrame(distance_allocations)
dist.to_csv(root/"fn1_all_cassette_distance_allocations.tsv",sep="\t",index=False)
distance_events["rank"]=distance_events.minimum.rank(method="min",ascending=False).astype(int)
distance_events["panel_tail_count"]=[(dist.first_score >= threshold-1e-9).sum() for threshold in distance_events.minimum]
distance_events.sort_values("rank").to_csv(root/"fn1_all_cassette_distance_ranks.tsv",sep="\t")
from fn1_all_cassette_distance_holdout import holdout
holdout(root,usage,screen,samples,wt,observed,np.setdiff1d(pool,observed))
