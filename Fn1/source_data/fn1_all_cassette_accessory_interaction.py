"""Interaction of Pcl1-3 and Jarid2/Aebp2 deletions on cassette junction usage."""
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
groups=["WT","JAKO","P213KO","P213JAKO"]
raw=pd.read_table(root/"fn1_all_cassette_external_panel.tsv.gz")
data=raw[raw.study.eq("SRP187461") & raw.group.isin(groups)].copy()
meta=data[["group","sample_acc"]].drop_duplicates()
assert meta.groupby("group").size().eq(3).all()
screen=pd.read_table(root/"fn1_all_cassette_screen.tsv").set_index("event")
result=screen[["gene"]].copy()
result["min_depth"]=data.groupby("event")[["left_total","right_total"]].min().min(axis=1)
focal,=pd.read_table(root/"fn1_all_cassette_distance_holdouts.tsv").query("gene=='Nap1l4'").event.unique()
choices=list(product(*(meta.loc[meta.group.eq(g),"sample_acc"] for g in groups)))
paths=pd.DataFrame(choices,columns=groups)
for side in ("left","right"):
    inc=data[side+"_inc"]
    depth=data[side+"_total"]
    for scale,value in [("points",100*inc/depth.replace(0,np.nan)),("log_odds",np.log((inc+.5)/(depth-inc+.5)))]:
        wide=data.assign(value=value).pivot(index="event",columns="sample_acc",values="value")
        means=[wide[meta.loc[meta.group.eq(g),"sample_acc"]].mean(axis=1,skipna=False) for g in groups]
        wt,ja,p,pja=means
        label=side+"_"+scale
        result[label+"_intact"]=ja-wt
        result[label+"_pcl_deleted"]=pja-p
        result[label+"_interaction"]=(pja-p)-(ja-wt)
        x=wide.loc[focal]
        paths[label+"_interaction"]=[(x[d]-x[c])-(x[b]-x[a]) for a,b,c,d in choices]
        np.testing.assert_allclose(paths[label+"_interaction"].mean(),result.loc[focal,label+"_interaction"])
for scale in ("points","log_odds"):
    v=result[[s+"_"+scale+"_interaction" for s in ("left","right")]]
    # Rank by the weaker boundary only when the two estimates point the same way.
    score=v.abs().min(axis=1).where(v.iloc[:,0]*v.iloc[:,1]>0,0)
    result[scale+"_rank"]=score.where(result.min_depth>=20).rank(ascending=False,method="min")
result.to_csv(root/"fn1_all_cassette_accessory_interactions.tsv",sep="\t")
paths.to_csv(root/"fn1_all_cassette_nap1l4_interaction_choices.tsv",sep="\t",index=False)
print(result.loc[focal].to_string())
print((result.min_depth>=20).sum())
print(paths.filter(like="interaction").agg(["min","max"]))
