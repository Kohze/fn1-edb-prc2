"""Compare core and accessory PRC2 knockout responses on common WT libraries."""
from pathlib import Path
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parent
raw=pd.read_table(root/"fn1_all_cassette_external_panel.tsv.gz").query("study=='SRP187461'").copy()
screen=pd.read_table(root/"fn1_all_cassette_screen.tsv").set_index("event")
for side in ("left","right"):
    raw[side]=100*raw[side+"_inc"]/raw[side+"_total"].replace(0,np.nan)
accessory=sorted(set(raw.group)-{"WT","Suz12KO"})
rows=[]
for group in accessory:
    subset=raw[raw.group.isin(["WT","Suz12KO",group])]
    out=screen[["gene"]].copy()
    out["accessory"]=group
    out["min_depth"]=subset.groupby("event")[["left_total","right_total"]].min().min(axis=1)
    terms=[]
    for side in ("left","right"):
        direction=np.sign(screen[side+"_ko"]-screen[side+"_wt"])
        z=subset.groupby(["event","group"])[side].mean().unstack()
        out[side+"_core"]=z.Suz12KO-z.WT
        out[side+"_accessory"]=z[group]-z.WT
        terms.extend([out[side+"_core"]*direction,-out[side+"_accessory"]*direction])
    out["opposed"]=pd.concat(terms,axis=1).min(axis=1,skipna=False)
    out["eligible"]=(out.min_depth>=20)&(screen.left_ko!=screen.left_wt)&(screen.right_ko!=screen.right_wt)
    out["rank"]=out.opposed.where(out.eligible).rank(ascending=False,method="min")
    rows.append(out)
d=pd.concat(rows).reset_index()
d.to_csv(root/"fn1_all_cassette_core_accessory.tsv",sep="\t",index=False)
h=pd.read_table(root/"fn1_all_cassette_distance_holdouts.tsv").query("gene=='Nap1l4'").event.unique()
print(d[d.event.isin(h)].round(2).to_string(index=False))
print(d.groupby("accessory").eligible.sum())
