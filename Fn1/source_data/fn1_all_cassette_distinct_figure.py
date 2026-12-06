"""Shared-knockout sensitivity for directional recovery in the cassette screen."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
data=pd.read_table(root/"fn1_all_cassette_distinct_knockouts.tsv")
hits=pd.read_table(root/"fn1_all_cassette_screen.tsv").query("returned").event
plt.rcParams.update({"font.size":8,"pdf.fonttype":42,"svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
fig,axes=plt.subplots(2,2,figsize=(7.1,5.8),layout="constrained")
a,b=axes[0]
for key,label,color in [("group_means","Same knockout mean","#ac4e2c"),("distinct_knockouts","Distinct knockouts","#19676a")]:
    minima=data.groupby("event")[key].min()
    levels=np.unique(np.r_[0,minima[(minima>1e-10)&(minima<600)],600])
    counts=len(minima)-np.searchsorted(np.sort(minima),np.maximum(levels,1e-10),side="right")
    a.step(levels,counts,where="post",color=color,label=label)
a.set(xscale="symlog",xlim=(0,600),yscale="symlog",ylim=(0,400),xticks=[0,1,10,100,500],xticklabels=["0","1","10","100","500"],yticks=[0,1,10,100,300],yticklabels=["0","1","10","100","300"],xlabel="Product threshold (squared percentage points)",ylabel="Exons above threshold at both boundaries")
a.legend(frameon=False,fontsize=7)
a.set_title("a   All 1,254 screened exons",loc="left",fontweight="bold")
focal=data[data.event.isin(hits)].sort_values(["gene","boundary"])
y=np.arange(len(focal))
b.hlines(y,focal.min_assignment,focal.max_assignment,color=".65",lw=1)
b.scatter(focal.group_means,y+.08,color="#ac4e2c",marker="s",s=18,label="Same knockout mean")
b.scatter(focal.distinct_knockouts,y-.08,color="#19676a",s=18,label="Distinct knockouts")
b.axvline(0,color=".55",lw=.8,ls=":")
b.set(yticks=y,yticklabels=[f"{r.gene} {r.boundary}" for r in focal.itertuples()],ylim=(4.3,-.6),xlabel="Directional product (squared percentage points)")
b.legend(loc="lower right",frameon=False,fontsize=7)
b.set_title("b   Two screening hits",loc="left",fontweight="bold")
c,d=axes[1]
ranked=pd.read_table(root/"fn1_all_cassette_distinct_ranks.tsv").head(3)
screen=pd.read_table(root/"fn1_all_cassette_screen.tsv").set_index("event")
for row in ranked.itertuples():
    event=screen.loc[row.event]
    for j,key in enumerate(["left","right"]):
        y=[event[key+"_"+group] for group in ["wt","ko","addback"]]
        color={"Ezh2":"#554771","Fn1":"#a54b27","Enah":"#146c70"}[row.gene]
        c.plot(np.arange(3)+j*.045,y,ls=["-","--"][j],marker=["o","^"][j],color=color,ms=3,lw=1,label=row.gene if j==0 else None)
c.set(xticks=[0,1,2],xticklabels=["Wild type","Knockout","Addback"],ylabel="Junction inclusion (%)",ylim=(-3,103))
c.legend(frameon=False,fontsize=7,ncol=3,loc="upper center")
c.set_title("c   Top three directional scores",loc="left",fontweight="bold")
alloc=pd.read_table(root/"fn1_all_cassette_distinct_permutations.tsv")
for i,row in enumerate(alloc.sort_values("score_1").itertuples()):
    color="#a54b27" if row.observed else ".70"
    d.plot([i,i],[row.non_target_score_1,row.score_1],color=color,lw=1)
    d.scatter(i,row.score_1,facecolor="white",edgecolor=color,s=15)
    d.scatter(i,row.non_target_score_1,color=color,s=7)
d.set(xticks=[0,4,9,14,19],xticklabels=[1,5,10,15,20],xlabel="Label allocations ordered by panel maximum",ylabel="Largest directional score")
d.set_title("d   All 20 label allocations",loc="left",fontweight="bold")
for ext in ("pdf","svg"):
    fig.savefig(root/f"fn1_all_cassette_distinct_figure.{ext}")
