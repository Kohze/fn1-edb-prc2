"""H3K27me3 profiles measured in the four Nap1l4 genotype classes."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
raw=pd.read_table(root/"fn1_enah_nap1l4_h3k27me3_intervals.tsv.gz")
data=pd.read_table(root/"fn1_enah_nap1l4_h3k27me3_signal.tsv")
groups=["WT","JAKO","Pcl1-3KO","P213JAKO"]
labels=["WT","JA","Pcl1-3","Pcl1-3 + JA"]
colors=["#4b5360","#176b70","#9c5731","#794c80"]
plt.rcParams.update({"font.size":8,"pdf.fonttype":42,"svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
fig,(a,b)=plt.subplots(2,1,figsize=(7.1,4.7),layout="constrained")
edges=np.arange(143495000,143555001,500)
for group,label,color in zip(groups,labels,colors):
    profiles=[]
    for _,v in raw[raw.group.eq(group)].groupby("accession"):
        profiles.append([np.dot(np.maximum(0,np.minimum(v.end,hi)-np.maximum(v.start,lo)),v.rpm)/(hi-lo) for lo,hi in zip(edges,edges[1:])])
    a.stairs(np.mean(profiles,axis=0),edges/1e6,baseline=None,color=color,label=label,lw=.95)
a.axvspan(143.501348,143.503346,color="#d4c7a6",alpha=.35)
a.axvline(143.518867,color=".3",ls=":",lw=.8)
a.hlines(-.007,143.513578,143.549106,color=".3",lw=2)
a.annotate("Nap1l4",xy=(143.532,-.007),xytext=(0,-8),textcoords="offset points",va="top")
a.set(ylim=(-.039,None),xlabel="Chromosome 7 position (Mb, mm10)",ylabel="Mean RPM coverage")
a.legend(loc="upper right",frameon=False,ncol=2,fontsize=7)
a.set_title("a   H3K27me3 across the locus",loc="left",fontweight="bold")
features=["cassette +/- 2 kb","gene body","TSS +/- 2 kb","neighbor SUZ12 peak"]
for i,(group,color) in enumerate(zip(groups,colors)):
    for j,key in enumerate(features):
        vals=data.query("group==@group and feature==@key").mean_rpm.to_numpy()
        x=j+(i-1.5)*.11
        b.scatter(np.full(len(vals),x),vals,s=15,color=color)
b.set(xticks=range(4),xticklabels=["Cassette +/- 2 kb","Nap1l4 gene","TSS +/- 2 kb","Phlda2 SUZ12 peak"],ylabel="Mean RPM coverage")
b.set_title("b   Individual ChIP libraries",loc="left",fontweight="bold")
for ext in ("pdf","svg"):
    fig.savefig(root/f"fn1_enah_nap1l4_h3k27me3_figure.{ext}")
