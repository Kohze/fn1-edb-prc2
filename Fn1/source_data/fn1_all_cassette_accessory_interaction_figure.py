"""Nap1l4 comparison of the four PRC2 accessory-genotype lines."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
event,=pd.read_table(root/"fn1_all_cassette_distance_holdouts.tsv").query("gene=='Nap1l4'").event.unique()
raw=pd.read_table(root/"fn1_all_cassette_external_panel.tsv.gz").query("study=='SRP187461' and event==@event").copy()
choices=pd.read_table(root/"fn1_all_cassette_nap1l4_interaction_choices.tsv")
plt.rcParams.update({"font.size":8,"pdf.fonttype":42,"svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
fig,axes=plt.subplots(1,3,figsize=(7.1,2.95),layout="constrained")
for ax,side,letter in zip(axes[:2],["left","right"],"ab"):
    for offset,color,groups,label in [(-.05,"#176b70",["WT","JAKO"],"Pcl1-3 intact"),(.05,"#a54b27",["P213KO","P213JAKO"],"Pcl1-3 deleted")]:
        means=[]
        for i,g in enumerate(groups):
            sub=raw[raw.group.eq(g)]
            values=100*sub[side+"_inc"]/sub[side+"_total"]
            ax.scatter(i+offset+np.linspace(-.018,.018,len(sub)),values,s=11,color=color,alpha=.62,zorder=3)
            means.append(values.mean())
        ax.plot(np.arange(2)+offset,means,marker="s",ms=3,color=color,lw=1.2,label=label)
    ax.set(xticks=[0,1],xticklabels=["Intact","Deleted"],xlabel="Jarid2 and Aebp2",ylim=(49,94),xlim=(-.2,1.2))
    ax.set_title(f"{letter}   {side.capitalize()} boundary",loc="left",fontweight="bold",fontsize=9)
axes[0].set_ylabel("Nap1l4 inclusion (%)")
axes[0].legend(frameon=False,fontsize=6,loc="lower center")
axes[1].tick_params(labelleft=False)
ax=axes[2]
for j,(side,color) in enumerate([("left","#176b70"),("right","#a54b27")]):
    vals=np.sort(choices[side+"_points_interaction"])
    ax.step(vals,np.arange(1,len(vals)+1)/len(vals),where="post",color=color,label=side.capitalize())
ax.axvline(0,color=".55",ls=":",lw=.8)
ax.set(xlabel="Interaction (percentage points)",ylabel="Cumulative fraction of choices",ylim=(-.02,1.03))
ax.set_title("c   Specimen sensitivity",loc="left",fontweight="bold",fontsize=9)
ax.legend(frameon=False,fontsize=7)
for ext in ("pdf","svg"):
    fig.savefig(root/f"fn1_all_cassette_accessory_interaction_figure.{ext}")
