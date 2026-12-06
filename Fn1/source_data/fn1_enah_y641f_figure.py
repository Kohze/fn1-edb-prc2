"""Plot within-library Fn1 exon contrasts across genotypes and culture conditions."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
t=pd.read_table(root/"fn1_enah_y641f_rna_libraries.tsv")
fig,grid=plt.subplots(2,2,figsize=(7.1,5.9),layout="constrained")
axes=grid.ravel()
colors={"WT":"#44444a","Y641F":"#ae582b"}
stats=[]
for j,culture in enumerate(["serum","2i"]):
    a=axes[j]
    g=t[t.culture.eq(culture)]
    for k,genotype in enumerate(colors):
        z=g[g.genotype.eq(genotype)]
        for i,(sample,lib) in enumerate(z.groupby("sample_acc")):
            x=k+.07*(i-(z.sample_acc.nunique()-1)/2)
            for side,marker,offset in [("left","o",-.015),("right","^",.015)]:
                v=lib.set_index("exon").loc[["EDA","EDB"]]
                a.plot([x-.14+offset,x+.14+offset],v[side+"_psi"],color=colors[genotype],alpha=.5,lw=.8)
                a.scatter([x-.14+offset,x+.14+offset],v[side+"_psi"],s=16,color=colors[genotype],marker=marker)
    a.set(xticks=[-.14,.14,.86,1.14],xticklabels=["EDA","EDB","EDA","EDB"],ylim=(-3,104),ylabel="Inclusion (%)")
    a.set_title(f"{'ab'[j]}   {culture} culture",loc="left",fontsize=10)
    for filt in [False,True]:
        h=g.copy()
        if filt:
            keep=h.groupby("sample_acc")[["left_total","right_total"]].min().min(axis=1)>=20
            h=h[h.sample_acc.isin(keep[keep].index)]
        for side in ["left","right"]:
            w=h.pivot(index=["genotype","sample_acc"],columns="exon",values=side+"_psi")
            delta=w.loc["Y641F"].mean()-w.loc["WT"].mean()
            stats.append([culture,filt,side,len(w.loc["WT"]),len(w.loc["Y641F"]),delta.EDA,delta.EDB,delta.EDB-delta.EDA])
            if not filt:
                for k,genotype in enumerate(colors):
                    sub=w.loc[genotype]
                    axes[2].scatter(j+.22*k+(-.035 if side=="left" else .035)+np.linspace(-.015,.015,len(sub)),
                                    sub.EDB-sub.EDA,color=colors[genotype],marker="o" if side=="left" else "^",s=18)
axes[2].axhline(0,color=".65",lw=.8)
axes[2].set(xticks=[.11,1.11],xticklabels=["Serum","2i"],ylabel="EDB minus EDA inclusion (pp)")
axes[2].set_title("c   Within-library contrast",loc="left",fontsize=10)
transfer=pd.read_table(root/"fn1_enah_y641f_transfer.tsv")
for i,((exon,side),z) in enumerate(transfer.groupby(["exon","boundary"],sort=True)):
    obs=z[z.model=="serum_odds"].observed
    axes[3].scatter(i+np.linspace(-.11,.11,len(obs)),obs,s=17,color="#ae582b",label="Observed 2i mutant" if i==0 else None)
    for model,offset,marker,color,label in [
        ("unchanged",-.17,"_","#44444a","2i WT baseline"),
        ("serum_odds",.17,"D","#146c74","Serum odds forecast")]:
        pred,=z[z.model==model].prediction.unique()
        axes[3].scatter(i+offset,pred,s=22,color=color,marker=marker,label=label if i==0 else None)
axes[3].set(xticks=range(4),xticklabels=["EDA L","EDA R","EDB L","EDB R"],ylim=(65,103),ylabel="Inclusion (%)")
axes[3].set_title("d   Transfer from serum to 2i",loc="left",fontsize=10)
axes[3].legend(fontsize=7,frameon=False,loc="lower right")
for a in axes:a.spines[["top","right"]].set_visible(False)
for ext in ("svg","pdf"):fig.savefig(root/f"fn1_enah_y641f_figure.{ext}",bbox_inches="tight")
stats=pd.DataFrame(stats,columns=["culture","require_depth20","boundary","wt_samples","mutant_samples","EDA_change","EDB_change","difference_of_changes"])
stats.to_csv(root/"fn1_enah_y641f_contrasts.tsv",sep="\t",index=False)
print(stats.round(2).to_string(index=False))
