"""Compare addback residuals for both Fn1 cassettes on the same RNA and ChIP scales."""
from pathlib import Path
from itertools import product
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
stem="fn1_enah_fn1_paired_recovery"
screen=pd.read_table(root/"fn1_all_cassette_screen.tsv").query("gene=='Fn1'").sort_values("start")
assert len(screen)==2
tracks=pd.read_table(root/"fn1_enah_gene_tracks.tsv.gz").query("gene=='Fn1'")
meta=pd.read_table(root/"fn1_enah_gene_calibration.tsv")
rows=[]
for exon,event in zip(["EDA","EDB"],screen.itertuples()):
    mid=(event.start+event.end)//2
    for side in ["left","right"]:
        wt,ko,add=[getattr(event,side+"_"+g) for g in ("wt","ko","addback")]
        rows.append((exon,"RNA",side,0,wt,ko,add))
    for width in [0,101,251,501,1001,2001,4001]:
        a,b=(event.start,event.end) if width==0 else (mid-width//2,mid+width//2+1)
        vals={}
        for lib in meta.itertuples():
            g=tracks.query("srx==@lib.srx and end>@a and start<@b")
            overlap=np.minimum(g.end,b)-np.maximum(g.start,a)
            vals[lib.group]=np.dot(overlap,g.rpm)/(b-a)/lib.discrete_rpm_step*1e6/lib.fly_denominator
        rows.append((exon,"H3K27me1","exact" if width==0 else str(width),b-a,vals["WT"],vals["KO"],vals["restored"]))
t=pd.DataFrame(rows,columns=["exon","assay","region","bases","WT","KO","addback"])
t["loss"]=t.WT-t.KO
t["residual"]=t.addback-t.WT
t["relative_residual"]=t.residual/t.loss
t["absolute_relative_residual"]=abs(t.relative_residual)
assert t.loss.gt(0).all()
t.to_csv(root/(stem+".tsv"),sep="\t",index=False)
print(t[["exon","assay","region","relative_residual"]].round(3).to_string(index=False))
# Keep the same WT, knockout and addback library at the two cassettes.
raw=pd.read_table(root/"fn1_all_cassette_counts.tsv.gz").query("gene=='Fn1'").copy()
raw=raw.loc[raw.event.isin(screen.event)].copy()
assert len(raw)==18
raw["exon"]=raw.start.map(dict(zip(screen.start,["EDA","EDB"])))
raw["group"]=raw.sample_title.str.split("_replic").str[0]
groups=raw[["sample_acc","group"]].drop_duplicates().groupby("group").sample_acc.apply(list)
order=["Ezh1WT_Ezh2WT","Ezh1KO_Ezh2KO","Ezh2rescue"]
assert all(len(groups[g])==3 for g in order)
sensitivity=[]
for side in ("left","right"):
    raw["usage"]=100*raw[side+"_inc"]/raw[side+"_total"]
    mat=raw.pivot(index="sample_acc",columns="exon",values="usage")
    for wt,ko,add in product(*(groups[g] for g in order)):
        loss=mat.loc[wt]-mat.loc[ko]
        resid=mat.loc[add]-mat.loc[wt]
        sensitivity.append([side,wt,ko,add,*loss,*resid,*abs(resid/loss)])
q=pd.DataFrame(sensitivity,columns=["boundary","wt","ko","addback","EDA_loss","EDB_loss","EDA_residual","EDB_residual","EDA_relative_abs","EDB_relative_abs"])
q.to_csv(root/(stem+"_library_choices.tsv"),sep="\t",index=False)
print(q.groupby("boundary").apply(lambda g:pd.Series({"all_losses_positive":(g[["EDA_loss","EDB_loss"]]>0).all().all(),"relative":(g.EDB_relative_abs<g.EDA_relative_abs).sum(),"absolute":(g.EDB_residual.abs()<g.EDA_residual.abs()).sum()})).to_string())
# Equality of absolute residuals has at most two roots in a common addback scale.
ranges=[]
for region,g in t[t.assay.eq("H3K27me1")].groupby("region"):
    v=g.set_index("exon")
    slope=v.addback/v.loss
    intercept=-v.WT/v.loss
    roots=[-(intercept.EDA+sign*intercept.EDB)/(slope.EDA+sign*slope.EDB) for sign in (-1,1)]
    ranges.append([region,max([0]+[v for v in roots if 0<v<1]),min([np.inf]+[v for v in roots if v>1])])
scales=pd.DataFrame(ranges,columns=["region","lower_factor","upper_factor"])
scales.to_csv(root/(stem+"_scale_intervals.tsv"),sep="\t",index=False)
print("Joint scale range",scales.lower_factor.max(),scales.upper_factor.min())
fig,grid=plt.subplots(2,2,figsize=(8,6.1),layout="constrained")
axes=grid.ravel()
colors={"EDA":"#965526","EDB":"#286a76"}
for exon,g in t.groupby("exon"):
    for row in g.query("assay=='RNA'").itertuples():
        axes[0].plot([0,1,2],[row.WT,row.KO,row.addback],marker="o",ms=3,color=colors[exon],ls="-" if row.region=="left" else "--",label=exon if row.region=="left" else None)
    row=g.query("region=='exact'").iloc[0]
    axes[1].plot([0,1,2],row[["WT","KO","addback"]].to_numpy(dtype=float),marker="o",color=colors[exon],ms=4)
    h=g.query("assay=='H3K27me1' and region!='exact'").sort_values("bases")
    axes[2].plot(h.bases,100*h.relative_residual,marker="o",ms=4,color=colors[exon],label=exon)
axes[0].legend(frameon=False,fontsize=8)
axes[0].set(title="Cassette inclusion",ylabel="Junction inclusion (%)")
axes[1].set(title="Exact exon body",ylabel="Calibrated H3K27me1 signal")
for ax in axes[:2]:
    ax.set_xticks([0,1,2],["WT","Double\nknockout","EZH2\naddback"])
axes[2].set_xscale("log")
axes[2].set_xticks([101,501,2001,4001],["101","501","2,001","4,001"])
axes[2].axhline(0,color="0.5",lw=.8,ls=":")
axes[2].set(title="Histone signal after addback",xlabel="Exon-centred window (bp)",ylabel="Residual (% of knockout loss)")
context=pd.read_table(root/"fn1_enah_eda_context_events.tsv")
neighbors=context.query("can_reach_EDA and both_losses and distance_pp <= 10").drop_duplicates("gene")
axes[3].axhline(0,color=".65",lw=.8)
for comparable,color,label in [(False,".55","Other depths"),(True,"#286a76","Within twofold depth")]:
    v=neighbors[neighbors.depth_ratio.between(.5,2)==comparable]
    axes[3].scatter(v.distance_pp,v.weaker_residual,s=18,color=color,label=label)
eda_residual=t.query("exon=='EDA' and assay=='RNA'").residual.min()
axes[3].scatter(0,eda_residual,marker="D",s=27,color="#965526",label="Fn1 EDA")
axes[3].axhline(eda_residual,color="#965526",ls=":",lw=.8)
axes[3].set(title="Overshoot among comparable exons",xlabel="Largest matching difference (pp)",ylabel="Smaller addback excess (pp)")
axes[3].legend(frameon=False,fontsize=7,loc="lower left")
for ax,letter in zip(axes,"abcd"):
    ax.text(0,1.02,letter,transform=ax.transAxes,fontweight="bold")
    ax.spines[["top","right"]].set_visible(False)
for ext in ("svg","pdf"):
    fig.savefig(root/(stem+"_figure."+ext))

