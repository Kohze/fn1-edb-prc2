"""Compare the relative odds of canonical Fn1 EDB and EDA skipping within libraries."""
from pathlib import Path
from itertools import combinations
import numpy as np
import pandas as pd
from scipy.special import gammaln, logsumexp
from scipy.optimize import brentq
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
stem="fn1_enah_skip_odds"
external=root/"fn1_edab_SRP151926_counts.tsv.gz"
if not external.exists(): external=root.parent/external.name
external=pd.read_table(external)
screen=pd.read_table(root/"fn1_all_cassette_screen.tsv").query("gene=='Fn1'").sort_values("start")
primary=pd.read_table(root/"fn1_all_cassette_counts.tsv.gz")
primary=primary[primary.event.isin(screen.event)].copy()
primary["exon"]=primary.event.map(dict(zip(screen.event,["EDA","EDB"])))
data=pd.concat([primary,external])
labels={"Ezh1WT_Ezh2WT":"WT","WT":"WT","Ezh1KO_Ezh2KO":"DKO","Ezh2KO":"Ezh2 KO","Ezh2rescue":"EZH2 addback","Ezh1KO_EZh2Y726D":"Y726D"}
data["group"]=data.sample_title.str.replace(r"_(SMARTSeq|replic).*","",regex=True).map(labels)
assert data.group.notna().all() and data.left_skip.equals(data.right_skip)
rows=[]
for keys,g in data.groupby(["study","group","sample_acc"]):
    g=g.set_index("exon").loc[["EDA","EDB"]]
    for side in ["left","right"]:
        inc=g[side+"_inc"]; skip=g[side+"_skip"]
        rows.append([*keys,side,inc.EDA,skip.EDA,inc.EDB,skip.EDB])
libs=pd.DataFrame(rows,columns=["study","group","sample","boundary","inc_A","skip_A","inc_B","skip_B"])
libs.to_csv(root/(stem+"_libraries.tsv"),sep="\t",index=False)

def logchoose(n,k):
    return gammaln(n+1)-gammaln(k+1)-gammaln(n-k+1)

def estimate(g):
    # Condition on both exon totals and summed skips in each biological library.
    laws=[]
    for r in g.itertuples():
        a,b=r.inc_A+r.skip_A,r.inc_B+r.skip_B
        s=r.skip_A+r.skip_B
        x=np.arange(max(0,s-a),min(b,s)+1)
        laws.append((x,logchoose(b,x)+logchoose(a,s-x)))
    obs=g.skip_B.sum()-sum(x.min() for x,_ in laws)
    maxobs=sum(len(x)-1 for x,_ in laws)
    def pmf(theta):
        p=np.array([1.])
        for x,w in laws:
            logp=w+theta*x
            p=np.convolve(p,np.exp(logp-logsumexp(logp)))
        return p/p.sum()
    def solve(fn):return np.exp(brentq(fn,-35,35))
    lo=0 if obs==0 else solve(lambda v:pmf(v)[obs:].sum()-.025)
    hi=np.inf if obs==maxobs else solve(lambda v:pmf(v)[:obs+1].sum()-.025)
    mle=0 if obs==0 else np.inf if obs==maxobs else solve(lambda v:pmf(v)@np.arange(maxobs+1)-obs)
    return mle,lo,hi
groups=[]
for keys,g in libs.groupby(["study","group","boundary"]):
    groups.append([*keys,*estimate(g),len(g),g.skip_A.sum(),g.skip_B.sum()])
out=pd.DataFrame(groups,columns=["study","group","boundary","odds_ratio","low","high","n","skip_A","skip_B"])
out.to_csv(root/(stem+"_groups.tsv"),sep="\t",index=False)
comparisons=[]
for (study,side),g in libs.groupby(["study","boundary"]):
    for alt in sorted(set(g.group)-{"WT"}):
        h=g[g.group.isin(["WT",alt])]
        ix=h.group.eq(alt).to_numpy()
        for c in [.25,.5,1]:
            z=np.log((h.skip_B+c)/(h.inc_B+c))-np.log((h.skip_A+c)/(h.inc_A+c))
            z=z.to_numpy()
            delta=z[ix].mean()-z[~ix].mean()
            perm=[]
            for choice in combinations(range(len(h)),sum(ix)):
                test=np.isin(np.arange(len(h)),choice)
                perm.append(z[test].mean()-z[~test].mean())
            comparisons.append([study,side,alt,c,np.exp(delta),np.mean(np.abs(perm)>=abs(delta)-1e-10),len(perm)])
cmp=pd.DataFrame(comparisons,columns=["study","boundary","group","half_count","ratio_to_WT","permutation_p","allocations"])
cmp.to_csv(root/(stem+"_contrasts.tsv"),sep="\t",index=False)
print(out.round(2).to_string(index=False))
print(cmp.query("half_count==.5").round(2).to_string(index=False))
fig,grid=plt.subplots(2,2,figsize=(8.1,6.6),layout="constrained")
axes=grid.ravel()
for ax,(study,names) in zip(axes,[("SRP117246",["WT","DKO","EZH2 addback"]),("SRP151926",["WT","Ezh2 KO","DKO","Y726D"])]):
    for i,name in enumerate(names):
        for j,(side,color) in enumerate([("left","#246771"),("right","#955535")]):
            x=i+(j-.5)*.24
            q=libs.query("study==@study and group==@name and boundary==@side").sort_values("sample")
            v=(q.skip_B+.5)/(q.inc_B+.5)/((q.skip_A+.5)/(q.inc_A+.5))
            ax.scatter(x+np.linspace(-.035,.035,len(v)),v,facecolor="white",edgecolor=color,s=28,label=side.capitalize()+" boundary" if i==0 else None)
            ax.plot([x-.085,x+.085],[np.exp(np.log(v).mean())]*2,color=color,lw=2)
    ax.axhline(1,lw=.8,ls=":",color=".45")
    ax.set_yscale("log",base=2)
    ax.set(xticks=range(len(names)),xticklabels=names,title=study)
    ax.spines[["top","right"]].set_visible(False)
    ax.set_ylim(.4,160)
    assert ((v>=.4)&(v<=160)).all()
    ax.set_yticks([.5,1,2,4,8,16,32,64,128],["0.5","1","2","4","8","16","32","64","128"])
axes[0].set_ylabel("EDB / EDA skipping odds")
axes[0].legend(frameon=False,fontsize=8)
output=pd.read_table(root/"fn1_enah_skip_output.tsv")
for exon,color in [("EDA","#246771"),("EDB","#955535")]:
    means=[]
    for i,group in enumerate(["WT","EzhDKO","addback"]):
        values=output.loc[output.group.eq(group),exon+"_normalized"]
        x=i+(-.12 if exon=="EDA" else .12)
        axes[2].scatter(x+np.linspace(-.04,.04,len(values)),values,facecolor="white",edgecolor=color,s=28)
        means.append(values.mean())
    axes[2].plot(np.arange(3)+(-.12 if exon=="EDA" else .12),means,color=color,label=exon)
axes[2].set(xticks=range(3),xticklabels=["WT","DKO","Addback"],ylabel="Normalized skipping reads",title="SRP117246")
axes[2].spines[["top","right"]].set_visible(False)
axes[2].legend(frameon=False,fontsize=8)
panel=pd.read_table(root/"fn1_enah_cofactor_skip_output.tsv")
groups=["WT","Suz12KO","P213KO","P213EKO","JAKO","P213JKO","P213JAKO","P213JAEKO"]
for i,group in enumerate(groups):
    samples=panel[panel.group.eq(group)].sort_values("replicate")
    axes[3].scatter(samples.eda_percent_of_skips,i+np.linspace(-.14,.14,len(samples)),
                    s=14+samples.total_skips,color="#246771",alpha=.85)
wt=panel.loc[panel.group.eq("WT"),"eda_percent_of_skips"]
axes[3].axvspan(wt.min(),wt.max(),color=".6",alpha=.18,zorder=0)
axes[3].set(yticks=range(8),yticklabels=groups,xlabel="EDA share of skipping reads (%)",xlim=(-3,102),title="SRP187461")
axes[3].invert_yaxis()
axes[3].spines[["top","right"]].set_visible(False)
for ax,letter in zip(axes,"abcd"):
    ax.text(0,1.02,letter,transform=ax.transAxes,fontweight="bold")
for ext in ("svg","pdf"):
    fig.savefig(root/(stem+"_figure."+ext))

