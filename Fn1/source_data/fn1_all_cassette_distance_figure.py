"""Show how allowing or penalizing overshoot changes the rank of splice recovery."""
from pathlib import Path
import matplotlib.pyplot as plt
import pandas as pd
root=Path(__file__).resolve().parent
score=pd.read_table(root/"fn1_all_cassette_distance_ranks.tsv").merge(
    pd.read_table(root/"fn1_all_cassette_distinct_ranks.tsv")[["event","score"]],on="event",validate="one_to_one")
alloc=pd.read_table(root/"fn1_all_cassette_distance_allocations.tsv").sort_values("first_score")
plt.rcParams.update({"font.size":8,"pdf.fonttype":42,"svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
fig,axes=plt.subplots(2,2,figsize=(7.1,5.7),layout="constrained")
a,b=axes[0]
a.axhline(0,color=".6",ls=":",lw=.7)
a.axvline(0,color=".6",ls=":",lw=.7)
a.scatter(score.score,score.minimum,s=9,color=".55",alpha=.6,linewidths=0)
for row,offset in zip(score.nlargest(3,"score").itertuples(),[(-30,4),(-21,4),(4,-10)]):
    a.scatter(row.score,row.minimum,color="#176b70",s=20)
    a.annotate(row.gene,(row.score,row.minimum),xytext=offset,textcoords="offset points")
a.set(xlabel="Directional score",ylabel="Reduction in squared distance to wild type",ylim=(-2230,750))
a.set_title("a   Comparing the weaker boundary",loc="left",fontweight="bold",fontsize=9)
for i,row in enumerate(alloc.itertuples(),1):
    b.scatter(i,row.first_score,s=22,color="#ad512e" if row.observed else ".55",zorder=3)
for row,style in zip(score.nsmallest(2,"rank").itertuples(),["--",":"]):
    b.axhline(row.minimum,ls=style,lw=1,color="#176b70",label=row.gene)
b.set(xlabel="Allocation ordered by panel maximum",ylabel="Largest reduction in squared distance",xticks=[1,5,10,15,20])
b.legend(frameon=False,fontsize=7)
b.set_title("b   All 20 label allocations",loc="left",fontweight="bold",fontsize=9)
c,d=axes[1]
folds=pd.read_table(root/"fn1_all_cassette_distance_holdouts.tsv")
leaders=folds[folds["rank"]==1]
wins=pd.crosstab(leaders.knockout,leaders.gene)
bottom=pd.Series(0,index=wins.index)
colors={"Fn1":"#176b70","Clstn1":"#997b48","Nap1l4":"#90658c","Enah":"#a54b27"}
for gene in ["Fn1","Nap1l4","Clstn1"]:
    c.bar(range(3),wins[gene],bottom=bottom,color=colors[gene],width=.58,label=gene)
    bottom+=wins[gene]
c.set(xticks=range(3),xticklabels=wins.index,xlabel="Held-out knockout library",ylabel="Splits ranked first",yticks=[0,3,6,9],ylim=(0,12))
c.legend(frameon=False,loc="upper center",ncol=3,fontsize=6.5)
c.set_title("c   Training winners by omitted library",loc="left",fontweight="bold",fontsize=9)
top=folds[folds["rank"]<=2].copy()
top["held_out"]=top[["test_left","test_right"]].min(axis=1)
genes=["Fn1","Enah","Clstn1","Nap1l4"]
for index,gene in enumerate(genes):
    sub=top[top.gene==gene].sort_values("held_out")
    offsets=[(j-(len(sub)-1)/2)*.48/max(1,len(sub)-1) for j in range(len(sub))]
    d.scatter([index+x for x in offsets],sub.held_out,color=colors[gene],s=9,alpha=.75)
d.axhline(0,color=".55",ls=":",lw=.8)
d.set(xticks=range(4),xticklabels=genes,ylabel="Held-out reduction in squared distance",xlabel="Exon ranked first or second in training")
d.set_title("d   Recovery in omitted libraries",loc="left",fontweight="bold",fontsize=9)
for ext in ("pdf","svg"):
    fig.savefig(root/f"fn1_all_cassette_distance_figure.{ext}")
