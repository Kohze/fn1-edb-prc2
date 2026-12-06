"""Age-specific Fn1 splice combinations and sensitivity to junction ascertainment."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

root=Path(__file__).resolve().parent
stem="fn1_enah_phase_ages"
ages=pd.read_table(root/(stem+".tsv"))
bounds=pd.read_table(root/"fn1_enah_phase_age_missing_bounds.tsv")
spec=pd.read_table(root/"fn1_enah_phase_age_specimens.tsv")
age_labels=["P4","P10","P14","P25","P36","2 mo","18-20 mo"]
fig=plt.figure(figsize=(8.8,8.5),layout="constrained")
grid=fig.add_gridspec(3,2)
a,b,c,d=[fig.add_subplot(grid[i,j]) for i in range(2) for j in range(2)]
e=fig.add_subplot(grid[2,:])
x=np.arange(len(ages))
for label,val,color in [("Both included",ages.both,"#216d73"),("EDA only",ages.A-ages.both,"#a5613f"),("EDB only",ages.B-ages.both,"#7d638b"),("Both skipped",ages.resolved-ages.A-ages.B+ages.both,"#a9b5b6")]:
    if label=="Both included":bottom=np.zeros(len(ages))
    pct=100*val/ages.resolved
    a.bar(x,pct,bottom=bottom,color=color,width=.74,label=label)
    bottom+=pct
for i,r in ages.iterrows():
    a.text(i,102,str(r.resolved),ha="center",fontsize=7)
a.legend(loc="lower center",bbox_to_anchor=(.5,-.51),frameon=False,ncol=2,fontsize=7)
a.set(ylabel="Share of resolved reads (%)",ylim=(0,114),title="Splice forms across age")
assert ages.stage.equals(bounds.stage)
b.vlines(x,100*bounds.lower,100*bounds.upper,color="#216d73",lw=3)
b.scatter(x,100*ages.double_skip_fraction,s=28,color="black",zorder=3)
b.set(ylabel="Both exons skipped (%)",title="Incomplete-read bounds",ylim=(0,101))
for ax in (a,b):
    ax.set_xticks(x,age_labels,rotation=25)
dec=pd.read_table(root/"fn1_enah_phase_age_decomposition.tsv").iloc[0]
values=[dec.expected_pooled,dec.expected_age,dec.expected_specimen,dec.both]
c.plot(np.arange(4),values,color="0.5")
c.scatter(np.arange(4),values,color=["#98928b","#9d6c3e","#736180","#216d73"],s=35,zorder=3)
for i,v in enumerate(values):
    c.annotate(f"{v:.1f}",(i,v),xytext=(0,6),textcoords="offset points",ha="center",fontsize=8)
c.set(xticks=range(4),xticklabels=["Pooled","By age","By specimen","Observed"],ylim=(120,170),ylabel="Reads with both exons",title="Co-inclusion across strata")
emp=pd.read_table(root/"fn1_enah_molecule_phase_p10_verified_counts.tsv").set_index("preparation")
rows=[]
for i,(prep,r) in enumerate(emp.iterrows()):
    s=spec[spec.biosample.eq(prep)].iloc[0]
    v=r.to_numpy()
    raw=100*(v[0]/v.sum()-(v[0]+v[1])*(v[0]+v[2])/v.sum()**2)
    d.plot([i,i],[s.excess_points,raw],color="0.6")
    d.scatter(i,s.excess_points,marker="s",color="#785e82",label="Catalogue" if i==0 else None)
    d.scatter(i,raw,marker="o",facecolor="white",edgecolor="#216d73",label="Original sequence" if i==0 else None)
    rows.append([prep,s.resolved,v.sum(),s.excess_points,raw])
pd.DataFrame(rows,columns=["biosample","catalogue_n","verified_n","catalogue_excess_points","verified_excess_points"]).to_csv(root/(stem+"_p10_check.tsv"),sep="\t",index=False)
d.set(xticks=range(len(emp)),xticklabels=[i[-3:] for i in emp.index],xlabel="P10 gastrocnemius biosample",ylabel="Excess co-inclusion (points)",title="P10 read-sequence check")
d.axhline(0,color=".6",lw=.8,ls=":")
d.legend(fontsize=7,frameon=False)
cross=pd.read_table(root/"fn1_enah_phase_cross_tissue_sampling.tsv").sort_values(["early","tissue"],key=lambda x:x.map({"postnatal 4 days":0,"postnatal 14 days":1}) if x.name=="early" else x)
for y,(_,r) in enumerate(cross.iterrows()):
    e.plot([r.read_lower95,r.read_upper95],[y,y],color=".75",lw=1,label="With read sampling" if y==0 else None)
    e.plot([r.delta_low,r.delta_high],[y,y],color="#216d73",lw=3,label="All compatible completions" if y==0 else None)
    e.plot(r.resolved_change,y,"o",ms=4,color="black",label="Resolved reads" if y==0 else None)
e.axvline(0,color=".35",lw=.8,ls=":")
e.set(yticks=np.arange(len(cross)),yticklabels=[r.tissue.capitalize()+"  P"+r.early.split()[1] for r in cross.itertuples()],
      title="Double skipping across tissues",xlabel="Two-month minus early double-skip fraction (percentage points)")
e.invert_yaxis()
e.legend(loc="upper center",bbox_to_anchor=(.5,-.28),ncol=3,fontsize=7,frameon=False)
for ax,letter in zip((a,b,c,d,e),"abcde"):
    ax.text(0,1.02,letter,transform=ax.transAxes,fontweight="bold")
    ax.spines[["top","right"]].set_visible(False)
for ext in ("svg","pdf"):
    fig.savefig(root/(stem+"_figure."+ext))
