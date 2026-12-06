"""Summarize day-zero Nap1l4 exact junction counts per GEO library."""
from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parent
stem="fn1_enah_nap1l4_lineage"
d=pd.read_table(root/(stem+"_junctions.tsv"))
tab=d.pivot_table(index=["sample","experiment","anchor"],columns="junction",values="fragments",aggfunc="sum").reset_index()
for side in ("left","right"):
    tab[side+"_depth"]=tab[side]+tab["skip"]
    tab[side+"_percent"]=100*tab[side]/tab[side+"_depth"]
tab.to_csv(root/(stem+"_samples.tsv"),sep="\t",index=False)
pairs={"Mtf2":("mtf2ko_eb_d0","pclwt_mtf2wt_eb_d0"),"Jarid2":("jarid2ko_eb_d0","jm8_jarid2wt_eb_d0"),"Eed":("eedko_eb_d0","j1_eedwt_eb_d0")}
rows=[]
for gene,(ko,wt) in pairs.items():
    for anchor,g in tab.groupby("anchor"):
        k,=g[g["sample"].eq(ko)].itertuples()
        w,=g[g["sample"].eq(wt)].itertuples()
        rows.append(dict(gene=gene,anchor=anchor,ko=k.experiment,wt=w.experiment,
                         left_delta=k.left_percent-w.left_percent,right_delta=k.right_percent-w.right_percent,
                         min_depth=min(k.left_depth,k.right_depth,w.left_depth,w.right_depth)))
out=pd.DataFrame(rows)
out.to_csv(root/(stem+"_contrasts.tsv"),sep="\t",index=False)
print(out.round(2).to_string(index=False))
