"""Compare cassette inclusion within culture in the independent Y641F experiment."""
from pathlib import Path
import pandas as pd
from fn1_all_cassette_external_panel_extract import project

root=Path(__file__).resolve().parent
panel=pd.read_table(root/"fn1_all_cassette_screen.tsv").query("gene=='Fn1'").sort_values("start")
assert len(panel)==2
runs=project("SRP082325",panel)
runs["exon"]=runs.event.map(dict(zip(panel.event,["EDA","EDB"])))
runs.to_csv(root/"fn1_enah_y641f_rna_runs.tsv",sep="\t",index=False)
labels=runs.sample_title.str.extract(r"^ES-(WT|Y641F)-(serum|2i)_RNA_rep(\d+)$")
labels.columns=["genotype","culture","rep"]
counts=[s+"_"+v for s in ("left","right") for v in ("inc","skip","total")]
t=runs.join(labels).dropna(subset=["culture"]).groupby(
    ["culture","genotype","rep","sample_acc","exon"],as_index=False)[counts].sum()
for side in ("left","right"):
    t[side+"_psi"]=100*t[side+"_inc"]/t[side+"_total"]
t.to_csv(root/"fn1_enah_y641f_rna_libraries.tsv",sep="\t",index=False)
print(t.groupby(["culture","genotype","exon"])[["left_total","right_total","left_psi","right_psi"]].mean().round(2))
print("minimum denominator",t[["left_total","right_total"]].min())
print(t.pivot_table(index=["culture","genotype","rep"],columns="exon",values=["left_psi","right_psi"]).round(1))
