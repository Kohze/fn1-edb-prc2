"""Compare rescue claims when one or two libraries per condition define exon inclusion."""
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
raw = pd.read_table(root/"fn1_all_cassette_counts.tsv.gz")
events = pd.read_table(root/"fn1_all_cassette_screen.tsv")
fn1 = events.query("gene=='Fn1'").sort_values("start")
assert len(fn1)==2
enah, = events.loc[(events.gene=="Enah") & (events.start==181911596), "event"]
labels = dict(zip([*fn1.event, enah], ["EDA","EDB","11a"]))
samples = raw[raw.event.isin(labels)].copy()
samples["exon"] = samples.event.map(labels)
samples["arm"] = samples.sample_title.str.split("_replic").str[0]
order = ["Ezh1WT_Ezh2WT","Ezh1KO_Ezh2KO","Ezh2rescue"]
groups = [samples.loc[samples.arm==arm,"sample_acc"].unique() for arm in order]
assert all(len(g)==3 for g in groups)
rows = []
for boundary in ["left","right"]:
    usage = (100*samples[boundary+"_inc"]/samples[boundary+"_total"])
    matrix = samples.assign(usage=usage).pivot(index="sample_acc",columns="exon",values="usage")
    assert matrix.shape==(9,3) and matrix.notna().all().all()
    for chosen in product(*groups):
        for design in ["retain one","omit one"]:
            wt,ko,add = [matrix.loc[s] if design=="retain one" else matrix.loc[g[g!=s]].mean()
                         for g,s in zip(groups,chosen)]
            residual = add-wt
            displacement = wt-ko
            assert np.all(displacement!=0)
            for exon in matrix.columns:
                rows.append([boundary,design,*chosen,exon,residual[exon],displacement[exon],abs(residual[exon]/displacement[exon])])
out = pd.DataFrame(rows,columns=["boundary","design","selected_wt","selected_ko","selected_addback","exon","residual_pp","displacement_pp","relative_distance"])
out.to_csv(root/"fn1_enah_reference_subsets.tsv",sep="\t",index=False)
for design,d in out.groupby("design"):
    pivot = d.pivot(index=["selected_wt","selected_ko","selected_addback"],columns=["exon","boundary"],values="relative_distance")
    edb_better = pivot["EDB"]<pivot["EDA"]
    residual = d[d.exon.isin(["EDB","11a"])].groupby(["selected_wt","selected_addback"]).residual_pp.apply(lambda s:s.abs().max())
    print(design,edb_better.sum().to_dict(),"both",edb_better.all(axis=1).sum(),"all four within two",residual.le(2).sum(),"/",len(residual),"range",residual.min(),residual.max())
