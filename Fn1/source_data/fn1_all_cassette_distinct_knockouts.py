"""Compare rescue-direction products with shared or distinct knockout libraries."""
from pathlib import Path
from itertools import permutations
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
src = root if (root/"prc2_SRP117246_manifest.tsv").exists() else root.parents[2]/"output/manuscripts/Fn1/source_data"
meta = pd.read_table(src/"prc2_SRP117246_manifest.tsv").set_index("sample_acc")
screen = pd.read_table(root/"fn1_all_cassette_screen.tsv").set_index("event")
counts = pd.read_table(root/"fn1_all_cassette_counts.tsv.gz")
counts = counts[counts.event.isin(screen.index)]
groups = {g:list(v.index) for g,v in meta.groupby("group")}
rows=[]
for boundary in ["left","right"]:
    usage=counts.assign(usage=100*counts[boundary+"_inc"]/counts[boundary+"_total"]).pivot(index="event",columns="sample_acc",values="usage")
    assert len(usage)==1254 and usage.notna().all().all()
    wt,ko,add=[usage[groups[g]] for g in ["WT","EzhDKO","addback"]]
    w=wt.mean(axis=1)
    a=add.mean(axis=1)
    k=ko.mean(axis=1)
    standard=(w-k)*(a-k)
    disjoint=np.array([(w-ko[first])*(a-ko[second]) for first,second in permutations(ko.columns,2)])
    corrected=disjoint.mean(axis=0)
    np.testing.assert_allclose(standard-ko.var(axis=1,ddof=1)/3,corrected,atol=1e-10)
    detail=pd.DataFrame(dict(gene=screen.loc[usage.index,"gene"],boundary=boundary,group_means=standard,
                             distinct_knockouts=corrected,ko_variance_term=ko.var(axis=1,ddof=1)/3,
                             min_assignment=disjoint.min(axis=0),max_assignment=disjoint.max(axis=0)))
    rows.append(detail)
out=pd.concat(rows).rename_axis("event").reset_index()
out.to_csv(root/"fn1_all_cassette_distinct_knockouts.tsv",sep="\t",index=False)
hits=screen.index[screen.returned]
print(out[out.event.isin(hits)].to_string(index=False))
wide=out.pivot(index="event",columns="boundary",values=["group_means","distinct_knockouts"])
before=wide.group_means.gt(1e-10).all(axis=1)
after=wide.distinct_knockouts.gt(1e-10).all(axis=1)
print(pd.crosstab(before,after))
print(out.groupby("boundary")[["group_means","distinct_knockouts","ko_variance_term"]].mean())
