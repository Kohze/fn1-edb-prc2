"""Check exon recovery under changes of RNA scale and balanced library omissions."""
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd


root = Path(__file__).resolve().parent
counts = pd.read_table(root / "fn1_all_cassette_counts.tsv.gz")
events = pd.read_table(root / "fn1_all_cassette_screen.tsv").query("gene == 'Fn1'").sort_values("start")
assert len(events) == 2
counts = counts[counts.event.isin(events.event)].copy()
counts["exon"] = counts.event.map(dict(zip(events.event, ["EDA", "EDB"])))
counts["group"] = counts.sample_title.str.split("_replic").str[0]
groups = ["Ezh1WT_Ezh2WT", "Ezh1KO_Ezh2KO", "Ezh2rescue"]
libs = [sorted(counts.loc[counts.group == group, "sample_acc"].unique()) for group in groups]
assert [len(x) for x in libs] == [3, 3, 3]
rows = []
for boundary in ["left", "right"]:
    p = counts[boundary + "_inc"] / counts[boundary + "_total"]
    assert p.between(0, 1, inclusive="neither").all()
    for scale, values in [("percentage_points", 100*p), ("log_odds", np.log(p/(1-p)))]:
        for omitted in [(None, None, None), *product(*libs)]:
            kept = counts.assign(value=values).loc[~counts.sample_acc.isin(omitted)]
            means = kept.groupby(["group", "exon"]).value.mean().unstack()
            wt, ko, add = (means.loc[group] for group in groups)
            loss = wt-ko
            assert loss.gt(0).all()
            residual = add-wt
            relative = residual/loss
            rows.append([boundary, scale, *omitted, *residual, *relative])
out = pd.DataFrame(rows, columns=["boundary", "scale", "omit_wt", "omit_ko", "omit_add",
                                  "EDA_residual", "EDB_residual", "EDA_fraction", "EDB_fraction"])
out.to_csv(root / "fn1_enah_recovery_metric.tsv", sep="\t", index=False)
print(out[out.omit_wt.isna()].to_string(index=False))
for key, group in out[out.omit_wt.notna()].groupby(["boundary", "scale"]):
    print(key, "of", len(group), "closer EDB raw, scaled; EDA overshoot:",
          (group.EDB_residual.abs() < group.EDA_residual.abs()).sum(),
          (group.EDB_fraction.abs() < group.EDA_fraction.abs()).sum(), group.EDA_residual.gt(0).sum())
