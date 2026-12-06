"""Audit the relative numbers of EDA and EDB skipping junctions by SRP187461 genotype."""
from pathlib import Path
import pandas as pd

root = Path(__file__).resolve().parent
def source(name):
    for directory in (root, root.parent):
        if (directory / name).is_file():
            return directory / name
    raise FileNotFoundError(name)

runs = pd.read_table(source("fn1_edab_SRP187461_counts.tsv.gz"))
assert runs.left_skip.equals(runs.right_skip)
assert not runs.duplicated(["external_id", "exon"]).any()
meta = pd.read_table(source("prc2_SRP187461_manifest.tsv"))
runs = runs.merge(meta[["external_id","group"]], on="external_id", validate="many_to_one")
counts = runs.pivot_table(index=["group","sample_acc","sample_title"], columns="exon",
                          values="left_skip", aggfunc="sum").reset_index()
counts["replicate"] = counts.sample_title.str.extract(r"replicate(\d+)$").astype(int)
assert not counts.duplicated(["group","replicate"]).any()
panel = pd.read_table(source("fn1_all_cassette_external_panel.tsv.gz"))
runs["event"] = "ENSMUSG00000026193.15:" + runs[["left_anchor","start","end","right_anchor"]].astype(str).agg("-".join, axis=1)
panel = panel[(panel.study == "SRP187461") & panel.event.isin(runs.event)]
panel = panel.merge(runs[["event","exon"]].drop_duplicates(), on="event", validate="many_to_one")
check = panel.pivot(index="sample_acc",columns="exon",values="left_skip")
assert counts.set_index("sample_acc")[["EDA","EDB"]].sort_index().equals(check.sort_index())
counts["total_skips"] = counts.EDA + counts.EDB
counts["eda_percent_of_skips"] = 100 * counts.EDA / counts.total_skips
wt = counts[counts.group.eq("WT")]
counts["below_all_WT"] = counts.eda_percent_of_skips < wt.eda_percent_of_skips.min()
counts.to_csv(root/"fn1_enah_cofactor_skip_output.tsv", sep="\t", index=False)
print(counts.groupby("group").agg(mean_pct=("eda_percent_of_skips","mean"),
                                  below=("below_all_WT","sum"),min_depth=("total_skips","min")))


# Apply the same coverage criterion to both arms. Equal library weights estimate
# an average library-level share; pooled counts weight libraries by read depth.
rows = []
for threshold in (1, 5, 10, 20):
    kept = counts[counts.total_skips >= threshold]
    for group, libraries in kept.groupby("group"):
        rows.append(dict(minimum_total_skips=threshold, group=group, n=len(libraries),
                         mean_percent=libraries.eda_percent_of_skips.mean(),
                         pooled_percent=100 * libraries.EDA.sum() / libraries.total_skips.sum(),
                         eda_reads=libraries.EDA.sum(), total_skips=libraries.total_skips.sum()))
sensitivity = pd.DataFrame(rows)
sensitivity.to_csv(root/"fn1_enah_cofactor_skip_depth.tsv", sep="\t", index=False)
print(sensitivity[sensitivity.group.isin(["WT", "P213JAEKO"])].to_string(index=False))
