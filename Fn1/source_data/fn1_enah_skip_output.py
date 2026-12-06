"""Compare the two Fn1 exon-skipping junctions within each addback-series library."""
from pathlib import Path
import pandas as pd

root = Path(__file__).resolve().parent
counts = pd.read_table(root / "fn1_all_cassette_counts.tsv.gz")
events = pd.read_table(root / "fn1_all_cassette_screen.tsv").query("gene == 'Fn1'").sort_values("start")
assert len(events) == 2
data = counts[counts.event.isin(events.event)].copy()
assert data.left_skip.equals(data.right_skip)
data["exon"] = data.event.map(dict(zip(events.event, ["EDA", "EDB"])))
wide = data.pivot(index="sample_acc", columns="exon", values="left_skip")
factor_file = root / "prc2_fn1_normalized_junction_counts.tsv"
if not factor_file.exists():
    factor_file = root.parent / factor_file.name
factors = pd.read_table(factor_file).query("study == 'SRP117246'").set_index("sample_acc")
assert len(wide) == len(factors) == 9
wide = wide.join(factors[["group", "size_factor", "left_skip"]], validate="one_to_one")
assert wide.EDB.equals(wide.pop("left_skip"))
assert wide[["EDA","EDB","size_factor"]].gt(0).all().all()
wide["EDA_normalized"] = wide.EDA / wide.size_factor
wide["EDB_normalized"] = wide.EDB / wide.size_factor
wide["EDA_to_EDB_skip_ratio"] = wide.EDA / wide.EDB
wide.to_csv(root / "fn1_enah_skip_output.tsv", sep="\t")
print(wide.to_string())
print(wide.groupby("group")[["EDA_normalized","EDB_normalized","EDA_to_EDB_skip_ratio"]].mean())

