"""Compare EDA overshoot with other genes using only WT and KO to match."""
from pathlib import Path

import numpy as np
import pandas as pd


root = Path(__file__).resolve().parent
screen = pd.read_table(root / "fn1_all_cassette_screen.tsv")
eda = screen.query("gene == 'Fn1'").sort_values("start").iloc[0]
controls = screen.query("gene != 'Fn1' and canonical_support").copy()
distances = []
for side in ("left", "right"):
    wt, ko, add = (side + "_" + state for state in ("wt", "ko", "addback"))
    distances.extend([(controls[wt] - eda[wt]).abs(),
                      ((controls[wt] - controls[ko]) - (eda[wt] - eda[ko])).abs()])
    controls[side + "_residual"] = controls[add] - controls[wt]
controls["distance_pp"] = pd.concat(distances, axis=1).max(axis=1)
controls["depth_ratio"] = controls.depth / eda.depth
controls["weaker_residual"] = controls[["left_residual", "right_residual"]].min(axis=1)
target = min(eda.left_addback - eda.left_wt, eda.right_addback - eda.right_wt)
controls["can_reach_EDA"] = controls[["left_wt", "right_wt"]].max(axis=1) <= 100-target
controls["both_losses"] = (controls.left_wt > controls.left_ko) & (controls.right_wt > controls.right_ko)
controls = controls.sort_values(["distance_pp", "event"])
rows = []
for depth_matched in (False, True):
    eligible = controls[controls.depth_ratio.between(.5, 2)] if depth_matched else controls
    genes = eligible[eligible.can_reach_EDA & eligible.both_losses].drop_duplicates("gene")
    for caliper in (2.5, 5, 7.5, 10):
        hits = genes[genes.distance_pp <= caliper]
        rows.append((caliper, depth_matched, len(hits), (hits.weaker_residual > 0).sum(),
                     (hits.weaker_residual >= target).sum(), hits.weaker_residual.median()))
out = pd.DataFrame(rows, columns=["caliper_pp", "depth_matched", "genes", "overshoots",
                                  "at_least_EDA", "median_weaker_residual"])
assert np.isclose(target, 3.3358739850862804)
controls.to_csv(root / "fn1_enah_eda_context_events.tsv", sep="\t", index=False)
out.to_csv(root / "fn1_enah_eda_context_summary.tsv", sep="\t", index=False)
print(out.to_string(index=False))
