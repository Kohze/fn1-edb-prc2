"""Figure 1 recovery, deletion of one library per arm, and two-sided label tests."""
from itertools import combinations, product
from pathlib import Path

import numpy as np
import pandas as pd

from lead_figures import fn1_inclusion

ROOT = Path(__file__).resolve().parent


def recovery(baseline, loss, endpoint):
    return 100 * (endpoint - loss) / (baseline - loss)


def main():
    data = fn1_inclusion(ROOT.parent).pivot(index=['group', 'run'], columns='exon', values='inclusion')
    rows = []
    summary = []
    studies = {'GSE103685': ('WT','EzhDKO','addback'), 'GSE305055': ('mock','aux','wash')}
    for study, groups in studies.items():
        first, depleted, last = (data.loc[g] for g in groups)
        arms = [first.EDB, depleted.EDB, last.EDB]
        if any(len(arm) != 3 or arm.isna().any() for arm in arms):
            raise ValueError(f'Incomplete EDB data for {study}')
        full = recovery(*(arm.mean() for arm in arms))
        partial = []
        for runs in product(*(arm.index for arm in arms)):
            value = recovery(*(arm.drop(run).mean() for arm,run in zip(arms,runs)))
            partial.append(value)
            rows.append([study, *runs, value])
        earlier = first.EDB - first.EDA
        later = depleted.EDB - depleted.EDA
        observed = later.mean() - earlier.mean()
        pool = np.r_[earlier, later]
        null = []
        for assigned in combinations(range(len(pool)), len(later)):
            mask = np.zeros(len(pool), dtype=bool)
            mask[list(assigned)] = True
            null.append(pool[mask].mean() - pool[~mask].mean())
        extreme = sum(abs(delta) >= abs(observed)-1e-10 for delta in null)
        summary.append([study, *groups, full, min(partial), max(partial), observed,
                        extreme, len(null), extreme / len(null)])
    pd.DataFrame(rows, columns=['study','omitted_baseline','omitted_loss','omitted_endpoint',
                                'edb_recovered_percent']).to_csv(
        ROOT / 'edb_recovery_omissions.tsv', sep='\t', index=False, float_format='%.10g')
    frame = pd.DataFrame(summary, columns=['study','baseline','loss','endpoint','edb_recovered_percent',
                         'omission_min','omission_max','loss_minus_baseline_edb_minus_eda_pp',
                         'extreme_assignments','all_assignments','two_sided_p'])
    frame.to_csv(ROOT / 'edb_recovery_summary.tsv', sep='\t', index=False, float_format='%.10g')
    print(frame.to_string(index=False))


if __name__ == '__main__':
    main()
