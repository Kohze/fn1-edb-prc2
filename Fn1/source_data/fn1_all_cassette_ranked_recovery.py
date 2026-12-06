"""Select disrupted cassettes in training libraries and measure directional recovery on held-out libraries."""
from itertools import combinations, product
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
manifest = root / 'prc2_SRP117246_manifest.tsv'
if not manifest.exists():
    manifest = root.parent / manifest.name
samples = pd.read_table(manifest).sort_values('sample_acc')
sites = pd.read_table(root/'fn1_all_cassette_screen.tsv').sort_values('event').set_index('event')
counts = pd.read_table(root/'fn1_all_cassette_counts.tsv.gz').set_index(['event','sample_acc'])
v = counts.loc[pd.MultiIndex.from_product([sites.index,samples.sample_acc])]
x = sum(50*v[s+'_inc']/v[s+'_total'] for s in ['left','right']).to_numpy().reshape(len(sites),9)
wt, ko, add = [tuple(np.flatnonzero(samples.group.eq(g))) for g in ['WT','EzhDKO','addback']]
records = []
for k in combinations(sorted(ko+add),3):
    a = sorted(set(ko+add)-set(k))
    observed = k == ko
    for wtest, ktest in product(wt,k):
        train = x[:,[i for i in k if i!=ktest]].mean(1)-x[:,[i for i in wt if i!=wtest]].mean(1)
        # One representative per gene, chosen solely on training samples. Stable order breaks ties.
        order = np.argsort(-abs(train),kind='stable')
        top = order[~sites.gene.iloc[order].duplicated().to_numpy()]
        for panel,keep in [('eligible',np.ones(len(sites),bool)),('omit hit genes',~sites.gene.isin(['Fn1','Enah']).to_numpy())]:
            ranked = top[keep[top]]
            for frac in [.05,.10,.25,1.]:
                index = ranked[:int(np.ceil(len(ranked)*frac))]
                sign = np.sign(train[index])
                knockout = sign*(x[index,ktest]-x[index,wtest])
                residual = sign*(x[index][:,a].mean(1)-x[index,wtest])
                absolute_ko = np.abs(x[index,ktest]-x[index,wtest]).mean()
                absolute_add = np.abs(x[index][:,a]-x[index,wtest,None]).mean()
                records.append(dict(panel=panel, fraction=frac,genes=len(index), observed=observed,
                                    absolute_ko=absolute_ko,absolute_add=absolute_add,assignment=','.join(samples.sample_acc.iloc[list(k)]),wt_test=samples.sample_acc.iloc[wtest],
                                    ko_test=samples.sample_acc.iloc[ktest],disruption=knockout.mean(),
                                    residual=residual.mean(),reversal=(knockout-residual).mean()))
folds = pd.DataFrame(records)
folds.to_csv(root/'fn1_all_cassette_ranked_recovery_folds.tsv.gz',sep='\t',index=False)
values = folds.groupby(['panel','fraction','genes','assignment','observed'],as_index=False)[['disruption','residual','reversal','absolute_ko','absolute_add']].mean()
rows = []
for _,group in values.groupby(['panel','fraction']):
    row = group[group.observed].iloc[0].to_dict()
    assert len(group)==20
    row['permutation_p_one_sided'] = (group.reversal>=row['reversal']-1e-10).mean()
    rows.append(row)
out = pd.DataFrame(rows)
out.to_csv(root/'fn1_all_cassette_ranked_recovery.tsv',sep='\t',index=False)
print(out.round(3).to_string(index=False))
