"""Audit fractional return with the same individual reference libraries for both focal exons."""
from itertools import product
from pathlib import Path
import numpy as np
import pandas as pd
root = Path(__file__).resolve().parent
path = root/'prc2_SRP117246_manifest.tsv'
meta = pd.read_table(path if path.exists() else root.parent/path.name)
hits = pd.read_table(root/'fn1_all_cassette_exact_rescue_events.tsv').query('exact_hit')
assert sorted(hits.gene.tolist()) == ['Enah','Fn1']
d = pd.read_table(root/'fn1_all_cassette_counts.tsv.gz').merge(hits[['event']],on='event')
d = d.merge(meta[['sample_acc','group']],on='sample_acc',validate='many_to_one')
rows=[]
groups={k:list(d.loc[d.group.eq(k),'sample_acc'].unique()) for k in ['WT','EzhDKO','addback']}
assert all(len(v)==3 for v in groups.values())
for gene,g in d.groupby('gene'):
    g=g.set_index('sample_acc')
    for edge in ['left','right']:
        inc=g[edge+'_inc']
        for estimator,denom in [('all partners',g[edge+'_total']),('canonical skip',inc+g[edge+'_skip'])]:
            u=100*inc/denom
            for w,k,a in product(groups['WT'],groups['EzhDKO'],groups['addback']):
                displacement=u[w]-u[k]
                assert np.sign(displacement)==(1 if gene=='Fn1' else -1)
                recovery=(u[a]-u[k])/displacement
                rows.append(dict(gene=gene,boundary=edge,estimator=estimator,wt=w,ko=k,addback=a,
                                 wt_usage=u[w],ko_usage=u[k],addback_usage=u[a],recovery=recovery,
                                 distance_return=1-abs(u[a]-u[w])/abs(displacement)))
out=pd.DataFrame(rows)
out.to_csv(root/'fn1_all_cassette_focal_reference_pairs.tsv',sep='\t',index=False)
joint=out.groupby(['estimator','wt','ko','addback'])[['recovery','distance_return']].min().reset_index()
joint.to_csv(root/'fn1_all_cassette_focal_reference_joint.tsv',sep='\t',index=False)
print(joint.groupby(['estimator','addback'])[['recovery','distance_return']].agg(['min','max']).round(3))
print(out.loc[out.groupby('estimator').distance_return.idxmin()].to_string(index=False))
