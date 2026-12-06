"""Thin junction-call tallies to equal gene-specific depths, retaining the shared skip count."""
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
meta = root/'prc2_SRP117246_manifest.tsv'
if not meta.exists():
    meta = root.parent/meta.name
libs = pd.read_table(meta).sort_values('sample_acc')
hits = pd.read_table(root/'fn1_all_cassette_screen.tsv').query('returned')
raw = pd.read_table(root/'fn1_all_cassette_counts.tsv.gz')
rng = np.random.default_rng(20261202)
n = 20000
usages = []
provenance = []
for gene in ['Fn1','Enah']:
    event, = hits.loc[hits.gene.eq(gene),'event']
    g = raw[raw.event.eq(event)].set_index('sample_acc').loc[libs.sample_acc]
    assert g.left_skip.equals(g.right_skip)
    counts = np.stack([g.left_inc,g.right_inc,g.left_skip,g.left_total-g.left_inc-g.left_skip,
                       g.right_total-g.right_inc-g.right_skip],axis=1)
    assert counts.min()>=0
    target = counts.sum(axis=1).min()
    data = []
    for sample, row in zip(g.index,counts):
        provenance.append(dict(gene=gene,sample_acc=sample,available=row.sum(),retained=target))
        left,right,skip,left_other,right_other = rng.multivariate_hypergeometric(row,target,size=n).T
        data.append(np.stack([100*left/(left+skip+left_other),100*right/(right+skip+right_other)],axis=-1))
    usages.append(np.stack(data,axis=1))
values = np.stack(usages,axis=2)
wt,ko,add = [np.flatnonzero(libs.group.eq(label)) for label in ['WT','EzhDKO','addback']]
records = []
for label,ids in [('WT',wt),('EzhDKO',ko),('addback',add)]:
    worst = np.abs(values[:,ids,None,:,:]-values[:,None,wt,:,:]).max(axis=(3,4))
    passed = worst<=5+1e-10
    for i,first in enumerate(ids):
        for j,second in enumerate(wt):
            if label == "WT" and i >= j: continue
            records.append(dict(group=label,comparison=libs.sample_acc.iloc[first],wt=libs.sample_acc.iloc[second],
                                pass_fraction=passed[:,i,j].mean(),median_distance=np.median(worst[:,i,j])))
    totals = np.triu(passed,k=1).sum(axis=(1,2)) if label=="WT" else passed.sum(axis=(1,2))
    print(label,'joint passes',np.quantile(totals,[.025,.5,.975]),'mean',totals.mean())
    pd.DataFrame({'passing_pairs':range(10),'draws':np.bincount(totals,minlength=10)}).to_csv(
        root/f'fn1_all_cassette_thinning_{label}.tsv',sep='\t',index=False)
rows = []
for i,gene in enumerate(['Fn1','Enah']):
    w,k,a = [values[:,idx,i,:] for idx in [wt,ko,add]]
    sign = -1 if gene=='Fn1' else 1
    shifted = (sign*(k.mean(1)-w.mean(1))>=15-1e-10).all(1)
    ranges = ((k*sign).min(1)>np.maximum((w*sign).max(1),(a*sign).max(1))).all(1)
    returned = (abs(a.mean(1)-w.mean(1))<=5+1e-10).all(1)
    rows.append(dict(gene=gene,large_shift=shifted.mean(),separated=ranges.mean(),returned=returned.mean(),
                     all_rules=(shifted&ranges&returned).mean()))
    if i==0: joint_rule=shifted&ranges&returned
    else: joint_rule &= shifted&ranges&returned
print('both pass screen', joint_rule.mean())
outputs={'pairs':records,'depths':provenance,'screen':rows+[dict(gene='both',all_rules=joint_rule.mean())]}
for name,rows in outputs.items():
    frame=pd.DataFrame(rows)
    print(frame.round(3).to_string(index=False))
    frame.to_csv(root/f'fn1_all_cassette_thinning_{name}.tsv',sep='\t',index=False)
