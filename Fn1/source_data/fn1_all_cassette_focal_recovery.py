"""Calculate the fraction of the knockout displacement recovered in each EZH2 addback library."""
from pathlib import Path
import pandas as pd

root=Path(__file__).resolve().parent
path=root/'prc2_SRP117246_manifest.tsv'
manifest=pd.read_table(path if path.exists() else root.parent/path.name)
hits=pd.read_table(root/'fn1_all_cassette_exact_rescue_events.tsv').query('exact_hit')
assert set(hits.gene)=={'Fn1','Enah'} and len(hits)==2
data=pd.read_table(root/'fn1_all_cassette_counts.tsv.gz').merge(hits[['event']],on='event')
data=data.merge(manifest[['sample_acc','group']],on='sample_acc',validate='many_to_one')
rows=[]
for gene,g in data.groupby('gene'):
    for boundary in ['left','right']:
        inc=g[boundary+'_inc']
        for estimator,den in [('all partners',g[boundary+'_total']),('canonical skip',inc+g[boundary+'_skip'])]:
            usage=100*inc/den
            w=usage[g.group=='WT']
            k=usage[g.group=='EzhDKO'].mean()
            for idx in g[g.group=='addback'].index:
                value=usage[idx]
                rows.append(dict(gene=gene,boundary=boundary,estimator=estimator,sample=g.loc[idx,'sample_acc'],
                                 usage=value,wt_min=w.min(),wt_max=w.max(),wt_mean=w.mean(),ko_mean=k,
                                 recovery=(value-k)/(w.mean()-k),inside_wt=w.min()<=value<=w.max(),
                                 residual=value-w.mean()))
out=pd.DataFrame(rows)
out.to_csv(root/'fn1_all_cassette_focal_recovery_fractions.tsv',sep='\t',index=False)
for est,g in out.groupby('estimator'):
    print(est,g.groupby('sample').agg(low=('recovery','min'),high=('recovery','max'),inside=('inside_wt','sum')).round(3))
print(out.query("estimator=='all partners'").groupby(['gene','boundary']).recovery.agg(['min','max']).round(3))
