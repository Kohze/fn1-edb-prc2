from pathlib import Path
import pandas as pd,numpy as np
from itertools import product
R=Path(__file__).resolve().parent
m=pd.read_table(R/'prc2_SRP117246_manifest.tsv')
t=pd.read_table(R/'fn1_all_cassette_counts.tsv.gz')
print('counts',len(t),t.event.nunique(),len(m))
ids=[x for grp in ['WT','EzhDKO','addback'] for x in sorted(m.loc[m.group==grp,'sample_acc'])]
tab=t.set_index(['event','sample_acc']); names=t.drop_duplicates('event').set_index('event').gene
ev=names.index
xx=tab.reindex(pd.MultiIndex.from_product([ev,ids]))
cnt=np.stack([xx[s+'_inc'] for s in ['left','right']],axis=-1).reshape(len(ev),9,2)
den=np.stack([xx[s+'_total'] for s in ['left','right']],axis=-1).reshape(len(ev),9,2)
psi=np.divide(cnt*100.,den,out=np.zeros_like(cnt,dtype=float),where=den>0)
rows=[]; sizes=[]
for held in product(range(3),range(3,6),range(6,9)):
 train=[list(set(range(3*j,3*j+3))-{held[j]}) for j in range(3)]
 eligible=(den[:,sum(train,[]),:]>=20).all((1,2))
 a,b,c=[psi[:,ix,:] for ix in train]
 delta=b.mean(1)-a.mean(1)
 up=(delta>=15).all(1)&(b.min(1)>np.maximum(a.max(1),c.max(1))).all(1)
 down=(delta<=-15).all(1)&(b.max(1)<np.minimum(a.min(1),c.min(1))).all(1)
 hits=eligible&(up|down)&(abs(c.mean(1)-a.mean(1))<=5).all(1)
 w,k,r=(psi[:,i,:] for i in held);sig=np.sign(delta.mean(1))[:,None]
 dep=(den[:,held,:]>=20).all((1,2))
 passed=((k-w)*sig>=15).all(1)&((k-r)*sig>0).all(1)&(abs(r-w)<=5).all(1)
 for i in np.where(hits)[0]:rows.append([ev[i],names.iloc[i],bool(dep[i]),bool(passed[i]),bool((den[i]>=20).all())])
 sizes.append((eligible.sum(),hits.sum()))
q=pd.DataFrame(rows,columns=['event','gene','held_coverage','held_rule','original_panel']);print('elig, hits min max',np.min(sizes,axis=0),np.max(sizes,axis=0));print(q.groupby(['gene','original_panel']).agg(folds=('held_rule','size'),covered=('held_coverage','sum'),held_rule=('held_rule','sum')).to_string());print('new',q[~q.original_panel].shape,'pass with depth',sum(q.held_coverage&q.held_rule))
