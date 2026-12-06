"""Refit rescue calls on two libraries per arm and score the three unused libraries."""
from itertools import combinations, product
from pathlib import Path
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
def main():
    manifest_path=HERE/'prc2_SRP117246_manifest.tsv'
    if not manifest_path.exists():manifest_path=HERE.parent/manifest_path.name
    manifest=pd.read_table(manifest_path)
    panel=pd.read_table(HERE/'fn1_all_cassette_screen.tsv').set_index('event')
    counts=pd.read_table(HERE/'fn1_all_cassette_counts.tsv.gz')
    counts=counts[counts.event.isin(panel.index)].set_index(['event','sample_acc'])
    ids=[sorted(manifest.loc[manifest.group==group,'sample_acc']) for group in ['WT','EzhDKO','addback']]
    assert all(len(group)==3 for group in ids) and len(panel)==1254
    values=[]
    for group in ids:
        v=counts.loc[pd.MultiIndex.from_product([panel.index,group])]
        values.append(np.stack([100*v[s+'_inc']/v[s+'_total'] for s in ['left','right']],axis=-1).reshape(len(panel),3,2))
    within=[]
    for idx in np.where(panel.returned)[0]:
        for name,group,v in zip(['WT','EzhDKO','addback'],ids,values):
            for i,j in combinations(range(3),2):
                distance=abs(v[idx,i]-v[idx,j])
                within.append(dict(event=panel.index[idx],gene=panel.gene.iloc[idx],condition=name,first=group[i],second=group[j],left=distance[0],right=distance[1],maximum=distance.max()))
    pd.DataFrame(within).to_csv(HERE/'fn1_all_cassette_holdout_within.tsv',sep='\t',index=False)
    records=[]
    for held in product(range(3),repeat=3):
        train=[np.delete(v,i,axis=1) for v,i in zip(values,held)]
        wt,ko,add=[v.mean(axis=1) for v in train]
        d=ko-wt
        up=(d>=15).all(axis=1)&(train[1].min(axis=1)>np.maximum(train[0].max(axis=1),train[2].max(axis=1))).all(axis=1)
        down=(d<=-15).all(axis=1)&(train[1].max(axis=1)<np.minimum(train[0].min(axis=1),train[2].min(axis=1))).all(axis=1)
        hit=(up|down)&(abs(add-wt)<=5).all(axis=1)
        w,k,a=[v[:,i,:] for v,i in zip(values,held)]
        for idx in np.where(hit|panel.returned.to_numpy())[0]:
            sign=np.sign(d[idx].mean())
            shift=(k[idx]-w[idx])*sign
            recovery=(k[idx]-a[idx])*sign
            resid=a[idx]-w[idx]
            records.append(dict(event=panel.index[idx],gene=panel.gene.iloc[idx],wt=ids[0][held[0]],ko=ids[1][held[1]],addback=ids[2][held[2]],full_hit=bool(panel.returned.iloc[idx]),training_hit=hit[idx],shift_left=shift[0],shift_right=shift[1],recovery_left=recovery[0],recovery_right=recovery[1],residual_left=resid[0],residual_right=resid[1],direction=(shift.min()>0 and recovery.min()>0),held_rule=(shift.min()>=15 and recovery.min()>0 and abs(resid).max()<=5)))
    out=pd.DataFrame(records)
    out.to_csv(HERE/'fn1_all_cassette_holdout.tsv',sep='\t',index=False)
    for name,g in [('Fn1',out[(out.gene=='Fn1')&out.full_hit]),('Enah',out[(out.gene=='Enah')&out.full_hit]),('additional',out[~out.full_hit])]:
        tr=g[g.training_hit];print(name,'fold rows/selected/direction/pass/unique',len(g),len(tr),tr.direction.sum(),tr.held_rule.sum(),tr.event.nunique(),'all direction/rule',g.direction.sum(),g.held_rule.sum())
        if len(g):print(g[['shift_left','shift_right','recovery_left','recovery_right','residual_left','residual_right']].agg(['min','max']).round(2))
if __name__=='__main__':main()
