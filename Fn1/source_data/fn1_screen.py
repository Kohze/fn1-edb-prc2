"""Repeat the original Fn1 return screen over all annotated cassette events and permute whole libraries."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
from fn1_all_cassette_external_panel_extract import count_study
HERE=Path(__file__).resolve().parent


def main():
    panel=pd.read_table(HERE/'annotated_events.tsv.gz')
    study='SRP117246'
    file=HERE/'fn1_all_cassette_counts.tsv.gz'
    if not file.exists():
        d=count_study(study,panel)
        d.to_csv(file,sep='\t',index=False)
    d=pd.read_table(file)
    manifest=pd.read_table(HERE/'prc2_SRP117246_manifest.tsv')
    d=d.merge(manifest[['sample_acc','group']],on='sample_acc',validate='many_to_one')
    assert len(d)==len(panel)*9 and not d.duplicated(['event','sample_acc']).any()
    old=pd.read_table(HERE/'prc2_esc_junction_samples.tsv.gz').query("study=='SRP117246'")
    fields=['left_total','right_total','left_inc','right_inc','left_skip','right_skip']
    m=d.merge(old,on=['event','sample_acc'],suffixes=('_new','_old'),validate='one_to_one')
    assert len(m)==len(old) and all(m[x+'_old'].equals(m[x+'_new']) for x in fields)
    depth=d.groupby('event')[['left_total','right_total']].min().min(axis=1)
    events=depth[depth>=20].index
    d=d[d.event.isin(events)].copy()
    ids=manifest.sort_values(['group','sample_acc']).sample_acc.tolist()
    labels=manifest.set_index('sample_acc').loc[ids,'group'].to_numpy()
    d=d.set_index(['event','sample_acc']).loc[pd.MultiIndex.from_product([events,ids])]
    values=np.stack([(100*d[side+'_inc']/d[side+'_total']).to_numpy().reshape(-1,9) for side in ['left','right']],axis=2)
    # Both inclusion junctions and canonical skipping must occur somewhere for this sensitivity.
    support=np.stack([d[f].to_numpy().reshape(-1,9).sum(axis=1) for f in ['left_inc','right_inc','left_skip']]).min(axis=0)>0
    tri=list(combinations(range(9),3))
    stats={t:(values[:,t,:].mean(axis=1),values[:,t,:].min(axis=1),values[:,t,:].max(axis=1)) for t in tri}
    def hits(w,k,r):
        wm,wl,wh=stats[w];km,kl,kh=stats[k];rm,rl,rh=stats[r]
        delta=km-wm
        return (((delta>=15).all(axis=1)&(kl>np.maximum(wh,rh)).all(axis=1))|((delta<=-15).all(axis=1)&(kh<np.minimum(wl,rl)).all(axis=1)))&(abs(rm-wm)<=5).all(axis=1)
    w,k,r=[tuple(np.where(labels==x)[0]) for x in ['WT','EzhDKO','addback']]
    observed=hits(w,k,r)
    base=panel.set_index('event').loc[events,['gene','chrom','strand','left_anchor','start','end','right_anchor']].copy()
    base['nominated']=base.index.isin(old.event)
    base['depth']=depth.loc[events];base['canonical_support']=support;base['returned']=observed
    for i,side in enumerate(['left','right']):
        for key,t in [('wt',w),('ko',k),('addback',r)]:base[side+'_'+key]=stats[t][0][:,i]
    base.to_csv(HERE/'fn1_all_cassette_screen.tsv',sep='\t')
    masks={'all':np.ones(len(base),bool),'canonical':support,'nominated':base.nominated.to_numpy()}
    permutations=[]
    for wt in tri:
        rest=set(range(9))-set(wt)
        for ko in combinations(sorted(rest),3):
            add=tuple(sorted(rest-set(ko)))
            h=hits(wt,ko,add)
            permutations.append({key:int((h&mask).sum()) for key,mask in masks.items()})
    null=pd.DataFrame(permutations);assert len(null)==1680
    null.to_csv(HERE/'fn1_all_cassette_permutations.tsv',sep='\t',index=False)
    res=[]
    for key,mask in masks.items():
        n=int((observed&mask).sum())
        res.append(dict(set=key,eligible=sum(mask),genes=base.loc[mask,'gene'].nunique(),hits=n,hit_genes=base.loc[observed&mask,'gene'].nunique(),mean_null=null[key].mean(),p_any=(null[key]>0).mean(),p_count=(null[key]>=n).mean()))
    summary=pd.DataFrame(res)
    summary.to_csv(HERE/'fn1_all_cassette_summary.tsv',sep='\t',index=False)
    assert int(summary.iloc[-1].eligible)==29 and summary.iloc[-1].hits==1
    print(summary.to_string(index=False),base[base.returned].to_string(),sep='\n')
if __name__=='__main__':main()
