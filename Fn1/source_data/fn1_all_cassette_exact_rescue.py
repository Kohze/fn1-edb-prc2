"""Repeat the genetic addback screen using exact cassette inclusion and skipping junctions."""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd

def run(root):
    manifest=root/'prc2_SRP117246_manifest.tsv'
    if not manifest.exists():
        manifest=root.parent/manifest.name
    meta=pd.read_table(manifest).sort_values(['group','sample_acc'])
    data=pd.read_table(root/'fn1_all_cassette_counts.tsv.gz')
    assert (data.left_skip==data.right_skip).all()
    for side in ['left','right']:
        data[side+'_exact']=data[side+'_inc']+data[side+'_skip']
        assert (data[side+'_exact']<=data[side+'_total']).all()
    minimum=data.groupby('event')[['left_exact','right_exact']].min().min(axis=1)
    events=minimum[minimum>=20].index
    group=data[data.event.isin(events)].set_index(['event','sample_acc'])
    group=group.loc[pd.MultiIndex.from_product([events,meta.sample_acc])]
    assert not group.index.has_duplicates
    fractions=np.stack([(100*group[s+'_inc']/group[s+'_exact']).to_numpy().reshape(-1,9) for s in ['left','right']],axis=-1)
    support=np.stack([group[f].to_numpy().reshape(-1,9).sum(axis=1) for f in ['left_inc','right_inc','left_skip']]).min(axis=0)>0
    triples=list(combinations(range(9),3))
    stats={ids:(fractions[:,ids].mean(axis=1),fractions[:,ids].min(axis=1),fractions[:,ids].max(axis=1)) for ids in triples}
    def hits(w,k,r):
        wm,wl,wh=stats[w];km,kl,kh=stats[k];rm,rl,rh=stats[r]
        up=((km-wm>=15)&(kl>np.maximum(wh,rh))).all(axis=1)
        down=((wm-km>=15)&(kh<np.minimum(wl,rl))).all(axis=1)
        return (up|down)&(abs(rm-wm)<=5).all(axis=1)
    w,k,r=[tuple(np.flatnonzero(meta.group==label)) for label in ['WT','EzhDKO','addback']]
    observed=hits(w,k,r)
    base=pd.read_table(root/'fn1_all_cassette_screen.tsv').set_index('event').loc[events]
    rows=base[['gene','returned']].rename(columns={'returned':'original_hit'}).copy()
    rows['exact_depth']=minimum.loc[events];rows['all_three_seen']=support;rows['exact_hit']=observed
    for j,s in enumerate(['left','right']):
        for ids,name in [(w,'wt'),(k,'ko'),(r,'addback')]:
            rows[s+'_'+name]=stats[ids][0][:,j]
    rows.to_csv(root/'fn1_all_cassette_exact_rescue_events.tsv',sep='\t')
    focal=group.reset_index()
    focal=focal[focal.event.isin(events[observed])].copy()
    pooled=[]
    for gene,g in focal.groupby('gene'):
        for side in ['left','right']:
            total=int(g[side+'_total'].sum())
            other=int((g[side+'_total']-g[side+'_exact']).sum())
            pooled.append(dict(gene=gene,boundary=side,total=total,other=other,percent_other=100*other/total))
    pd.DataFrame(pooled).to_csv(root/'fn1_all_cassette_exact_rescue_boundaries.tsv',sep='\t',index=False)
    null=[]
    for wt in triples:
        remaining=set(range(9))-set(wt)
        for ko in combinations(sorted(remaining),3):
            add=tuple(sorted(remaining-set(ko)))
            h=hits(wt,ko,add)
            null.append((h.sum(),(h&support).sum()))
    null=np.array(null)
    summary=[]
    for j,(label,mask) in enumerate([('all',np.ones(len(events),bool)),('all_three_seen',support)]):
        observed_count=(observed&mask).sum()
        summary.append(dict(subset=label,eligible=mask.sum(),hits=observed_count,assignments=len(null),
                            at_least_observed=(null[:,j]>=observed_count).sum(),any_hit=(null[:,j]>0).sum()))
    pd.DataFrame(summary).to_csv(root/'fn1_all_cassette_exact_rescue_summary.tsv',sep='\t',index=False)
    print(summary);print(rows[observed|rows.original_hit].round(2).to_string())
if __name__=='__main__':run(Path(__file__).resolve().parent)
