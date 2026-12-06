"""Return-screen sensitivity with joint control for retrospective threshold selection."""
from pathlib import Path
from itertools import combinations, product
import numpy as np
import pandas as pd
from scipy.stats import rankdata
R=Path(__file__).resolve().parent
def run():
    manifest=pd.read_table(R/'prc2_SRP117246_manifest.tsv').sort_values(['group','sample_title'])
    manifest['rep']=manifest.sample_title.str.extract(r'replic(\d)')[0].astype(int)
    tab=pd.read_table(R/'fn1_all_cassette_counts.tsv.gz')
    screen=pd.read_table(R/'fn1_all_cassette_screen.tsv').set_index('event')
    idx=pd.MultiIndex.from_product([screen.index,manifest.sample_acc])
    d=tab.set_index(['event','sample_acc']).loc[idx]
    x=np.stack([(100*d[side+'_inc']/d[side+'_total']).to_numpy().reshape(-1,9) for side in ['left','right']],axis=2)
    groups=list(combinations(range(9),3))
    stats={t:(x[:,t].mean(1),x[:,t].min(1),x[:,t].max(1)) for t in groups}
    observed=tuple(tuple(np.where(manifest.group==g)[0]) for g in ['WT','EzhDKO','addback'])
    grid=list(product([10,15,20,25],[2.5,5,7.5,10],[20,30,50]))
    thresholds=np.array(grid)
    depth=screen.depth.to_numpy()
    assignments=[];counts=[];hits=[]
    for wt in groups:
        rest=set(range(9))-set(wt)
        for ko in combinations(sorted(rest),3):
            add=tuple(sorted(rest-set(ko)))
            wm,wl,wh=stats[wt];km,kl,kh=stats[ko];rm,rl,rh=stats[add]
            up=(kl>np.maximum(wh,rh)).all(1);down=(kh<np.minimum(wl,rl)).all(1)
            keep=up|down
            strength=abs(km-wm).min(1)[keep];resid=abs(rm-wm).max(1)[keep]
            ok=(strength[:,None]>=thresholds[:,0])&(resid[:,None]<=thresholds[:,1])&(depth[keep,None]>=thresholds[:,2])
            counts.append(ok.sum(0));key=(wt,ko,add)
            assignments.append(dict(assignment='/'.join(','.join(manifest.sample_acc.iloc[list(ix)]) for ix in key),observed=key==observed,blocked=all(manifest.rep.iloc[list(ix)].nunique()==3 for ix in key)))
            if key==observed:
                for i,j in zip(*np.where(ok)):
                    ev=screen.index[keep][i];hits.append((*grid[j],ev,screen.at[ev,'gene'],strength[i],resid[i],depth[keep][i]))
    a=pd.DataFrame(assignments);a.to_csv(R/'fn1_all_cassette_grid_assignments.tsv',sep='\t',index=False)
    h=pd.DataFrame(hits,columns=['effect','residual','depth','event','gene','min_effect','max_residual','min_depth'])
    h.to_csv(R/'fn1_all_cassette_grid_hits.tsv',sep='\t',index=False)
    counts=np.array(counts);o=np.where(a.observed)[0].item()
    assert a.blocked.sum()==216 and len(a)==1680
    assert counts[o,grid.index((15,5,20))]==2
    summary=[]
    for name,mask in [('all',np.ones(len(a),bool)),('replicate_index',a.blocked.to_numpy())]:
        arr=counts[mask];oi=np.where(a.observed.to_numpy()[mask])[0].item()
        ps=np.column_stack([rankdata(-v,method='max')/len(v) for v in arr.T])
        minp=ps.min(1);adjusted=(minp[:,None]<=ps[oi]).mean(0)
        for j,(effect,residual,dep) in enumerate(grid):
            summary.append(dict(assignments=name,effect=effect,residual=residual,depth=dep,eligible=sum(depth>=dep),hits=arr[oi,j],p=ps[oi,j],p_grid=adjusted[j],global_grid_p=(minp<=minp[oi]).mean(),expected=arr[:,j].mean()))
    out=pd.DataFrame(summary);out.to_csv(R/'fn1_all_cassette_grid_summary.tsv',sep='\t',index=False)
    print(out.query('effect==15 and residual==5 and depth==20').to_string(index=False))
    print(h.groupby(['gene','event']).size().sort_values(ascending=False).head(15))
    print(out.query("assignments=='all'").hits.agg(['min','max']))
if __name__=='__main__':run()
