"""Compare four splice boundaries simultaneously in individual SRP117246 libraries."""
from itertools import combinations
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

def run(root):
    manifest_path=root/'prc2_SRP117246_manifest.tsv'
    if not manifest_path.exists():
        manifest_path=root.parent/manifest_path.name
    manifest=pd.read_table(manifest_path).set_index('sample_acc')
    events=pd.read_table(root/'fn1_all_cassette_screen.tsv').query('returned').set_index('event').gene
    counts=pd.read_table(root/'fn1_all_cassette_counts.tsv.gz')
    counts=counts[counts.event.isin(events.index)].copy()
    counts['gene']=counts.event.map(events)
    for side in ['left','right']:
        counts[side]=100*counts[side+'_inc']/counts[side+'_total']
    usage=counts.pivot(index='sample_acc',columns='gene',values=['left','right'])
    assert usage.shape==(9,4) and usage.notna().all().all()
    rows=[]
    for a,b in combinations(usage.index,2):
        delta=(usage.loc[a]-usage.loc[b]).abs()
        rows.append(dict(first=a,second=b,first_group=manifest.loc[a,'group'],second_group=manifest.loc[b,'group'],
                         Fn1=delta.xs('Fn1',level=1).max(),Enah=delta.xs('Enah',level=1).max(),joint=delta.max()))
    pairs=pd.DataFrame(rows)
    pairs.to_csv(root/'fn1_all_cassette_joint_recovery.tsv',sep='\t',index=False)
    m=pd.DataFrame(0.,index=usage.index,columns=usage.index)
    for r in pairs.itertuples():
        m.loc[r.first,r.second]=m.loc[r.second,r.first]=r.joint
    ids={g:manifest.index[manifest.group==g] for g in ['WT','EzhDKO','addback']}
    fig,panels=plt.subplots(2,3,figsize=(7.1,5.1),layout='constrained')
    axes=panels[0]
    for ax,group,title in zip(axes,ids,['a   Wild type','b   Double knockout','c   EZH2 addback']):
        v=m.loc[ids[group],ids['WT']].to_numpy().copy()
        if group=='WT':np.fill_diagonal(v,np.nan)
        im=ax.imshow(v,vmin=0,vmax=40,cmap='viridis',aspect='equal')
        for i,j in np.ndindex(v.shape):
            if np.isfinite(v[i,j]):
                ax.text(j,i,f'{v[i,j]:.2f}',ha='center',va='center',fontsize=8,color='white' if v[i,j]<19 else 'black')
        ax.set(xticks=range(3),xticklabels=[s[-3:] for s in ids['WT']],yticks=range(3),yticklabels=[s[-3:] for s in ids[group]],xlabel='Wild-type library')
        ax.set_title(title,loc='left',size=9,weight='bold')
        ax.tick_params(length=0,labelsize=8);ax.xaxis.label.set_size(8)
    axes[0].set_ylabel('Comparison library',size=8)
    fig.colorbar(im,ax=axes,orientation='horizontal',shrink=.52,label='Largest absolute boundary difference (percentage points)')
    thinned=pd.read_table(root/'fn1_all_cassette_thinning_pairs.tsv')
    for ax,group,title in zip(panels[1],ids,['d   Wild type','e   Double knockout','f   EZH2 addback']):
        frac=pd.DataFrame(np.nan,index=ids[group],columns=ids['WT'])
        for row in thinned[thinned.group.eq(group)].itertuples():
            frac.loc[row.comparison,row.wt]=100*row.pass_fraction
            if group=='WT': frac.loc[row.wt,row.comparison]=100*row.pass_fraction
        im=ax.imshow(frac,vmin=0,vmax=100,cmap='Blues',aspect='equal')
        for i,j in np.ndindex(frac.shape):
            val=frac.iloc[i,j]
            if np.isfinite(val):
                ax.text(j,i,f'{val:.1f}',ha='center',va='center',fontsize=8,color='white' if val>58 else 'black')
        ax.set(xticks=range(3),xticklabels=[s[-3:] for s in frac.columns],yticks=range(3),yticklabels=[s[-3:] for s in frac.index],xlabel='Wild-type library')
        ax.set_title(title,loc='left',size=9,weight='bold')
        ax.tick_params(length=0,labelsize=8);ax.xaxis.label.set_size(8)
    panels[1,0].set_ylabel('Comparison library',size=8)
    fig.colorbar(im,ax=panels[1],orientation='horizontal',shrink=.52,label='Depth-matched draws within five points (%)')
    for ext in ['pdf','svg']:fig.savefig(root/f'fn1_all_cassette_joint_figure.{ext}',bbox_inches='tight')
    plt.close(fig)
    for g in ids: print(g,m.loc[ids[g],ids['WT']].round(2).to_numpy())
if __name__=='__main__':run(Path(__file__).resolve().parent)
