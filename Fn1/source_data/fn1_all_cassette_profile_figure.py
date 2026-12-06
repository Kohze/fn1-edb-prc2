"""Profile-wide recovery and the contribution of the two screen hits."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

def plot(root):
    distances=pd.read_table(root/'fn1_all_cassette_profile_distances.tsv')
    omissions=pd.read_table(root/'fn1_all_cassette_profile_omissions.tsv')
    gene=pd.read_table(root/'fn1_all_cassette_profile_genes.tsv.gz').query("panel=='eligible'").pivot(index='gene',columns='contrast',values='distance_sq')
    delta=(gene['addback minus WT']-gene['EzhDKO minus WT']).sort_values()
    fig,axes=plt.subplots(1,3,figsize=(7.4,2.95),layout='constrained',gridspec_kw={'width_ratios':[1.25,1,1.3]})
    a,b,c=axes
    panels=['eligible','omit both hit genes','omit Ezh1 and Ezh2','depth at least 50']
    labels=['All eligible','Omit Fn1, Enah','Omit Ezh1, Ezh2','Depth 50']
    for i,panel in enumerate(panels):
        s=distances[distances.panel==panel].set_index('contrast').distance_sq
        x,y=s['EzhDKO minus WT'],s['addback minus WT']
        a.plot([x,y],[i,i],color='.65',lw=1)
        for val,color,lab in [(x,'#ae572f','Knockout'),(y,'#237879','Addback')]:
            a.plot(val,i,'o',color=color,ms=4,label=lab if i==0 else None)
        v=np.sort(omissions.loc[omissions.panel==panel,'difference'])
        b.scatter(v,i+np.linspace(-.17,.17,len(v)),color='.6',s=5,lw=0)
        b.scatter(y-x,i,marker='D',s=20,color='#237879')
    for ax in [a,b]:
        ax.axvline(0,color='.45',lw=.7,ls=':')
        ax.set(yticks=range(4),ylim=(3.6,-.6))
    a.set_yticklabels(labels)
    b.set_yticklabels([])
    a.legend(frameon=False,fontsize=6,ncol=2,loc='lower center',bbox_to_anchor=(.50,-.46))
    a.set_xlabel('Distance to wild type\n(points squared)')
    b.set_xlabel('Addback minus knockout\ndistance (points squared)')
    c.plot(np.arange(1,len(delta)+1),delta,color='.45',lw=1)
    for name,color,offset in [('Fn1','#237879',(30,8)),('Enah','#ae572f',(30,0)),('Ezh2','#9d7935',(-36,-7))]:
        idx=delta.index.get_loc(name)+1
        c.scatter(idx,delta[name],s=13,color=color)
        c.annotate(name,(idx,delta[name]),xytext=offset,textcoords='offset points',fontsize=7,color=color,arrowprops=dict(arrowstyle='-',lw=.5,color=color))
    c.axhline(0,color='.65',lw=.6,ls=':')
    c.set(xlabel='Genes ordered by difference',ylabel='Distance difference\n(points squared)')
    for ax,title in zip(axes,['a   Profile distance','b   Library omissions','c   Gene contributions']):
        ax.set_title(title,loc='left',size=8,weight='bold')
        ax.spines[['top','right']].set_visible(False)
        ax.tick_params(labelsize=7)
        ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
    for ext in ['pdf','svg']:
        fig.savefig(root/f'fn1_all_cassette_profile_figure.{ext}',bbox_inches='tight')
    plt.close(fig)
if __name__=='__main__':
    plot(Path(__file__).resolve().parent)
