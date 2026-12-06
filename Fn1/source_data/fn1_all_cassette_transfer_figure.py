"""Genotype-calibrated exon forecasts and the dependence of coexpression on sampling level."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parent
def plot(root):
    data=pd.read_table(root/'fn1_all_cassette_transfer_samples.tsv')
    tests=pd.read_table(root/'fn1_all_cassette_transfer_predictions.tsv')
    stats=pd.read_table(root/'fn1_all_cassette_transfer_stats.tsv')
    fig=plt.figure(figsize=(7.1,5.25),layout='constrained')
    gs=fig.add_gridspec(2,6)
    ax=[fig.add_subplot(gs[0,i:i+2]) for i in [0,2,4]]
    ax.extend(fig.add_subplot(gs[1,i:i+3]) for i in [0,3])
    for s,reg,title in zip(ax[:2],['Rbfox2','Esrp1'],['(a)   Fn1 EDB','(b)   Enah exon 11a']):
        d=data[(data.regulator==reg)&(data.study=='accessory')].groupby('group')[['psi','normalized']].mean()
        x=np.log2(d.normalized/d.loc['WT','normalized']);y=d.psi-d.loc['WT','psi']
        t=tests[(tests.regulator==reg)&(tests.group!='WT')]
        lo,hi=x.min(),x.max()
        s.plot([lo,hi],np.array([lo,hi])*t.slope.iloc[0],color='#686868',lw=1)
        s.axhline(0,color='.8',lw=.6,zorder=0)
        s.scatter(x,y,s=19,color='#566b80',label='Calibration genotypes',zorder=2)
        for r in t.itertuples():
            col='#a55232' if r.group=='EzhDKO' else '#147579'
            s.plot([r.log2fc]*2,[r.predicted,r.observed],color=col,lw=1)
            s.scatter(r.log2fc,r.predicted,facecolors='white',edgecolors=col,s=26,zorder=3)
            s.scatter(r.log2fc,r.observed,c=col,s=25,marker='D',label='Double KO' if r.group=='EzhDKO' else 'Addback',zorder=4)
        s.set(xlabel=reg+' RNA (log2 fold vs WT)',ylabel='Exon change from WT (pp)',ylim=(-32,32))
        s.set_title(title,loc='left',size=9,weight='bold')
        if reg=='Rbfox2':s.legend(frameon=False,fontsize=5.8,loc='upper left')
    s=ax[2]
    for off,reg,col in [(-.09,'Rbfox2','#a55232'),(.09,'Esrp1','#147579')]:
        v=stats[(stats.regulator==reg)&(stats.study=='accessory')].iloc[0]
        s.scatter(np.arange(3)+off,[v['between'],v.within,v.rep_adjusted],color=col,s=25,label=reg)
    s.axhline(0,lw=.6,c='.65');s.set(xticks=range(3),xticklabels=['Group\nmeans','Within\ngroup','Replicate\nadjusted'],ylim=(-1.08,1.08),ylabel='Rank correlation')
    s.legend(frameon=False,fontsize=6,loc='lower center')
    s.set_title('(c)   Scale of association',loc='left',weight='bold',size=9)
    controls=pd.read_table(root/'fn1_all_cassette_transfer_controls.tsv')
    for s,(reg,group),letter in zip(ax[3:],controls.groupby('regulator',sort=False),'de'):
        focal=group[group.gene==reg].iloc[0]
        rest=group[group.gene!=reg]
        for frame,col,label in [(rest,'#536c84','All matched genes'),(rest[rest.train_rmse<=focal.train_rmse],'#ae6848','As accurate in calibration')]:
            values=np.sort(frame.mean_error)
            s.step(values,np.arange(1,len(values)+1)/len(values),where='post',color=col,label=f'{label} (n={len(values)})',lw=1.2)
        s.axvline(focal.mean_error,color='.15',ls='--',lw=1,label=reg)
        s.set(xlabel='Mean external error (pp)',ylabel='Cumulative fraction',ylim=(-.02,1.04))
        s.set_title(f'({letter})   {reg} forecast specificity',loc='left',size=9,weight='bold')
        s.legend(frameon=False,fontsize=5.8,loc='lower right')
    for s in ax:s.spines[['top','right']].set_visible(False);s.tick_params(labelsize=7)
    out=root.parent if root.name=='source_data' else root.parents[2]/'output/manuscripts/Fn1'
    for ext in ['pdf','svg']:fig.savefig(out/f'figure_10.{ext}',bbox_inches='tight',pad_inches=.08)
    plt.close(fig)
if __name__=='__main__':
    with plt.rc_context({'font.size':8,'pdf.fonttype':42,'svg.fonttype':'none'}):plot(R)

