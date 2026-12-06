"""Display RNA coverage and splice displacement at the chromatin control windows."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
raw=pd.read_table(root/'fn1_enah_spatial_rna_contexts.tsv')
centers=raw.groupby(['gene','center','focal','unique_best']).eligible.any().reset_index()
covered=raw[raw.eligible].sort_values(['gene','center'])
assert not covered.duplicated(['gene','center']).any()
plt.rcParams.update({'font.size':8,'pdf.fonttype':42,'svg.fonttype':'none',
                     'axes.spines.top':False,'axes.spines.right':False})
fig=plt.figure(figsize=(7.1,6.1),layout='constrained')
top,bottom=fig.subfigures(2,1,height_ratios=[1.6,1])
a,b=top.subplots(1,2,gridspec_kw={'width_ratios':[.8,1.3]})
for i,(gene,aligned) in enumerate([('Fn1',True),('Fn1',False),('Enah',True),('Enah',False)]):
    z=centers[~centers.focal & centers.gene.eq(gene)&centers.unique_best.eq(aligned)]
    a.barh(i,len(z),color='.84',height=.47)
    a.barh(i,z.eligible.sum(),color='#32756d',height=.47)
    a.text(len(z)+.5,i,f'{z.eligible.sum()}/{len(z)}',va='center',fontsize=7)
a.set(yticks=range(4),yticklabels=['Fn1 aligned','Fn1 other','Enah aligned','Enah other'],ylim=(3.6,-.6),xlim=(0,26),xlabel='Control exon centers')
a.set_title('a   Junction coverage',fontweight='bold',loc='left')
labels=[]
for i,row in enumerate(covered.itertuples()):
    for j,(edge,marker) in enumerate([('left','o'),('right','|')]):
        b.scatter(getattr(row,edge+'_delta'),i+(j-.5)*.24,color='#276b63' if row.unique_best else '.45',
                  marker=marker,s=22,label=edge.capitalize() if i==0 else None)
    label={71613898:'Fn1 EDB',71603794:'Fn1 EDA',181911627:'Enah 11a'}.get(row.center,f'{row.gene} {row.center:,}')
    labels.append(label)
b.axvline(0,color='.65',lw=.8,ls=':')
for cut in [-15,15]: b.axvline(cut,color='.75',lw=.7,ls='--')
b.set(yticks=range(len(labels)),yticklabels=labels,ylim=(len(labels)-.45,-.55),xlabel='Knockout minus wild-type inclusion (pp)')
b.legend(frameon=False,fontsize=7,loc='lower left')
b.set_title('b   Changes at covered exons',fontweight='bold',loc='left')
phases=pd.read_table(root/'fn1_enah_spatial_grid_phases.tsv.gz')
for ax,scheme,letter,title in zip(bottom.subplots(1,2),['complete bins','translated window'],'cd',['Trim partial edge bins','Translate full window']):
    sub=phases[phases.scheme.eq(scheme)]
    m=100*sub.groupby(['exon','radius','width']).unique_best.mean().unstack(['radius','width']).loc[['EDA','EDB','11a']]
    ax.imshow(m,cmap='Blues',vmin=0,vmax=100,aspect='auto')
    for (r,c),v in np.ndenumerate(m.to_numpy()):
        ax.text(c,r,f'{v:.0f}',ha='center',va='center',color='white' if v>=55 else '.15')
    ax.axvline(2.5,color='white',lw=2)
    ax.set(yticks=range(3),yticklabels=['Fn1 EDA','Fn1 EDB','Enah 11a'],xticks=range(6),
           xticklabels=['100','250','500']*2,xlabel='2 kb window       |       4 kb window\nBin width (bases)')
    ax.set_title(f'{letter}   {title}',loc='left',fontweight='bold')
for ext in ['pdf','svg']: fig.savefig(root/f'fn1_enah_spatial_rna_figure.{ext}')
