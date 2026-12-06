"""Map H3K27me1 loss and recovery at the focal loci and evaluate positional agreement."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
bins=pd.read_table(root/'fn1_enah_spatial_recovery_bins.tsv').query('radius==2000 and width==100')
shifts=pd.read_table(root/'fn1_enah_bin_return_shifts.tsv').query('radius==2000 and width==100')
palette=['#dddeda','#655a75','#93bfb1','#286b62','#b4512d']
labels=['No knockout loss','No gain after loss','Partial or exact return','Overshoot, closer','Overshoot, as far or farther']
plt.rcParams.update({'font.size':8,'pdf.fonttype':42,'svg.fonttype':'none',
                     'axes.spines.top':False,'axes.spines.right':False})
fig,(a,b,c)=plt.subplots(3,1,figsize=(7.1,6.45),height_ratios=[1,2,1.35],layout='constrained')
states=[]
for gene in ['Fn1','Enah']:
    g=bins[bins.gene.eq(gene)].sort_values('offset')
    lost=g.KO<g.WT
    closer=(g.restored-g.WT).abs()<(g.KO-g.WT).abs()
    states.append(np.select([~lost,g.restored<=g.KO,g.restored<=g.WT,closer],[0,1,2,3],default=4))
a.imshow(states,extent=(-2,2,1.5,-.5),cmap=ListedColormap(palette),
         norm=BoundaryNorm(np.arange(-.5,5),5),aspect='auto',interpolation='nearest')
a.set(yticks=[0,1],yticklabels=['Fn1 EDB','Enah 11a'],xlabel='Distance from cassette midpoint (kb)')
a.legend(handles=[Patch(color=c,label=t) for c,t in zip(palette,labels)],frameon=False,
         ncol=3,fontsize=7,bbox_to_anchor=(.5,-.53),loc='upper center')
a.set_title('a   Return of H3K27me1 in individual 100-base bins',loc='left',fontweight='bold')
for gene,col,marker in [('Fn1','#286b62','o'),('Enah','#b4512d','^')]:
    g=shifts[shifts.gene.eq(gene)].copy()
    g['offset']=((g.shift_bins+20)%40-20)/10
    g=g.sort_values('offset')
    b.plot(g.offset,g.mse,color=col,lw=1.3,label=gene)
    row=g[g.shift_bins.eq(0)].iloc[0]
    b.scatter(0,row.mse,color=col,marker=marker,s=25,zorder=3)
b.set(xlabel='Circular displacement of addback profile (kb)',ylabel='Mean squared difference\nfrom wild type')
b.legend(frameon=False,fontsize=8)
b.set_title('b   Agreement with the wild-type spatial profile',loc='left',fontweight='bold')
controls=pd.read_table(root/'fn1_enah_spatial_controls.tsv').query('radius==2000 and width==100 and not focal')
for j,(gene,subset) in enumerate([('Fn1','all'),('Fn1','disjoint'),('Enah','all'),('Enah','disjoint')]):
    v=controls[controls.gene.eq(gene)]
    if subset=='disjoint':v=v[v.disjoint]
    rates=[]
    for group,color,marker,label in [('KO','#655a75','s','Knockout'),('restored','#286b62','o','Addback')]:
        success=v[v.condition.eq(group)].unique_best
        rate=100*success.mean()
        rates.append(rate)
        c.scatter(rate,j,color=color,marker=marker,s=25,label=label if j==0 else None,zorder=3)
        c.annotate(f'{success.sum()}/{len(success)}',(rate,j),xytext=(0,6),textcoords='offset points',ha='center',fontsize=7)
    c.plot(rates,[j,j],color='.65',lw=1)
c.set(yticks=range(4),yticklabels=['Fn1, all','Fn1, disjoint','Enah, all','Enah, disjoint'],
      ylim=(3.55,-.65),xlim=(0,103),xlabel='Control windows with best alignment at zero displacement (%)')
c.legend(loc='lower right',frameon=False,fontsize=7)
c.set_title('c   Positional agreement elsewhere in the same genes',loc='left',fontweight='bold')
for ext in ['pdf','svg']: fig.savefig(root/f'fn1_enah_bin_return_figure.{ext}')
