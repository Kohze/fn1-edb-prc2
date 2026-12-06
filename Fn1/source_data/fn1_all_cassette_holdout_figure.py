"""Display the weakest knockout shift and largest addback residual across both boundaries."""
from pathlib import Path
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
data=pd.read_table(root/'fn1_all_cassette_holdout.tsv').query('full_hit').copy()
data['shift']=data[['shift_left','shift_right']].min(axis=1)
data['residual']=data[['residual_left','residual_right']].abs().max(axis=1)
fig,axes=plt.subplots(2,2,figsize=(6.3,4.7),layout='constrained')
for j,(gene,exon) in enumerate([('Fn1','Fn1 EDB'),('Enah','Enah 11a')]):
    g=data[data.gene==gene]
    for i,(other,metric,label,limit) in enumerate([('ko','shift','Knockout shift',40),('addback','residual','Addback residual',10)]):
        p=g.pivot_table(index='wt',columns=other,values=metric)
        ax=axes[i,j]
        ax.imshow(p,cmap='Blues' if i==0 else 'Purples',vmin=0,vmax=limit)
        for y,x in np.ndindex(p.shape):
            val=p.iloc[y,x]
            fail=val<15 if i==0 else val>5
            if fail:ax.add_patch(Rectangle((x-.46,y-.46),.92,.92,fill=False,lw=1.5,edgecolor='#d87523'))
            ax.text(x,y,f'{val:.2f}',color='white' if val>limit*.55 else '#171717',ha='center',va='center',size=9)
        ax.set(xticks=range(3),yticks=range(3),xticklabels=['1','2','3'],yticklabels=['1','2','3'],xlabel= ('Knockout' if i==0 else 'Addback')+' replicate',ylabel='Wild-type replicate')
        ax.set_title('('+ 'abcd'[2*i+j]+') '+exon+' '+label.lower(),loc='left',size=9)
        ax.tick_params(length=0,labelsize=8);ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
for ext in ['pdf','svg']:fig.savefig(root/f'fn1_all_cassette_holdout_figure.{ext}',bbox_inches='tight')
