"""Show the weaker boundary's fractional reduction in distance from wild type."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
data=pd.read_table(root/'fn1_all_cassette_focal_reference_pairs.tsv').query("estimator=='all partners'")
plt.rcParams.update({'font.size':8,'pdf.fonttype':42,'svg.fonttype':'none'})
fig,axes=plt.subplots(2,1,figsize=(7.1,3.8),layout='constrained',sharex=True)
for ax,gene,letter in zip(axes,['Fn1','Enah'],'ab'):
    frame=data.query('gene==@gene').groupby(['addback','wt','ko']).distance_return.min().unstack(['wt','ko']).sort_index(axis=1)
    arr=100*frame.to_numpy()
    im=ax.imshow(arr,aspect='auto',cmap='viridis',vmin=0,vmax=100)
    for (r,c),v in np.ndenumerate(arr):
        ax.text(c,r,f'{v:.0f}',ha='center',va='center',color='white' if v<55 else '#141414',fontsize=8)
    for x in [2.5,5.5]:ax.axvline(x,color='white',lw=2)
    ax.set(yticks=range(3),yticklabels=[a[-3:] for a in frame.index],ylabel='Addback')
    ax.set_title(f'{letter}   {gene} '+('EDB' if gene=='Fn1' else '11a'),loc='left',fontweight='bold')
axes[-1].set(xticks=range(9),xticklabels=[f'{w[-3:]} / {k[-3:]}' for w,k in frame.columns],xlabel='Wild-type / double-knockout library (accession suffix)')
fig.colorbar(im,ax=axes,shrink=.82,label='Distance to wild type recovered (%)')
for ext in ['pdf','svg']: fig.savefig(root/f'fn1_all_cassette_focal_reference_figure.{ext}')
