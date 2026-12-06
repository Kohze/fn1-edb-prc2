"""Independent depletion ranks, splice responses and transfer to the PRC2 series."""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
def plot(root):
    rank=pd.read_table(root/'fn1_all_cassette_rbfox_full_rank.tsv').query('depth>=20').sort_values('joint',ascending=False)
    effects=pd.read_table(root/'fn1_all_cassette_signature_effects.tsv')
    samples=pd.read_table(root/'fn1_enah_mesc_rbfox2.tsv')
    core=pd.read_table(root/'fn1_all_cassette_transfer_samples.tsv').query("study=='reconstitution'").rename(columns={'host':'gene','psi':'usage'})
    scores=pd.read_table(root/'fn1_all_cassette_signature_scores.tsv').query("threshold==10 and panel=='all'")
    fig,ax=plt.subplots(2,2,figsize=(7.1,5.5),layout='constrained')
    rankax,rawax,genes,transfer=ax.flat
    rankax.scatter(rank['shFox2-1'],rank['shFox2-2'],color='#929a9c',s=7,alpha=.52,lw=0)
    for r in rank.head(3).to_dict('records'):
        x,y=r['shFox2-1'],r['shFox2-2']
        rankax.scatter(x,y,color='#893e24',s=18)
        rankax.annotate(r['gene'],(x,y),xytext=(-4,6),textcoords='offset points',ha='right',fontsize=7)
    rankax.set(xlabel='Hairpin 1 response (pp)',ylabel='Hairpin 2 response (pp)')
    groups=['shLuc','shGFP','shFox2-1','shFox2-2','WT','EzhDKO','addback']
    merged=pd.concat([samples,core],ignore_index=True)
    colors={'Enah':'#ae542e','Fn1':'#236e77'}
    for gene,color in colors.items():
        offset=.11 if gene=='Fn1' else -.11
        for i,k in enumerate(groups):
            v=merged[(merged.gene==gene)&(merged.group==k)].usage.to_numpy()
            rawax.scatter(i+offset+np.linspace(-.04,.04,len(v)),v,color=color,s=11,label=gene if i==0 else None)
            rawax.hlines(v.mean(),i+offset-.14,i+offset+.14,color=color,lw=2)
    rawax.axvline(3.5,color='.7',ls=':',lw=.8)
    rawax.set(xticks=range(7),xticklabels=['Luc','GFP','KD1','KD2','WT','DKO','Addback'],ylabel='Exon inclusion (%)',ylim=(0,103))
    rawax.tick_params(axis='x',rotation=35)
    rawax.legend(frameon=False,fontsize=7)
    g=effects[(effects.strength>=10)].sort_values('strength',ascending=False)
    for i,r in enumerate(g.itertuples()):
        for j,(effect,color,marker) in enumerate([(r.ko_delta,'#725585','o'),(r.residual,'#46837c','s')]):
            genes.plot(effect,i+(j-.5)*.24,marker=marker,color=color,ms=4,label=('Double KO','Addback')[j] if i==0 else None)
    labels=[r.gene if r.gene!='Tpm1' else r.gene+' '+r.event.split('-')[1][-4:] for r in g.itertuples()]
    genes.set(yticks=range(len(g)),yticklabels=labels,ylim=(len(g)-.4,-.6),xlabel='Change from wild type (pp)')
    genes.axvline(0,color='.55',ls=':',lw=.8);genes.legend(frameon=False,fontsize=7)
    for i,k in enumerate(groups):
        label='DKO' if k=='EzhDKO' else k
        v=scores[(scores.group==label)&scores.study.isin(['depletion','core'])].score.to_numpy()
        transfer.scatter(i+np.linspace(-.09,.09,len(v)),v,color='#425c71',s=14)
        transfer.hlines(v.mean(),i-.22,i+.22,color='#293d46',lw=2)
    transfer.axhline(0,color='.55',ls=':',lw=.8);transfer.axvline(3.5,color='.7',ls=':',lw=.8)
    transfer.set(xticks=range(7),xticklabels=['Luc','GFP','KD1','KD2','WT','DKO','Addback'],ylabel='Depletion signature (pp)')
    transfer.tick_params(axis='x',rotation=35)
    for a,h in zip(ax.flat,['a   Concordance of depletion reagents','b   Exon responses by library','c   PRC2 responses of sensitive exons','d   Signature excluding Fn1 and Enah']):
        a.set_title(h,loc='left',size=9,weight='bold')
        a.spines[['right','top']].set_visible(False);a.tick_params(labelsize=7)
        a.xaxis.label.set_size(8);a.yaxis.label.set_size(8)
    out=root.parent if root.name=='source_data' else root.parents[2]/'output/manuscripts/Fn1'
    for ext in ['pdf','svg']:fig.savefig(out/f'figure_11.{ext}',bbox_inches='tight',pad_inches=.1)
    plt.close(fig)
