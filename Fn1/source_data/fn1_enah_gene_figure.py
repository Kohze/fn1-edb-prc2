"""Show the local calibrated tracks and exon-to-flank contrasts across window scales."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
tracks=pd.read_table(root/'fn1_enah_gene_tracks.tsv.gz')
meta=pd.read_table(root/'fn1_enah_gene_calibration.tsv')
data=pd.read_table(root/'fn1_enah_gene_flanks.tsv')
fig,axes=plt.subplots(3,2,figsize=(7.1,7.15),layout='constrained',sharey='row')
for j,(gene,exon) in enumerate([('Fn1','Fn1 EDB'),('Enah','Enah 11a')]):
    g=data[data.gene==gene]
    f,=g[g.focal&(g.width==501)].itertuples()
    center=(f.start+f.end)//2
    a,b,c=axes[:,j]
    lo=center-2050;hi=center+2051
    for lib in meta.itertuples():
        t=tracks[(tracks.srx==lib.srx)&(tracks.gene==gene)&(tracks.end>lo)&(tracks.start<hi)]
        bases=np.zeros(hi-lo)
        for seg in t.itertuples():
            bases[max(0,seg.start-lo):min(hi,seg.end)-lo]=seg.rpm/lib.discrete_rpm_step*1e6/lib.fly_denominator
        label,col={'WT':('Wild type','#424a55'),'restored':('Addback','#126d74')}.get(lib.group,('Knockout','#b45330'))
        a.plot(np.arange(-2000,2001)/1000,np.convolve(bases,np.ones(101)/101,'valid'),lw=1,color=col,label=label)
    a.axvspan((f.start-center)/1000,(f.end-center)/1000,color='.72',alpha=.38,zorder=0)
    for start,color in [(f.left_start,'#a9a9a9'),(f.center_start,'#146e76'),(f.right_start,'#a9a9a9')]:
        a.plot([(start-center)/1000,(start+501-center)/1000],[-.22]*2,color=color,lw=2.4,clip_on=False)
    a.set(xlim=(-2,2),xlabel='Distance from cassette center (kb)')
    a.set_title(f'({"ab"[j]}) {exon} chromatin profile',loc='left',size=9)
    if j==0:a.set_ylabel('Calibrated H3K27me1');a.legend(frameon=False,fontsize=6,ncol=3,loc='upper left')
    for i,(width,v) in enumerate(g.groupby('width')):
        hit,=v[v.focal].itertuples()
        vals=np.sort(v.loc[(v.v<=hit.u)|(v.u>=hit.v),'excess'])
        b.scatter(i+np.linspace(-.19,.19,len(vals)),vals,color='#818b93',s=7,alpha=.72,label='Other exon windows' if i==0 else None)
        b.scatter(i,hit.excess,color='#a43e27',marker='D',s=27,label='Focal cassette' if i==0 else None,zorder=3)
    b.axhline(0,color='.45',lw=.6,zorder=0)
    b.set(xticks=range(3),xticklabels=['251','501','1,001'],xlabel='Window width (bases)',xlim=(-.48,2.48))
    b.set_title(f'({"cd"[j]}) {exon} relative to intronic flanks',loc='left',size=9)
    if j==0:b.set_ylabel('Exon minus flank gain');b.legend(frameon=False,fontsize=6,loc='lower left')
    spatial=pd.read_table(root/'fn1_enah_spatial_recovery_bins.tsv').query('radius==2000 and width==250 and gene==@gene')
    for condition,color,mark in [('KO','#b45330','s'),('restored','#126d74','o')]:
        c.scatter(spatial.WT,spatial[condition],s=15,color=color,marker=mark,
                  label='Knockout' if condition=='KO' else 'Addback')
    c.plot([0,3.3],[0,3.3],ls=':',lw=.8,color='.5',zorder=0)
    c.set(xlim=(-.08,3.4),ylim=(-.08,3.4),xlabel='Wild-type H3K27me1')
    if j==0:
        c.set_ylabel('Perturbed H3K27me1')
        c.legend(frameon=False,fontsize=6,loc='upper left')
    peak=spatial.loc[spatial.restored.idxmax()]
    c.annotate(f'{peak.offset/1000:+.2f} kb',(peak.WT,peak.restored),xytext=(7,-2),
               textcoords='offset points',fontsize=7)
    c.set_title(f'({"ef"[j]}) {exon} matched genomic bins',loc='left',size=9)
for ax in axes.flat:
    ax.spines[['right','top']].set_visible(False);ax.tick_params(labelsize=7)
    ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
for ext in ['pdf','svg']:fig.savefig(root/f'fn1_enah_gene_figure.{ext}',bbox_inches='tight')
