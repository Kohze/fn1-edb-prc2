"""Audit alignment over every integer placement of a bin grid within an unchanged analysis window."""
from pathlib import Path
import numpy as np
import pandas as pd
root=Path(__file__).resolve().parent
tracks=pd.read_table(root/'fn1_enah_gene_tracks.tsv.gz')
meta=pd.read_table(root/'fn1_enah_gene_calibration.tsv').set_index('group')
ref=pd.read_table(root/'fn1_enah_spatial_controls.tsv').query("condition=='restored'").set_index(['center','radius','width'])
rows=[]
for exon,gene,center in [('EDA','Fn1',71603794),('EDB','Fn1',71613898),('11a','Enah',181911627)]:
    for radius in [1000,2000]:
        lo,hi=center-radius-250,center+radius+250
        arrays=[]
        for group in ['WT','restored']:
            lib=meta.loc[group]
            signal=np.zeros(hi-lo)
            for s in tracks[tracks.gene.eq(gene)&tracks.srx.eq(lib.srx)&(tracks.end>lo)&(tracks.start<hi)].itertuples():
                signal[max(s.start,lo)-lo:min(s.end,hi)-lo]=s.rpm*1e6/(lib.discrete_rpm_step*lib.fly_denominator)
            arrays.append(np.r_[0,np.cumsum(signal)])
        for width in [100,250,500]:
            for phase in range(width):
                for scheme in ['complete bins','translated window']:
                    if scheme=='complete bins':
                        starts=250+np.arange(phase,2*radius-width+1,width)
                    else:
                        offset=phase if phase<(width+1)//2 else phase-width
                        starts=250+offset+np.arange(0,2*radius,width)
                    wt,add=[(c[starts+width]-c[starts])/width for c in arrays]
                    errors=np.array([np.mean((wt-np.roll(add,k))**2) for k in range(len(starts))])
                    if phase==0:assert np.isclose(ref.at[(center,radius,width),'observed'],errors[0])
                    rows.append(dict(exon=exon,gene=gene,radius=radius,width=width,phase=phase,scheme=scheme,bins=len(wt),
                                     unique_best=np.all(errors[1:]>errors[0]+1e-12),
                                     margin=errors[1:].min()-errors[0]))
out=pd.DataFrame(rows)
out.to_csv(root/'fn1_enah_spatial_grid_phases.tsv.gz',sep='\t',index=False)
print(out.groupby(['scheme','radius','width','exon']).unique_best.mean().unstack().round(3))
