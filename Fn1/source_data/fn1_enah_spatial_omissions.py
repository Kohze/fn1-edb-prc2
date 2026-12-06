"""Assess spatial alignment after omitting contiguous blocks from both H3K27me1 profiles."""
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
data=pd.read_table(root/'fn1_enah_spatial_recovery_bins.tsv').query('width==100')
rows=[]
for (gene,radius),g in data.groupby(['gene','radius']):
    g=g.sort_values('offset')
    wt,add=g[['WT','restored']].to_numpy().T
    for length in [1,3,5]:
        wt_sums=np.convolve(wt,np.ones(length),'valid')
        add_sums=np.convolve(add,np.ones(length),'valid')
        for first in range(len(wt)-length+1):
            keep=np.ones(len(wt),dtype=bool)
            keep[first:first+length]=False
            for scheme in ['shared coordinates','joined flanks']:
                a,b=(wt,add) if scheme=='shared coordinates' else (wt[keep],add[keep])
                mask=keep if scheme=='shared coordinates' else np.ones(len(a),dtype=bool)
                errors=[]
                overlaps=[]
                for k in range(len(a)):
                    use=mask & np.roll(mask,k)
                    delta=a[use]-np.roll(b,k)[use]
                    errors.append(np.mean(delta**2))
                    overlaps.append(use.sum())
                margin=min(errors[1:])-errors[0]
                rows.append(dict(gene=gene,radius=radius,width=100,length=length,offset=int(g.offset.iloc[first]),
                                 wt_peak=np.isclose(wt_sums[first],wt_sums.max()),addback_peak=np.isclose(add_sums[first],add_sums.max()),
                                 scheme=scheme,min_overlap=min(overlaps),n_zero=overlaps[0],margin=margin,unique_best=margin>1e-12))
out=pd.DataFrame(rows)
out.to_csv(root/'fn1_enah_spatial_omissions.tsv',sep='\t',index=False)
print(out.query("radius==2000").groupby(['gene','scheme','length']).unique_best.agg(['sum','size']))
print(out.query("radius==2000 and length==5 and (wt_peak or addback_peak)").to_string(index=False))
