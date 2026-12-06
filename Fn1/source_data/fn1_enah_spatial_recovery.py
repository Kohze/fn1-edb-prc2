"""Separate mean-level and spatial H3K27me1 recovery around annotated exons."""
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
tracks=pd.read_table(root/'fn1_enah_gene_tracks.tsv.gz')
meta=pd.read_table(root/'fn1_enah_gene_calibration.tsv')
exons=pd.read_table(root/'fn1_enah_gene_exons.tsv')
windows=pd.read_table(root/'fn1_enah_gene_windows.tsv').query("scale=='exact'")
rows=[]
bins=[]
for gene,g in windows.groupby('gene'):
    extent=exons[exons.gene.eq(gene)]
    lo,hi=int(extent.start.min())-250,int(extent.end.max())+250
    signals={}
    for lib in meta.itertuples():
        signal=np.zeros(hi-lo)
        block=tracks[tracks.gene.eq(gene)&tracks.srx.eq(lib.srx)].sort_values('start')
        assert (block.start.to_numpy()[1:]>=block.end.to_numpy()[:-1]).all()
        for seg in block.itertuples():
            signal[max(lo,seg.start)-lo:min(hi,seg.end)-lo]=seg.rpm/lib.discrete_rpm_step*1e6/lib.fly_denominator
        signals[lib.group]=signal
    focal=g[g.focal].iloc[0]
    anchor=(focal.start+focal.end)//2
    for exon in g.itertuples():
        center=(exon.start+exon.end)//2
        for radius in [1000,2000]:
            if center-radius<lo or center+radius>hi:continue
            if not exon.focal and abs(center-anchor)<2*radius:continue
            for width in [100,250,500]:
                profiles={k:v[center-radius-lo:center+radius-lo].reshape(-1,width).mean(axis=1)
                          for k,v in signals.items()}
                wt=profiles['WT']
                if exon.focal:
                    for j in range(len(wt)):
                        bins.append(dict(gene=gene,radius=radius,width=width,offset=-radius+j*width,
                                         **{k:v[j] for k,v in profiles.items()}))
                for k in ['KO','restored']:
                    test=profiles[k]
                    diff=test-wt
                    mse=(diff**2).mean()
                    bias=diff.mean()
                    shape=((diff-bias)**2).mean()
                    assert np.isclose(mse,bias*bias+shape)
                    corr=np.corrcoef(wt,test)[0,1] if min(wt.std(),test.std())>0 else np.nan
                    rows.append(dict(gene=gene,center=center,focal=exon.focal,radius=radius,width=width,
                                     group=k,bias=bias,mse=mse,shape_mse=shape,r=corr))
out=pd.DataFrame(rows)
out.to_csv(root/'fn1_enah_spatial_recovery.tsv',sep='\t',index=False)
pd.DataFrame(bins).to_csv(root/'fn1_enah_spatial_recovery_bins.tsv',sep='\t',index=False)
print(out.query('focal and radius==2000').round(3).to_string(index=False))
