"""Compare spatial alignment to wild type at focal and same-gene exon centers."""
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
windows = pd.read_table(root/'fn1_enah_gene_windows.tsv').query("scale=='exact'").copy()
tracks = pd.read_table(root/'fn1_enah_gene_tracks.tsv.gz')
meta = pd.read_table(root/'fn1_enah_gene_calibration.tsv')
exons = pd.read_table(root/'fn1_enah_gene_exons.tsv')
rows=[]
for gene,g in windows.groupby('gene'):
    g=g.assign(center=(g.start+g.end)//2)
    focal,=g.loc[g.focal,'center']
    centers=sorted(set(g.center))
    ext=exons[exons.gene.eq(gene)]
    lo,hi=int(ext.start.min())-250,int(ext.end.max())+250
    signals={}
    for lib in meta.itertuples():
        base=np.zeros(hi-lo)
        t=tracks[tracks.gene.eq(gene)&tracks.srx.eq(lib.srx)].sort_values('start')
        assert (t.start.to_numpy()[1:]>=t.end.to_numpy()[:-1]).all()
        for v in t.itertuples():
            left,right=max(lo,v.start),min(hi,v.end)
            if right>left: base[left-lo:right-lo]=v.rpm*1e6/(lib.discrete_rpm_step*lib.fly_denominator)
        signals[lib.group]=base
    for radius in [1000,2000]:
        eligible=[c for c in centers if lo<=c-radius and c+radius<=hi and (c==focal or abs(c-focal)>=2*radius)]
        # Left-to-right greedy selection gives a maximum-size set of disjoint equal-width control windows.
        disjoint=[]
        for c in eligible:
            if c!=focal and (not disjoint or c>=disjoint[-1]+2*radius): disjoint.append(c)
        for width in [100,250,500]:
            for c in eligible:
                v={k:x[c-radius-lo:c+radius-lo].reshape(-1,width).mean(axis=1) for k,x in signals.items()}
                for condition in ['KO','restored']:
                    ref,profile=v['WT'],v[condition]
                    errors=np.array([np.mean((ref-np.roll(profile,j))**2) for j in range(len(ref))])
                    tol=1e-12
                    rows.append(dict(gene=gene,center=c,focal=c==focal,disjoint=c in disjoint,radius=radius,width=width,
                                     condition=condition,observed=errors[0],median_shift=np.median(errors[1:]),
                                     unique_best=(errors[1:]>errors[0]+tol).all(),
                                     shifts_better=(errors[1:]<errors[0]-tol).sum(),n_shifts=len(ref)-1))
out=pd.DataFrame(rows)
out.to_csv(root/'fn1_enah_spatial_controls.tsv',sep='\t',index=False)
d=out.query('radius==2000 and width==100')
print(d.groupby(['condition','gene','focal']).unique_best.agg(['sum','size']))
print(d[d.disjoint].groupby(['condition','gene']).unique_best.agg(['sum','size']))
