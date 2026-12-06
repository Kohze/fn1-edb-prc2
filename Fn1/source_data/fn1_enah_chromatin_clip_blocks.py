"""Locate published RBFOX2 iCLIP signal relative to the strongest local H3K27me1 addback block."""
from pathlib import Path
import gzip
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parent
chain=root/'mm10ToMm9.over.chain.gz'
if not chain.exists():chain=root.parent/'reference_tables'/chain.name
peaks=pd.read_table(root/'fn1_all_cassette_grid_clip_focal.tsv')
cross=pd.read_table(root/'fn1_all_cassette_grid_clip_profiles.tsv.gz')
cal=pd.read_table(root/'fn1_enah_spatial_recovery_bins.tsv').query('radius==2000 and width==100')
ex=pd.read_table(root/'fn1_all_cassette_screen.tsv').query('returned')
# Require one ungapped, orientation-preserving chain block across the complete assayed CLIP window.
shifts={g:[] for g in ex.gene}
with gzip.open(chain,'rt') as f:
    for line in f:
        v=line.split()
        if not v:continue
        if v[0]=='chain':
            active=v[2]==v[7]=='chr1' and v[4]==v[9]=='+'
            a,b=int(v[5]),int(v[10])
        else:
            n=int(v[0])
            if active:
                for r in ex.itertuples():
                    if a<=r.start-1200 and r.end+1200<=a+n:shifts[r.gene].append(b-a)
            if len(v)==3:a+=n+int(v[1]);b+=n+int(v[2])
rows=[]
for r in ex.itertuples():
    shift,=shifts[r.gene]
    mid=(r.start+r.end)//2
    g=cross[cross.gene.eq(r.gene)].pivot(index='pos0',columns='track',values='value')
    g.index=g.index-shift-mid
    assert (g.index==np.arange(r.start-mid-1200,r.end-mid+1200)).all()
    cluster=np.zeros(len(g),bool);summit=np.zeros(len(g),bool)
    pos=g.index.to_numpy()+shift+mid
    for p in peaks[peaks.gene.eq(r.gene)].itertuples():
        cluster|=(pos>=p.start)&(pos<p.end)
        summit|=(pos>=p.summit_start)&(pos<p.summit_end)
    g=g.assign(cluster=cluster,summit=summit)
    b=cal[cal.gene.eq(r.gene)].sort_values('offset')
    hist=b.set_index('offset').restored
    for off in b.offset:
        if off<g.index.min() or off+499>g.index.max():continue
        h=g.loc[off:off+499]
        rows.append(dict(gene=r.gene,offset=off,start_mm10=mid+off,start_mm9=mid+off+shift,
                         histone=hist.loc[off:off+400].mean(),cluster_bases=h.cluster.sum(),summit_bases=h.summit.sum(),
                         tagged=h.FHFOX2.sum(),untagged=h.UntagFOX2.sum(),tagged_total=g.FHFOX2.sum(),
                         control_total=g.UntagFOX2.sum()))
out=pd.DataFrame(rows)
out.to_csv(root/'fn1_enah_chromatin_clip_blocks.tsv',sep='\t',index=False)
for gene,v in out.groupby('gene'):
    print(gene,v.nlargest(1,'histone').to_string(index=False),v.nlargest(1,'tagged').to_string(index=False))
