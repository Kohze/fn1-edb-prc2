"""Compare published strand-specific RBFOX2 clusters with lifted cassette coordinates."""
import gzip
from collections import defaultdict
from pathlib import Path
import numpy as np
import pandas as pd
R=Path(__file__).resolve().parent
def run():
    panel=pd.read_table(R/'fn1_all_cassette_screen.tsv').sort_values(['chrom','start'])
    groups={c:(v.start.to_numpy(),v.end.to_numpy(),v.index.to_numpy()) for c,v in panel.groupby('chrom')}
    lifted=defaultdict(list)
    with gzip.open(R/'mm10ToMm9.over.chain.gz','rt') as f:
        for line in f:
            v=line.split()
            if not v:continue
            if v[0]=='chain':
                chrom,query,st=v[2],v[7],v[9];t,q,qs=int(v[5]),int(v[10]),int(v[8]);assert v[4]=='+'
                continue
            n=int(v[0])
            if chrom in groups:
                starts,ends,idx=groups[chrom];lo,hi=starts.searchsorted([t,t+n])
                for i in range(lo,hi):
                    if ends[i]>t+n:continue
                    a,b=q+starts[i]-t,q+ends[i]-t
                    if st=='-':a,b=qs-b,qs-a
                    lifted[idx[i]].append((query,a,b,st))
            if len(v)==3:t+=n+int(v[1]);q+=n+int(v[2])
    peaks=pd.read_table(R/'fn1_all_cassette_grid_clip_mm9.bed.gz')
    peaks['gene_id']=peaks.ID_summitposition.str.split('_').str[0]
    grouped={k:g for k,g in peaks.groupby(['#chrom','strand','gene_id'])}
    results=[];individual=[]
    for row in panel.itertuples():
        maps=set(lifted[row.Index])
        if len(maps)!=1:continue
        ch,a,b,st=maps.pop()
        strand=row.strand if st=='+' else ('-' if row.strand=='+' else '+')
        g=grouped.get((ch,strand,row.event.split('.')[0]),peaks.iloc[:0]).copy()
        # Positive signed distances lie downstream in transcriptional orientation.
        g['distance']=np.where(g.end<=a,g.end-a,np.where(g.start>=b,g.start-b,0))*(1 if strand=='+' else -1)
        g['event']=row.event;g['gene']=row.gene
        if row.returned:individual.append(g)
        results.append(dict(event=row.event,gene=row.gene,returned=row.returned,chrom_mm9=ch,start_mm9=a,end_mm9=b,strand_mm9=strand,within_250=(g.distance.abs()<=250).sum(),up_500=g.distance.between(-500,-1).sum(),down_500=g.distance.between(1,500).sum(),nearest=g.loc[g.distance.abs().idxmin(),'distance'] if len(g) else np.nan))
    d=pd.DataFrame(results);d.to_csv(R/'fn1_all_cassette_grid_clip_sites.tsv',sep='\t',index=False)
    g=pd.concat(individual);g.to_csv(R/'fn1_all_cassette_grid_clip_focal.tsv',sep='\t',index=False)
    print(d[d.returned].to_string(index=False),len(d),(d.down_500>0).sum())
    print(g[g.distance.abs()<=1000][['gene','start','end','distance','coverage_FoldEnrOverCtrl_qval']])
if __name__=='__main__':run()
