"""Compare the focal H3K27me1 change with internal exon windows in each gene."""
from pathlib import Path
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent

def main():
    ex=pd.read_table(HERE/'fn1_enah_gene_exons.tsv')
    meta=pd.read_table(HERE/'fn1_enah_gene_calibration.tsv')
    tracks=pd.read_table(HERE/'fn1_enah_gene_tracks.tsv.gz')
    focal=pd.read_table(HERE/'fn1_all_cassette_screen.tsv').query('returned').set_index('gene')
    old=pd.read_table(HERE/'fn1_enah_calibrated_windows.tsv')
    windows=[];ranks=[]
    for gene,g in ex.groupby('gene'):
        a,b=focal.loc[gene,['start','end']].astype(int)
        internal=g[(g.ordinal>1)&(g.ordinal<g.groupby('transcript').ordinal.transform('max'))]
        coords=internal[['start','end']].drop_duplicates().sort_values('start')
        all_coords=g[['start','end']].drop_duplicates()
        assert ((coords.start==a)&(coords.end==b)).any()
        nt=g.transcript.nunique()
        for row in coords.itertuples():
            mid=(row.start+row.end)//2
            ambiguous=((all_coords.start<row.end)&(all_coords.end>row.start)).sum()>1
            shared=internal[(internal.start==row.start)&(internal.end==row.end)].transcript.nunique()==nt
            for scale,u,v in [('exact',row.start,row.end),('501bp',mid-250,mid+251)]:
                d=dict(gene=gene,start=row.start,end=row.end,scale=scale,u=u,v=v,focal=(row.start,row.end)==(a,b),ambiguous=ambiguous,shared=shared)
                for lib in meta.itertuples():
                    t=tracks[(tracks.srx==lib.srx)&(tracks.gene==gene)&(tracks.end>u)&(tracks.start<v)]
                    overlap=np.minimum(t.end,v)-np.maximum(t.start,u)
                    assert overlap.sum()<=v-u
                    d[lib.group]=sum(overlap*t.rpm)/(v-u)/lib.discrete_rpm_step*1e6/lib.fly_denominator
                windows.append(d)
    d=pd.DataFrame(windows)
    ko=next(g for g in meta.group if g not in ['WT','restored'])
    d['gain']=d.restored-d[ko]
    d['loss']=d.WT-d[ko]
    for (gene,scale),v in d.groupby(['gene','scale']):
        h,=v[v.focal].itertuples()
        prev=old[(old.gene==('Fn1_EDB' if gene=='Fn1' else gene))&(old.region==('cassette' if scale=='501bp' else 'cassette_exact'))]
        assert len(prev)==3 and all(np.isclose(getattr(h,m.group),m.calibrated,atol=2e-6) for m in prev.itertuples())
        other=v[(v.v<=h.u)|(v.u>=h.v)]
        for label,s in [('all',other),('unambiguous',other[~other.ambiguous]),('shared',other[other.shared])]:
            ranks.append(dict(gene=gene,scale=scale,controls=label,n=len(s),gain=h.gain,median=s.gain.median(),greater_equal=(s.gain>=h.gain-1e-8).sum(),positive=(s.gain>1e-8).sum(),wt_loss_and_gain=((s.loss>1e-8)&(s.gain>1e-8)).sum()))
    result=pd.DataFrame(ranks)
    d.to_csv(HERE/'fn1_enah_gene_windows.tsv',sep='\t',index=False)
    result.to_csv(HERE/'fn1_enah_gene_ranks.tsv',sep='\t',index=False)
    print(result.round(3).to_string(index=False))
if __name__=='__main__':main()
