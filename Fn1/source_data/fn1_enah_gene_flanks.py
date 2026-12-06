"""Compare each exon-centered gain with two flanking, fully intronic 501-base windows."""
from pathlib import Path
import numpy as np
import pandas as pd
HERE=Path(__file__).resolve().parent

def main():
    d=pd.read_table(HERE/'fn1_enah_gene_windows.tsv').query("scale=='501bp'")
    ex=pd.read_table(HERE/'fn1_enah_gene_exons.tsv')
    meta=pd.read_table(HERE/'fn1_enah_gene_calibration.tsv')
    tracks=pd.read_table(HERE/'fn1_enah_gene_tracks.tsv.gz')
    rows=[]
    for gene,g in d.groupby('gene'):
        coords=ex[ex.gene==gene][['start','end']].drop_duplicates()
        a,b=coords.start.min(),coords.end.max()
        mask=np.zeros(b-a,dtype=bool)
        for u,v in coords.itertuples(index=False,name=None):mask[u-a:v-a]=True
        occupied=np.r_[0,np.cumsum(mask)]
        for width in [251,501,1001]:
            available=np.where(occupied[width:]==occupied[:-width])[0]+a
            transcripts=ex[ex.gene==gene].groupby('transcript').agg(lo=('start','min'),hi=('end','max'))
            for r in g.itertuples():
                center=(r.start+r.end)//2
                u0=center-width//2;v0=u0+width
                left=available[(available+width<=u0)&(available>=u0-5000)]
                right=available[(available>=v0)&(available<=u0+5000)]
                if not len(left) or not len(right):continue
                carrying=ex[(ex.gene==gene)&(ex.start==r.start)&(ex.end==r.end)].transcript.unique()
                span=transcripts.loc[carrying]
                if not ((span.lo<=left[-1])&(span.hi>=right[0]+width)).any():continue
                val={}
                for flank,u in [('left',left[-1]),('center',u0),('right',right[0])]:
                    val[flank+'_start']=u
                    scores={}
                    for lib in meta.itertuples():
                        qq=tracks[(tracks.srx==lib.srx)&(tracks.gene==gene)&(tracks.end>u)&(tracks.start<u+width)]
                        scores[lib.group]=sum((np.minimum(qq.end,u+width)-np.maximum(qq.start,u))*qq.rpm)/width/lib.discrete_rpm_step*1e6/lib.fly_denominator
                    ko=next(k for k in scores if k not in ['WT','restored'])
                    val[flank+'_gain']=scores['restored']-scores[ko]
                val['excess']=val['center_gain']-(val['left_gain']+val['right_gain'])/2
                rows.append(dict(gene=gene,start=r.start,end=r.end,u=u0,v=v0,focal=r.focal,ambiguous=r.ambiguous,width=width,**val))
    out=pd.DataFrame(rows)
    out.to_csv(HERE/'fn1_enah_gene_flanks.tsv',sep='\t',index=False)
    for (gene,width),g in out.groupby(['gene','width']):
        f,=g[g.focal].itertuples()
        c=g[(g.v<=f.u)|(g.u>=f.v)]
        print(gene,width,f.left_gain,f.right_gain,f.excess,len(c),(c.excess>=f.excess).sum(),c.excess.median())
if __name__=='__main__':main()
