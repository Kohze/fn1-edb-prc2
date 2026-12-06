"""Extract internal exon definitions and the original three calibrated tracks across both loci."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import gzip,re
import fsspec,pybigtools,pandas as pd,numpy as np

HERE=Path(__file__).resolve().parent
def main():
    gtf=HERE/'fn1_enah_M21_exons.gtf.gz'
    exons=[]
    with gzip.open(gtf,'rt') as f:
        for line in f:
            if not any(f'gene_name "{g}";' in line for g in ['Fn1','Enah']):continue
            chrom,_,feature,a,b,_,strand,_,attributes=line.rstrip().split('\t')
            if feature!='exon':continue
            attrs=dict(re.findall(r'(\w+) "([^"]+)"',attributes))
            if attrs.get('transcript_type')=='protein_coding':
                exons.append((attrs['gene_name'],attrs['transcript_id'],chrom,int(a)-1,int(b),strand,int(re.search(r'exon_number (\d+);',attributes)[1])))
    ex=pd.DataFrame(exons,columns=['gene','transcript','chrom','start','end','strand','ordinal'])
    ex.to_csv(HERE/'fn1_enah_gene_exons.tsv',sep='\t',index=False)
    m=pd.read_table(HERE/'ezh_spikein_calibrated_fly_aligned.tsv').drop_duplicates('srx')[['srx','gsm','group','track','discrete_rpm_step','fly_denominator']]
    m.to_csv(HERE/'fn1_enah_gene_calibration.tsv',sep='\t',index=False)
    def one(track):
        result=[]
        with fsspec.open(track.track,'rb',block_size=131072,cache_type='blockcache').open() as remote,pybigtools.open(remote) as bw:
            for gene,g in ex.groupby('gene'):
                a,b=int(g.start.min())-250,int(g.end.max())+250
                for left,right,rpm in bw.records('chr1',a,b):
                    result.append((track.srx,gene,int(left),int(right),float(rpm)))
        return result
    with ThreadPoolExecutor(3) as pool:
        rows=[row for batch in pool.map(one,m.itertuples()) for row in batch]
    pd.DataFrame(rows,columns=['srx','gene','start','end','rpm']).to_csv(HERE/'fn1_enah_gene_tracks.tsv.gz',sep='\t',index=False,compression={'method':'gzip','mtime':0})
if __name__=='__main__':main()
