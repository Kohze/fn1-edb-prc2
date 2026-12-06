"""Extract the deposited unstranded crosslink signals across the focal cassette neighborhoods."""
from pathlib import Path
import pybigtools
import pandas as pd
import numpy as np
R=Path(__file__).resolve().parent
def run():
    exons=pd.read_table(R/'fn1_all_cassette_grid_clip_sites.tsv').query('returned')
    rows=[]
    for gsm,track in [('GSM1324105','FHFOX2'),('GSM1324104','UntagFOX2')]:
        url=f'https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM1324nnn/{gsm}/suppl/{gsm}_{track}_iCLIP_crosslinks.bw'
        with pybigtools.open(url) as bw:
            for e in exons.itertuples():
                lo=e.start_mm9-1200;hi=e.end_mm9+1200
                assert e.strand_mm9=='-'
                vals=np.nan_to_num(bw.values(e.chrom_mm9,lo,hi))
                for i,val in enumerate(vals):
                    rows.append(dict(gene=e.gene,event=e.event,track=track,url=url,pos0=lo+i,relative=e.end_mm9-1-(lo+i),value=val))
    d=pd.DataFrame(rows);d.to_csv(R/'fn1_all_cassette_grid_clip_profiles.tsv.gz',sep='\t',index=False)
    print(d.groupby(['track','gene']).value.agg(['sum','max']))
if __name__=='__main__':run()
