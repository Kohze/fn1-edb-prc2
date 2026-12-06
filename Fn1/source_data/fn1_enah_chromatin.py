"""Measure the Enah cassette and flanks using the Fn1 manuscript's existing mouse/fly calibrations."""
from pathlib import Path
import numpy as np
import pandas as pd
import fsspec,pybigtools
from concurrent.futures import ThreadPoolExecutor
R=Path(__file__).resolve().parent
def main():
    old=pd.read_table(R/'ezh_spikein_calibrated_fly_aligned.tsv')
    meta=old.drop_duplicates('srx')
    enah=pd.read_table(R/'fn1_all_cassette_screen.tsv').query("returned and gene=='Enah'").iloc[0]
    mid=(enah.start+enah.end)//2
    windows=[('Enah','cassette_exact',enah.start,enah.end),('Enah','cassette',mid-250,mid+251),('Enah','flank_L',mid-1250,mid-250),('Enah','flank_R',mid+251,mid+1251)]
    windows.extend((x.gene,x.region,x.start,x.end) for x in old.query("gene=='Fn1_EDB' and group=='WT'").itertuples() if x.region in ['cassette','cassette_exact','flank_L','flank_R'])
    def one(track):
        result=[]
        with fsspec.open(track.track,'rb',block_size=65536,cache_type='blockcache').open() as f,pybigtools.open(f) as bw:
            for gene,region,start,end in windows:
                v=bw.values('chr1',start,end,exact=True,fillna=np.nan)
                rpm=np.nan_to_num(v).mean()
                result.append(dict(group=track.group,mark=track.mark,gsm=track.gsm,srx=track.srx,track=track.track,gene=gene,region=region,start=start,end=end,rpm=rpm,covered=np.isfinite(v).mean(),calibrated=rpm/track.discrete_rpm_step*1e6/track.fly_denominator))
        return result
    with ThreadPoolExecutor(3) as pool:out=pd.DataFrame([v for rows in pool.map(one,meta.itertuples()) for v in rows])
    chk=out.query("gene=='Fn1_EDB'").merge(old,on=['group','gene','region'],validate='one_to_one')
    assert len(chk)==12 and np.allclose(chk.calibrated_x,chk.calibrated_y,atol=2e-6)
    out.to_csv(R/'fn1_enah_calibrated_windows.tsv',sep='\t',index=False)
    print(out.pivot(index=['gene','region'],columns='group',values='calibrated').round(3))
if __name__=='__main__':main()
