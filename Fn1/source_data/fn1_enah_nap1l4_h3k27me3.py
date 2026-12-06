"""Extract and summarize ChIP-Atlas mm10 H3K27me3 intervals at Nap1l4 and Phlda2."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import fsspec
import numpy as np
import pandas as pd
import pybigtools

root=Path(__file__).resolve().parent
sample_file=root/"fn1_enah_nap1l4_h3k27me3_manifest.tsv"
interval_file=root/"fn1_enah_nap1l4_h3k27me3_intervals.tsv.gz"
region=(143495000,143555000)
def extract(row):
    accession=row.SRA.split("=")[-1]
    url=f"https://chip-atlas.dbcls.jp/data/mm10/eachData/bw/{accession}.bw"
    with fsspec.open(url,"rb",block_size=131072,cache_type="blockcache").open() as f, pybigtools.open(f) as bw:
        assert bw.chroms()["chr7"]==145441459
        rec=list(bw.records("chr7",*region))
        assert rec
        df=pd.DataFrame(rec,columns=["start","end","rpm"])
        df["accession"]=accession
        df["group"]=row.title.split("_")[0]
        return df

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch",action="store_true")
    if parser.parse_args().fetch:
        with ThreadPoolExecutor(4) as pool:
            pd.concat(pool.map(extract,pd.read_table(sample_file).itertuples())).to_csv(interval_file,sep="\t",index=False)
    d=pd.read_table(interval_file)
    windows={"cassette":(143518849,143518885),"cassette +/- 2 kb":(143516849,143520885),
             "gene body":(143513578,143549106),"TSS +/- 2 kb":(143547106,143551106),
             "neighbor SUZ12 peak":(143501348,143503346)}
    rows=[]
    for (group,acc),v in d.groupby(["group","accession"]):
        assert (v.start.to_numpy()[1:]>=v.end.to_numpy()[:-1]).all()
        for feature,(a,b) in windows.items():
            overlap=np.maximum(0,np.minimum(v.end,b)-np.maximum(v.start,a))
            rows.append(dict(group=group,accession=acc,feature=feature,start=a,end=b,
                             mean_rpm=np.dot(overlap,v.rpm)/(b-a),covered_bases=overlap.sum()))
    out=pd.DataFrame(rows)
    out.to_csv(root/"fn1_enah_nap1l4_h3k27me3_signal.tsv",sep="\t",index=False)
    print(out.groupby(["group","feature"]).mean_rpm.mean().unstack().round(4))
