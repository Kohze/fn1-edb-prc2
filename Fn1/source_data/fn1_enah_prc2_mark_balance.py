"""Measure within-library Fn1 EDB/EDA H3K27me1 coverage in PRC2 perturbations."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip
import re

import fsspec
import numpy as np
import pandas as pd
import pybigtools
import requests

root = Path(__file__).resolve().parent
exons = pd.read_table(root/"fn1_all_cassette_screen.tsv").query("gene=='Fn1'").sort_values("start")
assert len(exons) == 2
samples = []
for series in ("GSE103685", "GSE85717"):
    url = f"https://ftp.ncbi.nlm.nih.gov/geo/series/{series[:-3]}nnn/{series}/soft/{series}_family.soft.gz"
    response = requests.get(url, timeout=60)
    response.raise_for_status()
    for sample in gzip.decompress(response.content).decode().split("^SAMPLE = ")[1:]:
        title = re.search(r"!Sample_title = ([^\r\n]+)", sample)[1]
        if "H3K27me1" in title:
            samples.append((series, sample.splitlines()[0], re.search(r"SRX\d+", sample)[0], title))


def extract(sample):
    series, gsm, srx, title = sample
    track = f"https://chip-atlas.dbcls.jp/data/mm10/eachData/bw/{srx}.bw"
    rows = []
    with fsspec.open(track, "rb", block_size=131072, cache_type="blockcache").open() as stream, pybigtools.open(stream) as bw:
        for label, exon in zip(["EDA", "EDB"], exons.itertuples()):
            center = (exon.start+exon.end)//2
            blocks = list(bw.records(exon.chrom, center-2000, center+2001))
            for width in (0, 101, 501, 1001, 4001):
                start, end = (exon.start, exon.end) if not width else (center-width//2, center+width//2+1)
                area = sum(max(0, min(b,end)-max(a,start))*value for a,b,value in blocks)
                rows.append([series,gsm,srx,title,track,label,width,exon.chrom,start,end,area/(end-start)])
    return rows


with ThreadPoolExecutor(5) as pool:
    rows = [r for result in pool.map(extract, samples) for r in result]
data = pd.DataFrame(rows,columns="series gsm srx title track exon centered_width chrom start end rpm".split())
data.to_csv(root/"fn1_enah_prc2_mark_windows.tsv",sep="\t",index=False)
paired = data.pivot(index=["series","gsm","title","centered_width"], columns="exon", values="rpm").reset_index()
paired["EDB_over_EDA"] = paired.EDB / paired.EDA.replace(0,np.nan)
paired.to_csv(root/"fn1_enah_prc2_mark_balance.tsv",sep="\t",index=False)
print(paired.query("centered_width==0")[["title","EDA","EDB","EDB_over_EDA"]].to_string(index=False))
