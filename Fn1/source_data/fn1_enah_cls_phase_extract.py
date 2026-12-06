"""Extract pre-capture Fn1 alignments spanning both cassette loci, retaining exact CIGARs."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory
import requests
import pandas as pd
import fsspec
import bamnostic

ROOT=Path(__file__).resolve().parent
STEM="fn1_enah_cls_phase"
BASE="https://hgdownload.soe.ucsc.edu/gbdb/mm10/clsLongReadRna/pre-capture/"
def extract(job):
    tissue,platform=job
    url=BASE+f"{platform}-CapTrap_MpreCap_0+_{tissue}01Rep1.bam"
    rows=[]
    with TemporaryDirectory() as work:
        index=Path(work)/"reads.bai"
        response=requests.get(url+".bai",timeout=90)
        response.raise_for_status()
        index.write_bytes(response.content)
        with requests.get(url,headers={"Range":"bytes=0-0"},stream=True,timeout=60) as probe:
            probe.raise_for_status()
            size=int(probe.headers["Content-Range"].split("/")[-1])
        fs=fsspec.filesystem("http",client_kwargs={"auto_decompress":False})
        with fs.open(url,"rb",size=size,block_size=262144) as stream:
            header=Path(work)/"header.bgzf"
            header.write_bytes(stream.read(65536))
            stream.seek(0)
            stream.name=str(header)
            with bamnostic.AlignmentFile(stream,index_filename=str(index)) as bam:
                for read in bam.fetch("chr1",71602497,71615359):
                    if read.flag & (4|256|2048) or read.mapq<20:continue
                    rows.append((tissue,platform,url,read.read_name,read.flag,read.mapq,read.pos,read.cigarstring,read.seq))
                bam._index._io.close()
    print(tissue,platform,len(rows),flush=True)
    return rows

if __name__=="__main__":
    jobs=[(t,p) for t in ("EmbSC","EmbLiver","EmbHeart") for p in ("ont-Crg","pacBioSII-Cshl")]
    with ThreadPoolExecutor(6) as pool:
        rows=[r for rr in pool.map(extract,jobs) for r in rr]
    pd.DataFrame(rows,columns=["tissue","platform","source","read","flag","mapq","start","cigar","sequence"]).to_csv(ROOT/(STEM+"_reads.tsv.gz"),sep="\t",index=False)
