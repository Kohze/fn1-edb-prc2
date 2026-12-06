"""Verify joint cassette choices in original PacBio FASTQ records, before reference correction."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import gzip,hashlib
import pandas as pd
import requests

root=Path(__file__).resolve().parent
import os
cache=Path(os.environ.get("FN1_LONG_READ_CACHE", Path.home()/".cache"/"fn1-ezh2-splicing"/"muscle"))
cache.mkdir(parents=True,exist_ok=True)
def metadata(acc):
    resp=requests.get("https://www.encodeproject.org/files/"+acc+"/?format=json",timeout=60)
    resp.raise_for_status()
    return resp.json()
def verify(item):
    bam,g=item
    parent,=[v for v in metadata(bam)["derived_from"] if v.startswith("/files/ENCFF")]
    ids=[v.split("/")[2] for v in metadata(parent.split("/")[2])["derived_from"] if v.startswith("/files/ENCFF")]
    fq,=[j for j in map(metadata,ids) if j["file_format"]=="fastq"]
    path=cache/(fq["accession"]+".fastq.gz")
    if path.exists():
        with path.open("rb") as cached:
            if hashlib.file_digest(cached, "md5").hexdigest() != fq["md5sum"]:
                raise ValueError(f"{path} differs from the ENCODE FASTQ")
    else:
        part=path.with_suffix(".part")
        with requests.get(fq["cloud_metadata"]["url"],stream=True,timeout=120) as resp,part.open("wb") as dest:
            resp.raise_for_status()
            for chunk in resp.iter_content(2**20):dest.write(chunk)
        with part.open("rb") as f:assert hashlib.file_digest(f,"md5").hexdigest()==fq["md5sum"]
        part.replace(path)
    ids=set(g.read)
    hits=[]
    count=0
    with gzip.open(path,"rb") as f:
        for name in f:
            s=f.readline().strip()
            plus=f.readline()
            qual=f.readline().strip()
            assert plus.startswith(b"+") and len(qual)==len(s) and name.startswith(b"@")
            count+=1
            id_=name[1:].split()[0].decode()
            if id_ in ids:hits.append((id_,s.decode()))
    assert len(set(i for i,s in hits))==len(hits)==len(ids)
    print(bam,fq["accession"],count,len(hits),flush=True)
    return [(bam,fq["accession"],fq["md5sum"],fq["cloud_metadata"]["url"],count,i,s) for i,s in hits]

if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument("--day",type=int,choices=[4,10],default=4)
    day=parser.parse_args().day
    data=pd.read_table(root/f"fn1_enah_p{day}_phase_reads.tsv.gz")
    with ThreadPoolExecutor(4) as pool:
        rows=[r for rr in pool.map(verify,data.groupby("platform")) for r in rr]
    pd.DataFrame(rows,columns=["bam","fastq","md5","url","total_records","read","raw_sequence"]).to_csv(root/f"fn1_enah_p{day}_raw_reads.tsv.gz",sep="\t",index=False)
