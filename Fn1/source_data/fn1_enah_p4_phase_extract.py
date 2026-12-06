"""Read verified ENCODE BAMs and retain primary alignments overlapping the Fn1 cassette pair."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import gzip,struct,hashlib
import requests
import pandas as pd

root=Path(__file__).resolve().parent
import os
cache=Path(os.environ.get("FN1_LONG_READ_CACHE", Path.home()/".cache"/"fn1-ezh2-splicing"/"muscle"))
cache.mkdir(parents=True,exist_ok=True)
def source(name):
    p=root/name
    return p if p.exists() else root.parent/name
def extract(r):
    meta=requests.get(f"https://www.encodeproject.org/files/{r.bam}/?format=json",timeout=45)
    meta.raise_for_status()
    m=meta.json()
    assert m["assembly"]=="mm10" and m["cloud_metadata"]["url"]==r.bam_url
    path=cache/(r.bam+".bam")
    if path.exists():
        with path.open("rb") as cached:
            if hashlib.file_digest(cached, "md5").hexdigest() != m["md5sum"]:
                raise ValueError(f"{path} differs from the ENCODE BAM")
    else:
        part=path.with_suffix(".part")
        with requests.get(r.bam_url,stream=True,timeout=90) as resp,part.open("wb") as out:
            resp.raise_for_status()
            for chunk in resp.iter_content(1024*1024):out.write(chunk)
        with part.open("rb") as f:assert hashlib.file_digest(f,"md5").hexdigest()==m["md5sum"]
        part.replace(path)
    assert path.stat().st_size==r.bam_size
    rows=[]
    with gzip.open(path,"rb") as f:
        def integer():return struct.unpack("<i",f.read(4))[0]
        assert f.read(4)==b"BAM\x01"
        f.read(integer())
        chroms=[]
        for _ in range(integer()):
            chroms.append(f.read(integer()).rstrip(b"\0").decode())
            integer()
        ref=chroms.index("chr1")
        while length:=f.read(4):
            block=f.read(struct.unpack("<i",length)[0])
            rid,pos,info,flags,lseq=struct.unpack_from("<iiIIi",block)
            if rid!=ref or pos>=71615359 or pos<71550000:continue
            namelen=info&255
            mapq=(info>>8)&255
            n=flags&65535
            flag=flags>>16
            if (flag & (4|256|2048)) or mapq<20:continue
            offset=32+namelen
            cigar=struct.unpack_from("<"+"I"*n,block,offset)
            end=pos+sum(c>>4 for c in cigar if c&15 in (0,2,3,7,8))
            if end<=71602497:continue
            name=block[32:offset-1].decode()
            cigstr="".join(str(c>>4)+"MIDNSHP=X"[c&15] for c in cigar)
            packed=block[offset+4*n:offset+4*n+(lseq+1)//2]
            dna="=ACMGRSVTWYHKDBN"
            seq="".join(dna[v>>4]+dna[v&15] for v in packed)[:lseq]
            rows.append((r.biosample,r.bam,r.bam_url,name,flag,mapq,pos,cigstr,seq))
    print(r.bam,len(rows),flush=True)
    return rows

if __name__=="__main__":
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument("--day",type=int,choices=[4,10],default=4)
    day=parser.parse_args().day
    stage=f"postnatal {day} days"
    libs=pd.read_table(source("fn1_long_read_joint_libraries.tsv"))
    m=libs.query("tissue=='gastrocnemius' and stage==@stage").merge(pd.read_table(source("fn1_long_read_sources.tsv")),validate="one_to_one")
    assert len(m)==4
    with ThreadPoolExecutor(4) as pool:
        rows=[r for rr in pool.map(extract,m.itertuples()) for r in rr]
    pd.DataFrame(rows,columns=["tissue","platform","source","read","flag","mapq","start","cigar","sequence"]).to_csv(root/f"fn1_enah_p{day}_phase_reads.tsv.gz",sep="\t",index=False)
