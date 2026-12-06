"""Count Fn1 EDA and IIICS junctions in the eight ENCODE developmental kidney RNA libraries."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import pandas as pd
import requests

root=Path(__file__).resolve().parent
from fn1_bam_ranges import RemoteBam
import shutil
import os
meta=pd.read_table(root/'fn1_kidney_encode_inputs.tsv')
assert len(meta)==8
edges={(71597387+3*k,71598373):f"V{k}" for k in (0,95,120)}
edges.update({(71602497,71603659):"EDA_left",(71603929,71604969):"EDA_right",(71602497,71604969):"EDA_skip"})
def count(r):
    study=requests.get(f"https://www.encodeproject.org/experiments/{r.experiment}/?format=json",timeout=60)
    study.raise_for_status()
    files=study.json()["files"]
    quant=next(f for f in files if f["accession"]==r.file_accession)
    tx,=[f for f in files if f["@id"] in quant["derived_from"] and f["output_type"]=="transcriptome alignments"]
    bam,=[f for f in files if f["output_type"]=="alignments" and f.get("assembly")=="mm10" and f.get("genome_annotation")=="M21" and set(f["derived_from"])==set(tx["derived_from"])]
    url=bam["cloud_metadata"]["url"]
    cache=Path(os.environ.get("FN1_KIDNEY_CACHE",Path.home()/".cache"/"fn1-ezh2-splicing"/"kidney-bam"))
    local=cache/(bam["accession"]+".bam")
    local.parent.mkdir(parents=True,exist_ok=True)
    if not local.exists():
        remote=RemoteBam(url,bam["file_size"])
        try:blob=remote.slice("chr1",71591000,71611000)
        finally:remote.session.close()
        local.write_bytes(blob)
    if shutil.which("samtools"):
        command = ["samtools", "view", str(local)]
    elif os.name=="nt":
        wsl="/mnt/"+local.drive[0].lower()+local.as_posix()[2:]
        command = ["wsl","-d","Ubuntu","--","samtools","view",wsl]
    else:
        raise RuntimeError("Install samtools to read the ENCODE BAM slices")
    sam=subprocess.check_output(command,encoding="utf8")
    calls={k:set() for k in edges.values()}
    pos_seen=[]
    for line in sam.splitlines():
        q,flag,ch,s,mq,cigar,*_=line.split("\t")
        if ch!="chr1" or int(flag)&0xf04 or int(mq)<30:continue
        pos=int(s)-1
        pos_seen.append(pos)
        parts=re.findall(r"(\d+)([MIDNSHP=X])",cigar)
        for i,(length,op) in enumerate(parts):
            n=int(length)
            label=edges.get((pos,pos+n)) if op=="N" else None
            if label and 0<i<len(parts)-1 and all(code in "M=X" and int(size)>=8 for size,code in (parts[i-1],parts[i+1])):calls[label].add(q)
            if op in "MDN=X":pos+=n
    assert min(pos_seen)<71597000 and max(pos_seen)>71605200
    assert all(not(calls[a]&calls[b]) for a,b in [("V0","V95"),("V0","V120"),("V95","V120"),("EDA_skip","EDA_left"),("EDA_skip","EDA_right")])
    v=set.union(*(calls[k] for k in ("V0","V95","V120")))
    both=v & set.union(*(calls[k] for k in ("EDA_left","EDA_right","EDA_skip")))
    return dict(biosample=r.biosample,stage=r.stage,experiment=r.experiment,bam=bam["accession"],url=url,**{k:len(v) for k,v in calls.items()},phased_fragments=len(both))
with ThreadPoolExecutor(4) as pool:
    out=pd.DataFrame(pool.map(count,meta.itertuples()))
out.to_csv(root/"fn1_kidney_eda_iiics.tsv",sep="\t",index=False)
print(out.drop(columns="url").to_string(index=False))
