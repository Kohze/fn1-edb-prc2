"""Check the exact junction sequences against the GENCODE M21 transcriptome."""
from pathlib import Path
import gzip
import os
import pandas as pd
import requests

root=Path(__file__).resolve().parent
url="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M21/gencode.vM21.transcripts.fa.gz"
cache=Path(os.environ.get("FN1_REFERENCE_CACHE", Path.home()/".cache"/"fn1-ezh2-splicing"/"gencode"))
cache.mkdir(parents=True,exist_ok=True)
path=cache/url.split("/")[-1]
if not path.exists():
    with requests.get(url,stream=True,timeout=120) as resp,path.with_suffix(".part").open("wb") as w:
        resp.raise_for_status()
        for block in resp.iter_content(2**20):w.write(block)
    path.with_suffix(".part").replace(path)
probes=[]
for row in pd.read_table(root/"fn1_enah_nap1l4_lineage_probes.tsv").itertuples():
    for anchor in [10,12,16]:
        s=row.sequence[16-anchor:16+anchor].encode()
        probes.append((row.junction,anchor,s,s.translate(bytes.maketrans(b"ACGT",b"TGCA"))[::-1]))
matches=[]
def scan(header,parts):
    sequence=b"".join(parts)
    for junction,anchor,s,reverse in probes:
        if s in sequence or reverse in sequence:
            fields=header.decode().split("|")
            matches.append(dict(junction=junction,anchor=anchor,transcript=fields[0],gene_id=fields[1],gene=fields[5]))
with gzip.open(path,"rb") as f:
    parts=[];header=None
    for line in f:
        if line.startswith(b">"):
            if header:scan(header,parts)
            header=line[1:].strip();parts=[]
        else:parts.append(line.strip().upper())
    if header:scan(header,parts)
pd.DataFrame(matches).to_csv(root/"fn1_enah_nap1l4_lineage_probe_matches.tsv",sep="\t",index=False)
print(pd.DataFrame(matches).groupby(["junction","anchor"]).gene.unique())
