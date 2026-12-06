"""Verify kidney sample membership and all six junctions from the deposited recount3 matrix."""
from pathlib import Path
import gzip
import os
import pandas as pd
import requests
root=Path(__file__).resolve().parent
cache=Path(os.environ.get("FN1_KIDNEY_MATRIX_CACHE", Path.home()/".cache"/"fn1-ezh2-splicing"/"kidney-matrix"))
cache.mkdir(parents=True,exist_ok=True)
base="https://recount-opendata.s3.amazonaws.com/recount3/release/mouse/data_sources/sra"
def fetch(name,url):
    path=cache/name
    if not path.exists():
        with requests.get(url,stream=True,timeout=120) as res:
            res.raise_for_status()
            tmp=path.with_suffix(".part")
            with tmp.open("wb") as file:
                for part in res.iter_content(2**20):file.write(part)
            assert tmp.stat().st_size==int(res.headers["Content-Length"])
            tmp.replace(path)
    return path
study="ERP108893"
md=pd.read_table(fetch("MD.gz",base+"/metadata/93/ERP108893/sra.sra.ERP108893.MD.gz"))
idx={k:fetch(k+".gz",base+f"/junctions/93/{study}/sra.junctions.{study}.ALL.{k}.gz") for k in ["ID","RR","MM"]}
saved=pd.read_table(root/"fn1_kidney_eda_iiics_external.tsv").set_index("rail_id")
kid=md[md.sample_title.str.contains("Kidney",case=False,na=False)].set_index("rail_id")
assert set(kid.index)==set(saved.index) and (kid.external_id==saved.external_id.reindex(kid.index)).all()
cols=pd.read_table(idx["ID"]).rail_id
edges={(71597388+k*3,71598373):f"V{k}" for k in (0,95,120)}
edges.update({(71602498,71603659):"EDA_left",(71603930,71604969):"EDA_right",(71602498,71604969):"EDA_skip"})
selected={}
nrow=0
for chunk in pd.read_csv(idx["RR"],sep="\t",chunksize=250000,usecols=["chromosome","strand","start","end"]):
    nrow+=len(chunk)
    for i,r in chunk.query("chromosome=='chr1' and strand=='-' and 71597380<=start<=71604000").iterrows():
        if (r.start,r.end) in edges:selected[i+1]=edges[r.start,r.end]
assert len(selected)==6
actual=pd.DataFrame(0,index=saved.index,columns=list(edges.values()))
with gzip.open(idx["MM"],"rb") as f:
    line=f.readline()
    while line.startswith(b"%"):line=f.readline()
    nr,nc,nnz=map(int,line.split())
    assert (nr,nc)==(nrow,len(cols))
    parsed=0
    for z in pd.read_csv(f,sep=r"\s+",header=None,names=["row","col","n"],chunksize=500000):
        parsed+=len(z)
        for r in z[z.row.isin(selected)].itertuples():
            sid=cols.iloc[r.col-1]
            if sid in actual.index:actual.at[sid,selected[r.row]]+=r.n
    assert parsed==nnz
pd.testing.assert_frame_equal(actual,saved[actual.columns],check_dtype=False)
print(f"Verified {actual.size} counts across all {len(kid)} kidney libraries from {nnz:,} matrix entries.")
