"""Independent kidney developmental series for EDA and the three IIICS junctions."""
from io import StringIO
from pathlib import Path
import pandas as pd
import requests
root=Path(__file__).resolve().parent
src="https://recount-opendata.s3.amazonaws.com/recount3/release/mouse/data_sources/sra/metadata/93/ERP108893/sra.sra.ERP108893.MD.gz"
# Define the cohort from study metadata without using splice or expression measurements.
meta=pd.read_table(src,compression="gzip",usecols=["rail_id","external_id","sample_title"])
libs=meta[meta.sample_title.str.contains("kidney",case=False,na=False)].copy()
parsed=libs.sample_title.str.extract(r"E-MTAB-6798:(?P<unit>.+?\.Mouse\.Kidney\.(?P<time>[0-9.]+(?:dpb|wpb)?)\.(?P<sex>Male|Female))$")
assert parsed.notna().all().all() and parsed.unit.is_unique
libs["unit"]=parsed.unit
libs["sex"]=parsed.sex.str.lower()
embryo=~parsed.time.str.endswith(("wpb","dpb"))
days=parsed.time.str.replace(r"[dw]pb$","",regex=True).astype(float)
libs["day"]=days.where(~parsed.time.str.endswith("wpb"),7*days)
libs["phase"]=embryo.map({True:"embryo",False:"postnatal"})
libs["age"]=["E"+str(t) if e else "P"+str(int(t)) for t,e in zip(libs.day,embryo)]
libs=libs.drop(columns="sample_title").sort_values("external_id")
edges={(71597388+k*3,71598373):f"V{k}" for k in (0,95,120)}
edges.update({(71602498,71603659):"EDA_left",(71603930,71604969):"EDA_right",(71602498,71604969):"EDA_skip"})
q=dict(regions=",".join(f"chr1:{a}-{b}" for a,b in edges),exact=1,fields="chromosome,start,end,strand,samples",sids=",".join(map(str,libs.rail_id)))
r=requests.get("https://snaptron.cs.jhu.edu/srav1m/snaptron",params=q,timeout=90)
r.raise_for_status()
hits=pd.read_csv(StringIO(r.text),sep="\t").query("strand=='-'")
assert set(zip(hits.start,hits.end))==set(edges)
for row in hits.itertuples():
    counts=dict(tuple(map(int,s.split(":"))) for s in row.samples.strip(",").split(","))
    libs[edges[row.start,row.end]]=libs.rail_id.map(counts).fillna(0).astype(int)
libs["V120_pct"]=100*libs.V120/libs[["V120","V95","V0"]].sum(axis=1)
for side in ("left","right"):
    inc=libs["EDA_"+side]
    libs["EDA_"+side+"_pct"]=100*inc/(inc+libs.EDA_skip)
libs.to_csv(root/"fn1_kidney_eda_iiics_external.tsv",sep="\t",index=False)
print(libs.groupby(["phase","day","age"])[["V120_pct","EDA_left_pct","EDA_right_pct"]].mean().round(1).to_string())
