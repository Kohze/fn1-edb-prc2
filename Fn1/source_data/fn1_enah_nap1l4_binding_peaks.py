"""Locate published GSE127804 PRC2 peaks relative to the focal Nap1l4 cassette (mm10)."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import pandas as pd
import requests

root=Path(__file__).resolve().parent
genes_path=root/"gene_coordinates.tsv.gz"
if not genes_path.exists():
    genes_path=root.parent/"all_switches_dec01"/genes_path.name
genes=pd.read_table(genes_path)
gene,=genes[genes.gene.eq("Nap1l4")].itertuples()
assert gene.strand=="-"
event,=pd.read_table(root/"fn1_all_cassette_distance_holdouts.tsv").query("gene=='Nap1l4'").event.unique()
exon,=pd.read_table(root/"fn1_all_cassette_screen.tsv").query("event==@event").itertuples()
windows={"cassette":(exon.start,exon.end),"cassette +/- 2 kb":(exon.start-2000,exon.end+2000),
         "gene body":(gene.gene_start0,gene.gene_end0),"TSS +/- 2 kb":(gene.gene_end0-2000,gene.gene_end0+2000)}
def load(factor):
    name=f"GSE127804_{factor}_peaks.bed.gz"
    url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE127nnn/GSE127804/suppl/"+name
    path=root/("fn1_enah_"+name)
    if not path.exists():
        r=requests.get(url,timeout=60)
        r.raise_for_status()
        path.write_bytes(r.content)
    all_peaks=pd.read_table(path,usecols=[0,1,2],header=None,names=["chrom","start","end"])
    peaks=all_peaks[all_peaks.chrom.eq(gene.chrom)].copy()
    assert len(peaks)>0 and (peaks.end>peaks.start).all()
    rows=[]
    for feature,(a,b) in windows.items():
        overlap=peaks[(peaks.start<b)&(peaks.end>a)]
        gap=(peaks.start-b).clip(lower=0)+(a-peaks.end).clip(lower=0)
        for peak in peaks[gap.eq(gap.min())].itertuples():
            names=genes[genes.chrom.eq(gene.chrom)&(genes.gene_start0<peak.end)&(genes.gene_end0>peak.start)].gene
            rows.append(dict(factor=factor,feature=feature,chrom=gene.chrom,start=a,end=b,
                             peak_start=peak.start,peak_end=peak.end,gap_bp=gap.min(),overlap_count=len(overlap),
                             peak_genes=",".join(names),total_peaks=len(all_peaks),url=url,sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    return rows
with ThreadPoolExecutor(3) as pool:
    out=pd.DataFrame([row for rows in pool.map(load,["SUZ12","JARID2","PCL2"]) for row in rows])
out.to_csv(root/"fn1_enah_nap1l4_binding_peaks.tsv",sep="\t",index=False)
print(out[["factor","feature","overlap_count","gap_bp","peak_genes"]].to_string(index=False))

