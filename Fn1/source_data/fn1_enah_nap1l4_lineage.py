"""Count exact Nap1l4 junction-spanning fragments in GSE154572 day-zero bulk RNA."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import subprocess
import shutil
import io
from pathlib import Path
import re
import time
import pandas as pd
import requests

root=Path(__file__).resolve().parent
stem="fn1_enah_nap1l4_lineage"
def fetch_inputs():
    params=dict(accession="PRJNA646712",result="read_run",format="tsv",fields="run_accession,experiment_accession,sample_title,fastq_ftp,fastq_bytes,fastq_md5,read_count")
    response=requests.get("https://www.ebi.ac.uk/ena/portal/api/filereport",params=params,timeout=60)
    response.raise_for_status()
    runs=pd.read_table(io.StringIO(response.text))
    accepted=["eedko_eb_d0","j1_eedwt_eb_d0","jarid2ko_eb_d0","jm8_jarid2wt_eb_d0","mtf2ko_eb_d0","pclwt_mtf2wt_eb_d0"]
    runs=runs[runs.sample_title.isin(accepted)].sort_values("run_accession")
    assert runs.sample_title.nunique()==6 and runs.experiment_accession.nunique()==6
    runs.to_csv(root/(stem+"_runs.tsv"),sep="\t",index=False)
    event,=pd.read_table(root/"fn1_all_cassette_distance_holdouts.tsv").query("gene=='Nap1l4'").event.unique()
    e,=pd.read_table(root/"fn1_all_cassette_screen.tsv").query("event==@event").itertuples()
    assert e.strand=="-" and e.end-e.start==36
    rows=[]
    for name,l,r in [("left",e.left_anchor,e.start),("right",e.end,e.right_anchor),("skip",e.left_anchor,e.right_anchor)]:
        sequence=""
        for start,end in [(l-16,l),(r,r+16)]:
            v=requests.get("https://api.genome.ucsc.edu/getData/sequence",params=dict(genome="mm10",chrom=e.chrom,start=start,end=end),timeout=30)
            v.raise_for_status()
            sequence+=v.json()["dna"].upper()
        rows.append(dict(junction=name,chrom=e.chrom,left_end=l,right_start=r,sequence=sequence))
    pd.DataFrame(rows).to_csv(root/(stem+"_probes.tsv"),sep="\t",index=False)


def score_run(row):
    run=row.run_accession
    path=cache/(run+".sra")
    if not path.exists():
        url=f"https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}"
        with requests.get(url,stream=True,timeout=120) as response,path.with_suffix(".partial").open("wb") as w:
            response.raise_for_status()
            for chunk in response.iter_content(2**20):
                w.write(chunk)
        path.with_suffix(".partial").replace(path)
    totals={k:[0,0,0] for k in probe_targets}
    n=0
    with subprocess.Popen([vdb,str(path),"-T","SEQUENCE","-f","tab","-C","READ,READ_LEN"],stdout=subprocess.PIPE) as proc:
        while chunk:=proc.stdout.read(2**20):
            if not chunk.endswith(b"\n"):chunk+=proc.stdout.readline()
            n+=chunk.count(b"\n")
            if not any(probe in chunk for probe in shortest):continue
            for line in chunk.splitlines():
                if not any(probe in line for probe in shortest):continue
                seq,lens=line.split(b"\t")
                sizes=[int(x) for x in lens.split(b",")]
                assert len(sizes)==2 and sum(sizes)==len(seq)
                mates=[seq[:sizes[0]],seq[sizes[0]:]]
                matched=[{target for probe,target in probes.items() if probe in read} for read in mates]
                for key in matched[0]|matched[1]:
                    totals[key][0]+=1
                    for i in (0,1):totals[key][i+1]+=key in matched[i]
        if proc.wait():raise RuntimeError("vdb-dump failed: "+run)
    assert n==row.read_count,(run,n,row.read_count)
    print(run,n,totals,flush=True)
    return [dict(sample=row.sample_title,experiment=row.experiment_accession,run=run,junction=key,anchor=anchor,
                 fragments=v[0],mate1=v[1],mate2=v[2],spots=n) for (key,anchor),v in totals.items()]

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch-manifest",action="store_true")
    parser.add_argument("--cache",type=Path,required=True)
    parser.add_argument("--vdb-dump",default=shutil.which("vdb-dump"))
    args=parser.parse_args()
    if args.fetch_manifest:fetch_inputs()
    cache=args.cache.resolve();cache.mkdir(parents=True,exist_ok=True)
    vdb=args.vdb_dump
    if not vdb:parser.error("Supply --vdb-dump with an NCBI SRA Toolkit executable")
    probes={}
    for row in pd.read_table(root/(stem+"_probes.tsv")).itertuples():
        for anchor in [10,12,16]:
            s=row.sequence[16-anchor:16+anchor].encode()
            probes[s]=(row.junction,anchor)
            probes[s.translate(bytes.maketrans(b"ACGT",b"TGCA"))[::-1]]=(row.junction,anchor)
    assert len(probes)==18
    shortest=[p for p in probes if len(p)==20]
    probe_targets=sorted(set(probes.values()))
    runs=pd.read_table(root/(stem+"_runs.tsv"))
    with ThreadPoolExecutor(4) as pool:
        rows=[r for group in pool.map(score_run,runs.itertuples()) for r in group]
    pd.DataFrame(rows).to_csv(root/(stem+"_junctions.tsv"),sep="\t",index=False)
