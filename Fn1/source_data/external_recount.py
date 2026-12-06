"""Recount one run from the public SRA with vdb-dump available on PATH."""
import csv
import subprocess
import sys
from pathlib import Path
from collections import Counter

root = Path(__file__).resolve().parent
def read_rows(name):
    with (root/name).open(encoding='utf-8',newline='') as source:
        return list(csv.DictReader(source,delimiter='\t'))
def recount(run):
    meta = next(r for r in read_rows('external_junctions.tsv') if r['run']==run)
    regions = next(r['spot_ranges_1based_inclusive'] for r in read_rows('external_ranges.tsv') if r['run']==run)
    probes = {}
    for r in read_rows('fn1_raw_junction_probes.tsv'):
        sequence = r['genomic_orientation_32mer']
        exon = {'Fn1 EDB':'EDB','Fn1 EDA':'EDA','Enah 11a':'Enah'}[r['exon']]
        key = exon+'_'+r['junction'].split()[0]
        probes[key]=(sequence.encode(),sequence.translate(str.maketrans('ACGT','TGCA'))[::-1].encode())
    counts=Counter()
    n=0
    cmd=['vdb-dump',run,'-T','SEQUENCE','-f','tab','-R',regions,'-C','READ,READ_LEN']
    with subprocess.Popen(cmd,stdout=subprocess.PIPE) as p:
        for record in p.stdout:
            sequence,lengths=record.rstrip().split(b'\t')
            ends=[int(k) for k in lengths.split(b',')]
            assert sum(ends)==len(sequence) and len(ends) in (1,2)
            mates=(sequence[:ends[0]],sequence[ends[0]:])
            for key,orientations in probes.items():
                if any(probe in mate for mate in mates for probe in orientations):
                    counts[key]+=1
            n+=1
        if p.wait()!=0:
            raise RuntimeError(run+' could not be decoded')
    assert n==int(meta['n'])
    assert all(counts[key]==int(meta[key]) for key in probes)
    print(run,n,dict(counts))
if __name__=='__main__':
    recount(sys.argv[1])
