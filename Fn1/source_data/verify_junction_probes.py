"""Verify the nine diagnostic probes against the gzipped GENCODE M21 reference FASTAs."""
import argparse
import gzip
from collections import defaultdict
from pathlib import Path

from verify_raw_junctions import HERE, make_patterns, read_table


def matches(path, patterns, transcripts):
    hits = defaultdict(set)
    records = 0
    with gzip.open(path, "rt", encoding="ascii") as stream:
        for line in stream:
            if line.startswith(">"):
                records += 1
                header = line[1:].split()[0]
                label = header.split("|")[5] if transcripts else header
                carry = ""
                continue
            sequence = carry + line.strip().upper()
            for end, junction in patterns.iter(sequence):
                if end >= len(carry):
                    hits[junction].add(label)
            carry = sequence[-31:]
    return records, hits


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("transcripts", type=Path, help="gencode.vM21.transcripts.fa.gz")
    parser.add_argument("genome", type=Path, help="GRCm38.primary_assembly.genome.fa.gz")
    args = parser.parse_args()
    probes = read_table(HERE / "fn1_raw_junction_probes.tsv")
    patterns = make_patterns(probes)
    transcripts, genes = matches(args.transcripts, patterns, True)
    chromosomes, genomic = matches(args.genome, patterns, False)
    if (transcripts, chromosomes) != (141767, 66):
        raise ValueError(f"Unexpected reference sizes: {transcripts} transcripts and {chromosomes} genomic sequences")
    for probe in probes:
        key = (probe["exon"], probe["junction"])
        expected = probe["exon"].split()[0]
        if genes[key] != {expected} or genomic[key]:
            raise ValueError(f"Unexpected matches for {key}: {genes[key]}, {genomic[key]}")
    print(f"All {len(probes)} probes matched their expected gene alone among {transcripts} transcripts. "
          f"No uninterrupted exact match occurred among {chromosomes} genomic sequences.")
