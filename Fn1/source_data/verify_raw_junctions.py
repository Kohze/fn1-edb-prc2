"""Count exact canonical junction sequences in original, single-end RNA FASTQs.

Usage: python verify_raw_junctions.py FASTQ_DIRECTORY OUTPUT.tsv
Requires pyahocorasick. The input folder contains the nine SRP117246 FASTQ.gz files.
"""
import argparse
import csv
import gzip
import hashlib
from collections import Counter
from pathlib import Path
from statistics import mean

import ahocorasick

HERE = Path(__file__).resolve().parent


def read_table(path):
    with path.open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def make_patterns(probes):
    automaton = ahocorasick.Automaton()
    complement = str.maketrans("ACGT", "TGCA")
    for row in probes:
        probe = row["genomic_orientation_32mer"]
        for seq in (probe, probe.translate(complement)[::-1]):
            if seq in automaton:
                raise ValueError(f"Duplicated diagnostic sequence {seq}")
            automaton.add_word(seq, (row["exon"], row["junction"]))
    automaton.make_automaton()
    return automaton


def scan(path, patterns):
    counts = Counter()
    read_count = 0
    tail = b""
    with gzip.open(path, "rb") as stream:
        while block := stream.read(4 * 1024**2):
            lines = (tail + block).split(b"\n")
            complete = ((len(lines) - 1) // 4) * 4
            tail = b"\n".join(lines[complete:])
            if not complete:
                continue
            if not lines[0].startswith(b"@") or not lines[2].startswith(b"+"):
                raise ValueError(f"FASTQ framing error near record {read_count + 1}")
            read_count += complete // 4
            sequences = b"\n".join(lines[1:complete:4]).decode("ascii")
            seen = set()
            for end, junction in patterns.iter(sequences):
                # Newlines prevent a match from spanning records. Count a junction once per read.
                record_start = sequences.rfind("\n", 0, end + 1)
                seen.add((record_start, junction))
            counts.update(junction for _, junction in seen)
    if tail:
        raise ValueError("Incomplete final FASTQ record")
    return read_count, counts


def summarize(rows):
    counts = {(r["run"], r["exon"], r["junction"]): int(r["exact_reads"]) for r in rows}
    runs = {r["run"]: r["group"] for r in rows}
    summaries = []
    for exon in sorted({r["exon"] for r in rows}):
        for boundary in ("left", "right"):
            fractions = {}
            for run in runs:
                inc = counts[run, exon, boundary + " inclusion"]
                fractions[run] = 100 * inc / (inc + counts[run, exon, "skip"])
            wt, ko, add = (mean(fractions[r] for r in runs if runs[r] == condition)
                           for condition in ("WT", "EzhDKO", "addback"))
            summaries.append(dict(exon=exon, boundary=boundary, wild_type=wt,
                                  knockout=ko, addback=add, knockout_minus_wt=ko-wt,
                                  addback_minus_ko=add-ko, addback_minus_wt=add-wt))
    return summaries


def write_rows(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fastq_directory", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--effects", type=Path, help="also save condition means and percentage-point differences")
    args = parser.parse_args()
    probes = read_table(HERE / "fn1_raw_junction_probes.tsv")
    patterns = make_patterns(probes)
    manifest = read_table(HERE / "fn1_raw_fastq_manifest.tsv")
    rows = []
    for specimen in manifest:
        run = specimen["run"]
        path = args.fastq_directory / (run + ".fastq.gz")
        with path.open("rb") as stream:
            md5 = hashlib.file_digest(stream, "md5").hexdigest()
        if path.stat().st_size != int(specimen["fastq_bytes"]) or md5 != specimen["fastq_md5"]:
            raise ValueError(f"{run}: FASTQ differs from the ENA deposit")
        reads, counts = scan(path, patterns)
        if reads != int(specimen["total_reads"]):
            raise ValueError(f"{run}: record count differs from the ENA and SRA manifests")
        for probe in probes:
            exon, junction = probe["exon"], probe["junction"]
            rows.append(dict(run=run, group=specimen["group"], total_reads=reads,
                             fastq_md5=md5, exon=exon, junction=junction,
                             exact_reads=counts[exon, junction]))
    write_rows(args.output, rows)
    if args.effects:
        write_rows(args.effects, summarize(rows))


if __name__ == "__main__":
    main()
