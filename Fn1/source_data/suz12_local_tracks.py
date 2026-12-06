"""Summarize the deposited GSE305054 mm10 SUZ12 and H3K27me3 BigWigs."""
import gzip
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen

import fsspec
import numpy as np
import pandas as pd
import pybigtools

ROOT = Path(__file__).resolve().parent
SOFT = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305054/soft/GSE305054_family.soft.gz'


def track_rows(url):
    name = url.rsplit('/',1)[1]
    gsm, condition, assay = name.removesuffix('.bw').split('_')
    target, rep = assay.split('-')
    genes = pd.read_table(ROOT.parent / 'spike_calibrated_chromatin.tsv')
    loci = genes[genes.region.isin(['cassette_exact','cassette'])].drop_duplicates(
        ['gene','region'])[['gene','region','chrom','start','end']]
    regions = list(loci.itertuples(index=False, name=None))
    # GENCODE M21 Hoxa9 gene TSS, mm10, centered 501-base control window.
    regions.append(('Hoxa9','promoter','chr6',52230838,52231339))
    rows = []
    with fsspec.open(url,'rb',block_size=32768,cache_type='blockcache').open() as remote:
        with pybigtools.open(remote) as bw:
            for gene, region, chrom, start, end in regions:
                values = bw.values(chrom,start,end,exact=True,fillna=np.nan)
                rows.append([gsm, condition, {'GFP':'SUZ12','K27':'H3K27me3'}[target], rep,
                             gene, region, chrom, start, end, np.isfinite(values).mean(),
                             np.nan_to_num(values).mean(), url])
    return rows


def main():
    with urlopen(SOFT, timeout=90) as stream:
        lines = gzip.decompress(stream.read()).decode().splitlines()
    urls = [line.split(' = ')[1].replace('ftp:', 'https:') for line in lines
            if line.startswith('!Sample_supplementary_file_1 = ') and
            any(tag in line for tag in ['_GFP-', '_K27-'])]
    if len(set(urls)) != 12:
        raise ValueError('Expected 12 unique SUZ12 and H3K27me3 tracks')
    with ThreadPoolExecutor(4) as pool:
        rows = [row for batch in pool.map(track_rows, urls) for row in batch]
    table = pd.DataFrame(rows, columns=['gsm','condition','target','replicate','gene','region','chrom',
                                       'start_0based','end_exclusive','covered_fraction','mean_signal','url'])
    table.to_csv(ROOT / 'suz12_local_tracks.tsv',sep='\t',index=False,float_format='%.10g')


if __name__ == '__main__':
    main()
