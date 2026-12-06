"""Reproduce the two-study regulator comparison and the frozen Rbfox2 prediction."""
import gzip
import io
import tarfile
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
URL = 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE305nnn/GSE305055/suppl/GSE305055_RAW.tar'
GENES = {'ENSMUSG00000033565': 'Rbfox2', 'ENSMUSG00000018379': 'Srsf1',
         'ENSMUSG00000021134': 'Srsf5'}


def timed_counts():
    with urllib.request.urlopen(URL, timeout=90) as response:
        archive = io.BytesIO(response.read())
    samples = {}
    counts = {}
    with tarfile.open(fileobj=archive) as tf:
        for member in tf.getmembers():
            gsm, _, group, _, _ = member.name.split('_')
            with gzip.open(tf.extractfile(member)) as stream:
                table = pd.read_table(stream, comment='#', usecols=[0, 6], index_col=0)
            counts[gsm] = table.iloc[:, 0]
            samples[gsm] = group
    matrix = pd.DataFrame(counts)
    if matrix.isna().any().any() or sorted(pd.Series(samples).value_counts()) != [3, 3, 3]:
        raise ValueError('Expected complete counts for three libraries per group')
    positive = matrix[matrix.gt(0).all(axis=1)]
    factors = positive.div(np.exp(np.log(positive).mean(axis=1)), axis=0).median()
    matrix.index = matrix.index.str.split('.').str[0]
    rows = (matrix.loc[list(GENES)].rename(index=GENES).rename_axis('gene')
            .reset_index().melt(id_vars='gene', var_name='gsm', value_name='raw'))
    rows['normalized'] = rows.raw / rows.gsm.map(factors)
    return rows.assign(group=rows.gsm.map(samples), study='GSE305055')


def main():
    original = pd.read_table(ROOT / 'prc2_candidate_gene_counts.tsv')
    sr = original[(original.series == 'GSE103685') & original.gene.isin(['Srsf1', 'Srsf5'])]
    fox = pd.read_table(ROOT / 'fn1_enah_regulator_counts.tsv').query("gene == 'Rbfox2'")
    primary = pd.concat([sr, fox]).rename(columns={'genotype': 'group'}).assign(study='GSE103685')
    cols = ['study', 'group', 'gsm', 'gene', 'raw', 'normalized']
    rows = pd.concat([primary[cols], timed_counts()[cols]], ignore_index=True)
    if not (rows.groupby(['study', 'group', 'gene']).gsm.nunique().eq(3).all()
            and len(rows) == 54):
        raise ValueError('Unexpected regulator sample counts')
    control = rows[rows.group.isin(['WT', 'mock'])].groupby(['study', 'gene']).normalized.mean()
    rows = rows.join(control.rename('control_mean'), on=['study', 'gene'])
    rows['percent_control'] = 100 * rows.normalized / rows.control_mean
    rows.sort_values(['study','gene','gsm']).to_csv(ROOT / 'regulator_library_counts.tsv',
                                                   sep='\t', index=False, float_format='%.10g')
    means = rows.groupby(['study','gene','group']).percent_control.mean()
    print(means.round(1).to_string())
    relative = means['GSE305055', 'Rbfox2', 'aux'] / 100
    model = pd.read_table(ROOT / 'fn1_all_cassette_transfer_predictions.tsv')
    beta = model.loc[model.regulator == 'Rbfox2', 'slope'].unique().item()
    print('depletion/control', relative, 'predicted pp', beta * np.log2(relative))


if __name__ == '__main__':
    main()
