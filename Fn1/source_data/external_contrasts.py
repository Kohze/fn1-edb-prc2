import numpy as np
import pandas as pd
from scipy.stats import t
from pathlib import Path

root = Path(__file__).resolve().parent
x = pd.read_csv(root / 'external_junctions.tsv', sep='\t')
original = pd.read_csv(root / 'fn1_raw_junction_counts.tsv', sep='\t')
p = original.pivot(index=['run','group'], columns=['exon','junction'], values='exact_reads')
def psi(left, right, skip):
    return 50 * (left / (left + skip) + right / (right + skip))
for exon in ['EDB', 'EDA', 'Enah']:
    x[exon] = psi(x[exon+'_left'], x[exon+'_right'], x[exon+'_skip'])
print(x.groupby('arm')[['EDB','EDA','Enah']].mean().round(2))
def contrast(a, b):
    a, b = np.asarray(a), np.asarray(b)
    v, w = a.var(ddof=1)/len(a), b.var(ddof=1)/len(b)
    df = (v+w)**2/(v*v/(len(a)-1)+w*w/(len(b)-1))
    delta = a.mean() - b.mean()
    half = t.ppf(.975,df)*np.sqrt(v+w)
    return np.round([delta, delta-half, delta+half], 2)
def orig(exon):
    z = p['Fn1 '+exon]
    return psi(z['left inclusion'],z['right inclusion'],z['skip'])
gap = orig('EDB') - orig('EDA')
print('double knockout minus WT, within-library EDB minus EDA', contrast(gap.xs('EzhDKO',level='group'),gap.xs('WT',level='group')))
gap = x.EDB-x.EDA
print('SUZ12 depletion minus mock, within-library EDB minus EDA', contrast(gap[x.arm=='aux'],gap[x.arm=='mock']))
