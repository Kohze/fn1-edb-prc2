"""Compare same-bin chromatin return with displacements of the addback profile."""
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
data=pd.read_table(root/'fn1_enah_spatial_recovery_bins.tsv')
rows=[]
rotations=[]
for (gene,radius,width),frame in data.groupby(['gene','radius','width']):
    g=frame.sort_values('offset')
    wt,ko,add=g[['WT','KO','restored']].to_numpy().T
    assert np.array_equal(g.offset,np.arange(-radius,radius,width))
    lost=ko<wt
    gain=add>ko
    nearer=np.abs(add-wt)<np.abs(ko-wt)
    within=(add>ko)&(add<=wt)
    overshoot_near=(add>wt)&nearer
    overshoot_far=(add>wt)&~nearer
    assert np.array_equal(lost & gain,lost & (within|overshoot_near|overshoot_far))
    errors=[]
    for k in range(len(wt)):
        mse=np.mean((np.roll(add,k)-wt)**2)
        errors.append(mse)
        rotations.append(dict(gene=gene,radius=radius,width=width,shift_bins=k,mse=mse))
    rows.append(dict(gene=gene,radius=radius,width=width,bins=len(wt),lost=lost.sum(),
                     rose=(lost & gain).sum(),closer=(lost & nearer).sum(),
                     partial_or_exact=(lost&within).sum(),near_overshoot=(lost&overshoot_near).sum(),
                     far_overshoot=(lost&overshoot_far).sum(),unchanged_or_lower=(lost&~gain).sum(),
                     ko_mse=np.mean((ko-wt)**2),add_mse=errors[0],rotated_median=np.median(errors[1:]),
                     shifts_better=sum(e<errors[0]-1e-12 for e in errors[1:])))
out=pd.DataFrame(rows)
out.to_csv(root/'fn1_enah_bin_return.tsv',sep='\t',index=False)
pd.DataFrame(rotations).to_csv(root/'fn1_enah_bin_return_shifts.tsv',sep='\t',index=False)
print(out.round(3).to_string(index=False))
