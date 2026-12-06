"""Rank every covered exon on six training libraries and score a disjoint test triple."""
from itertools import product
import numpy as np
import pandas as pd

def holdout(root,usage,screen,samples,wt,ko,add):
    rows=[]
    for wi,ki,ai in product(wt,ko,add):
        training=[usage[:,:,group[group!=excluded]] for group,excluded in [(wt,wi),(ko,ki),(add,ai)]]
        w,k,a=[x.mean(axis=2) for x in training]
        gain=(w-k)**2-(w-a)**2-(training[1].var(axis=2,ddof=1)-training[2].var(axis=2,ddof=1))/2
        # The two distinct treatment residuals yield the same variance-corrected squared distance.
        other=((training[1][:,:,0]-w)*(training[1][:,:,1]-w)
               -(training[2][:,:,0]-w)*(training[2][:,:,1]-w))
        np.testing.assert_allclose(gain,other,atol=1e-10)
        test=(usage[:,:,wi]-usage[:,:,ki])**2-(usage[:,:,wi]-usage[:,:,ai])**2
        scores=gain.min(axis=1)
        order=np.argsort(-scores,kind="stable")
        for idx_rank,idx in enumerate(order[:5],1):
            rows.append(dict(wt=samples[wi],knockout=samples[ki],addback=samples[ai],rank=idx_rank,
                             event=screen.index[idx],gene=screen.gene.iloc[idx],training=scores[idx],
                             test_left=test[idx,0],test_right=test[idx,1]))
    pd.DataFrame(rows).to_csv(root/"fn1_all_cassette_distance_holdouts.tsv",sep="\t",index=False)
