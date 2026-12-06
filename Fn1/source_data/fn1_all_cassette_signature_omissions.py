"""Audit depletion ranks after removing each specimen; preserve the full library eligibility set."""
from pathlib import Path
import pandas as pd
import numpy as np
from fn1_all_cassette_signature import read,summarize,root
def run():
    full=read('fn1_all_cassette_rbfox_full_rank.tsv').query('depth>=20')
    raw=read('fn1_all_cassette_rbfox_full_counts.tsv.gz')
    kd=summarize(raw[raw.event.isin(full.event)].assign(group=lambda d:d.sample_title.str.split('_').str[0]))
    rows=[]
    for omit in ['none',*sorted(kd.sample_acc.unique())]:
        v=kd[kd.sample_acc!=omit]
        m=v.groupby(['event','gene','group'])[['left','right']].mean().unstack()
        contrasts=[m[s,h]-m[s,c] for s in ['left','right'] for h in ['shFox2-1','shFox2-2'] for c in ['shLuc','shGFP']]
        area=pd.concat(contrasts,axis=1)
        strength=pd.concat([area.min(axis=1),-area.max(axis=1)],axis=1).max(axis=1)
        ranks=strength.rank(ascending=False,method='min')
        for (event,gene),value in strength.items():
            if gene in ['Fn1','Enah'] and event in set(full.nlargest(2,'joint').event):
                rows.append(dict(omitted=omit,event=event,gene=gene,strength=value,rank=ranks.at[(event,gene)]))
    out=pd.DataFrame(rows)
    out.to_csv(root/'fn1_all_cassette_signature_omissions.tsv',sep='\t',index=False)
    print(out.groupby('gene').agg(low=('rank','min'),high=('rank','max'),weak=('strength','min'),strong=('strength','max')))
if __name__=='__main__':run()
