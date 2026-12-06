"""Count every maximum-size nonoverlapping control selection by its knockout/addback scores."""
from bisect import bisect_right
from collections import Counter
from pathlib import Path
import pandas as pd
root=Path(__file__).resolve().parent
data=pd.read_table(root/'fn1_enah_spatial_controls.tsv').query('not focal')
rows=[]
for (gene,radius,width),frame in data.groupby(['gene','radius','width']):
    z=frame.pivot(index='center',columns='condition',values='unique_best').sort_index()
    sizes=[0]
    counts=[Counter({(0,0):1})]
    centers=list(z.index)
    for i,r in enumerate(z.itertuples()):
        j=bisect_right(centers,r.Index-2*radius,0,i)
        size_if_taken=sizes[j]+1
        take=Counter({(k+int(r.KO),a+int(r.restored)):v for (k,a),v in counts[j].items()})
        best=max(size_if_taken,sizes[-1])
        choices=Counter()
        if size_if_taken==best: choices.update(take)
        if sizes[-1]==best: choices.update(counts[-1])
        sizes.append(best)
        counts.append(choices)
    assert sizes[-1]==frame[frame.disjoint].center.nunique()
    for (ko,add),n in counts[-1].items():
        rows.append(dict(gene=gene,radius=radius,width=width,windows=sizes[-1],ko_best=ko,addback_best=add,selections=n))
pd.DataFrame(rows).to_csv(root/'fn1_enah_spatial_selections.tsv',sep='\t',index=False)
