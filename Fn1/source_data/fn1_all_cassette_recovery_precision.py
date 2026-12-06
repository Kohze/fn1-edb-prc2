"""Estimate boundary-specific recovery precision using biological libraries as units."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import t

def run(root):
    manifest = root/'prc2_SRP117246_manifest.tsv'
    if not manifest.exists():
        manifest = root.parent/manifest.name
    groups = pd.read_table(manifest)[['sample_acc','group']]
    hits = pd.read_table(root/'fn1_all_cassette_screen.tsv').query('returned')[['event','gene']]
    counts = pd.read_table(root/'fn1_all_cassette_counts.tsv.gz').merge(hits,on='event',suffixes=('_original','')).merge(groups,on='sample_acc',validate='many_to_one')
    rows = []
    for gene,g in counts.groupby('gene'):
        for boundary in ['left','right']:
            usage = 100*g[boundary+'_inc']/g[boundary+'_total']
            for start,end in [('WT','EzhDKO'),('EzhDKO','addback'),('WT','addback')]:
                x = usage[g.group.eq(start)].to_numpy()
                y = usage[g.group.eq(end)].to_numpy()
                assert len(x)==len(y)==3
                delta = y.mean()-x.mean()
                vx,vy = x.var(ddof=1)/len(x), y.var(ddof=1)/len(y)
                se = np.sqrt(vx+vy)
                df = (vx+vy)**2/(vx**2/(len(x)-1)+vy**2/(len(y)-1))
                half = t.ppf(.95,df)*se
                p = max(t.sf((delta+5)/se,df),t.cdf((delta-5)/se,df))
                rows.append(dict(gene=gene,boundary=boundary,start=start,end=end,mean_difference=delta,lower90=delta-half,upper90=delta+half,df=df,p_equiv5=p,minimum_symmetric_margin=abs(delta)+half))
    result=pd.DataFrame(rows)
    result.to_csv(root/'fn1_all_cassette_recovery_precision.tsv',sep='\t',index=False)
    print(result.round(3).to_string(index=False))
if __name__=='__main__':
    run(Path(__file__).resolve().parent)
