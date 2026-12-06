"""Re-rank depleted cassettes using only the inclusion and canonical skipping junctions."""
from fn1_all_cassette_signature import read,summarize,root
import pandas as pd
def run():
    raw=read('fn1_all_cassette_rbfox_full_counts.tsv.gz')
    raw['group']=raw.sample_title.str.split('_').str[0]
    for side in ['left','right']:
        raw[side+'_total']=raw[side+'_inc']+raw[side+'_skip']
    d=summarize(raw)
    depth=d.groupby('event')[['left_total','right_total']].min().min(axis=1)
    d=d[d.event.isin(depth[depth>=20].index)]
    m=d.groupby(['event','gene','group'])[['left','right']].mean().unstack()
    contrasts=pd.concat([m[s,h]-m[s,c] for s in ['left','right'] for h in ['shFox2-1','shFox2-2'] for c in ['shLuc','shGFP']],axis=1)
    strength=pd.concat([contrasts.min(axis=1),-contrasts.max(axis=1)],axis=1).max(axis=1)
    out=strength.rename('strength').to_frame()
    out['rank']=out.strength.rank(ascending=False,method='min')
    out.to_csv(root/'fn1_all_cassette_signature_canonical.tsv',sep='\t')
    print(len(out),out.nsmallest(4,'rank'))
if __name__=='__main__':run()
