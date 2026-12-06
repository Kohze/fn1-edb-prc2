"""Rank every annotated event measurable in the depletion libraries alone."""
from pathlib import Path
import pandas as pd
from fn1_all_cassette_signature import summarize, root
def run():
    path=root/'fn1_all_cassette_rbfox_full_counts.tsv.gz'
    if not path.exists():
        from fn1_screen import HERE, count_study
        panel=pd.read_table(HERE/'annotated_events.tsv.gz')
        raw=count_study('SRP036863',panel)
        raw[raw.sample_title.str.endswith('_RNAseq')].to_csv(path,sep='\t',index=False)
    raw=pd.read_table(path)
    d=summarize(raw.assign(group=raw.sample_title.str.split('_').str[0]))
    depth=d.groupby('event')[['left_total','right_total']].min().min(axis=1)
    means=d.groupby(['event','gene','group'])[['left','right']].mean().unstack()
    out=means.index.to_frame(index=False).set_index(['event','gene'])
    contrasts={hp:pd.concat([means[side,hp]-means[side,ctrl] for side in ['left','right'] for ctrl in ['shLuc','shGFP']],axis=1) for hp in ['shFox2-1','shFox2-2']}
    for var,frame in dict(contrasts,joint=pd.concat(contrasts.values(),axis=1)).items():
        out[var]=pd.concat([frame.min(axis=1),-frame.max(axis=1)],axis=1).max(axis=1)
    out=out.reset_index().join(depth.rename('depth'),on='event')
    out=out[out.depth>=10].copy()
    out.to_csv(root/'fn1_all_cassette_rbfox_full_rank.tsv',sep='\t',index=False)
    for n in [10,20,30]:
        z=out[out.depth>=n].copy()
        print('depth',n,len(z),z.nlargest(5,'joint')[['gene','joint']].to_dict('records'))
if __name__=='__main__':run()
