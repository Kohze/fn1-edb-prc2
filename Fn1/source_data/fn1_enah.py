from concurrent.futures import ThreadPoolExecutor
from fn1_screen import HERE, count_study
import pandas as pd

def extract(study):
    screen=pd.read_table(HERE/'fn1_all_cassette_screen.tsv')
    panel=pd.read_table(HERE/'annotated_events.tsv.gz')
    panel=panel[panel.event.isin(screen.loc[screen.returned,'event'])]
    d=count_study(study,panel)
    if study=='SRP187461':
        manifest=pd.read_table(HERE/'prc2_SRP187461_manifest.tsv')
        d=d.merge(manifest[['rail_id','group']],on='rail_id',validate='many_to_one')
    else:
        d['group']=d.sample_title.str.extract(r'^(.+)_SMARTSeq_rep[12]$',expand=False)
    assert d.group.notna().all()
    cols=['left_inc','right_inc','left_total','right_total','left_skip','right_skip']
    x=d.groupby(['gene','event','sample_acc','study','group'],as_index=False)[cols].sum()
    assert x.groupby(['event','group']).size().eq(3 if study=='SRP187461' else 2).all()
    for side in ['left','right']:
        x[side]=100*x[side+'_inc']/x[side+'_total'].where(x[side+'_total']>0)
    return x
if __name__=='__main__':
    with ThreadPoolExecutor(2) as pool:
        x=pd.concat(pool.map(extract,['SRP187461','SRP151926']))
    x.to_csv(HERE/'fn1_enah_external.tsv',sep='\t',index=False)
    x['depth']=x[['left_total','right_total']].min(axis=1)
    print(x[x.gene=='Enah'].groupby(['study','group']).agg({'left':'mean','right':'mean','depth':'min'}))
