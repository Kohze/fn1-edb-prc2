"""Track the fixed Enah and Fn1 cassettes in fetal tissues and conditional Rbfox2 loss."""
from fn1_screen import HERE, count_study
from concurrent.futures import ThreadPoolExecutor
from itertools import combinations
import pandas as pd
import numpy as np

def measure(study):
    screen=pd.read_table(HERE/'fn1_all_cassette_screen.tsv')
    panel=pd.read_table(HERE/'annotated_events.tsv.gz')
    panel=panel[panel.event.isin(screen.loc[screen.returned,'event'])]
    raw=count_study(study,panel)
    if study=='SRP186994':
        meta=pd.read_table(HERE/'plod2_rbfox2_craniofacial_sources.tsv')[['rail_id','condition']]
    else:
        meta=pd.read_table(HERE/'magi1_g3bp2_external_anchor_samples.tsv.gz').query("cohort=='SRP110806'")[['rail_id','stage','tissue']].drop_duplicates()
    d=raw.merge(meta,on='rail_id',validate='many_to_one')
    assert len(d)==len(meta)*2 and not d.duplicated(['sample_acc','event']).any()
    for side in ['left','right']:
        d[side]=100*d[side+'_inc']/d[side+'_total'].where(d[side+'_total']>0)
    d['depth']=d[['left_total','right_total']].min(axis=1)
    d['usage']=(d.left+d.right)/2
    return d

def main():
    with ThreadPoolExecutor(2) as pool:
        ko,dev=pool.map(measure,['SRP186994','SRP110806'])
    ko.to_csv(HERE/'fn1_enah_rbfox2.tsv',sep='\t',index=False)
    dev.to_csv(HERE/'fn1_enah_normal_development.tsv',sep='\t',index=False)
    print(ko.groupby(['gene','condition']).agg({'usage':'mean','depth':'min','sample_acc':'nunique'}))
    d=dev[dev.depth>=20].pivot(index=['stage','tissue','sample_acc'],columns='gene',values='usage').dropna().reset_index()
    m=d.groupby(['stage','tissue']).agg(Enah=('Enah','mean'),Fn1=('Fn1','mean'),n=('sample_acc','nunique')).query('n>=2').reset_index()
    stages=[f'E{x}.5' for x in range(10,17)]+['P0']
    m['order']=m.stage.map(stages.index);m=m.sort_values(['tissue','order'])
    m.to_csv(HERE/'fn1_enah_development_means.tsv',sep='\t',index=False)
    print(m.to_string(index=False))
if __name__=='__main__':main()
