"""Quantify rankings by reagent and the exon-by-exon direction of transfer."""
from pathlib import Path
import numpy as np
import pandas as pd
from fn1_all_cassette_signature import read,summarize,root

def run():
    ranking=read('fn1_all_cassette_signature_events.tsv')
    raw=read('fn1_all_cassette_rbfox_depletion_counts.tsv.gz')
    kd=summarize(raw.assign(group=raw.sample_title.str.split('_').str[0]))
    kd=kd[kd.event.isin(ranking.event)]
    groups=kd.groupby(['event','group'])[['left','right','usage']].mean()
    metric={}
    for hairpin in ['shFox2-1','shFox2-2']:
        vs=[groups.xs(hairpin,level='group')[side]-groups.xs(c,level='group')[side] for side in ['left','right'] for c in ['shGFP','shLuc']]
        v=pd.concat(vs,axis=1)
        metric[hairpin]=pd.concat([v.min(axis=1),-v.max(axis=1)],axis=1).max(axis=1)
    rank=ranking.set_index('event').copy()
    rank['control_usage']=kd[kd.group.isin(['shGFP','shLuc'])].groupby('event').usage.mean()
    for name,value in metric.items():
        rank[name]=value;rank[name+'_rank']=value.rank(ascending=False,method='min')
    rank['joint_rank']=rank.strength.rank(ascending=False,method='min')
    rank.reset_index().to_csv(root/'fn1_all_cassette_signature_ranks.tsv',sep='\t',index=False)
    rescue=read('fn1_all_cassette_screen.tsv').set_index('event')
    for key in ['wt','ko','addback']:
        rank[key]=(rescue['left_'+key]+rescue['right_'+key])/2
    rank['ko_delta']=rank.ko-rank.wt
    rank['recovery_delta']=rank.addback-rank.ko
    rank['residual']=rank.addback-rank.wt
    rank.reset_index().to_csv(root/'fn1_all_cassette_signature_effects.tsv',sep='\t',index=False)
    print(rank.sort_values('joint_rank').head(9)[['gene','strength','joint_rank','shFox2-1_rank','shFox2-2_rank','control_usage','ko_delta','recovery_delta']].round(2).to_string(index=False))
    print('intermediate',rank.control_usage.between(10,90).sum(),rank[rank.gene.isin(['Fn1','Enah'])].query('strength>10').control_usage)
if __name__=='__main__':run()
