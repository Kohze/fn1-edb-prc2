"""Freeze an RBFOX2 depletion signature in independent libraries and transfer it to PRC2 perturbations."""
from itertools import product, permutations
from pathlib import Path
import numpy as np
import pandas as pd

root=Path(__file__).resolve().parent
def read(name):return pd.read_table(root/name)
def summarize(raw):
    raw=raw.copy()
    cols=[side+'_'+term for side in ['left','right'] for term in ['inc','total']]
    raw=raw.groupby(['sample_acc','sample_title','event','gene','group'],as_index=False)[cols].sum()
    for side in ['left','right']:raw[side]=100*raw[side+'_inc']/raw[side+'_total'].replace(0,np.nan)
    raw['usage']=(raw.left+raw.right)/2
    return raw
def run():
    raw=read('fn1_all_cassette_rbfox_depletion_counts.tsv.gz')
    raw['group']=raw.sample_title.str.split('_').str[0]
    kd=summarize(raw)
    depth=kd.groupby('event')[['left_total','right_total']].min().min(axis=1)
    kd=kd[kd.event.isin(depth[depth>=20].index)]
    means=kd.groupby(['event','gene','group'])[['left','right']].mean().unstack()
    contrast=[means[side,drug]-means[side,control] for side,drug,control in product(['left','right'],['shFox2-1','shFox2-2'],['shLuc','shGFP'])]
    z=pd.concat(contrast,axis=1)
    genes=means.index.to_frame(index=False)
    genes['weak_gain']=z.min(axis=1).to_numpy();genes['weak_loss']=-z.max(axis=1).to_numpy()
    genes['direction']=np.where(genes.weak_gain>=genes.weak_loss,1,-1)
    genes['strength']=genes[['weak_gain','weak_loss']].max(axis=1)
    genes=genes.merge(read('fn1_all_cassette_grid_clip_sites.tsv')[['event','up_500','down_500']],on='event',how='left')
    genes.to_csv(root/'fn1_all_cassette_signature_events.tsv',sep='\t',index=False)
    selected=genes[~genes.gene.isin(['Fn1','Enah','Rbfox2']) & (genes.strength>=5)]
    datasets=[('depletion',kd)]
    rescue=read('fn1_all_cassette_counts.tsv.gz')
    rescue['group']=rescue.sample_title.str.split('_rep').str[0].map({'Ezh1WT_Ezh2WT':'WT','Ezh1KO_Ezh2KO':'DKO','Ezh2rescue':'addback'})
    assert rescue.group.notna().all()
    datasets.append(('core',summarize(rescue[rescue.event.isin(selected.event)])))
    path=root/'fn1_all_cassette_signature_accessory.tsv.gz'
    if not path.exists():
        from fn1_screen import count_study
        panel=read('fn1_all_cassette_screen.tsv')
        d=count_study('SRP187461',panel[panel.event.isin(selected.event)])
        manifest=pd.read_table(root/'prc2_SRP187461_manifest.tsv')
        d.merge(manifest[['rail_id','group']],on='rail_id',validate='many_to_one').to_csv(path,sep='\t',index=False)
    datasets.append(('accessory',summarize(read(path.name))))
    out=[]
    for study,d in datasets:
        controls={'depletion':['shLuc','shGFP'],'core':['WT'],'accessory':['WT']}[study]
        dep=d.groupby('event')[['left_total','right_total']].min().min(axis=1)
        eligible=selected[selected.event.isin(dep[dep>=20].index)]
        w=d.merge(eligible,on=['event','gene'])
        base=w[w.group.isin(controls)].groupby('event').usage.mean()
        w['oriented']=(w.usage-w.event.map(base))*w.direction
        for threshold in [5,10,15]:
            for sites,mask in [('all',w.event.notna()),('bound',w[['up_500','down_500']].sum(axis=1)>0)]:
                t=w[(w.strength>=threshold)&mask]
                sc=t.groupby(['group','sample_acc','gene']).oriented.mean().groupby(['group','sample_acc']).mean().reset_index(name='score')
                if len(sc):out.append(sc.assign(study=study,threshold=threshold,panel=sites,genes=t.gene.nunique(),events=t.event.nunique()))
    out=pd.concat(out)
    out.to_csv(root/'fn1_all_cassette_signature_scores.tsv',sep='\t',index=False)
    print(out[(out.threshold==10)&(out.panel=='all')].groupby(['study','group','genes','events']).score.mean().round(2))
    print(out[(out.study=='core')].groupby(['threshold','panel','group','genes']).score.mean().round(2))
if __name__=='__main__':run()
