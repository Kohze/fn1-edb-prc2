"""Separate between-genotype association from within-genotype agreement and test transport."""
from collections import Counter
from itertools import permutations,combinations
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr,rankdata
R=Path(__file__).resolve().parent
def read(n):return pd.read_table(R/n)
def table():
    target=read('fn1_all_cassette_grid_external.tsv').query("study=='SRP187461' and gene in ['Fn1','Enah']").copy()
    target['psi']=target[['left','right']].mean(axis=1)
    ext=read('fn1_all_cassette_grid_regulators.tsv')
    first=read('fn1_all_cassette_counts.tsv.gz')
    first=first[first.event.isin(target.event.unique())].copy()
    meta=pd.read_table(R/'prc2_SRP117246_manifest.tsv')
    first=first.merge(meta[['rail_id','group']],on='rail_id',validate='many_to_one')
    first['psi']=50*(first.left_inc/first.left_total+first.right_inc/first.right_total)
    orig=read('fn1_enah_regulator_counts.tsv').merge(meta[['sample_title','sample_acc','group']],left_on='title',right_on='sample_title',validate='many_to_one')
    out=[]
    for study,y,x in [('accessory',target,ext),('reconstitution',first,orig)]:
        for reg,host in [('Rbfox2','Fn1'),('Esrp1','Enah')]:
            t=y[y.gene==host][['sample_acc','group','psi']].merge(x[x.gene==reg][['sample_acc','normalized']],on='sample_acc',validate='one_to_one')
            assert t.groupby('group').size().eq(3).all()
            titles=(pd.read_table(R/'prc2_SRP187461_manifest.tsv') if study=='accessory' else meta)[['sample_acc','sample_title']].drop_duplicates()
            t=t.merge(titles,on='sample_acc',validate='one_to_one')
            t['rep']=t.sample_title.str.extract(r'replic(?:ate)?(\d+)').astype(int)
            out.append(t.assign(study=study,regulator=reg,host=host))
    return pd.concat(out)
def within(v):
    null=Counter({0:1});obs=0;ssx=ssy=0
    for _,q in v.groupby('group'):
        x=2*rankdata(q.normalized)-4;y=2*rankdata(q.psi)-4
        obs+=int(x@y);ssx+=x@x;ssy+=y@y
        probs=Counter(int(x@np.array(per)) for per in permutations(y))
        total=Counter()
        for a,n in null.items():
            for b,m in probs.items():total[a+b]+=n*m
        null=total
    return obs/np.sqrt(ssx*ssy),sum(v for k,v in null.items() if abs(k)>=abs(obs))/sum(null.values())
def run():
    data=table();data.to_csv(R/'fn1_all_cassette_transfer_samples.tsv',sep='\t',index=False)
    records=[];scores=[]
    for reg,v in data.groupby('regulator'):
        for study,h in v.groupby('study'):
            q=h.groupby('group')[['psi','normalized']].mean()
            w,p=within(h)
            ss=[spearmanr(q.drop(index=list(c)).normalized,q.drop(index=list(c)).psi).statistic for c in combinations(q.index,2)] if len(q)>3 else [np.nan]
            ranks=h.groupby('group')[['psi','normalized']].rank()
            residual=ranks-ranks.groupby(h.rep).transform('mean')
            adjusted=residual.psi.corr(residual.normalized)
            xmat=h.assign(rx=residual.normalized).pivot(index='group',columns='rep',values='rx').to_numpy()
            ymat=h.assign(ry=residual.psi).pivot(index='group',columns='rep',values='ry').to_numpy()
            score=np.sum(xmat*ymat)
            cross=xmat@ymat.T
            orders=np.array(list(permutations(range(len(xmat)))))
            null=cross[np.arange(len(xmat)),orders].sum(axis=1)
            aligned_p=np.mean(abs(null)>=abs(score)-1e-10)
            subset=[]
            for rep in [1,2,3]:
                v2=h[h.rep!=rep].groupby('group')[['psi','normalized']].rank()
                v2=v2-v2.groupby(h.loc[v2.index,'group']).transform('mean')
                subset.append(v2.psi.corr(v2.normalized))
            scores.append(dict(regulator=reg,study=study,rep_adjusted=adjusted,aligned_p=aligned_p,omit_rep_min=min(subset),omit_rep_max=max(subset),between=spearmanr(q.normalized,q.psi).statistic,within=w,exact_p=p,leave_two_low=min(ss),leave_two_high=max(ss)))
        def contrasts(label):
            q=v[v.study==label].groupby('group')[['psi','normalized']].mean()
            return q.assign(x=np.log2(q.normalized/q.loc['WT','normalized']),y=q.psi-q.loc['WT','psi'])
        train=contrasts('accessory')
        test=contrasts('reconstitution')
        slope=train.x@train.y/(train.x@train.x)
        for group,r in test.iterrows():
            pred=np.clip(test.loc['WT','psi']+slope*r.x,0,100)-test.loc['WT','psi']
            bracket=train.sort_values('x')
            interpolation=np.interp(r.x,bracket.x,bracket.y) if bracket.x.min()<=r.x<=bracket.x.max() else np.nan
            left_out=[]
            for omit in train.index.drop('WT'):
                reduced=train.drop(index=omit)
                beta=reduced.x@reduced.y/(reduced.x@reduced.x)
                left_out.append(beta*r.x)
            records.append(dict(regulator=reg,group=group,log2fc=r.x,observed=r.y,predicted=pred,interpolated=interpolation,omit_low=min(left_out),omit_high=max(left_out),slope=slope,train_min=train.x.min(),train_max=train.x.max()))
    s=pd.DataFrame(scores);t=pd.DataFrame(records)
    for n,z in [('stats',s),('predictions',t)]:z.to_csv(R/f'fn1_all_cassette_transfer_{n}.tsv',sep='\t',index=False);print(z.round(3).to_string(index=False))
if __name__=='__main__':run()
