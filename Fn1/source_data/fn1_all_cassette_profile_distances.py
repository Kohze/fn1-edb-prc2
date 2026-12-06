"""Estimate disjoint-library squared distances between mean exon-usage profiles."""
from pathlib import Path
from itertools import combinations, product
import numpy as np
import pandas as pd

def run(root):
    manifest=root/'prc2_SRP117246_manifest.tsv'
    if not manifest.exists():
        manifest=root.parent/manifest.name
    ids=pd.read_table(manifest).sort_values(['group','sample_acc'])
    sites=pd.read_table(root/'fn1_all_cassette_screen.tsv').set_index('event')
    counts=pd.read_table(root/'fn1_all_cassette_counts.tsv.gz').set_index(['event','sample_acc'])
    v=counts.loc[pd.MultiIndex.from_product([sites.index,ids.sample_acc])]
    x=sum(50*v[s+'_inc']/v[s+'_total'] for s in ['left','right']).to_numpy().reshape(len(sites),9)
    groups=[tuple(np.where(ids.group.eq(g))[0]) for g in ['WT','EzhDKO','addback']]
    rows=[];gene_rows=[];diagnostics=[];folds=[]
    for name,keep in [('eligible',np.ones(len(sites),bool)),('omit both hit genes',~sites.gene.isin(['Fn1','Enah'])),('omit Ezh1 and Ezh2',~sites.gene.isin(['Ezh1','Ezh2'])),('depth at least 50',sites.depth>=50)]:
        sub=sites.loc[keep]
        data=x[keep]
        weights=(1/sub.groupby('gene').gene.transform('size')).to_numpy()/sub.gene.nunique()
        gram=(data.T*weights)@data
        def distance(matrix,a,b):
            within=lambda group:(matrix[np.ix_(group,group)].sum()-matrix[group,group].sum())/(len(group)*(len(group)-1))
            return within(a)+within(b)-2*matrix[np.ix_(a,b)].mean()
        w,k,a=groups
        estimates=[distance(gram,u,v) for u,v in [(w,k),(k,a),(w,a)]]
        for (u,v),est in zip([(w,k),(k,a),(w,a)],estimates):
            pooled=sorted(u+v)
            null=[distance(gram,g,tuple(set(pooled)-set(g))) for g in combinations(pooled,3)]
            p=sum(val>=est-1e-8 for val in null)/len(null)
            rows.append(dict(panel=name,events=len(sub),genes=sub.gene.nunique(),contrast=ids.group.iloc[v[0]]+' minus '+ids.group.iloc[u[0]],distance_sq=est,permutation_p=p))
        difference = estimates[2]-estimates[0]
        pooled = sorted(k+a)
        permutations = [distance(gram,w,tuple(set(pooled)-set(g)))-distance(gram,w,g) for g in combinations(pooled,3)]
        diagnostics.append(dict(panel=name,difference=difference,permutation_p=sum(abs(v)>=abs(difference)-1e-8 for v in permutations)/len(permutations),projection=(estimates[0]+estimates[2]-estimates[1])/2/estimates[0]))
        for iw,ik,ia in product(w,k,a):
            wt,ko,add = [tuple(i for i in group if i!=omit) for group,omit in [(w,iw),(k,ik),(a,ia)]]
            dk,da=distance(gram,wt,ko),distance(gram,wt,add)
            folds.append(dict(panel=name,omit_wt=ids.sample_acc.iloc[iw],omit_ko=ids.sample_acc.iloc[ik],omit_addback=ids.sample_acc.iloc[ia],knockout_sq=dk,addback_sq=da,difference=da-dk))
        # Independent check from per-event unbiased estimators, also retain gene contributions.
        for (u,v),expected in zip([(w,k),(k,a),(w,a)],estimates):
            d=(data[:,v].mean(1)-data[:,u].mean(1))**2-data[:,u].var(axis=1,ddof=1)/3-data[:,v].var(axis=1,ddof=1)/3
            by=pd.Series(d,index=sub.gene).groupby(level=0).mean()
            assert np.isclose(by.mean(),expected,atol=1e-8)
            gene_rows.extend((name,ids.group.iloc[v[0]]+' minus '+ids.group.iloc[u[0]],g,val) for g,val in by.items())
    out=pd.DataFrame(rows)
    out.to_csv(root/'fn1_all_cassette_profile_distances.tsv',sep='\t',index=False)
    pd.DataFrame(gene_rows,columns=['panel','contrast','gene','distance_sq']).to_csv(root/'fn1_all_cassette_profile_genes.tsv.gz',sep='\t',index=False)
    pd.DataFrame(diagnostics).to_csv(root/'fn1_all_cassette_profile_contrasts.tsv',sep='\t',index=False)
    folds=pd.DataFrame(folds)
    folds.to_csv(root/'fn1_all_cassette_profile_omissions.tsv',sep='\t',index=False)
    print(pd.DataFrame(diagnostics).round(3))
    print(folds.groupby('panel').difference.agg(['min','max',lambda v:(v>0).sum()]))
    print(out.round(3).to_string(index=False))
if __name__=='__main__':
    run(Path(__file__).resolve().parent)
