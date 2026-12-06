"""Normalize original HTSeq counts and join each RNA sample to its exon measurements."""
import gzip, io, csv
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests
import pandas as pd
import numpy as np
from scipy.stats import spearmanr
R=Path(__file__).resolve().parent
def run():
    url='https://ftp.ncbi.nlm.nih.gov/geo/series/GSE127nnn/GSE127804/matrix/GSE127804_series_matrix.txt.gz'
    resp=requests.get(url,timeout=45);resp.raise_for_status()
    fields={}
    for line in gzip.decompress(resp.content).decode().splitlines():
        if line.startswith(('!Sample_title','!Sample_geo_accession','!Sample_supplementary_file_1')):
            k,*v=next(csv.reader([line],delimiter='\t'));fields[k]=v
    meta=pd.DataFrame(fields);meta.columns=['sample_title','gsm','url']
    manifest=pd.read_table(R/'prc2_SRP187461_manifest.tsv')[['sample_acc','sample_title','group']].drop_duplicates()
    meta=manifest.merge(meta,on='sample_title',validate='one_to_one')
    assert len(meta)==24
    def load(r):
        res=requests.get(r.url.replace('ftp://','https://'),timeout=60);res.raise_for_status()
        data=pd.read_table(io.BytesIO(res.content),compression='gzip',header=None,names=['id','count']).set_index('id')['count']
        return data[data.index.str.startswith('ENSMUSG')].rename(r.sample_acc)
    with ThreadPoolExecutor(6) as pool:counts=pd.concat(pool.map(load,meta.itertuples()),axis=1)
    assert not counts.isna().any().any()
    pos=counts[(counts>0).all(axis=1)]
    sf=pos.div(np.exp(np.log(pos).mean(axis=1)),axis=0).median()
    annotation=pd.read_table(R/'gene_coordinates.tsv.gz').set_index('gene_id')
    rows=[]
    for gene in ['Esrp1','Esrp2','Rbfox2','Enah','Fn1']:
        gid,=annotation[annotation.gene==gene].index
        for r in meta.itertuples():
            raw=counts.at[gid,r.sample_acc]
            rows.append(dict(sample_acc=r.sample_acc,gsm=r.gsm,url=r.url,group=r.group,gene=gene,gene_id=gid,raw=raw,size_factor=sf[r.sample_acc],normalized=raw/sf[r.sample_acc]))
    out=pd.DataFrame(rows);out.to_csv(R/'fn1_all_cassette_grid_regulators.tsv',sep='\t',index=False)
    m=out.pivot_table(index='group',columns='gene',values='normalized');print(m.round(1));print(m.div(m.loc['WT']).round(2))
    exon=pd.read_table(R/'fn1_all_cassette_grid_external.tsv').query("study=='SRP187461'").copy()
    exon['usage']=exon[['left','right']].mean(axis=1)
    mean=exon.pivot_table(index='group',columns='gene',values='usage')
    # Match baseline abundance and genotype variability without consulting exon usage.
    norm=counts.div(sf,axis=1)
    group_means=norm.T.join(meta.set_index('sample_acc').group).groupby('group').mean().T
    cv=group_means.std(axis=1)/group_means.mean(axis=1).replace(0,np.nan)
    results=[]
    for gene,target in [('Esrp1','Enah'),('Rbfox2','Fn1')]:
        gid,=annotation[annotation.gene==gene].index
        ref=group_means.loc[gid]
        mask=group_means.WT.between(ref.WT/2,ref.WT*2)&cv.between(cv[gid]/1.5,cv[gid]*1.5)
        ids=group_means.index[mask].difference([gid])
        for subset in ['all','omit_core','omit_six','omit_WT']:
            groups=mean.index.difference({'all':[],'omit_core':['Suz12KO'],'omit_six':['P213JAEKO'],'omit_WT':['WT']}[subset])
            y=mean.loc[groups,target]
            cors=group_means.loc[ids,groups].rank(axis=1).corrwith(y.rank(),axis=1).dropna()
            corr=ref[groups].corr(y,method='spearman')
            results.append(dict(regulator=gene,target=target,subset=subset,groups=len(groups),rho=corr,comparators=len(cors),as_high=(cors>=corr-1e-10).sum(),as_extreme=(cors.abs()>=abs(corr)-1e-10).sum(),median=cors.median()))
    out=pd.DataFrame(results);out.to_csv(R/'fn1_all_cassette_grid_specificity.tsv',sep='\t',index=False);print(out.to_string(index=False))
if __name__=='__main__':run()
