"""Transfer frozen expression forecasts for abundance- and variability-matched genes."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from io import BytesIO
import numpy as np
import pandas as pd
import requests

R=Path(__file__).resolve().parent
A=R if R.name=='source_data' else R.parent

def load(row):
    response=requests.get(row.url.replace('ftp://','https://'),timeout=60)
    response.raise_for_status()
    counts=pd.read_table(BytesIO(response.content),compression='gzip',header=None,index_col=0)
    return counts.iloc[:,0].rename(row.gsm)/row.size_factor

def means(meta):
    with ThreadPoolExecutor(6) as pool:
        norm=pd.concat(pool.map(load,meta.itertuples()),axis=1)
    return norm.T.join(meta.set_index('gsm').group).groupby('group').mean().T

def run():
    primary=pd.read_table(R/'fn1_all_cassette_grid_regulators.tsv').query("gene=='Rbfox2'")
    training=means(primary)
    training=training[training.index.str.startswith('ENSMUSG')]
    ids=pd.read_table((R/'gene_coordinates.tsv.gz' if R.name=='source_data' else A/'all_switches_dec01/gene_coordinates.tsv.gz'))[['gene_id','gene']].drop_duplicates()
    ids=ids[~ids.gene.duplicated(keep=False)&~ids.gene_id.duplicated(keep=False)]
    training=training.join(ids.set_index('gene_id')).dropna(subset=['gene']).set_index('gene')
    genes=pd.read_table(A/'prc2_candidate_gene_counts.tsv').query("series=='GSE103685' and gene=='Fn1'")
    meta=pd.read_table(A/'prc2_SRP117246_manifest.tsv')[['sample_title','group']]
    external=means(genes.merge(meta,left_on='title',right_on='sample_title',validate='one_to_one'))
    rna=pd.read_table(R/'fn1_all_cassette_transfer_samples.tsv')
    old=pd.read_table(R/'fn1_all_cassette_transfer_predictions.tsv')
    results=[]
    for reg,host in [('Rbfox2','Fn1'),('Esrp1','Enah')]:
        cv=training.std(axis=1)/training.mean(axis=1)
        w=training.loc[reg,'WT']
        eligible=training.WT.between(w/2,2*w)&cv.between(cv[reg]/1.5,cv[reg]*1.5)
        names=training.index[eligible].intersection(external.index)
        ratios=training.loc[names].div(training.loc[names,'WT'],axis=0)
        x=np.log2(ratios.where(ratios>0))
        v=rna[rna.host==host]
        y=v[v.study=='accessory'].groupby('group').psi.mean().reindex(x.columns)
        z=v[v.study=='reconstitution'].groupby('group').psi.mean()
        slope=x.mul(y-y.WT).sum(axis=1)/x.pow(2).sum(axis=1)
        target=external.loc[names,['EzhDKO','addback','WT']]
        ok=target.gt(0).all(axis=1)&np.isfinite(x).all(axis=1)
        target=target.loc[ok]
        changes=np.log2(target.div(target.WT,axis=0))
        pred=changes.mul(slope.loc[target.index],axis=0).add(z.WT).clip(0,100).sub(z.WT)
        errors=pred.sub(z-z.WT).abs()
        for gene in pred.index:
            results.append(dict(regulator=reg,gene=gene,train_rmse=np.sqrt(np.mean((x.loc[gene]*slope[gene]-(y-y.WT))**2)),knockout=pred.at[gene,'EzhDKO'],addback=pred.at[gene,'addback'],ko_error=errors.at[gene,'EzhDKO'],addback_error=errors.at[gene,'addback'],mean_error=errors.loc[gene,['addback','EzhDKO']].mean()))
        assert np.isclose(pred.at[reg,'EzhDKO'],old.query("regulator==@reg and group=='EzhDKO'").predicted.iloc[0])
    out=pd.DataFrame(results)
    out.to_csv(R/'fn1_all_cassette_transfer_controls.tsv',sep='\t',index=False)
    for reg,v in out.groupby('regulator'):
        ref=v[v.gene==reg].iloc[0];others=v[v.gene!=reg]
        for tag,h in [('all',others),('training as accurate',others[others.train_rmse<=ref.train_rmse])]:
            print(reg,tag,len(h),[(k,round(ref[k],3),int((h[k]<=ref[k]).sum())) for k in ['ko_error','addback_error','mean_error']])
if __name__=='__main__':run()
