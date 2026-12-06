"""Quantify annotated exon triplets at the two loci from the full SRP117246 junction matrix."""
from pathlib import Path
from io import BytesIO
import gzip
import numpy as np
import pandas as pd
from scipy.io import mmread
from fn1_all_cassette_recount3 import fetch

root=Path(__file__).resolve().parent
ex=pd.read_table(root/'fn1_enah_gene_exons.tsv')
chains=[]
for (gene,tx),g in ex.groupby(['gene','transcript']):
    seq=list(g.sort_values('start').itertuples())
    for l,c,r in zip(seq,seq[1:],seq[2:]):
        chains.append((gene,c.start,c.end,(c.start+c.end)//2,l.end,r.start))
contexts=pd.DataFrame(chains,columns=['gene','start','end','center','left','right']).drop_duplicates()
chrom=ex.chrom.unique().item()
strand=ex.strand.unique().item()
cache=root/'fn1_enah_spatial_rna_junctions.tsv.gz'
if not cache.exists():
    files=pd.read_table(root/'fn1_all_cassette_recount3_inputs.tsv').query("study=='SRP117246'").set_index('file')
    payload={}
    for ext in ['RR','MM','ID','MD']:
        _,blob,record=fetch((ext,files.at[ext,'url']))
        assert record['sha256']==files.at[ext,'sha256']
        payload[ext]=blob
    def table(ext):return pd.read_csv(BytesIO(payload[ext]),compression='gzip',sep='\t')
    rows=table('RR')
    runs=table('ID').merge(table('MD')[['rail_id','sample_acc']],validate='one_to_one')
    with gzip.GzipFile(fileobj=BytesIO(payload['MM'])) as stream:mat=mmread(stream).tocsr()
    assert mat.shape==(len(rows),len(runs))
    keep=(rows.chromosome==chrom)&(rows.strand==strand)&(rows.start.isin(contexts.left+1)|rows.end.isin(contexts.right))
    base=rows.loc[keep,['start','end']].reset_index(drop=True)
    base[runs.sample_acc.tolist()]=mat[np.flatnonzero(keep)].toarray()
    base.to_csv(cache,sep='\t',index=False)
j=pd.read_table(cache).set_index(['start','end'])
path=root/'prc2_SRP117246_manifest.tsv'
groups=pd.read_table(path if path.exists() else root.parent/path.name).set_index('sample_acc').loc[j.columns,'group']
left_total=j.groupby(level='start').sum()
right_total=j.groupby(level='end').sum()
zero=pd.Series(0,index=j.columns)
def get(table,key):
    return table.loc[key] if key in table.index else zero
spatial=pd.read_table(root/'fn1_enah_spatial_controls.tsv').query("radius==2000 and width==100 and condition=='restored'")
records=[]
for v in contexts.merge(spatial[['gene','center','focal','unique_best']],on=['gene','center']).itertuples():
    l=v.left+1;r=v.right
    inc_l,inc_r,skip=[get(j,key) for key in [(l,v.start),(v.end+1,r),(l,r)]]
    dl,dr=get(left_total,l),get(right_total,r)
    eligible=min(dl.min(),dr.min())>=20 and min(inc_l.sum(),inc_r.sum(),skip.sum())>0
    row=dict(gene=v.gene,start=v.start,end=v.end,center=v.center,left=v.left,right=r,focal=v.focal,
             unique_best=v.unique_best,min_depth=min(dl.min(),dr.min()),skip=skip.sum(),eligible=eligible)
    hit=[]
    for edge,inc,depth in [('left',inc_l,dl),('right',inc_r,dr)]:
        u=100*inc/depth.where(depth>0)
        w,k,a=[u[groups.eq(label)] for label in ['WT','EzhDKO','addback']]
        delta=k.mean()-w.mean()
        row[edge+'_wt']=w.mean()
        row[edge+'_ko']=k.mean()
        row[edge+'_addback']=a.mean()
        row[edge+'_delta']=delta
        row[edge+'_residual']=a.mean()-w.mean()
        hit.append((delta>=15 and k.min()>max(w.max(),a.max())) or (delta<=-15 and k.max()<min(w.min(),a.min())))
    row['returned']=eligible and all(hit) and row['left_delta']*row['right_delta']>0 and max(abs(row['left_residual']),abs(row['right_residual']))<=5
    records.append(row)
out=pd.DataFrame(records)
out.to_csv(root/'fn1_enah_spatial_rna_contexts.tsv',sep='\t',index=False)
summary=out.groupby(['gene','center','focal','unique_best'])[['eligible','returned']].any().reset_index()
print(summary.groupby(['gene','focal','unique_best']).agg(centers=('center','size'),covered=('eligible','sum'),returned=('returned','sum')))
print(out[out.returned].to_string(index=False))
