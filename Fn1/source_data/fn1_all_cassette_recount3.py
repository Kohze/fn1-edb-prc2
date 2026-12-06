"""Verify every rescue-screen count directly against public recount3 junction matrices."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from io import BytesIO
from pathlib import Path
import gzip
import numpy as np
import pandas as pd
import requests
from scipy.io import mmread

root=Path(__file__).resolve().parent
def fetch(item):
    ext,url=item
    response=requests.get(url,timeout=(15,120))
    response.raise_for_status()
    payload=response.content
    return ext,payload,dict(file=ext,url=url,bytes=len(payload),sha256=sha256(payload).hexdigest())

def reconstruct(study,filename):
    prefix='https://recount-opendata.s3.amazonaws.com/recount3/release/mouse/data_sources/sra'
    urls={ext:f'{prefix}/junctions/{study[-2:]}/{study}/sra.junctions.{study}.ALL.{ext}.gz' for ext in ['ID','RR','MM']}
    urls['MD']=f'{prefix}/metadata/{study[-2:]}/{study}/sra.sra.{study}.MD.gz'

    with ThreadPoolExecutor(4) as pool:
        fetched=list(pool.map(fetch,urls.items()))
    blobs={ext:blob for ext,blob,_ in fetched}
    rows=pd.read_csv(BytesIO(blobs['RR']),sep='\t',compression='gzip')
    ids=pd.read_csv(BytesIO(blobs['ID']),sep='\t',compression='gzip')
    metadata=pd.read_csv(BytesIO(blobs['MD']),sep='\t',compression='gzip')
    runs=ids.merge(metadata[['rail_id','external_id','sample_acc','sample_title']],on='rail_id',validate='one_to_one',sort=False)
    with gzip.GzipFile(fileobj=BytesIO(blobs['MM'])) as stream:
        matrix=mmread(stream).tocsc()
    assert matrix.shape==(len(rows),len(runs))
    archived=pd.read_table(root/filename)
    valid=runs.sample_title.str.endswith('_RNAseq') if study=='SRP036863' else np.ones(len(runs),dtype=bool)
    matrix=matrix[:,valid].toarray()
    runs=runs[valid]
    assert runs.sample_acc.is_unique
    archived_meta=archived[['sample_acc','sample_title','rail_id','external_id']].drop_duplicates()
    assert len(archived_meta.merge(runs,validate='one_to_one'))==len(archived_meta)==len(runs)
    # Only coordinates and exon identifiers enter counting. Archived counts are comparison targets.
    keys=['event','gene','chrom','strand','left_anchor','start','end','right_anchor']
    panel=archived[keys].drop_duplicates().set_index('event')
    assert panel.index.is_unique
    base=rows.rename(columns={'chromosome':'chrom'})[['chrom','strand','start','end']].copy()
    idx=base.set_index(['chrom','strand','start','end']).index
    assert idx.is_unique
    junction=pd.DataFrame(matrix,index=idx,columns=runs.sample_acc)
    def lookup(source,fields):
        ix=pd.MultiIndex.from_arrays(fields,names=source.index.names)
        return source.reindex(ix,fill_value=0).set_axis(panel.index)
    common=[panel.chrom,panel.strand]
    left=panel.left_anchor+1
    right=panel.right_anchor
    measures={
        'left_inc':lookup(junction,[*common,left,panel.start]),
        'right_inc':lookup(junction,[*common,panel.end+1,right]),
        'left_skip':lookup(junction,[*common,left,right]),
        'left_total':lookup(junction.groupby(level=['chrom','strand','start']).sum(),[*common,left]),
        'right_total':lookup(junction.groupby(level=['chrom','strand','end']).sum(),[*common,right])}
    measures['right_skip']=measures['left_skip']
    counts=pd.DataFrame({field:values.stack() for field,values in measures.items()})
    release=archived.set_index(['event','sample_acc']).sort_index()
    counts=counts.sort_index()
    pd.testing.assert_index_equal(release.index,counts.index)
    diff=counts-release[counts.columns]
    assert not diff.to_numpy().any()
    print(study,f'{len(panel)} events, {len(runs)} libraries, {diff.size} matching count fields')
    return counts,panel,runs,[dict(study=study,**entry) for _,_,entry in fetched]

def verify_rescue(counts,panel,runs):
    manifest=root/'prc2_SRP117246_manifest.tsv'
    meta=pd.read_table(manifest if manifest.exists() else root.parent/manifest.name)
    verified=runs.merge(meta,on=['sample_acc','external_id','rail_id','sample_title'],validate='one_to_one')
    assert len(verified)==len(meta)==9
    # Compute group means and extreme observations independently at each boundary.
    depth=counts[['left_total','right_total']].min(axis=1).groupby('event').min()
    qualified=depth[depth>=20].index
    usage=pd.DataFrame({edge:100*counts[edge+'_inc']/counts[edge+'_total'].where(counts[edge+'_total']>0) for edge in ['left','right']})
    usage=usage.loc[qualified].reset_index().merge(meta[['sample_acc','group']],on='sample_acc')
    grouped=usage.groupby(['event','group'])[['left','right']].agg(['min','max','mean'])
    w,k,a=[grouped.xs(label,level='group') for label in ['WT','EzhDKO','addback']]
    selection=[]
    for edge in ['left','right']:
        delta=k[edge]['mean']-w[edge]['mean']
        up=(delta>=15)&(k[edge]['min']>np.maximum(w[edge]['max'],a[edge]['max']))
        down=(delta<=-15)&(k[edge]['max']<np.minimum(w[edge]['min'],a[edge]['min']))
        selection.append(pd.Series(np.where(up,1,np.where(down,-1,0)),index=w.index).where((a[edge]['mean']-w[edge]['mean']).abs()<=5,0))
    hits=(selection[0]*selection[1]==1)
    original=pd.read_table(root/'fn1_all_cassette_screen.tsv').set_index('event')
    pd.testing.assert_series_equal(hits.sort_index(),original.returned.sort_index(),check_names=False)
    print('Rescue',len(hits),'eligible, hits',panel.loc[hits[hits].index].gene.tolist())

def verify_rbfox(counts,panel,runs):
    fields=['left','right']
    fractions=pd.DataFrame({s:100*counts[s+'_inc']/counts[s+'_total'].where(counts[s+'_total']>0) for s in fields})
    runs=runs.assign(group=runs.sample_title.str.split('_').str[0])
    usage=fractions.reset_index().merge(runs[['sample_acc','group']],on='sample_acc',validate='many_to_one')
    means=usage.groupby(['event','group'])[fields].mean().unstack()
    depth=counts[['left_total','right_total']].min(axis=1).groupby('event').min()
    good=means.loc[depth>=20]
    contrasts=np.stack([(good[side,hp]-good[side,ctrl]).to_numpy() for side in fields
                        for hp in ['shFox2-1','shFox2-2'] for ctrl in ['shLuc','shGFP']])
    rank=pd.Series(np.maximum(contrasts.min(axis=0),-contrasts.max(axis=0)),index=good.index)
    original=pd.read_table(root/'fn1_all_cassette_rbfox_full_rank.tsv').query('depth>=20').set_index('event')
    pd.testing.assert_series_equal(rank.sort_index(),original.joint.sort_index(),check_names=False)
    print('RBFOX2',len(rank),'eligible, top genes',panel.loc[rank.nlargest(2).index].gene.tolist())

def run():
    manifest=[]
    for study,file,verify in [('SRP117246','fn1_all_cassette_counts.tsv.gz',verify_rescue),
                              ('SRP036863','fn1_all_cassette_rbfox_full_counts.tsv.gz',verify_rbfox)]:
        counts,panel,runs,records=reconstruct(study,file)
        verify(counts,panel,runs)
        manifest.extend(records)
    record=pd.DataFrame(manifest)
    path=root/'fn1_all_cassette_recount3_inputs.tsv'
    if path.exists():
        pd.testing.assert_frame_equal(pd.read_table(path),record)
    else:
        record.to_csv(path,sep='\t',index=False)
if __name__=='__main__':run()
