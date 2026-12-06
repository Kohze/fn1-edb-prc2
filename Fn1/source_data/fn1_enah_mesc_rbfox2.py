from fn1_screen import HERE, count_study
import pandas as pd
def main():
    s=pd.read_table(HERE/'fn1_all_cassette_screen.tsv').query('returned')
    panel=pd.read_table(HERE/'annotated_events.tsv.gz')
    f=HERE/'fn1_enah_mesc_rbfox2_counts.tsv'
    if not f.exists():count_study('SRP036863',panel[panel.event.isin(s.event)]).to_csv(f,sep='\t',index=False)
    d=pd.read_table(f);d=d[d.sample_title.str.endswith('_RNAseq')]
    c=['left_inc','left_total','right_inc','right_total','left_skip','right_skip']
    d=d.groupby(['sample_title','sample_acc','event','gene'],as_index=False)[c].sum()
    d['group']=d.sample_title.str.split('_').str[0]
    assert len(d)==16 and d.groupby(['group','gene']).size().eq(2).all() and d[['left_total','right_total']].min().min()>=20
    for side in ['left','right']:d[side]=100*d[side+'_inc']/d[side+'_total']
    d['usage']=(d.left+d.right)/2
    d.to_csv(HERE/'fn1_enah_mesc_rbfox2.tsv',sep='\t',index=False)
    print(d.groupby(['group','gene']).usage.mean())
if __name__=='__main__':main()
