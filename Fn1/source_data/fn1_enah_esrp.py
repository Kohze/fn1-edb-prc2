from fn1_screen import HERE, count_study
import pandas as pd
def main():
    panel=pd.read_table(HERE/'annotated_events.tsv.gz')
    hit=pd.read_table(HERE/'fn1_all_cassette_screen.tsv').query('returned').event
    d=count_study('SRP051370',panel[panel.event.isin(hit)])
    d['group']=d.sample_title.str.split(',').str[0]
    assert not d.duplicated(['event','sample_acc']).any()
    for side in ['left','right']:d[side]=100*d[side+'_inc']/d[side+'_total'].where(d[side+'_total']>0)
    d['usage']=(d.left+d.right)/2
    d['depth']=d[['left_total','right_total']].min(axis=1)
    d.to_csv(HERE/'fn1_enah_esrp.tsv',sep='\t',index=False)
    print(d.groupby(['group','gene']).agg(n=('sample_acc','nunique'),usage=('usage','mean'),min_depth=('depth','min')))
if __name__=='__main__':main()
