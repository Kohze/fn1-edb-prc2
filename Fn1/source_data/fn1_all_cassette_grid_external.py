"""Retest every exon admitted by any sensitivity cutoff in independent PRC2 series."""
from pathlib import Path
import pandas as pd
from fn1_all_cassette_external_panel_extract import count_study
R=Path(__file__).resolve().parent
def run():
    hits=pd.read_table(R/'fn1_all_cassette_grid_hits.tsv')
    panel=pd.read_table(R/'fn1_all_cassette_screen.tsv').query('event in @hits.event')
    results=[]
    for study in ['SRP187461','SRP151926']:
        d=count_study(study,panel)
        if study=='SRP187461':
            m=pd.read_table(R/'prc2_SRP187461_manifest.tsv')
            d=d.merge(m[['group','rail_id']],on='rail_id',validate='many_to_one')
        else:
            d['group']=d.sample_title.str.extract('(WT_SMARTSeq|Ezh1KO_Ezh2KO|Ezh1KO_EZh2Y726D)',expand=False).map({'WT_SMARTSeq':'WT','Ezh1KO_Ezh2KO':'DKO','Ezh1KO_EZh2Y726D':'Y726D'})
        d=d.dropna(subset=['group'])
        fields=[s+'_'+i for s in ['left','right'] for i in ['inc','total','skip']]
        z=d.groupby(['gene','event','sample_acc','group'])[fields].sum().reset_index()
        for side in ['left','right']:z[side]=100*z[side+'_inc']/z[side+'_total']
        z['study']=study;results.append(z)
    out=pd.concat(results,ignore_index=True);out.to_csv(R/'fn1_all_cassette_grid_external.tsv',sep='\t',index=False)
    print(out.groupby(['study','group','gene'])[['left','right','left_total','right_total']].mean().round(1))
if __name__=='__main__':run()
