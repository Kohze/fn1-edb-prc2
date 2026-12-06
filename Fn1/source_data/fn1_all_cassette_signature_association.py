from fn1_all_cassette_signature import read,root
from fn1_all_cassette_transfer import within
import pandas as pd
def run():
    score=read('fn1_all_cassette_signature_scores.tsv').query("panel=='all' and threshold==10").copy()
    expr=read('fn1_all_cassette_transfer_samples.tsv').query("regulator=='Rbfox2'")
    rows=[]
    for study,g in score[score.study!='depletion'].groupby('study'):
        z=g.merge(expr[['sample_acc','normalized','rep']],on='sample_acc',validate='one_to_one').rename(columns={'score':'psi'})
        assert len(z)==len(g) and z.groupby('group').size().eq(3).all()
        w,p=within(z)
        avg=z.groupby('group')[['psi','normalized']].mean()
        r=z.groupby('group')[['psi','normalized']].rank()
        adj=r-r.groupby(z.rep).transform('mean')
        rows.append(dict(study=study,ngroups=len(avg),between=avg.psi.corr(avg.normalized,method='spearman'),within=w,exact_p=p,replicate_adjusted=adj.psi.corr(adj.normalized)))
    out=pd.DataFrame(rows)
    out.to_csv(root/'fn1_all_cassette_signature_association.tsv',sep='\t',index=False)
    print(out)
if __name__=='__main__':run()
