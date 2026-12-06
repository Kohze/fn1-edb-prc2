"""Retain both exons in the same library to assess differential recovery within Fn1."""
from itertools import combinations
from revision_figures import *
def main():
    raw=pd.read_table(P/'Fn1/source_data/fn1_edab_enzyme_junctions.tsv')
    raw['group']=raw.sample_title.str.extract('(Ezh1WT_Ezh2WT|Ezh1KO_Ezh2KO|Ezh2rescue|WT_SMARTSeq|Ezh1KO_EZh2Y726D)',expand=False)
    mapping={'Ezh1WT_Ezh2WT':'WT','WT_SMARTSeq':'WT','Ezh1KO_Ezh2KO':'DKO','Ezh2rescue':'Addback','Ezh1KO_EZh2Y726D':'Y726D'}
    raw=raw.dropna(subset=['group']).copy();raw['group']=raw.group.map(mapping)
    raw['usage']=raw[['left_pct','right_pct']].mean(axis=1)
    w=raw.pivot(index=['study','sample_acc','group'],columns='exon',values='usage').reset_index()
    w['difference']=w.EDB-w.EDA
    w.to_csv(P/'Fn1/figure_6_source.tsv',sep='\t',index=False)
    fig,axes=plt.subplots(2,2,figsize=(6.8,4.9),layout='constrained')
    res=[]
    for j,(study,g) in enumerate(sorted(w.groupby('study'),key=lambda pair:-len(pair[1]))):
        ax,bot=axes[:,j]
        groups=['WT','DKO','Addback' if 'Addback' in set(g.group) else 'Y726D']
        for k,group in enumerate(groups):
            sub=g[g.group==group]
            for i,r in enumerate(sub.itertuples()):
                x=k+(i-(len(sub)-1)/2)*.08
                ax.plot([x-.13,x+.13],[r.EDA,r.EDB],color='0.7',lw=.8)
                ax.scatter([x-.13,x+.13],[r.EDA,r.EDB],s=13,color=[RUST,TEAL],zorder=3)
                bot.plot(x,r.difference,'o',color=GRAY,ms=4)
            bot.plot([k-.22,k+.22],[sub.difference.mean()]*2,color='black',lw=1)
        for group in ['WT',groups[-1]]:
            a=g.loc[g.group==group,'difference'].values;b=g.loc[g.group=='DKO','difference'].values
            change=a.mean()-b.mean()
            vals=np.r_[a,b];null=[]
            for ids in combinations(range(len(vals)),len(a)):
                m=np.zeros(len(vals),bool);m[list(ids)]=True
                null.append(vals[m].mean()-vals[~m].mean())
            res.append(dict(study=study,group=group,relative_to='DKO',difference_pp=change,permutations=len(null),two_sided_p=np.mean(np.abs(null)>=abs(change)-1e-8)))
        for plot in [ax,bot]:plot.set(xticks=range(3),xticklabels=groups,xlim=(-.48,2.48))
        title(ax,'ab'[j],'EDB and EDA in '+study);title(bot,'cd'[j],'Within-library exon difference')
        ax.set(ylabel='Boundary-average usage (%)',ylim=(0,103))
        bot.set(ylabel='EDB − EDA (pp)');bot.axhline(0,color='.6',lw=.7,ls=':')
        ax.legend(handles=[Line2D([],[],marker='o',ls='',color=col,label=l) for l,col in [('EDA',RUST),('EDB',TEAL)]],frameon=False,fontsize=7)
    pd.DataFrame(res).to_csv(P/'Fn1/figure_6_contrasts.tsv',sep='\t',index=False)
    save(fig,'Fn1',6)
if __name__=='__main__':main()

