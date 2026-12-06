from revision_figures import *
def main():
    s=read('fn1_all_cassette_screen.tsv')
    sel=s[s.returned].copy()
    source=read('fn1_all_cassette_counts.tsv.gz')
    source=source[source.event.isin(sel.event)].merge(pd.read_table((R if R.name=='source_data' else R.parent)/'prc2_SRP117246_manifest.tsv')[['rail_id','group']],on='rail_id',validate='many_to_one')
    for side in ['left','right']:source[side]=100*source[side+'_inc']/source[side+'_total']
    external=read('fn1_enah_external.tsv')
    z=pd.concat([source,external],ignore_index=True)
    fig,axes=plt.subplots(3,2,figsize=(7,7.05),layout='constrained')
    a,b,c,d,e,f=axes.flat
    title(a,'a','Effects across eligible cassettes')
    loss=(s.left_ko+s.right_ko-s.left_wt-s.right_wt)/2
    residual=(s.left_addback+s.right_addback-s.left_wt-s.right_wt)/2
    a.scatter(loss,residual,s=6,alpha=.27,color='#777777',rasterized=False)
    for name,color in [('Fn1',TEAL),('Enah',RUST)]:
        mask=s.returned&s.gene.eq(name)
        a.scatter(loss[mask],residual[mask],s=24,color=color)
        a.annotate(name,(loss[mask].iloc[0],residual[mask].iloc[0]),xytext=(0,8),textcoords='offset points',ha='center',color=color)
    a.axhline(0,color='.55',ls=':',lw=.7)
    a.set(xlabel='DKO minus WT usage (pp)',ylabel='Addback minus WT usage (pp)')
    title(b,'b','Whole-library label permutations')
    null=read('fn1_all_cassette_permutations.tsv')['all'].value_counts().sort_index()
    b.bar(null.index,null.values,color=[RUST if i>=2 else '0.55' for i in null.index])
    b.set(xlabel='Number of qualifying cassettes',ylabel='Label assignments',yscale='log',xticks=null.index)
    for i,n in null.items():b.text(i,n*1.12,str(n),ha='center',fontsize=7)
    b.set_ylim(.8,null.max()*2)
    for ax,letter,study,groups,labels in [(c,'c','SRP117246',['WT','EzhDKO','addback'],['WT','DKO','Addback']),(d,'d','SRP187461',['WT','Suz12KO'],['WT','Suz12 KO'])]:
        title(ax,letter,'EZH2 reconstitution' if ax is c else 'Independent core-subunit loss')
        for j,(gene,col) in enumerate([('Enah',RUST),('Fn1',TEAL)]):
            full=z[(z.study==study)&(z.gene==gene)].copy()
            full['usage']=(full.left+full.right)/2
            means=[]
            for i,grp in enumerate(groups):
                sub=full[full.group==grp].sort_values('sample_acc')
                ax.scatter(i+np.linspace(-.065,.065,len(sub)),sub.usage,facecolors='none',edgecolors=col,s=15)
                means.append(sub.usage.mean())
            ax.plot(range(len(groups)),means,'o-',color=col,ms=3,lw=.9,label=gene)
        ax.set(ylim=(-3,103),xticks=range(len(groups)),xticklabels=labels,ylabel='Boundary-average usage (%)')
        ax.legend(frameon=False,fontsize=7,loc='center right')
    precision=read('fn1_all_cassette_recovery_precision.tsv')
    title(e,'e','Knockout and reversal')
    title(f,'f','Precision of return to wild type')
    f.axvspan(-5,5,color='#dfede9',zorder=0)
    for ax in [e,f]:
        ax.axvline(0,color='.45',lw=.75,ls=':')
        ax.set(yticks=range(4),yticklabels=['Fn1 left','Fn1 right','Enah left','Enah right'],ylim=(3.6,-.6))
    for i,(gene,side) in enumerate([('Fn1','left'),('Fn1','right'),('Enah','left'),('Enah','right')]):
        group=precision[(precision.gene==gene)&(precision.boundary==side)]
        for row in group.itertuples():
            residual=row.start=='WT' and row.end=='addback'
            knockout=row.end=='EzhDKO'
            ax=f if residual else e
            y=i if residual else i+(-.13 if knockout else .13)
            color=TEAL if gene=='Fn1' else RUST
            ax.plot([row.lower90,row.upper90],[y,y],color=color,lw=1)
            ax.plot(row.mean_difference,y,'o',color=color,mfc='white' if knockout else color,ms=4)
    e.set_xlabel('Change in exon usage (points)')
    f.set(xlabel='Addback minus wild type (points)',xlim=(-9,9),xticks=[-8,-5,0,5,8])
    save(fig,'Fn1',7)
if __name__=='__main__':main()
