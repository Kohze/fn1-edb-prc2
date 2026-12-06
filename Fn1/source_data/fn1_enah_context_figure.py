from revision_figures import *
def main():
    fig,axes=plt.subplots(3,2,figsize=(7.1,7.7),layout='constrained')
    a,b,c,d,e,f=axes.flat
    bins=read('fn1_enah_spatial_recovery_bins.tsv').query('radius==2000 and width==100')
    omitted=read('fn1_enah_spatial_omissions.tsv').query("radius==2000 and length==5 and scheme=='joined flanks' and addback_peak")
    for ax,gene,label,letter in [(a,'Fn1','Fn1 EDB','a'),(b,'Enah','Enah 11a','b')]:
        g=bins[bins.gene.eq(gene)].sort_values('offset')
        x=np.r_[g.offset.to_numpy(),2000]/1000
        peak=omitted[omitted.gene.eq(gene)].offset.item()/1000
        ax.axvspan(peak,peak+.5,color='#eed7a9',alpha=.6,zorder=0)
        ax.axvline(0,color='.45',lw=.8,ls=':')
        for key,text,col in [('WT','Wild type',GRAY),('KO','Double KO',RUST),('restored','Addback',TEAL)]:
            ax.stairs(g[key],x,color=col,label=text,lw=1.35)
        title(ax,letter,label+' chromatin')
        ax.set(xlim=(-2,2),ylim=(0,4.2),xlabel='Distance from cassette midpoint (kb)',ylabel='Coverage / million fly reads')
        ax.legend(frameon=False,fontsize=6,ncol=3,loc='upper left',handlelength=1.2)
    expr=read('fn1_enah_regulator_counts.tsv')
    for gene,col in [('Esrp1',RUST),('Rbfox2',TEAL)]:
        v=expr[expr.gene==gene].copy();v['ratio']=v.normalized/v[v.genotype=='WT'].normalized.mean()
        groups=['WT','Ezh1/Ezh2 dKO','EZH2 rescue']
        for j,k in enumerate(groups):
            sub=v[v.genotype==k];c.scatter(j+np.linspace(-.08,.08,len(sub)),sub.ratio,s=11,facecolors='none',edgecolors=col)
        c.plot(range(3),v.groupby('genotype').ratio.mean().loc[groups],color=col,marker='o',ms=3,label=gene)
    c.set_yscale('log',base=2);c.set(xticks=range(3),xticklabels=['WT','DKO','Addback'],ylabel='RNA relative to wild-type mean')
    title(c,'c','Regulator RNA in stem cells');c.legend(frameon=False,fontsize=7)
    for ax,file,groups,labels,letter,head in [(d,'fn1_enah_mesc_rbfox2.tsv',['shLuc','shGFP','shFox2-1','shFox2-2'],['shLuc','shGFP','shFox2-1','shFox2-2'],'d','Rbfox2 depletion in stem cells'),(e,'fn1_enah_esrp.tsv',['WT','KO','KH','DKO'],['+/+;+/+','−/−;+/+','−/−;+/−','−/−;−/−'],'e','Epidermal Esrp1;Esrp2 dosage')]:
        x=read(file)
        if 'condition' in x:x=x.rename(columns={'condition':'group'})
        for gene,col in [('Enah',RUST),('Fn1',TEAL)]:
            if ax==e and gene=='Fn1':continue
            v=x[x.gene==gene]
            for j,k in enumerate(groups):
                sub=v[v.group==k];ax.scatter(j+np.linspace(-.05,.05,len(sub)),sub.usage,s=13,facecolors='none',edgecolors=col)
            ax.plot(range(len(groups)),v.groupby('group').usage.mean().loc[groups],color=col,marker='o',ms=3,label=gene)
        ax.set(xticks=range(len(groups)),xticklabels=labels,ylabel='Cassette usage (%)',ylim=(-3,103));title(ax,letter,head);ax.legend(frameon=False,fontsize=7)
    m=read('fn1_enah_development_means.tsv')
    for tissue,marker,col in [('forebrain','o',TEAL),('hindbrain','s',GRAY),('midbrain','^','#6861a1'),('liver','D',RUST)]:
        v=m[m.tissue==tissue].set_index('order').reindex(range(8))
        f.plot(v.Fn1,v.Enah,color=col,marker=marker,ms=2.8,lw=.8,label=tissue.capitalize())
        first=v.dropna().iloc[0];f.scatter(first.Fn1,first.Enah,s=23,facecolors='white',edgecolors=col,marker=marker,zorder=3)
    f.set(xlabel='Fn1 EDB usage (%)',ylabel='Enah 11a usage (%)');title(f,'f','Developmental trajectories');f.legend(frameon=False,fontsize=6,ncol=2)
    save(fig,'Fn1',8)
if __name__=='__main__':main()
