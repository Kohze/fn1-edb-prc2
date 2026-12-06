"""Visualize threshold sensitivity and regulator/exon divergence across PRC2 genotypes."""
from revision_figures import *
def main():
    grid=read('fn1_all_cassette_grid_hits.tsv')
    fig,ax=plt.subplots(3,2,figsize=(7.1,7.0),layout='constrained')
    a,b,c,d,eplot,fplot=ax.flat
    title(a,'a','Recovery across 48 threshold sets')
    h=grid.groupby('gene').size().sort_values()
    a.barh(h.index,h,color=['#a4a8aa','#a4a8aa',RUST,TEAL]);a.set_xlim(0,49);a.set_xlabel('Threshold sets admitting the exon')
    for i,v in enumerate(h):a.text(v+.7,i,str(v),va='center',fontsize=7)
    e=read('fn1_all_cassette_grid_external.tsv').query("study=='SRP187461'").copy()
    e['usage']=e[['left','right']].mean(axis=1)
    reg=read('fn1_all_cassette_grid_regulators.tsv')
    x=e.pivot(index=['group','sample_acc'],columns='gene',values='usage').reset_index()
    title(b,'b','Splice response across genotypes')
    colors={'WT':GRAY,'Suz12KO':RUST,'P213JAEKO':TEAL}
    labels={'WT':'WT','Suz12KO':'Suz12 KO','P213JAEKO':'Six-subunit KO'}
    for g,v in x.groupby('group'):
        b.scatter(v.Fn1,v.Enah,s=9,color=colors.get(g,'#b8b8b8'),alpha=.45)
        b.scatter(v.Fn1.mean(),v.Enah.mean(),s=35,color=colors.get(g,'#b8b8b8'),edgecolor='white',linewidth=.5,label=labels.get(g))
    b.set(xlabel='Fn1 EDB usage (%)',ylabel='Enah 11a usage (%)');b.legend(frameon=False,fontsize=6)
    for axis,letter,gene,regulator in [(c,'c','Fn1','Rbfox2'),(d,'d','Enah','Esrp1')]:
        v=e[e.gene==gene].merge(reg[reg.gene==regulator][['sample_acc','normalized']],on='sample_acc',validate='one_to_one')
        v.normalized/=v[v.group=='WT'].normalized.mean()
        ag=v.groupby('group')[['normalized','usage']].mean()
        title(axis,letter,regulator+' expression and '+gene+' splicing')
        for g,r in ag.iterrows():
            axis.scatter(r.normalized,r.usage,s=32,color=colors.get(g,'#b8b8b8'),edgecolor='white',linewidth=.5)
        axis.set(xlabel=regulator+' RNA relative to WT',ylabel=gene+' exon usage (%)')
        rho=ag.corr(method='spearman').iloc[0,1]
        axis.text(.04 if gene=='Fn1' else .96,.94,f'Spearman r = {rho:.2f}',transform=axis.transAxes,ha='left' if gene=='Fn1' else 'right',va='top',fontsize=7)
    profiles=read('fn1_all_cassette_grid_clip_profiles.tsv.gz')
    exons=read('fn1_all_cassette_grid_clip_sites.tsv').query('returned').set_index('gene')
    blocks=read('fn1_enah_chromatin_clip_blocks.tsv')
    clusters=read('fn1_all_cassette_grid_clip_focal.tsv')
    for axis,letter,gene in [(eplot,'e','Fn1'),(fplot,'f','Enah')]:
        exon=exons.loc[gene];length=exon.end_mm9-exon.start_mm9
        title(axis,letter,'RBFOX2 crosslinks near '+gene)
        data=profiles[profiles.gene==gene].copy()
        data['bin']=data.relative//25*25
        for track,col in [('FHFOX2',TEAL),('UntagFOX2',GRAY)]:
            v=data[data.track==track].groupby('bin').value.sum()
            axis.step(v.index,v,where='post',color=col,lw=.8,label='Tagged' if track=='FHFOX2' else 'Untagged')
        axis.axvspan(0,length,color='#edcd83',alpha=.47,zorder=0)
        ymax=axis.get_ylim()[1];axis.set_ylim(0,ymax*1.32)
        for peak in clusters[clusters.gene==gene].itertuples():
            l,r=exon.end_mm9-peak.end,exon.end_mm9-peak.start
            if r < -1200 or l > length+1200:continue
            axis.plot([l,r],[ymax*1.06]*2,color=RUST,lw=2,solid_capstyle='butt')
        block=blocks[blocks.gene.eq(gene)].nlargest(1,'histone').iloc[0]
        right=exon.end_mm9-block.start_mm9
        axis.plot([right-500,right],[ymax*1.20]*2,color='#744385',lw=3,solid_capstyle='butt')
        axis.set(xlim=(-1200,length+1200),xlabel='Bases from exon start along RNA',ylabel='Signal per 25 bases')
        axis.legend(frameon=False,fontsize=6,ncol=2,loc='upper right',bbox_to_anchor=(1,.94))
    save(fig,'Fn1',9)
if __name__=='__main__':main()
