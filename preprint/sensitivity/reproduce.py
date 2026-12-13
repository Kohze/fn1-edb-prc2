from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from itertools import combinations,product
a=Path(__file__).resolve().parent/'inputs'
out=a.parent/'results'
out.mkdir(exist_ok=True)
def read(p):return pd.read_table(a/p)
def save(x,f):x.to_csv(out/(f+'.tsv'),sep='\t',index=False)
f=a
b=read(f/'fn1_raw_junction_counts.tsv').query('exon=="Fn1 EDB"').pivot(index=['group','run'],columns='junction',values='exact_reads').reset_index().rename(columns={'left inclusion':'left','right inclusion':'right'})
w=read(f/'external_junctions.tsv').query('arm in ["mock","aux","wash"]').rename(columns={'arm':'group','EDB_left':'left','EDB_right':'right','EDB_skip':'skip'})
g=pd.concat([b,w[b.columns]],ignore_index=True)
for name in ['left','right']:g[name+'_pct']=100*g[name]/(g[name]+g.skip)
g['avg']=(g.left_pct+g.right_pct)/2;save(g,'06_runs')
r=[]
for study,labels in [('EZH2',['WT','EzhDKO','addback']),('SUZ12',['mock','aux','wash'])]:
 for col in ['avg','left_pct','right_pct']:
    x=[g.loc[g.group==lab,col].values for lab in labels]
    rec=lambda a,b,c:100*(c-b)/(a-b)
    v=[rec(*[np.delete(a,i).mean() for a,i in zip(x,h)]) for h in product(range(3),repeat=3)]
    means=[a.mean() for a in x];r.append([study,col,*means,rec(*means),min(v),max(v)])
z=pd.DataFrame(r,columns='experiment method start loss recovery fraction low high'.split())
save(z,'06_fn1');print(z.round(2))

from itertools import product
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
teal='#00756F';coral='#B34B21';navy='#16324A';gray='#627484';light='#DDE6EB';plum='#75478A'
mpl.rcParams.update({'pdf.fonttype':42,'svg.fonttype':'none','font.family':'Arial','font.size':8.6,'text.color':navy,'xtick.color':navy,'ytick.color':navy,'axes.labelcolor':navy,'axes.edgecolor':gray,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.6,'xtick.major.size':2,'ytick.major.size':2,'lines.linewidth':1.45,'legend.frameon':False,'legend.fontsize':8,'legend.handlelength':1.35,'legend.handletextpad':.45,'legend.columnspacing':1.2})
figs=out
def file(s):return read(out/(s+'.tsv'))
def start(titles,rects=None):
 global fig,axes
 fig=plt.figure(figsize=(7.1,3.16))
 rects=rects or [[.085,.2,.37,.57],[.59,.2,.37,.57]]
 axes=[fig.add_axes(r) for r in rects]
 for j,(ax,t) in enumerate(zip(axes,titles)):
    x=.012 if not j else rects[j-1][0]+rects[j-1][2]+.042
    fig.text(x,.923,chr(j+97),weight='bold',size=12,color=teal)
    fig.text(x+.031,.923,t,weight='bold',size=9.6)
    ax.set_axisbelow(True);ax.grid(axis='y',color=light,lw=.5)
 return axes
def sub(ax,label,**kw):
 ax.text(0,1.103,label,size=8.1,transform=ax.transAxes,color=gray,**kw)
def end(i):
 for ext in ['pdf','svg']:fig.savefig(figs/(str(i).zfill(2)+'.'+ext))
 fig.savefig(out/(str(i)+'.png'),dpi=122);plt.close(fig)
def horiz(ax):
 ax.grid(False);ax.grid(axis='x',color=light,lw=.5);ax.spines['left'].set_visible(False);ax.tick_params(axis='y',length=0)
def dots(ax,x,y,c=teal,**kw):ax.scatter(x,y,c=c,edgecolors='white',linewidths=.55,zorder=4,**kw)
def band(ax,vals,y,col):
 ax.plot([min(vals),max(vals)],[y,y],color=col,lw=1)
 dots(ax,vals,np.repeat(y,len(vals)),col,s=15)
a1,a2=start(['Fn1 EDB inclusion per library','How much of the loss was recovered?'],[[.074,.22,.355,.55],[.646,.22,.318,.55]])
v=file('06_runs');sub(a1,'Mean across two junction boundaries (%)')
sub(a2,'Recovery and omission range (%)')
for j,(groups,c,sym,lab) in enumerate([(['WT','EzhDKO','addback'],teal,'o','EZH2 addback'),(['mock','aux','wash'],coral,'s','SUZ12 washout')]):
 means=[]
 for i,grp in enumerate(groups):
    y=v[v.group==grp].avg; means.append(y.mean())
    dots(a1,np.arange(3)*.07-.07+i,y,c,marker=sym,s=24)
 a1.plot(range(3),means,c=c,label=lab)
a1.set(xticks=[0,1,2],xticklabels=['Baseline','Loss','Endpoint'],ylim=(0,125),yticks=[0,25,50,75,100],xlim=(-.28,2.28))
a1.legend(ncol=2,loc='upper center',borderaxespad=.12,columnspacing=.6,fontsize=7.6)
horiz(a2);a2.axvline(100,lw=.75,color=gray,ls='--')
for i,r in file('06_fn1').iterrows():
 y=5-i-(i>=3)*.55;c=teal if i<3 else coral
 a2.plot([r.low,r.high],[y,y],color=c)
 dots(a2,r.fraction,y,c,marker='D' if i%3==0 else 'o',s=27)
 if i%3==0:a2.text(r.low-4 if not i else r.high+5,y,f'{r.fraction:.1f}%',ha='right' if not i else 'left',va='center',color=c,weight='bold')
a2.set(xlim=(0,116),xticks=[0,25,50,75,100],yticks=[5,4,3,1.45,.45,-.55],yticklabels=['EZH2 mean','Left','Right','SUZ12 mean','Left','Right'],ylim=(-1.1,5.55))
end(6)
