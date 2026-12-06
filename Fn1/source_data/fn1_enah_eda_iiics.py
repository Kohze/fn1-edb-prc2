"""Phase EDA and the three IIICS acceptors on raw-sequence-verified mouse Fn1 molecules."""
from pathlib import Path
import re
import pandas as pd
root=Path(__file__).resolve().parent
offset=71597000
ref=(root/"fn1_enah_eda_iiics_mm10.txt").read_text().strip()
def probe(gap):
    a,b=gap
    return ref[a-offset-12:a-offset]+ref[b-offset:b-offset+12]
v={f"V{length}":[(71597387+length*3,71598373)] for length in (0,95,120)}
eda={"EDA+": [(71602497,71603659),(71603929,71604969)], "EDA-":[(71602497,71604969)]}
annot=pd.read_table(root/"fn1_enah_gene_exons.tsv")
assert set(annot.loc[annot.start.eq(71597280),"end"])=={g[0][0] for g in v.values()}
rows=[]
for day in (4,10):
    raw=pd.read_table(root/f"fn1_enah_p{day}_raw_reads.tsv.gz")
    aln=pd.read_table(root/f"fn1_enah_p{day}_phase_reads.tsv.gz")
    data=aln.merge(raw,left_on=["read","platform"],right_on=["read","bam"],validate="one_to_one")
    assert len(data)==len(aln)
    for r in data.itertuples():
        pos=r.start
        gaps=set()
        for length,op in re.findall(r"(\d+)([MIDNSHP=X])",r.cigar):
            length=int(length)
            if op=="N":gaps.add((pos,pos+length))
            if op in "MDN=X":pos+=length
        alleles=[[k for k,edges in choices.items() if set(edges)<=gaps] for choices in (v,eda)]
        if any(len(x)!=1 for x in alleles):continue
        vs,es=[x[0] for x in alleles]
        words=[probe(x) for x in v[vs]+eda[es]]
        verified=False
        for seq in [r.raw_sequence,r.raw_sequence.translate(str.maketrans("ACGT","TGCA"))[::-1]]:
            loc=[seq.find(w) for w in words]
            if min(loc)>=0 and all(seq.count(w)==1 for w in words) and loc==sorted(loc):verified=True
        rows.append([day,r.tissue,r.read,vs,es,verified])
out=pd.DataFrame(rows,columns="day biosample read IIICS EDA raw_verified".split())
out.to_csv(root/"fn1_enah_eda_iiics_reads.tsv.gz",sep="\t",index=False)
print(out.groupby(["day","raw_verified"]).size())
print(pd.crosstab([out[out.raw_verified].day,out[out.raw_verified].biosample,out[out.raw_verified].EDA],out[out.raw_verified].IIICS))

# Compare V120 with V0 as in the published contrast. Conditioning retains
# a separate 2x2 margin for each library; V95 is reported above but excluded here.
from scipy.stats import nchypergeom_fisher
from scipy.optimize import brentq
import numpy as np
stats=[]
for day,g in out.groupby("day"):
    for method,s in [("alignment",g),("raw and alignment",g[g.raw_verified])]:
        tables=[]
        for _,lib in s.groupby("biosample"):
            table=pd.crosstab(lib.EDA,lib.IIICS).reindex(index=["EDA+","EDA-"],columns=["V120","V0"],fill_value=0)
            tables.append(table.to_numpy().ravel())
        def dist(theta):
            prob=np.array([1.])
            observed=0
            for a,b,c,d in tables:
                low=max(0,a-d)
                x=np.arange(low,min(a+b,a+c)+1)
                pmf=nchypergeom_fisher.pmf(x,a+b+c+d,a+b,a+c,np.exp(theta))
                prob=np.convolve(prob,pmf)
                observed+=a-low
            return prob,observed
        def tail(theta,upper):
            p,k=dist(theta)
            return p[k:].sum() if upper else p[:k+1].sum()
        p,k=dist(0)
        lower=0 if k==0 else np.exp(brentq(lambda z:tail(z,True)-.025,-20,20))
        upper=np.inf if k==len(p)-1 else np.exp(brentq(lambda z:tail(z,False)-.025,-20,20))
        stats.append([day,method,*np.sum(tables,axis=0),lower,upper])
stats=pd.DataFrame(stats,columns="day evidence EDAplus_V120 EDAplus_V0 EDAminus_V120 EDAminus_V0 conditional_OR_lower conditional_OR_upper".split())
stats.to_csv(root/"fn1_enah_eda_iiics_contrasts.tsv",sep="\t",index=False)
assert not out.assign(zmw=out.read.str.split("/").str[:2].str.join("/")).duplicated(["biosample","zmw"]).any()
print(stats.to_string(index=False))
