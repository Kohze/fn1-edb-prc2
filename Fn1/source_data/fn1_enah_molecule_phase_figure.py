"""Call EDA and EDB on each alignment by splice gaps and sequence at each diagnostic join."""
from pathlib import Path
import re
import requests
import pandas as pd
import numpy as np
from scipy.stats import fisher_exact
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
import argparse
parser=argparse.ArgumentParser()
parser.add_argument("--day",type=int,choices=[4,10],default=4)
day=parser.parse_args().day
stem="fn1_enah_molecule_phase" if day==4 else "fn1_enah_molecule_phase_p10"
start,end=71602450,71615400
ref=root/"fn1_enah_molecule_phase_mm10.txt"
if not ref.exists():
    r=requests.get("https://api.genome.ucsc.edu/getData/sequence",params=dict(genome="mm10",chrom="chr1",start=start,end=end),timeout=45)
    r.raise_for_status()
    seq=r.json()["dna"].upper()
    assert len(seq)==end-start
    ref.write_text(seq)
seq=ref.read_text().strip()
sites={"EDA":(71602497,71603659,71603929,71604969),"EDB":(71612650,71613762,71614035,71615359)}
def call(row,anchor):
    ops=re.findall(r"(\d+)([MIDNSHP=X])",row.cigar)
    refpos,q=row.start,0
    introns={}
    for i,(length,op) in enumerate(ops):
        n=int(length)
        if op=="N":
            before=int(ops[i-1][0]) if i and ops[i-1][1] in "M=X" else 0
            after=int(ops[i+1][0]) if i+1<len(ops) and ops[i+1][1] in "M=X" else 0
            introns[(refpos,refpos+n)]=(q,min(before,after))
        if op in "MDN=X":refpos+=n
        if op in "MIS=X":q+=n
    assert q==len(row.sequence)
    routes=[]
    for left,a,b,right in sites.values():
        hits=[]
        for label,gaps in [("include",[(left,a),(b,right)]),("skip",[(left,right)])]:
            for u,v in gaps:
                if (u,v) not in introns:break
                pos,span=introns[(u,v)]
                if anchor and (span<anchor or row.sequence[pos-anchor:pos+anchor]!=seq[u-start-anchor:u-start]+seq[v-start:v-start+anchor]):break
            else:hits.append(label)
        assert len(hits)<=1
        routes.append(hits[0] if hits else "unresolved")
    return routes

frames=[]
datasets=[(f"fn1_enah_p{day}_phase_reads","ENCODE")]
if day==4:
    datasets.append(("fn1_enah_cls_phase_reads","CLS"))
for name,kind in datasets:
    f=pd.read_table(root/(name+".tsv.gz"))
    assert not f.duplicated(["platform","tissue","read"]).any()
    f["dataset"]=kind
    frames.append(f)
data=pd.concat(frames,ignore_index=True)
rows=[]
for row in data.itertuples():
    for anchor in (0,8,12,16):
        rows.append((row.dataset,row.tissue,row.platform,row.read,anchor,*call(row,anchor)))
calls=pd.DataFrame(rows,columns=["dataset","preparation","alignment","read","anchor","EDA","EDB"])
calls.to_csv(root/(stem+"_calls.tsv.gz"),sep="\t",index=False)
results=[]
for (kind,prep,platform,anchor),g in calls.groupby(["dataset","preparation","alignment","anchor"]):
    mat=pd.crosstab(g.EDA,g.EDB).reindex(index=["include","skip"],columns=["include","skip"],fill_value=0)
    ii,ix,xi,xx=mat.to_numpy().ravel()
    n=mat.to_numpy().sum()
    delta=(ii/n-mat.iloc[0].sum()*mat.iloc[:,0].sum()/n**2)*100 if n else np.nan
    results.append((kind,prep,platform,anchor,len(g),ii,ix,xi,xx,n,delta,fisher_exact(mat).pvalue))
out=pd.DataFrame(results,columns=["dataset","preparation","alignment","anchor","overlapping","both_include","EDA_only","EDB_only","both_skip","resolved","excess_both_points","fisher_p"])
out.to_csv(root/(stem+"_summary.tsv"),sep="\t",index=False)
print(out.query("anchor in (0,12)").to_string(index=False))

# Direct search of original read sequences. Canonical words must occur once,
# in genomic order on a single strand, for a joint call.
original=pd.read_table(root/f"fn1_enah_p{day}_raw_reads.tsv.gz")
lookup=data.query("dataset=='ENCODE'")[["read","platform","tissue"]]
original=original.merge(lookup,left_on=["read","bam"],right_on=["read","platform"],validate="one_to_one")
rc=str.maketrans("ACGT","TGCA")
raw_calls=[]
for anchor in (8,12,16):
    words={}
    for site,(l,a,b,r) in sites.items():
        def word(u,v):
            return seq[u-start-anchor:u-start]+seq[v-start:v-start+anchor]
        words[site]={"include":[word(l,a),word(b,r)],"skip":[word(l,r)]}
    for row in original.itertuples():
        matches=[]
        for oriented in [row.raw_sequence,row.raw_sequence.translate(rc)[::-1]]:
            for A in ("include","skip"):
                for B in ("include","skip"):
                    ws=words["EDA"][A]+words["EDB"][B]
                    pos=[oriented.find(w) for w in ws]
                    if min(pos)>=0 and all(oriented.count(w)==1 for w in ws) and all(j>=i+2*anchor for i,j in zip(pos,pos[1:])):
                        matches.append((A,B))
        if len(matches)==1:
            raw_calls.append((row.read,row.tissue,row.bam,anchor,*matches[0]))
rr=pd.DataFrame(raw_calls,columns=["read","preparation","alignment","anchor","raw_EDA","raw_EDB"])
rr.to_csv(root/(stem+"_raw_calls.tsv.gz"),sep="\t",index=False)
pairs=calls.query("dataset=='ENCODE' and anchor>0").merge(rr,how="left",validate="one_to_one",on=["read","preparation","alignment","anchor"])
pairs["align_resolved"]=pairs.EDA.ne("unresolved") & pairs.EDB.ne("unresolved")
pairs["raw_resolved"]=pairs.raw_EDA.notna()
pairs["agree"]=pairs.EDA.eq(pairs.raw_EDA)&pairs.EDB.eq(pairs.raw_EDB)
summary=pairs.groupby(["preparation","anchor"]).agg(alignment_calls=("align_resolved","sum"),raw_calls=("raw_resolved","sum"),agree=("agree","sum"))
print(summary)
summary.to_csv(root/(stem+"_raw_agreement.tsv"),sep="\t")
validated=pairs.query("anchor==12 and agree")
columns=["both included","EDA only","EDB only","both skipped"]
states={("include","include"):columns[0],("include","skip"):columns[1],("skip","include"):columns[2],("skip","skip"):columns[3]}
mat=validated.assign(form=[states[k] for k in zip(validated.EDA,validated.EDB)]).groupby(["preparation","form"]).size().unstack(fill_value=0).reindex(columns=columns,fill_value=0)
print(mat)
mat.to_csv(root/(stem+"_verified_counts.tsv"),sep="\t")
fig,(a,b)=plt.subplots(1,2,figsize=(8,3.8),layout="constrained")
colors=["#216d73","#a5613f","#7d638b","#a9b5b6"]
bottom=np.zeros(len(mat))
for label,color in zip(columns,colors):
    a.bar(np.arange(4),mat[label],bottom=bottom,color=color,label=label,width=.7)
    bottom+=mat[label]
a.set(ylabel="Sequence-confirmed reads",title="Cassette choices on the same read")
a.legend(frameon=False,fontsize=7)
rng=np.arange(4)
n=mat.sum(axis=1)
observed=mat["both included"]/n
expected=(mat["both included"]+mat["EDA only"])*(mat["both included"]+mat["EDB only"])/n**2
b.plot(rng,observed*100,"o",color="#216d73",label="Observed")
b.plot(rng,expected*100,"_",color="black",ms=13,label="Expected from marginals")
b.legend(frameon=False,fontsize=7)
b.set(ylabel="Both exons included (%)",title="Co-inclusion within specimen")
for ax,letter in zip((a,b),"ab"):
    ax.text(0,1.02,letter,transform=ax.transAxes,fontweight="bold")
    ax.set_xticks(rng,[v[-3:] for v in mat.index])
    ax.set_xlabel(f"P{day} gastrocnemius biosample")
    ax.spines[["top","right"]].set_visible(False)
for ext in ("svg","pdf"):
    if day==4:
        fig.savefig(root/(stem+"_figure."+ext))
# Among sequence-confirmed reads, quantify uncertainty in linkage separately by specimen.
from scipy.stats.contingency import odds_ratio
stats=[]
for prep,x in mat.iterrows():
    cells=x.to_numpy().reshape(2,2)
    result=odds_ratio(cells)
    ci=result.confidence_interval()
    stats.append([prep,int(n[prep]),100*observed[prep],100*expected[prep],result.statistic,ci.low,ci.high,fisher_exact(cells).pvalue])
link=pd.DataFrame(stats,columns=["biosample","n","co_inclusion_pct","marginal_product_pct","conditional_odds_ratio","read_ci_low","read_ci_high","fisher_p"])
link.to_csv(root/(stem+"_linkage.tsv"),sep="\t",index=False)
print(link.round(3).to_string(index=False))
# Match the number of required exact words between include and skip routes.
g=calls.query("dataset=='ENCODE' and anchor==12 and EDA!='unresolved' and EDB!='unresolved'").merge(original[["read","raw_sequence"]],validate="one_to_one")
balance=[]
for row in g.itertuples():
    for boundary in ["left","right"]:
        probes=[]
        for site in ("EDA","EDB"):
            l,a,b,r=sites[site]
            u,v=(l,r) if getattr(row,site)=="skip" else ((l,a) if boundary=="left" else (b,r))
            probes.append(seq[u-start-12:u-start]+seq[v-start:v-start+12])
        ok=False
        for oriented in [row.raw_sequence,row.raw_sequence.translate(rc)[::-1]]:
            if all(oriented.count(w)==1 for w in probes) and oriented.index(probes[0])+24<=oriented.index(probes[1]):
                ok=True
        balance.append([row.preparation,row.read,row.EDA,row.EDB,boundary,ok])
q=pd.DataFrame(balance,columns=["biosample","read","EDA","EDB","inclusion_boundary","verified"])
q.to_csv(root/(stem+"_balanced_probe.tsv.gz"),sep="\t",index=False)
print(q.groupby(["inclusion_boundary","EDA","EDB"]).verified.agg(["sum","count"]))
