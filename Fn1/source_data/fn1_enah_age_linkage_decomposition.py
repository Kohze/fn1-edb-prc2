"""Age-specific linkage and decomposition among mouse gastrocnemius reads spanning both Fn1 exons."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import nchypergeom_fisher

root = Path(__file__).resolve().parent
categories = ["both included", "EDA only", "EDB only", "both skipped"]
def conditional_interval(tables):
    # Condition on both cassette margins separately in every specimen.
    def distribution(log_odds):
        prob = np.array([1.0])
        offset = 0
        for a,b,c,d in tables:
            n=a+b+c+d
            low=max(0,a-d)
            x=np.arange(low,min(a+b,a+c)+1)
            pmf=nchypergeom_fisher.pmf(x,n,a+b,a+c,np.exp(log_odds))
            prob=np.convolve(prob,pmf)
            offset+=low
        return prob,int(tables[:,0].sum()-offset)
    def tail(theta,upper):
        p,k=distribution(theta)
        return p[k:].sum() if upper else p[:k+1].sum()
    return [np.exp(brentq(lambda z:tail(z,upper)-0.025,-12,12)) for upper in (True,False)]

out=[]
for day,stem in [(4,"fn1_enah_molecule_phase"),(10,"fn1_enah_molecule_phase_p10")]:
    verified=pd.read_table(root/(stem+"_verified_counts.tsv")).set_index("preparation")[categories]
    balanced=pd.read_table(root/(stem+"_balanced_probe.tsv.gz")).query("verified")
    tables={"all junctions":verified}
    for side,data in balanced.groupby("inclusion_boundary"):
        assert not data.duplicated(["biosample","read"]).any()
        counts=data.groupby(["biosample","EDA","EDB"]).size().unstack(["EDA","EDB"],fill_value=0)
        counts=counts[[("include","include"),("include","skip"),("skip","include"),("skip","skip")]]
        tables[side]=counts
    for method,counts in tables.items():
        t=counts.to_numpy()
        a,b,c,d=(t/t.sum(axis=1,keepdims=True)).T
        expected=(c+d)*(b+d)
        lo,hi=conditional_interval(t)
        out.append([day,method,len(t),t.sum(),100*d.mean(),100*expected.mean(),100*(d-expected).mean(),lo,hi])
out=pd.DataFrame(out,columns="day method specimens reads double_skip_pct expected_from_margins_pct excess_points common_concordance_OR_low common_concordance_OR_high".split())
out.to_csv(root/"fn1_enah_age_linkage_decomposition.tsv",sep="\t",index=False)
print(out.round(3).to_string(index=False))
