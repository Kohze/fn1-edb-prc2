"""Transfer a serum genotype contrast onto the measured 2i WT baseline."""
from pathlib import Path
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
t = pd.read_table(root/"fn1_enah_y641f_rna_libraries.tsv")
rows = []
for exon, g in t.groupby("exon"):
    for boundary in ["left","right"]:
        psi = g[boundary+"_inc"] / g[boundary+"_total"]
        wt, mutant = [psi[(g.culture=="serum") & (g.genotype==key)].to_numpy()
                      for key in ["WT","Y641F"]]
        assert len(wt)==len(mutant)==2 and np.all((0<wt)&(wt<1)&(0<mutant)&(mutant<1))
        serum_shift = np.log(mutant/(1-mutant)).mean() - np.log(wt/(1-wt)).mean()
        wt2 = psi[(g.culture=="2i") & (g.genotype=="WT")].to_numpy()
        models = {
            "unchanged": wt2,
            "serum_odds": wt2*np.exp(serum_shift)/(1-wt2+wt2*np.exp(serum_shift)),
            "serum_remaining_fraction": 1-(1-wt2)*(1-mutant.mean())/(1-wt.mean()),
        }
        for sample in g[(g.culture=="2i") & (g.genotype=="Y641F")].itertuples():
            obs = getattr(sample,boundary+"_psi")
            for name, projected in models.items():
                pred = 100*projected.mean()
                rows.append([exon,boundary,name,sample.sample_acc,np.exp(serum_shift),100*wt2.mean(),pred,obs,
                             obs-pred,abs(obs-pred)])
out = pd.DataFrame(rows,columns="exon boundary model sample_acc serum_odds_ratio wt2_mean prediction observed residual absolute_error".split())
out.to_csv(root/"fn1_enah_y641f_transfer.tsv",sep="\t",index=False)
print(out.groupby(["exon","boundary","model"])[["wt2_mean","prediction","observed","residual","absolute_error"]].mean().round(2))
