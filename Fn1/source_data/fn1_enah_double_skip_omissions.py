"""Test sensitivity of the muscle double-skipping partition to individual specimens."""
from pathlib import Path
from itertools import product
import pandas as pd
root=Path(__file__).resolve().parent
stage={}
for day,stem in [(4,"fn1_enah_molecule_phase"),(10,"fn1_enah_molecule_phase_p10")]:
    counts=pd.read_table(root/(stem+"_verified_counts.tsv")).set_index("preparation")
    fr=counts.div(counts.sum(axis=1),axis=0)
    d=fr["both skipped"]
    product_of_margins=(d+fr["EDA only"])*(d+fr["EDB only"])
    stage[day]=pd.DataFrame({"observed":100*d,"expected":100*product_of_margins,"residual":100*(d-product_of_margins)})
rows=[]
for early,late in product(stage[4].index,stage[10].index):
    change=stage[10].drop(late).mean()-stage[4].drop(early).mean()
    rows.append(dict(omit_P4=early,omit_P10=late,**change))
out=pd.DataFrame(rows)
out.to_csv(root/"fn1_enah_double_skip_omissions.tsv",sep="\t",index=False)
print(out.iloc[:,2:].agg(["min","max"]).round(2))
