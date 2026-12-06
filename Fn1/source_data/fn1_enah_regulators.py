from io import BytesIO
from pathlib import Path
import requests
HERE = Path(__file__).resolve().parent

def read_counts(row):
    response = requests.get(row["url"], timeout=60)
    response.raise_for_status()
    counts = pd.read_table(BytesIO(response.content), compression="gzip", names=["gene","count"])
    return counts[~counts.gene.str.startswith("__")].set_index("gene")["count"].rename(row["gsm"])
from concurrent.futures import ThreadPoolExecutor
import numpy as np,pandas as pd
def main():
    old=pd.read_table(HERE/'prc2_candidate_gene_counts.tsv').query("series=='GSE103685' and gene=='Fn1'").copy()
    with ThreadPoolExecutor(5) as pool:
        counts=pd.concat(pool.map(read_counts,old.to_dict('records')),axis=1)
    genes=['Rbfox1','Rbfox2','Rbfox3','Esrp1','Esrp2','Enah','Fn1']
    rows=[]
    for r in old.itertuples():
        assert counts.loc['Fn1',r.gsm]==r.raw
        for gene in genes:
            assert gene in counts.index
            raw=counts.loc[gene,r.gsm]
            rows.append(dict(gene=gene,gsm=r.gsm,title=r.title,genotype=r.genotype,url=r.url,raw=raw,normalized=raw/r.size_factor))
    d=pd.DataFrame(rows);d.to_csv(HERE/'fn1_enah_regulator_counts.tsv',sep='\t',index=False)
    print(d.groupby(['gene','genotype']).normalized.mean().unstack().round(1))
if __name__=='__main__':main()
