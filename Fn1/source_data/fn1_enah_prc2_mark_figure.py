"""Plot spatial sensitivity of within-library H3K27me1 balance."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
t = pd.read_table(root/"fn1_enah_prc2_mark_balance.tsv")
t["share"] = 100*t.EDB/(t.EDB+t.EDA).replace(0,np.nan)
fig, axes = plt.subplots(1,3,figsize=(8.5,3.8),layout="constrained")
panels = [
    ("GSM2779189","GSM2779213","PRC2 genotypes",["WT","Double KO","EZH2 addback","WT (Suz12 series)","Suz12 KO","SUZ12 addback","VEFS","Delta VEFS"]),
    ("GSM2779230","GSM2779237","Inhibitor washout",["Untreated","7 d inhibitor","4 h","8 h","16 h","24 h","48 h","96 h"]),
    ("GSM2282173","GSM2282177","Independent study",["24 h diff. WT 1","24 h diff. WT 2","Y641F 1","Y641F 2","WT 2"])]
for ax,(first,last,title,labels),letter in zip(axes,panels,"abc"):
    g=t[t.gsm.between(first,last)].pivot(index="gsm",columns="centered_width",values="share")
    assert len(g)==len(labels)
    m=ax.imshow(g,vmin=0,vmax=100,cmap="BrBG",aspect="auto",interpolation="nearest")
    ax.set(yticks=range(len(g)),yticklabels=labels,xticks=range(5),xticklabels=["Body","101","501","1,001","4,001"],xlabel="Window (bp)")
    ax.tick_params(axis="x",rotation=45,labelsize=8)
    ax.tick_params(axis="y",labelsize=8)
    ax.set_title(f"{letter}   {title}",loc="left",fontsize=10)
fig.colorbar(m,ax=axes,location="bottom",shrink=.65,label="EDB share of summed exon-window mean coverage (%)")
for ext in ("svg","pdf"):
    fig.savefig(root/f"fn1_enah_prc2_mark_figure.{ext}",bbox_inches="tight")
