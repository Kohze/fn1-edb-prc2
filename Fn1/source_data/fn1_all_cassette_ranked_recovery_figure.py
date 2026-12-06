"""Plot directional and absolute deviations from a held-out wild-type library."""
from pathlib import Path
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

root = Path(__file__).resolve().parent
folds = pd.read_table(root/'fn1_all_cassette_ranked_recovery_folds.tsv.gz')
scores = pd.read_table(root/'fn1_all_cassette_ranked_recovery.tsv')
fig,axes = plt.subplots(1,3,figsize=(7.1,3.15),layout='constrained')
for ax, cols, name in [(axes[0],['disruption','residual'],'a   Signed change'),(axes[1],['absolute_ko','absolute_add'],'b   Absolute change')]:
    rows = folds[folds.observed & folds.panel.eq('eligible') & folds.fraction.eq(.10)]
    for v in rows[cols].values: ax.plot([0,1],v,color='.65',lw=.8,marker='o',ms=2)
    ax.plot([0,1],rows[cols].mean(),lw=2,color='#15746e',marker='D',ms=4)
    ax.set(title=name,xticks=[0,1],xticklabels=['Knockout','Addback'],xlim=(-.2,1.2))
    ax.set_ylabel('Difference from wild type (pp)')
    ax.axhline(0,color='.55',lw=.7,ls='--')
for panel,marker,color,label in [('eligible','o','#15746e','All genes'),('omit hit genes','s','#a45026','Omit Fn1 and Enah')]:
    d=scores[scores.panel.eq(panel)].sort_values('fraction')
    axes[2].plot(np.arange(len(d)),d.reversal,color=color,marker=marker,ms=4,label=label)
axes[2].set(title='c   Ranked subsets',xticks=range(4),xticklabels=['5','10','25','100'],xlabel='Fraction selected (%)',ylabel='Mean directional reversal (pp)')
axes[2].set_ylim(bottom=0)
axes[2].legend(frameon=False,fontsize=7)
for ax in axes:
    ax.spines[['top','right']].set_visible(False)
    ax.title.set_size(10);ax.title.set_weight('bold')
    ax.tick_params(labelsize=8);ax.xaxis.label.set_size(8);ax.yaxis.label.set_size(8)
for ext in ['pdf','svg']: fig.savefig(root/f'fn1_all_cassette_ranked_recovery_figure.{ext}')
