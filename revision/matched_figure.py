"""Plot the primary matched-block distributions from matched_regions.py."""
import argparse
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('results',type=Path); parser.add_argument('out',type=Path)
    a=parser.parse_args()
    def primary(name):
        dat=pd.read_csv(a.results/(name+'.tsv'),sep='\t')
        return dat[(dat.model=='B')&(dat.subset=='excluding 3 scan findings')&(dat.k==10)&
                   (dat.matching=='joint block')&(dat.exclusion=='physical block')]
    dist=primary('matched_distributions'); summary=primary('matched_summary')
    mpl.rcParams.update({'font.family':'Arial','font.size':8.5,'pdf.fonttype':42,'svg.fonttype':'none',
                         'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65})
    fig,axes=plt.subplots(1,2,figsize=(6.7,2.9),sharey=True)
    fig.subplots_adjust(left=.10,right=.98,top=.79,bottom=.28,wspace=.27)
    for ax,(lab,cut) in zip(axes,[('A',.05),('B',.01)]):
        d=dist[dist.threshold==cut]; stat=summary[summary.threshold==cut].iloc[0]
        d=d[d.draws>0]; stop=max(d['count'].max(),int(stat.observed))
        ax.bar(d['count'],d.draws/float(stat.replicates),color='#9cbab7',edgecolor='#537778',linewidth=.55,width=.78)
        ax.axvline(stat.expected,color='#213d52',linestyle='--',linewidth=1.3)
        ax.axvline(stat.observed,color='#a24c3b',linewidth=1.8)
        ax.set_xlim(-.6,stop+.6);ax.set_xticks(np.arange(0,stop+1,1 if stop<8 else 2))
        ax.set_xlabel('Comparisons below threshold')
        ax.set_title(f'{lab}   Nominal P < {cut:g}',loc='left',fontweight='bold',color='#26455b',fontsize=10)
        ax.tick_params(width=.6,length=3)
    axes[0].set_ylabel('Fraction of matched draws')
    fig.legend(handles=[Line2D([0],[0],color='#a24c3b',lw=1.8,label='Observed among 18 candidates'),
                        Line2D([0],[0],color='#213d52',linestyle='--',lw=1.3,label='Matched background mean')],
               loc='lower center',bbox_to_anchor=(.5,.015),ncol=2,frameon=False,fontsize=8)
    a.out.mkdir(parents=True,exist_ok=True)
    for suffix in ('pdf','svg'):
        fig.savefig(a.out/('Figure_S5.'+suffix))
    plt.close(fig)
if __name__=='__main__':
    main()

