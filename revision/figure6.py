from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
import pymupdf
from lxml import etree as ET
from PIL import Image
import argparse
ink='#182C36'; navy='#315773'; teal='#256B64'; orange='#A85330'; neutral='#647C89'; light='#E9F0F1'
plt.rcParams.update({'font.family':'Arial','font.size':8,'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,'axes.edgecolor':'#95A6AC','axes.linewidth':.55,'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'HG-regional-correlations','xtick.major.width':.55,'xtick.major.size':2,'axes.unicode_minus':True})
def badge(f,x,y,k,t):
    f.text(x,y,k,va='center',ha='left',fontweight='bold',color='white',fontsize=9.5,bbox=dict(boxstyle='square,pad=.22',facecolor=navy,edgecolor='none'))
    f.text(x+.035,y,t,va='center',ha='left',fontweight='bold',fontsize=9.4,color=navy)
def numeric_cell(ax,x,y,num,den):
    ax.add_patch(Rectangle((x-.485,y-.45),.97,.90,fc=('#DCECE6' if num else '#EFF3F3') if den else 'white',ec='none'))
    ax.text(x,y,(f'{int(num)} / {int(den)}' if den else '—'),ha='center',va='center',fontsize=7.65,color=teal if num else ink)
def sheet(ax,nr,nc):
    ax.set_xlim(-.5,nc-.5);ax.set_ylim(nr-.5,-.5);ax.spines[:].set_visible(False);ax.tick_params(length=0);ax.xaxis.tick_top()
def export(f,p,w):
    f.savefig(p.with_suffix('.pdf'),metadata={'Title':p.stem,'Creator':'Matplotlib'})
    f.savefig(p.with_suffix('.svg'),metadata={'Title':p.stem})
    with pymupdf.open(p.with_suffix('.pdf')) as doc:
        doc[0].get_pixmap(matrix=pymupdf.Matrix(2.7,2.7),alpha=False).save(w/(p.stem+'.png'))
def main(tables,out,w):
    def sheet_data(name): return pd.read_excel(tables,sheet_name=name,header=3)
    genes=sheet_data("S7a Candidate genes");nas=sheet_data("S8b Nasal bulk")
    nas=nas[nas.same_anatomical_site.eq(True)]
    gs=sheet_data("S9b Gene-set summaries")
    assert len(genes)==13 and len(nas)==47 and (nas.q_value_all_genes_within_contrast<.05).sum()==1 and nas.log2_fold_change.abs().max()<1.30
    f=plt.figure(figsize=(170/25.4,6.35),facecolor='white')
    badge(f,.027,.956,'A','Nasal expression at matched sites')
    badge(f,.694,.956,'B','Intestinal evidence')
    x0=.174; bw=.124; step=.124; by=.402; ht=.418
    labels=['CRSsNP\nvs control\nUT','CRSwNP\nvs control\nUT','CRSwNP\nvs CRSsNP\nUT','CRSwNP\nvs control\nIT']
    ctr=['CRSsNP_UT_vs_Control_UT','CRSwNP_UT_vs_Control_UT','CRSwNP_UT_vs_CRSsNP_UT','CRSwNP_IT_vs_Control_IT']
    genesym=genes.symbol.replace({'C5orf56':'CARINH'})
    for j,id_ in enumerate(ctr):
        ax=f.add_axes([x0+j*step,by,bw-.014,ht]);ax.set_xlim(-1.3,1.3);ax.set_ylim(12.5,-.5)
        for i in range(0,13,2): ax.axhspan(i-.48,i+.48,fc='#F3F6F6',ec='none')
        ax.axvline(0,color='#91A5AC',lw=.7)
        for i,g in genes.reset_index(drop=True).iterrows():
            d=nas[(nas.gene_id==g.gene_id)&(nas.contrast==id_)]
            if d.empty: ax.text(0,i,'—',color='#637880',fontsize=7.7,ha='center',va='center',backgroundcolor='white')
            else:
                assert len(d)==1
                d=d.iloc[0];sig=d.q_value_all_genes_within_contrast<.05
                ax.scatter(d.log2_fold_change,i,s=26 if sig else 15,marker='D' if sig else 'o',c=teal if sig else neutral,linewidths=0,zorder=3)
        ax.set_yticks(range(13),genesym if j==0 else [],fontsize=8)
        ax.set_xticks([-1,0,1],['−1','0','1'],fontsize=7.2)
        ax.tick_params(axis='y',length=0,pad=3)
        for side in ('left','right','top'):ax.spines[side].set_visible(False)
        ax.set_title(labels[j],fontsize=7.3,linespacing=1.06,pad=5,fontweight='normal')
    ax=f.add_axes([.702,by,.272,ht]);sheet(ax,13,2);ax.set_yticks([]);ax.set_xticks([0,1],['Ileal cell\ntypes','IBD eQTL\nrecords'],fontsize=7.6);ax.tick_params(axis='x',pad=5)
    for i,r in enumerate(genes.itertuples()):
        numeric_cell(ax,0,i,r.gut_full_infl_sig,r.gut_full_infl_tested)
        numeric_cell(ax,1,i,r.eq_same_gut_strong,r.eq_same_gut)
    f.text(.411,.340,'Nasal log2 fold change',ha='center',fontsize=8.2)
    f.text(.764,.359,'15 / 86',ha='center',fontweight='bold',fontsize=8.0,color=teal)
    f.text(.910,.359,'126 / 530',ha='center',fontweight='bold',fontsize=8.0,color=teal)
    f.text(.70,.323,'Totals across all candidates',fontsize=7.3,color=neutral)
    for x,marker,color in ((.052,'D',teal),(.185,'o',neutral)):
        f.add_artist(plt.Line2D([x],[.298],marker=marker,markersize=4.0,color=color,linewidth=0,transform=f.transFigure))
    f.text(.064,.291,'q < 0.05',fontsize=7.35)
    f.text(.200,.291,'Other estimate',fontsize=7.35)
    f.text(.365,.291,'—  No evaluable record',fontsize=7.35)
    badge(f,.027,.225,'C','Directional gene-set enrichment in nasal tissue')
    ax=f.add_axes([.265,.044,.703,.103]);sheet(ax,3,4)
    ax.set_yticks(range(3),['Active CD ileum','Uninflamed CD ileum','Psoriasis skin'],fontsize=8)
    ax.set_xticks(range(4),['fry\nbulk','fry\npseudobulk','camera\nbulk','camera\npseudobulk'],fontsize=7.7);ax.tick_params(axis='x',pad=4)
    for i,state in enumerate(['Active CD','Uninflamed CD','Active psoriasis control']):
        for j,(m,mod) in enumerate([('fry','Nasal bulk'),('fry','Nasal single-cell pseudobulk'),('camera','Nasal bulk'),('camera','Nasal single-cell pseudobulk')]):
            r=gs[(gs.state_or_control==state)&gs.method.str.startswith(m)&(gs.modality==mod)].iloc[0]
            numeric_cell(ax,j,i,r.n_family_fdr_concordant,r.n_completed_tests)
    export(f,out/'Figure_6',w);plt.close(f)
if __name__=="__main__":
    parser=argparse.ArgumentParser(description="Render Figure 6 from the accompanying supplementary workbook.")
    parser.add_argument("workbook",type=Path)
    parser.add_argument("figure_directory",type=Path)
    args=parser.parse_args()
    args.figure_directory.mkdir(parents=True,exist_ok=True)
    main(args.workbook,args.figure_directory,args.figure_directory)
