from dense import T,ROOT,read,out,functions
import numpy as np,pandas as pd
from pathlib import Path
import struct,os
from scipy.linalg import svd
P=Path(os.environ["HG_EUR_PLINK"])
FOCUS=["S07","S08","S09","S11","S06"] # CD-poly three chr5 windows and chr10; IBD-poly SMAD3.
tab=read(T/"summary.tsv").set_index("id");v=read(T/"dense_variants.tsv")
pop=read(Path(os.environ["HG_POP_PANEL"])).set_index("sample")["pop"]
flip=functions()["allele_orientation"]
def prep(ch,rs):
    pref=P/f"1000G.EUR.QC.{ch}";fam=pd.read_csv(str(pref)+".fam",sep=r"\s+",header=None)
    labels=pop.loc[fam[1]].to_numpy(); n=len(labels)
    bim=pd.read_csv(str(pref)+".bim",sep=r"\s+",header=None,names=["chr","snp","cm","bp","a1","a2"])
    sub=bim[bim.snp.isin(rs)&~bim.snp.duplicated(keep=False)].copy()
    leng=(n+3)//4; idx=sub.index.to_numpy()
    mmap=np.memmap(str(pref)+".bed",dtype="uint8",mode="r");assert mmap[:3].tolist()==[108,27,1] and (len(mmap)-3)==len(bim)*leng
    byte=mmap[3:].reshape(len(bim),leng)[idx]
    codes=((byte[:,:,None]>>(np.arange(4)*2))&3).reshape(len(idx),-1)[:,:n]
    G=np.array([2,np.nan,1,0],dtype=float)[codes].T.copy()
    sub["col"]=np.arange(len(idx))
    return sub.set_index("snp"),G,labels
def standardize(g):
    mu=np.nanmean(g,axis=0); arr=np.where(np.isfinite(g),g-mu,0)
    return arr/np.linalg.norm(arr,axis=0)
def orient(j,ch):
    variants=j.drop_duplicates("snp").set_index("snp")
    bim,G,pops=prep(ch,variants.index)
    idx=bim.index.intersection(variants.index); b=bim.loc[idx];d=variants.loc[idx].copy()
    idir=np.array([flip(a,b,c,d) for a,b,c,d in zip(d.ea1,d.oa1,b.a1,b.a2)])
    good=(b.bp.to_numpy()==d.bp371.to_numpy())&(idir!=0)
    nmatched=int(good.sum());b=b.loc[good];d=d.loc[good];G=G[:,b.col];idir=idir[good]
    G=np.where(idir==1,G,2-G)
    return d,G,pops,nmatched
def main():
    rows=[]; adjacent=[]
    fg=4*6255*321372/(6255+321372);uk=4*3371*364230/(3371+364230);wf=fg/(fg+uk)
    for kk in FOCUS+["cross"]:
        if kk=="cross":
            # Include original and dense lead SNPs, and the two alternative gut/nasal leads per chr5 record.
            srcs=tab[(tab.chrom==5)&(tab.analysis=="selected")]
            sels=set(srcs.lead)|set(srcs.old_lead)
            for rec in srcs.itertuples():
                z=v[v.id==rec.Index];sels|={z.loc[z.p1.idxmin(),"snp"],z.loc[z.p2.idxmin(),"snp"]}
            j=v[v.id.isin(srcs.index)&v.snp.isin(sels)].drop_duplicates("snp")
            d,G,pops,_=orient(j,5)
            for name,mask in [("EUR",np.full(len(pops),True)),("FIN",pops=="FIN"),("GBR",pops=="GBR")]:
                m=np.nanstd(G[mask],axis=0)>0;w=standardize(G[mask][:,m]);rr=w.T@w
                kept=d.index[m]; idx=d.loc[kept]
                for i,l in enumerate(kept):
                    for k in range(i):
                        o=kept[k]
                        adjacent.append(dict(panel=name,n=mask.sum(),snp1=o,bp1=idx.at[o,"bp371"],ea1=idx.at[o,"ea1"],snp2=l,bp2=idx.at[l,"bp371"],ea2=idx.at[l,"ea1"],r=rr[k,i],r2=rr[k,i]**2))
            continue
        rec=tab.loc[kk]; d,G,pops,nmatch=orient(v[v.id==kk],int(rec.chrom))
        mask=(np.isfinite(G).mean(axis=0)>=.95)&(np.nanstd(G,axis=0)>0)
        fm=pops=="FIN";bm=pops=="GBR"
        for m in [fm,bm]:mask&=(np.isfinite(G[m]).mean(axis=0)>=.95)&(np.nanstd(G[m],axis=0)>0)
        d=d[mask];G=G[:,mask]
        for kind in ["gut","nose"]:
            X=standardize(G) if kind=="gut" else np.vstack([np.sqrt(wf)*standardize(G[fm]),np.sqrt(1-wf)*standardize(G[bm])])
            # There is no eigenvalue clipping or correction. The raw dosage cross-product is the LD matrix.
            R=X.T@X
            eig=np.linalg.eigvalsh(R)
            R.astype("<f8").tofile(T/f"{kk}_{kind}.bin") # symmetric; R's column-major and numpy row-major agree
            rows.append(dict(id=kk,trait=kind,n_dense=len(v[v.id==kk]),n_match=nmatch,n_used=len(d),reference="EUR" if kind=="gut" else "FIN + GBR",
                n_panel=len(pops) if kind=="gut" else fm.sum()+bm.sum(),fin=int(fm.sum()),gbr=int(bm.sum()),weight_fin=wf if kind=="nose" else None,
                match_fraction=len(d)/rec.new_n,lead_present=rec.lead in d.index,h4_mass_retained=d.weight.sum(),eig_min=eig[0],rank=(eig>1e-8).sum(),
                max_abs_r=np.max(np.abs(R-np.eye(len(R)))),sym=np.max(np.abs(R-R.T)),diag_err=np.max(np.abs(np.diag(R)-1))))
        d.reset_index().to_csv(T/f"{kk}_LDsnps.tsv",sep="\t",index=False)
    out(pd.DataFrame(rows),"refqc");out(pd.DataFrame(adjacent),"chr5_ld")
    print(pd.DataFrame(rows)[["id","trait","n_used","match_fraction","lead_present","h4_mass_retained","eig_min"]].to_string(index=False))
if __name__=="__main__":main()
