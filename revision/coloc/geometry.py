from dense import ROOT,T,PRE,read,out,functions,M
from ldprep import P,prep,standardize
from pathlib import Path
import numpy as np,pandas as pd,subprocess,os

s=read(T/"summary.tsv");v=read(T/"dense_variants.tsv");w=read(T/"windows.tsv")
l=read(ROOT/"results/lava/lava_fdr_significant_results.tsv")
geom=[]; check=[]
for b in l.itertuples():
    # Include the adjacent, fully outside chr5 window to make the boundary check explicit.
    for r in s[(s.pair_id==b.pair_id)&(s.chrom==b.chr)].itertuples():
        z=v[v.id==r.id];inside=z.bp371.between(b.start,b.stop);sub=z.set95
        geom.append(dict(id=r.id,pair_id=r.pair_id,block=b.locus,chrom=b.chr,block_start=b.start,block_end=b.stop,window_start=r.start,window_end=r.end,
            overlap_bp=max(0,min(b.stop,r.end)-max(b.start,r.start)+1),old_lead=r.old_lead,old_bp=r.old_lead_bp,old_inside=(b.start<=r.old_lead_bp<=b.stop) if pd.notna(r.old_lead_bp) else None,
            lead=r.lead,lead37=r.lead37,lead_inside=b.start<=r.lead37<=b.stop,in95=(inside&sub).sum(),n95=sub.sum(),
            mass95_inside=z.loc[inside&sub,"weight"].sum(),mass_inside=z.loc[inside,"weight"].sum(),PP4=r.PP4,rho=b.rho,q_full=b.q_bh_core_family))
        check.append(r.id)
g=pd.DataFrame(geom);out(g,"geometry")
h=v[v.set95].copy().merge(s[["id","pair_id","interval_id","PP4"]],on="id");di=g.set_index("id");h["block"]=h.id.map(di.block)
h["in_samepair_block"]=[None if t.id not in di.index else di.at[t.id,"block_start"]<=t.bp371<=di.at[t.id,"block_end"] for t in h.itertuples()]
out(h,"H4_95")
fn=functions(); loci={}
for r in M.itertuples():
    kept=[];f=ROOT/"data/processed/locus"/(r.dataset_id+".locus.tsv.gz")
    for q in pd.read_csv(f,sep="\t",usecols=["CHR","BP","SNP","A1","A2","BETA","SE"],chunksize=150000):
        mask=np.zeros(len(q),dtype=bool)
        for a in s.itertuples():mask|=(q.CHR==a.chrom)&q.BP.between(a.start,a.end)
        kept.append(q[mask])
    loci[r.code]=pd.concat(kept)
cc=[]
for r in s[s.analysis=="selected"].itertuples():
    p1,p2=r.pair_id.split("__")
    pair=[loci[p].loc[lambda x:(x.CHR==r.chrom)&x.BP.between(r.start,r.end)] for p in [p1,p2]]
    z=pair[0].merge(pair[1],on="SNP",suffixes=("1","2")); z["flip"]=[fn["allele_orientation"](*x) for x in z[["A11","A21","A12","A22"]].values]
    z=z[z.flip!=0];assert len(z)==r.n_hm3
    zz=v[v.id==r.id];over=z.merge(zz,left_on="SNP",right_on="snp")
    assert len(over)>0
    pp,_=fn["coloc_posteriors"](over.beta1.values,over.se1.values,over.beta2aligned.values,over.se2.values,1e-5,.04)
    cc.append(dict(id=r.id,n_hm3=len(z),hm3_in_dense=len(over),hm3_absent=len(z)-len(over),n_new=len(zz)-len(over),
        hm3_original_PP4=r.hm3_pp4,hm3_subset_dense_source_PP4=pp["PP.H4.abf"],max_abs_beta_diff_gut=np.abs(np.abs(over.BETA1)-np.abs(over.beta1)).max(),
        max_abs_beta_diff_nose=np.abs(np.abs(over.BETA2)-np.abs(over.beta2)).max(),absent_rsids=",".join(sorted(set(z.SNP)-set(over.SNP))) or "无"))
out(pd.DataFrame(cc),"HM3_recovery")

# Independently compare raw genotype decoding with PLINK 1.9 signed R at 12 chr5 SNPs.
markers=set(read(T/"chr5_ld.tsv").snp1)|set(read(T/"chr5_ld.tsv").snp2)
b,G,pops=prep(5,markers); keep=np.isfinite(G).all(axis=0)
keys=b.index[keep];G=G[:,keep]
assert len(keys)>=5
extract=T/"verify_plink_snps.txt";extract.write_text("\n".join(keys)+"\n")
exe=os.environ["HG_PLINK"]
pref=T/"validate_genotypes"
subprocess.run([str(exe),"--bfile",str(P/"1000G.EUR.QC.5"),"--extract",str(extract),"--keep-allele-order","--r","square","--out",str(pref)],check=True,stdout=subprocess.DEVNULL)
rr=np.loadtxt(str(pref)+".ld");actual=standardize(G).T@standardize(G);err=np.max(np.abs(actual-rr))
assert rr.shape==actual.shape and err<1e-5
out(pd.DataFrame([dict(tool="PLINK 1.9 --keep-allele-order --r square",n=len(keys),samples=len(G),error=err)]),"plink_check")
print(g[["id","block","lead_inside","in95","n95","mass_inside"]].to_string(index=False));print(pd.DataFrame(cc)[["id","hm3_absent","n_new"]].to_string(index=False))
