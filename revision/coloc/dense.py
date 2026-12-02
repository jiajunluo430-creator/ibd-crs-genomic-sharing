from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import gzip,math,ast,re,sys,os
import numpy as np,pandas as pd
from scipy.special import logsumexp
from pyliftover import LiftOver

T=Path(os.environ["HG_DENSE"])
ROOT=Path(os.environ["HG_PROJECT"])
PRE=Path(os.environ["HG_LOCAL"])
CHAIN=Path(os.environ["HG_CHAIN"])
def read(p):return pd.read_csv(p,sep="\t")
def out(x,name):x.to_csv(T/(name+".tsv"),sep="\t",index=False,na_rep="NA")
M=read(ROOT/"config/harmonization_manifest.tsv").iloc[:5].copy()
M["code"]=["IBD","CD","UC","CRS_FINNGEN","CRSWNP_META"]
sourcecols={"gwas_catalog_legacy_h":("hm_chrom","hm_pos","hm_rsid","hm_effect_allele","hm_other_allele","hm_beta","standard_error","p_value","hm_effect_allele_frequency","hm_code"),
"gwas_catalog_ssf_h":("chromosome","base_pair_location","rsid","effect_allele","other_allele","beta","standard_error","p_value","effect_allele_frequency","hm_code"),
"finngen_r12":("#chrom","pos","rsids","alt","ref","beta","sebeta","pval","af_alt",None)}
cols=["chrom","bp38","snp","ea","oa","beta","se","p","eaf","hcode"]

def frozen():
    s=read(PRE/"aligned_supports.tsv")
    # Freeze each pair-specific interval against the published selection.
    tab=read(Path(__file__).resolve().parents[1]/"reference_records"/"selected_windows.tsv")
    keys=["region_id","pair_id","chrom","start","end","interval_id"]
    pd.testing.assert_frame_equal(s[keys].sort_values(keys).reset_index(drop=True),
                                  tab[keys].sort_values(keys).reset_index(drop=True),check_dtype=False)
    assert len(s)==18 and s.interval_id.nunique()==10
    s=s.assign(analysis="selected",id=["S%02d"%i for i in range(1,len(s)+1)])
    l=read(ROOT/"results/lava/lava_fdr_significant_results.tsv")
    extra=[]
    for r in l.itertuples():
        u=s[(s.pair_id==r.pair_id)&(s.chrom==r.chr)&(s.start<=r.stop)&(s.end>=r.start)]
        if u.empty:
            extra.append(dict(id="B"+str(r.locus)+"_"+r.phen1,analysis="block_followup",region_id="LAVA_"+str(r.locus),
             pair_id=r.pair_id,chrom=r.chr,start=r.start,end=r.stop,interval_id="LAVA_"+str(r.locus)))
    w=pd.concat([s,pd.DataFrame(extra)],ignore_index=True);assert len(w)==20
    return w

def blocks(w):
    # Invert the same UCSC primary-chain aligned bases; do not interpolate across assembly gaps.
    rows=[]; targets={f"chr{c}":list(zip(g.start,g.end)) for c,g in w.groupby("chrom")}
    with gzip.open(CHAIN,"rt") as f:
        use=False
        for line in f:
            a=line.split()
            if not a:continue
            if a[0]=="chain":
                _,score,tc,ts,st,tx,te,qc,qs,sg,qx,qe,cid=a
                use=(tc in targets and qc==tc and st=="+" and any(int(tx)<b and int(te)>=a for a,b in targets.get(tc,[])))
                if use: tx=int(tx);qx=int(qx);qs=int(qs)
            elif use:
                n=int(a[0])
                for start,end in targets[tc]:
                    low=max(tx,start-1);high=min(tx+n,end)
                    if low>=high:continue
                    begin=qx+low-tx
                    a38=begin+1 if sg=="+" else qs-(begin+high-low)+1
                    b38=begin+high-low if sg=="+" else qs-begin
                    rows.append((int(tc[3:]),low+1,high,a38,b38,sg,int(cid)))
                if len(a)==3:tx+=n+int(a[1]);qx+=n+int(a[2])
    return pd.DataFrame(rows,columns=["chrom","a37","b37","a38","b38","strand","chain"]).drop_duplicates()

def extract(arg):
    r,seg=arg
    path=T/(r["code"]+"_raw.tsv")
    nc=sourcecols[r["schema"]]; select=[c for c in nc if c]
    # Broad bounding boxes are only an I/O accelerator. Exact per-base chain and frozen bounds are applied later.
    bounds=seg.groupby("chrom").agg(a=("a38","min"),b=("b38","max"))
    # Avoid collecting the gap between separate chromosome 12 windows.
    bounds2={}
    for c,g in seg.groupby("chrom"):
        u=[]
        for x,y in sorted(zip(g.a38,g.b38)):
            if u and x<=u[-1][1]+1:u[-1][1]=max(y,u[-1][1])
            else:u.append([x,y])
        bounds2[str(c).encode()]=u
    rows=[]
    with gzip.open(ROOT/r["source_relpath"],"rb") as f:
        hdr=f.readline().decode().strip().split("\t");ids=[hdr.index(c) for c in select]
        prefix=max(ids[0],ids[1])+1
        for line in f:
            a=line.split(b"\t",prefix)
            intervals=bounds2.get(a[ids[0]])
            if not intervals:continue
            try:bp=int(a[ids[1]])
            except ValueError:continue
            if not any(x<=bp<=y for x,y in intervals):continue
            a=line.rstrip().decode().split("\t")
            rows.append([a[i] for i in ids])
    df=pd.DataFrame(rows,columns=cols[:len(select)])
    df.to_csv(path,sep="\t",index=False)
    print(r["code"],len(df),flush=True)

def standard(code,seg,lo):
    d=read(T/(code+"_raw.tsv")); d["bp37"]=np.nan; d["chain_mult"]=False
    # Overlapping requests can repeat the exact mapping.
    for r in seg.itertuples():
        ids=d.index[(d.chrom==r.chrom)&d.bp38.between(r.a38,r.b38)]
        x=d.loc[ids,"bp38"];v=r.a37+(x-r.a38 if r.strand=="+" else r.b38-x)
        bad=d.loc[ids,"bp37"].notna() & (d.loc[ids,"bp37"]!=v)
        d.loc[ids[bad],"chain_mult"]=True;d.loc[ids,"bp37"]=v
    d=d[d.bp37.notna()&~d.chain_mult].copy();d["bp37"]=d.bp37.astype(int)
    # Require an unambiguous forward map back to the original GRCh38 base.
    good=[]
    for c,x,y in zip(d.chrom,d.bp37,d.bp38):
        links=lo.convert_coordinate("chr"+str(c),int(x)-1)
        good.append(len(links)==1 and links[0][0]=="chr"+str(c) and links[0][1]+1==y)
    d=d[good].copy()
    d["reason"]="OK"
    def exc(mask,why):d.loc[(d.reason=="OK")&mask.fillna(False), "reason"]=why
    if "hcode" in d:exc(~d.hcode.isin([10,11,12,13]),"harmonisation_code")
    if code=="CRS_FINNGEN":d["snp"]=d.snp.str.extract(r"(rs[0-9]+)",expand=False)
    exc(~d.snp.fillna("").str.fullmatch(r"rs[0-9]+"),"missing_or_invalid_rsid")
    ea=d.ea.str.upper();oa=d.oa.str.upper();d["ea"],d["oa"]=ea,oa
    exc(~ea.isin(list("ACGT"))|~oa.isin(list("ACGT"))|(ea==oa),"non_SNV")
    exc((ea+oa).isin(["AT","TA","CG","GC"]),"strand_ambiguous")
    for k in ["beta","se","p","eaf"]:d[k]=pd.to_numeric(d[k],errors="coerce")
    exc(~np.isfinite(d.beta)|~np.isfinite(d.se)|(d.se<=0)|~np.isfinite(d.p)|(d.p<=0)|(d.p>1),"invalid_summary")
    exc(d.eaf.notna()&((d.eaf<.01)|(d.eaf>.99)),"source_MAF_lt_1pct_or_invalid")
    ok=d.reason=="OK"
    dup=d.loc[ok,"snp"].duplicated(keep=False)
    d.loc[dup[dup].index,"reason"]="duplicate_rsid"
    return d

def functions():
    p=ROOT/"scripts/10_screen_local_coloc.py"; tree=ast.parse(p.read_text(encoding="utf8"))
    tree.body=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in {"log_abf","logdiffexp","coloc_posteriors","classify","allele_orientation"}]
    env=dict(np=np,math=math,logsumexp=logsumexp,P1=.0001,P2=.0001,COMPLEMENT=dict(A="T",T="A",C="G",G="C"))
    exec(compile(tree,str(p),"exec"),env);return env

def analyze(w,seg):
    lo=LiftOver(str(CHAIN));dfs={r.code:standard(r.code,seg,lo) for r in M.itertuples()};fn=functions()
    rows=[];grid=[];variants=[];coverage=[]
    oldgrid=read(ROOT/"results/local_coloc_prior_sensitivity.tsv")
    for r in w.itertuples():
        ph1,ph2=r.pair_id.split("__"); parts=[]
        for p in [ph1,ph2]:
            z=dfs[p];sub=z[(z.chrom==r.chrom)&z.bp37.between(r.start,r.end)].copy()
            for reason,k in sub.reason.value_counts().items():coverage.append(dict(id=r.id,trait=p,stage=reason,n=k))
            parts.append(sub[sub.reason=="OK"].drop(columns=["reason","chain_mult","hcode"],errors="ignore"))
        j=parts[0].merge(parts[1],on="snp",suffixes=("1","2"),validate="one_to_one")
        n_id=len(j);j=j[(j.bp381==j.bp382)&(j.bp371==j.bp372)].copy();n_pos=len(j)
        j["orientation"]=[fn["allele_orientation"](a,b,c,d) for a,b,c,d in zip(j.ea1,j.oa1,j.ea2,j.oa2)]
        j=j[j.orientation!=0].copy().sort_values(["bp371","snp"]).reset_index(drop=True)
        j["beta2aligned"]=j.beta2*j.orientation
        j["direction"]=np.where(j.beta1*j.beta2aligned>0,"同向",np.where(j.beta1*j.beta2aligned<0,"反向","零效应"))
        j["id"]=r.id
        meta=dict(id=r.id,analysis=r.analysis,interval_id=r.interval_id,pair_id=r.pair_id,chrom=r.chrom,start=r.start,end=r.end,
                  n_hm3=r.n_common_snps,hm3_pp4=getattr(r,"_0",np.nan),old_lead=r.top_shared_snp,
                  old_lead_bp=r.top_shared_snp_bp,old_direction=("同向" if r.top_shared_direction_concordant==True else "反向") if r.analysis=="selected" else None,
                  new_n=len(j),per_trait1=len(parts[0]),per_trait2=len(parts[1]),rsid_matches=n_id,coordinate_matches=n_pos,
                  mismatched_position=n_id-n_pos,incompatible=n_pos-len(j),gut_EAF_count=j.eaf1.notna().sum(),nose_EAF_count=j.eaf2.notna().sum())
        for side in (1,2):
            freq=j[f"eaf{side}"];maf=np.minimum(freq,1-freq)
            meta[f"maf_min{side}"]=maf.min();meta[f"maf_max{side}"]=maf.max()
        if len(j)<50:
            rows.append(dict(meta,status="共同可用 SNP 少于 50"));continue
        logb=fn["log_abf"](j.beta1.to_numpy(),j.se1.to_numpy(),.04)+fn["log_abf"](j.beta2aligned.to_numpy(),j.se2.to_numpy(),.04)
        j["weight"]=np.exp(logb-logsumexp(logb)); j=j.sort_values(["weight","snp"],ascending=[False,True]).reset_index(drop=True)
        j["rank"]=np.arange(len(j))+1;j["cumulative"]=j.weight.cumsum()
        j["set95"]=j["rank"]<=np.searchsorted(j.cumulative,.95,side="left")+1
        top=j.iloc[0]; priorrow=j.loc[j.snp==r.top_shared_snp]
        strong=0
        for W in [.02,.04,.08]:
            for p12 in [1e-6,1e-5,5e-5]:
                pp,_=fn["coloc_posteriors"](j.beta1.to_numpy(),j.se1.to_numpy(),j.beta2aligned.to_numpy(),j.se2.to_numpy(),p12,W)
                gr={f"PP{i}":pp[f"PP.H{i}.abf"] for i in range(5)};rat=pp["PP4_over_PP3_plus_PP4"];st=gr["PP4"]>=.8 and rat>=.8;strong+=int(st)
                old=oldgrid[(oldgrid.region_id==r.region_id)&np.isclose(oldgrid.p12,p12,rtol=1e-12,atol=0)&np.isclose(oldgrid.prior_variance_W,W)]
                grid.append(dict(id=r.id,p1=1e-4,p2=1e-4,p12=p12,W=W,**gr,ratio=rat,strong=st,hm3_PP4=old["PP.H4.abf"].iloc[0] if len(old) else np.nan,hm3_ratio=old.PP4_over_PP3_plus_PP4.iloc[0] if len(old) else np.nan))
                if W==.04 and p12==1e-5:main=gr|dict(ratio=rat)
        old_pp=w.loc[w.id==r.id,"PP.H4.abf"].iloc[0]
        old_dir=meta["old_direction"];meta["hm3_pp4"]=old_pp
        rows.append(dict(meta,**main,grid_strong=strong,lead=top.snp,lead37=top.bp371,lead38=top.bp381,effect=top.ea1,other=top.oa1,
           beta1=top.beta1,beta2=top.beta2aligned,direction=top.direction,weight=top.weight,n95=j.set95.sum(),old_retained=not priorrow.empty if r.analysis=="selected" else None,
           old_rank=priorrow["rank"].iloc[0] if len(priorrow) else np.nan,old_weight=priorrow.weight.iloc[0] if len(priorrow) else np.nan,changed=(top.snp!=r.top_shared_snp) if r.analysis=="selected" else None,
           delta_PP4=main["PP4"]-old_pp,minimum_p1=j.p1.min(),minimum_p2=j.p2.min(),status="可估计"))
        variants.append(j)
    v=pd.concat(variants,ignore_index=True);out(v,"dense_variants");out(pd.DataFrame(rows),"summary");out(pd.DataFrame(grid),"grid");out(pd.DataFrame(coverage),"variant_qc")
    print(pd.DataFrame(rows)[["id","pair_id","new_n","hm3_pp4","PP4","grid_strong","lead","direction","n95"]].to_string(index=False))

if __name__=="__main__":
    w=frozen();seg=blocks(w);out(w,"windows");out(seg,"segments")
    todo=[(r,seg) for r in M.to_dict("records") if not (T/(r["code"]+"_raw.tsv")).exists()]
    if todo:
        with ProcessPoolExecutor(max_workers=5) as e:list(e.map(extract,todo))
    analyze(w,seg)
