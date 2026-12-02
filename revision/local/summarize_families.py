"""Assemble the round-two LAVA families after 64 and 65. All BH inputs are finite P values."""
from pathlib import Path
import os
import numpy as np
import pandas as pd

ROOT=Path(os.environ["HG_PROJECT"])
T=Path(os.environ["HG_LOCAL"])
K=["pair_id","locus"]
read=lambda path: pd.read_csv(path,sep="\t")


def stack(mode):
    return pd.concat([read(p) for p in sorted(T.glob(mode+"_[0-9][0-9].tsv"))],ignore_index=True)


def adjust(x,n=None):
    v=x.dropna().sort_values()
    assert v.between(0,1).all()
    values=v.to_numpy()*(len(v) if n is None else n)/np.arange(1,len(v)+1)
    return pd.Series(np.minimum.accumulate(values[::-1])[::-1].clip(0,1),index=v.index).reindex(x.index)


def labelled(x):
    out=x.copy()
    out["attempted"]=len(x); out["estimable_P"]=x.p.notna().sum()
    out["q_finite"]=adjust(x.p); out["q_attempted"]=adjust(x.p,len(x))
    return out


def save(x,name):
    x.to_csv(T/(name+".tsv"),index=False,sep="\t",na_rep="NA")


def summarize():
    fullreg=read(ROOT/"results/lava/lava_locus_registry_all.tsv")
    r=fullreg[fullreg.bivar_attempted].copy()
    tg=read(T/"targets.tsv")
    old=read(ROOT/"results/lava/lava_targeted_overlap_asthma_sensitivity.tsv").set_index(K)
    legacy=list(old[old.analysis_family.str.startswith("candidate")].index)
    a=r[K+["chr","start","stop","n_snps","n_pcs","eligible_strict_1e4","p_phenotype_1","p_phenotype_2",
           "rho","rho.lower","rho.upper","p","q_bh_core_family","q_bh_strict_subset"]].rename(columns={
               "n_snps":"n_snp","n_pcs":"K","rho.lower":"lo","rho.upper":"hi","q_bh_core_family":"q_full","q_bh_strict_subset":"q_strict"}).assign(model="A")
    b=stack("scan")
    scan=a.merge(b.drop(columns=["chr","model","r2_gut_asthma","r2_nose_asthma"]),on=K,validate="one_to_one",suffixes=("_A","_B"))
    assert len(scan)==len(a)==len(b)==1983
    assert (scan.n_snp_A==scan.n_snp_B).all() and (scan.K_A==scan.K_B).all()
    eq=lambda v,w:np.allclose(v,w,rtol=2e-6,atol=1e-12,equal_nan=True)
    assert eq(scan.rho_A,scan.rho_zero_check) and eq(scan.p_univ1,scan.p_phenotype_1) and eq(scan.p_univ2,scan.p_phenotype_2)
    assert (scan.p_univ1.lt(.05)&scan.p_univ2.lt(.05)).all()
    scan=scan.rename(columns={"q_full":"q_full_A","q_strict":"q_strict_A"})
    scan["q_full_B"]=adjust(scan.p_B)
    scan["q_full_B_attempted"]=adjust(scan.p_B,len(scan))
    scan["q_full_A_attempted"]=adjust(scan.p_A,len(scan))
    strict=scan.eligible_strict_1e4
    scan.loc[strict,"q_strict_B"]=adjust(scan.loc[strict,"p_B"])
    scan.loc[strict,"q_strict_B_attempted"]=adjust(scan.loc[strict,"p_B"],int(strict.sum()))
    matched=scan.p_A.notna()
    scan.loc[matched,"q_B_within_original1980"]=adjust(scan.loc[matched,"p_B"])
    scan.loc[matched,"q_B_fixed1980"]=adjust(scan.loc[matched,"p_B"],int(matched.sum()))
    assert strict.equals(scan.p_univ1.lt(1e-4)&scan.p_univ2.lt(1e-4))
    scan["original5"]=scan.q_full_A.lt(.05)
    scan=scan.merge(tg[K+["candidate"]],on=K,how="left"); scan["candidate"]=scan.candidate.eq(True)
    save(scan,"full")
    b=b.merge(scan[K+["q_full_B","q_strict_B"]],on=K).rename(columns={"q_full_B":"q_full","q_strict_B":"q_strict"})
    base=pd.concat([stack("original"),stack("added")],ignore_index=True)
    assert len(base)==2*len(tg) and not base.duplicated(K+["model"]).any()
    paired=base.set_index(K+["model"])[["n_snp","K"]].unstack()
    assert paired["n_snp"].C.equals(paired["n_snp"].D) and paired["K"].C.equals(paired["K"].D)
    for source,fields in [(b,{"rho":"overlap_rho","p":"overlap_p","lo":"overlap_ci_lower","hi":"overlap_ci_upper"}),
                          (base[base.model=="D"],{"rho":"asthma_conditioned_pcor","p":"asthma_conditioned_p","lo":"asthma_conditioned_ci_lower","hi":"asthma_conditioned_ci_upper"})]:
        check=source.set_index(K).loc[old.index]
        for col,orig in fields.items(): assert eq(check[col],old[orig]), (col,orig)
    phys=pd.concat([a,b,base],ignore_index=True).merge(tg[K+["main","candidate","original15","candidate_interval_ids"]],on=K,how="inner")
    assert len(phys)==4*len(tg)
    phys["old10"]=phys.set_index(K).index.isin(legacy)
    sets={"main5":"main","candidate21":"candidate","original10":"old10"}
    def families(x,inc_old=True):
        rows=[]
        for name,flag in sets.items():
            if name=="original10" and not inc_old: continue
            for _,g in x[x[flag]].groupby("model"):
                if len(g):rows.append(labelled(g).assign(family=name))
        return pd.concat(rows,ignore_index=True)
    targets=families(phys)
    save(targets,"models")
    frows=[]
    for label,pv,attempts in [("A全扫描",scan.p_A,1983),("B全扫描",scan.p_B,1983),
        ("B在原1980项",scan.loc[matched,"p_B"],1980),("A严格子集",scan.loc[strict,"p_A"],int(strict.sum())),
        ("B严格子集",scan.loc[strict,"p_B"],int(strict.sum()))]:
        q=adjust(pv); qa=adjust(pv,attempts)
        frows.append([label,attempts,len(q.dropna()),attempts-len(q.dropna()),int((q<.05).sum()),int((qa<.05).sum())])
    for (fn,model), g in targets.groupby(["family","model"],sort=False):
        frows.append([fn+" / "+model,len(g),int(g.p.notna().sum()),int(g.p.isna().sum()),int(g.q_finite.lt(.05).sum()),int(g.q_attempted.lt(.05).sum())])
    fam=pd.DataFrame(frows,columns=["family_model","attempted","estimable_P","missing_P","q_finite_lt05","q_attempted_lt05"])
    save(fam,"families")
    # For each physical LDSC intercept, change that intercept alone in every matrix
    # which contains it. Unaffected pair-blocks contribute their baseline P to BH.
    st=stack("stress")
    assert len(st)==len(tg)*12*2
    stbase=base.merge(tg[K+["main","candidate"]],on=K)
    stbase["old10"]=False
    st=st.merge(tg[K+["main","candidate"]],on=K);st["old10"]=False
    def edge_key(row):
        x,y=row.pair_id.split("__"); h="ASTHMA_META"
        return "__".join({"gut_nose":(x,y),"gut_asthma":(x,h),"nose_asthma":(y,h)}[row.edge])
    st["changed_intercept"]=st.apply(edge_key,axis=1)
    out=[]
    for (edge,step),chg in st.groupby(["changed_intercept","step"]):
        unaffected=stbase[~stbase.pair_id.isin(chg.pair_id)].assign(changed_intercept=edge,step=step,edge="unaffected")
        mix=pd.concat([chg,unaffected],ignore_index=True)
        assert len(mix)==len(stbase)
        z=families(mix,False)
        out.append(z)
    stress=pd.concat([families(stbase,False).assign(changed_intercept="base"),*out],ignore_index=True)
    save(stress,"triad_stress")
    mats=pd.concat([base,st]).drop_duplicates(["pair_id","edge","step"])
    mats["changed_intercept"]=np.where(mats.edge.eq("base"),"base",mats.changed_intercept)
    save(mats[["pair_id","edge","step","changed_intercept","I11","I22","I33","I12","I13","I23","R12","R13","R23","min_eigen","valid"]],"matrices")
    # Recalculate the full six-pair BH family for each change to one of the two
    # gut–CRSwNP intercepts represented in the original five discoveries.
    bs=stack("b_stress"); out=[]
    for (id,step),g in bs.groupby(["pair_id","step"]):
        ix=scan.pair_id==id; assert len(g)==ix.sum()
        pool=pd.concat([g,scan.loc[~ix,K+["p_B"]].rename(columns={"p_B":"p"})],ignore_index=True)
        assert len(pool)==1983
        pool=labelled(pool)
        # Display all five even when an intercept change leaves the point and P unchanged.
        top=scan[scan.original5].copy()
        top=top.merge(pool[K+["p","attempted","estimable_P","q_finite","q_attempted"]],on=K)
        top=top.merge(g[K+["rho","lo","hi","min_eigen","R12","I12"]],on=K,how="left")
        for key in ["rho","lo","hi"]:top[key]=top[key].fillna(top[key+"_B"])
        out.append(top.assign(changed_intercept=id,step=step))
    bst=pd.concat(out,ignore_index=True)
    assert len(bst)==40
    save(bst,"main_stress")
    print(fam.to_string(index=False))
    print(scan[scan.original5][K+["rho_A","p_A","q_full_A","rho_B","p_B","q_full_B","q_strict_B"]].to_string(index=False))


if __name__=="__main__":
    summarize()
