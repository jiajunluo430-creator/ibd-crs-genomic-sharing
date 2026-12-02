"""Round 2. Run from the project root. Stage direction-neutral regions and chromosome inputs."""
from pathlib import Path
import ast
import os
import sys
import pandas as pd
import numpy as np
from scipy.special import logsumexp

ROOT = Path(os.environ["HG_PROJECT"])
TMP = Path(os.environ["HG_LOCAL"])
RES = ROOT / "results"
TMP.mkdir(parents=True, exist_ok=True)


def read(path, **kw):
    return pd.read_csv(path, sep="\t", **kw)


def save(df, name):
    df.to_csv(TMP / f"{name}.tsv", sep="\t", index=False, na_rep="NA")


def select():
    # Script 13 executes its archived analysis at import. Load definitions above
    # the first executable study call without running the submission pipeline.
    source = ROOT / "scripts/13_validate_robust_intervals.py"
    tree = ast.parse(source.read_text(encoding="utf-8-sig"))
    fnames = {"read_tsv","true_mask","strict_core_rows","merge_registry"}
    tree.body = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in fnames]
    screen = {"pd":pd, "Path":Path, "CORE":RES/"local_coloc_results.tsv",
              "SENSITIVITY":RES/"local_coloc_prior_sensitivity.tsv"}
    exec(compile(tree,str(source),"exec"),screen)
    # Extract the labelling helper without executing the original scan script.
    labelling_path = ROOT / "scripts/51_summarize_lava_results.py"
    labelling = ast.parse(labelling_path.read_text(encoding="utf-8-sig"))
    labelling.body = [node for node in labelling.body if isinstance(node, ast.FunctionDef)
                      and node.name == "add_candidate_interval_labels"]
    lava = {"pd": pd}
    exec(compile(labelling, str(labelling_path), "exec"), lava)
    keys = ["pair_id", "region_id"]
    core = read(RES / "local_coloc_results.tsv")
    prior = read(RES / "local_coloc_prior_sensitivity.tsv")
    assert len(core) == 601 and len(prior) == 5409
    assert not prior.duplicated(keys + ["p1","p2","p12","prior_variance_W"]).any()
    grid = prior.groupby(keys).agg(grid_strong=("strong_screen","sum"), grid_total=("strong_screen","size"),
                                   min_grid_pp4=("PP.H4.abf","min"), min_grid_ratio=("PP4_over_PP3_plus_PP4","min"))
    tab = core.merge(grid, on=keys, validate="one_to_one")
    assert len(tab) == len(core) and tab.grid_total.eq(9).all()
    tab["selected"] = (tab.classification.eq("STRONG_SINGLE_CAUSAL_COLOC_SCREEN") & tab.grid_strong.eq(9)
                       & tab.min_p_trait1.lt(1e-5) & tab.min_p_trait2.lt(1e-5) & ~tab.overlaps_FUT2_plus_1Mb)
    tab["original"] = tab.selected & tab.top_shared_direction_concordant
    assert set(tab.loc[tab.original,"region_id"]) == set(screen["strict_core_rows"]().region_id)
    hits = tab[tab.selected].copy()
    old = read(RES / "robust_interval_registry.tsv")
    regions = []
    for x in screen["merge_registry"](hits):
        s = pd.DataFrame(x["supports"])
        top = s.loc[s["PP.H4.abf"].idxmax()]
        prior_ids = old.loc[(old.chrom==x["chrom"]) & (old.start<=x["end"]) & (old.end>=x["start"]), "interval_id"]
        iid = x["interval_id"].replace("L","R",1)
        hits.loc[hits.region_id.isin(s.region_id), "interval_id"] = iid
        regions.append(dict(interval_id=iid, chrom=x["chrom"], start=x["start"], end=x["end"],
                       n_support=len(s), supporting_core_pairs=";".join(sorted(set(s.pair_id))),
                       lead=top.top_shared_snp, PP4=top["PP.H4.abf"], original_interval=";".join(prior_ids),
                       directions=";".join(sorted(set(s.top_shared_direction_concordant.map({True:"same", False:"opposite"}))))))
    reg = pd.DataFrame(regions)
    original = read(RES/"lava/lava_locus_registry_all.tsv")
    intersect = original.loc[np.logical_or.reduce([(original.chr==r.chrom)&(original.start<=r.end)&(original.stop>=r.start) for r in reg.itertuples()])].copy()
    intersect = lava["add_candidate_interval_labels"](intersect, reg)
    intersect = intersect[intersect.candidate_supporting_pair].copy()
    families = read(RES/"lava/lava_fdr_significant_results.tsv")[["pair_id","locus","chr"]].assign(main=True)
    # Original S16b rule is finite bivariate results in supporting pair/block combinations.
    candidates = intersect[intersect.p.notna()][["pair_id","locus","chr","candidate_interval_ids"]].assign(candidate=True)
    targets = families.merge(candidates, how="outer",on=["pair_id","locus","chr"])
    old_t = read(RES/"lava/lava_targeted_overlap_asthma_sensitivity.tsv")
    targets = targets.merge(old_t[["pair_id","locus","seed","analysis_family"]],on=["pair_id","locus"],how="left",validate="one_to_one")
    targets["original15"] = targets.seed.notna()
    assert targets.original15.sum()==15
    targets = targets.sort_values(["original15","chr","locus","pair_id"],ascending=[False,True,True,True]).reset_index(drop=True)
    targets["seed"] = targets.seed.fillna(pd.Series(30260727+targets.locus+1000*targets.index)).astype(int)
    for col in ["main","candidate"]: targets[col] = targets[col].eq(True)
    for frame, name in [(tab,"screen"),(hits,"supports"),(reg,"regions"),(intersect,"interval_blocks"),(targets,"targets")]:
        save(frame,name)
    print("supports, intervals, unique targets, main, candidate",len(hits),len(reg),len(targets),targets.main.sum(),targets.candidate.sum(),flush=True)


def split():
    base = ROOT / "data/processed/lava"
    info = read(base / "lava_input_info.tsv")
    mapping = {}
    for c in range(1,23):
        ref = read(ROOT / f"data/reference/lava_ukb_v1.1/lava-ukb-v1.1_chr{c}.info", usecols=["SNP"])
        mapping.update(dict.fromkeys(ref.SNP,c))
        (TMP/f"chr{c}").mkdir(exist_ok=True)
    for row in info.itertuples():
        # Preserve the original numeric tokens; LAVA performs its own parsing and allele alignment.
        dt = read(base/"sumstats"/row.filename,dtype=str)
        chrom = dt.SNP.map(mapping)
        for c, part in dt.groupby(chrom):
            part.to_csv(TMP/f"chr{int(c)}"/(row.phenotype+".tsv"),sep="\t",index=False)
        print(row.phenotype,len(dt),int(chrom.notna().sum()),flush=True)
    info["filename"] = info.phenotype+".tsv"
    save(info,"input")


def variant_weights():
    # Import only the arithmetic helpers of scripts 10 and 18.
    namespace = dict(np=np, logsumexp=logsumexp, W=0.04, COMPLEMENT=dict(A="T",T="A",C="G",G="C"))
    for path,names in [("10_screen_local_coloc.py",{"allele_orientation"}),
                       (next(ROOT.glob("scripts/18*.py")).name,{"log_abf","posterior","credible_flags"})]:
        src = ROOT/"scripts"/path
        tree = ast.parse(src.read_text(encoding="utf-8-sig"))
        tree.body = [n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names]
        exec(compile(tree,str(src),"exec"),namespace)
    hits = read(TMP/"supports.tsv")
    pairmap = read(ROOT/"config/rg_pair_manifest.tsv").set_index("pair_id")
    data = {}
    cols = ["CHR","BP","SNP","A1","A2","BETA","SE"]
    for dataset in set(pairmap.loc[hits.pair_id,["trait1_id","trait2_id"]].values.ravel()):
        relevant = hits[hits.pair_id.map(lambda k:dataset in (pairmap.at[k,"trait1_id"],pairmap.at[k,"trait2_id"]))]
        pieces = []
        for chunk in read(ROOT/f"data/processed/locus/{dataset}.locus.tsv.gz",usecols=cols,chunksize=200000):
            inside = np.logical_or.reduce([(chunk.CHR==r.chrom)&chunk.BP.between(r.start,r.end) for r in relevant.itertuples()])
            pieces.append(chunk.loc[inside])
        data[dataset] = pd.concat(pieces)
    members = []
    for i,r in hits.iterrows():
        parts = []
        for column in ["trait1_id","trait2_id"]:
            x = data[pairmap.at[r.pair_id,column]]
            parts.append(x[(x.CHR==r.chrom)&x.BP.between(r.start,r.end)])
        joint = parts[0].merge(parts[1],on="SNP",suffixes=("_1","_2"))
        joint["flip"] = [namespace["allele_orientation"](s.A1_1,s.A2_1,s.A1_2,s.A2_2) for s in joint.itertuples()]
        joint=joint[joint.flip!=0].copy()
        assert len(joint)==r.n_common_snps
        joint["beta2_align"]=joint.BETA_2*joint.flip
        lw=namespace["log_abf"]
        prob=namespace["posterior"](lw(joint.BETA_1,joint.SE_1).to_numpy()+lw(joint.beta2_align,joint.SE_2).to_numpy())
        flag,rank=namespace["credible_flags"](prob)
        joint["H4_weight"],joint["rank_H4"]=prob,rank
        top=joint.loc[joint.rank_H4==1].iloc[0]
        assert top.SNP==r.top_shared_snp and (top.BETA_1*top.beta2_align>0)==r.top_shared_direction_concordant and np.isclose(top.H4_weight,r.top_shared_snp_posterior)
        for column,key in [("effect_allele","A1_1"),("other_allele","A2_1"),("beta_gut","BETA_1"),("beta_nose_aligned","beta2_align")]:
            hits.loc[i,column]=top[key]
        hits.loc[i,"n_SNP_H4_95"]=int(flag.sum())
        keep=joint.loc[flag,["SNP","BP_1","A1_1","A2_1","BETA_1","beta2_align","rank_H4","H4_weight"]].copy().sort_values("rank_H4")
        keep["cumulative_H4_weight"]=keep.H4_weight.cumsum()
        members.append(keep.assign(pair_id=r.pair_id,region_id=r.region_id,interval_id=r.interval_id))
    save(hits,"aligned_supports")
    save(pd.concat(members),"H4_weights")


if __name__ == "__main__":
    select()
    if "--split" in sys.argv:
        split()
    if "--variants" in sys.argv:
        variant_weights()
