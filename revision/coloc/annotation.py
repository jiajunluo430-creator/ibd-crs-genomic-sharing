from dense import T,ROOT,PRE,read,out,blocks
import numpy as np,pandas as pd,re,gzip,zipfile,json,io,os
from pathlib import Path

s=read(T/"summary.tsv");reg=read(PRE/"regions.tsv");hist={"BACH2","SH2B3","SMAD3","ZFP90"}
gtf=Path(os.environ["HG_GTF"])
genes=[]
with gzip.open(gtf,"rt",encoding="utf8") as f:
    for ln in f:
        if "\tgene\t" not in ln:continue
        a=ln.rstrip().split("\t")
        if a[0] not in set(map(str,s.chrom.unique())):continue
        meta=dict(re.findall(r'(\w+) "([^"]*)"',a[8]))
        genes.append(dict(chrom=int(a[0]),gene_id=meta["gene_id"],symbol=meta.get("gene_name",meta["gene_id"]),biotype=meta["gene_biotype"],
                          gene_start=int(a[3]),gene_end=int(a[4]),strand=a[6]))
gg=pd.DataFrame(genes); vp=[]; loci=[];chosen=[]
for r in s.itertuples():
    g=gg[gg.chrom==r.chrom].copy();g["distance"]=np.maximum(np.maximum(g.gene_start-r.lead37,r.lead37-g.gene_end),0)
    coding=g[g.biotype=="protein_coding"];dist=coding.distance.min()
    nearest=coding[coding.distance==dist]; overlap=g[g.distance==0]
    for b in pd.concat([overlap,nearest]).drop_duplicates("gene_id").itertuples():
        use=(r.analysis=="selected" and r.PP4>=.8 and r.ratio>=.8 and b.biotype=="protein_coding" and b.distance==dist)
        loc=dict(id=r.id,interval_id=r.interval_id,pair_id=r.pair_id,lead=r.lead,lead37=r.lead37,PP4=r.PP4,gene_id=b.gene_id,symbol=b.symbol,
                  biotype=b.biotype,relation="基因内" if b.distance==0 else "最近蛋白编码基因",distance=b.distance,expr_lookup=use)
        loci.append(loc)
        if use:chosen.append(loc)
    j=json.loads((T/("vep_"+r.lead+".json")).read_text())[0]
    assert str(j["seq_region_name"])==str(r.chrom) and j["start"]==r.lead37 and j["assembly_name"]=="GRCh37"
    al=j["allele_string"].split("/")
    comp=str.maketrans("ATCG","TAGC")
    candidates=[(r.effect,r.other),(r.effect.translate(comp),r.other.translate(comp))]
    # Prefer a contrast with the GRCh37 forward reference when both strands are theoretically compatible.
    avail=[a for a in candidates if set(a).issubset(al)]
    assert avail
    a=next((k for k in avail if al[0] in k),avail[0])
    for key in ["transcript_consequences","regulatory_feature_consequences","motif_feature_consequences","intergenic_consequences"]:
        for d in j.get(key,[]):
            alt=d.get("variant_allele")
            if alt not in a or alt==al[0]:continue
            vp.append(dict(id=r.id,lead=r.lead,lead37=r.lead37,forward_ref=al[0],tested_alt=alt,forward_gut_EA=a[0],
                feature_type=key,feature=d.get("transcript_id",d.get("regulatory_feature_id",d.get("motif_feature_id",None))),
                gene_id=d.get("gene_id"),symbol=d.get("gene_symbol"),biotype=d.get("biotype"),canonical=d.get("canonical",0)==1,
                consequence=" | ".join(d["consequence_terms"]),impact=d.get("impact"),amino_acids=d.get("amino_acids"),protein_pos=d.get("protein_start")))
out(pd.DataFrame(loci),"lead_gene");out(pd.DataFrame(vp),"vep")
ann=[]
for r in reg.itertuples():
    for b in gg[(gg.chrom==r.chrom)&(gg.gene_start<=r.end)&(gg.gene_end>=r.start)].itertuples():
        ann.append(dict(interval_id=r.interval_id,chrom=r.chrom,start=r.start,end=r.end,gene_id=b.gene_id,symbol=b.symbol,biotype=b.biotype,gene_start=b.gene_start,gene_end=b.gene_end,strand=b.strand))
out(pd.DataFrame(ann),"interval_genes")
ch=pd.DataFrame(chosen); ids=set(ch.gene_id)|set(gg[gg.symbol.isin(hist)].gene_id)
gene=gg[gg.gene_id.isin(ids)].copy().drop_duplicates("gene_id")
gene["historical"]=gene.symbol.isin(hist)
gene["intervals"]=[",".join(sorted(set(ch.loc[ch.gene_id==a,"interval_id"]))) for a in gene.gene_id]
gene["support_ids"]=[",".join(sorted(set(ch.loc[ch.gene_id==a,"id"]))) for a in gene.gene_id]
# Ensembl stable IDs bridge the GRCh37 release-75 names to newer study labels.
resource=ROOT/"data/orthogonal/ibdverse"
pc=read(ROOT/"results/nasal_bulk_all_gene_differential_expression.tsv.gz")
def loadzip(z,p,cols):
    with z.open(p) as a,gzip.open(a,"rt",encoding="utf8") as b:
        return pd.read_csv(b,sep="\t",usecols=cols)
gut=[]; aliases={}
cols=["gene","gene_symbol","log2fc","pvalue","cell_label","mean_cp10k","pct_1cp10k","n_cells","qvalue_bh_allcelltypes","qvalue_bh_percelltype"]
with zipfile.ZipFile(resource/"S-BSST2944_DGE.zip") as z:
    for p in z.namelist():
        if not p.endswith("disease_status_merged-de_results.tsv.gz"):continue
        df=loadzip(z,p,cols);df=df[df.gene.isin(ids)].copy()
        aliases.update(zip(df.gene,df.gene_symbol))
        df["cohort"]=re.search(r'cohort_(\w+?)-',p)[1]
        df["contrast"]="CD炎症回肠 vs 健康" if "exclude_CD-uninflamed" in p else "CD非炎症回肠 vs 健康"
        gut.append(df)
gut=pd.concat(gut);out(gut,"gut_expression");gene["study_symbol"]=gene.gene_id.map(aliases).fillna(gene.symbol)
# Current VEP symbols for the same stable IDs can also index nasal arrays (e.g. updated symbols).
vdf=pd.DataFrame(vp)
lookup={}
for b in gene.itertuples():
    for a in {b.symbol,b.study_symbol}|set(vdf[vdf.gene_id==b.gene_id].symbol.dropna()):lookup[a]=b.gene_id
def filter_nasal(d):
    df=d[d.gene.isin(lookup)].copy();df["gene_id"]=df.gene.map(lookup);return df
bulk=filter_nasal(pc);out(bulk,"nasal_bulk")
sc=pd.concat([filter_nasal(read(ROOT/("results/nasal_"+p+"_genomewide_pseudobulk_de.tsv.gz"))) for p in ["immune","epithelial"]]);out(sc,"nasal_sc")
annotation=pd.read_csv(resource/"IBDverse_multitissue_annotation.csv");alltypes=annotation.set_index("leiden")["Cell type"].to_dict()
tissues={"blood":"血","ct":"跨组织","r":"直肠","ti":"末端回肠"};eq=[]
with zipfile.ZipFile(resource/"S-BSST2922_base_coloc.zip") as z:
    for p in ["IBD.gz","CD.gz","UC.gz"]:
        d=loadzip(z,p,None);d=d[d.phenotype_id.isin(ids)].copy()
        eq.append(d)
eq=pd.concat(eq,ignore_index=True)
segs=read(T/"segments.tsv")
def locate(c,p):
    try:c=int(c);p=int(p)
    except (TypeError,ValueError):return None
    matches=segs[(segs.chrom==c)&(segs.a38<=p)&(segs.b38>=p)]
    vals={int(r.a37+p-r.a38 if r.strand=="+" else r.a37+r.b38-p) for r in matches.itertuples()}
    return vals.pop() if len(vals)==1 else None
from functools import lru_cache
locate=lru_cache(None)(locate)
eq["gwas37"]=[locate(c,p) for c,p in zip(eq.chr,eq.gwas_lead_pos)];eq["qtl37"]=[locate(c,p) for c,p in zip(eq.chr,eq.qtl_lead_pos)]
eq["matched_windows"]="";eq["same_gut_windows"]="";eq["matched_intervals"]=""
for r in reg.itertuples():
    geneids=ch.loc[ch.interval_id==r.interval_id,"gene_id"]
    m=eq.phenotype_id.isin(geneids)&(eq.chr.astype(str)==str(r.chrom))&eq.gwas37.between(r.start,r.end)&eq.qtl37.between(r.start,r.end)
    eq.loc[m,"matched_intervals"]+=r.interval_id.split("_")[0]+" "
for r in s[s.analysis=="selected"].itertuples():
    geneids=ch.loc[ch.interval_id==r.interval_id,"gene_id"]
    m=eq.phenotype_id.isin(geneids)&(eq.chr.astype(str)==str(r.chrom))&eq.gwas37.between(r.start,r.end)&eq.qtl37.between(r.start,r.end)
    eq.loc[m,"matched_windows"]+=r.id+" ";eq.loc[m&(eq.gwas_trait==r.pair_id.split("__")[0]),"same_gut_windows"]+=r.id+" "
eq["ratio"]=eq["PP.H4.abf"]/(eq["PP.H4.abf"]+eq["PP.H3.abf"]);eq["strong"]=(eq["PP.H4.abf"]>=.8)&(eq.ratio>=.8)
for k in ["matched_windows","same_gut_windows","matched_intervals"]:eq[k]=eq[k].str.strip()
def cellname(x):
    v=x.removeprefix("dMean__").removesuffix("_all");a,b=v.rsplit("_",1) if "_" in v else (v,"")
    return pd.Series([tissues.get(b,b),alltypes.get(a,a)])
eq[["tissue","celltype"]]=eq.condition_name.apply(cellname)
eq["study_symbol"]=eq.phenotype_id.map(gene.set_index("gene_id").study_symbol)
# Preserve weak and strong archived results when both leads land in an interval. Count all archive entries separately.
out(eq[eq.matched_intervals!=""],"eqtl_inside")
for b in gene.itertuples():
    i=b.Index;e=eq[eq.phenotype_id==b.gene_id];g=gut[gut.gene==b.gene_id];u=bulk[bulk.gene_id==b.gene_id];z=sc[sc.gene_id==b.gene_id]
    for label,df,q in [("gut_full_infl",g[(g.cohort=="Full")&(g.contrast=="CD炎症回肠 vs 健康")],"qvalue_bh_allcelltypes"),
           ("nasal_bulk",u,"q_value_all_genes_within_contrast"),("nasal_bulk_same",u[u.same_anatomical_site],"q_value_all_genes_within_contrast"),
           ("nasal_sc_same",z[z.same_anatomical_site],"q_value_bh_within_celltype_contrast"),("nasal_sc",z,"q_value_bh_within_celltype_contrast")]:
        gene.at[i,label+"_tested"]=df[q].notna().sum();gene.at[i,label+"_sig"]=(df[q]<.05).sum()
    for lab,m in [("archive",np.full(len(e),True)),("inside",e.matched_intervals!=""),("same_gut",e.same_gut_windows!="")]:
        gene.at[i,"eq_"+lab]=m.sum();gene.at[i,"eq_"+lab+"_strong"]=(m&e.strong).sum()
out(gene,"gene_summary")
print(gene[["symbol","study_symbol","intervals","gut_full_infl_tested","nasal_bulk_same_sig","nasal_sc_same_sig","eq_inside","eq_same_gut_strong"]].to_string(index=False))
print("tables",len(bulk),len(sc),len(gut),len(eq),sum(eq.matched_intervals!=""))
