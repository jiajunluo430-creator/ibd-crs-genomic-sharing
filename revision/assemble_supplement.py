from pathlib import Path
import json,re
import numpy as np
import pandas as pd
import argparse
import os
parser=argparse.ArgumentParser(description="Assemble the final supplementary results from existing statistical outputs.")
for name in ("project","local-results","dense-results","output"):
    parser.add_argument("--"+name,required=True,type=Path)
args=parser.parse_args()
root=Path(os.path.abspath(args.project));a=args.local_results;b=args.dense_results
sup=args.output.absolute()
if sup.exists() and any(sup.iterdir()):
    raise ValueError("Choose an empty directory for the reconstructed supplement.")
sup.mkdir(parents=True,exist_ok=True)
t=root/"tables";res=root/"results"
def rd(p):return pd.read_csv(p,sep='\t',low_memory=False)
def groupfiles(pattern):return pd.concat([rd(f) for f in sorted(b.glob(pattern))],ignore_index=True)
def sel(x,c):return x[c.split()].copy()
sources=rd(root/'config/harmonization_manifest.tsv').drop(columns=['source_relpath','analysis_relpath','schema'])
h=rd(a/'h2_table.tsv'); h['composition']=h.composition.str.replace('英国低深度 WGS','UK low-pass WGS',regex=False).str.replace('英国 HumanCoreExome','UK HumanCoreExome').str.replace('既往 IIBDGC','prior IIBDGC').str.replace('；',' / ').str.replace('FinnGen R12，对应端点的病例/对照。','FinnGen R12 endpoint-specific cases/controls').str.replace('UK Biobank 欧洲祖源表型结果。','UK Biobank European-ancestry GWAS')
replace={'反向':'Opposing','同向':'Concordant','可估计':'Estimable','基因内':'In gene','最近蛋白编码基因':'Nearest protein-coding gene','CD炎症回肠 vs 健康':'Inflamed CD ileum vs healthy','CD非炎症回肠 vs 健康':'Uninflamed CD ileum vs healthy','血':'Blood','跨组织':'Cross-tissue','直肠':'Rectum','末端回肠':'Terminal ileum','A全扫描':'A full scan','B全扫描':'B full scan','B在原1980项':'B in the original 1,980','A严格子集':'A strict subset','B严格子集':'B strict subset'}
replace['无']='None'
tabs=[]
def tab(name,desc,x,cols=None):
    if cols:x=sel(x,cols)
    x=x.copy()
    for col in x.select_dtypes(['str','object']):
        x[col]=x[col].replace(replace)
        if x[col].dropna().astype(str).str.contains(r'[\u4e00-\u9fff]').any():
            vals=x.loc[x[col].astype('str').str.contains(r'[\u4e00-\u9fff]',na=False),col].unique()
            raise ValueError((name,col,str(vals[:3])))
    tabs.append(dict(name=name,desc=desc,heads=list(x.columns),rows=json.loads(x.to_json(orient='values',double_precision=15)) if False else [[None if pd.isna(v) else (v.item() if isinstance(v,np.generic) else v) for v in row] for row in x.itertuples(index=False,name=None)]))
tab('S1a GWAS','Case and control counts are per GWAS. Core and contextual phenotypes can share cohorts and controls.',sources)
tab('S1b Heritability','Nominal total-N estimates are on the observed sample scale. The effective-N estimates use no prevalence conversion.',h,'dataset_id phenotype n_cases n_controls n_total N_eff N_eff_by_groups n_ldsc_snps h2_observed_total h2_se_total h2_observed_eff h2_se_eff intercept intercept_se composition')
tab('S1c Global correlations','All source and comparator estimates with their assigned family. Six primary pairs form one BH family.',rd(res/'ldsc_rg_results.tsv'),'mode pair_id family trait1_id trait2_id analysis_status rg se p q_bh_family cross_trait_intercept cross_trait_intercept_se')
tab('S1d Precision','Normal-approximation intervals and power of the six primary genome-wide comparisons.',rd(t/'Table_S11_global_rg_precision.tsv'),'pair_id rg se ci95_lower ci95_upper p_value q_bh_core_six minimum_detectable_abs_rg_80pct_power power_if_true_abs_rg_0_10 power_if_true_abs_rg_0_15 power_if_true_abs_rg_0_20')
ff=rd(a/'full.tsv')
tab('S2a Local scan','One row for each of 1,983 eligible pair–blocks. A assumes zero overlap. B uses LDSC intercepts. Missing estimates are NA.',ff,'pair_id locus chr start stop n_snp_A K_A p_phenotype_1 p_phenotype_2 eligible_strict_1e4 rho_A lo_A hi_A p_A q_full_A q_strict_A n_snp_B K_B rho_B lo_B hi_B p_B q_full_B q_strict_B q_full_B_attempted q_full_A_attempted q_B_within_original1980 q_B_fixed1980 warning')
fam=rd(a/'families.tsv');tab('S2b BH families','Attempts, finite P values and BH counts. Candidate and five-finding follow-up q values are post-selection summaries.',fam[~fam.family_model.str.startswith('original10')])
tab('S2c Candidate blocks','Window intersections in supporting phenotype pairs before restriction to finite bivariate results.',rd(a/'interval_blocks.tsv'),'candidate_interval_ids pair_id locus chr start stop n_snps n_pcs p_phenotype_1 p_phenotype_2 eligible_nominal eligible_strict_1e4 bivar_attempted rho p q_bh_core_family')
reg=rd(res/'lava/lava_locus_registry_all.tsv'); u=rd(res/'lava/lava_univariate_all.tsv')
for n in [1,2]:
    reg['_trait']=reg.pair_id.str.split('__').str[n-1]
    data=u[['pair_id','locus','phen','h2.obs']].rename(columns={'phen':'_trait','h2.obs':f'h2_trait{n}_observed'})
    reg=reg.merge(data,on=['pair_id','locus','_trait'],how='left',validate='one_to_one')
reg=sel(reg,'pair_id locus chr start stop n_snps n_pcs process_status h2_trait1_observed h2_trait2_observed p_phenotype_1 p_phenotype_2 eligible_nominal eligible_strict_1e4 bivar_attempted')
reg.to_csv(sup/'Supplementary_Scan_Blocks.tsv.gz',sep='\t',index=False,na_rep='NA')
tab('S3a GWAS windows','HapMap3 screen of all 601 pair–windows. Lead direction and selection are recorded separately.',rd(a/'screen.tsv'),'pair_id region_id chrom start end n_common_snps min_p_trait1 min_p_trait2 PP.H0.abf PP.H1.abf PP.H2.abf PP.H3.abf PP.H4.abf PP4_over_PP3_plus_PP4 top_shared_snp top_shared_snp_bp top_shared_direction_concordant overlaps_FUT2_plus_1Mb grid_strong grid_total selected')
tab('S3b HapMap3 priors','All nine settings in all 601 original windows.',rd(res/'local_coloc_prior_sensitivity.tsv'))
tab('S3d Initial source comparisons','Descriptive HapMap3 source and subtype comparisons within the four initially examined intervals only. Coordinates and original interval labels are retained.',rd(t/'Table_S2_frozen_interval_source_subtype_tests.tsv'),'interval_id exposure_id outcome_id outcome_label availability n_common_snps min_p_exposure min_p_outcome PP.H3.abf PP.H4.abf PP4_over_PP3_plus_PP4 top_shared_snp direction_concordant')
tab('S3e Initial asthma comparisons','Descriptive sinonasal–asthma HapMap3 colocalization in the four initially examined intervals. These participants overlap the primary GWAS.',rd(t/'Table_S3_frozen_interval_asthma_context.tsv'),'interval_id sinonasal_id sinonasal_label asthma_id n_common_snps min_p_sinonasal min_p_asthma PP.H3.abf PP.H4.abf PP4_over_PP3_plus_PP4 top_shared_snp direction_concordant')
rr=rd(a/'regions.tsv');rr['directions']=rr.directions.str.replace('同向','Concordant').str.replace('反向','Opposing');tab('S3c Merged intervals','Ten unions of physically overlapping selected windows. Coordinates are GRCh37.',rr,'interval_id chrom start end n_support supporting_core_pairs directions')
s=rd(b/'summary.tsv')
tab('S4a Dense coloc','Eighteen selected windows and two complete LAVA blocks. Aligned beta1 is bowel and beta2 is sinonasal. H4 weights condition on sharing.',s,'id analysis interval_id pair_id chrom start end n_hm3 hm3_pp4 old_lead old_lead_bp new_n PP0 PP1 PP2 PP3 PP4 ratio grid_strong lead lead37 lead38 effect other beta1 beta2 direction weight n95 old_retained old_rank changed minimum_p1 minimum_p2')
tab('S4b Dense priors','Twenty comparisons times nine settings. PP0–PP4 refer to the dense inputs. W is log-odds prior variance.',rd(b/'grid.tsv'))
tab('S4c SNP coverage','All HapMap3 input recovered in the selected windows. The additional block analyses have no original paired-window count.',rd(b/'HM3_recovery.tsv'))
tab('S4d H4 weight sets','Main-prior H4-conditional 95% cumulative weights for each analysis. Positions are forward GRCh37 and GRCh38.',rd(b/'H4_95.tsv'),'id pair_id interval_id snp bp371 bp381 ea1 oa1 beta1 beta2aligned weight rank cumulative PP4 block in_samepair_block')
tab('S4e Block alignment','Membership of leads and high-weight variants in matching LAVA blocks, with the total H4 weight inside each block.',rd(b/'geometry.tsv'))
early=rd(res/'approximate_shared_credible_sets.tsv').rename(columns={'in_trait1_cs95':'in_trait1_weight95','in_trait2_cs95':'in_trait2_weight95','in_shared_cs95':'in_shared_H4_weight95'})
tab('S4f Initial HapMap3 weights','HapMap3 single-signal SNP weights in the seven comparisons originally examined at four concordant intervals. S4a–e give the expanded dense comparisons.',early.drop(columns=['method','claim_boundary']))
dv=rd(b/'dense_variants.tsv').replace(replace).rename(columns={'bp371':'bp37_bowel','bp372':'bp37_nasal','bp381':'bp38_bowel','bp382':'bp38_nasal','ea1':'effect_allele_bowel','oa1':'other_allele_bowel','ea2':'effect_allele_nasal','oa2':'other_allele_nasal','beta2aligned':'beta_nasal_aligned'})
dv.to_csv(sup/'Supplementary_Dense_SNPs.tsv.gz',sep='\t',index=False,na_rep='NA')
tab('S5a External LD','Analysed SNPs, matched H4 weight, symmetry and eigenvalue checks for each phenotype reference.',rd(b/'refqc.tsv'))
tab('S5b SuSiE fits','Ten trait-specific fits. s is the RSS inconsistency diagnostic and max_abs_zres is the largest standardised residual.',groupfiles('S*_diagnostics.tsv'))
tab('S5c Components','Credible sets from the trait-specific SuSiE models. Component labels are within each fit.',groupfiles('S*_signals.tsv'))
tab('S5d Signal pairs','All 11 pairs, including low PP4. idx1 and idx2 identify the fitted components in the bowel and nasal models.',groupfiles('S*_pairs.tsv'))
tab('S5e Cross-window LD','Signed allelic correlations and squared correlations between chr5 lead variants by reference population.',rd(b/'chr5_ld.tsv'))
flags=[]
for f in sorted(b.glob('S??_*_flags.tsv')):
    z=rd(f);z['id']=f.name[:3];z['trait']=f.name.split('_')[1];flags.append(z)
tab('S5f LD flags','Flagged variants from the Z–LD diagnostic. Variants were retained in the fitted analyses.',pd.concat(flags,ignore_index=True))
tab('S5g UKB LD checks','Checks on the distributed LAVA LD encoding. Individual-level reference genotypes supplied signed LD for SuSiE.',rd(b/'lava_ld.tsv'))
mod=rd(a/'models.tsv');mod=mod[mod.family.isin(['main5','candidate21'])]
tab('S6a Matched models','A/B use two traits. C/D share a three-trait object before/after conditioning. Missing P values are retained. Three rows belong to both families.',mod,'family pair_id locus chr start stop model n_snp K rho lo hi p q_full q_strict q_finite q_attempted attempted estimable_P omega11 omega22 omega33 omega12 omega13 omega23 residual_gut residual_nose residual_cov warning')
tab('S6b PC retention','All four cumulative variance settings for both chromosome 10 findings, including the 99% default.',rd(a/'pc_10.tsv'),'pair_id locus pct n_snp K h2_gut h2_nose h2p_gut h2p_nose rho lo hi p warning')
tab('S6c Sampling matrices','Three-trait sampling correlation matrices. step is the displacement in standard errors of one raw off-diagonal intercept.',rd(a/'matrices.tsv'))
tab('S6d Scan perturbations','Five scan findings with scenario-specific BH across the complete finite scan. Perturbations are sensitivity scenarios.',rd(a/'main_stress.tsv'),'pair_id locus changed_intercept step n_snp_B K_B I12 R12 min_eigen rho lo hi p q_finite q_attempted attempted estimable_P')
tab('S6e Conditional perturbations','Scenario-specific conditional and unconditioned estimates in their named follow-up families. Invalid fits retain missing values.',rd(a/'triad_stress.tsv').query("family in ['main5','candidate21']"),'family pair_id locus model edge changed_intercept step n_snp K min_eigen valid rho lo hi p q_finite q_attempted attempted estimable_P residual_gut residual_nose warning')
tab('S6f Simulation checks','Default-settings simulation reproducibility for the two chromosome 10 pairs.',rd(b/'seed.tsv'))
dg=sel(h,'dataset_id intercept intercept_se').rename(columns={'dataset_id':'pair_or_trait'})
cr=rd(res/'ldsc_rg_results.tsv').drop_duplicates('pair_id')
cross=sel(cr,'pair_id cross_trait_intercept cross_trait_intercept_se').rename(columns={'pair_id':'pair_or_trait','cross_trait_intercept':'intercept','cross_trait_intercept_se':'intercept_se'})
tab('S6g LDSC intercepts','Source univariate and cross-trait intercepts and standard errors. The pair names in S6c identify entries used in the sampling matrices.',pd.concat([dg,cross],ignore_index=True))
tab('S7a Candidate genes','Thirteen positional candidates. Zero tests denotes lack of evaluable observations. C5orf56 is now CARINH.',rd(b/'gene_summary.tsv').drop(columns=['historical']))
tab('S7b Variant location','Gene-body overlaps and nearest coding genes in GRCh37 release 75.',rd(b/'lead_gene.tsv'))
tab('S7c Interval genes','All gene bodies overlapping the ten merged intervals.',rd(b/'interval_genes.tsv'))
tab('S7d Variant consequences','Allele-specific VEP annotations for the observed leads and transcripts.',rd(b/'vep.tsv'))
tab('S7e IBD eQTL','Both published leads map inside a merged interval. same_gut_windows identifies phenotype-matched windows. Empty match means none.',rd(b/'eqtl_inside.tsv').drop(columns=['.row']))
tab('S7f Full scan block genes','All overlapping gene bodies in LAVA blocks 887, 1377 and 1545 on GRCh37. This is positional annotation.',rd(t/'Table_S17_full_lava_block_genes_grch37.tsv'),'lava_locus chrom block_start_grch37 block_stop_grch37 supporting_significant_pairs gene_symbol ensembl_gene_id gene_biotype gene_start_grch37 gene_stop_grch37 strand fully_contained_in_block source source_url')
tab('S8a Ileal expression','Publisher differential-expression summaries. The main analysis uses the Full cohort, inflamed ileum and qvalue_bh_allcelltypes.',rd(b/'gut_expression.tsv'))
tab('S8b Nasal bulk','Candidate estimates across contrasts. q values were corrected across the source contrast transcriptome.',rd(b/'nasal_bulk.tsv').drop(columns=['evidence_role']))
tab('S8c Nasal pseudobulk','Donor-level candidate results. q values use all tested genes in the cell type and contrast.',rd(b/'nasal_sc.tsv').drop(columns=['evidence_role','interpretation']))
tab('S8d Eligible nasal units','Evaluable donor-level tests and numbers of contributing donors and genes.',rd(t/'Table_S9_nasal_sc_genomewide_test_registry.tsv').drop(columns=['evidence_role']))
tab('S9a Gene sets','Directional ileal consensus signatures, with their gene counts and disease state.',rd(t/'Table_S7_ibdverse_consensus_signatures.tsv'),'signature_name ibd_state intended_contrast broad_compartment signature_direction expected_nasal_direction n_genes median_abs_ibd_log2fc')
tab('S9b Gene-set summaries','Counts of direction-concordant results meeting within-family BH. Bulk denominators differ for the psoriasis comparator.',rd(t/'Table_4_correlation_aware_transcriptomic_robustness.tsv').drop(columns=['estimand_and_role']))
alltest=rd(res/'revision_correlation_aware_gene_set_results.tsv.gz');cam=rd(res/'revision_camera_gene_set_results.tsv.gz')
common='signature_id n_genes_tested estimated_intergene_correlation gene_set_direction p_value gene_set_method modality dataset celltype contrast same_anatomical_site n_test_samples n_reference_samples signature_definition resample_id ibd_state expected_nasal_direction direction_concordant analysis_family q_value_bh_analysis_family family_fdr_concordant test_unit'.split()
if 'gene_set_method' not in cam:cam['gene_set_method']='camera_competitive'
cam['gene_set_direction']=cam.camera_direction
fulltests=pd.concat([alltest[alltest.gene_set_method.str.startswith('fry')][common],cam.reindex(columns=common)],ignore_index=True)
tab('S9c Gene-set tests','Individual tests for strict, relaxed and psoriasis sets. The full machine-readable companion also includes every size-matched draw.',fulltests[fulltests.signature_definition!='size_matched_active_resample'])
fulltests.to_csv(sup/'Supplementary_Gene_Set_Tests.tsv.gz',sep='\t',index=False,na_rep='NA')
tab('S9d Matched draws','Results across 1,000 active-CD draws matched to uninflamed-CD set sizes.',rd(t/'Table_S14_size_matched_signature_resampling.tsv'))
tab('S9e Paired comparisons','Each draw compares active and uninflamed sets on the same eligible nasal units.',rd(res/'revision_size_matched_paired_comparison.tsv'))
mem=[]
for f,k in [('ibdverse_consensus_signature_membership.tsv','strict'),('ibdverse_relaxed_signature_membership.tsv','relaxed'),('non_gut_psoriasis_signature_membership.tsv','psoriasis')]:
    x=rd(res/f);x['definition']=k;mem.append(x)
m=pd.concat(mem,ignore_index=True)
m=m.drop(columns=[c for c in m if 'frozen' in c or c=='evidence_role'],errors='ignore')
tab('S9f Gene membership','Source genes in each intestinal or psoriasis signature. Alternatives reuse some genes and samples.',m)
pre=rd(t/'Table_S8_cross_organ_enrichment_all.tsv')
tab('S9g Preranked enrichment','Descriptive fgsea results. Gene permutation does not model intergene correlation. The source family P adjustments, normalized scores and leading edges are provided.',pre,'modality compartment dataset celltype contrast same_anatomical_site analysis_family signature_name ibd_state signature_direction expected_nasal_direction direction_concordant ES NES pval q_value_bh_analysis_family q_value_bh_all_cross_organ_tests family_fdr_concordant size n_signature_genes n_ranked_genes n_test_samples n_reference_samples leadingEdge')
le=rd(t/'Table_S10_recurrent_primary_leading_edge_genes.tsv').rename(columns={'n_primary_pass_rows':'n_qualifying_rows','proportion_primary_pass_rows':'fraction_of_qualifying_rows'})
tab('S9h Preranked leading edges','Gene recurrence within qualifying same-site, active-CD preranked comparisons. Counts reuse the fgsea tests in S9g.',le)
state=rd(res/'revision_active_uninflamed_comparison.tsv').drop(columns=['inference']).replace({'legacy_fgsea_gene_permutation':'preranked_fgsea_gene_permutation',np.inf:'Inf'})
state.loc[state.active_pass.eq(0)&state.comparator_pass.eq(0),'odds_ratio']=np.nan
tab('S9i State comparisons','Descriptive comparisons of correlated tests. The last row summarizes 1,000 matched draws. Inf denotes an unbounded odds ratio. The odds ratio is undefined when both groups have zero findings.',state)
tab('S9j Relaxed signatures','One-cell-type sensitivity definitions, with the same effect and adjusted-P cutoffs as the primary two-cell-type signatures.',rd(res/'ibdverse_relaxed_signature_summary.tsv'),'signature_name ibd_state intended_contrast broad_compartment signature_direction expected_nasal_direction n_genes median_abs_ibd_log2fc')
tabs.sort(key=lambda d:(int(re.match(r'S(\d+)',d['name'])[1]),d['name'].split()[0]))
idx=[['Table', 'Contents', 'Rows']]+[[d['name'],d['desc'],len(d['rows'])] for d in tabs]
for name,label,count in [('Supplementary_Scan_Blocks.tsv.gz','All six scans including ineligible or technically unavailable blocks with marginal h² where estimable.',len(reg)),('Supplementary_Dense_SNPs.tsv.gz','All harmonised common SNPs per analysis, original and aligned alleles and H4 weights.',len(dv)),('Supplementary_Gene_Set_Tests.tsv.gz','All fry and camera tests including the size-matched resamples actually evaluated by each method.',len(fulltests))]:idx.append([name,label,count])
tabs.insert(0,dict(name='Contents',desc='GRCh37 unless stated. NA denotes unavailable or inapplicable values. Suffixes A–D refer to statistical models only where specified.',heads=idx[0],rows=idx[1:]))

# User-facing wide views of the original matched-model and candidate count fields.
def sheet(prefix):return next(item for item in tabs if item["name"].startswith(prefix))
matched=sheet("S6a")
rows=[dict(zip(matched["heads"],row)) for row in matched["rows"]]
by_model={(r["pair_id"],r["locus"],r["model"]):r for r in rows if r["family"]=="candidate21"}
main={(r["pair_id"],r["locus"]) for r in rows if r["family"]=="main5"}
newrows=[]
for (pair,block,model),r in by_model.items():
    if model!="C":continue
    da=by_model[pair,block,"D"]
    newrows.append([r["chr"],block,pair,"Yes" if (pair,block) in main else "No",r["n_snp"],r["K"],r["rho"],r["lo"],r["hi"],r["p"],r["q_finite"],da["rho"],da["lo"],da["hi"],da["p"],da["q_finite"],da["q_attempted"],da["warning"] or "—"])
extra={"name":"S6h Candidate conditions","desc":"All 21 selected pair–blocks. C and D use identical SNPs and PCs. NA indicates failed estimation. The two D adjustments count 17 estimable P values or all 21 attempts.","heads":["Chromosome","LAVA block","Phenotype pair","Full-scan finding","Common SNPs","Common PCs","Unconditioned rho","Unconditioned CI low","Unconditioned CI high","Unconditioned P","Unconditioned q (21)","Conditioned rho","Conditioned CI low","Conditioned CI high","Conditioned P","Conditioned q (17)","Conditioned q (21)","Conditional warning"],"rows":sorted(newrows,key=lambda r:(r[0],r[1],r[2]))}
gf=sheet("S7a")
columns=[("gut_full_infl_sig","gut_full_infl_tested"),("nasal_bulk_same_sig","nasal_bulk_same_tested"),("nasal_sc_same_sig","nasal_sc_same_tested"),("eq_same_gut_strong","eq_same_gut")]
gd=pd.DataFrame(gf["rows"],columns=gf["heads"])
def counts(row):
    return [f"{int(row[x])} / {int(row[y])}" if row[y] else "—" for x,y in columns]
gn=[[("CARINH (C5orf56)" if row["symbol"]=="C5orf56" else row["symbol"]),*counts(row)] for _,row in gd.iterrows()]
gn.append(["All candidates",*counts(gd.select_dtypes(include="number").sum())])
genes={"name":"S7g Expression summary","desc":"For each positional candidate, findings / evaluable records. A dash means that no record was evaluable. Table S7a supplies the separate count fields.","heads":["Candidate","Inflamed ileum","Nasal bulk, same site","Nasal donor-level, same site","IBD–eQTL records"],"rows":gn}
for item,prefix in [(extra,"S7a"),(genes,"S8a")]:
    tabs.insert(next(i for i,b in enumerate(tabs) if b["name"].startswith(prefix)),item)
    contents=tabs[0]["rows"]
    contents.insert(next(i for i,row in enumerate(contents) if str(row[0]).startswith(prefix)),[item["name"],item["desc"],len(item["rows"])])
from openpyxl import Workbook
from openpyxl.styles import Font,PatternFill
from openpyxl.utils import get_column_letter
book=Workbook();book.remove(book.active)
for tabdata in tabs:
    sh=book.create_sheet(tabdata["name"]);sh.freeze_panes="A5"
    sh.append([tabdata["name"]]);sh.append([tabdata["desc"]]);sh.append([]);sh.append(tabdata["heads"])
    for row in tabdata["rows"]:sh.append([v if v is not None else "NA" for v in row])
    sh.auto_filter.ref=f"A4:{get_column_letter(len(tabdata['heads']))}{sh.max_row}"
    for cell in sh[4]:
        cell.font=Font(name="Arial",bold=True,color="FFFFFF")
        cell.fill=PatternFill("solid",fgColor="246760")
        sh.column_dimensions[cell.column_letter].width=max(15,min(len(cell.value)+3,40))
book.save(sup/"Supplementary_Tables.xlsx")
print(f"Created {len(tabs)} worksheets and three compressed tables in {sup}")
