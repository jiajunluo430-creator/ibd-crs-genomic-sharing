"""Run the statistical revision against an existing, populated v1.0.1 project."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import sys
import pandas as pd

SOURCE = Path(__file__).resolve().parent
STAGES = ('check', 'selection', 'local', 'local-summary', 'dense', 'ld', 'annotation', 'all')
def parse_args():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage',choices=STAGES)
    parser.add_argument('--project',required=True,type=Path,help='Root of the populated original analysis project')
    parser.add_argument('--output',required=True,type=Path,help='A separate revision work directory')
    parser.add_argument('--rscript',default=os.getenv('HG_RSCRIPT') or shutil.which('Rscript') or r'D:\APP\R-4.5.2\bin\Rscript.exe')
    parser.add_argument('--chain',type=Path,help='UCSC hg19ToHg38.over.chain.gz')
    parser.add_argument('--eur-plink',type=Path,help='Directory with 1000G.EUR.QC.<chr>.bed/.bim/.fam')
    parser.add_argument('--pop-panel',type=Path,help='Phase 3 panel with columns sample and pop')
    parser.add_argument('--gtf',type=Path,help='Ensembl Homo_sapiens.GRCh37.75.gtf.gz')
    parser.add_argument('--plink',default=os.getenv('HG_PLINK') or shutil.which('plink'),help='PLINK 1.9 binary')
    return parser.parse_args()

def main():
    a=parse_args();root=Path(os.path.abspath(a.project)).resolve();output=Path(os.path.abspath(a.output)).resolve()
    if output==root or output in root.parents or output==SOURCE or SOURCE in output.parents:
        raise ValueError('Choose a separate revision output directory.')
    if root in output.parents and output.relative_to(root).parts[0] not in ('.tmp','revision_work'):
        raise ValueError('Within the original project, use a new directory under revision_work or .tmp.')
    if output.exists() and any(p.name not in ('local','dense') for p in output.iterdir()):
        raise ValueError('The output directory already contains unrelated files.')
    local=output/'local';dense=output/'dense'
    env=dict(os.environ, HG_PROJECT=str(root),HG_LOCAL=str(local),HG_DENSE=str(dense),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',LC_ALL='C',PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1')
    for k,v in [('HG_CHAIN',a.chain),('HG_EUR_PLINK',a.eur_plink),('HG_POP_PANEL',a.pop_panel),('HG_GTF',a.gtf),('HG_PLINK',a.plink)]:
        if v:env[k]=str(Path(os.path.abspath(v)).resolve())
    def path(key):
        if not env.get(key):raise ValueError('Supply '+key+' as a command option or environment variable.')
        return Path(env[key])
    def existing(paths):
        missing=[str(p) for p in paths if not p.is_file()]
        if missing: raise FileNotFoundError('Missing required input(s):\n'+'\n'.join(missing))
    def py(folder,file,*args):
        subprocess.run([sys.executable,str(SOURCE/folder/file),*map(str,args)],cwd=root,env=env,check=True)
    def rs(file,*args):
        subprocess.run([a.rscript,'--vanilla',str(file),*map(str,args)],cwd=root,env=env,check=True)
    sel_files=['config/rg_pair_manifest.tsv','scripts/10_screen_local_coloc.py','scripts/13_validate_robust_intervals.py','scripts/18_build_shared_credible_sets.py','scripts/51_summarize_lava_results.py','results/local_coloc_results.tsv','results/local_coloc_prior_sensitivity.tsv','results/robust_interval_registry.tsv','results/lava/lava_locus_registry_all.tsv','results/lava/lava_fdr_significant_results.tsv','results/lava/lava_targeted_overlap_asthma_sensitivity.tsv']
    if a.stage in ('check','all','selection'):existing([root/p for p in sel_files])
    if a.stage in ('check','all','dense'):
        manifest=pd.read_csv(root/'config/harmonization_manifest.tsv',sep='\t').head(5)
        existing([path('HG_CHAIN'),*[root/f for f in manifest.source_relpath]])
    if a.stage in ('check','all','ld'):
        existing([path('HG_POP_PANEL'),path('HG_PLINK'),*[path('HG_EUR_PLINK')/f'1000G.EUR.QC.{ch}.{ext}' for ch in (5,10,15) for ext in ('bim','bed','fam')]])
    if a.stage in ('check','all','annotation'):
        existing([path('HG_GTF'),*[root/'data/orthogonal/ibdverse'/f for f in ('S-BSST2944_DGE.zip','S-BSST2922_base_coloc.zip','IBDverse_multitissue_annotation.csv')],*[root/'results'/f for f in ('nasal_bulk_all_gene_differential_expression.tsv.gz','nasal_immune_genomewide_pseudobulk_de.tsv.gz','nasal_epithelial_genomewide_pseudobulk_de.tsv.gz')]])
    if a.stage in ('check','all','local'):
        lava=root/'data/processed/lava'; info=pd.read_csv(lava/'lava_input_info.tsv',sep='\t')
        existing([root/'software/LAVA/support_data/blocks_s2500_m25_f1_w200.GRCh37_hg19.locfile',*[lava/'sumstats'/f for f in info.filename],*[lava/f for f in ('lava_core_pairs.tsv','lava_sample_overlap_sources.tsv','lava_sample_overlap_intercepts.tsv')],*[root/'data/reference/lava_ukb_v1.1'/f'lava-ukb-v1.1_chr{ch}.{ext}' for ch in range(1,23) for ext in ('info','bcor')]])
    if a.stage=='check':
        subprocess.run([a.rscript,'--vanilla','-e', '''.libPaths(c("software/Rlib","R/library",.libPaths())); for (k in c("LAVA","coloc","susieR","data.table")) {stopifnot(requireNamespace(k,quietly=TRUE)); cat(k,as.character(packageVersion(k)),"\\n")}'''],cwd=root,check=True,env=env)
        print('Source files, external references and R packages are accessible.');return
    local.mkdir(exist_ok=True,parents=True);dense.mkdir(exist_ok=True,parents=True)
    if a.stage in ('selection','all'):py('local','select_regions.py','--variants')
    if a.stage in ('local','all'):
        existing([local/'targets.tsv'])
        py('local','select_regions.py','--split')
        targets=pd.read_csv(local/'targets.tsv',sep='\t')
        jobs=[('original',c) for c in sorted(targets.loc[targets.original15,'chr'].unique())]
        jobs += [('added',c) for c in sorted(targets.loc[~targets.original15,'chr'].unique())]
        jobs += [('stress',c) for c in sorted(targets.chr.unique())]
        jobs += [('scan',c) for c in range(1,23)]+[('b_stress',c) for c in range(1,23)]+[('pc',10)]
        for mode,ch in jobs:
            # Each R worker writes its result atomically after completing the whole chromosome.
            if not (local/f'{mode}_{ch:02d}.tsv').exists():rs(SOURCE/'local/lava_models.R',ch,mode)
    if a.stage in ('local','local-summary','all'):
        py('local','summarize_families.py');py('local','sample_sizes.py')
    if a.stage in ('dense','all'):
        existing([local/'aligned_supports.tsv'])
        py('coloc','dense.py');rs(SOURCE/'coloc/validate_abf.R')
    if a.stage in ('ld','all'):
        existing([dense/'summary.tsv',dense/'dense_variants.tsv'])
        rs(SOURCE/'coloc/lava_ld.R');py('coloc','ldprep.py');py('coloc','geometry.py')
        for focus in ('S07','S08','S09','S11','S06'):rs(SOURCE/'coloc/susie.R',focus)
        if (local/'pc_10.tsv').is_file():rs(SOURCE/'coloc/seed.R')
    if a.stage in ('annotation','all'):
        existing([dense/'summary.tsv',dense/'segments.tsv',local/'regions.tsv'])
        py('coloc','vep.py');py('coloc','annotation.py')
if __name__=='__main__': main()

