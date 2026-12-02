"""Fit univariate LDSC with the sum of group effective N, keeping all munged markers and Z scores."""
import argparse
import gzip
import os
from pathlib import Path
import re
import sys
import tempfile
from types import SimpleNamespace

import numpy as np
import pandas as pd
from scipy.stats import norm

LITERATURE = {
    'IBD': ((.005,.008,.010), 'Lothian all-age registry, IBD 0.784%', '10.1136/gutjnl-2019-318936'),
    'CD': ((.002,.003,.004), 'Lothian registry, CD 0.284%', '10.1136/gutjnl-2019-318936'),
    'UC': ((.003,.0045,.006), 'Lothian registry, UC 0.432%', '10.1136/gutjnl-2019-318936'),
    'CRS': ((.03,.06,.11), 'European population estimates differ by symptoms and objective criteria', '10.1111/j.1398-9995.2011.02646.x; PMID 30578880'),
    'CRSwNP': ((.01,.02,.04), 'Population nasal endoscopy in Sweden, nasal polyps 2.7%', 'PMID 12903683'),
    'CRSwNP_proxy': ((.01,.02,.04), 'Nasal polyposis proxy; population nasal endoscopy in Sweden, 2.7%', 'PMID 12903683'),
    'CRSsNP': ((.03,.06,.08), 'Korean population survey with endoscopy, CRSsNP 5.8%; illustrative for European cohorts', '10.1001/jamaoto.2015.3142'),
    'asthma': ((.065,.085,.11), 'Physician-diagnosed asthma in Helsinki, 6.6% to 10.9%', 'PMID 31344661'),
}

def split_groups(row):
    counts = [(int(c.replace(',','')),int(u.replace(',',''))) for c,u in
              re.findall(r'([\d,]+)/([\d,]+)',row.composition)]
    if not counts:
        counts = [(int(row.n_cases),int(row.n_controls))]
    if (sum(g[0] for g in counts),sum(g[1] for g in counts)) != (row.n_cases,row.n_controls):
        raise ValueError(f'Cohort counts disagree for {row.dataset_id}')
    return counts

class RunLog:
    def __init__(self):
        self.messages = []
    def log(self, message):
        self.messages.append(str(message))

def fit(project, row, n, temp, ldsc):
    source = project/'data/processed/ldsc/n_eff_primary'/(row.dataset_id+'.sumstats.gz')
    local = temp/(row.dataset_id+'.sumstats.gz')
    rows = 0
    with gzip.open(source,'rt') as old, gzip.open(local,'wt',compresslevel=1) as new:
        header = old.readline()
        assert header.strip().split() == ['SNP','A1','A2','Z','N']
        new.write(header)
        new_n = f'\t{n:.12f}\n'
        for line in old:
            fields,original_n = line.rstrip('\r\n').rsplit('\t',1)
            if not original_n or original_n in ('NA','nan'):
                new.write(line)
                continue
            if abs(float(original_n)-row.N_eff)>.002:
                raise ValueError(f'Unexpected varying original N: {row.dataset_id}')
            new.write(fields+new_n)
            rows += 1
    ld = str((project/'reference/eur_w_ld_chr').absolute())+os.sep
    opts = SimpleNamespace(h2=str(local),ref_ld_chr=ld,w_ld_chr=ld,ref_ld=None,w_ld=None,
        M=None,not_M_5_50=False,invert_anyway=False,samp_prev=None,pop_prev=None,
        intercept_h2=None,no_intercept=False,n_blocks=200,chisq_max=None,two_step=None,
        print_cov=False,print_delete_vals=False,overlap_annot=False,out=str(temp/row.dataset_id))
    logger = RunLog()
    result = ldsc.estimate_h2(opts,logger)
    message = next(m for m in logger.messages if 'After merging with regression SNP LD' in m)
    snps = int(re.search(r'(\d+) SNPs remain',message)[1])
    assert snps==row.n_ldsc_snps and rows>=snps
    local.unlink()
    return float(result.tot),float(result.tot_se),float(result.intercept),snps

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ('project','workbook','out'): ap.add_argument('--'+name,type=Path,required=True)
    args=ap.parse_args()
    project=args.project.absolute()
    sys.path.insert(0,str(project/'vendor'))
    from ldscore import sumstats, regressions
    data=pd.read_excel(args.workbook,sheet_name='S1b Heritability',header=3)
    results=[]
    args.out.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory() as scratch:
        for r in data.itertuples():
            groups=split_groups(r)
            n=sum(4*c*u/(c+u) for c,u in groups)
            assert np.isclose(n,r.N_eff_by_groups,rtol=1e-12)
            h,se,intercept,snps=fit(project,r,n,Path(scratch),sumstats)
            ks,evidence,source=LITERATURE[r.phenotype]
            for k in ks:
                factor=k**2*(1-k)**2/(.25*norm.pdf(norm.isf(k))**2)
                assert np.isclose(factor,regressions.h2_obs_to_liab(1,.5,k))
                results.append(dict(dataset=r.dataset_id,trait=r.phenotype,group_composition=r.composition,
                    group_status='Approximate: the IIBDGC group pools cohorts' if r.phenotype in ('IBD','CD','UC') else 'Reported constituent groups',
                    pooled_effective_N=r.N_eff,sum_effective_N=n,regression_snps=snps,
                    h2_totalN_observed=r.h2_observed_total,se_totalN_observed=r.h2_se_total,
                    h2_groupN_observed=h,se_groupN_observed=se,LDSC_intercept=intercept,
                    sample_prevalence=.5,population_prevalence=k,factor=factor,h2_liability=h*factor,
                    se_liability=se*factor,ci_lower=(h-1.96*se)*factor,ci_upper=(h+1.96*se)*factor,
                    prevalence_context=evidence,prevalence_source=source))
            print(r.dataset_id,snps,n,h,se,flush=True)
    pd.DataFrame(results).to_csv(args.out/'liability_h2.tsv',sep='\t',index=False)

if __name__=='__main__':
    main()

