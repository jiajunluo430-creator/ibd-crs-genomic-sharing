from pathlib import Path
import os
import pandas as pd
import numpy as np
T=Path(os.environ["HG_LOCAL"])
def src(name): return pd.read_csv(name,sep="\t")
h=src("results/ldsc_h2_results.tsv")
h=h[h['mode']=="n_total_sensitivity"].merge(h[h['mode']=="n_eff_primary"][["dataset_id","h2_observed","h2_se"]],on="dataset_id",suffixes=("_total","_eff"))
h["N_eff"]=4*h.n_cases*h.n_controls/h.n_total; h["case_fraction"]=h.n_cases/h.n_total
grouped={"IBD":("英国低深度 WGS 3,300/3,650；英国 HumanCoreExome 8,860/9,495；既往 IIBDGC 12,882/21,770",[(3300,3650),(8860,9495),(12882,21770)]),
   "CD":("英国低深度 WGS 1,974/3,650；英国 HumanCoreExome 4,264/9,495；既往 IIBDGC 5,956/14,927",[(1974,3650),(4264,9495),(5956,14927)]),
   "UC":("英国低深度 WGS 1,326/3,650；英国 HumanCoreExome 4,072/9,495；既往 IIBDGC 6,968/20,464",[(1326,3650),(4072,9495),(6968,20464)]),
   "CRSwNP":("FinnGen R9 6,255/321,372；UKB 3,371/364,230",[(6255,321372),(3371,364230)]),
   "CRSsNP":("FinnGen R9 13,534/321,372；UKB 1,914/364,230",[(13534,321372),(1914,364230)]),
   "asthma":("FinnGen R9 42,163/321,372；UKB 29,318/364,230",[(42163,321372),(29318,364230)])}
def cohort(r):
    if r.phenotype in grouped:return grouped[r.phenotype]
    if "FINNGEN" in r.dataset_id:return ("FinnGen R12，对应端点的病例/对照。",[(r.n_cases,r.n_controls)])
    return ("UK Biobank 欧洲祖源表型结果。",[(r.n_cases,r.n_controls)])
h["composition"]=[cohort(r)[0] for r in h.itertuples()]
h["N_eff_by_groups"]=[sum(4*c*n/(c+n) for c,n in cohort(r)[1]) if cohort(r)[1] else np.nan for r in h.itertuples()]
h.to_csv(T/"h2_table.tsv",sep="\t",index=False)
