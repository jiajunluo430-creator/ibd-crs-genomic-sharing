"""Combine the base supplementary workbook and the final sensitivity output tables."""
import argparse
import csv
import json
from pathlib import Path

from openpyxl import load_workbook
import pandas as pd

EXTRA = {
    'S1e Liability h2':('liability_h2','LDSC refitted using the sum of reported group effective sample sizes. Population prevalences are assumptions. Intervals condition on each assumed prevalence. The earlier IIBDGC group pools cohorts.'),
    'S2d Strict associations':('strict_significant','All comparisons significant in either strict family of 117. Full-scan q and strict-subset q are shown separately for both models. All five full-scan findings are included.'),
    'S2e Matched comparisons':('matched_summary','Counts below each nominal threshold, background mean and central 95% of draws, and descriptive upper-tail fraction. Primary design: B, joint physical blocks, physical exclusion, ten neighbours.'),
    'S2f Matching support':('matched_support','Matching support by target and trait pair. Standardized coordinates use background means and sample SDs. Outside-range flags and distance are diagnostics; all targets were retained.'),
    'S2g Matched neighbours':('matched_neighbours','Top 20 ranked background blocks for each target unit and design. The first 5, 10 or 20 were used according to the setting. Ties were resolved by ascending block number.'),
    'S2h Count distributions':('matched_distributions','Frequency of every possible count across 20,000 accepted draws per setting. In joint matching, one distinct background block supplies all comparisons for each target block.'),
    'S5h Retained LD':('retained_LD','Five full-scan comparisons. Diagnostics compare the full distributed UK Biobank LD matrices with the native LAVA 99% retained components. The whitening error is max absolute deviation from identity.'),
}
RENAME={'S3d Initial source comparisons':'S3d Concordant sources','S3e Initial asthma comparisons':'S3e Concordant asthma','S4f Initial HapMap3 weights':'S4f Concordant HapMap3 weights'}
def clean(v):
    if isinstance(v,str):
        return (v.replace('seven initially examined','seven concordant-screen').replace('originally examined','concordant-screen')
                .replace('initially examined','concordant-screen').replace('initial four','four concordant-screen'))
    return v

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ('base','results','json'): parser.add_argument(key,type=Path)
    args=parser.parse_args()
    wb=load_workbook(args.base,read_only=True,data_only=True)
    tabs=[]
    for name in wb.sheetnames[1:]:
        lines=iter(wb[name].values);next(lines);descr=clean(next(lines)[0]);next(lines)
        heads=list(next(lines))
        rows=[[clean(x) for x in row] for row in lines]
        tabs.append(dict(name=RENAME.get(name,name),desc=descr,heads=heads,rows=rows))
    wb.close()
    for name,(file,desc) in EXTRA.items():
        df=pd.read_csv(args.results/(file+'.tsv'),sep='\t',keep_default_na=False)
        if file=='strict_significant':
            df=df[['pair_id','locus','chr','start','stop','full_scan_finding','rho_A','lo_A','hi_A','p_A','q_full_A','q_strict_A','rho_B','lo_B','hi_B','p_B','q_full_B','q_strict_B']]
        tabs.append(dict(name=name,desc=desc,heads=list(df.columns),rows=[list(row) for row in df.itertuples(index=False,name=None)]))
    tabs.sort(key=lambda t:t['name'].split()[0])
    index=dict(name='Contents',desc='GRCh37 unless stated. NA denotes unavailable or inapplicable values. A and B refer to the zero-overlap and overlap-adjusted scans where specified.',
               heads=['Table','Contents','Rows'],rows=[[t['name'],t['desc'],len(t['rows'])] for t in tabs])
    args.json.write_text(json.dumps([index,*tabs],ensure_ascii=False,allow_nan=False,separators=(',',':')),encoding='utf8')
if __name__=='__main__':
    main()

