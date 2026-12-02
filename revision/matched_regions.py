"""Matched background comparison of selected LAVA tests. Inputs are the published aggregate tables."""
import argparse
from pathlib import Path
from collections import Counter

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

REPLICATES=20000
SEED=20261202
THRESHOLDS=(.05,.01)
KEY=['pair_id','locus']
COV=['gut','nose','pc']

def prepare(book):
    def read(name):
        return pd.read_excel(book,sheet_name=name,header=3,na_values=['NA'])
    full=read('S2a Local scan')
    registry=read('S2c Candidate blocks')
    candidates=full.merge(registry[KEY].drop_duplicates(),on=KEY,validate='one_to_one')
    main=full[full.q_full_A<.05]
    assert len(full)==1983 and len(candidates)==21 and len(main)==5 and len(candidates.merge(main[KEY],on=KEY))==3
    assert set(map(tuple,main[KEY].values))==set(map(tuple,full.loc[full.q_full_B<.05,KEY].values))
    return full,registry,candidates,main

def get_neighbours(target,bg,design,kcol):
    features={}
    for pair,sub in bg.groupby('pair_id'):
        m=sub.set_index('locus')
        values=np.column_stack((-np.log10(m.p_phenotype_1),-np.log10(m.p_phenotype_2),np.log(m[kcol])))
        mu=values.mean(axis=0); sd=values.std(axis=0,ddof=1)
        assert np.all(sd>0) and np.isfinite(values).all()
        features[pair]=(pd.DataFrame((values-mu)/sd,index=m.index,columns=COV),mu,sd)
    groups=list(target.groupby('locus' if design=='joint block' else KEY,sort=True))
    units=[]; support=[]; neighbours=[]
    for _,g in groups:
        g=g.sort_values('pair_id'); block=int(g.locus.iloc[0]); pairs=tuple(g.pair_id)
        unit=str(block)+' '+','.join(pairs)
        eligible=sorted(set.intersection(*(set(features[p][0].index) for p in pairs)))
        if not eligible: raise ValueError('No complete background phenotype combination for '+unit)
        differences=[]; member_diag=[]
        for row in g.itertuples():
            grid,mu,sd=features[row.pair_id]
            obs=np.array([-np.log10(row.p_phenotype_1),-np.log10(row.p_phenotype_2),np.log(getattr(row,kcol))])
            z=(obs-mu)/sd; aligned=grid.loc[eligible].to_numpy()
            differences.append(aligned-z)
            outside=(z<aligned.min(axis=0))|(z>aligned.max(axis=0))
            member_diag.append((row,z,outside,aligned.min(axis=0),aligned.max(axis=0)))
        delta=np.array(differences)
        distances=np.sqrt(np.mean(delta**2,axis=(0,2)))
        ranks=np.lexsort((eligible,distances))
        selected=np.array(eligible)[ranks[:20]]
        for j,(row,z,outside,low,high) in enumerate(member_diag):
            support.append(dict(target_unit=unit,target_block=block,pair_id=row.pair_id,
                background_blocks_available=len(eligible),nearest_distance=distances[ranks[0]],
                nearest_pair_distance=np.sqrt(np.mean(delta[j,ranks[0]]**2)),
                outside_covariates=','.join(np.array(COV)[outside]) or 'none',
                closest_over_one_SD_RMS=bool(distances[ranks[0]]>1),
                **{f'{v}_{pos}':arr[l] for l,v in enumerate(COV) for pos,arr in [('target_z',z),('background_min_z',low),('background_max_z',high)]}))
        sub=bg.set_index(KEY)
        pcol='p_'+kcol[-1]
        scores=np.array([[sum(sub.at[(p,b),pcol]<cut for p in pairs) for cut in THRESHOLDS] for b in selected])
        for rank,b in enumerate(selected):
            neighbours.append(dict(target_unit=unit,background_block=int(b),rank=rank+1,
                distance=distances[ranks[rank]],matched_comparisons=len(pairs),
                nominal_05=int(scores[rank,0]),nominal_01=int(scores[rank,1])))
        units.append((selected,scores))
    return units,support,neighbours

def draw(units,k,seed):
    rng=np.random.default_rng(seed)
    pools=[u[:k] for u,_ in units]
    union=np.unique(np.concatenate(pools))
    feasible=np.array([np.isin(union,pool) for pool in pools])
    rr,cc=linear_sum_assignment(~feasible)
    if len(rr)!=len(pools) or not feasible[rr,cc].all():
        return None,0
    counts=[];accepted=0;proposed=0
    while accepted<REPLICATES:
        size=4096
        pick=[rng.integers(0,len(u),size=size) for u in pools]
        phys=np.column_stack([u[idx] for u,idx in zip(pools,pick)])
        valid=np.all(np.diff(np.sort(phys,axis=1),axis=1)!=0,axis=1)
        values=sum(scores[idx] for (_,scores),idx in zip(units,pick))
        counts.append(values[valid]); accepted+=int(valid.sum());proposed+=size
        if proposed>=20_000_000 and accepted<REPLICATES: raise RuntimeError('Insufficient distinct-block draws')
    return np.vstack(counts)[:REPLICATES],accepted/proposed

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('workbook',type=Path);ap.add_argument('out',type=Path)
    a=ap.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    full,registry,targ,main5=prepare(a.workbook)
    selected=set(map(tuple,registry[KEY].values))|set(map(tuple,main5[KEY].values))
    masked_blocks=set(registry.locus)|set(main5.locus)
    summary=[];quality=[];ranks=[];freq=[]
    keys_main=set(map(tuple,main5[KEY].values))
    for im,model in enumerate(('B','A')):
        for ix,exclusion in enumerate(('physical block','phenotype pair and block')):
            allowed=(~full.locus.isin(masked_blocks) if ix==0 else ~pd.Series([tuple(r) in selected for r in full[KEY].values],index=full.index))
            bg=full[allowed & full['p_'+model].notna()].copy()
            for iset,subset in enumerate(('all 21','excluding 3 scan findings')):
                target=targ if not iset else targ.loc[[tuple(r) not in keys_main for r in targ[KEY].values]]
                assert len(target)==(21,18)[iset] and target['p_'+model].notna().all()
                for idesign,design in enumerate(('joint block','individual row')):
                    labels=dict(model=model,subset=subset,matching=design,exclusion=exclusion)
                    units,support,neighbours=get_neighbours(target,bg,design,'K_'+model)
                    quality.extend([{**labels,**row} for row in support])
                    ranks.extend([{**labels,**row} for row in neighbours])
                    for ik,k in enumerate((10,5,20)):
                        seed=np.random.SeedSequence([SEED,im,ix,iset,idesign,k])
                        draws,fraction=draw(units,k,seed)
                        for t,threshold in enumerate(THRESHOLDS):
                            obs=int((target['p_'+model]<threshold).sum())
                            row=dict(**labels,k=k,threshold=threshold,n_targets=len(target),
                                physical_targets=target.locus.nunique(),matching_units=len(units),
                                background_rows=len(bg),neighbours_min=min(min(k,len(u)) for u,_ in units),
                                neighbours_max=max(min(k,len(u)) for u,_ in units),observed=obs)
                            if draws is None:
                                summary.append(dict(**row,replicates=0,status='No distinct assignment'));continue
                            c=draws[:,t];counts=Counter(c)
                            summary.append(dict(**row,replicates=len(c),acceptance_fraction=fraction,
                                expected=c.mean(),lower=np.quantile(c,.025,method='inverted_cdf'),
                                median=np.median(c),upper=np.quantile(c,.975,method='inverted_cdf'),
                                tail=(np.sum(c>=obs)+1)/(len(c)+1),status='Estimated'))
                            freq.extend([dict(**labels,k=k,threshold=threshold,count=i,draws=counts[i]) for i in range(len(target)+1)])
    for fn,records in [('matched_summary',summary),('matched_support',quality),('matched_neighbours',ranks),('matched_distributions',freq)]:
        pd.DataFrame(records).to_csv(a.out/(fn+'.tsv'),sep='\t',index=False)
    strict=full.loc[(full.q_strict_A<.05)|(full.q_strict_B<.05)].copy()
    strict['full_scan_finding']=strict.q_full_A<.05
    strict.to_csv(a.out/'strict_significant.tsv',sep='\t',index=False)
if __name__=='__main__':
    main()

