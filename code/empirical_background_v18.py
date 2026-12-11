"""Optional matched-background rerun requiring allele-resolved background regions.

Provide background/manifest.csv with columns gene,cohort,chrom,start37,end37,
variants,ld. The last two columns name files relative to the manifest directory.
Variants must contain rsid,bx,sx,by,sy in LD array order, on the same effect allele.
The npz matrix must contain ld and rsid. Coordinates are inclusive GRCh37.
"""
from collections import defaultdict
from pathlib import Path
import argparse

import numpy as np
import pandas as pd

from target_v18 import RESULTS, adjust, as_omega, holm, ivw

# Canonical gene bounds in GRCh37, expanded by 250 kb plus an exclusion buffer.
TARGETS37 = {
    'HMGCR': (5, 74632993, 74657941),
    'PCSK9': (1, 55505221, 55530508),
    'LDLR': (19, 11200038, 11244496),
    'NPC1L1': (7, 44552134, 44580914),
}
BUFFER = 750_000
TOLERANCE = .30

def excluded(chrom, lo, hi):
    return any(chrom == gene_chrom and lo <= gene_end + BUFFER and hi >= gene_start - BUFFER
               for gene_chrom, gene_start, gene_end in TARGETS37.values())

def load_panel(path_csv, path_ld):
    d = pd.read_csv(path_csv)
    with np.load(path_ld, allow_pickle=False) as source:
        R = source['ld']
        if not np.array_equal(d.rsid.to_numpy(str), source['rsid']):
            raise ValueError(f'LD order mismatch in {path_ld}')
    if len(d) < 3 or R.shape != (len(d), len(d)) or not np.allclose(R, R.T) or not np.allclose(R.diagonal(), 1):
        raise ValueError(f'Invalid reference LD in {path_ld}')
    if not np.isfinite(d[['bx','sx','by','sy']]).to_numpy().all() or (d[['sx','sy']] <= 0).to_numpy().any():
        raise ValueError(f'Invalid associations in {path_csv}')
    return d, R

def statistic(d, R, method):
    covariance = as_omega(adjust(R,100), d.sy.to_numpy()) if method=='GIVW' else np.diag(d.sy.to_numpy()**2)
    v, se = ivw(-d.bx.to_numpy(), d.by.to_numpy()[:,None], covariance)
    return float(v[0]/se[0])

def main():
    parser=argparse.ArgumentParser(__doc__)
    parser.add_argument('manifest',type=Path)
    args=parser.parse_args()
    if not args.manifest.is_file():
        raise SystemExit('Matched genomic backgrounds are unavailable. Supply the allele-resolved background manifest and matrices. No empirical result was generated.')
    candidates=pd.read_csv(args.manifest).sort_values(['gene','cohort','chrom','start37','end37'])
    panel_rows={}
    totals=defaultdict(int)
    for row in candidates.itertuples():
        key=row.gene,row.cohort
        if key not in panel_rows:
            gene,cohort=key
            panel_rows[key]=load_panel(RESULTS/f'alignment_{gene}_{cohort}.csv',RESULTS/f'ld_{gene}_{cohort}.npz')
        totals[key]+=1
    rs=[]
    for key, (target,R_target) in panel_rows.items():
        gene,cohort=key
        panel=candidates.loc[(candidates.gene==gene) & (candidates.cohort==cohort)]
        region_counts=[]
        values={'IVW':[],'GIVW':[]}
        last_end={}
        target_F=np.mean((target.bx/target.sx)**2)
        for row in panel.itertuples():
            if row.start37<=last_end.get(row.chrom,-1) or excluded(row.chrom,row.start37,row.end37):
                continue
            d,R=load_panel(args.manifest.parent/row.variants,args.manifest.parent/row.ld)
            if len(d)!=len(target) or abs(np.mean((d.bx/d.sx)**2)/target_F-1)>TOLERANCE:
                continue
            # Require comparable average absolute off-diagonal LD before using a background panel.
            idx=np.triu_indices(len(d),1)
            if abs(np.mean(abs(R[idx]))-np.mean(abs(R_target[idx])))>.05:
                continue
            last_end[row.chrom]=row.end37
            region_counts.append((row.chrom,row.start37,row.end37))
            for method in values:
                values[method].append(statistic(d,R,method))
        for method, background in values.items():
            n=len(background)
            observed=statistic(target,R_target,method)
            k=int(np.sum(np.abs(background)>=abs(observed))) if n else 0
            rs.append(dict(gene=gene,cohort=cohort,method=method,candidates=totals[key],n=n,k=k,
                           observed_z=observed,background_tail_p=(k+1)/(n+1) if n else np.nan))
    out=pd.DataFrame(rs)
    for method,group in out.groupby('method'):
        if len(group)==8 and group.background_tail_p.notna().all():
            out.loc[group.index,'holm8']=holm(group.background_tail_p)
    out.to_csv(RESULTS/'empirical_matched_background_v18.csv',index=False)

if __name__=='__main__':
    assert excluded(5,74620000,74640000)
    assert not excluded(5,490000,1001393)
    main()

