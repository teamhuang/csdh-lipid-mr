"""Recompute the v17d regional panels with harmonized, signed 1000G EUR LD."""
import argparse
import gzip

import numpy as np
import pandas as pd
from scipy.stats import norm

from fetch_regions import ROOT, INPUT, WINDOWS

ARCHIVE = ROOT / 'inputs' / 'archive'
RESULTS = ROOT / 'results'
CAPS = (20, 50, 100, 200)
B = 20_000
RNG = np.random.default_rng(20261212)
PALINDROMES = {'AT', 'TA', 'CG', 'GC'}

def keep_index(frame, names):
    return frame.loc[frame.rsid.isin(names)].drop_duplicates(subset=['rsid'], keep=False).set_index('rsid')

def exposure(gene, names):
    frame = pd.read_csv(INPUT / f'glgc_{gene}.tsv.gz', sep='\t').rename(columns={
        'rsID': 'rsid', 'CHROM': 'chr37', 'POS_b37': 'pos37', 'REF': 'ref_x',
        'ALT': 'alt_x', 'POOLED_ALT_AF': 'eaf_x', 'EFFECT_SIZE': 'bx', 'SE': 'sx'})
    return keep_index(frame[['rsid', 'chr37', 'pos37', 'ref_x', 'alt_x', 'eaf_x', 'bx', 'sx']], names)

def finngen(gene, names):
    frame = pd.read_csv(INPUT / f'finn_{gene}.tsv.gz', sep='\t').rename(columns={
        '#chrom': 'chr38', 'pos': 'pos38', 'rsids': 'rsid', 'ref': 'ref_y',
        'alt': 'alt_y', 'beta': 'by', 'sebeta': 'sy', 'af_alt': 'eaf_y'})
    frame['rsid'] = frame.rsid.str.split(',')
    return keep_index(frame.explode('rsid')[['rsid', 'chr38', 'pos38', 'ref_y', 'alt_y', 'by', 'sy', 'eaf_y']], names)

def genotype(gene, x):
    path = INPUT / f'kg_{gene}.tsv.gz'
    desired = {(int(row.pos37), row.ref_x, row.alt_x): rs for rs, row in x.iterrows()}
    vectors = {}
    with gzip.open(path, 'rt', encoding='utf8') as f:
        f.readline()
        for line in f:
            row = line.rstrip('\n').split('\t')
            pos, a, b = int(row[1]), row[3], row[4]
            direct = (pos, a, b)
            reverse = (pos, b, a)
            genotype_key = direct if direct in desired else reverse
            if genotype_key not in desired:
                continue
            dosages = np.array([gt.count('1') if '.' not in gt else np.nan for gt in row[9:]], dtype=float)
            if genotype_key == reverse:
                dosages = 2 - dosages
            vectors[desired[genotype_key]] = dosages
    return vectors


def mvp_outcome(rows, exposure_table):
    if rows is None:
        return None
    rows = rows.copy()
    results = []
    by_id = {str(k): v for k, v in rows.groupby('SNP_ID')}
    for rs, x in exposure_table.iterrows():
        # Join by rsID and verify both alleles across sources.
        candidates = by_id.get(rs)
        if candidates is None:
            continue
        candidates = candidates.loc[
            ((candidates.ref == x.ref_x) & (candidates.alt == x.alt_x))
            | ((candidates.ref == x.alt_x) & (candidates.alt == x.ref_x))]
        if len(candidates) != 1:
            continue
        row = candidates.iloc[0]
        interval = str(row.ci).strip('[]()').replace(';', ',')
        try:
            lo, hi = map(float, interval.split(','))
            se = (np.log(hi) - np.log(lo)) / (2 * norm.ppf(.975))
        except ValueError:
            raise ValueError(f'Unrecognized MVP CI encoding {row.ci!r}')
        if row.ea not in (row.alt, row.ref):
            continue
        results.append(dict(rsid=rs, ref_y=row.ref if row.ea == row.alt else row.alt,
                            alt_y=row.ea, eaf_y=row.af, by=np.log(row['or']), sy=se))
    return pd.DataFrame(results, columns=['rsid','ref_y','alt_y','eaf_y','by','sy']).set_index('rsid')

def harmonized(x, y, vectors):
    data = x.join(y, how='inner')
    same = (data.alt_x == data.alt_y) & (data.ref_x == data.ref_y)
    swapped = (data.alt_x == data.ref_y) & (data.ref_x == data.alt_y)
    data = data.loc[same | swapped].copy()
    flip = swapped.loc[data.index]
    data.loc[flip, 'by'] *= -1
    data.loc[flip, 'eaf_y'] = 1 - data.loc[flip, 'eaf_y']
    uncertain_palindrome = (data.ref_x + data.alt_x).isin(PALINDROMES) & data.eaf_x.between(.42, .58)
    data = data.loc[(abs(data.eaf_x - data.eaf_y) < .20) & ~uncertain_palindrome & (data.sy > 0)]
    data = data.loc[data.index.isin(vectors)].copy()
    D = np.stack([vectors[rs] for rs in data.index], axis=1)
    mean = np.nanmean(D, axis=0)
    D = np.where(np.isnan(D), mean, D)
    usable = (D.std(axis=0) > 0) & (abs(mean / 2 - data.eaf_x.to_numpy()) < .20)
    data['eaf_kg'] = mean / 2
    return data.iloc[usable].copy(), D[:, usable]

def adjust(R, cap):
    eigenvalues, U = np.linalg.eigh(R)
    floored = np.maximum(eigenvalues, eigenvalues[-1] / cap)
    R2 = (U * floored) @ U.T
    return R2 / np.sqrt(np.outer(R2.diagonal(), R2.diagonal()))

def as_omega(R, sy):
    return R * np.outer(sy, sy)

def ivw(bx, values, omega):
    whiten = np.linalg.cholesky(omega)
    x = np.linalg.solve(whiten, bx)
    ys = np.linalg.solve(whiten, values)
    information = x @ x
    slopes = x @ ys / information
    residual = ys - np.outer(x, slopes)
    Q = (residual ** 2).sum(axis=0)
    df = len(x) - 1
    se = np.sqrt(np.maximum(1.0, Q / df) / information)
    return slopes, se

def holm(values):
    p = np.asarray(values)
    rank = np.argsort(p)
    ans = np.zeros_like(p)
    ans[rank] = np.clip(np.maximum.accumulate(p[rank] * np.arange(len(p), 0, -1)), 0, 1)
    return ans

def run(designs, variant_rows, gene, cohort, dat, D):
    sy = dat.sy.to_numpy(dtype=float)
    bx = -dat.bx.to_numpy(dtype=float)
    y = dat.by.to_numpy(dtype=float)
    R = np.corrcoef(D, rowvar=False)
    spectrum, U = np.linalg.eigh(R)
    issues = ('%.4g' % spectrum[0], '%.4g' % spectrum[-1])
    raw_chol = (U * np.sqrt(np.maximum(spectrum, 0))) @ U.T
    errors = (sy[:, None] * raw_chol) @ RNG.standard_normal((len(bx), B))
    values = np.column_stack([y, errors])
    configurations = [('IVW on GIVW SNPs', np.diag(sy**2), bx, values)]
    for cap in CAPS:
        reg = adjust(R, cap)
        configurations.append((f'GIVW condition floor {cap}', as_omega(reg, sy), bx, values))
    if spectrum[0] > 1e-8:
        configurations.append(('GIVW unregularized', as_omega(R, sy), bx, values))
    # Weighted PCA-MR uses the exposure/certainty-weighted LD matrix to select axes.
    pca_ld = adjust(R, 100)
    weighted = (bx / sy)[:, None] * pca_ld * (bx / sy)
    weights, U = np.linalg.eigh(weighted)
    weights, U = weights[::-1], U[:, ::-1]
    retained = max(2, np.searchsorted(np.cumsum(weights) / weights.sum(), .99) + 1)
    basis = U[:, :retained]
    configurations.append(('Weighted PCA-MR 99%', basis.T @ as_omega(pca_ld, sy) @ basis, basis.T @ bx, basis.T @ values))
    for method, omega, x, target in configurations:
        estimate, se = ivw(x, target, omega)
        z = estimate / se
        observed = abs(z[0])
        tail = int(np.sum(np.abs(z[1:]) >= observed))
        designs.append(dict(gene=gene, cohort=cohort, method=method, n_snp=len(bx), rank=len(x),
                            beta=estimate[0], se=se[0], OR=np.exp(estimate[0]),
                            lo=np.exp(estimate[0] - 1.96 * se[0]), hi=np.exp(estimate[0] + 1.96 * se[0]),
                            wald_p=2 * norm.sf(observed), model_p=(tail + 1) / (B + 1), model_exceedances=tail,
                            normal_ref_rej05=np.mean(np.abs(z[1:]) > norm.ppf(.975)),
                            null_z_sd=z[1:].std(ddof=1), ld_min=issues[0], ld_max=issues[1]))
    dat.assign(gene=gene, cohort=cohort).to_csv(RESULTS / f'alignment_{gene}_{cohort}.csv', index=True)
    np.savez_compressed(RESULTS / f'ld_{gene}_{cohort}.npz', rsid=dat.index.to_numpy(str), ld=R)
    variant_rows.append(dict(gene=gene, cohort=cohort, n_aligned=len(dat)))

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--require-mvp', action='store_true')
    args = parser.parse_args()
    RESULTS.mkdir(exist_ok=True)
    archive = pd.read_csv(ROOT / 'target_panel_rsids.csv')
    x, f, g = {}, {}, {}
    for gene in WINDOWS:
        names = set(archive.loc[archive.gene == gene, 'rsid'])
        x[gene] = exposure(gene, names)
        f[gene] = finngen(gene, names)
        g[gene] = genotype(gene, x[gene])
        print(gene, 'panel',len(names),'exposure',len(x[gene]),'FinnGen',len(f[gene]),'LD',len(g[gene]),flush=True)
    mvp_path = INPUT / 'mvp_panel.tsv.gz'
    m = pd.read_csv(mvp_path, sep='\t') if mvp_path.exists() else None
    if m is None and args.require_mvp:
        raise SystemExit('The raw MVP input is unavailable. Recover the archived EUR GIA 430.3 member first.')
    estimates, counts = [], []
    for gene in WINDOWS:
        panels = {'FinnGen': f[gene], 'MVP': mvp_outcome(m, x[gene])}
        for cohort, y in panels.items():
            if y is None:
                continue
            dat, D = harmonized(x[gene], y, g[gene])
            if len(dat) < 3:
                print(gene, cohort, 'too few aligned variants', len(dat), flush=True)
                if args.require_mvp:
                    raise ValueError(f'Alignment failed for {gene}/{cohort}')
                continue
            run(estimates, counts, gene, cohort, dat, D)
    results = pd.DataFrame(estimates)
    if results.cohort.nunique() == 2:
        for method, group in results.groupby('method'):
            if len(group) == 8:
                results.loc[group.index, 'model_holm8'] = holm(group.model_p)
    results.to_csv(RESULTS / 'target_regional_v18.csv', index=False)
    pd.DataFrame(counts).to_csv(RESULTS / 'target_alignment_counts_v18.csv', index=False)
    print(results.loc[results.method == 'GIVW condition floor 100'].to_string(index=False))

if __name__ == '__main__':
    main()

