"""Null linear predictors (data/tcga_null_lp.csv.gz) from the full TCGA-BRCA 450K beta matrix.

Families of K = 200 sets each, from one seeded stream (numpy default_rng(1923)):
  RANDOM      the 324 measured Horvath CpGs replaced by 324 random non-clock CpGs; the Horvath coefficients permuted
  MATCHED     each measured clock CpG replaced by a non-clock CpG from the same benign mean-beta decile x benign SD tercile,
              which takes that CpG's coefficient
  AGEMATCHED  as MATCHED, with cells = benign mean-beta quintile x decile of the correlation with age in benign tissue
Pool: autosomal cg probes (hg19 manifest of Zhou et al. 2017) outside the Horvath, Hannum, PhenoAge, skin-and-blood and epiTOC2
sets, with <= 5% missing values and >= 90 benign values. Missing betas of a null CpG take its benign mean; the Horvath LP is
recomputed with the gold-standard fills of the paper as a check. Benign = the 97 TCGA-BRCA normal samples of the paper.
Arithmetic in float32 (beta stored as uint16 = beta x 1e4, 65535 = missing); about 1 GB of disk and one minute.

Usage: python3 null_lp.py <TCGA_BRCA_full_beta.tsv.gz> <normals.txt: id:age,...> <horvath_coefficients.csv>
                                   <horvath_gold_standard.csv> <clock_probe_registry.csv> <HM450.hg19.manifest.tsv.gz> <out dir>
"""
import csv, gzip, os, sys
import numpy as np

src, normals, coef_f, gold_f, reg_f, man_f, out = sys.argv[1:8]
K = 200
os.makedirs(out, exist_ok=True)

# 1. beta matrix -> uint16 memmap
mm = np.lib.format.open_memmap(os.path.join(out, 'beta_u16.npy'), mode='w+', dtype=np.uint16, shape=(486000, 888))
ids = []
with gzip.open(src, 'rt') as f:
    S = f.readline().rstrip('\n').split('\t')[1:]
    assert len(S) == 888
    for i, line in enumerate(f):
        cpg, rest = line.split('\t', 1)
        v = np.fromstring(rest.replace('NA', 'nan'), sep='\t')
        bad = ~np.isfinite(v)
        assert v.size == 888 and np.all((v[~bad] >= 0) & (v[~bad] <= 1))
        mm[i] = np.where(bad, 65535, np.rint(v * 1e4)).astype(np.uint16)
        ids.append(cpg)
mm.flush()
B = mm; n = len(ids); row = {c: i for i, c in enumerate(ids)}

# 2. per-CpG summaries: missing fraction, benign n, benign mean / SD / correlation with age, tumour mean / SD
nm = dict(x.split(':') for x in open(normals).read().strip().split(','))
cn = np.array([S.index(s) for s in nm]); age = np.array([float(nm[s]) for s in nm])
ct = np.array([i for i, s in enumerate(S) if s.endswith('-01')])
st = np.full((n, 7), np.nan, dtype=np.float32)
for a in range(0, n, 20000):
    b = min(a + 20000, n); X = B[a:b].astype(np.float32); X[X == 65535] = np.nan; X /= 1e4
    st[a:b, 0] = np.isnan(X).mean(1)
    N = X[:, cn]; ok = ~np.isnan(N); k = ok.sum(1); st[a:b, 1] = k
    with np.errstate(all='ignore'):
        m = np.nanmean(N, 1); s = np.nanstd(N, 1, ddof=1)
        A = np.where(ok, age[None, :], np.nan); ma = np.nanmean(A, 1); sa = np.nanstd(A, 1, ddof=1)
        r = np.nansum((N - m[:, None]) * (A - ma[:, None]), 1) / ((k - 1) * s * sa)
        T = X[:, ct]; st[a:b, 2:7] = np.column_stack([m, s, r, np.nanmean(T, 1), np.nanstd(T, 1, ddof=1)])

# 3. null sets and LPs
coef = {x['cpg']: float(x['coefficient']) for x in csv.DictReader(open(coef_f))}
gold = {x['CpG']: float(x['gold']) for x in csv.DictReader(open(gold_f))}
reg = list(csv.DictReader(open(reg_f)))
excl = {x['cpg'] for x in reg if x['clock'] != 'PC_Horvath'}
with gzip.open(man_f, 'rt') as f:
    r = csv.reader(f, delimiter='\t'); h = next(r); ic, ip = h.index('CpG_chrm'), h.index('Probe_ID')
    auto = {x[ip] for x in r if x[ic] not in ('chrX', 'chrY', 'chrM', 'NA', '*', '')}

def getb(idx, fill):
    X = B[np.asarray(idx)].astype(np.float32); miss = X == 65535; X /= 1e4
    X[miss] = np.broadcast_to(np.asarray(fill, np.float32)[:, None], X.shape)[miss]
    return X

hm = [c for c in coef if c in row and st[row[c], 0] < 1]
lp_h = 0.695507258 + sum(coef[c] * gold[c] for c in coef if c not in hm) + \
       np.array([coef[c] for c in hm], np.float32) @ getb([row[c] for c in hm], [gold[c] for c in hm])
ok = (st[:, 0] <= 0.05) & (st[:, 1] >= 90) & np.isfinite(st[:, 2:5]).all(1)
pool = np.array([i for i, c in enumerate(ids) if ok[i] and c.startswith('cg') and c in auto and c not in excl])
ci = np.array([row[c] for c in hm]); w = np.array([coef[c] for c in hm])

def cells(cols, nq):
    e = [np.quantile(st[pool, c], np.linspace(0, 1, q + 1)[1:-1]) for c, q in zip(cols, nq)]
    lab = lambda I: sum(np.digitize(st[I, c], ee) * int(np.prod(nq[k + 1:])) for k, (c, ee) in enumerate(zip(cols, e)))
    return lab(pool), lab(ci)

rng = np.random.default_rng(1923); sets = {}
sets['RANDOM'] = [(rng.choice(pool, ci.size, replace=False), rng.permutation(w)) for _ in range(K)]
for fam, cols, nq in (('MATCHED', (2, 3), (10, 3)), ('AGEMATCHED', (2, 4), (5, 10))):
    lp_, lc = cells(cols, nq); members = {g: pool[lp_ == g] for g in np.unique(lc)}
    need = {g: np.where(lc == g)[0] for g in members}
    sl = []
    for _ in range(K):
        idx = np.empty(ci.size, dtype=np.int64)
        for g, pos in need.items():
            idx[pos] = rng.choice(members[g], pos.size, replace=False)
        sl.append((idx, w.copy()))
    sets[fam] = sl

cols, names = [lp_h], ['horvath_lp_full']
for fam in ('RANDOM', 'MATCHED', 'AGEMATCHED'):
    for k, (idx, ww) in enumerate(sets[fam], 1):
        cols.append(ww.astype(np.float32) @ getb(idx, st[idx, 2])); names.append(f'{fam}_{k:03d}')
L = np.column_stack(cols)
with gzip.open(os.path.join(out, 'tcga_null_lp.csv.gz'), 'wt') as f:
    f.write('sample_id,' + ','.join(names) + '\n')
    for s, v in zip(S, L):
        f.write(s + ',' + ','.join(f'{x:.6f}' for x in v) + '\n')
with gzip.open(os.path.join(out, 'tcga_null_sets.csv.gz'), 'wt') as f:
    f.write('family,set,clock_cpg,null_cpg,weight\n')
    for fam in sets:
        for k, (idx, ww) in enumerate(sets[fam], 1):
            for j in range(ci.size):
                f.write(f'{fam},{k},{hm[j] if fam != "RANDOM" else ""},{ids[idx[j]]},{ww[j]:.9g}\n')
etoc = [x['cpg'] for x in reg if x['clock'] == 'epiTOC2' and x['cpg'] in row]       # epiTOC2 CpGs, for sensitivity_inputs.R
with gzip.open(os.path.join(out, 'tcga_epitoc2_beta.csv.gz'), 'wt') as f:
    f.write('cpg,' + ','.join(S) + '\n')
    for c, v in zip(etoc, B[np.array([row[c] for c in etoc])]):
        f.write(c + ',' + ','.join('NA' if x == 65535 else f'{x / 1e4:.4f}' for x in v) + '\n')
print('rows', n, '| pool', pool.size, '| measured clock CpGs', ci.size, '| LPs', L.shape)
