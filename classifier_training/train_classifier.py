"""Train a platform-specific SNV classifier on HG002 candidate sites."""
import argparse, os, sys, re, glob, gzip, pickle
import numpy as np, pandas as pd, pysam, joblib
from xgboost import XGBClassifier
from sklearn.metrics import f1_score, precision_score, recall_score
from heterozygosity import Haplotyping as _Hap
SCORING_PRIORS = (0.6, 0.1, 0.3)
SCORING_MAX_BASEQ = 30

def het_prob_scoring_scale(reads, chrom, pos, ref_base, alt_base, het_beta):
    df = pd.DataFrame([{'chrom': chrom, 'pos': int(pos), 'ref': ref_base, 'alt': alt_base, 'depth': 0, 'alt_count': 0}])
    out = _Hap.heterozygous_prob_per_read_bq({(str(chrom), int(pos)): reads}, df, max_baseq=SCORING_MAX_BASEQ, het_beta=het_beta, priors=SCORING_PRIORS)
    return float(out[0])
VALID = set('ACGT')
TRANSITIONS = {('A', 'G'), ('G', 'A'), ('C', 'T'), ('T', 'C')}
FEATURE_NAMES = ['depth', 'alt_count', 'het_prob', 'mean_mapq', 'mean_bq_alt', 'mean_bq_ref', 'n_distinct_alt_ge2', 'alt_pos_mean', 'alt_pos_std', 'strand_sor', 'del_frac', 'gc_content', 'homopolymer_len', 'is_homopolymer_ge5', 'alt_in_trinuc_edge', 'flanking_AT', 'is_transition']

def load_truth_het(vcf, bed=None):
    regions = None
    if bed and os.path.exists(bed):
        b = pd.read_csv(bed, sep='\t', header=None, usecols=[0, 1, 2], names=['c', 's', 'e'])
        regions = {c: g[['s', 'e']].values[g[['s', 'e']].values[:, 0].argsort()] for (c, g) in b.groupby('c')}
    het = set()
    op = gzip.open if vcf.endswith('.gz') else open
    with op(vcf, 'rt') as f:
        for line in f:
            if line.startswith('#'):
                continue
            x = line.rstrip('\n').split('\t')
            (chrom, pos, ref, alt) = (x[0], int(x[1]), x[3], x[4])
            if len(ref) != 1 or len(alt) != 1 or ref not in VALID or (alt not in VALID):
                continue
            gt = x[9].split(':')[0].replace('|', '/')
            a = gt.split('/')
            if len(a) != 2 or a[0] == a[1]:
                continue
            pos0 = pos - 1
            if regions is not None:
                iv = regions.get(chrom)
                if iv is None:
                    continue
                import bisect
                i = bisect.bisect_right(iv[:, 0], pos0) - 1
                if i < 0 or not iv[i, 0] <= pos0 < iv[i, 1]:
                    continue
            het.add((chrom, pos0))
    print(f'  truth het SNVs: {len(het):,}', file=sys.stderr)
    return het

def compute_17feat(reads, n_del, ref_base, ref_fa, chrom, pos, het_prob):
    try:
        seq = ref_fa.fetch(chrom, max(0, pos - 5), pos + 6).upper()
    except Exception:
        return None
    if len(seq) < 11:
        return None
    trinuc = seq[4:7]
    gc = sum((1 for b in seq if b in 'GC')) / len(seq)
    hp = max((len(m.group()) for m in re.finditer('(.)\\1*', seq)))
    mapqs = []
    bqs_alt = []
    bqs_ref = []
    alt_pos = []
    af = ar = rf = rr = depth = alt_count = 0
    nd = {}
    for tup in reads:
        base = str(tup[2]).upper()
        if base not in VALID:
            continue
        bq = int(tup[3])
        rl = int(tup[5]) if len(tup) > 5 else 1
        ir = int(tup[6]) if len(tup) > 6 else 0
        mq = int(tup[4]) if len(tup) > 4 else 0
        mapqs.append(mq)
        depth += 1
        if base != ref_base:
            alt_count += 1
            bqs_alt.append(bq)
            alt_pos.append(int(tup[1]) / max(rl, 1))
            nd[base] = nd.get(base, 0) + 1
            if ir:
                ar += 1
            else:
                af += 1
        else:
            bqs_ref.append(bq)
            if ir:
                rr += 1
            else:
                rf += 1
    if depth == 0 or not nd:
        return None
    alt_base = max(nd, key=nd.get)
    (x00, x01, x10, x11) = (rf + 1, rr + 1, af + 1, ar + 1)
    sym = x00 * x11 / (x01 * x10) + x01 * x10 / (x00 * x11)
    sor = np.log(sym) + np.log(min(x00, x01) / max(x00, x01)) - np.log(min(x10, x11) / max(x10, x11))
    df2 = n_del / (depth + n_del) if depth + n_del > 0 else 0
    feats = [depth, alt_count, het_prob, np.mean(mapqs), np.mean(bqs_alt) if bqs_alt else 0, np.mean(bqs_ref) if bqs_ref else 0, sum((1 for c in nd.values() if c >= 2)), np.mean(alt_pos) if alt_pos else 0.5, np.std(alt_pos) if len(alt_pos) > 1 else 0.0, sor, df2, gc, hp, 1 if hp >= 5 else 0, 1 if alt_base == trinuc[0] or alt_base == trinuc[2] else 0, 1 if trinuc[0] in 'AT' and trinuc[2] in 'AT' else 0, 1 if (ref_base, alt_base) in TRANSITIONS else 0]
    return feats

def chrom_cv_folds(chroms_arr, n=5):
    cnt = pd.Series(chroms_arr).value_counts()
    fold_ch = [[] for _ in range(n)]
    sz = [0] * n
    for (ch, c) in cnt.items():
        j = int(np.argmin(sz))
        fold_ch[j].append(ch)
        sz[j] += c
    return fold_ch

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--pkl_dir', required=True, help='LongAllele step1 variants_by_gene directory')
    p.add_argument('--truth_vcf', required=True)
    p.add_argument('--truth_bed', default=None)
    p.add_argument('--ref', required=True)
    p.add_argument('--out', required=True)
    p.add_argument('--min_depth', type=int, default=20)
    p.add_argument('--min_alt', type=int, default=2)
    p.add_argument('--het_prob_threshold', type=float, default=0.99, help='Minimum per-read heterozygosity probability for training candidates')
    p.add_argument('--het_beta', type=str, default='2,2', help='Beta prior on alternative-allele fraction: a,b')
    p.add_argument('--min_alt_frac', type=float, default=0.05)
    a = p.parse_args()
    het_beta = None
    if a.het_beta:
        _pp = [x.strip() for x in str(a.het_beta).split(',')]
        if len(_pp) != 2:
            sys.exit(f"--het_beta must be 'a,b', got {a.het_beta!r}")
        het_beta = (float(_pp[0]), float(_pp[1]))
        if het_beta[0] <= 0 or het_beta[1] <= 0:
            sys.exit(f'--het_beta needs positive shapes, got {het_beta}')
    print(f"  het_prob scale: {('fixed p=0.5' if het_beta is None else f'Beta{het_beta}')}, per-read base qualities, P(het)={SCORING_PRIORS[1]}, max_baseq={SCORING_MAX_BASEQ}", file=sys.stderr)
    ref_fa = pysam.FastaFile(a.ref)
    truth = load_truth_het(a.truth_vcf, a.truth_bed)
    snv_files = sorted(glob.glob(os.path.join(a.pkl_dir, '*_snvs.csv')))
    print(f'  {len(snv_files):,} gene candidate files', file=sys.stderr)
    rows = []
    for (k, sf) in enumerate(snv_files):
        gid = os.path.basename(sf).replace('_snvs.csv', '')
        pkl = os.path.join(a.pkl_dir, f'{gid}_site_reads.pkl')
        if not os.path.exists(pkl):
            continue
        try:
            df = pd.read_csv(sf)
        except Exception:
            continue
        if df.empty:
            continue
        df = df[(df['depth'] >= a.min_depth) & (df['alt_count'] >= a.min_alt)]
        if a.min_alt_frac > 0 and 'alt_frac' in df.columns:
            df = df[df['alt_frac'] >= a.min_alt_frac]
        if df.empty:
            continue
        with open(pkl, 'rb') as f:
            d = pickle.load(f)
        del_counts = d.pop('__del_counts__', {})
        for (_, r) in df.iterrows():
            (chrom, pos) = (str(r['chrom']), int(r['pos']))
            reads = d.get((chrom, pos), set())
            if not reads:
                continue
            ref_b = str(r['ref']).upper()
            _others = [t[2] for t in reads if t[2] in VALID and t[2] != ref_b]
            if not _others:
                continue
            (_v, _c) = np.unique(_others, return_counts=True)
            alt_b = str(_v[np.argmax(_c)])
            hp = het_prob_scoring_scale(reads, chrom, pos, ref_b, alt_b, het_beta)
            if hp < a.het_prob_threshold:
                continue
            feats = compute_17feat(reads, del_counts.get((chrom, pos), 0), ref_b, ref_fa, chrom, pos, hp)
            if feats is None:
                continue
            rows.append((chrom, pos, 1 if (chrom, pos) in truth else 0, feats))
        del d, del_counts
        if (k + 1) % 2000 == 0:
            print(f'    {k + 1}/{len(snv_files)} genes, {len(rows):,} candidates', file=sys.stderr, flush=True)
    if not rows:
        sys.exit('No candidates extracted; check the input directory and filters.')
    chroms = np.array([r[0] for r in rows])
    y = np.array([r[2] for r in rows])
    X = np.array([r[3] for r in rows], dtype=float)
    (n_pos, n_neg) = (int(y.sum()), int((y == 0).sum()))
    spw = n_neg / max(n_pos, 1)
    print(f'\n  candidates={len(y):,}  TP={n_pos:,}  FP={n_neg:,}  scale_pos_weight={spw:.2f}', file=sys.stderr)

    def mk():
        return XGBClassifier(n_estimators=300, max_depth=6, learning_rate=0.1, objective='binary:logistic', scale_pos_weight=spw, eval_metric='logloss', random_state=42, n_jobs=-1)
    folds = chrom_cv_folds(chroms, 5)
    print('\n  === chromosome 5-fold CV (XGBoost, balanced) ===', file=sys.stderr)
    f1s = []
    for (i, ch) in enumerate(folds):
        te = np.isin(chroms, ch)
        tr = ~te
        if te.sum() == 0 or y[tr].sum() == 0:
            continue
        m = mk()
        m.fit(X[tr], y[tr])
        yp = (m.predict_proba(X[te])[:, 1] >= 0.5).astype(int)
        f1 = f1_score(y[te], yp, zero_division=0)
        f1s.append(f1)
        print(f'    fold{i} {str(ch):<40} n={te.sum():>7} TP={int(y[te].sum()):>5} P={precision_score(y[te], yp, zero_division=0):.3f} R={recall_score(y[te], yp, zero_division=0):.3f} F1={f1:.3f}', file=sys.stderr)
    print(f'  CV mean F1 = {np.mean(f1s):.3f}', file=sys.stderr)
    final = mk()
    final.fit(X, y)
    os.makedirs(os.path.dirname(a.out) or '.', exist_ok=True)
    joblib.dump(final, a.out)
    _meta = {'het_prob_scale': 'fixed_p0.5' if het_beta is None else f'beta_{het_beta[0]:g}_{het_beta[1]:g}', 'het_beta': list(het_beta) if het_beta else None, 'het_prob_source': 'heterozygous_prob_per_read_bq (per-read base qualities)', 'het_prob_prior_P_het': SCORING_PRIORS[1], 'max_baseq': SCORING_MAX_BASEQ, 'pool_het_prob_threshold': a.het_prob_threshold, 'min_depth': a.min_depth, 'min_alt': a.min_alt, 'min_alt_frac': a.min_alt_frac, 'n_features': int(X.shape[1]), 'scale_pos_weight': float(spw), 'n_candidates': int(len(y)), 'n_true': int(y.sum()), 'candidate_dir': a.pkl_dir, 'truth_vcf': a.truth_vcf}
    import json
    with open(a.out + '.meta.json', 'w') as fh:
        json.dump(_meta, fh, indent=2)
    print(f'\n  saved → {a.out}  (features={X.shape[1]}, scale_pos_weight={spw:.2f})', file=sys.stderr)
    print(f"  saved → {a.out}.meta.json  (het_prob_scale={_meta['het_prob_scale']})", file=sys.stderr)
if __name__ == '__main__':
    main()
