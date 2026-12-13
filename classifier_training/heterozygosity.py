"""Per-read heterozygosity probabilities used as classifier features."""
import math
import numpy as np
from scipy.special import betaln

class Haplotyping:

    @staticmethod
    def heterozygous_prob(depth, n_alt, e=0.01):
        priors = (1 / 3, 1 / 3, 1 / 3)
        log_binom = math.lgamma(depth + 1) - math.lgamma(n_alt + 1) - math.lgamma(depth - n_alt + 1)
        log_p_het = log_binom + depth * math.log(0.5)
        log_p_hom_ref = log_binom + n_alt * math.log(e) + (depth - n_alt) * math.log(1 - e)
        log_p_hom_alt = log_binom + n_alt * math.log(1 - e) + (depth - n_alt) * math.log(e)
        log_post = [math.log(priors[0]) + log_p_het, math.log(priors[1]) + log_p_hom_ref, math.log(priors[2]) + log_p_hom_alt]
        m = max(log_post)
        den = sum((math.exp(x - m) for x in log_post))
        return math.exp(log_post[0] - m) / den

    @staticmethod
    def heterozygous_prob_per_read_bq(site_reads_dict, df_pileup_filtered, max_baseq=None, het_beta=None, priors=(0.6, 0.1, 0.3)):
        e_floor = 0.001 if max_baseq is None else 10.0 ** (-float(max_baseq) / 10.0)
        log_priors = np.log(np.asarray(priors, dtype=float))
        out = np.empty(len(df_pileup_filtered), dtype=float)
        _use_beta = het_beta is not None
        if _use_beta:
            (_ba, _bb) = (float(het_beta[0]), float(het_beta[1]))
            (_x, _w) = np.polynomial.legendre.leggauss(48)
            (_pgrid, _wgrid) = (0.5 * (_x + 1), 0.5 * _w)
            _lprior = (_ba - 1) * np.log(_pgrid) + (_bb - 1) * np.log(1 - _pgrid) - betaln(_ba, _bb) + np.log(_wgrid)
        for (i, row) in enumerate(df_pileup_filtered.itertuples(index=False)):
            (chrom, pos0) = (str(row.chrom), int(row.pos))
            ref_base = str(row.ref).upper()
            alt_base = str(row.alt).upper()
            tuples = site_reads_dict.get((chrom, pos0), set())
            log_post = log_priors.copy()
            lp_het = np.zeros_like(_pgrid) if _use_beta else None
            n_valid = 0
            for (_read_name, _qpos, base, baseq, _mapq, _read_len, _is_reverse) in tuples:
                base = str(base).upper()
                if base not in {'A', 'C', 'G', 'T'}:
                    continue
                if baseq is None:
                    e = 0.25
                else:
                    e = float(np.clip(10.0 ** (-int(baseq) / 10.0), e_floor, 0.5))
                p_match_het = 0.5 * (1.0 - e) + 0.5 * (e / 3.0)
                p_err = e / 3.0
                if base == ref_base:
                    log_post[0] += np.log(1.0 - e)
                    log_post[1] += np.log(p_match_het)
                    log_post[2] += np.log(p_err)
                    if _use_beta:
                        lp_het += np.log((1.0 - _pgrid) * (1.0 - e) + _pgrid * p_err)
                elif base == alt_base:
                    log_post[0] += np.log(p_err)
                    log_post[1] += np.log(p_match_het)
                    log_post[2] += np.log(1.0 - e)
                    if _use_beta:
                        lp_het += np.log(_pgrid * (1.0 - e) + (1.0 - _pgrid) * p_err)
                else:
                    log_post += np.log(p_err)
                    if _use_beta:
                        lp_het += np.log(p_err)
                n_valid += 1
            if n_valid == 0:
                out[i] = Haplotyping.heterozygous_prob(int(row.depth), int(row.alt_count), e=0.01)
                continue
            if _use_beta:
                _z = lp_het + _lprior
                _mz = _z.max()
                log_post[1] = log_priors[1] + _mz + np.log(np.exp(_z - _mz).sum())
            m = np.max(log_post)
            den = np.exp(log_post - m).sum()
            out[i] = np.exp(log_post[1] - m) / den
        return out
