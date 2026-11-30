"""MKT statistics: Fisher, DoS, NI, alpha, multiple testing, NI_TG / alpha_TG with bootstrap.

Rules copied from MKT_3_species/branch_specific_MKT/branch_specific_MKT_analysis.Rmd:
filter Pn>=1, Ps>=1, Dn>=1, Ds>=1, Pn+Ps>=5; Fisher two-sided on [[Pn, Dn], [Ps, Ds]].
NI_TG / alpha_TG: Stoletzki & Eyre-Walker 2011, over all genes where Ps+Ds > 0.
"""
import numpy as np
from scipy.stats import fisher_exact


def passes(pn, ps, dn, ds):
    return None not in (pn, ps, dn, ds) and pn >= 1 and ps >= 1 and dn >= 1 and ds >= 1 and pn + ps >= 5


def gene_stats(pn, ps, dn, ds):
    out = dict(p=None, DoS=None, NI=None, alpha=None, tested=False)
    if None in (pn, ps, dn, ds):
        return out
    if dn + ds > 0 and pn + ps > 0:
        out["DoS"] = dn / (dn + ds) - pn / (pn + ps)
    if ps > 0 and dn > 0:
        out["NI"] = (pn / ps) / (dn / ds) if ds > 0 else None
        out["alpha"] = 1 - (ds * pn) / (dn * ps)
    if passes(pn, ps, dn, ds):
        out["p"] = fisher_exact([[int(pn), int(dn)], [int(ps), int(ds)]])[1]
        out["tested"] = True
    return out


def bh(p):
    p = np.asarray(p, float); n = len(p)
    if n == 0:
        return []
    o = np.argsort(p)
    adj = np.minimum.accumulate((p[o] * n / (np.arange(n) + 1))[::-1])[::-1]
    res = np.empty(n); res[o] = np.minimum(adj, 1)
    return res.tolist()


def bonferroni(p):
    return [min(1.0, x * len(p)) for x in p]


def tg(rows, n_boot=1000, seed=42):
    """NI_TG and alpha_TG (Stoletzki & Eyre-Walker 2011, equation 3), as in MKado
    (analysis/alpha_tg.py, cross-checked: identical values on the four species):
        NI_TG = sum_i [Ds_i * Pn_i / (Ps_i + Ds_i)] / sum_i [Dn_i * Ps_i / (Ps_i + Ds_i)]
    Genes with Ps + Ds = 0 contribute nothing. 95 % CI: percentiles of alpha_TG over bootstrap
    resamples of the genes (no CI with fewer than 2 genes). rows: (Pn, Ps, Dn, Ds) per gene."""
    rows = [r for r in rows if None not in r]
    a = np.array(rows, float).reshape(-1, 4)
    out = dict(n_genes_TG=len(a), NI_TG=None, alpha_TG=None, alpha_TG_CI_low=None, alpha_TG_CI_high=None)

    def ni(x):
        pn, ps, dn, ds = x.T
        w = ps + ds
        ok = w > 0
        den = np.sum(dn[ok] * ps[ok] / w[ok])
        return np.sum(ds[ok] * pn[ok] / w[ok]) / den if den > 0 else np.nan
    if len(a) == 0 or np.isnan(est := ni(a)):
        return out
    out.update(NI_TG=est, alpha_TG=1 - est)
    if len(a) >= 2:
        rng = np.random.default_rng(seed)
        boots = 1 - np.array([ni(a[rng.integers(0, len(a), len(a))]) for _ in range(n_boot)])
        boots = boots[~np.isnan(boots)]
        if len(boots):
            out["alpha_TG_CI_low"], out["alpha_TG_CI_high"] = np.percentile(boots, [2.5, 97.5])
    return out
