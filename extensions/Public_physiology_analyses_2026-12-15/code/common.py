"""Shared, explicit small-sample statistics for the frozen physiology analyses."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

BASE = Path(__file__).resolve().parents[1]
PROJECT = BASE.parent
PER10 = 10.0 / 10.929
SEED = 20261215


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False) + '\n', encoding='utf-8')


def rcs_nonlinear(x, knots):
    """One restricted-cubic nonlinear basis for exactly three fixed knots."""
    a, b, c = map(float, knots)
    if not a < b < c:
        raise ValueError('Three strictly ordered knots required.')
    x = np.asarray(x, dtype=float)
    positive_cube = lambda value: np.maximum(value, 0.0) ** 3
    return (positive_cube(x-a) - positive_cube(x-b)*(c-a)/(c-b)
            + positive_cube(x-c)*(b-a)/(c-b)) / (c-a)**2


def fit_hc3(data, outcome, terms, analysis, target='hba1c10'):
    """Complete-case OLS; HC3 covariance with residual-df Student-t inference."""
    d = data.loc[:, [outcome] + terms].apply(pd.to_numeric, errors='raise')
    if not np.isfinite(d.to_numpy()).all():
        raise ValueError(f'{analysis}: nonfinite input; eligibility must be explicit upstream.')
    X = sm.add_constant(d[terms], has_constant='add')
    n, p = X.shape
    rank = int(np.linalg.matrix_rank(X.to_numpy()))
    if rank != p or n-p < 15:
        raise ValueError(f'{analysis}: rank/precision gate failed, n={n},p={p},rank={rank}.')
    fit = sm.OLS(d[outcome], X).fit(cov_type='HC3', use_t=True)
    lo, hi = fit.conf_int().loc[target]

    Z = X.to_numpy().copy()
    for col in range(1, Z.shape[1]):
        sd = Z[:, col].std(ddof=0)
        if sd:
            Z[:, col] = (Z[:, col]-Z[:, col].mean())/sd
    record = {
        'analysis': analysis, 'outcome': outcome, 'term': target,
        'method': 'OLS_HC3_Student_t', 'n': n, 'parameters': p,
        'rank': rank, 'residual_df': int(n-p),
        'condition_number_scaled': float(np.linalg.cond(Z)),
        'beta': float(fit.params[target]), 'se': float(fit.bse[target]),
        'ci_low': float(lo), 'ci_high': float(hi), 'p': float(fit.pvalues[target]),
        'r_squared': float(fit.rsquared), 'terms': ';'.join(terms),
    }
    return record, fit, X, d[outcome]


def fixed_design_diagnostics(fit, X, y, donor_ids, target, draws=5000, seed=SEED):
    """Whole-donor bootstrap and leave-one-donor-out on a fixed design/scaling."""
    A = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=float)
    donors = np.asarray(donor_ids).astype(str)
    if len(set(donors)) != len(donors):
        raise ValueError('This diagnostic requires exactly one row per donor.')
    j = list(X.columns).index(target)
    n, p = A.shape
    rng = np.random.default_rng(seed)
    boot = []
    for draw in range(draws):
        ix = rng.integers(0, n, n)
        a = A[ix]
        valid = np.linalg.matrix_rank(a) == p
        estimate = float(np.linalg.lstsq(a, y[ix], rcond=None)[0][j]) if valid else np.nan
        boot.append({'draw': draw+1, 'valid': bool(valid), 'beta': estimate})
    loo = []
    for omit in range(n):
        keep = np.arange(n) != omit
        a = A[keep]
        valid = np.linalg.matrix_rank(a) == p
        estimate = float(np.linalg.lstsq(a, y[keep], rcond=None)[0][j]) if valid else np.nan
        loo.append({'omitted_donor': donors[omit], 'valid': bool(valid), 'beta': estimate})
    bt, lt = pd.DataFrame(boot), pd.DataFrame(loo)
    good = bt.loc[bt.valid, 'beta']
    infl = fit.get_influence()
    influence = pd.DataFrame({'donor': donors, 'leverage': infl.hat_matrix_diag,
                              'cooks_distance_OLS': infl.cooks_distance[0],
                              'residual': fit.resid.to_numpy()})
    summary = {'bootstrap_requested': draws, 'bootstrap_valid': int(bt.valid.sum()),
               'bootstrap_rank_failures': int((~bt.valid).sum()),
               'bootstrap_percentile_95ci': [float(v) for v in good.quantile([.025, .975])],
               'loo_beta_min': float(lt.beta.min()), 'loo_beta_max': float(lt.beta.max()),
               'max_leverage': float(influence.leverage.max()),
               'seed': seed, 'scaling_and_knots_fixed': True}
    return summary, bt, lt, influence


def adjusted_curve(fit, design, grid, alpha=.05):
    """Pointwise HC3-t intervals for a supplied fixed adjusted-mean design."""
    matrix = np.asarray(design, dtype=float)
    means = matrix @ np.asarray(fit.params)
    variance = np.einsum('ij,jk,ik->i', matrix, np.asarray(fit.cov_params()), matrix)
    half = stats.t.ppf(1-alpha/2, fit.df_resid) * np.sqrt(np.maximum(variance, 0))
    return pd.DataFrame({'hba1c': grid, 'estimate': means, 'ci_low': means-half, 'ci_high': means+half})
