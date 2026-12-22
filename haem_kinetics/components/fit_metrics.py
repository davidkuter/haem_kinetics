"""Fit diagnostics vs Garnie-style heme fractionation (fg Fe/cell).

These scores track whether a mechanistic change moves the *stated* ODEs
toward the assay. They are not an objective to minimize by adding fudges.
"""
from __future__ import annotations

from typing import Dict, List, Mapping, Optional

import numpy as np
import pandas as pd

from haem_kinetics.components.experimental_data import ExperimentalData


DEFAULT_SPECIES_MAP = {
    'Hb': 'conc_hb_dv',
    'Hm': 'conc_fe3pp',
    'Hz': 'conc_hz',
}

HOST_KEY = 'conc_hb_rbc'
# Derived or non-iron columns that must not enter a total-Fe sum.
# conc_pep is haemoglobin PEPTIDE, which carries no iron: the haem was already
# counted when it was released. Summing it into total Fe would invent iron.
SKIP_TOTAL = {'conc_fe3pp_free', 'conc_hb_assay', 'conc_hb_dv_obs', 'conc_pep'}

# The only independent measurements. DV_Fe is Hb + Hm + Hz, so including it in
# a likelihood, an information criterion, or a residual count would weight the
# same three tubes twice. Scoring it as a *diagnostic* is fine; scoring it as
# evidence is not.
LIKELIHOOD_SERIES = ('Hb', 'Hm', 'Hz')

# Default early/late boundary (hours post-invasion) for the split diagnostic.
# 32 h is where the Garnie Dd2 lumen stops growing, so it separates the
# delivery-dominated phase from the collapse phase.
EARLY_LATE_SPLIT_H = 32.0


def _interp_at(series: pd.Series, times: np.ndarray) -> np.ndarray:
    s = series.sort_index()
    x = s.index.to_numpy(dtype=float)
    y = s.to_numpy(dtype=float)
    out = np.full(len(times), np.nan, dtype=float)
    inside = (times >= x[0]) & (times <= x[-1])
    out[inside] = np.interp(times[inside], x, y)
    return out


def _series_metrics(pred: np.ndarray, obs: np.ndarray, sem: np.ndarray) -> Dict[str, float]:
    mask = np.isfinite(pred) & np.isfinite(obs)
    n = int(mask.sum())
    if n == 0:
        return {'n': 0, 'rmse': float('nan'), 'mae': float('nan'),
                'mean_signed_error': float('nan'), 'chi2_red': float('nan')}
    err = pred[mask] - obs[mask]
    rmse = float(np.sqrt(np.mean(err ** 2)))
    mae = float(np.mean(np.abs(err)))
    mean_signed_error = float(np.mean(err))
    sem_ok = mask & np.isfinite(sem) & (sem > 0.0)
    n_chi = int(sem_ok.sum())
    if n_chi == 0:
        chi2_red = float('nan')
    else:
        chi2_red = float(np.mean(((pred[sem_ok] - obs[sem_ok]) / sem[sem_ok]) ** 2))
    return {'n': n, 'rmse': rmse, 'mae': mae,
            'mean_signed_error': mean_signed_error, 'chi2_red': chi2_red}


def dv_total_fe_fg(df: pd.DataFrame) -> pd.Series:
    cols = [c for c in df.columns
            if c.startswith('conc_') and c not in SKIP_TOTAL and c != HOST_KEY]
    return df[cols].sum(axis=1)


def score_fractionation(
    model_fg: pd.DataFrame,
    exp_data: ExperimentalData,
    species_map: Optional[Mapping[str, str]] = None,
    free_haem_cols: Optional[List[str]] = None,
) -> Dict[str, Dict[str, float]]:
    """
    Interpolate the model onto experimental ages and score Hb, Hm, Hz, DV Fe.

    RMSE/MAE/mean signed error are fg/cell. chi2_red is mean(((pred−obs)/SEM)²);
    ~1 means residuals match reported assay scatter. mean signed error
    = mean(pred − obs) (not mean squared error); > 0 means the model is high.
    """
    if exp_data is None or exp_data.data.empty:
        raise ValueError('exp_data has no fractionation table')
    if model_fg.empty:
        raise ValueError('model concentrations are empty; run() first')

    mapping = dict(species_map or DEFAULT_SPECIES_MAP)
    df = model_fg.copy()
    if free_haem_cols:
        df['conc_fe3pp_free'] = df[free_haem_cols].sum(axis=1)
        mapping['Hm'] = 'conc_fe3pp_free'

    times = exp_data.data.index.to_numpy(dtype=float)
    out: Dict[str, Dict[str, float]] = {}

    for exp_col, model_col in mapping.items():
        if model_col not in df.columns:
            continue
        obs = exp_data.data[exp_col].to_numpy(dtype=float)
        sem = exp_data.data[f'{exp_col}:SEM'].to_numpy(dtype=float)
        pred = _interp_at(df[model_col], times)
        out[exp_col] = _series_metrics(pred, obs, sem)

    exp_dv = (
        exp_data.data['Hb'].to_numpy(dtype=float)
        + exp_data.data['Hm'].to_numpy(dtype=float)
        + exp_data.data['Hz'].to_numpy(dtype=float)
    )
    exp_dv_sem = np.sqrt(
        exp_data.data['Hb:SEM'].to_numpy(dtype=float) ** 2
        + exp_data.data['Hm:SEM'].to_numpy(dtype=float) ** 2
        + exp_data.data['Hz:SEM'].to_numpy(dtype=float) ** 2
    )
    pred_dv = _interp_at(dv_total_fe_fg(df), times)
    out['DV_Fe'] = _series_metrics(pred_dv, exp_dv, exp_dv_sem)
    return out


def format_fit_metrics(metrics: Mapping[str, Mapping[str, float]], indent: str = '  ') -> str:
    lines = [f'{indent}species   RMSE   MAE  signed  chi2_red   n']
    for name in ('Hb', 'Hm', 'Hz', 'DV_Fe'):
        if name not in metrics:
            continue
        m = metrics[name]
        lines.append(
            f'{indent}{name:<8} {m["rmse"]:6.2f} {m["mae"]:5.2f} '
            f'{m["mean_signed_error"]:7.2f} {m["chi2_red"]:8.2f} {int(m["n"]):3d}'
        )
    return '\n'.join(lines)


# ---------------------------------------------------------------------------
# Model-selection diagnostics
#
# RMSE and chi2_red compress a whole series into one number and cannot see
# *structure*. On this dataset that matters: Garnie's Hz SEMs are ~30% of the
# values, so a model can carry a systematic multi-fg Hz offset and still report
# chi2_red ~ 1. The runs and sign tests below detect exactly that case.
#
# These remain diagnostics, not an objective. A model is not improved by adding
# a term that lowers AICc; it is improved by a mechanism that is defensible and
# then happens to score better.
# ---------------------------------------------------------------------------


def residual_table(
    model_fg: pd.DataFrame,
    exp_data: ExperimentalData,
    species_map: Optional[Mapping[str, str]] = None,
    free_haem_cols: Optional[List[str]] = None,
) -> pd.DataFrame:
    """Per-point residuals for the independent series (Hb, Hm, Hz).

    Columns: series, age_h, obs, sem, pred, resid (pred - obs), std_resid
    (resid / sem). One row per measured point, so 27 rows for a 9-age table.
    """
    if exp_data is None or exp_data.data.empty:
        raise ValueError('exp_data has no fractionation table')
    if model_fg.empty:
        raise ValueError('model concentrations are empty; run() first')

    mapping = dict(species_map or DEFAULT_SPECIES_MAP)
    df = model_fg.copy()
    if free_haem_cols:
        df['conc_fe3pp_free'] = df[free_haem_cols].sum(axis=1)
        mapping['Hm'] = 'conc_fe3pp_free'

    times = exp_data.data.index.to_numpy(dtype=float)
    rows = []
    for series in LIKELIHOOD_SERIES:
        col = mapping.get(series)
        if col is None or col not in df.columns:
            continue
        obs = exp_data.data[series].to_numpy(dtype=float)
        sem = exp_data.data[f'{series}:SEM'].to_numpy(dtype=float)
        pred = _interp_at(df[col], times)
        for age, o, s, p in zip(times, obs, sem, pred):
            rows.append({
                'series': series,
                'age_h': float(age),
                'obs': float(o),
                'sem': float(s),
                'pred': float(p),
                'resid': float(p - o),
                'std_resid': float((p - o) / s) if s > 0 else float('nan'),
            })
    return pd.DataFrame(rows)


def runs_test(residuals) -> Dict[str, float]:
    """Wald-Wolfowitz runs test on residual signs.

    A run is a maximal block of same-signed residuals. Independent residuals
    give about 2*n_pos*n_neg/n + 1 runs; far fewer means the residuals are
    autocorrelated, i.e. the model is systematically off rather than noisy.

    Returns runs, expected, z, n_pos, n_neg. z < -1.96 is significant at 5%.
    An all-one-sign series (runs = 1) is reported with z = -inf: that is a
    structural failure no amount of parameter tuning will fix.
    """
    arr = np.asarray(list(residuals), dtype=float)
    arr = arr[np.isfinite(arr)]
    arr = arr[arr != 0.0]
    n = int(arr.size)
    pos = int((arr > 0).sum())
    neg = n - pos
    if n == 0:
        return {'runs': 0, 'expected': float('nan'), 'z': float('nan'),
                'n_pos': 0, 'n_neg': 0}
    if pos == 0 or neg == 0:
        return {'runs': 1, 'expected': 1.0, 'z': float('-inf'),
                'n_pos': pos, 'n_neg': neg}
    runs = 1 + int((np.diff((arr > 0).astype(int)) != 0).sum())
    expected = 2.0 * pos * neg / n + 1.0
    var = (expected - 1.0) * (expected - 2.0) / (n - 1.0) if n > 1 else 0.0
    z = (runs - expected) / np.sqrt(var) if var > 0 else 0.0
    return {'runs': runs, 'expected': float(expected), 'z': float(z),
            'n_pos': pos, 'n_neg': neg}


def sign_test(residuals) -> Dict[str, float]:
    """Two-sided binomial test that residuals are equally likely either sign.

    Complements runs_test: runs detects clustering, sign detects offset.
    """
    arr = np.asarray(list(residuals), dtype=float)
    arr = arr[np.isfinite(arr)]
    arr = arr[arr != 0.0]
    n = int(arr.size)
    pos = int((arr > 0).sum())
    if n == 0:
        return {'n': 0, 'n_pos': 0, 'p_value': float('nan')}
    k = min(pos, n - pos)
    # two-sided exact binomial tail at p = 0.5
    tail = sum(_n_choose_k(n, i) for i in range(0, k + 1))
    p = min(1.0, 2.0 * tail / float(2 ** n))
    return {'n': n, 'n_pos': pos, 'p_value': float(p)}


def _n_choose_k(n: int, k: int) -> int:
    from math import comb
    return comb(n, k)


def information_criteria(resid: pd.DataFrame, n_free_params: int) -> Dict[str, float]:
    """chi2, AIC, AICc and BIC from standardised residuals.

    With SEMs treated as known sigma, -2 log L = chi2 up to a constant that is
    identical across models, so differences in AIC/BIC are meaningful even
    though the absolute values are not.

    `n_free_params` must be the number of parameters calibrated against *this*
    dataset. Constants taken from an independent paper cost nothing here; a
    rate fitted to the Garnie series costs one each. Declared per model as
    KineticsModel.N_FREE_PARAMS.

    Caveat worth remembering: a parameter that cannot change the trajectory
    (Model 13's MCHC above the host-exhaustion threshold has exactly zero local
    sensitivity) still costs a point here, so AICc slightly over-penalises it.
    """
    std = resid['std_resid'].to_numpy(dtype=float)
    std = std[np.isfinite(std)]
    n = int(std.size)
    chi2 = float((std ** 2).sum())
    k = int(n_free_params)
    aic = chi2 + 2.0 * k
    if n - k - 1 > 0:
        aicc = aic + 2.0 * k * (k + 1.0) / (n - k - 1.0)
    else:
        aicc = float('nan')
    bic = chi2 + k * float(np.log(n)) if n > 0 else float('nan')
    return {'n': n, 'k': k, 'chi2': chi2,
            'chi2_per_point': chi2 / n if n else float('nan'),
            'aic': aic, 'aicc': aicc, 'bic': bic}


def early_late_split(
    resid: pd.DataFrame,
    split_age_h: float = EARLY_LATE_SPLIT_H,
) -> Dict[str, float]:
    """Mean chi2 per point before and after `split_age_h`.

    Shows where a model earns or loses its score. A model that fits only the
    late phase has not explained the delivery phase.
    """
    std = resid['std_resid'].to_numpy(dtype=float)
    age = resid['age_h'].to_numpy(dtype=float)
    ok = np.isfinite(std)
    early = ok & (age <= split_age_h)
    late = ok & (age > split_age_h)
    e = float((std[early] ** 2).mean()) if early.any() else float('nan')
    ln = float((std[late] ** 2).mean()) if late.any() else float('nan')
    return {'split_age_h': float(split_age_h), 'chi2_early': e, 'chi2_late': ln,
            'n_early': int(early.sum()), 'n_late': int(late.sum())}


def model_selection(
    resid: pd.DataFrame,
    n_free_params: int,
    split_age_h: float = EARLY_LATE_SPLIT_H,
) -> Dict[str, object]:
    """Full selection report: information criteria, per-series runs and sign
    tests, and the early/late split. Built from residual_table output."""
    out: Dict[str, object] = {
        'info': information_criteria(resid, n_free_params),
        'split': early_late_split(resid, split_age_h),
        'runs': {},
        'sign': {},
    }
    for series in LIKELIHOOD_SERIES:
        sub = resid[resid['series'] == series]
        if sub.empty:
            continue
        r = sub.sort_values('age_h')['resid'].to_numpy(dtype=float)
        out['runs'][series] = runs_test(r)
        out['sign'][series] = sign_test(r)
    return out


def format_model_selection(report: Mapping[str, object], indent: str = '  ') -> str:
    info = report['info']
    split = report['split']
    lines = [
        f'{indent}n={info["n"]}  k={info["k"]}  chi2={info["chi2"]:.1f} '
        f'({info["chi2_per_point"]:.2f}/pt)  AICc={info["aicc"]:.1f}  '
        f'BIC={info["bic"]:.1f}',
        f'{indent}chi2/pt early(<={split["split_age_h"]:.0f}h)='
        f'{split["chi2_early"]:.2f}  late={split["chi2_late"]:.2f}',
        f'{indent}series  runs/exp      z   sign p',
    ]
    for series in LIKELIHOOD_SERIES:
        if series not in report['runs']:
            continue
        r = report['runs'][series]
        s = report['sign'][series]
        flag = '  <-- systematic' if r['z'] <= -1.96 else ''
        lines.append(
            f'{indent}{series:<6} {r["runs"]:4d}/{r["expected"]:<5.1f} '
            f'{r["z"]:+6.2f} {s["p_value"]:8.4f}{flag}'
        )
    return '\n'.join(lines)
